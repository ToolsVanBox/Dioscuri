#!/usr/bin/env python3
"""
Dioscuri: telling true somatic mutations from PTA artefacts in single cells with linked reads.
DIscovery Of Somatic Changes Using Read-linked Inference. Successor of Walker (ToolsVanBox/Walker, v2.2.0).

For every somatic candidate that is heterozygous in a cell, Dioscuri collects the read pairs (fragments) that cover the
candidate and nearby germline heterozygous SNVs (gHets, het in the normal), phases the gHets into haplotype blocks
(read-backed, joined with a phased VCF) and counts ALT and REF fragments per haplotype. A true mutation shows ALT on
every copy of one haplotype; a PTA artefact on a fraction phi of its copies (as in LiRA, Bohrson et al., Nat Genet 2019;
only the mutated haplotype carries evidence).

Per cell, Dioscuri estimates
  - the background discordance from gHet pairs: clean loci at epsilon, noisy loci (PTA chimeras, disturbed
    amplification) at q, with a share of noisy loci that rises with depth and distance; gHets out of step with their
    neighbours are excluded (gHet QC);
  - the artefact model: the share of artefacts among the candidates, the distribution of phi (0.1-0.8) and the cell's
    purity (DNA from another cell without the mutations shows REF on the mutated haplotype);
and reports per candidate the Dioscuri score DS (phi = 0.5, equal priors; phred scale), the posterior probability of
an artefact P_artefact, and a class: supported (largest set with expected FDR <= --max-fdr), contradicted (DS < 1) or
intermediate. Optional: a copy-number / LOH table per cell, a QC report, signature checks and a LiRA-style burden.

See README.md for the options and outputs, docs/CHANGES.md for the changes since Walker 2.2.0.
"""

import argparse
import bisect
import collections
import math
import multiprocessing as mp
import os
import random
import re
import statistics
import sys
from array import array

import pysam

__version__ = '1.1.2'

# ---------------------------------------------------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------------------------------------------------
CIGAR_MATCH = (0, 7, 8)     # M, =, X
CIGAR_INS = 1
CIGAR_DEL = 2
CIGAR_REFSKIP = 3
CIGAR_SOFTCLIP = 4
CIGAR_HARDCLIP = 5
INDEL_COMPLEX = 'complex'   # ReadView.indel_after: insertion and deletion side by side (counted as another allele)

# Somatic allele classes (lower case) and gHet allele classes (upper case)
S_REF, S_ALT, S_OTHER = 'r', 'a', 'o'
G_REF, G_ALT, G_OTHER = 'R', 'A', 'O'

# Walker 2.x scoring (used with --legacy-scoring): probability of a "trans" observation under M_cis, M_fp, M_trans
LEGACY_PROBS = (1e-3, 0.5, 0.9)

MAX_POS = 2 ** 31 - 1

# Worker state (set by worker_init in every process)
CFG = None
STATE = None


# ---------------------------------------------------------------------------------------------------------------------
# Arguments
# ---------------------------------------------------------------------------------------------------------------------
def parse_args(argv=None):
    p = argparse.ArgumentParser(
        prog='dioscuri.py',
        description='Dioscuri %s: linked-read (read and mate-pair) phasing of somatic variants with germline '
                    'heterozygous SNVs; scores how well each variant is explained by a mutation on one haplotype.'
                    % __version__)
    io = p.add_argument_group('input / output')
    io.add_argument('-g', '--germline', required=True, help='Germline VCF (bgzipped, indexed) with the gHets')
    io.add_argument('-s', '--somatic', required=True, help='Somatic candidate VCF (bgzipped, indexed)')
    io.add_argument('-b', '--bam', action='append', nargs='*', required=True,
                    help='BAM file(s); the read-group SM tag links a BAM to a VCF sample (repeatable)')
    io.add_argument('-o', '--output', required=True, help='Output prefix')
    io.add_argument('-f', '--format', action='append', nargs='*', choices=['vcf', 'bed', 'txt', 'pdf'],
                    help='Output formats (repeatable; default vcf). <prefix>.dioscuri.qc.tsv is always written; '
                         'pdf = <prefix>.dioscuri.qc.pdf')
    io.add_argument('-t', '--threads', type=int, default=8, help='Worker processes (default 8)')
    io.add_argument('--sample', action='append', default=None,
                    help='Score only this sample (repeatable). Default: every VCF sample with a BAM')
    io.add_argument('--ghet-sample', default=None,
                    help='Sample whose genotype defines the gHets (default: the scored cell itself)')
    io.add_argument('--phased-vcf', action='append', default=None,
                    help='Optional phased VCF(s) (e.g. SHAPEIT output) for the QC comparison of read-based and '
                         'statistical phase; not used for scoring (repeatable, e.g. one per chromosome)')
    io.add_argument('--reference', default=None,
                    help='Reference FASTA (indexed) for the 96-channel SNV profiles in the QC report (optional)')
    io.add_argument('--signatures', default=None,
                    help='TSV of reference 96-channel signatures (first column "channel" as A[C>A]A, one column per '
                         'signature), e.g. proposed PTA artefact signatures, compared with the Dioscuri classes in the QC '
                         'report (needs --reference)')
    io.add_argument('--signatures-exclude', action='append', default=None,
                    help='Signature column to ignore (repeatable), e.g. SBSblood')
    io.add_argument('--known-info', default=None,
                    help='INFO key marking known population variants (e.g. GNOMAD_COMMON, 1 = common allele): such '
                         'records are scored but are not candidates in the QC profiles and the burden estimate')
    io.add_argument('--bin-size', type=int, default=10_000_000, help='Bin size for parallel processing (default 1e7)')

    rd = p.add_argument_group('read selection')
    rd.add_argument('--min-mapq', type=int, default=20, help='Minimum mapping quality (default 20; 2.x: 0)')
    rd.add_argument('--min-bq', type=int, default=20,
                    help='Minimum base quality at the somatic and gHet position (default 20; 2.x: 0)')
    rd.add_argument('--max-insert', type=int, default=1000,
                    help='Window (bp) around a site in which mates and gHets are searched (default 1000)')
    rd.add_argument('--no-mate-linkage', action='store_true',
                    help='Only link a variant and a gHet on the same read (Walker 2.x behaviour)')
    rd.add_argument('--include-improper-pairs', action='store_true',
                    help='Also use reads that are not in a proper pair (Walker 2.x behaviour)')

    sc = p.add_argument_group('scoring')
    sc.add_argument('--epsilon', default='auto',
                    help="Background discordance: 'auto' (estimated per cell from gHet pairs; default) or a number")
    sc.add_argument('--epsilon-fixed', type=float, default=1e-3,
                    help='Fixed epsilon used as fallback and as the comparison in the QC report (default 0.001)')
    sc.add_argument('--epsilon-min', type=float, default=1e-4, help='Lower bound of the estimated epsilon')
    sc.add_argument('--epsilon-max', type=float, default=0.2, help='Upper bound of the estimated epsilon')
    sc.add_argument('--epsilon-stride', type=int, default=10,
                    help='Use every n-th gHet as the left member of gHet pairs for the epsilon estimate (default 10)')
    sc.add_argument('--epsilon-min-fragments', type=int, default=4,
                    help='Minimum fragments linking a gHet pair to use the pair (default 4)')
    sc.add_argument('--epsilon-min-pairs', type=int, default=100,
                    help='Minimum usable gHet pairs; fewer -> fall back to --epsilon-fixed (default 100)')
    sc.add_argument('--epsilon-max-pair-discordance', type=float, default=0.3,
                    help='Pairs with a higher minor-combination fraction are treated as genotype/copy-number errors '
                         'and excluded from the estimate (default 0.3)')
    sc.add_argument('--noise-model', choices=['mixture', 'single'], default='mixture',
                    help="Background discordance model. 'mixture' (default): clean loci discordant at epsilon, plus a "
                         "share w of 'noisy' loci (PTA chimeras / locally disturbed amplification) discordant at q, "
                         "with w depending on the depth and the distance of the link (logistic in log depth and "
                         "distance), fitted per cell on gHet pairs after gHet QC. 'single': one epsilon per cell, the "
                         "pooled discordance of all usable pairs (3.0.0 up to 2026-11-27)")
    sc.add_argument('--no-ghet-qc', action='store_true',
                    help='Do not exclude gHets that are discordant with most of their neighbours (gHet QC)')
    sc.add_argument('--ghet-qc-min-pairs', type=int, default=3,
                    help='gHet QC: minimum gHet pairs (>= --epsilon-min-fragments fragments) to judge a gHet '
                         '(default 3)')
    sc.add_argument('--ghet-qc-pair-discordance', type=float, default=0.05,
                    help='gHet QC: a pair is discordant with >= 2 minor fragments and a minor fraction above this '
                         '(default 0.05)')
    sc.add_argument('--ghet-qc-bad-share', type=float, default=0.5,
                    help='gHet QC: flag a gHet when at least this share of its pairs is discordant (default 0.5)')
    sc.add_argument('--artefact-fraction', type=float, default=0.5,
                    help='Fraction of the mutated haplotype\'s copies carrying an artefact under the artefact model '
                         '(default 0.5, LiRA\'s expectation for lesion-derived artefacts)')
    sc.add_argument('--no-ghet-pooling', action='store_true',
                    help='Score as the mean of per-gHet scores instead of pooling fragments per haplotype block '
                         '(read-backed phase, blocks joined by --phased-vcf)')
    sc.add_argument('--legacy-scoring', action='store_true',
                    help='Walker 2.x scoring: base qualities as counts, asymmetric probabilities (1e-3/0.5/0.9), '
                         'uninformative gHets included in the mean (numerically stable version)')

    am = p.add_argument_group('learned artefact model (per cell, after scoring)')
    am.add_argument('--no-artefact-model', action='store_true',
                    help='Do not fit the learned artefact model (no P_artefact / DS_learned)')
    am.add_argument('--artefact-prior', choices=('context', 'single'), default='context',
                    help='Which fit sets P_artefact (DSP) and the class (DSC): "context" (default) = a separate '
                         'artefact prior for C>T at CpG, other C>T and all other SNVs, learned per cell (PTA artefacts '
                         'are mostly C>T; needs --reference); "single" = one prior per cell (Dioscuri 1.0.0). Both are '
                         'always computed and written (DSPS/DSCS, DSPX/DSCX)')
    am.add_argument('--artefact-model-min-candidates', type=int, default=50,
                    help='Minimum scored candidates of a type to fit the model (default 50; indels with fewer use '
                         'the SNV fit)')
    am.add_argument('--max-fdr', type=float, default=0.1,
                    help='Class "supported" = the largest set of candidates (ranked by P_artefact) whose expected '
                         'false discovery rate (mean P_artefact) is at most this, per cell and variant type '
                         '(default 0.1)')
    am.add_argument('--max-call-p', type=float, default=0.5,
                    help='... and no supported call with P_artefact above this (default 0.5)')
    am.add_argument('--purity', default='auto',
                    help="Admixture (share of the cell's DNA from a cell without the mutations, e.g. ambient DNA or a "
                         "partial doublet): 'auto' (estimated per cell, 0-0.2; default) or a fixed number (0 = off)")
    am.add_argument('--cnv-table', default=None,
                    help='Copy-number / LOH regions per cell: TSV with header and columns sample, chrom, start, end '
                         '(1-based, inclusive) and optionally copy_number (2 = normal) and loh (yes/no). Candidates in '
                         'altered regions are left out of the artefact-model fit and flagged (txt column cnv, VCF '
                         'FORMAT DSR): after a gain or LOH a true mutation can sit on part of its haplotype\'s copies '
                         'and look like an artefact')
    am.add_argument('--signature-floor', type=float, default=None,
                    help='Artefact share that the signature fit assigns to true mutations (measured on a truth set, '
                         'e.g. 0.17 for PTA_schweigkofler in the PQD6 blasts); drawn next to the band shares of '
                         '--signature-check')
    am.add_argument('--signature-check', default=None, metavar='ARTEFACT,TRUE1[,TRUE2...]',
                    help='Column names in --signatures, the artefact signature first, then the signatures expected '
                         'for true mutations (e.g. PTA_schweigkofler,SBS1,SBSblood,SBS18; used even if excluded with '
                         '--signatures-exclude): the QC report compares P_artefact with the artefact share from a '
                         'non-negative least-squares fit per P_artefact band (needs --reference). Avoid true '
                         'signatures that resemble the artefact signature (cosine > 0.8, e.g. SBS30 vs PTA: flagged)')

    qc = p.add_argument_group('QC report')
    qc.add_argument('--qc-ds-low', type=float, default=1.0,
                    help='DS below this = "contradicted" in the QC report (default 1)')
    qc.add_argument('--qc-ds-high', type=float, default=10.0,
                    help='DS at or above this = "supported" in the QC report (default 10, about 3-4 ALT fragments on '
                         'the mutated haplotype without REF there)')
    qc.add_argument('--profile-min-fragments', type=int, default=3,
                    help='Minimum informative fragments for a "contradicted" variant in the profiles (default 3)')
    qc.add_argument('--profile-min-variants', type=int, default=20,
                    help='Minimum supported and contradicted SNVs to estimate the artefact share of the unscored '
                         'candidates (default 20)')
    bd = p.add_argument_group('mutation burden (LiRA-style rate estimate)')
    bd.add_argument('--burden', action='store_true',
                    help='Estimate the somatic SNV rate from linked reads (power map on sampled autosomal blocks)')
    bd.add_argument('--burden-blocks', type=int, default=300, help='Number of sampled blocks (default 300)')
    bd.add_argument('--burden-block-size', type=int, default=100_000, help='Block size in bp (default 100000)')
    bd.add_argument('--burden-min-c', type=int, default=5,
                    help='Pooled rate over composite coverage >= this (default 5)')
    bd.add_argument('--burden-max-c', type=int, default=30, help='Composite coverage cap (default 30)')
    bd.add_argument('--burden-seed', type=int, default=1, help='Seed for the block sampling (default 1)')
    p.add_argument('-v', '--version', action='version', version='v' + __version__)

    args = p.parse_args(argv)
    args.bam = [x for group in args.bam for x in group]
    args.format = sorted({x for group in (args.format or [['vcf']]) for x in group})
    if args.epsilon != 'auto':
        try:
            args.epsilon = float(args.epsilon)
        except ValueError:
            p.error("--epsilon must be 'auto' or a number")
        if not 0 < args.epsilon < 0.5:
            p.error('--epsilon must be between 0 and 0.5')
    if not 0 < args.artefact_fraction < 1:
        p.error('--artefact-fraction must be between 0 and 1')
    if not 0 < args.max_fdr < 1 or not 0 < args.max_call_p <= 1:
        p.error('--max-fdr must be between 0 and 1, --max-call-p in (0, 1]')
    if args.purity != 'auto':
        try:
            args.purity = float(args.purity)
        except ValueError:
            p.error("--purity must be 'auto' or a number")
        if not 0 <= args.purity < 0.5:
            p.error('--purity must be in [0, 0.5)')
    if args.artefact_model_min_candidates < 1:
        p.error('--artefact-model-min-candidates must be positive')
    if args.signature_check and (args.signature_check.count(',') < 1 or not args.signatures):
        p.error('--signature-check needs at least two comma-separated column names and --signatures')
    if not 0 < args.epsilon_fixed < 0.5:
        p.error('--epsilon-fixed must be between 0 and 0.5')
    if not 0 < args.epsilon_min <= args.epsilon_max < 0.5:
        p.error('--epsilon-min and --epsilon-max must satisfy 0 < min <= max < 0.5')
    if args.epsilon_min_pairs < 1:
        p.error('--epsilon-min-pairs must be positive')
    if args.burden_blocks < 1 or args.burden_block_size < 1 or not 1 <= args.burden_min_c <= args.burden_max_c:
        p.error('--burden-blocks and --burden-block-size must be positive, 1 <= --burden-min-c <= --burden-max-c')
    if args.threads < 1 or args.bin_size < 1 or args.epsilon_stride < 1:
        p.error('--threads, --bin-size and --epsilon-stride must be positive')
    if args.ghet_qc_min_pairs < 1 or not 0 < args.ghet_qc_bad_share <= 1 or not 0 <= args.ghet_qc_pair_discordance < 1:
        p.error('--ghet-qc-min-pairs must be positive, --ghet-qc-bad-share in (0, 1], '
                '--ghet-qc-pair-discordance in [0, 1)')
    return args


# ---------------------------------------------------------------------------------------------------------------------
# Scoring
# ---------------------------------------------------------------------------------------------------------------------
def log10_sum_exp(values):
    m = max(values)
    return m + math.log10(sum(10.0 ** (v - m) for v in values))


def phred_not_fp(lp_cis, lp_trans, lp_fp):
    """Phred-scaled posterior probability (equal priors) that the data are not explained by M_fp."""
    ws = -10.0 * (lp_fp - log10_sum_exp((lp_cis, lp_trans, lp_fp)))
    return ws if ws > 0 else 0.0


def _discordance_loglik(conc, disc, eps, w=0.0, q=None):
    """log10 P(conc concordant, disc discordant fragments) when a fragment is discordant at eps on a clean locus and
    at q on a noisy locus, the locus being noisy with probability w (w = 0: plain binomial; coefficient left out)."""
    clean = conc * math.log10(1.0 - eps) + disc * math.log10(eps)
    if not w or q is None:
        return clean
    noisy = conc * math.log10(1.0 - q) + disc * math.log10(q)
    return log10_sum_exp((math.log10(1.0 - w) + clean, math.log10(w) + noisy))


def ds_haplotype(a0, r0, a1, r1, eps, phi=0.5, w=0.0, q=None):
    """
    Dioscuri score of one haplotype block (or one gHet, its two alleles = the two haplotypes) from the fragments per
    haplotype: a = somatic ALT, r = somatic REF. For each orientation (haplotype h mutated, the other not) two models
    with equal priors:
        true h     : ALT on h at 1 - eps, REF on h at eps
        artefact h : ALT on h at phi (the fraction of h's copies carrying the artefact), REF at 1 - phi
    and in both the other haplotype carries ALT at eps only. The other haplotype's fragments are therefore equally
    likely under both models of an orientation and carry no evidence (as in LiRA, where only the mutated haplotype's
    reads count: composite coverage = its ALT reads, discordant = its REF reads).
    Noise mixture (w > 0): a fragment is discordant at eps on a clean locus and at q on a noisy locus (PTA chimeras,
    locally disturbed amplification), the locus being noisy with probability w; applied to the true model of h and to
    the other haplotype (so that it still cancels).
    Only orientations whose mutated haplotype carries at least one ALT fragment are scored: the candidate was called
    from ALT reads, so "mutation on the haplotype without ALT, every ALT fragment an error" is not an explanation
    (scoring it lifted weak evidence towards DS 3 and made DS non-monotonic in the ALT count). With ALT fragments on
    both haplotypes both orientations are scored. No ALT fragment at all: DS 0.
    DS = -10 log10 P(artefact | data).
    """
    l_phi, l_nphi = math.log10(phi), math.log10(1.0 - phi)
    lt, lf = [], []
    for am, rm, ao, ro in ((a0, r0, a1, r1), (a1, r1, a0, r0)):
        if am <= 0:
            continue
        other = _discordance_loglik(ro, ao, eps, w, q)
        lt.append(_discordance_loglik(am, rm, eps, w, q) + other)
        lf.append(am * l_phi + rm * l_nphi + other)
    if not lt:
        return 0.0
    ws = -10.0 * (log10_sum_exp(lf) - log10_sum_exp(lt + lf))
    return ws if ws > 0 else 0.0


def mutated_haplotype(a0, r0, a1, r1):
    """(ALT, REF) on the haplotype carrying the variant (more ALT; tie: fewer REF) and (ALT, REF) on the other."""
    if (a1, -r1) > (a0, -r0):
        return (a1, r1), (a0, r0)
    return (a0, r0), (a1, r1)


def ws_legacy(w_cis, w_trans):
    """Walker 2.x score of one gHet (base-quality weights; the binomial coefficient cancels and is left out)."""
    p_cis, p_fp, p_trans = LEGACY_PROBS
    lp_cis = w_trans * math.log10(p_cis) + w_cis * math.log10(1 - p_cis)
    lp_fp = w_trans * math.log10(p_fp) + w_cis * math.log10(1 - p_fp)
    lp_trans = w_trans * math.log10(p_trans) + w_cis * math.log10(1 - p_trans)
    return phred_not_fp(lp_cis, lp_trans, lp_fp)


def wilson_interval(k, n, z=1.96):
    if n == 0:
        return (float('nan'), float('nan'))
    phat = k / n
    denom = 1 + z * z / n
    centre = (phat + z * z / (2 * n)) / denom
    half = z * math.sqrt(phat * (1 - phat) / n + z * z / (4 * n * n)) / denom
    return (max(0.0, centre - half), min(1.0, centre + half))


# ---------------------------------------------------------------------------------------------------------------------
# Genotypes and alleles
# ---------------------------------------------------------------------------------------------------------------------
def is_het(gt):
    if gt is None:
        return False
    alleles = [a for a in gt if a is not None]
    return len(alleles) >= 2 and len(set(alleles)) > 1


def read_ok(read, cfg):
    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail or read.is_duplicate:
        return False
    if read.mapping_quality < cfg['min_mapq']:
        return False
    if read.is_paired and not cfg['include_improper_pairs']:
        if not read.is_proper_pair or read.mate_is_unmapped or read.reference_id != read.next_reference_id:
            return False
    return True


class ReadView:
    """A read with a lazily built reference->query position map."""
    __slots__ = ('read', 'start', 'end', '_qmap')

    def __init__(self, read):
        self.read = read
        self.start = read.reference_start
        self.end = read.reference_end
        self._qmap = None

    def covers(self, pos0):
        return self.start <= pos0 < self.end

    def qpos(self, pos0):
        if self._qmap is None:
            self._qmap = {r: q for q, r in self.read.get_aligned_pairs(matches_only=True)}
        return self._qmap.get(pos0)

    def base(self, pos0, min_bq):
        """(base, base quality) at a reference position, or None (not aligned there / low quality)."""
        q = self.qpos(pos0)
        seq = self.read.query_sequence
        if q is None or seq is None:
            return None
        quals = self.read.query_qualities
        bq = quals[q] if quals is not None else 0
        if bq < min_bq:
            return None
        return seq[q], bq

    def indel_after(self, pos0, min_bq):
        """
        (indel length, base quality) for the event directly after reference position pos0: >0 insertion, <0 deletion,
        0 none, INDEL_COMPLEX for an insertion and a deletion side by side; None when the read does not align pos0, the
        base quality at pos0 or of an inserted base is low, or the read ends / is clipped at pos0 (the event after pos0
        cannot be seen).
        """
        rpos = self.start
        qpos = 0
        ops = self.read.cigartuples
        quals = self.read.query_qualities
        for i, (op, length) in enumerate(ops):
            if op in CIGAR_MATCH:
                if rpos <= pos0 < rpos + length:
                    q = qpos + (pos0 - rpos)
                    bq = quals[q] if quals is not None else 0
                    if bq < min_bq:
                        return None
                    if pos0 < rpos + length - 1:
                        return 0, bq
                    if i + 1 >= len(ops):
                        return None
                    nop, nlen = ops[i + 1]
                    if nop in (CIGAR_INS, CIGAR_DEL):
                        # an insertion and a deletion side by side (e.g. 10M1I1D10M): a complex event, not the
                        # candidate's indel and not REF
                        if i + 2 < len(ops) and ops[i + 2][0] in (CIGAR_INS, CIGAR_DEL):
                            return INDEL_COMPLEX, bq
                        if nop == CIGAR_DEL:
                            return -nlen, bq
                        # every inserted base must pass min_bq, as the base of an SNV (else: not observed)
                        if quals is not None and min(quals[q + 1:q + 1 + nlen], default=0) < min_bq:
                            return None
                        return nlen, bq
                    if nop in (CIGAR_SOFTCLIP, CIGAR_HARDCLIP, CIGAR_REFSKIP):
                        return None
                    return 0, bq
                rpos += length
                qpos += length
            elif op in (CIGAR_INS, CIGAR_SOFTCLIP):
                qpos += length
            elif op in (CIGAR_DEL, CIGAR_REFSKIP):
                if rpos <= pos0 < rpos + length:
                    return None
                rpos += length
        return None


def combine(observations, other):
    """Combine the observations of both mates of a fragment: one class if they agree, otherwise 'other'."""
    classes = {c for c, _ in observations}
    bq = max(q for _, q in observations)
    if len(classes) == 1:
        return observations[0][0], bq
    return other, bq


def somatic_class(view, var, min_bq):
    if var['is_snv']:
        b = view.base(var['pos0'], min_bq)
        if b is None:
            return None
        base, bq = b
        if base == var['ref']:
            return S_REF, bq
        if base == var['alt']:
            return S_ALT, bq
        return S_OTHER, bq
    b = view.indel_after(var['pos0'], min_bq)
    if b is None:
        return None
    length, bq = b
    if length == 0:
        return S_REF, bq
    if length == var['indel_len']:
        return S_ALT, bq
    return S_OTHER, bq


def ghet_class(view, ghet, min_bq):
    b = view.base(ghet[0], min_bq)
    if b is None:
        return None
    base, bq = b
    if base == ghet[1]:
        return G_REF, bq
    if base == ghet[2]:
        return G_ALT, bq
    return G_OTHER, bq


# ---------------------------------------------------------------------------------------------------------------------
# Mutation context (96 channels, pyrimidine reference)
# ---------------------------------------------------------------------------------------------------------------------
SBS_TYPES = ('C>A', 'C>G', 'C>T', 'T>A', 'T>C', 'T>G')
SBS96 = ['%s[%s]%s' % (a, t, b) for t in SBS_TYPES for a in 'ACGT' for b in 'ACGT']
COMPLEMENT = str.maketrans('ACGT', 'TGCA')


def sbs96_context(fasta, chrom, pos0, ref, alt):
    """'A[C>T]G' for an SNV, or 'mismatch' if the FASTA base differs from REF, or None (N / unknown contig)."""
    try:
        tri = fasta.fetch(chrom, max(0, pos0 - 1), pos0 + 2).upper()
    except (KeyError, ValueError, IndexError):
        return None
    if len(tri) != 3 or any(b not in 'ACGT' for b in tri) or alt not in 'ACGT':
        return None
    if tri[1] != ref:
        return 'mismatch'
    if ref in 'AG':
        tri, ref, alt = tri.translate(COMPLEMENT)[::-1], ref.translate(COMPLEMENT), alt.translate(COMPLEMENT)
    return '%s[%s>%s]%s' % (tri[0], ref, alt, tri[2])


def is_known(rec, key, k=1):
    """INFO/<key> >= 1 for ALT allele k (e.g. GNOMAD_COMMON from the gnomAD annotation step; a single value applies to
    every allele)."""
    if not key or key not in rec.info:
        return False
    v = rec.info[key]
    if isinstance(v, (tuple, list)):
        v = v[k - 1] if len(v) >= k else (v[0] if len(v) == 1 else None)
    try:
        return v is not None and float(v) >= 1
    except (TypeError, ValueError):
        return False


def is_candidate(rec, call, known_key=None, k=1):
    """FILTER PASS (or empty), not a known population variant (ALT allele k), and, if present, the cell's FORMAT/FT
    PASS (or empty)."""
    if is_known(rec, known_key, k):
        return False
    filters = list(rec.filter.keys())
    if filters and filters != ['PASS']:
        return False
    if 'FT' in rec.format:
        ft = call['FT']
        if isinstance(ft, (tuple, list)):
            ft = ft[0] if ft else None
        if ft not in (None, '.', 'PASS'):
            return False
    return True


# ---------------------------------------------------------------------------------------------------------------------
# Worker setup and data access
# ---------------------------------------------------------------------------------------------------------------------
def worker_init(cfg):
    global CFG, STATE
    CFG = cfg
    STATE = {
        'bams': {cell: [pysam.AlignmentFile(path, 'rb') for path in paths] for cell, paths in cfg['cell_bams'].items()},
        'germline': pysam.VariantFile(cfg['germline']),
        'somatic': pysam.VariantFile(cfg['somatic']),
        'phased': [pysam.VariantFile(path) for path in cfg['phased_vcfs']],
        'fasta': pysam.FastaFile(cfg['reference']) if cfg['reference'] else None,
    }


def fetch_fragments(cell, chrom, start0, end0):
    """Reads overlapping [start0, end0) that pass the filters, grouped by read name: {qname: [ReadView, ...]}."""
    frags = collections.defaultdict(list)
    for bam in STATE['bams'][cell]:
        if bam.get_tid(chrom) < 0:          # contig not in this BAM (a missing index is caught at startup)
            continue
        for read in bam.fetch(chrom, max(0, start0), max(1, end0)):
            if read_ok(read, CFG):
                frags[read.query_name].append(ReadView(read))
    return frags


class GhetIndex:
    """Germline het SNVs of one sample in a region: sorted positions (0-based) and (pos0, ref, alt) tuples."""

    def __init__(self, sample, chrom, start0, end0):
        self.pos = []
        self.items = []
        try:
            it = STATE['germline'].fetch(chrom, max(0, start0), min(end0, MAX_POS))
        except ValueError:
            return
        for rec in it:
            if rec.alts is None or len(rec.alts) != 1 or len(rec.ref) != 1 or len(rec.alts[0]) != 1:
                continue
            if not is_het(rec.samples[sample]['GT']):
                continue
            pos0 = rec.pos - 1
            if self.pos and pos0 == self.pos[-1]:
                continue
            self.pos.append(pos0)
            self.items.append((pos0, rec.ref.upper(), rec.alts[0].upper()))

    def between(self, lo, hi):
        """gHets with lo <= pos0 < hi."""
        return self.items[bisect.bisect_left(self.pos, lo):bisect.bisect_left(self.pos, hi)]

    def nearest_distance(self, pos0, exclude):
        i = bisect.bisect_left(self.pos, pos0)
        best = None
        for j in range(max(0, i - 2), min(len(self.pos), i + 3)):
            if self.pos[j] in exclude:
                continue
            d = abs(self.pos[j] - pos0)
            best = d if best is None or d < best else best
        # look further if the neighbours were all excluded
        if best is None:
            for j in range(len(self.pos)):
                if self.pos[j] not in exclude:
                    d = abs(self.pos[j] - pos0)
                    best = d if best is None or d < best else best
        return best


def phased_genotypes(cell, chrom, start0, end0):
    """
    {pos0: (gt tuple, ref, alt)}: phased biallelic SNV genotypes from the optional phased VCF(s), of the gHet sample
    (e.g. the normal; its genotypes are the most reliable) or, if that sample is not in a file, of the cell.
    """
    out = {}
    for vf in STATE['phased']:
        sample = ghet_sample_of(cell) if ghet_sample_of(cell) in vf.header.samples else cell
        if sample not in vf.header.samples or chrom not in vf.index:     # e.g. one file per chromosome
            continue
        for rec in vf.fetch(chrom, max(0, start0), min(end0, MAX_POS)):
            if rec.alts is None or len(rec.alts) != 1 or len(rec.ref) != 1 or len(rec.alts[0]) != 1:
                continue
            call = rec.samples[sample]
            gt = call['GT']
            if not call.phased or not is_het(gt):
                continue
            out[rec.pos - 1] = (tuple(gt), rec.ref.upper(), rec.alts[0].upper())
    return out


def ghet_sample_of(cell):
    return CFG['ghet_sample'] or cell


# ---------------------------------------------------------------------------------------------------------------------
# Pass 1: gHet pairs (background discordance)
# ---------------------------------------------------------------------------------------------------------------------
def epsilon_bin(task):
    chrom, bin_start, bin_end = task
    w = CFG['max_insert']
    min_bq = CFG['min_bq']
    out = {}
    for cell in CFG['cells']:
        ghets = GhetIndex(ghet_sample_of(cell), chrom, bin_start - 1 - w, bin_end + w + 1)
        in_bin = [g for g in ghets.items if bin_start - 1 <= g[0] <= bin_end - 1]
        sampled = in_bin[::CFG['epsilon_stride']]
        pairs = {}
        for g1 in sampled:
            frags = fetch_fragments(cell, chrom, g1[0] - w, g1[0] + w + 1)
            for views in frags.values():
                obs1 = []
                carriers = []
                for v in views:
                    if v.covers(g1[0]):
                        o = ghet_class(v, g1, min_bq)
                        if o is not None:
                            obs1.append(o)
                            carriers.append(v)
                if not obs1:
                    continue
                a1, _ = combine(obs1, G_OTHER)
                if a1 == G_OTHER:
                    continue
                pool = views if CFG['mate_linkage'] else carriers
                hi = max(v.end for v in pool)
                for g2 in ghets.between(g1[0] + 1, hi):
                    obs2 = [o for o in (ghet_class(v, g2, min_bq) for v in pool if v.covers(g2[0])) if o is not None]
                    if not obs2:
                        continue
                    a2, _ = combine(obs2, G_OTHER)
                    if a2 == G_OTHER:
                        continue
                    key = (g1[0], g2[0])
                    if key not in pairs:
                        pairs[key] = {'RR': 0, 'RA': 0, 'AR': 0, 'AA': 0}
                    pairs[key][a1 + a2] += 1
        phase = phased_genotypes(cell, chrom, bin_start - 1 - w, bin_end + w + 1) if STATE['phased'] else {}
        alleles = {g[0]: (g[1], g[2]) for g in ghets.items}
        rows = []
        for (p1, p2), c in sorted(pairs.items()):
            shapeit = None
            if p1 in phase and p2 in phase and phase[p1][1:] == alleles.get(p1) and phase[p2][1:] == alleles.get(p2):
                # ALT alleles on the same haplotype (0|1 + 0|1 or 1|0 + 1|0) -> diagonal (RR/AA) expected
                shapeit = 'diag' if phase[p1][0] == phase[p2][0] else 'anti'
            rows.append((chrom, p1 + 1, p2 + 1, c['RR'], c['RA'], c['AR'], c['AA'], shapeit))
        out[cell] = rows
    return out


def classify_pair(row, cfg):
    """Return (status, total, minor, majority) for one gHet pair row."""
    _, _, _, rr, ra, ar, aa, _ = row
    total = rr + ra + ar + aa
    diag, anti = rr + aa, ra + ar
    majority = 'diag' if diag >= anti else 'anti'
    minor = min(diag, anti)
    if total < cfg['epsilon_min_fragments']:
        return 'few_fragments', total, minor, majority
    maj_cells = (rr, aa) if majority == 'diag' else (ra, ar)
    if min(maj_cells) == 0:
        return 'one_haplotype', total, minor, majority
    if minor / total > cfg['epsilon_max_pair_discordance']:
        return 'high_discordance', total, minor, majority
    return 'usable', total, minor, majority


def estimate_epsilon(rows, cfg):
    stats = collections.Counter()
    k = n = raw_k = raw_n = 0
    phase_agree = phase_n = 0
    for row in rows:
        status, total, minor, majority = classify_pair(row, cfg)
        stats[status] += 1
        if status in ('usable', 'high_discordance'):
            raw_k += minor
            raw_n += total
        if status == 'usable':
            k += minor
            n += total
            if row[7] is not None:
                phase_n += 1
                phase_agree += int(row[7] == majority)
    res = {
        'pairs_total': len(rows), 'pairs_usable': stats['usable'], 'pairs_few_fragments': stats['few_fragments'],
        'pairs_one_haplotype': stats['one_haplotype'], 'pairs_high_discordance': stats['high_discordance'],
        'minor_fragments': k, 'pair_fragments': n,
        'raw_discordance': raw_k / raw_n if raw_n else float('nan'),
        'phase_pairs_compared': phase_n,
        'phase_agreement': phase_agree / phase_n if phase_n else float('nan'),
    }
    lo, hi = wilson_interval(k, n)
    res['ci_low'], res['ci_high'] = lo, hi
    res['estimate'] = (k + 0.5) / (n + 1) if n else float('nan')
    if cfg['epsilon'] != 'auto':
        res['epsilon'], res['status'] = cfg['epsilon'], 'fixed (--epsilon)'
    elif stats['usable'] < cfg['epsilon_min_pairs']:
        res['epsilon'], res['status'] = cfg['epsilon_fixed'], 'fallback (%d usable pairs < %d)' % (
            stats['usable'], cfg['epsilon_min_pairs'])
    else:
        res['epsilon'] = min(max(res['estimate'], cfg['epsilon_min']), cfg['epsilon_max'])
        res['status'] = 'estimated'
    return res


# ---------------------------------------------------------------------------------------------------------------------
# gHet QC and the noise mixture (robust, depth- and distance-aware background discordance)
# ---------------------------------------------------------------------------------------------------------------------
NOISE_DEPTH_CAP = 60          # depth feature capped (log scale) to avoid extrapolating the logistic
NOISE_DIST_CAP = 1000         # distance feature capped (bp)
NOISE_DEPTH_BINS = (4, 6, 10, 15, 20, 30)
NOISE_DIST_BINS = (0, 100, 200, 300, 500)


def pair_is_discordant(total, minor, cfg):
    return minor >= 2 and minor / total > cfg['ghet_qc_pair_discordance']


def flag_ghets(edges, cfg):
    """
    gHet QC. edges: iterable of (gHet 1, gHet 2, fragments, minor fragments). A gHet is flagged when it has at least
    --ghet-qc-min-pairs pairs with >= --epsilon-min-fragments fragments and at least --ghet-qc-bad-share of them are
    discordant (>= 2 minor fragments and minor fraction > --ghet-qc-pair-discordance): a gHet out of step with most of
    its neighbours (false het call, copy-number change, paralogous sequence, or a locally disturbed region).
    """
    n, bad = collections.Counter(), collections.Counter()
    for g1, g2, total, minor in edges:
        if total < cfg['epsilon_min_fragments']:
            continue
        b = pair_is_discordant(total, minor, cfg)
        for g in (g1, g2):
            n[g] += 1
            bad[g] += b
    return {g for g in n if n[g] >= cfg['ghet_qc_min_pairs'] and bad[g] >= cfg['ghet_qc_bad_share'] * n[g]}


def global_ghet_flags(rows, cfg):
    """gHet QC on the genome-wide gHet pairs of pass 1: set of (chrom, pos0)."""
    if cfg.get('no_ghet_qc'):
        return set()
    edges = []
    for row in rows:
        status, total, minor, _ = classify_pair(row, cfg)
        if status in ('usable', 'high_discordance'):
            edges.append(((row[0], row[1] - 1), (row[0], row[2] - 1), total, minor))
    return flag_ghets(edges, cfg)


def noise_features(n, d, caps=(NOISE_DEPTH_CAP, NOISE_DIST_CAP)):
    """Logistic features of a link: log depth and distance (kb), capped at the range covered by the gHet pairs."""
    return (math.log(max(1, min(n, caps[0]))), max(0, min(d, caps[1])) / 1000.0)


def _sigmoid(z):
    if z >= 0:
        return 1.0 / (1.0 + math.exp(-z))
    e = math.exp(z)
    return e / (1.0 + e)


def noise_w(noise, n, d):
    """Share of noisy loci for a link with n fragments over d bp (0 without a fitted mixture)."""
    if not noise or noise.get('w_coef') is None:
        return 0.0
    a, b, c = noise['w_coef']
    x1, x2 = noise_features(n, d, noise.get('caps', (NOISE_DEPTH_CAP, NOISE_DIST_CAP)))
    return _sigmoid(a + b * x1 + c * x2)


def _solve3(m, v):
    """Solve the 3x3 system m x = v (Gaussian elimination with partial pivoting); None if singular."""
    a = [list(m[i]) + [v[i]] for i in range(3)]
    for col in range(3):
        piv = max(range(col, 3), key=lambda r: abs(a[r][col]))
        if abs(a[piv][col]) < 1e-12:
            return None
        a[col], a[piv] = a[piv], a[col]
        for r in range(3):
            if r != col:
                f = a[r][col] / a[col][col]
                for k in range(col, 4):
                    a[r][k] -= f * a[col][k]
    return [a[i][3] / a[i][i] for i in range(3)]


def fit_noise_mixture(data, cfg, caps=(NOISE_DEPTH_CAP, NOISE_DIST_CAP), max_iter=500, tol=1e-7):
    """
    EM fit of the noise mixture on gHet pairs: data = [(fragments n, minor fragments k, distance d, count)].
    P(k | n, d) = (1 - w) Bin(k; n, eps) + w Bin(k; n, q), logit w = a + b log(n) + c d/1000.
    Returns {'eps', 'q', 'w_coef', 'loglik', 'iterations', 'converged'} or None (no data).
    """
    tot_n = sum(n * c for n, _, _, c in data)
    if not tot_n:
        return None
    pooled = sum(k * c for _, k, _, c in data) / tot_n
    lo, hi = cfg['epsilon_min'], cfg['epsilon_max']
    eps = min(max(pooled / 4, lo), hi)
    q = 0.15
    coef = [math.log(0.1 / 0.9), 0.0, 0.0]
    feats = [noise_features(n, d, caps) for n, _, d, _ in data]
    prev = None
    ll = float('-inf')
    it = 0
    for it in range(1, max_iter + 1):
        l_e, l_ne, l_q, l_nq = math.log(eps), math.log(1 - eps), math.log(q), math.log(1 - q)
        g = []
        ll = 0.0
        for (n, k, _, c), (x1, x2) in zip(data, feats):
            w = _sigmoid(coef[0] + coef[1] * x1 + coef[2] * x2)
            la = math.log(1 - w) + k * l_e + (n - k) * l_ne
            lb = math.log(w) + k * l_q + (n - k) * l_nq
            mx = max(la, lb)
            lse = mx + math.log(math.exp(la - mx) + math.exp(lb - mx))
            ll += c * lse
            g.append(math.exp(lb - lse))
        if prev is not None and abs(ll - prev) <= tol * abs(prev):
            break
        prev = ll
        se = sn = sq = sqn = 0.0
        for (n, k, _, c), gi in zip(data, g):
            se += c * (1 - gi) * k
            sn += c * (1 - gi) * n
            sq += c * gi * k
            sqn += c * gi * n
        eps = min(max(se / sn if sn else eps, lo), hi)
        q = min(max(sq / sqn if sqn else q, 2 * eps, 0.01), 0.45)
        for _ in range(3):           # Newton steps of the weighted logistic regression for w
            grad = [0.0, 0.0, 0.0]
            hess = [[1e-6 if i == j else 0.0 for j in range(3)] for i in range(3)]
            for (_, _, _, c), (x1, x2), gi in zip(data, feats, g):
                x = (1.0, x1, x2)
                w = _sigmoid(coef[0] + coef[1] * x1 + coef[2] * x2)
                r, s = c * (gi - w), c * w * (1 - w)
                for i in range(3):
                    grad[i] += r * x[i]
                    for j in range(3):
                        hess[i][j] += s * x[i] * x[j]
            step = _solve3(hess, grad)
            if step is None:
                break
            coef = [ci + min(max(si, -5.0), 5.0) for ci, si in zip(coef, step)]
    return {'eps': eps, 'q': q, 'w_coef': tuple(coef), 'loglik': ll, 'iterations': it, 'converged': it < max_iter}


def noise_pairs(rows, cfg, flags):
    """Usable gHet pairs that do not involve a QC-flagged gHet, as (n, k, distance) tuples."""
    out = []
    for row in rows:
        status, total, minor, _ = classify_pair(row, cfg)
        if status != 'usable':
            continue
        if (row[0], row[1] - 1) in flags or (row[0], row[2] - 1) in flags:
            continue
        out.append((total, minor, row[2] - row[1]))
    return out


def estimate_noise(rows, cfg, eps_res):
    """
    Per-cell noise model for scoring: {'model', 'eps', 'q', 'w_coef', 'eps_single', 'status', 'flags', ...}.
    eps_single = the single pooled epsilon (eps_res['epsilon'], 3.0.0 up to 2026-11-27), always kept for comparison.
    """
    flags = global_ghet_flags(rows, cfg)
    pairs = noise_pairs(rows, cfg, flags)
    k = sum(p[1] for p in pairs)
    n = sum(p[0] for p in pairs)
    res = {'eps_single': eps_res['epsilon'], 'flags': flags, 'ghets_flagged': len(flags),
           'pairs_after_qc': len(pairs), 'pooled_after_qc': (k + 0.5) / (n + 1) if n else float('nan'),
           'w_coef': None, 'q': None, 'fit': None}
    if cfg['epsilon'] != 'auto':
        res.update(model='single', eps=cfg['epsilon'], status='fixed (--epsilon)')
        return res
    if not eps_res['status'].startswith('estimated'):
        res.update(model='single', eps=eps_res['epsilon'], status=eps_res['status'])
        return res
    if cfg['noise_model'] == 'single':
        res.update(model='single', eps=eps_res['epsilon'], status='single epsilon (--noise-model single)')
        return res
    if len(pairs) < cfg['epsilon_min_pairs']:
        res.update(model='single', eps=eps_res['epsilon'],
                   status='single epsilon (%d pairs after gHet QC < %d)' % (len(pairs), cfg['epsilon_min_pairs']))
        return res
    # feature caps: the 99th percentiles of depth and distance of the pairs (no extrapolation of the logistic)
    depths = sorted(p[0] for p in pairs)
    dists = sorted(p[2] for p in pairs)
    caps = (min(NOISE_DEPTH_CAP, depths[int(0.99 * (len(depths) - 1))]),
            min(NOISE_DIST_CAP, dists[int(0.99 * (len(dists) - 1))]))
    res['caps'] = caps
    agg = collections.Counter((pn, pk, min(d, NOISE_DIST_CAP) // 25 * 25 + 12) for pn, pk, d in pairs)
    fit = fit_noise_mixture([(pn, pk, d, c) for (pn, pk, d), c in agg.items()], cfg, caps)
    res['fit'] = fit
    mean_w = sum(noise_w({'w_coef': fit['w_coef'], 'caps': caps}, pn, d) for pn, _, d in pairs) / len(pairs)
    res['mean_w'] = mean_w
    if mean_w < 0.005 or fit['q'] < 3 * fit['eps']:
        # no distinct noisy component: one epsilon, from the pairs after gHet QC
        eps = min(max(res['pooled_after_qc'], cfg['epsilon_min']), cfg['epsilon_max'])
        res.update(model='single', eps=eps, status='single epsilon after gHet QC (no distinct noisy component)')
        return res
    res.update(model='mixture', eps=fit['eps'], q=fit['q'], w_coef=fit['w_coef'],
               status='mixture (estimated)')
    return res


def noise_calibration(rows, cfg, noise, by='depth', min_pairs=50):
    """
    Observed vs model discordance per depth or distance bin on the usable pairs after gHet QC:
    [(label, x, pairs, minor, fragments, observed, ci_low, ci_high, expected under the model, mean w)].
    Bins with fewer than min_pairs pairs are left out.
    """
    edges = NOISE_DEPTH_BINS if by == 'depth' else NOISE_DIST_BINS
    groups = collections.defaultdict(lambda: [0, 0, 0, 0.0, 0.0])
    for pn, pk, d in noise_pairs(rows, cfg, noise['flags']):
        v = pn if by == 'depth' else d
        i = max(j for j, e in enumerate(edges) if v >= e) if v >= edges[0] else None
        if i is None:
            continue
        w = noise_w(noise, pn, d)
        e_frag = (1 - w) * noise['eps'] + w * (noise['q'] or 0.0)
        g = groups[i]
        g[0] += 1
        g[1] += pk
        g[2] += pn
        g[3] += e_frag * pn
        g[4] += w
    out = []
    for i in sorted(groups):
        np_, k, n, e_sum, w_sum = groups[i]
        if np_ < min_pairs:
            continue
        lo = edges[i]
        hi = edges[i + 1] if i + 1 < len(edges) else None
        label = ('%d-%d' % (lo, hi - 1) if by == 'depth' else '%d-%d' % (lo, hi)) if hi else '%d+' % lo
        x = (lo + hi) / 2 if hi else lo * 1.2
        ci = wilson_interval(k, n)
        out.append((label, x, np_, k, n, k / n, ci[0], ci[1], e_sum / n, w_sum / np_))
    return out


# ---------------------------------------------------------------------------------------------------------------------
# Learned PTA artefact model (per cell, fitted on the scored candidates after pass 2)
# ---------------------------------------------------------------------------------------------------------------------
ARTEFACT_PHI_GRID = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8)   # above 0.8 an artefact looks like a true mutation
ARTEFACT_PSEUDO = 0.5         # pseudo-count per phi grid point (keeps empty grid points slightly above 0)
PURITY_GRID = tuple(i / 100 for i in range(0, 21))             # admixture c searched per cell: 0 - 20%
ADMIXTURE_WARN = 0.03         # QC warning from this admixture on
PRIOR_GROUPS = ('CT_CpG', 'CT_other', 'other')   # SNV groups with their own artefact prior (--artefact-prior context)
PRIOR_STRENGTH = 20           # each group prior is shrunk to the cell's single prior with the weight of 20 candidates


def prior_group(context):
    """Prior group of an SNV from its 96-channel context (pyrimidine strand, e.g. A[C>T]G); None without one."""
    if not context:
        return None
    if '[C>T]' not in context:
        return 'other'
    return 'CT_CpG' if context.endswith(']G') else 'CT_other'


def candidate_logliks(blocks, noise, phis, purity=0.0):
    """
    log10 likelihoods of one candidate's linked fragments under the true-mutation model and under an artefact on a
    fraction phi of the mutated haplotype's copies, for each phi: (lt, [la_phi]) or None without an informative block.
    blocks: [(h0a, h0r, h1a, h1r, w)] per haplotype block (fragments per haplotype, w = noisy-locus share).
    Per block exactly as ds_haplotype (orientations with >= 1 ALT fragment on the mutated haplotype, the other
    haplotype under the noise model in both); blocks are independent pieces of evidence for the same candidate, so
    their likelihoods multiply (the candidate is either true or an artefact with one phi in all blocks).
    purity (admixture) c: a share c of the cell's DNA comes from a cell without the mutation (ambient DNA, a partial
    doublet), so a fragment of the mutated haplotype shows REF with probability c + (1 - c) e (true mutation; e = the
    noise rate) and ALT with probability phi (1 - c) (artefact).
    """
    eps, q = noise['eps'], noise.get('q')
    c = purity
    e_t = c + (1.0 - c) * eps
    q_t = c + (1.0 - c) * q if q is not None else None
    lphi = [(math.log10(p * (1.0 - c)), math.log10(1.0 - p * (1.0 - c))) for p in phis]
    lt_tot, la_tot, n = 0.0, [0.0] * len(phis), 0
    for a0, r0, a1, r1, w in blocks:
        lt, la = [], [[] for _ in phis]
        for am, rm, ao, ro in ((a0, r0, a1, r1), (a1, r1, a0, r0)):
            if am <= 0:
                continue
            other = _discordance_loglik(ro, ao, eps, w, q)
            lt.append(_discordance_loglik(am, rm, e_t, w, q_t) + other)
            for k, (lp, lnp) in enumerate(lphi):
                la[k].append(am * lp + rm * lnp + other)
        if not lt:
            continue
        n += 1
        lt_tot += log10_sum_exp(lt)
        for k in range(len(phis)):
            la_tot[k] += log10_sum_exp(la[k])
    return (lt_tot, la_tot) if n else None


def fit_artefact_model(logliks, phis, pseudo=ARTEFACT_PSEUDO, max_iter=2000, tol=1e-9, groups=None, anchor=None,
                       strength=PRIOR_STRENGTH):
    """
    EM over the candidates of one cell: each candidate is a true mutation (prior 1 - pi) or an artefact (prior pi)
    whose phi is drawn from a discrete distribution weights[k] over phis. logliks: [(lt, [la_k])] (log10).
    groups (one label per candidate) with anchor (the cell's single prior): a separate pi per label, the phi weights
    shared; each pi is shrunk to anchor with the weight of `strength` candidates, and candidates labelled None keep
    anchor. Returns {'prior' (mean over candidates), 'weights', 'loglik' (natural log), 'iterations', 'converged'} and
    with groups 'priors' {label: pi} and 'group_n' {label: candidates}.
    phi near 1 (an artefact on (nearly) all copies of its haplotype) cannot be told apart from a true mutation by the
    reads, so the grid stops below 1: such artefacts end up in the true class (see the QC report).
    """
    rel = []
    for lt, la in logliks:
        m = max([lt] + la)
        rel.append((10.0 ** (lt - m), [10.0 ** (x - m) for x in la], m))
    k_n = len(phis)
    labels = list(groups) if groups is not None else [0] * len(rel)
    n_g = collections.Counter(labels)
    start = 0.5 if groups is None else anchor
    priors, weights = {g: start for g in n_g}, [1.0 / k_n] * k_n
    old = -float('inf')
    ll, it, converged = old, 0, False
    for it in range(1, max_iter + 1):
        s_a, s_k = collections.defaultdict(float), [0.0] * k_n
        ll = 0.0
        for (t, a, m), g in zip(rel, labels):
            prior = priors[g]
            parts = [prior * w * x for w, x in zip(weights, a)]
            den = (1.0 - prior) * t + sum(parts)
            if den <= 0:
                continue
            ll += math.log(den) + m * math.log(10)
            for k in range(k_n):
                r = parts[k] / den
                s_k[k] += r
                s_a[g] += r
        for g, n in n_g.items():
            if groups is None:
                pi = s_a[g] / n
            elif g is None:
                pi = anchor
            else:
                pi = (s_a[g] + strength * anchor) / (n + strength)
            priors[g] = min(max(pi, 1e-6), 1 - 1e-6)
        tot = sum(s_k) + pseudo * k_n
        weights = [(x + pseudo) / tot for x in s_k]
        if abs(ll - old) < tol * max(1.0, abs(ll)):
            converged = True
            break
        old = ll
    out = {'prior': sum(priors[g] * n for g, n in n_g.items()) / len(rel), 'weights': weights, 'loglik': ll,
           'iterations': it, 'converged': converged}
    if groups is not None:
        out['priors'] = {g: v for g, v in priors.items() if g is not None}
        out['group_n'] = {g: n for g, n in n_g.items() if g is not None}
        out['anchor'] = anchor
    return out


def artefact_posterior(ll, model, prior=None):
    """(P(artefact | data) with the learned prior (or `prior`), DS_learned = -10 log10 P(artefact | data) with equal
    priors) for one candidate's (lt, [la_k]); DS_learned is DS with the learned phi distribution in place of
    phi = 0.5."""
    lt, la = ll
    prior = model['prior'] if prior is None else prior
    m = max([lt] + la)
    t = 10.0 ** (lt - m)
    a = sum(w * 10.0 ** (x - m) for w, x in zip(model['weights'], la))
    p = prior * a / ((1 - prior) * t + prior * a)
    ws = -10.0 * math.log10(a / (t + a)) if a > 0 else 0.0
    return p, max(ws, 0.0)


def estimate_artefact_model(cfg, rows, noise):
    """
    Fit the artefact model on the cell's scored candidates (candidate = yes, >= 1 informative block, outside the
    copy-number / LOH regions of --cnv-table). The cell's purity (admixture c, a property of the cell) is chosen on the
    SNVs by maximum likelihood over PURITY_GRID (or fixed with --purity) and used for the indels as well. Indels with
    fewer than --artefact-model-min-candidates use the SNV fit. Returns {kind: model} with 'status', 'n_fit',
    'prior', 'weights', 'phis', 'purity', 'purity_loglik_gain' (vs c = 0), 'mean_phi', 'loglik', 'loglik_phi05'
    (phi fixed at --artefact-fraction, same purity), 'source'.
    """
    phis = cfg.get('artefact_phis') or ARTEFACT_PHI_GRID
    phi0 = cfg['artefact_fraction']
    fixed_c = cfg.get('purity')
    by_kind = collections.defaultdict(list)
    snv_groups = []
    for _, _, r in rows:
        if r.get('candidate') and r.get('block_counts') and not r.get('cnv'):
            by_kind[r['kind']].append(r['block_counts'])
            if r['kind'] == 'SNV':
                snv_groups.append(prior_group(r.get('context')))

    def fit_at(blocks_list, c, grid):
        lls = [x for x in (candidate_logliks(b, noise, grid, c) for b in blocks_list) if x is not None]
        return fit_artefact_model(lls, grid) if lls else None

    out = {}
    purity, gain = (fixed_c if fixed_c is not None else 0.0), 0.0
    snv = by_kind.get('SNV', [])
    if len(snv) >= cfg['artefact_model_min_candidates'] and fixed_c is None:
        fits = [(c, fit_at(snv, c, phis)) for c in PURITY_GRID]
        purity, best = max(fits, key=lambda x: x[1]['loglik'])
        gain = best['loglik'] - fits[0][1]['loglik']
    for kind in ('SNV', 'indel'):
        data = by_kind.get(kind, [])
        if len(data) < cfg['artefact_model_min_candidates']:
            out[kind] = {'status': 'too few candidates (%d < %d)' % (len(data), cfg['artefact_model_min_candidates']),
                         'n_fit': len(data), 'phis': phis, 'purity': purity}
            continue
        fit = fit_at(data, purity, phis)
        fixed = fit_at(data, purity, [phi0])
        out[kind] = dict(fit, status='fitted', n_fit=len(data), phis=phis, source=kind, purity=purity,
                         purity_loglik_gain=gain if kind == 'SNV' else float('nan'),
                         mean_phi=sum(w * p for w, p in zip(fit['weights'], phis)),
                         loglik_phi05=fixed['loglik'], prior_phi05=fixed['prior'])
    if out['indel']['status'] != 'fitted' and out['SNV']['status'] == 'fitted':
        n = out['indel']['n_fit']
        out['indel'] = dict(out['SNV'], status='SNV fit used (%d indel candidates)' % n, n_fit=n, source='SNV')
    # context priors: SNVs only (indels have no substitution class and keep the single prior)
    if out['SNV']['status'] == 'fitted' and any(g is not None for g in snv_groups):
        pairs = [(candidate_logliks(b, noise, phis, purity), g) for b, g in zip(snv, snv_groups)]
        pairs = [(x, g) for x, g in pairs if x is not None]
        fit = fit_artefact_model([x for x, _ in pairs], phis, groups=[g for _, g in pairs], anchor=out['SNV']['prior'])
        fit['mean_phi'] = sum(w * p for w, p in zip(fit['weights'], phis))
        fit['phis'] = phis
        out['SNV']['context'] = fit
    return out


def fdr_threshold(posteriors, max_fdr):
    """Largest P_artefact t such that the candidates with P_artefact <= t have a mean P_artefact (the expected false
    discovery rate) <= max_fdr; None if not even the best candidate qualifies."""
    tot, best = 0.0, None
    for i, p in enumerate(sorted(posteriors), 1):
        tot += p
        if tot / i <= max_fdr:
            best = p
    return best


def apply_artefact_model(rows, noise, models, cfg=None):
    """
    Adds P_artefact and DS_learned to every row with an informative block (None otherwise or without a fit); with a
    purity c > 0, DS (phi = --artefact-fraction, equal priors, mean over blocks) is recomputed with c. Then the classes
    (apply_classes).
    """
    phi0 = (cfg or {}).get('artefact_fraction', 0.5)
    single = {'prior': 0.5, 'weights': [1.0], 'phis': (phi0,)}
    selected = (cfg or {}).get('artefact_prior', 'context')
    for _, _, r in rows:
        r['P_artefact'] = r['DS_learned'] = r['P_artefact_single'] = r['P_artefact_context'] = None
        model = models.get(r['kind']) if models else None
        if not model or 'prior' not in model or not r.get('block_counts'):
            continue
        c = model.get('purity') or 0.0
        ll = candidate_logliks(r['block_counts'], noise, model['phis'], c)
        if ll is not None:
            r['P_artefact_single'], r['DS_learned'] = artefact_posterior(ll, model)
            ctx = model.get('context')
            if r['kind'] != 'SNV':
                r['P_artefact_context'] = r['P_artefact_single']
            elif ctx:
                prior = ctx['priors'].get(prior_group(r.get('context')), ctx['anchor'])
                r['P_artefact_context'] = artefact_posterior(ll, ctx, prior)[0]
            use_ctx = selected == 'context' and r['P_artefact_context'] is not None
            r['P_artefact'] = r['P_artefact_context' if use_ctx else 'P_artefact_single']
            if use_ctx and r['kind'] == 'SNV':
                r['DS_learned'] = artefact_posterior(ll, ctx)[1]
        if c > 0:
            per_block = [artefact_posterior(x, single)[1] for x in
                         (candidate_logliks([b], noise, (phi0,), c) for b in r['block_counts']) if x is not None]
            if per_block:
                r['DS'] = statistics.mean(per_block)
    if cfg is not None:
        apply_classes(rows, models, cfg)


def apply_classes(rows, models, cfg):
    """
    Class per scored row: contradicted (DS < --qc-ds-low), supported (P_artefact <= the cell's threshold: the largest
    set of candidates with expected FDR <= --max-fdr, and P_artefact <= --max-call-p), intermediate otherwise.
    Without a fitted artefact model: supported = DS >= --qc-ds-high (fixed threshold). The threshold is set per variant
    type on the candidates outside copy-number regions; rows in such regions get a class too, flagged by 'cnv'.
    Done for each fit (class_single, class_context; each with its own threshold); 'class' and the model's
    fdr_threshold / n_supported / expected_fdr are those of the fit chosen with --artefact-prior.
    """
    selected = cfg.get('artefact_prior', 'context')
    for kind in ('SNV', 'indel'):
        model = (models or {}).get(kind) or {}
        for which in ('single', 'context'):
            pkey, ckey = 'P_artefact_' + which, 'class_' + which
            if not any(pkey in r for _, _, r in rows):
                pkey = 'P_artefact'                       # rows without per-fit values: one set of classes
            ps = [r[pkey] for _, _, r in rows if r['kind'] == kind and r.get('candidate') and not r.get('cnv')
                  and r.get(pkey) is not None]
            t = fdr_threshold(ps, cfg['max_fdr']) if ps else None
            if t is not None:
                t = min(t, cfg['max_call_p'])
            if model:
                sel = [p for p in ps if t is not None and p <= t]
                model['fdr_threshold_' + which] = t
                model['n_supported_' + which] = len(sel)
                model['expected_fdr_' + which] = statistics.mean(sel) if sel else float('nan')
            have = any(r.get(pkey) is not None for _, _, r in rows if r['kind'] == kind)
            for _, _, r in rows:
                if r['kind'] != kind:
                    continue
                if r.get('DS') is None:
                    r[ckey] = None
                elif r['DS'] < cfg['qc_ds_low']:
                    r[ckey] = 'contradicted'
                elif r.get(pkey) is not None:
                    r[ckey] = 'supported' if t is not None and r[pkey] <= t else 'intermediate'
                elif which == 'context' and not have:
                    r[ckey] = None                        # no context fit
                else:
                    r[ckey] = 'supported' if r['DS'] >= cfg['qc_ds_high'] else 'intermediate'
        # the fit in use (context only where it exists)
        # (indels: the context fit is the single fit, so it exists where the model has a prior)
        has_ctx = model.get('context') if kind == 'SNV' else 'prior' in model
        use = 'context' if selected == 'context' and has_ctx else 'single'
        if model:
            model['prior_used'] = use
            for k in ('fdr_threshold', 'n_supported', 'expected_fdr'):
                model[k] = model[k + '_' + use]
        for _, _, r in rows:
            if r['kind'] == kind:
                r['class'] = r['class_' + use]


# ---------------------------------------------------------------------------------------------------------------------
# Pass 2: score the somatic candidates
# ---------------------------------------------------------------------------------------------------------------------
def het_alt_index(gt):
    """k for a het genotype REF/ALT k (0/k, k/0, phased or not), the ALT allele the cell carries; None otherwise (e.g.
    1/2: both haplotypes carry an ALT allele and none the REF, which the score compares with)."""
    if not is_het(gt):
        return None
    alleles = {a for a in gt if a is not None}
    nonref = alleles - {0}
    if 0 not in alleles or len(nonref) != 1:
        return None
    return nonref.pop()


def variant_info(rec, k=1):
    """The candidate REF > ALT k (1-based ALT index). In a multi-allelic record the allele is trimmed to its minimal
    form (shared trailing, then leading bases removed; pos moves with the leading ones); biallelic records are taken as
    they are."""
    ref = rec.ref.upper()
    alt = rec.alts[k - 1].upper() if rec.alts and k <= len(rec.alts) else None
    pos = rec.pos
    if alt is None or alt.startswith('<') or '*' in alt or '[' in alt or ']' in alt:
        return {'chrom': rec.chrom, 'pos': pos, 'pos0': pos - 1, 'ref': ref, 'alt': alt, 'kind': None}
    if len(rec.alts) > 1:
        while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
            ref, alt = ref[:-1], alt[:-1]
        while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
            ref, alt, pos = ref[1:], alt[1:], pos + 1
    info = {'chrom': rec.chrom, 'pos': pos, 'pos0': pos - 1, 'ref': ref, 'alt': alt}
    info['is_snv'] = len(ref) == 1 and len(alt) == 1
    if info['is_snv']:
        info['kind'] = 'SNV'
    elif len(ref) == len(alt):
        info['kind'] = None          # MNV: not scored
    else:
        info['kind'] = 'indel'
        info['indel_len'] = len(alt) - len(ref)
    return info


def haplotype_blocks(gpos_list, units, phase, alleles, max_discordance):
    """
    Haplotype blocks of the gHets around a candidate: read-backed phase first (gHets linked by fragments; edges with
    >= 2 majority fragments and a minor fraction <= max_discordance, strongest first), then blocks joined with the
    phased VCF where it covers at least one gHet of a block (majority vote over its phased gHets).
    units: list of {gpos: 'R'/'A'} (one per fragment, or per read without mate linkage).
    Returns ({gpos: (block id, haplotype of the ALT allele)}, {gpos: (read-backed block root, orientation)}).
    """
    edges = unit_edges(units)
    parent = {g: g for g in gpos_list}
    par = {g: 0 for g in gpos_list}

    def find(g):
        path = []
        while parent[g] != g:
            path.append(g)
            g = parent[g]
        for node in reversed(path):
            if parent[node] != g:
                par[node] ^= par[parent[node]]
            parent[node] = g
        return g

    ranked = []
    for (g1, g2), (same, opp) in edges.items():
        total, major, minor = same + opp, max(same, opp), min(same, opp)
        if major >= 2 and minor / total <= max_discordance:
            ranked.append((-major, minor, g1, g2, 0 if same >= opp else 1))
    for _, _, g1, g2, rel in sorted(ranked):
        r1, r2 = find(g1), find(g2)
        if r1 != r2:
            parent[r2] = r1
            par[r2] = par[g1] ^ par[g2] ^ rel
    orient = {}
    for g in gpos_list:
        root = find(g)
        orient[g] = (root, par[g] if g != root else 0)
    votes = collections.defaultdict(lambda: [0, 0])
    for g, (root, o) in orient.items():
        ph = phase.get(g)
        if ph is not None and ph[1:] == alleles[g]:
            alt_hap = 0 if ph[0][0] == 1 else 1
            votes[root][alt_hap ^ o] += 1
    out = {}
    for g, (root, o) in orient.items():
        if root in votes:
            offset = 0 if votes[root][0] >= votes[root][1] else 1
            out[g] = ('phased', o ^ offset)
        else:
            out[g] = (root, o)
    return out, orient


def unit_edges(units):
    """gHet pairs seen together in a fragment: {(g1, g2): [same-allele-class count, opposite count]}."""
    edges = {}
    for al in units:
        ks = sorted(al)
        for i in range(len(ks)):
            for j in range(i + 1, len(ks)):
                e = edges.setdefault((ks[i], ks[j]), [0, 0])
                e[0 if al[ks[i]] == al[ks[j]] else 1] += 1
    return edges


def score_variant(var, cell, ghets, noise, phase=None):
    """
    Score one candidate in one cell. noise: the cell's noise model (estimate_noise; 'eps', 'q', 'w_coef',
    'eps_single'). Returns the result dict written to the txt/VCF and used by the QC report.
    """
    w = CFG['max_insert']
    min_bq = CFG['min_bq']
    pos0 = var['pos0']
    span = set(range(pos0, pos0 + len(var['ref'])))
    candidates = [g for g in ghets.between(pos0 - w, pos0 + w + 1) if g[0] not in span]
    nearest = ghets.nearest_distance(pos0, span)
    result = {'nearest_ghet': nearest, 'ghets_in_window': len(candidates)}
    per_ghet = collections.OrderedDict()
    frag_ghets, frag_ghets_same_read = {}, {}   # qname -> gHets with an informative observation (on the carrier)
    units = []          # gHet alleles per fragment (per read without mate linkage), for read-backed phase / gHet QC
    evidence = []       # (qname, somatic class, {gpos: gHet class}) per fragment covering the candidate
    if candidates:
        cand_pos = [g[0] for g in candidates]
        frags = fetch_fragments(cell, var['chrom'], pos0 - w, pos0 + w + 1)
        for qname, views in frags.items():
            obs_by_view = {}
            for v in views:
                lo_i, hi_i = bisect.bisect_left(cand_pos, v.start), bisect.bisect_left(cand_pos, v.end)
                obs_by_view[id(v)] = {g[0]: o for g, o in ((g, ghet_class(v, g, min_bq))
                                                         for g in candidates[lo_i:hi_i]) if o is not None}

            def alleles_of(pool):
                merged = collections.defaultdict(list)
                for v in pool:
                    for gpos, o in obs_by_view[id(v)].items():
                        merged[gpos].append(o)
                return {gpos: combine(obs, G_OTHER) for gpos, obs in merged.items()}

            for unit in ([views] if CFG['mate_linkage'] else [[v] for v in views]):
                al = {g: a for g, (a, _) in alleles_of(unit).items() if a != G_OTHER}
                if len(al) >= 2:
                    units.append(al)
            som = []
            for v in views:
                if v.covers(pos0):
                    o = somatic_class(v, var, min_bq)
                    if o is not None:
                        som.append((v, o))
            if not som:
                continue
            s_cls, s_bq = combine([o for _, o in som], S_OTHER)
            carriers = [v for v, _ in som]
            pool = views if CFG['mate_linkage'] else carriers
            carrier_obs = alleles_of(carriers)
            pool_obs = alleles_of(pool)
            evidence.append((qname, s_cls, {g: a for g, (a, _) in pool_obs.items()}))
            for gpos, (g_cls, g_bq) in pool_obs.items():
                if gpos not in per_ghet:
                    per_ghet[gpos] = {'n_cis': 0, 'n_trans': 0, 'n_other': 0, 'w_cis': 0, 'w_trans': 0, 'w_other': 0,
                                      'Rr': 0, 'Ra': 0, 'Ar': 0, 'Aa': 0}
                c = per_ghet[gpos]
                weight = g_bq + s_bq
                if s_cls == S_OTHER or g_cls == G_OTHER:
                    c['n_other'] += 1
                    c['w_other'] += weight
                    continue
                c[g_cls + s_cls] += 1
                if (g_cls == G_REF) == (s_cls == S_REF):
                    c['n_cis'] += 1
                    c['w_cis'] += weight
                else:
                    c['n_trans'] += 1
                    c['w_trans'] += weight
                frag_ghets.setdefault(qname, set()).add(gpos)
                if gpos in carrier_obs:
                    frag_ghets_same_read.setdefault(qname, set()).add(gpos)

    # gHet QC (not with --legacy-scoring): gHets flagged genome-wide (pass 1) or locally (discordant with most of
    # their neighbours in this window) are not used
    edges = unit_edges(units)
    qc_failed = set()
    if not CFG['legacy_scoring'] and not CFG.get('no_ghet_qc'):
        flagged = CFG.get('ghet_flags', {}).get(cell, ())
        qc_failed = {g[0] for g in candidates if (var['chrom'], g[0]) in flagged}
        qc_failed |= flag_ghets(((g1, g2, s + o, min(s, o)) for (g1, g2), (s, o) in edges.items()), CFG)
    inf_frags = {q for q, gs in frag_ghets.items() if gs - qc_failed}
    same_read_frags = {q for q, gs in frag_ghets_same_read.items() if gs - qc_failed}

    phi = CFG['artefact_fraction']
    eps, q_noisy, eps_single, eps_fixed = noise['eps'], noise.get('q'), noise['eps_single'], CFG['epsilon_fixed']
    scores, scores_fixed, scores_single = [], [], []
    n_cis = n_trans = n_other = g_alt = g_ref = 0
    details = []
    composite = None
    for gpos0, c in per_ghet.items():
        if gpos0 in qc_failed:
            details.append('%d:Ra%d,Rr%d,Aa%d,Ar%d,o%d:qc' % (gpos0 + 1, c['Ra'], c['Rr'], c['Aa'], c['Ar'],
                                                              c['n_other']))
            continue
        n_cis += c['n_cis']
        n_trans += c['n_trans']
        n_other += c['n_other']
        # the gHet's REF allele = haplotype 0, its ALT allele = haplotype 1
        informative = c['Ra'] + c['Aa'] > 0
        if informative:
            (ma, mr), _ = mutated_haplotype(c['Ra'], c['Rr'], c['Aa'], c['Ar'])
            g_alt += ma
            g_ref += mr
        if CFG['legacy_scoring']:
            s = ws_legacy(c['w_cis'], c['w_trans'])
            scores.append(s)
            scores_fixed.append(s)
            scores_single.append(s)
        elif informative:
            wn = noise_w(noise, c['Ra'] + c['Rr'] + c['Aa'] + c['Ar'], abs(gpos0 - pos0))
            s = ds_haplotype(c['Ra'], c['Rr'], c['Aa'], c['Ar'], eps, phi, wn, q_noisy)
            scores.append(s)
            scores_fixed.append(ds_haplotype(c['Ra'], c['Rr'], c['Aa'], c['Ar'], eps_fixed, phi))
            scores_single.append(ds_haplotype(c['Ra'], c['Rr'], c['Aa'], c['Ar'], eps_single, phi))
        else:
            s = None
        details.append('%d:Ra%d,Rr%d,Aa%d,Ar%d,o%d:%s' % (gpos0 + 1, c['Ra'], c['Rr'], c['Aa'], c['Ar'], c['n_other'],
                                                        '.' if s is None else '%.4g' % s))
        # LiRA composite coverage (compare step, process.data): per gHet the orientation with more ALT fragments
        # (cis: gHet ALT, trans: gHet REF); concordant = ALT fragments on that haplotype, discordant = REF fragments on
        # it; the candidate's composite coverage = the maximum over its discordance-free gHets
        if c['Aa'] != c['Ra']:
            conc, disc = (c['Aa'], c['Ar']) if c['Aa'] > c['Ra'] else (c['Ra'], c['Rr'])
            if disc == 0 and conc > 0:
                composite = conc if composite is None else max(composite, conc)

    # Haplotype-level pooling: every fragment counted once per haplotype block (read-backed phase, blocks joined by
    # the phased VCF); the score is the mean over informative blocks
    blocks = {}
    n_read_blocks = n_joined = 0
    if evidence and not CFG['legacy_scoring']:
        # all gHets in the window take part in the read-backed phase (a gHet seen only in linking fragments can
        # connect two gHets of the candidate); QC-failed gHets take no part
        ok_units = [u for u in ({g: a for g, a in al.items() if g not in qc_failed} for al in units) if len(u) >= 2]
        ok_cands = [g for g in candidates if g[0] not in qc_failed]
        assign, read_blocks = haplotype_blocks(
            [g[0] for g in ok_cands], ok_units, phase or {}, {g[0]: (g[1], g[2]) for g in ok_cands},
            CFG['epsilon_max_pair_discordance'])
        linked = [g for g in per_ghet if per_ghet[g]['Ra'] + per_ghet[g]['Aa'] > 0 and g not in qc_failed]
        n_read_blocks = len({read_blocks[g][0] for g in linked})
        n_joined = len({read_blocks[g][0] for g in linked if assign[g][0] == 'phased'})
        for _, s_cls, gal in evidence:
            haps = collections.defaultdict(set)
            for gpos, a in gal.items():
                if gpos in assign and a != G_OTHER:
                    block, alt_hap = assign[gpos]
                    haps[block].add(alt_hap if a == G_ALT else 1 - alt_hap)
                    b = blocks.setdefault(block, {'h0r': 0, 'h0a': 0, 'h1r': 0, 'h1a': 0, 'other': 0,
                                                  'dist': abs(gpos - pos0)})
                    b['dist'] = min(b['dist'], abs(gpos - pos0))
            for block, hs in haps.items():
                b = blocks[block]
                if len(hs) != 1 or s_cls == S_OTHER:
                    b['other'] += 1
                else:
                    b['h%d%s' % (hs.pop(), s_cls)] += 1
    pooled, pooled_fixed, pooled_single, block_w, block_counts = [], [], [], [], []
    m_alt = m_ref = o_alt = o_ref = p_other = 0
    for b in blocks.values():
        p_other += b['other']
        if b['h0a'] + b['h1a'] == 0:
            continue                # no ALT fragment linked: no evidence either way
        (ma, mr), (oa, orf) = mutated_haplotype(b['h0a'], b['h0r'], b['h1a'], b['h1r'])
        m_alt, m_ref, o_alt, o_ref = m_alt + ma, m_ref + mr, o_alt + oa, o_ref + orf
        wn = noise_w(noise, b['h0a'] + b['h0r'] + b['h1a'] + b['h1r'], b['dist'])
        block_w.append(wn)
        block_counts.append((b['h0a'], b['h0r'], b['h1a'], b['h1r'], wn))
        pooled.append(ds_haplotype(b['h0a'], b['h0r'], b['h1a'], b['h1r'], eps, phi, wn, q_noisy))
        pooled_fixed.append(ds_haplotype(b['h0a'], b['h0r'], b['h1a'], b['h1r'], eps_fixed, phi))
        pooled_single.append(ds_haplotype(b['h0a'], b['h0r'], b['h1a'], b['h1r'], eps_single, phi))
    ghet_mean = statistics.mean(scores) if scores else None
    use_pooled = CFG['ghet_pooling'] and not CFG['legacy_scoring']

    def mean_or_none(v):
        return statistics.mean(v) if v else None
    result.update({
        'composite_c': composite,
        'DS': mean_or_none(pooled) if use_pooled else ghet_mean,
        'DS_fixed': mean_or_none(pooled_fixed) if use_pooled else mean_or_none(scores_fixed),
        'DS_single': mean_or_none(pooled_single) if use_pooled else mean_or_none(scores_single),
        'DS_ghet_mean': ghet_mean,
        'DS_min': min(scores) if scores else None,
        'noise_w': mean_or_none(block_w) if use_pooled else None,
        'block_counts': block_counts if use_pooled else [],
        'haplotype_blocks': len(pooled),
        'read_backed_blocks': n_read_blocks, 'blocks_joined_by_phase': n_joined,
        'mut_hap_alt': m_alt, 'mut_hap_ref': m_ref, 'other_hap_alt': o_alt, 'other_hap_ref': o_ref,
        'pooled_other': p_other,
        'ghets_linked': len(per_ghet),
        'ghets_informative': sum(1 for g, c in per_ghet.items() if c['Ra'] + c['Aa'] > 0 and g not in qc_failed),
        'ghets_qc_failed': len(qc_failed & set(per_ghet)),
        'fragments': len(inf_frags), 'same_read_fragments': len(same_read_frags),
        'mate_only_fragments': len(inf_frags - same_read_frags),
        'n_cis': n_cis, 'n_trans': n_trans, 'n_other': n_other,
        # REF fragments on the mutated haplotype / all fragments on it (LiRA's discordant reads)
        'discordant_fraction': ((m_ref / (m_alt + m_ref) if m_alt + m_ref else None) if use_pooled
                                else (g_ref / (g_alt + g_ref) if g_alt + g_ref else None)),
        'details': ';'.join(details) if details else '.',
    })
    return result


def iter_bin_records(vf, chrom, bin_start, bin_end):
    """Records with bin_start <= POS <= bin_end (1-based), each record in exactly one bin."""
    try:
        it = vf.fetch(chrom, bin_start - 1, bin_end)
    except ValueError:
        return
    for rec in it:
        if bin_start <= rec.pos <= bin_end:
            yield rec


def load_cnv_table(path, cells):
    """{cell: {chrom: [(start, end, label)]}} from the --cnv-table TSV; label e.g. 'CN3', 'CN1', 'LOH', 'CN3,LOH'.
    Rows with copy number 2 and no LOH are ignored."""
    if not os.path.exists(path):
        sys.exit('dioscuri: --cnv-table %s not found' % path)
    out = {}
    with open(path, encoding='utf-8-sig') as f:
        head = [h.strip().lower() for h in f.readline().rstrip('\r\n').split('\t')]
        need = ('sample', 'chrom', 'start', 'end')
        if any(n not in head for n in need):
            sys.exit('dioscuri: --cnv-table needs the columns %s (tab-separated, with header)' % ', '.join(need))
        for n, line in enumerate(f, 2):
            if not line.strip():
                continue
            c = dict(zip(head, (x.strip() for x in line.rstrip('\r\n').split('\t'))))
            if not c.get('sample') or c['sample'] not in cells:
                continue
            if any(not c.get(k) for k in need):
                sys.exit('dioscuri: --cnv-table %s line %d: no value for %s' % (path, n, ', '.join(
                    k for k in need if not c.get(k))))
            cn = c.get('copy_number', '')
            if cn.upper() in ('', 'NA', 'NAN', '.'):
                cn = None
            else:
                try:
                    cn = float(cn)
                except ValueError:
                    sys.exit('dioscuri: --cnv-table %s line %d: copy_number %r is not a number' % (path, n, cn))
            loh = c.get('loh', '').lower() in ('yes', 'y', 'true', '1')
            parts = ([] if cn is None or cn == 2 else ['CN%g' % cn]) + (['LOH'] if loh else [])
            if not parts and 'copy_number' in head:
                continue
            label = ','.join(parts) or 'altered'
            start, end = (cnv_position(c[k], path, n, k) for k in ('start', 'end'))
            out.setdefault(c['sample'], {}).setdefault(c['chrom'], []).append((start, end, label))
    for chroms in out.values():
        for v in chroms.values():
            v.sort()
    return out


def cnv_position(text, path, n, name):
    """A start / end of the --cnv-table: a whole number, also written as a float (100000.0, 1e+05)."""
    try:
        x = float(text)
    except ValueError:
        x = float('nan')
    if not (x == x and x == int(x)):
        sys.exit('dioscuri: --cnv-table %s line %d: %s %r is not a whole number' % (path, n, name, text))
    return int(x)


def cnv_label(cnv, cell, chrom, pos1):
    """Label of the --cnv-table region containing chrom:pos1 in this cell, or None."""
    if not cnv or cell not in cnv:
        return None
    regions = cnv[cell].get(chrom) or cnv[cell].get(chrom[3:] if chrom.startswith('chr') else 'chr' + chrom) or ()
    for start, end, label in regions:          # a few regions per chromosome
        if start <= pos1 <= end:
            return label
    return None


def allele_vaf(ad, k=1):
    """AD[k] / sum(AD), or None: AD missing or a single number (header Number=1, not per allele)."""
    if not isinstance(ad, (tuple, list)) or len(ad) <= k or ad[0] is None or ad[k] is None:
        return None
    total = sum(a for a in ad if a)
    return ad[k] / total if total > 0 else None


def score_bin(task):
    chrom, bin_start, bin_end = task
    w = CFG['max_insert']
    ghet_cache = {}
    phase_cache = {}
    results = []
    for rec in iter_bin_records(STATE['somatic'], chrom, bin_start, bin_end):
        variants = {}          # ALT index -> variant_info: a cell is scored for the ALT allele it carries (0/k)
        per_cell = {}
        for cell in CFG['cells']:
            call = rec.samples[cell]
            k = het_alt_index(call['GT'])
            if k is None:
                continue
            if k not in variants:
                variants[k] = variant_info(rec, k)
            var = variants[k]
            if var['kind'] is None:
                continue
            gs = ghet_sample_of(cell)
            if gs not in ghet_cache:
                ghet_cache[gs] = GhetIndex(gs, chrom, bin_start - 1 - 2 * w, bin_end + 2 * w + 1)
            if cell not in phase_cache:
                phase_cache[cell] = (phased_genotypes(cell, chrom, bin_start - 1 - 2 * w, bin_end + 2 * w + 1)
                                     if STATE['phased'] else {})
            res = score_variant(var, cell, ghet_cache[gs], CFG['noise_by_cell'][cell], phase_cache[cell])
            res['kind'] = var['kind']
            res['alt'] = rec.alts[k - 1]
            res['candidate'] = is_candidate(rec, call, CFG.get('known_info'), k)
            res['known'] = is_known(rec, CFG.get('known_info'), k)
            res['context'] = None
            if var['kind'] == 'SNV' and STATE['fasta'] is not None:
                res['context'] = sbs96_context(STATE['fasta'], var['chrom'], var['pos0'], var['ref'], var['alt'])
            res['vaf'] = allele_vaf(call['AD'], k) if 'AD' in rec.format else None
            res['cnv'] = cnv_label(CFG.get('cnv'), cell, var['chrom'], var['pos0'] + 1)
            per_cell[cell] = res
        results.append(((rec.pos, rec.ref, rec.alts), per_cell))
    return results


# ---------------------------------------------------------------------------------------------------------------------
# Mutation burden (after LiRA, Bohrson et al. 2019, Methods: power estimation, aggregate power, rate calculation)
# ---------------------------------------------------------------------------------------------------------------------
AUTOSOME = re.compile(r'^(chr)?([1-9]|1[0-9]|2[0-2])$')


def burden_blocks(lengths, contigs, cfg):
    """Deterministic random autosomal blocks (chrom, start0, end0), sampled proportional to contig length."""
    auto = [(c, lengths[c]) for c in contigs if AUTOSOME.match(c) and lengths.get(c)]
    size, margin = cfg['burden_block_size'], cfg['max_insert']
    auto = [(c, n) for c, n in auto if n > size + 2 * margin]
    if not auto:
        return [], 0
    total = sum(n for _, n in auto)
    rnd = random.Random(cfg['burden_seed'])
    blocks = []
    for _ in range(cfg['burden_blocks']):
        x = rnd.random() * total
        for c, n in auto:
            if x < n:
                break
            x -= n
        start = rnd.randrange(margin, n - size - margin)
        blocks.append((c, start, start + size))
    order = {c: i for i, (c, _) in enumerate(auto)}
    return sorted(blocks, key=lambda b: (order[b[0]], b[1])), sum(n for c, n in auto)


def burden_block(task):
    """
    Power map of one block: for every position and haplotype, the composite coverage c a hypothetical heterozygous SNV
    would have received = the fragments of that haplotype that cover the position (base quality >= min_bq) and a gHet
    within max_insert, maximised over gHets (LiRA). Haplotypes across gHets come from the phased VCF when given;
    otherwise each gHet's REF allele is taken as haplotype 0 (exact for positions linked to a single gHet).
    Returns {cell: Counter(c -> number of position-haplotypes)}.
    """
    chrom, start0, end0 = task
    w = CFG['max_insert']
    min_bq = CFG['min_bq']
    cap = CFG['burden_max_c']
    n = end0 - start0
    out = {}
    for cell in CFG['cells']:
        hist = collections.Counter()
        ghets = GhetIndex(ghet_sample_of(cell), chrom, start0 - w, end0 + w)
        if not ghets.items:
            out[cell] = hist
            continue
        phase = phased_genotypes(cell, chrom, start0 - w, end0 + w) if STATE['phased'] else {}
        alleles = {g[0]: (g[1], g[2]) for g in ghets.items}
        cov = {}
        for views in fetch_fragments(cell, chrom, start0 - w, end0 + w).values():
            lo = min(v.start for v in views)
            hi = max(v.end for v in views)
            linked = {}
            for g in ghets.between(lo, hi):
                obs = [o for o in (ghet_class(v, g, min_bq) for v in views if v.covers(g[0])) if o is not None]
                if obs:
                    a, _ = combine(obs, G_OTHER)
                    if a != G_OTHER:
                        linked[g[0]] = a
            if not linked:
                continue
            covered = set()
            for v in views:
                quals = v.read.query_qualities
                if v._qmap is None:
                    v.qpos(v.start)
                for r, q in v._qmap.items():
                    if start0 - w <= r < end0 + w and (quals is None or quals[q] >= min_bq):
                        covered.add(r)
            for gpos, a in linked.items():
                if gpos not in cov:
                    cov[gpos] = {G_REF: array('H', bytes(2 * (2 * w + 1))), G_ALT: array('H', bytes(2 * (2 * w + 1)))}
                arr = cov[gpos][a]
                base = gpos - w
                for r in covered:
                    off = r - base
                    if 0 <= off <= 2 * w and r != gpos:
                        arr[off] += 1
        hap = (array('H', bytes(2 * n)), array('H', bytes(2 * n)))
        for gpos, arrs in cov.items():
            ph = phase.get(gpos)
            ref_hap = 0
            if ph is not None and ph[1:] == alleles[gpos]:
                ref_hap = 0 if ph[0][0] == 0 else 1
            for a, h in ((G_REF, ref_hap), (G_ALT, 1 - ref_hap)):
                arr, target = arrs[a], hap[h]
                lo_off = max(0, start0 - (gpos - w))
                hi_off = min(2 * w, end0 - 1 - (gpos - w))
                for off in range(lo_off, hi_off + 1):
                    val = arr[off]
                    if val:
                        idx = gpos - w + off - start0
                        if val > target[idx]:
                            target[idx] = val
        for target in hap:
            for val, count in collections.Counter(target).items():
                if val:
                    hist[min(val, cap)] += count
        out[cell] = hist
    return out


def gamma_quantile(k, z):
    """Wilson-Hilferty approximation of the Gamma(k, 1) quantile at the standard-normal quantile z."""
    if k <= 0:
        return 0.0
    return k * (1 - 1 / (9 * k) + z * math.sqrt(1 / (9 * k))) ** 3


def rate_interval(m, p):
    """Jeffreys rate m/p with a 95% interval (Beta(m+1/2, p-m+1/2) ~ Gamma(m+1/2)/p for p >> m)."""
    if p <= 0:
        return (float('nan'),) * 3
    return ((m + 0.5) / (p + 1), max(0.0, gamma_quantile(m + 0.5, -1.959964)) / p,
            gamma_quantile(m + 0.5, 1.959964) / p)


def fit_error_plus_true(cs, m, pw, p_fixed=None):
    """
    Poisson ML fit of M_c ~ P_c * (K p^(c-2) + T) (LiRA eq. 2: decaying error component plus a constant true rate);
    grid over p (or p fixed, e.g. 0.5 as in LiRA's code), EM for K and T. Returns (T, K, p, log-likelihood) or None.
    With the haplotype-specific model the error component decays with the artefact fraction phi (an artefact on
    half of a haplotype's copies shows c ALT fragments and no REF with probability 0.5^c), so the free p estimates
    the typical artefact fraction.
    """
    data = [(c, mm, pp) for c, mm, pp in zip(cs, m, pw) if pp > 0]
    if len(data) < 3 or sum(mm for _, mm, _ in data) == 0:
        return None
    best = None
    for p in ([p_fixed] if p_fixed else [i / 100 for i in range(1, 100)]):
        a = [pp * p ** (c - 2) for c, _, pp in data]
        b = [pp for _, _, pp in data]
        K = T = sum(mm for _, mm, _ in data) / (sum(a) + sum(b))
        for _ in range(300):
            ra = [K * ai / (K * ai + T * bi) if K * ai + T * bi > 0 else 0.5 for ai, bi in zip(a, b)]
            K = sum(mm * r for (_, mm, _), r in zip(data, ra)) / sum(a)
            T = sum(mm * (1 - r) for (_, mm, _), r in zip(data, ra)) / sum(b)
        ll = 0.0
        for (_, mm, _), ai, bi in zip(data, a, b):
            mu = K * ai + T * bi
            if mu > 0:
                ll += mm * math.log(mu) - mu
            elif mm > 0:
                ll = -float('inf')
        if best is None or ll > best[3]:
            best = (T, K, p, ll)
    return best


def empirical_dc(pair_rows, cfg, noise, cs):
    """
    d_c = P(a true variant with c fragments on its haplotype shows >= 1 discordant fragment), LiRA-style from gHet pairs:
    the share of usable pairs (no QC-flagged gHet) with c concordant fragments that have any minor-combination
    fragment. Where fewer than 20 pairs have that c: the noise model, 1 - [(1 - w) (1 - eps)^c + w (1 - q)^c] with w at
    depth c and 150 bp. Returns {c: (d_c, 'empirical' / 'model')}.
    """
    cap = cfg['burden_max_c']
    flags = noise.get('flags') or set()
    obs = collections.defaultdict(lambda: [0, 0])
    for row in pair_rows:
        status, total, minor, _ = classify_pair(row, cfg)
        if status != 'usable':
            continue
        if (row[0], row[1] - 1) in flags or (row[0], row[2] - 1) in flags:
            continue
        o = obs[min(total - minor, cap)]
        o[0] += int(minor > 0)
        o[1] += 1
    out = {}
    eps, q = noise['eps'], noise.get('q')
    for c in cs:
        k, n = obs.get(c, (0, 0))
        if n >= 20 and k < n:
            out[c] = (k / n, 'empirical')
        else:
            w = noise_w(noise, c, 150)
            out[c] = (1 - ((1 - w) * (1 - eps) ** c + (w * (1 - q) ** c if q else 0.0)), 'model')
    return out


BURDEN_P_COLLAPSE = 0.8      # free-p fit: p at or above this = the error component absorbs the true rate


def estimate_burden(cfg, cell, rows, power_hist, block_info, noise, pair_rows=(), artefact=None):
    """
    Rates per composite coverage c, a pooled rate over c >= burden_min_c and the LiRA fit with p = 0.5 (LiRA's code):
    the headline estimates. The fit with p free (LiRA paper) is a diagnostic only: with few variants p is poorly
    determined, and p near 1 lets the slowly decaying error term absorb the constant true rate (burden -> 0); flagged
    in 'fit_warning'.
    With the learned artefact model (artefact = its per-type fits), also a pooled rate from the expected true
    variants per c (sum of 1 - P_artefact): 'burden_posterior'.
    """
    n_blocks, sampled_bp, autosomal_bp = block_info
    scale = autosomal_bp / sampled_bp if sampled_bp else float('nan')
    cap = cfg['burden_max_c']
    m = collections.Counter()
    m_post = collections.Counter()      # expected true variants: sum of 1 - P_artefact (learned artefact model)
    am = (artefact or {}).get('SNV') or {}
    have_post = 'prior' in am
    for chrom, _, r in rows:
        if (r['kind'] == 'SNV' and r['candidate'] and AUTOSOME.match(chrom) and r['composite_c'] is not None
                and r['composite_c'] >= 2):
            c = min(r['composite_c'], cap)
            m[c] += 1
            if have_post:
                pa = r.get('P_artefact')
                if pa is None:
                    ctx = am.get('context') if am.get('prior_used') == 'context' else None
                    pa = ctx['priors'].get(prior_group(r.get('context')), ctx['anchor']) if ctx else am['prior']
                m_post[c] += 1 - pa
    cs = list(range(2, cap + 1))
    # power lost because noise puts a discordant fragment on a true variant (LiRA's d_c, from gHet pairs)
    dc = empirical_dc(pair_rows, cfg, noise, cs)
    table = []
    for c in cs:
        d, source = dc[c]
        p_adj = power_hist.get(c, 0) * scale * (1 - d)
        r, lo, hi = rate_interval(m[c], p_adj)
        table.append({'c': c, 'M': m[c], 'M_posterior': m_post[c] if have_post else float('nan'),
                      'P_sampled': power_hist.get(c, 0), 'P_adjusted': p_adj, 'd': d,
                      'd_source': source, 'rate': r, 'rate_low': lo, 'rate_high': hi})
    fit = fit_error_plus_true(cs, [t['M'] for t in table], [t['P_adjusted'] for t in table])
    fit05 = fit_error_plus_true(cs, [t['M'] for t in table], [t['P_adjusted'] for t in table], p_fixed=0.5)
    sel = [t for t in table if t['c'] >= cfg['burden_min_c']]
    pooled = rate_interval(sum(t['M'] for t in sel), sum(t['P_adjusted'] for t in sel))
    # posterior-weighted: artefacts removed by the learned model (those on all copies of their haplotype remain)
    pooled_post = (rate_interval(sum(t['M_posterior'] for t in sel), sum(t['P_adjusted'] for t in sel))
                   if have_post else (float('nan'),) * 3)
    diploid = 2 * autosomal_bp
    powered = sum(v for c, v in power_hist.items() if c >= 2)
    warning = ''
    if fit is None:
        warning = 'free-p fit not possible'
    elif fit[2] >= BURDEN_P_COLLAPSE:
        warning = 'free-p fit collapsed (p = %.2f: the error term absorbs the true rate)' % fit[2]
    elif pooled[0] > 0 and fit[0] < 0.25 * pooled[0]:
        warning = 'free-p fit far below the pooled rate (p = %.2f)' % fit[2]
    return {
        'fit_warning': warning,
        'table': table, 'fit': fit, 'fit05': fit05, 'pooled': pooled, 'blocks': n_blocks, 'sampled_bp': sampled_bp,
        'autosomal_bp': autosomal_bp, 'powered_fraction': powered / (2 * sampled_bp) if sampled_bp else float('nan'),
        'variants_with_c': sum(m.values()),
        'burden_fit': fit[0] * diploid if fit else float('nan'),
        'burden_fit05': fit05[0] * diploid if fit05 else float('nan'),
        'burden_pooled': pooled[0] * diploid, 'burden_pooled_low': pooled[1] * diploid,
        'burden_pooled_high': pooled[2] * diploid,
        'pooled_posterior': pooled_post, 'burden_posterior': pooled_post[0] * diploid,
        'burden_posterior_low': pooled_post[1] * diploid, 'burden_posterior_high': pooled_post[2] * diploid,
    }


# ---------------------------------------------------------------------------------------------------------------------
# Bins and parallel execution
# ---------------------------------------------------------------------------------------------------------------------
def make_bins(contigs, lengths, bin_size):
    bins = []
    for contig in contigs:
        length = lengths.get(contig) or MAX_POS
        start = 1
        while start <= length:
            end = min(start + bin_size - 1, length)
            bins.append((contig, start, end))
            start = end + 1
        if bins and bins[-1][0] == contig:
            bins[-1] = (contig, bins[-1][1], MAX_POS)   # keep records beyond the declared contig length
    return bins


def run_tasks(func, tasks, cfg, threads):
    if threads == 1 or len(tasks) <= 1:
        worker_init(cfg)
        for t in tasks:
            yield func(t)
        return
    ctx = mp.get_context('fork') if 'fork' in mp.get_all_start_methods() and sys.platform != 'darwin' \
        else mp.get_context('spawn')
    with ctx.Pool(processes=min(threads, len(tasks)), initializer=worker_init, initargs=(cfg,)) as pool:
        for r in pool.imap(func, tasks, chunksize=1):
            yield r


def bam_samples(paths):
    out = collections.OrderedDict()
    for path in paths:
        with pysam.AlignmentFile(path, 'rb') as bam:
            rgs = bam.header.to_dict().get('RG', [])
            names = sorted({rg['SM'] for rg in rgs if 'SM' in rg})
            if not names:
                sys.exit('dioscuri: no read group with an SM tag in %s' % path)
            if len(names) > 1:
                sys.exit('dioscuri: more than one SM tag in %s (%s)' % (path, ', '.join(names)))
            out.setdefault(names[0], []).append(os.path.abspath(path))
    return out


def contig_order(vcf_path, header):
    with pysam.TabixFile(vcf_path) as tbx:
        present = list(tbx.contigs)
    order = {c: i for i, c in enumerate(header.contigs)}
    return sorted(present, key=lambda c: (order.get(c, len(order)), present.index(c)))


# ---------------------------------------------------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------------------------------------------------
TXT_COLUMNS = ['sample', 'chrom', 'pos', 'ref', 'alt', 'type', 'DS', 'DS_ghet_mean', 'DS_min', 'DS_fixed_epsilon',
               'DS_single_epsilon', 'DS_learned', 'P_artefact', 'class', 'P_artefact_single', 'class_single',
               'P_artefact_context', 'class_context', 'cnv', 'haplotype_blocks', 'read_backed_blocks', 'blocks_joined_by_phase', 'mut_hap_alt',
               'mut_hap_ref', 'other_hap_alt', 'other_hap_ref', 'pooled_other', 'ghets_in_window', 'ghets_linked',
               'ghets_informative', 'ghets_qc_failed', 'fragments', 'same_read_fragments', 'mate_only_fragments',
               'n_cis', 'n_trans', 'n_other', 'discordant_fraction', 'noise_w', 'composite_c', 'nearest_ghet_bp', 'vaf',
               'candidate', 'context', 'block_counts', 'ghets']


def block_string(blocks):
    """Fragments per haplotype block as h0ALT,h0REF,h1ALT,h1REF,w;... (enough to re-fit the artefact model)."""
    if not blocks:
        return '.'
    return ';'.join('%d,%d,%d,%d,%s' % (a0, r0, a1, r1, fmt(w, 4)) for a0, r0, a1, r1, w in blocks)


def fmt(x, digits=6):
    if x is None:
        return 'NA'
    if isinstance(x, float):
        if math.isnan(x):
            return 'NA'
        return '%.*g' % (digits, x)
    return str(x)


def context_prior_text(ctx):
    """'CT_CpG:0.12(n=80) ...' for the header, the qc.tsv and the QC page."""
    return ' '.join('%s:%s(n=%d)' % (g, fmt(ctx['priors'][g], 3), ctx['group_n'][g])
                    for g in PRIOR_GROUPS if g in ctx['priors'])


def add_header_lines(header, cfg, eps_res):
    header.add_line('##dioscuriVersion=%s' % __version__)
    header.add_line('##dioscuriCommand=%s' % ' '.join(cfg['argv']))
    for cell in cfg['cells']:
        nz = eps_res[cell]['noise']
        extra = ''
        if nz['model'] == 'mixture':
            extra = ',NoisyLocusDiscordance=%s,NoisyLocusShareCoef="%s",NoisyLocusShareCaps="%s"' % (
                fmt(nz['q']), ' '.join(fmt(x, 5) for x in nz['w_coef']), ' '.join(str(x) for x in nz['caps']))
        header.add_line('##dioscuriEpsilon=<Sample=%s,Epsilon=%s,Model=%s,SinglePooledEpsilon=%s,Status="%s"%s>' % (
            cell, fmt(nz['eps']), nz['model'], fmt(nz['eps_single']), nz['status'], extra))
        for kind, am in sorted((eps_res[cell].get('artefact') or {}).items()):
            line = '##dioscuriArtefactModel=<Sample=%s,Type=%s,Status="%s",Candidates=%d' % (
                cell, kind, am['status'], am['n_fit'])
            if 'prior' in am:
                line += (',Prior=%s,MeanPhi=%s,PhiGrid="%s",PhiWeights="%s",Purity=%s,MaxFDR=%s,FdrThreshold=%s,'
                         'Supported=%s' % (
                             fmt(am['prior'], 4), fmt(am['mean_phi'], 4), ' '.join(fmt(x) for x in am['phis']),
                             ' '.join(fmt(x, 4) for x in am['weights']), fmt(am.get('purity'), 3), fmt(cfg['max_fdr']),
                             fmt(am.get('fdr_threshold'), 4), am.get('n_supported', 'NA')))
                line += ',PriorUsed=%s' % am.get('prior_used', 'single')
                if am.get('context'):
                    line += ',SingleSupported=%s,ContextSupported=%s,ContextPriors="%s"' % (
                        am.get('n_supported_single', 'NA'), am.get('n_supported_context', 'NA'),
                        context_prior_text(am['context']))
            header.add_line(line + '>')
    defs = [
        ('DS', '1', 'Float', 'Dioscuri score: phred-scaled probability that the linked-read pattern is not explained '
                             'by an artefact on half of the haplotype\'s copies (equal priors; mean over haplotype '
                             'blocks)'),
        ('DSC', '1', 'String', 'Dioscuri class: supported (in the largest set with expected FDR <= the cell\'s '
                               'MaxFDR, see ##dioscuriArtefactModel), contradicted (DS < 1) or intermediate'),
        ('DSR', '1', 'String', 'Dioscuri: copy-number / LOH region of --cnv-table (class less reliable there)'),
        ('DSN', '1', 'Integer', 'Dioscuri: number of informative gHets'),
        ('DSB', '1', 'Integer', 'Dioscuri: number of informative haplotype blocks (DS = mean over blocks)'),
        ('DSF', '1', 'Integer', 'Dioscuri: number of informative fragments (read pairs)'),
        ('DSD', '1', 'Float', 'Dioscuri: discordant fraction (REF fragments on the mutated haplotype / all fragments on '
                              'it)'),
        ('DSP', '1', 'Float', 'Dioscuri: posterior probability that the variant is a PTA artefact (learned per cell: '
                              'artefact prior, distribution of the artefact fraction phi, purity; artefacts on all '
                              'copies of their haplotype are not detectable). From the fit chosen with --artefact-prior '
                              '(see ##dioscuriArtefactModel PriorUsed)'),
        ('DSPS', '1', 'Float', 'Dioscuri: DSP with one artefact prior per cell'),
        ('DSCS', '1', 'String', 'Dioscuri: DSC with one artefact prior per cell'),
        ('DSPX', '1', 'Float', 'Dioscuri: DSP with context priors (SNVs: C>T at CpG, other C>T, other; indels as DSPS)'),
        ('DSCX', '1', 'String', 'Dioscuri: DSC with context priors'),
    ]
    for fid, num, typ, desc in defs:
        if fid in header.formats:
            continue
        header.formats.add(fid, num, typ, desc)


def score_all(cfg, bins, eps_res):
    """Pass 2a: score every bin; then (pass 2b) fit the learned artefact model per cell on the scored candidates
    and add P_artefact / DS_learned. Returns [results per bin] and {cell: [(chrom, pos, result)]}."""
    scored_bins = list(run_tasks(score_bin, bins, dict(cfg), cfg['threads']))
    qc_rows = collections.defaultdict(list)
    for (chrom, _, _), results in zip(bins, scored_bins):
        for key, per_cell in results:
            for cell, res in per_cell.items():
                qc_rows[cell].append((chrom, key[0], res))
    for cell in cfg['cells']:
        models = {}
        if cfg.get('artefact_model'):
            models = estimate_artefact_model(cfg, qc_rows[cell], eps_res[cell]['noise'])
        eps_res[cell]['artefact'] = models
        apply_artefact_model(qc_rows[cell], eps_res[cell]['noise'], models, cfg)
    return scored_bins, qc_rows


def write_outputs(cfg, bins, eps_res, pair_rows):
    prefix = cfg['output']
    formats = cfg['formats']
    scored_bins, qc_rows = score_all(cfg, bins, eps_res)
    vf_in = pysam.VariantFile(cfg['somatic'])
    add_header_lines(vf_in.header, cfg, eps_res)
    vcf_out = pysam.VariantFile(prefix + '.dioscuri.vcf', 'w', header=vf_in.header) if 'vcf' in formats else None
    bed_out = open(prefix + '.dioscuri.bed', 'w', encoding='utf-8') if 'bed' in formats else None
    txt_out = open(prefix + '.dioscuri.txt', 'w', encoding='utf-8') if 'txt' in formats else None
    if txt_out:
        txt_out.write('\t'.join(TXT_COLUMNS) + '\n')
    n_in = n_out = 0
    for (chrom, bs, be), results in zip(bins, scored_bins):
        records = list(iter_bin_records(vf_in, chrom, bs, be))
        if len(records) != len(results):
            sys.exit('dioscuri: internal error, record count mismatch in %s:%d-%d' % (chrom, bs, be))
        for rec, (key, per_cell) in zip(records, results):
            if key != (rec.pos, rec.ref, rec.alts):
                sys.exit('dioscuri: internal error, record order mismatch at %s:%d' % (chrom, rec.pos))
            n_in += 1
            for cell, res in per_cell.items():
                alt = res.get('alt') or '.'      # the ALT allele scored in this cell
                if res['DS'] is not None:
                    if vcf_out:
                        call = rec.samples[cell]
                        call['DS'] = round(res['DS'], 4)
                        call['DSN'] = res['ghets_informative']
                        call['DSB'] = res['haplotype_blocks']
                        call['DSF'] = res['fragments']
                        if res['discordant_fraction'] is not None:
                            call['DSD'] = round(res['discordant_fraction'], 4)
                        if res.get('P_artefact') is not None:
                            call['DSP'] = round(res['P_artefact'], 5)
                        if res.get('class'):
                            call['DSC'] = res['class']
                        for tag, which in (('S', 'single'), ('X', 'context')):
                            if res.get('P_artefact_' + which) is not None:
                                call['DSP' + tag] = round(res['P_artefact_' + which], 5)
                            if res.get('class_' + which):
                                call['DSC' + tag] = res['class_' + which]
                        if res.get('cnv'):
                            call['DSR'] = res['cnv'].replace(',', '_')
                    if bed_out:
                        bed_out.write('%s\t%d\t%d\t%s\t%s\n' % (chrom, rec.pos - 1, rec.pos, cell, fmt(res['DS'])))
                if txt_out:
                    txt_out.write('\t'.join([cell, chrom, str(rec.pos), rec.ref, alt, res['kind'], fmt(res['DS']),
                                             fmt(res['DS_ghet_mean']), fmt(res['DS_min']), fmt(res['DS_fixed']),
                                             fmt(res['DS_single']), fmt(res.get('DS_learned')),
                                             fmt(res.get('P_artefact'), 5), res.get('class') or 'NA',
                                             fmt(res.get('P_artefact_single'), 5), res.get('class_single') or 'NA',
                                             fmt(res.get('P_artefact_context'), 5), res.get('class_context') or 'NA',
                                             res.get('cnv') or '.', fmt(res['haplotype_blocks']), fmt(res['read_backed_blocks']),
                                             fmt(res['blocks_joined_by_phase']), fmt(res['mut_hap_alt']),
                                             fmt(res['mut_hap_ref']), fmt(res['other_hap_alt']),
                                             fmt(res['other_hap_ref']), fmt(res['pooled_other']),
                                             fmt(res['ghets_in_window']),
                                             fmt(res['ghets_linked']), fmt(res['ghets_informative']),
                                             fmt(res['ghets_qc_failed']), fmt(res['fragments']), fmt(res['same_read_fragments']),
                                             fmt(res['mate_only_fragments']), fmt(res['n_cis']), fmt(res['n_trans']),
                                             fmt(res['n_other']), fmt(res['discordant_fraction']),
                                             fmt(res['noise_w'], 4), fmt(res['composite_c']),
                                             fmt(res['nearest_ghet']), fmt(res['vaf']),
                                             'yes' if res['candidate'] else 'no', res['context'] or 'NA',
                                             block_string(res.get('block_counts')), res['details']]) + '\n')
            if vcf_out:
                vcf_out.write(rec)
                n_out += 1
    total = sum(1 for _ in pysam.VariantFile(cfg['somatic']))
    if n_in != total or (vcf_out and n_out != total):
        sys.exit('dioscuri: internal error, %d input records but %d processed / %d written' % (total, n_in, n_out))
    for f in (vcf_out, bed_out, txt_out):
        if f:
            f.close()
    if 'txt' in formats:
        with open(prefix + '.dioscuri.pairs.txt', 'w', encoding='utf-8') as out:
            out.write('sample\tchrom\tpos1\tpos2\tRR\tRA\tAR\tAA\tshapeit\tstatus\n')
            for cell in cfg['cells']:
                for row in pair_rows[cell]:
                    status = classify_pair(row, cfg)[0]
                    out.write('\t'.join([cell] + [fmt(x) for x in row[:7]] + [row[7] or 'NA', status]) + '\n')
    return qc_rows, total


# ---------------------------------------------------------------------------------------------------------------------
# QC metrics and report
# ---------------------------------------------------------------------------------------------------------------------
def row_class(r, cfg):
    """The candidate's class (per-cell FDR classes, apply_classes); DS thresholds if no class was set."""
    c = r.get('class')
    if c:
        return c
    return ds_class(r.get('DS'), cfg)


def ds_class(ws, cfg):
    """Class from fixed DS thresholds (--qc-ds-low / --qc-ds-high): used for comparisons between DS variants."""
    if ws is None:
        return 'unscored'
    if ws < cfg['qc_ds_low']:
        return 'contradicted'
    if ws >= cfg['qc_ds_high']:
        return 'supported'
    return 'intermediate'


PROFILE_CLASSES = ('supported', 'contradicted', 'unscored', 'all candidates')


def normalise(counts):
    total = sum(counts)
    return [c / total for c in counts] if total else None


def cosine(a, b):
    if a is None or b is None:
        return float('nan')
    na, nb = math.sqrt(sum(x * x for x in a)), math.sqrt(sum(x * x for x in b))
    return sum(x * y for x, y in zip(a, b)) / (na * nb) if na and nb else float('nan')


def artefact_share(target, artefact, real):
    """Least-squares w in [0, 1] with target ~ w*artefact + (1-w)*real (normalised profiles), and the fit cosine."""
    if target is None or artefact is None or real is None:
        return float('nan'), float('nan')
    diff = [c - r for c, r in zip(artefact, real)]
    denom = sum(d * d for d in diff)
    if denom == 0:
        return float('nan'), float('nan')
    w = sum((t - r) * d for t, r, d in zip(target, real, diff)) / denom
    w = min(1.0, max(0.0, w))
    fit = [w * c + (1 - w) * r for c, r in zip(artefact, real)]
    return w, cosine(target, fit)


def load_signatures(path, exclude):
    """[(name, normalised 96-channel profile in SBS96 order)] from a TSV with a 'channel' column."""
    with open(path, encoding='utf-8') as f:
        header = f.readline().rstrip('\n').split('\t')
        rows = {}
        for line in f:
            fields = line.rstrip('\n').split('\t')
            if len(fields) == len(header) and fields[0]:
                rows[fields[0]] = fields[1:]
    missing = [c for c in SBS96 if c not in rows]
    if missing:
        sys.exit('dioscuri: %s lacks %d of the 96 channels (e.g. %s)' % (path, len(missing), missing[0]))
    out = []
    for j, name in enumerate(header[1:]):
        if name in (exclude or []):
            continue
        prof = normalise([max(0.0, float(rows[c][j])) for c in SBS96])
        if prof is not None:
            out.append((name, prof))
    return out


def profile_summary(cfg, rows):
    """96-channel counts per class for candidate SNVs with a context; per-cell and fixed-epsilon classes."""
    idx = {c: i for i, c in enumerate(SBS96)}
    out = {'mismatch': 0, 'no_context': 0, 'non_candidate': 0}
    counts = {}
    for suffix, key in (('', 'DS'), (' (fixed eps)', 'DS_fixed')):
        for cls in PROFILE_CLASSES:
            counts[cls + suffix] = [0] * 96
        for r in rows:
            if r['kind'] != 'SNV':
                continue
            if not r['candidate']:
                if not suffix:
                    out['non_candidate'] += 1
                continue
            ctx = r['context']
            if ctx is None or ctx == 'mismatch':
                if not suffix:
                    out['mismatch' if ctx == 'mismatch' else 'no_context'] += 1
                continue
            i = idx[ctx]
            counts['all candidates' + suffix][i] += 1
            ws = r[key]
            cls = row_class(r, cfg) if key == 'DS' else ds_class(ws, cfg)
            if ws is None:
                counts['unscored' + suffix][i] += 1
            elif cls == 'supported':
                counts['supported' + suffix][i] += 1
            elif cls == 'contradicted' and r['fragments'] >= cfg['profile_min_fragments']:
                counts['contradicted' + suffix][i] += 1
    out['counts'] = counts
    out['n'] = {k: sum(v) for k, v in counts.items()}
    prof = {k: normalise(v) for k, v in counts.items()}
    out['profiles'] = prof
    enough = (out['n']['supported'] >= cfg['profile_min_variants']
              and out['n']['contradicted'] >= cfg['profile_min_variants'])
    for target in ('unscored', 'all candidates'):
        w, fit = artefact_share(prof[target], prof['contradicted'], prof['supported']) if enough else (
            float('nan'), float('nan'))
        out['share_' + target] = (w, fit)
    # reference signatures: cosine with each class; artefact share of the unscored candidates with the signature as
    # the artefact profile (needs enough supported SNVs only)
    out['signatures'] = []
    for name, sig in cfg.get('signatures') or []:
        cos = {cls: cosine(prof[cls], sig) for cls in PROFILE_CLASSES}
        share = (artefact_share(prof['unscored'], sig, prof['supported'])
                 if out['n']['supported'] >= cfg['profile_min_variants'] else (float('nan'), float('nan')))
        out['signatures'].append((name, sig, cos, share))
    return out


def qc_metrics(cfg, cell, rows, eps):
    m = collections.OrderedDict()
    m['dioscuri_version'] = __version__
    nz = eps['noise']
    m['noise_model'] = nz['model']
    m['noise_model_requested'] = cfg['noise_model']
    m['artefact_model_enabled'] = 'yes' if cfg.get('artefact_model') else 'no'
    m['epsilon'] = nz['eps']
    m['epsilon_status'] = nz['status']
    m['noise_q'] = nz['q'] if nz['model'] == 'mixture' else float('nan')
    m['noise_w_coef'] = ','.join(fmt(x, 5) for x in nz['w_coef']) if nz['model'] == 'mixture' else 'NA'
    for n_, d_ in ((8, 100), (20, 150), (40, 300)):
        m['noise_w_depth%d_%dbp' % (n_, d_)] = noise_w(nz, n_, d_)
    m['ghets_qc_flagged'] = nz['ghets_flagged']
    m['ghet_pairs_after_qc'] = nz['pairs_after_qc']
    m['pooled_discordance_after_qc'] = nz['pooled_after_qc']
    m['epsilon_single'] = eps['epsilon']
    m['epsilon_single_status'] = eps['status']
    m['epsilon_estimate'] = eps['estimate']
    m['epsilon_ci_low'] = eps['ci_low']
    m['epsilon_ci_high'] = eps['ci_high']
    m['epsilon_fixed'] = cfg['epsilon_fixed']
    for k in ('pairs_total', 'pairs_usable', 'pairs_few_fragments', 'pairs_one_haplotype', 'pairs_high_discordance',
              'minor_fragments', 'pair_fragments', 'raw_discordance', 'phase_pairs_compared', 'phase_agreement'):
        m['ghet_' + k] = eps[k]
    if cfg['reference']:
        ps = profile_summary(cfg, [r for _, _, r in rows])
        for k in ('non_candidate', 'mismatch', 'no_context'):
            m['profile_snvs_' + k] = ps[k]
        for cls, n in ps['n'].items():
            m['profile_n_' + cls.replace(' ', '_').replace('(', '').replace(')', '')] = n
        pr = ps['profiles']
        m['profile_cosine_supported_contradicted'] = cosine(pr['supported'], pr['contradicted'])
        m['profile_cosine_unscored_contradicted'] = cosine(pr['unscored'], pr['contradicted'])
        m['profile_cosine_unscored_supported'] = cosine(pr['unscored'], pr['supported'])
        m['profile_cosine_supported_fixed_vs_cell_eps'] = cosine(pr['supported'], pr['supported (fixed eps)'])
        m['profile_cosine_contradicted_fixed_vs_cell_eps'] = cosine(pr['contradicted'],
                                                                     pr['contradicted (fixed eps)'])
        for target in ('unscored', 'all candidates'):
            w, fit = ps['share_' + target]
            key = target.replace(' ', '_')
            m['profile_artefact_share_%s' % key] = w
            m['profile_artefact_share_%s_fit_cosine' % key] = fit
        for name, _, cos, (w, fit) in ps['signatures']:
            for cls, v in cos.items():
                m['signature_cosine_%s_%s' % (name, cls.replace(' ', '_'))] = v
            m['signature_artefact_share_unscored_%s' % name] = w
            m['signature_artefact_share_unscored_%s_fit_cosine' % name] = fit
    m['known_population_variants'] = sum(1 for _, _, r in rows if r.get('known'))
    am_all = eps.get('artefact') or {}
    snv_am = am_all.get('SNV') or {}
    m['purity_admixture'] = snv_am.get('purity', float('nan')) if am_all else float('nan')
    m['purity_loglik_gain'] = snv_am.get('purity_loglik_gain', float('nan'))
    m['max_fdr'] = cfg['max_fdr']
    m['cnv_table'] = cfg.get('cnv_table') or 'none'
    m['cnv_regions'] = sum(len(v) for v in (cfg.get('cnv') or {}).get(cell, {}).values())
    m['candidates_in_cnv_regions'] = sum(1 for _, _, r in rows if r.get('candidate') and r.get('cnv'))
    for kind in ('SNV', 'indel'):
        am = am_all.get(kind) or {}
        m['artefact_model_%s_status' % kind] = am.get('status', 'not fitted')
        m['artefact_model_%s_candidates' % kind] = am.get('n_fit', 0)
        m['artefact_model_%s_prior' % kind] = am.get('prior', float('nan'))
        m['artefact_model_%s_prior_used' % kind] = am.get('prior_used', 'NA')
        ctx = am.get('context') if kind == 'SNV' else None
        if kind == 'SNV':
            for g in PRIOR_GROUPS:
                m['artefact_model_SNV_prior_%s' % g] = ctx['priors'].get(g, float('nan')) if ctx else float('nan')
        for which in ('single', 'context'):
            m['%s_supported_%s_prior' % (kind, which)] = am.get('n_supported_' + which, float('nan'))
        m['artefact_model_%s_mean_phi' % kind] = am.get('mean_phi', float('nan'))
        m['artefact_model_%s_phi_weights' % kind] = (' '.join(fmt(x, 4) for x in am['weights'])
                                                     if 'weights' in am else 'NA')
        m['artefact_model_%s_loglik_gain_vs_phi05' % kind] = (am['loglik'] - am['loglik_phi05']
                                                              if 'loglik' in am else float('nan'))
        sel = [r for _, _, r in rows if r['kind'] == kind and r.get('candidate') and r.get('P_artefact') is not None]
        post = sorted(r['P_artefact'] for r in sel)
        m['%s_expected_true_among_scored_candidates' % kind] = sum(1 - x for x in post) if post else float('nan')
        m['%s_fdr_threshold' % kind] = am.get('fdr_threshold') if am.get('fdr_threshold') is not None else float('nan')
        sup = [r['P_artefact'] for r in sel if r.get('class') == 'supported' and not r.get('cnv')]
        m['%s_supported_expected_fdr' % kind] = statistics.mean(sup) if sup else float('nan')
        ds_sup = [r['P_artefact'] for r in sel if ds_class(r['DS'], cfg) == 'supported']
        m['%s_ds_high_expected_fdr' % kind] = statistics.mean(ds_sup) if ds_sup else float('nan')
    for kind in ('all', 'SNV', 'indel'):
        sel = [r for _, _, r in rows if kind == 'all' or r['kind'] == kind]
        scored = [r for r in sel if r['DS'] is not None]
        m['%s_eligible' % kind] = len(sel)
        m['%s_with_ghet_in_window' % kind] = sum(1 for r in sel if r['ghets_in_window'] > 0)
        m['%s_scored' % kind] = len(scored)
        m['%s_scored_fraction' % kind] = len(scored) / len(sel) if sel else float('nan')
        m['%s_scorable_same_read_only' % kind] = sum(1 for r in sel if r['same_read_fragments'] > 0)
        ws = sorted(r['DS'] for r in scored)
        m['%s_DS_median' % kind] = statistics.median(ws) if ws else float('nan')
        for cls in ('contradicted', 'intermediate', 'supported'):
            m['%s_%s' % (kind, cls)] = sum(1 for r in scored if row_class(r, cfg) == cls)
            m['%s_%s_fixed_epsilon' % (kind, cls)] = sum(1 for r in scored if ds_class(r['DS_fixed'], cfg) == cls)
            m['%s_%s_single_epsilon' % (kind, cls)] = sum(1 for r in scored if ds_class(r['DS_single'], cfg) == cls)
        m['%s_class_changed_vs_fixed_epsilon' % kind] = sum(
            1 for r in scored if ds_class(r['DS'], cfg) != ds_class(r['DS_fixed'], cfg))
        m['%s_class_changed_vs_single_epsilon' % kind] = sum(
            1 for r in scored if ds_class(r['DS'], cfg) != ds_class(r['DS_single'], cfg))
        m['%s_ghets_qc_failed' % kind] = sum(r.get('ghets_qc_failed') or 0 for r in sel)
        frag = [r['fragments'] for r in scored]
        m['%s_fragments_median' % kind] = statistics.median(frag) if frag else float('nan')
        disc = [r['discordant_fraction'] for r in scored if r['fragments'] >= 3 and r['discordant_fraction'] is not None]
        m['%s_discordant_fraction_median' % kind] = statistics.median(disc) if disc else float('nan')
    return m


def write_qc_tsv(cfg, metrics):
    with open(cfg['output'] + '.dioscuri.qc.tsv', 'w', encoding='utf-8') as out:
        out.write('sample\tmetric\tvalue\n')
        for cell, m in metrics.items():
            for k, v in m.items():
                out.write('%s\t%s\t%s\n' % (cell, k, fmt(v)))


QC_INK, QC_INK2, QC_GRID = '#000000', '#000000', '#dddddd'      # all text black
# publication-style axes for every Dioscuri figure (QC report and docs/scripts): dark, slightly heavier axis lines
AXIS_INK, AXIS_LW = '#000000', 1.3
PLOT_RC = {'axes.linewidth': 1.3, 'axes.edgecolor': '#000000', 'xtick.major.width': 1.3, 'ytick.major.width': 1.3, 'xtick.minor.width': 0.8, 'ytick.minor.width': 0.8, 'xtick.major.size': 4, 'ytick.major.size': 4, 'xtick.color': '#000000', 'ytick.color': '#000000'}


def axis_style(ax):
    """Left / bottom axis lines and ticks in the shared publication style (top / right hidden)."""
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'):
        ax.spines[s].set_color(AXIS_INK)
        ax.spines[s].set_linewidth(AXIS_LW)
    ax.tick_params(color=AXIS_INK, width=AXIS_LW, length=4)
QC_COL = {'SNV': '#1f6fb2', 'indel': '#d95f02', 'model': '#1b9e77', 'single': '#7f7f7f', 'fixed': '#b0b0b0',
          'mate': '#e7298a', 'qc': '#e08214', 'excluded': '#bdbdbd'}
CLASS_COL = {'contradicted': '#c0392b', 'intermediate': '#e0a100', 'supported': '#2e8b57', 'unscored': '#9e9e9e'}
CLASS_FILL = {'contradicted': '#f6d5d1', 'intermediate': '#fbefc7', 'supported': '#d5ecd9'}
# COSMIC colours of the six substitution types
TYPE_COLOURS = ['#03BCEE', '#010101', '#E32926', '#CAC9C9', '#A1CE63', '#EBC6C4']
QC_MIN_BIN = 50               # minimum gHet pairs per plotted bin
QC_MIN_VARIANTS_BIN = 10      # minimum variants per plotted bin
SUPPORTED_ARTEFACT_COSINE = 0.9


def _qc_style(ax, grid='y'):
    if grid:
        ax.grid(axis=grid, color=QC_GRID, lw=0.6)
    ax.set_axisbelow(True)
    axis_style(ax)
    ax.tick_params(labelcolor=QC_INK2, labelsize=7.5)
    ax.xaxis.label.set_color(QC_INK)
    ax.yaxis.label.set_color(QC_INK)
    ax.xaxis.label.set_size(8.5)
    ax.yaxis.label.set_size(8.5)


def _qc_title(fig, cell, title, sub=None):
    fig.text(0.04, 0.955, title, fontsize=14, weight='bold', color=QC_INK, va='top')
    fig.text(0.96, 0.955, 'Dioscuri %s QC - %s' % (__version__, cell), fontsize=8.5, color=QC_INK2, va='top',
             ha='right')
    if sub:
        fig.text(0.04, 0.915, sub, fontsize=8.5, color=QC_INK2, va='top')


def _qc_footer(fig, text):
    fig.text(0.04, 0.02, text, fontsize=6.8, color=QC_INK2, va='bottom')


def _qc_empty(ax, text):
    ax.text(0.5, 0.5, text, ha='center', va='center', transform=ax.transAxes, fontsize=8.5, color='0.45')
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def _log1p10(x):
    return math.log10(1 + x)


def _ds_axis(ax, top, axis='x'):
    vals = [v for v in (0, 1, 3, 10, 30, 100, 300, 1000) if _log1p10(v) <= top]
    if axis == 'x':
        ax.set_xticks([_log1p10(v) for v in vals])
        ax.set_xticklabels([str(v) for v in vals])
    else:
        ax.set_yticks([_log1p10(v) for v in vals])
        ax.set_yticklabels([str(v) for v in vals])


def _class_bands(ax, cfg, top, axis='y'):
    lo, hi = _log1p10(cfg['qc_ds_low']), _log1p10(cfg['qc_ds_high'])
    span = ax.axhspan if axis == 'y' else ax.axvspan
    span(0, lo, color=CLASS_FILL['contradicted'], lw=0, zorder=0)
    span(lo, hi, color=CLASS_FILL['intermediate'], lw=0, zorder=0)
    span(hi, max(top, hi * 1.05), color=CLASS_FILL['supported'], lw=0, zorder=0)


def _wrap(text, width=96):
    import textwrap
    return '\n'.join(textwrap.fill(par, width) if par else '' for par in text.split('\n'))


def qc_warnings(cfg, m, eps, burden_cell, ps):
    """Plain-language warnings for the overview page."""
    out = []
    nz = eps['noise']
    if not nz['status'].startswith('mixture') and cfg['noise_model'] == 'mixture':
        out.append('Noise model: %s.' % nz['status'])
    if eps['phase_pairs_compared'] and eps['phase_agreement'] < 0.95:
        out.append('Read-based phase agrees with the phased VCF in only %.1f%% of gHet pairs.'
                   % (100 * eps['phase_agreement']))
    if eps['pairs_usable'] and nz['ghets_flagged'] > 0.05 * eps['pairs_usable']:
        out.append('Many gHets failed QC (%d; %d usable pairs): check the germline genotypes / copy number.'
                   % (nz['ghets_flagged'], eps['pairs_usable']))
    if burden_cell and burden_cell.get('fit_warning'):
        out.append('Burden: %s - the free-p fit is a diagnostic only; headline = pooled rate and p = 0.5 fit.'
                   % burden_cell['fit_warning'])
    if ps is not None:
        pr = ps['profiles']
        c = cosine(pr['supported'], pr['contradicted'])
        if c == c and c > SUPPORTED_ARTEFACT_COSINE:
            out.append('Supported and contradicted SNV profiles are similar (cosine %.2f): the supported set is '
                       'probably rich in artefacts.' % c)
        for name, _, cos, _ in ps['signatures']:
            if cos['supported'] == cos['supported'] and cos['supported'] > 0.85:
                out.append('Supported SNVs resemble the reference signature %s (cosine %.2f).'
                           % (name, cos['supported']))
        if ps['n']['supported'] < cfg['profile_min_variants']:
            out.append('Fewer than %d supported SNVs: artefact shares not estimated.' % cfg['profile_min_variants'])
    am = (eps.get('artefact') or {}).get('SNV') or {}
    if cfg.get('artefact_model') and 'prior' not in am:
        out.append('Artefact model not fitted: %s.' % am.get('status', 'no candidates'))
    elif 'prior' in am:
        if cfg.get('signature_check') and signature_check_collinear(cfg['signature_check']):
            out.append('Signature check: %s resembles the artefact signature (cosine > 0.8); leave it out of '
                       '--signature-check.' % ', '.join(n for n, _ in signature_check_collinear(cfg['signature_check'])))
        if not am['converged']:
            out.append('Artefact model EM did not converge (%d iterations).' % am['iterations'])
        c = am.get('purity') or 0.0
        if c >= ADMIXTURE_WARN:
            out.append('Possible admixture: about %.0f%% of the DNA seems to come from a cell without the somatic '
                       'mutations (ambient DNA, a partial doublet); true mutations show REF on their haplotype. '
                       'Accounted for in DS / P_artefact; check the cell.' % (100 * c))
        fdr = m.get('SNV_ds_high_expected_fdr', float('nan'))
        if fdr == fdr and fdr > 0.2:
            out.append('DS >= %g alone would have an expected FDR of %.2f in this cell: use the classes (per-cell FDR), '
                       'not a fixed DS threshold.' % (cfg['qc_ds_high'], fdr))
    if m.get('candidates_in_cnv_regions'):
        out.append('%d candidates lie in copy-number / LOH regions (--cnv-table): left out of the model fit; their '
                   'classes are less reliable.' % m['candidates_in_cnv_regions'])
    if m.get('SNV_scored', 0) == 0:
        out.append('No SNV could be scored (no informative gHet).')
    return out


def qc_page_overview(pdf, plt, cfg, cell, m, eps, rows, pair_rows, burden_cell, ps):
    nz = eps['noise']
    fig = plt.figure(figsize=(11.69, 8.27))
    _qc_title(fig, cell, 'Overview',
              _wrap('Somatic: %s   Germline: %s (gHets het in %s)   mate linkage %s, MAPQ >= %d, BQ >= %d, window %d '
                    'bp%s' % (os.path.basename(cfg['somatic']), os.path.basename(cfg['germline']),
                              cfg['ghet_sample'] or cell, 'on' if cfg['mate_linkage'] else 'off', cfg['min_mapq'],
                              cfg['min_bq'], cfg['max_insert'],
                              ', legacy (2.x) scoring' if cfg['legacy_scoring'] else ''), 120))
    line_h = 0.0215
    cursor = [0.87]

    def block(heading, body, colour=QC_INK, width=92):
        fig.text(0.04, cursor[0], heading, fontsize=10.5, weight='bold', color=colour, va='top')
        cursor[0] -= 0.03
        if body:
            text = _wrap(body, width)
            fig.text(0.04, cursor[0], text, fontsize=8.3, color=colour, va='top', linespacing=1.45)
            cursor[0] -= line_h * (text.count('\n') + 1)
        cursor[0] -= 0.012

    if nz['model'] == 'mixture':
        txt = ('Clean loci: epsilon = %s per fragment. Noisy loci (PTA chimeras, disturbed amplification): '
               'discordance q = %s. Share of noisy loci grows with depth and distance: %s at 8 fragments / 100 bp, '
               '%s at 20 / 150 bp, %s at 40 / 300 bp.' % (
                   fmt(nz['eps'], 3), fmt(nz['q'], 3), fmt(noise_w(nz, 8, 100), 2), fmt(noise_w(nz, 20, 150), 2),
                   fmt(noise_w(nz, 40, 300), 2)))
    else:
        txt = 'One epsilon for all loci: %s  [%s]' % (fmt(nz['eps'], 3), nz['status'])
    txt += ('\n%d of %d gHet pairs usable; %d gHets failed QC (discordant with most neighbours). For comparison: '
            'single pooled epsilon %s, fixed %s.' % (eps['pairs_usable'], eps['pairs_total'], nz['ghets_flagged'],
                                                     fmt(nz['eps_single'], 3), fmt(cfg['epsilon_fixed'], 3)))
    if eps['phase_pairs_compared']:
        txt += '\nRead-based phase vs phased VCF: %.1f%% agreement over %d pairs.' % (
            100 * eps['phase_agreement'], eps['phase_pairs_compared'])
    block('Background discordance', txt)
    # classes table
    fig.text(0.04, cursor[0], 'Dioscuri classes (supported: expected FDR <= %s per cell; contradicted: DS < %s)' % (
        fmt(cfg['max_fdr']), fmt(cfg['qc_ds_low'])), fontsize=10.5, weight='bold', color=QC_INK, va='top')
    cursor[0] -= 0.035
    head = ['', 'eligible', 'scored', 'contradicted', 'intermediate', 'supported', 'changed*']
    cols_x = [0.04, 0.11, 0.17, 0.23, 0.32, 0.41, 0.49]
    for x, h in zip(cols_x, head):
        fig.text(x, cursor[0], h, fontsize=8, color=QC_INK2, weight='bold', va='top')
    for i, kind in enumerate(('all', 'SNV', 'indel')):
        vals = [kind, m['%s_eligible' % kind], m['%s_scored' % kind], m['%s_contradicted' % kind],
                m['%s_intermediate' % kind], m['%s_supported' % kind], m['%s_class_changed_vs_single_epsilon' % kind]]
        for j, (x, v) in enumerate(zip(cols_x, vals)):
            fig.text(x, cursor[0] - 0.025 * (i + 1), str(v), fontsize=8.5, va='top',
                     color=CLASS_COL[head[j]] if j in (3, 4, 5) else QC_INK)
    cursor[0] -= 0.025 * 4 + 0.02
    if burden_cell:
        b = burden_cell
        btxt = ('Pooled rate, composite coverage >= %d: %s (95%% %s - %s). LiRA fit, p = 0.5: %s.\n'
                'Weighted by 1 - P_artefact (learned artefact model): %s (95%% %s - %s).\n'
                'Diagnostic: fit with p free %s (p = %s)%s' % (
                    cfg['burden_min_c'], fmt(b['burden_pooled'], 4), fmt(b['burden_pooled_low'], 4),
                    fmt(b['burden_pooled_high'], 4), fmt(b['burden_fit05'], 4), fmt(b.get('burden_posterior'), 4),
                    fmt(b.get('burden_posterior_low'), 4), fmt(b.get('burden_posterior_high'), 4),
                    fmt(b['burden_fit'], 4),
                    fmt(b['fit'][2], 2) if b['fit'] else 'NA', ' - ' + b['fit_warning'] if b['fit_warning'] else ''))
    else:
        btxt = 'not estimated (run with --burden)'
    block('Mutation burden (autosomal SNVs per diploid genome, linked reads)', btxt)
    snv_am = (eps.get('artefact') or {}).get('SNV') or {}
    if 'prior' in snv_am:
        atxt = ('Artefact prior %.2f, mean phi %.2f (%d candidate SNVs); purity: admixture %.0f%%. Expected true among '
                'them: %.0f. Supported (expected FDR <= %g): %d SNVs, P_artefact <= %s, expected FDR %s. For comparison '
                'DS >= %g: expected FDR %s. FDRs are model-based (artefacts on all copies of their haplotype are not '
                'seen).' % (
                    snv_am['prior'], snv_am['mean_phi'], snv_am['n_fit'], 100 * (snv_am.get('purity') or 0),
                    m['SNV_expected_true_among_scored_candidates'], cfg['max_fdr'], m['SNV_supported'],
                    fmt(m['SNV_fdr_threshold'], 3), fmt(m['SNV_supported_expected_fdr'], 2), cfg['qc_ds_high'],
                    fmt(m['SNV_ds_high_expected_fdr'], 2)))
    else:
        atxt = 'not fitted: %s' % snv_am.get('status', 'disabled (--no-artefact-model, legacy or no pooling)')
    if snv_am.get('context'):
        atxt += ' Classes from the %s prior (context priors: %s).' % (snv_am.get('prior_used'),
                                                                      context_prior_text(snv_am['context']))
    block('Learned artefact model', atxt)
    if ps is not None:
        pr = ps['profiles']
        ptxt = ('Cosine supported vs contradicted %s (n %d / %d); indicative artefact share of the unscored %s.' % (
            fmt(cosine(pr['supported'], pr['contradicted']), 3), ps['n']['supported'], ps['n']['contradicted'],
            fmt(ps['share_unscored'][0], 2)))
        top = sorted(ps['signatures'], key=lambda x: -(x[2]['contradicted'] if x[2]['contradicted'] == x[2][
            'contradicted'] else -1))
        for name, _, cos, _ in top[:3]:
            ptxt += '\n%s: cosine supported %s, contradicted %s, unscored %s' % (
                name, fmt(cos['supported'], 2), fmt(cos['contradicted'], 2), fmt(cos['unscored'], 2))
        if len(top) > 3:
            ptxt += '\n(%d more signatures on the signatures page)' % (len(top) - 3)
    else:
        ptxt = 'not available (run with --reference)'
    block('SNV profiles', ptxt)
    # right: calibration by depth, then the warnings
    ax = fig.add_axes([0.66, 0.56, 0.3, 0.3])
    cal = noise_calibration(pair_rows, cfg, nz, 'depth', QC_MIN_BIN)
    _calibration_axes(ax, cal, nz, cfg, 'Fragments linking the gHet pair')
    ax.set_title('Discordance by depth: observed vs model', fontsize=9, color=QC_INK, loc='left')
    warns = qc_warnings(cfg, m, eps, burden_cell, ps)
    fig.text(0.62, 0.43, 'Warnings' if warns else 'Warnings: none', fontsize=10.5, weight='bold', va='top',
             color='#b03a2e' if warns else QC_INK)
    if warns:
        fig.text(0.62, 0.40, '\n'.join(_wrap('- ' + wt, 62) for wt in warns[:8]), fontsize=8, va='top',
                 color='#b03a2e', linespacing=1.45)
    _qc_footer(fig, 'Classes and thresholds: --qc-ds-low / --qc-ds-high. * changed = class differs from the score with '
                    'one pooled epsilon per cell (DS_single_epsilon).')
    pdf.savefig(fig)
    plt.close(fig)


def _calibration_axes(ax, cal, nz, cfg, xlabel, log_x=False):
    if not cal:
        _qc_empty(ax, 'fewer than %d usable gHet pairs per bin' % QC_MIN_BIN)
        return
    xs = list(range(len(cal)))
    obs = [c[5] for c in cal]
    ax.errorbar(xs, obs, yerr=[[o - c[6] for o, c in zip(obs, cal)], [c[7] - o for o, c in zip(obs, cal)]],
                fmt='o', color=QC_INK, ms=4.5, lw=1, capsize=2, label='observed (95% CI)', zorder=3)
    if nz['model'] == 'mixture':
        ax.plot(xs, [c[8] for c in cal], color=QC_COL['model'], lw=2, label='noise model', zorder=2)
    ax.axhline(nz['eps_single'], color=QC_COL['single'], ls='--', lw=1, label='single pooled eps')
    ax.axhline(cfg['epsilon_fixed'], color=QC_COL['fixed'], ls=':', lw=1, label='fixed eps')
    ax.set_xticks(xs)
    ax.set_xticklabels(['%s\nn=%d' % (c[0], c[2]) for c in cal], fontsize=6.5)
    top = max(max(c[7] for c in cal), nz['eps_single']) * 1.12
    ax.set_ylim(0, top)
    ax.set_xlabel(xlabel)
    ax.set_ylabel('Discordant fragments per fragment')
    ax.legend(fontsize=6.5, frameon=False, loc='center left')
    _qc_style(ax)


def qc_page_noise(pdf, plt, cfg, cell, eps, pair_rows):
    nz = eps['noise']
    fig = plt.figure(figsize=(11.69, 8.27))
    _qc_title(fig, cell, 'Background discordance: gHet QC and the noise model',
              'Germline het pairs linked by the same fragments: every fragment should show the alleles of one '
              'haplotype. Discordant fragments = noise a true mutation would also show.')
    flags = nz['flags']
    groups = {'usable': [], 'qc': [], 'excluded': []}
    for row in pair_rows:
        status, total, minor, _ = classify_pair(row, cfg)
        if status == 'high_discordance':
            groups['excluded'].append(minor / total)
        elif status == 'usable':
            bad = (row[0], row[1] - 1) in flags or (row[0], row[2] - 1) in flags
            groups['qc' if bad else 'usable'].append(minor / total)
    ax = fig.add_axes([0.06, 0.53, 0.38, 0.32])
    if any(groups.values()):
        bins_d = [i / 40 for i in range(21)]
        ax.hist([groups['usable'], groups['qc'], groups['excluded']], bins=bins_d, stacked=True,
                color=[QC_COL['model'], QC_COL['qc'], QC_COL['excluded']],
                label=['usable', 'involves a gHet that failed QC', 'excluded (minor fraction > %s)'
                       % fmt(cfg['epsilon_max_pair_discordance'])])
        ax.set_yscale('log')
        ax.legend(fontsize=7, frameon=False)
    else:
        _qc_empty(ax, 'no gHet pairs with >= %d fragments' % cfg['epsilon_min_fragments'])
    ax.set_xlabel('Minor-combination fraction per gHet pair')
    ax.set_ylabel('Pairs')
    _qc_style(ax)
    ax.set_title('Pairs by discordance', fontsize=9, color=QC_INK, loc='left')
    ax = fig.add_axes([0.56, 0.53, 0.38, 0.32])
    _calibration_axes(ax, noise_calibration(pair_rows, cfg, nz, 'depth', QC_MIN_BIN), nz, cfg,
                      'Fragments linking the pair (depth)')
    ax.set_title('Discordance by depth (pairs after gHet QC)', fontsize=9, color=QC_INK, loc='left')
    ax = fig.add_axes([0.06, 0.1, 0.38, 0.32])
    _calibration_axes(ax, noise_calibration(pair_rows, cfg, nz, 'distance', QC_MIN_BIN), nz, cfg,
                      'Distance between the gHets (bp)')
    ax.set_title('Discordance by distance (pairs after gHet QC)', fontsize=9, color=QC_INK, loc='left')
    ax = fig.add_axes([0.56, 0.1, 0.38, 0.32])
    if nz['model'] == 'mixture':
        ns = list(range(2, 61))
        cols = ['#c7e9c0', '#74c476', '#31a354', '#006d2c']
        for d, colr in zip((100, 200, 300, 400), cols):
            ax.plot(ns, [noise_w(nz, n, d) for n in ns], color=colr, lw=2, label='%d bp' % d)
        caps = nz.get('caps') or (NOISE_DEPTH_CAP, NOISE_DIST_CAP)
        ax.axvline(caps[0], color=QC_INK2, ls=':', lw=0.8)
        ax.text(caps[0], 0.98, ' depth cap %d' % caps[0], transform=ax.get_xaxis_transform(), fontsize=6.5,
                color=QC_INK2, va='top')
        ax.set_ylim(0, 1)
        ax.legend(fontsize=7, frameon=False, title='link distance', title_fontsize=7)
        ax.set_xlabel('Fragments at the locus (depth)')
        ax.set_ylabel('Share of noisy loci w')
        _qc_style(ax)
        ax.set_title('Fitted share of noisy loci (discordance q = %s there)' % fmt(nz['q'], 3), fontsize=9,
                     color=QC_INK, loc='left')
    else:
        _qc_empty(ax, 'no noise mixture (%s)' % nz['status'])
    _qc_footer(fig, 'Model: P(k discordant of n) = (1 - w) Bin(k; n, eps) + w Bin(k; n, q), logit w = a + b ln(depth) + '
                    'c distance, fitted by EM on usable pairs without QC-failed gHets\n(features capped at the pairs\' '
                    '99th percentiles). Bins with < %d pairs not shown.' % QC_MIN_BIN)
    pdf.savefig(fig)
    plt.close(fig)


def qc_page_impact(pdf, plt, cfg, cell, eps, scored):
    nz = eps['noise']
    fig = plt.figure(figsize=(11.69, 8.27))
    _qc_title(fig, cell, 'Impact of the noise model on the scores',
              'DS with the noise model (as written) vs DS with one pooled epsilon per cell (DS_single_epsilon) and '
              'with the fixed epsilon %s.' % fmt(cfg['epsilon_fixed'], 3))
    ax = fig.add_axes([0.06, 0.53, 0.38, 0.32])
    if scored:
        top = max(_log1p10(max(r['DS'] for r in scored)), _log1p10(max(r['DS_single'] for r in scored))) + 0.1
        _class_bands(ax, cfg, top)
        for kind in ('SNV', 'indel'):
            sel = [r for r in scored if r['kind'] == kind]
            ax.scatter([_log1p10(r['DS_single']) for r in sel], [_log1p10(r['DS']) for r in sel], s=9, alpha=0.6,
                       color=QC_COL[kind], label=kind, edgecolor='none', zorder=3)
        ax.plot([0, top], [0, top], color='0.6', lw=0.8, zorder=2)
        ax.set_xlim(0, top)
        ax.set_ylim(0, top)
        _ds_axis(ax, top, 'x')
        _ds_axis(ax, top, 'y')
        ax.legend(fontsize=7, frameon=False)
    else:
        _qc_empty(ax, 'no scored variants')
    ax.set_xlabel('DS, single pooled epsilon (%s)' % fmt(nz['eps_single'], 3))
    ax.set_ylabel('DS, noise model')
    _qc_style(ax, None)
    ax.set_title('Per variant (background: classes of the noise-model DS)', fontsize=9, color=QC_INK, loc='left')
    # class counts under the three noise settings
    ax = fig.add_axes([0.56, 0.53, 0.38, 0.32])
    classes = ['contradicted', 'intermediate', 'supported']
    settings = [('fixed %s' % fmt(cfg['epsilon_fixed'], 3), 'DS_fixed'),
                ('single %s' % fmt(nz['eps_single'], 3), 'DS_single'), ('noise model', 'DS')]
    width = 0.26
    for j, (lab, key) in enumerate(settings):
        counts = [sum(1 for r in scored if ds_class(r[key], cfg) == c) for c in classes]
        xs = [i + (j - 1) * width for i in range(3)]
        ax.bar(xs, counts, width=width * 0.92, color=[CLASS_COL[c] for c in classes],
               alpha=[0.35, 0.65, 1.0][j], edgecolor='white')
        for x, v in zip(xs, counts):
            ax.text(x, v, str(v), fontsize=6.5, ha='center', va='bottom', color=QC_INK2)
            ax.text(x, -0.02, lab.split()[0], transform=ax.get_xaxis_transform(), fontsize=6, ha='center',
                    va='top', color=QC_INK2, rotation=0)
    ax.set_xticks(range(3))
    ax.set_xticklabels(classes, fontsize=8)
    ax.tick_params(axis='x', pad=12)
    ax.set_ylabel('Variants')
    _qc_style(ax)
    ax.set_title('Class counts: fixed / single / noise model (light to dark)', fontsize=9, color=QC_INK, loc='left')
    # score curves at a shallow and a deep locus
    ax = fig.add_axes([0.06, 0.1, 0.38, 0.32])
    ns = list(range(1, 31))
    phi = cfg['artefact_fraction']
    for k_disc, colr in ((0, '#1b9e77'), (1, '#d95f02'), (2, '#7570b3')):
        ax.plot(ns, [_log1p10(ds_haplotype(n, k_disc, 0, 0, nz['eps'], phi, noise_w(nz, n + k_disc, 150), nz['q']))
                     for n in ns], color=colr, lw=2, label='%d REF, noise model' % k_disc)
        ax.plot(ns, [_log1p10(ds_haplotype(n, k_disc, 0, 0, nz['eps_single'], phi)) for n in ns], color=colr,
                ls=':', lw=1.3, label='%d REF, single eps' % k_disc)
    top = ax.get_ylim()[1]
    _class_bands(ax, cfg, top)
    ax.set_xlim(1, 30)
    ax.set_ylim(0, top)
    _ds_axis(ax, top, 'y')
    ax.set_xlabel('ALT fragments on the mutated haplotype (one block, 150 bp; depth = ALT + REF)')
    ax.set_ylabel('DS')
    ax.legend(fontsize=6.5, frameon=False, ncol=2)
    _qc_style(ax)
    ax.set_title('Score vs evidence: noise model vs single epsilon', fontsize=9, color=QC_INK, loc='left')
    # DS vs informative fragments, coloured by the noisy-locus share
    ax = fig.add_axes([0.56, 0.1, 0.38, 0.32])
    sel = [r for r in scored if r.get('noise_w') is not None]
    if sel:
        top = _log1p10(max(r['DS'] for r in sel)) + 0.1
        _class_bands(ax, cfg, top)
        sc = ax.scatter([r['fragments'] for r in sel], [_log1p10(r['DS']) for r in sel], s=10,
                        c=[r['noise_w'] for r in sel], cmap='viridis', vmin=0, edgecolor='none', zorder=3)
        cb = fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.01)
        cb.set_label('share of noisy loci w', fontsize=7)
        cb.ax.tick_params(labelsize=6.5)
        ax.set_ylim(0, top)
        _ds_axis(ax, top, 'y')
    else:
        _qc_empty(ax, 'no variants scored with the noise model')
    ax.set_xlabel('Informative fragments')
    ax.set_ylabel('DS, noise model')
    _qc_style(ax, None)
    ax.set_title('DS vs depth', fontsize=9, color=QC_INK, loc='left')
    _qc_footer(fig, 'Curves: dioscuri.ds_haplotype with the cell\'s parameters; the noise-model curves use w at the '
                    'curve\'s depth and 150 bp.')
    pdf.savefig(fig)
    plt.close(fig)


def qc_page_scores(pdf, plt, cfg, cell, scored):
    fig = plt.figure(figsize=(11.69, 8.27))
    _qc_title(fig, cell, 'Dioscuri scores', 'Background bands: contradicted / intermediate / supported.')
    ax = fig.add_axes([0.06, 0.53, 0.38, 0.32])
    if scored:
        top = _log1p10(max(r['DS'] for r in scored)) + 0.1
        hb = [i / 10 for i in range(0, int(10 * top) + 2)]
        _class_bands(ax, cfg, top, 'x')
        ax.hist([[_log1p10(r['DS']) for r in scored if r['kind'] == k] for k in ('SNV', 'indel')], bins=hb,
                stacked=True, color=[QC_COL['SNV'], QC_COL['indel']], label=['SNV', 'indel'], zorder=3)
        ax.set_xlim(0, top)
        _ds_axis(ax, top)
        ax.legend(fontsize=7, frameon=False)
    else:
        _qc_empty(ax, 'no scored variants')
    ax.set_xlabel('DS (log scale)')
    ax.set_ylabel('Variants')
    _qc_style(ax)
    ax = fig.add_axes([0.56, 0.53, 0.38, 0.32])
    sel = [r for r in scored if r['vaf'] is not None]
    if sel:
        top = _log1p10(max(r['DS'] for r in sel)) + 0.1
        _class_bands(ax, cfg, top)
        for kind in ('SNV', 'indel'):
            s2 = [r for r in sel if r['kind'] == kind]
            ax.scatter([r['vaf'] for r in s2], [_log1p10(r['DS']) for r in s2], s=9, alpha=0.6, color=QC_COL[kind],
                       label=kind, edgecolor='none', zorder=3)
        ax.set_ylim(0, top)
        _ds_axis(ax, top, 'y')
        ax.legend(fontsize=7, frameon=False)
    else:
        _qc_empty(ax, 'no VAF (FORMAT/AD) available')
    ax.set_xlabel('VAF in the cell')
    ax.set_ylabel('DS')
    _qc_style(ax, None)
    ax = fig.add_axes([0.06, 0.1, 0.38, 0.32])
    if scored:
        top = _log1p10(max(r['DS'] for r in scored)) + 0.1
        _class_bands(ax, cfg, top)
        ax.scatter([r['fragments'] for r in scored], [_log1p10(r['DS']) for r in scored], s=9, alpha=0.6,
                   c=[QC_COL[r['kind']] for r in scored], edgecolor='none', zorder=3)
        ax.set_ylim(0, top)
        _ds_axis(ax, top, 'y')
    else:
        _qc_empty(ax, 'no scored variants')
    ax.set_xlabel('Informative fragments')
    ax.set_ylabel('DS')
    _qc_style(ax, None)
    ax = fig.add_axes([0.56, 0.1, 0.38, 0.32])
    disc = [r['discordant_fraction'] for r in scored if r['fragments'] >= 3 and r['discordant_fraction'] is not None]
    if disc:
        ax.hist(disc, bins=[i / 40 for i in range(21)], color=QC_COL['SNV'])
        for x, lab in ((0.0, 'true'), (0.25, 'early amplification'), (0.5, 'lesion')):
            ax.axvline(x, color=QC_INK2, ls=':', lw=0.8)
            ax.text(min(x + 0.006, 0.44), 0.97, lab, transform=ax.get_xaxis_transform(), fontsize=6.8, va='top',
                    color=QC_INK2, bbox=dict(facecolor='white', edgecolor='none', pad=1, alpha=0.85))
        ax.set_xlim(-0.01, 0.52)
    else:
        _qc_empty(ax, 'no variants with >= 3 informative fragments')
    ax.set_xlabel('Discordant fraction per variant (REF / all fragments on the mutated haplotype; >= 3 fragments)')
    ax.set_ylabel('Variants')
    _qc_style(ax)
    _qc_footer(fig, 'Dotted lines: LiRA\'s expectations for a true mutation (0), an early-amplification artefact (0.25) '
                    'and a lesion-derived artefact (0.5).')
    pdf.savefig(fig)
    plt.close(fig)


def qc_page_informativeness(pdf, plt, cfg, cell, rows, scored, qc_rows_cell):
    fig = plt.figure(figsize=(11.69, 8.27))
    _qc_title(fig, cell, 'Informativeness', 'Which candidates can be scored, and with how much evidence.')
    ax = fig.add_axes([0.06, 0.53, 0.38, 0.32])
    edges = [0, 50, 100, 150, 200, 300, 400, 500, 750, 1001]
    pts = []
    for a, b in zip(edges[:-1], edges[1:]):
        sel = [r for r in rows if r['nearest_ghet'] is not None and a <= r['nearest_ghet'] < b]
        if len(sel) >= QC_MIN_VARIANTS_BIN:
            pts.append(((a + b) / 2, sum(1 for r in sel if r['DS'] is not None) / len(sel),
                        sum(1 for r in sel if r['same_read_fragments'] > 0) / len(sel), len(sel)))
    if pts:
        ax.plot([p[0] for p in pts], [p[1] for p in pts], 'o-', color=QC_COL['mate'],
                label='scored (with mate linkage)' if cfg['mate_linkage'] else 'scored')
        ax.plot([p[0] for p in pts], [p[2] for p in pts], 's--', color=QC_COL['SNV'],
                label='scorable on the same read only')
        for p in pts:
            ax.text(p[0], 1.03, 'n=%d' % p[3], fontsize=5.8, color=QC_INK2, ha='center', va='bottom', rotation=90)
        ax.set_ylim(0, 1.16)
        ax.legend(fontsize=7, frameon=False, loc='center right')
    else:
        _qc_empty(ax, 'no eligible variants')
    ax.set_xlabel('Distance to the nearest gHet (bp)')
    ax.set_ylabel('Fraction of eligible variants')
    _qc_style(ax)
    ax = fig.add_axes([0.56, 0.53, 0.38, 0.32])
    if scored:
        cap = 40
        hb = [x - 0.5 for x in range(0, cap + 2)]
        ax.hist([[min(r['same_read_fragments'], cap) for r in scored],
                 [min(r['mate_only_fragments'], cap) for r in scored]], bins=hb,
                color=[QC_COL['SNV'], QC_COL['mate']], label=['same read', 'mate only'])
        ax.set_xlim(-0.8, cap + 0.8)
        ax.legend(fontsize=7, frameon=False)
    else:
        _qc_empty(ax, 'no scored variants')
    ax.set_xlabel('Informative fragments per scored variant (40 = 40+)')
    ax.set_ylabel('Variants')
    _qc_style(ax)
    ax = fig.add_axes([0.06, 0.1, 0.38, 0.32])
    per_chrom = collections.OrderedDict()
    for chrom, _, r in qc_rows_cell:
        c = per_chrom.setdefault(chrom, [0, 0])
        c[0] += 1
        c[1] += int(r['DS'] is not None)
    if per_chrom:
        names = list(per_chrom)
        ax.bar(range(len(names)), [per_chrom[n][0] for n in names], color='0.82', label='eligible')
        ax.bar(range(len(names)), [per_chrom[n][1] for n in names], color=QC_COL['model'], label='scored')
        ax.set_xticks(range(len(names)))
        ax.set_xticklabels(names, rotation=90, fontsize=6)
        ax.legend(fontsize=7, frameon=False)
    else:
        _qc_empty(ax, 'no eligible variants')
    ax.set_ylabel('Variants')
    _qc_style(ax)
    ax = fig.add_axes([0.56, 0.1, 0.38, 0.32])
    if scored:
        vals = [min(r['ghets_informative'], 10) for r in scored]
        ax.bar(range(1, 11), [vals.count(i) for i in range(1, 11)], color=QC_COL['SNV'], width=0.75)
        ax.set_xticks(range(1, 11))
        ax.set_xticklabels([str(i) for i in range(1, 10)] + ['10+'])
        qcf = sum(r.get('ghets_qc_failed') or 0 for r in rows)
        ax.text(0.98, 0.95, '%d linked gHets failed QC' % qcf, transform=ax.transAxes, ha='right', va='top',
                fontsize=7.5, color=QC_INK2)
    else:
        _qc_empty(ax, 'no scored variants')
    ax.set_xlabel('Informative gHets per scored variant')
    ax.set_ylabel('Variants')
    _qc_style(ax)
    _qc_footer(fig, 'Distance bins with fewer than %d variants are not shown.' % QC_MIN_VARIANTS_BIN)
    pdf.savefig(fig)
    plt.close(fig)


def qc_page_profiles(pdf, plt, cfg, cell, ps):
    lo_thr, hi_thr = cfg['qc_ds_low'], cfg['qc_ds_high']
    fig = plt.figure(figsize=(11.69, 8.27))
    _qc_title(fig, cell, '96-channel profiles of the candidate SNVs by Dioscuri class',
              'Same y-axis in every panel. Expected if Dioscuri separates artefacts from true mutations: contradicted '
              'and supported differ, unscored resembles a mix of both.')
    ymax = max((max(p) for p in (ps['profiles'][c] for c in PROFILE_CLASSES) if p), default=0.1) * 1.1
    labels = {'supported': 'supported (DS >= %s)' % fmt(hi_thr),
              'contradicted': 'contradicted (DS < %s, >= %d fragments)' % (fmt(lo_thr), cfg['profile_min_fragments']),
              'unscored': 'unscored (no informative gHet)', 'all candidates': 'all candidate SNVs'}
    for k, cls in enumerate(PROFILE_CLASSES):
        ax = fig.add_axes([0.06, 0.7 - k * 0.165, 0.9, 0.13])
        prof = ps['profiles'][cls]
        if prof is None:
            _qc_empty(ax, '%s: no SNVs' % cls)
            continue
        ax.bar(range(96), prof, color=[TYPE_COLOURS[i // 16] for i in range(96)], width=0.8)
        ax.set_xlim(-0.6, 95.6)
        ax.set_ylim(0, ymax)
        ax.set_xticks([])
        ax.set_ylabel('Fraction')
        ax.text(0.005, 0.95, '%s, n = %d' % (labels[cls], ps['n'][cls]), transform=ax.transAxes, fontsize=8,
                va='top', color=QC_INK)
        _qc_style(ax)
        if k == 0:
            for t, name in enumerate(SBS_TYPES):
                ax.text(t * 16 + 7.5, 1.04, name, transform=ax.get_xaxis_transform(), ha='center', fontsize=8.5,
                        color=TYPE_COLOURS[t] if t != 3 else '#8c8c8c', weight='bold')
    pr = ps['profiles']
    lines = ['cosine: supported vs contradicted %s; unscored vs contradicted %s; unscored vs supported %s; supported '
             'noise model vs fixed eps %s' % (
                 fmt(cosine(pr['supported'], pr['contradicted']), 3), fmt(cosine(pr['unscored'], pr['contradicted']), 3),
                 fmt(cosine(pr['unscored'], pr['supported']), 3),
                 fmt(cosine(pr['supported'], pr['supported (fixed eps)']), 3))]
    for target in ('unscored', 'all candidates'):
        w, fit = ps['share_' + target]
        lines.append('indicative artefact share of %s: %s (profile = w x contradicted + (1 - w) x supported; fit '
                     'cosine %s)' % (target, fmt(w, 3), fmt(fit, 3)))
    lines.append('excluded SNVs: %d not candidates (FILTER/FT or known population variants), %d REF differs from the '
                 'FASTA, %d no context' % (ps['non_candidate'], ps['mismatch'], ps['no_context']))
    fig.text(0.06, 0.06, '\n'.join(lines), fontsize=7.5, color=QC_INK, va='bottom', linespacing=1.5)
    pdf.savefig(fig)
    plt.close(fig)


SIGNATURES_PER_PAGE = 10


def qc_page_signatures(pdf, plt, cfg, cell, ps):
    """Reference signatures and their cosine with each class; SIGNATURES_PER_PAGE signatures per page."""
    sigs = ps['signatures']
    pages = [sigs[i:i + SIGNATURES_PER_PAGE] for i in range(0, len(sigs), SIGNATURES_PER_PAGE)] or [[]]
    ymax = max((max(s) for _, s, _, _ in sigs), default=0.1) * 1.1
    for page_no, chunk in enumerate(pages, 1):
        fig = plt.figure(figsize=(11.69, 8.27))
        _qc_title(fig, cell, 'Dioscuri classes vs reference signatures' +
                  (' (%d/%d)' % (page_no, len(pages)) if len(pages) > 1 else ''),
                  '%s; same y-axis in every panel.' % os.path.basename(cfg['signatures_path']))
        ncol = 2
        nrow = (len(chunk) + 1) // 2
        h = 0.48 / max(nrow, 1)
        for i, (name, sig, _, _) in enumerate(chunk):
            ax = fig.add_axes([0.06 + (i % ncol) * 0.46, 0.84 - (i // ncol + 1) * h, 0.42, h * 0.72])
            ax.bar(range(96), sig, color=[TYPE_COLOURS[j // 16] for j in range(96)], width=0.8)
            ax.set_xlim(-0.6, 95.6)
            ax.set_ylim(0, ymax)
            ax.set_xticks([])
            ax.set_title(name, fontsize=8, loc='left', color=QC_INK)
            _qc_style(ax)
        classes = list(PROFILE_CLASSES)
        y = 0.3
        head = ['signature'] + ['%s (%d)' % (c.replace('all candidates', 'all'), ps['n'][c]) for c in classes] + \
               ['artefact share of unscored', 'fit cosine']
        xs = [0.06, 0.22, 0.34, 0.46, 0.58, 0.7, 0.86]
        for x, t in zip(xs, head):
            fig.text(x, y, t, fontsize=7.8, weight='bold', color=QC_INK2)
        for i, (name, _, cos, (w, fit)) in enumerate(chunk):
            vals = [name[:22]] + [fmt(cos[c], 3) for c in classes] + [fmt(w, 3), fmt(fit, 3)]
            for x, t in zip(xs, vals):
                fig.text(x, y - 0.025 * (i + 1), t, fontsize=7.8, color=QC_INK)
        _qc_footer(fig, 'Cosine similarity of each Dioscuri class with each signature. Artefact share of unscored: '
                        'least-squares w with unscored ~ w x signature + (1 - w) x supported (indicative).')
        pdf.savefig(fig)
        plt.close(fig)


POSTERIOR_BANDS = ((0.0, 0.2), (0.2, 0.5), (0.5, 0.9), (0.9, 0.99), (0.99, 1.0001))


def nnls(columns, target, iters=3000, tol=1e-12):
    """Non-negative least squares (coordinate descent): weights w >= 0 minimising |sum_j w_j columns[j] - target|."""
    k = len(columns)
    g = [[sum(a * b for a, b in zip(columns[i], columns[j])) for j in range(k)] for i in range(k)]
    h = [sum(a * b for a, b in zip(columns[i], target)) for i in range(k)]
    w = [0.0] * k
    for _ in range(iters):
        delta = 0.0
        for i in range(k):
            if g[i][i] <= 0:
                continue
            new = max(0.0, w[i] + (h[i] - sum(g[i][j] * w[j] for j in range(k))) / g[i][i])
            delta = max(delta, abs(new - w[i]))
            w[i] = new
        if delta < tol:
            break
    return w


def signature_fit_share(profile, artefact, trues):
    """(artefact share = artefact weight / all weights, cosine of the fit) for a normalised 96-channel profile."""
    if profile is None:
        return float('nan'), float('nan')
    cols = [artefact] + list(trues)
    w = nnls(cols, profile)
    tot = sum(w)
    if tot <= 0:
        return float('nan'), float('nan')
    fit = [sum(wj * c[i] for wj, c in zip(w, cols)) for i in range(96)]
    return w[0] / tot, cosine(profile, fit)


def signature_check_collinear(chk, limit=0.8):
    """True signatures with cosine > limit to the artefact signature: [(name, cosine)]."""
    return [(n, cosine(chk['artefact'][1], sig)) for n, sig in chk['true'] if cosine(chk['artefact'][1], sig) > limit]


def signature_check_bands(cfg, rows):
    """Per P_artefact band of scored candidate SNVs: (label, n, mean P_artefact, signature artefact share, fit cosine)
    with the --signature-check profiles (NNLS: artefact + true signatures); None without them or --reference."""
    chk = cfg.get('signature_check')
    if not chk or not cfg.get('reference'):
        return None
    art = chk['artefact'][1]
    trues = [sig for _, sig in chk['true']]
    idx = {c: i for i, c in enumerate(SBS96)}
    out = []
    # always the single-prior values: the context priors already use the substitution, so would not be independent
    key = 'P_artefact_single' if any('P_artefact_single' in r for r in rows) else 'P_artefact'
    for lo, hi in POSTERIOR_BANDS:
        sel = [r for r in rows if r['kind'] == 'SNV' and r.get('candidate') and r.get(key) is not None
               and lo <= r[key] < hi and r.get('context') in idx]
        counts = [0] * 96
        for r in sel:
            counts[idx[r['context']]] += 1
        share, fit = signature_fit_share(normalise(counts), art, trues) if sel else (float('nan'), float('nan'))
        label = '%g-%g' % (lo, min(hi, 1.0))
        out.append((label, len(sel), statistics.mean(r[key] for r in sel) if sel else float('nan'),
                    share, fit))
    return out


def qc_page_artefact(pdf, plt, cfg, cell, m, eps, rows):
    models = eps.get('artefact') or {}
    snv = models.get('SNV') or {}
    fig = plt.figure(figsize=(11.69, 8.27))
    _qc_title(fig, cell, 'Learned artefact model',
              _wrap('Each candidate is a true mutation (ALT on every copy of its haplotype, noise model) or a PTA '
                    'artefact on a fraction phi of the copies, phi drawn from a distribution learned per cell together '
                    'with the share of artefacts (EM over the scored candidates). P_artefact = posterior probability '
                    'of an artefact.', 150))
    if 'prior' not in snv:
        ax = fig.add_axes([0.07, 0.3, 0.86, 0.5])
        ax.axis('off')
        _qc_empty(ax, 'SNV model not fitted: %s' % snv.get('status', 'disabled'))
        pdf.savefig(fig)
        plt.close(fig)
        return
    sel = [r for r in rows if r['kind'] == 'SNV' and r.get('candidate') and r.get('P_artefact') is not None]
    # A: phi distribution
    ax = fig.add_axes([0.06, 0.53, 0.26, 0.3])
    phis = snv['phis']
    width = 0.4 * min(b - a for a, b in zip(phis, phis[1:])) if len(phis) > 1 else 0.04
    ind = models.get('indel') or {}
    own_indel = ind.get('source') == 'indel' and 'weights' in ind
    shift = width / 2 if own_indel else 0
    ax.bar([x - shift for x in phis], snv['weights'], width=width, color=QC_COL['SNV'],
           label='SNV (%d)' % snv['n_fit'])
    if own_indel:
        ax.bar([x + shift for x in phis], ind['weights'], width=width, color=QC_COL['indel'],
               label='indel (%d)' % ind['n_fit'])
    ax.axvline(cfg['artefact_fraction'], color=QC_INK2, ls='--', lw=1, label='phi in DS (%g)' % cfg['artefact_fraction'])
    ax.set_xlim(0, 1)
    ax.set_xlabel('Artefact fraction phi (share of the haplotype\'s copies with ALT)')
    ax.set_ylabel('Share of artefacts')
    ax.legend(fontsize=7, frameon=False, loc='upper right')
    _qc_style(ax)
    ax.set_title('A. Learned phi distribution', fontsize=9.5, color=QC_INK, loc='left', weight='bold')
    # B: posterior by DS class
    ax = fig.add_axes([0.39, 0.53, 0.26, 0.3])
    hb = [i / 20 for i in range(21)]
    classes = ('contradicted', 'intermediate', 'supported')
    ax.hist([[r['P_artefact'] for r in sel if row_class(r, cfg) == c] for c in classes], bins=hb,
            stacked=True, color=[CLASS_COL[c] for c in classes], label=classes)
    if m.get('SNV_fdr_threshold') == m.get('SNV_fdr_threshold'):
        ax.axvline(m['SNV_fdr_threshold'], color=QC_INK, ls=':', lw=1)
    ax.set_yscale('log')
    ax.set_xlabel('P_artefact')
    ax.set_ylabel('Candidate SNVs')
    ax.legend(fontsize=7, frameon=False, loc='upper left')
    _qc_style(ax)
    ax.set_title('B. Posterior by class', fontsize=9.5, color=QC_INK, loc='left', weight='bold')
    # C: expected FDR vs number of calls
    ax = fig.add_axes([0.72, 0.53, 0.25, 0.3])
    post = sorted(r['P_artefact'] for r in sel)
    if post:
        cum, tot = [], 0.0
        for i, x in enumerate(post, 1):
            tot += x
            cum.append(tot / i)
        ax.plot(range(1, len(post) + 1), cum, color=QC_COL['model'], lw=2)
        thr = m.get('SNV_fdr_threshold')
        n_sup = sum(1 for x in post if thr == thr and thr is not None and x <= thr)
        if n_sup:
            ax.plot([n_sup], [cum[n_sup - 1]], 'o', color=QC_INK, ms=5)
            ax.axhline(cfg['max_fdr'], color=QC_INK2, ls=':', lw=1)
            ax.annotate('supported: %d, FDR %.2f' % (n_sup, cum[n_sup - 1]),
                        (n_sup, cum[n_sup - 1]), xytext=(6, 8), textcoords='offset points', fontsize=7)
        ds_sup = [r['P_artefact'] for r in sel if ds_class(r['DS'], cfg) == 'supported']
        if ds_sup:
            ax.plot([len(ds_sup)], [statistics.mean(ds_sup)], 's', color=CLASS_COL['supported'], ms=6)
            ax.annotate('DS >= %g: %d, FDR %.2f' % (cfg['qc_ds_high'], len(ds_sup), statistics.mean(ds_sup)),
                        (len(ds_sup), statistics.mean(ds_sup)), xytext=(-6, 10), textcoords='offset points',
                        fontsize=7, ha='right')
        ax.set_xscale('log')
        ax.set_ylim(0, 1)
    ax.set_xlabel('Calls (candidates ranked by P_artefact)')
    ax.set_ylabel('Expected false discovery rate')
    _qc_style(ax)
    ax.set_title('C. Expected FDR (model-based)', fontsize=9.5, color=QC_INK, loc='left', weight='bold')
    # D: signature check
    ax = fig.add_axes([0.06, 0.1, 0.4, 0.3])
    bands = signature_check_bands(cfg, rows)
    if bands:
        xs = list(range(len(bands)))
        ok = [b for b in bands if b[1] >= QC_MIN_VARIANTS_BIN]
        okx = [x for x, b in zip(xs, bands) if b[1] >= QC_MIN_VARIANTS_BIN]
        ax.bar([x - 0.2 for x in okx], [b[2] for b in ok], width=0.38, color=QC_COL['model'],
               label='model (single prior): mean P_artefact')
        ax.bar([x + 0.2 for x in okx], [b[3] for b in ok], width=0.38, color='#7570b3',
               label='signature fit: share of %s' % cfg['signature_check']['artefact'][0])
        ax.set_xticks(xs)
        ax.set_xticklabels(['%s\nn=%d' % (b[0], b[1]) for b in bands])
        ax.set_ylim(0, 1.3)
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
        floor = cfg.get('signature_floor')
        if floor is not None:
            ax.axhline(floor, color='#7570b3', ls='--', lw=1.2, label='signature floor (true mutations): %g' % floor)
        elif ok:
            ax.axhline(ok[0][3], color='#7570b3', ls=':', lw=1,
                       label='lowest band: upper bound of the floor (%.2f)' % ok[0][3])
        ax.legend(fontsize=7, frameon=False, loc='upper left', ncol=2)
    else:
        _qc_empty(ax, 'no signature check (--signature-check and --reference)')
    ax.set_xlabel('P_artefact band')
    ax.set_ylabel('Artefact share')
    _qc_style(ax)
    ax.set_title('D. Model vs signatures', fontsize=9.5, color=QC_INK, loc='left', weight='bold')
    gain = snv['loglik'] - snv['loglik_phi05']
    lines = [
        'SNV fit: %d candidates, artefact prior %.2f, mean phi %.2f' % (snv['n_fit'], snv['prior'], snv['mean_phi']),
        'log-likelihood gain over phi = %g only: %.1f (%d extra parameters)' % (
            cfg['artefact_fraction'], gain, len(phis) - 1),
        'expected true mutations among the scored candidate SNVs: %.0f of %d' % (
            m['SNV_expected_true_among_scored_candidates'], len(sel)),
        'purity: admixture %.0f%% (log-likelihood gain over 0%%: %s)' % (
            100 * (snv.get('purity') or 0), fmt(snv.get('purity_loglik_gain'), 3)),
        'supported (expected FDR <= %g, P_artefact <= %s): %d, expected FDR %s' % (
            cfg['max_fdr'], fmt(m['SNV_fdr_threshold'], 3), m['SNV_supported'], fmt(m['SNV_supported_expected_fdr'], 2)),
        'for comparison DS >= %g: expected FDR %s' % (cfg['qc_ds_high'], fmt(m['SNV_ds_high_expected_fdr'], 2)),
        'indels: %s%s' % (ind.get('status', 'not fitted'), ', prior %.2f, mean phi %.2f' % (
            ind['prior'], ind['mean_phi']) if 'prior' in ind else ''),
    ]
    ctx = snv.get('context')
    if ctx:
        lines += ['classes from: %s prior; supported SNVs single %d, context %d' % (
            snv.get('prior_used'), snv['n_supported_single'], snv['n_supported_context'])]
        lines += _wrap('context priors: ' + context_prior_text(ctx), 88).split('\n')
        lines += ['panel D uses the single-prior values']
    else:
        lines += ['context priors: not fitted (needs --reference)']
    chk = cfg.get('signature_check')
    if chk:
        lines += _wrap('signature check (D): %s vs %s' % (chk['artefact'][0], ', '.join(n for n, _ in chk['true'])),
                       88).split('\n')
        col = signature_check_collinear(chk)
        if col:
            lines += _wrap('WARNING: %s resemble%s %s (cosine %s): the fit cannot separate them, so D is unreliable.'
                           % (', '.join(n for n, _ in col), 's' if len(col) == 1 else '', chk['artefact'][0],
                              ', '.join('%.2f' % c for _, c in col)), 88).split('\n')
    lines += ['', '']
    note = ('Model-based FDR: an artefact on (nearly) all copies of its haplotype (an early copy error, sister copies '
            'lost) looks like a true mutation and counts as true. The signature share in D has a floor: true '
            'mutations also fit partly as the PTA signature (about 0.17 in the PQD6 blast truth set), so only a gap '
            'beyond the floor points to such artefacts. DS: phi = 0.5, equal priors, with the purity; DS_learned: the '
            'learned phi distribution, equal priors.')
    fig.text(0.52, 0.4, '\n'.join(lines) + _wrap(note, 88), fontsize=8, color=QC_INK, va='top', linespacing=1.5)
    _qc_footer(fig, 'phi grid %s; pseudo-count %g per grid point. FDR = mean P_artefact of the calls. Bands with '
                    '< %d SNVs not drawn.' % (' '.join('%g' % x for x in phis), ARTEFACT_PSEUDO, QC_MIN_VARIANTS_BIN))
    pdf.savefig(fig)
    plt.close(fig)


def qc_page_burden(pdf, plt, cfg, cell, b):
    fig = plt.figure(figsize=(11.69, 8.27))
    _qc_title(fig, cell, 'Mutation burden from linked reads (after LiRA)',
              'SNV rate among positions where a true heterozygous SNV would have reached composite coverage c, '
              'corrected for the chance of a discordant fragment (d_c).')
    ax = fig.add_axes([0.07, 0.12, 0.5, 0.72])
    tab = [t for t in b['table'] if t['P_adjusted'] > 0]
    to_gbp = 1e9
    if tab:
        seen = [t for t in tab if t['M'] > 0]
        none = [t for t in tab if t['M'] == 0]
        if seen:
            ax.errorbar([t['c'] for t in seen], [t['M'] / t['P_adjusted'] * to_gbp for t in seen],
                        yerr=[[(t['M'] / t['P_adjusted'] - t['rate_low']) * to_gbp for t in seen],
                              [(t['rate_high'] - t['M'] / t['P_adjusted']) * to_gbp for t in seen]],
                        fmt='o', color=QC_COL['SNV'], ms=5, capsize=2, label='M_c / P_c (95% interval)', zorder=4)
        if none:
            ax.scatter([t['c'] for t in none], [t['rate_high'] * to_gbp for t in none], marker='v', s=30,
                       facecolor='white', edgecolor=QC_COL['SNV'], label='no SNV at c: 95% upper bound', zorder=4)
        cs = [t['c'] for t in tab]
        pr = b['pooled']
        sel = [c for c in cs if c >= cfg['burden_min_c']]
        if sel:
            ax.fill_between([min(sel), max(sel)], [pr[1] * to_gbp] * 2, [pr[2] * to_gbp] * 2,
                            color=QC_COL['model'], alpha=0.18, lw=0)
            ax.plot([min(sel), max(sel)], [pr[0] * to_gbp] * 2, color=QC_COL['model'], lw=2.2,
                    label='pooled rate, c >= %d (headline)' % cfg['burden_min_c'])
        pp = b.get('pooled_posterior')
        if sel and pp and pp[0] == pp[0] and pp[0] > 0:
            ax.fill_between([min(sel), max(sel)], [pp[1] * to_gbp] * 2, [pp[2] * to_gbp] * 2,
                            color='#e7298a', alpha=0.12, lw=0)
            ax.plot([min(sel), max(sel)], [pp[0] * to_gbp] * 2, color='#e7298a', lw=2,
                    label='pooled, weighted by 1 - P_artefact')
        if b['fit05']:
            T5, K5, _, _ = b['fit05']
            ax.plot(cs, [(K5 * 0.5 ** (c - 2) + T5) * to_gbp for c in cs], color='#7570b3', lw=1.6,
                    label='fit K 0.5^(c-2) + T (LiRA code)')
            ax.axhline(T5 * to_gbp, color='#7570b3', ls='--', lw=1, label='T, p = 0.5')
        if b['fit']:
            T, K, p, _ = b['fit']
            ax.plot(cs, [(K * p ** (c - 2) + T) * to_gbp for c in cs], color='0.6', lw=0.9, ls='-.',
                    label='diagnostic: fit with p free (p = %.2f)' % p)
        ax.set_yscale('log')
        data_y = [t['rate_low'] * to_gbp for t in seen if t['rate_low'] > 0]
        if pr[1] > 0:
            data_y.append(pr[1] * to_gbp)
        if pp and pp[1] == pp[1] and pp[1] > 0:
            data_y.append(pp[1] * to_gbp)
        top_y = [t['rate_high'] * to_gbp for t in tab]
        if data_y and top_y:
            ax.set_ylim(min(data_y) / 5, max(top_y) * 2)
        ax.legend(fontsize=7, frameon=True, framealpha=0.9, edgecolor='none', loc='lower left')
    else:
        _qc_empty(ax, 'no power (no linked positions in the sampled blocks)')
    ax.set_xlabel('Composite coverage c (fragments on the mutated haplotype)')
    ax.set_ylabel('SNVs per Gbp (haploid)')
    _qc_style(ax)
    lines = ['Headline (autosomal SNVs per diploid genome)',
             '  pooled rate, c >= %d:  %s  (95%% %s - %s)' % (cfg['burden_min_c'], fmt(b['burden_pooled'], 4),
                                                            fmt(b['burden_pooled_low'], 4),
                                                            fmt(b['burden_pooled_high'], 4)),
             '  LiRA fit, p = 0.5:      %s' % fmt(b['burden_fit05'], 4),
             '  weighted, 1 - P_artef.: %s  (95%% %s - %s)' % (fmt(b.get('burden_posterior'), 4),
                                                            fmt(b.get('burden_posterior_low'), 4),
                                                            fmt(b.get('burden_posterior_high'), 4)), '',
             'Diagnostic',
             '  fit with p free:        %s  (p = %s)' % (fmt(b['burden_fit'], 4),
                                                       fmt(b['fit'][2], 2) if b['fit'] else 'NA')]
    if b['fit_warning']:
        lines += ['  ' + x for x in _wrap('WARNING: ' + b['fit_warning'], 58).split('\n')]
    lines += ['', 'blocks: %d x %d bp (%s of %s autosomal bp)' % (
                  b['blocks'], cfg['burden_block_size'], fmt(b['sampled_bp'], 3), fmt(b['autosomal_bp'], 3)),
              'powered position-haplotypes (c >= 2): %s' % fmt(b['powered_fraction'], 3),
              'discordance-free candidate SNVs with c >= 2: %d' % b['variants_with_c'], '',
              '%3s %5s %11s %11s %6s %s' % ('c', 'M_c', 'P_sampled', 'P_adjusted', 'd_c', 'd_c from')]
    for t in b['table']:
        if (t['P_sampled'] or t['M']) and len(lines) < 52:
            lines.append('%3d %5d %11d %11.4g %6.3f %s' % (t['c'], t['M'], t['P_sampled'], t['P_adjusted'], t['d'],
                                                         'pairs' if t['d_source'] == 'empirical' else 'model'))
    lines += ['', 'Candidate SNVs that reach Dioscuri only: upstream losses are not',
              'counted (lower bound). Artefacts that are clean on their haplotype',
              'still count at low c: compare the pooled rate at higher c.']
    fig.text(0.62, 0.86, '\n'.join(lines), family='monospace', fontsize=7.2, va='top', color=QC_INK)
    _qc_footer(fig, 'd_c from gHet pairs without QC-failed gHets (LiRA), or from the noise model where fewer than 20 '
                    'pairs.\nFree p: with few variants p is poorly determined; p near 1 lets the error term absorb '
                    'the true rate.')
    pdf.savefig(fig)
    plt.close(fig)


def write_qc_pdf(cfg, metrics, qc_rows, pair_rows, eps_res, burden=None):
    import tempfile
    os.environ.setdefault('MPLCONFIGDIR', os.path.join(tempfile.gettempdir(), 'dioscuri_mpl'))
    import matplotlib
    matplotlib.use('Agg')
    matplotlib.rcParams['pdf.fonttype'] = 42
    matplotlib.rcParams.update(PLOT_RC)
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    with PdfPages(cfg['output'] + '.dioscuri.qc.pdf') as pdf:
        for cell in cfg['cells']:
            rows = [r for _, _, r in qc_rows[cell]]
            scored = [r for r in rows if r['DS'] is not None]
            m = metrics[cell]
            eps = eps_res[cell]
            ps = profile_summary(cfg, rows) if cfg['reference'] else None
            b = burden.get(cell) if burden else None
            qc_page_overview(pdf, plt, cfg, cell, m, eps, rows, pair_rows[cell], b, ps)
            qc_page_noise(pdf, plt, cfg, cell, eps, pair_rows[cell])
            if not cfg['legacy_scoring']:
                qc_page_impact(pdf, plt, cfg, cell, eps, scored)
            if eps.get('artefact'):
                qc_page_artefact(pdf, plt, cfg, cell, m, eps, rows)
            qc_page_scores(pdf, plt, cfg, cell, scored)
            qc_page_informativeness(pdf, plt, cfg, cell, rows, scored, qc_rows[cell])
            if ps is not None:
                qc_page_profiles(pdf, plt, cfg, cell, ps)
                if cfg.get('signatures'):
                    qc_page_signatures(pdf, plt, cfg, cell, ps)
            if b:
                qc_page_burden(pdf, plt, cfg, cell, b)


# ---------------------------------------------------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------------------------------------------------
OUTPUT_FORMATS = ('DS', 'DSC', 'DSR', 'DSN', 'DSB', 'DSF', 'DSD', 'DSP', 'DSPS', 'DSCS', 'DSPX', 'DSCX')


def check_indexes(args, sm, cells):
    """Stop if a BAM or VCF has no index: every fetch would fail and the run would end with nothing scored."""
    missing = []
    for path in sorted({p for cell in cells for p in sm[cell]}):
        with pysam.AlignmentFile(path) as bam:
            if not bam.has_index():
                missing.append(path)
    for path in [args.germline, args.somatic] + list(args.phased_vcf or []):
        with pysam.VariantFile(path) as vf:
            if vf.index is None:
                missing.append(path)
    if missing:
        sys.exit('dioscuri: no index (.bai / .crai / .csi / .tbi) for: %s' % ', '.join(missing))


def check_output_fields(somatic, path):
    """Stop if the somatic VCF already has Dioscuri's FORMAT fields: values of cells or candidates not scored in this
    run would be kept (e.g. classes of an earlier run), and another definition of DS (e.g. a dosage) would clash."""
    present = [f for f in OUTPUT_FORMATS if f in somatic.header.formats]
    if present:
        sys.exit('dioscuri: %s already has FORMAT %s (an earlier Dioscuri run or another tool). Remove them first, e.g.\n'
                 '    bcftools annotate -x %s %s -Oz -o clean.vcf.gz && tabix -p vcf clean.vcf.gz'
                 % (path, ', '.join(present), ','.join('FORMAT/' + f for f in present), path))


def main(argv=None):
    args = parse_args(argv)
    sm = bam_samples(args.bam)
    somatic = pysam.VariantFile(args.somatic)
    germline = pysam.VariantFile(args.germline)
    check_output_fields(somatic, args.somatic)
    vcf_samples = list(somatic.header.samples)
    if args.sample:
        for s in args.sample:
            if s not in vcf_samples:
                sys.exit('dioscuri: sample %s is not in %s' % (s, args.somatic))
            if s not in sm:
                sys.exit('dioscuri: no BAM with SM %s' % s)
        cells = list(args.sample)
    else:
        cells = [s for s in vcf_samples if s in sm]
    if not cells:
        sys.exit('dioscuri: no somatic VCF sample has a BAM (SM tags: %s)' % ', '.join(sm))
    for cell in cells:
        gs = args.ghet_sample or cell
        if gs not in germline.header.samples:
            sys.exit('dioscuri: sample %s is not in the germline VCF %s' % (gs, args.germline))
    if args.reference and not os.path.exists(args.reference):
        sys.exit('dioscuri: reference FASTA %s not found' % args.reference)
    signatures = []
    if args.signatures:
        if not os.path.exists(args.signatures):
            sys.exit('dioscuri: signatures file %s not found' % args.signatures)
        signatures = load_signatures(args.signatures, args.signatures_exclude)
    cnv = load_cnv_table(args.cnv_table, cells) if args.cnv_table else {}
    if (args.signatures or args.signature_check) and not args.reference:
        sys.stderr.write('dioscuri: warning: --signatures and --signature-check need --reference (sequence context): '
                         'the signature pages and the signature check are left out of the QC report.\n')
    if args.artefact_prior == 'context' and not args.reference:
        sys.stderr.write('dioscuri: warning: --artefact-prior context needs --reference (sequence context): the single '
                         'prior is used.\n')
    if not args.cnv_table:
        sys.stderr.write('dioscuri: warning: no --cnv-table. If a cell carries copy-number changes or LOH, give them: '
                         'otherwise they bias the artefact model, the classes and the burden of the whole cell.\n')
    signature_check = None
    if args.signature_check:
        names = [x.strip() for x in args.signature_check.split(',')]
        allsig = dict(load_signatures(args.signatures, []))
        for n in names:
            if n not in allsig:
                sys.exit('dioscuri: --signature-check: no column %s in %s' % (n, args.signatures))
        signature_check = {'artefact': (names[0], allsig[names[0]]),
                           'true': [(n, allsig[n]) for n in names[1:]]}
    for path in args.phased_vcf or []:
        if not os.path.exists(path):
            sys.exit('dioscuri: phased VCF %s not found' % path)
    check_indexes(args, sm, cells)

    bam_contigs = set()
    with pysam.AlignmentFile(sm[cells[0]][0], 'rb') as bam:
        bam_contigs = set(bam.references)
    som_contigs = contig_order(args.somatic, somatic.header)
    missing = [c for c in som_contigs if c not in bam_contigs]
    if missing:
        sys.stderr.write('dioscuri: warning: somatic contigs not in the BAM (check chromosome naming): %s\n'
                         % ', '.join(missing[:10]))
    lengths = {c: somatic.header.contigs[c].length for c in somatic.header.contigs}
    for c in germline.header.contigs:
        lengths.setdefault(c, germline.header.contigs[c].length)

    cfg = {
        'argv': ['dioscuri.py'] + (argv if argv is not None else sys.argv[1:]),
        'germline': os.path.abspath(args.germline), 'somatic': os.path.abspath(args.somatic),
        'output': args.output, 'formats': args.format, 'threads': args.threads, 'cells': cells,
        'cell_bams': {c: sm[c] for c in cells}, 'ghet_sample': args.ghet_sample,
        'phased_vcfs': [os.path.abspath(p) for p in (args.phased_vcf or [])],
        'min_mapq': args.min_mapq, 'min_bq': args.min_bq, 'max_insert': args.max_insert,
        'mate_linkage': not args.no_mate_linkage, 'include_improper_pairs': args.include_improper_pairs,
        'legacy_scoring': args.legacy_scoring, 'ghet_pooling': not args.no_ghet_pooling,
        'artefact_fraction': args.artefact_fraction, 'artefact_prior': args.artefact_prior,
        'signatures': signatures, 'signatures_path': args.signatures, 'known_info': args.known_info, 'epsilon': args.epsilon, 'epsilon_fixed': args.epsilon_fixed,
        'epsilon_min': args.epsilon_min, 'epsilon_max': args.epsilon_max, 'epsilon_stride': args.epsilon_stride,
        'epsilon_min_fragments': args.epsilon_min_fragments, 'epsilon_min_pairs': args.epsilon_min_pairs,
        'epsilon_max_pair_discordance': args.epsilon_max_pair_discordance,
        'noise_model': args.noise_model, 'no_ghet_qc': args.no_ghet_qc, 'ghet_qc_min_pairs': args.ghet_qc_min_pairs,
        'ghet_qc_pair_discordance': args.ghet_qc_pair_discordance, 'ghet_qc_bad_share': args.ghet_qc_bad_share,
        'qc_ds_low': args.qc_ds_low, 'qc_ds_high': args.qc_ds_high,
        'artefact_model': not args.no_artefact_model and not args.legacy_scoring and not args.no_ghet_pooling,
        'artefact_model_min_candidates': args.artefact_model_min_candidates,
        'max_fdr': args.max_fdr, 'max_call_p': args.max_call_p, 'signature_check': signature_check,
        'purity': None if args.purity == 'auto' else args.purity, 'cnv': cnv, 'cnv_table': args.cnv_table,
        'signature_floor': args.signature_floor,
        'reference': os.path.abspath(args.reference) if args.reference else None,
        'profile_min_fragments': args.profile_min_fragments, 'profile_min_variants': args.profile_min_variants,
        'burden_block_size': args.burden_block_size, 'burden_blocks': args.burden_blocks,
        'burden_seed': args.burden_seed, 'burden_min_c': args.burden_min_c, 'burden_max_c': args.burden_max_c,
    }

    # Pass 1: gHet pairs over the whole germline VCF (contigs present in the BAM)
    germ_contigs = [c for c in contig_order(args.germline, germline.header) if c in bam_contigs]
    eps_bins = make_bins(germ_contigs, lengths, args.bin_size)
    pair_rows = {cell: [] for cell in cells}
    for res in run_tasks(epsilon_bin, eps_bins, cfg, args.threads):
        for cell, rows in res.items():
            pair_rows[cell].extend(rows)
    eps_res = {cell: estimate_epsilon(pair_rows[cell], cfg) for cell in cells}
    for cell in cells:
        eps_res[cell]['noise'] = estimate_noise(pair_rows[cell], cfg, eps_res[cell])
    cfg['noise_by_cell'] = {cell: {k: eps_res[cell]['noise'].get(k) for k in ('model', 'eps', 'q', 'w_coef', 'caps',
                                                                              'eps_single')} for cell in cells}
    cfg['ghet_flags'] = {cell: eps_res[cell]['noise']['flags'] for cell in cells}
    for cell in cells:
        e, nz = eps_res[cell], eps_res[cell]['noise']
        sys.stderr.write('dioscuri: %s noise model: %s; epsilon %s%s; %d gHets failed QC; single pooled epsilon %s '
                         '(%d usable gHet pairs)\n'
                         % (cell, nz['status'], fmt(nz['eps'], 4),
                            ', noisy loci discordant at %s, share %s-%s' % (
                                fmt(nz['q'], 3), fmt(noise_w(nz, 8, 100), 2), fmt(noise_w(nz, 40, 300), 2))
                            if nz['model'] == 'mixture' else '', nz['ghets_flagged'], fmt(e['epsilon'], 4),
                            e['pairs_usable']))

    # Pass 2: score and write
    som_bins = make_bins(som_contigs, lengths, args.bin_size)
    qc_rows, total = write_outputs(cfg, som_bins, eps_res, pair_rows)
    for cell in cells:
        for kind, am in sorted((eps_res[cell].get('artefact') or {}).items()):
            sys.stderr.write('dioscuri: %s artefact model (%s): %s%s\n' % (
                cell, kind, am['status'], '; %d candidates, prior %s, mean phi %s' % (
                    am['n_fit'], fmt(am['prior'], 3), fmt(am['mean_phi'], 3)) if 'prior' in am else ''))
    metrics = collections.OrderedDict((cell, qc_metrics(cfg, cell, qc_rows[cell], eps_res[cell])) for cell in cells)

    # Pass 3 (optional): power map on sampled autosomal blocks and the LiRA-style rate
    burden = {}
    if args.burden:
        blocks, autosomal_bp = burden_blocks(lengths, [c for c in contig_order(args.germline, germline.header)
                                                       if c in bam_contigs], cfg)
        power = {cell: collections.Counter() for cell in cells}
        for res in run_tasks(burden_block, blocks, cfg, args.threads):
            for cell, hist in res.items():
                power[cell].update(hist)
        info = (len(blocks), len(blocks) * args.burden_block_size, autosomal_bp)
        for cell in cells:
            burden[cell] = estimate_burden(cfg, cell, qc_rows[cell], power[cell], info, eps_res[cell]['noise'],
                                           pair_rows[cell], eps_res[cell].get('artefact'))
            b = burden[cell]
            m = metrics[cell]
            m['burden_blocks'] = b['blocks']
            m['burden_sampled_bp'] = b['sampled_bp']
            m['burden_autosomal_bp'] = b['autosomal_bp']
            m['burden_powered_fraction'] = b['powered_fraction']
            m['burden_variants_with_composite_c'] = b['variants_with_c']
            m['burden_rate_fit_per_bp'] = b['fit'][0] if b['fit'] else float('nan')
            m['burden_fit_K'] = b['fit'][1] if b['fit'] else float('nan')
            m['burden_fit_p'] = b['fit'][2] if b['fit'] else float('nan')
            m['burden_snvs_fit'] = b['burden_fit']
            m['burden_rate_fit_p05_per_bp'] = b['fit05'][0] if b['fit05'] else float('nan')
            m['burden_snvs_fit_p05'] = b['burden_fit05']
            m['burden_dc_empirical_c'] = ','.join(str(t['c']) for t in b['table'] if t['d_source'] == 'empirical')
            m['burden_rate_pooled_per_bp'] = b['pooled'][0]
            m['burden_snvs_pooled'] = b['burden_pooled']
            m['burden_snvs_pooled_low'] = b['burden_pooled_low']
            m['burden_snvs_pooled_high'] = b['burden_pooled_high']
            # headline: pooled rate (c >= burden_min_c) and the p = 0.5 fit; the free-p fit is a diagnostic
            m['burden_snvs'] = b['burden_pooled']
            m['burden_snvs_low'] = b['burden_pooled_low']
            m['burden_snvs_high'] = b['burden_pooled_high']
            m['burden_free_p_warning'] = b['fit_warning'] or 'none'
            m['burden_snvs_posterior'] = b['burden_posterior']
            m['burden_snvs_posterior_low'] = b['burden_posterior_low']
            m['burden_snvs_posterior_high'] = b['burden_posterior_high']
            sys.stderr.write('dioscuri: %s burden (autosomal SNVs per diploid genome): pooled c>=%d %s (95%% %s-%s), '
                             'p = 0.5 fit %s; free-p fit %s (diagnostic%s); posterior-weighted %s\n'
                             % (cell, args.burden_min_c, fmt(b['burden_pooled'], 4), fmt(b['burden_pooled_low'], 4),
                                fmt(b['burden_pooled_high'], 4), fmt(b['burden_fit05'], 4), fmt(b['burden_fit'], 4),
                                ': ' + b['fit_warning'] if b['fit_warning'] else '', fmt(b['burden_posterior'], 4)))
        if 'txt' in args.format:
            with open(args.output + '.dioscuri.burden.txt', 'w', encoding='utf-8') as out:
                out.write('sample\tc\tM\tP_sampled\tP_adjusted\td\td_source\trate\trate_low\trate_high\t'
                          'M_posterior\n')
                for cell in cells:
                    for t in burden[cell]['table']:
                        out.write('\t'.join([cell] + [fmt(t[k]) for k in ('c', 'M', 'P_sampled', 'P_adjusted', 'd',
                                                                          'd_source', 'rate', 'rate_low',
                                                                          'rate_high', 'M_posterior')]) + '\n')
    write_qc_tsv(cfg, metrics)
    if 'pdf' in args.format:
        write_qc_pdf(cfg, metrics, qc_rows, pair_rows, eps_res, burden)
    sys.stderr.write('dioscuri: %d records written\n' % total)
    return 0


if __name__ == '__main__':
    sys.exit(main())
