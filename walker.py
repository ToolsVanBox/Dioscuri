#!/usr/bin/env python3
"""
Walker: linked-read evidence for somatic variants in single-cell (PTA) WGS.

For every somatic candidate that is heterozygous in a cell, Walker collects the read pairs (fragments) that cover the
candidate and a nearby germline heterozygous SNV (gHet) that is heterozygous in the cell. A true somatic mutation lies
on one haplotype, so its ALT allele occurs with one gHet allele only and its REF allele with the other ("concordant").
Amplification artefacts that arise after the first copies appear with both gHet alleles ("discordant"), as in LiRA
(Bohrson et al., Nat Genet 2019).

Per gHet the fragments are counted as cis (gHet REF + somatic REF, or gHet ALT + somatic ALT), trans (the other two
combinations) or other (third allele, conflicting mates). Three models are compared with equal priors:
    M_cis   : trans fragments occur at the background rate epsilon
    M_trans : cis fragments occur at the background rate epsilon
    M_fp    : cis and trans equally likely (somatic allele independent of the haplotype)
The per-gHet score is the phred-scaled posterior probability that the candidate is NOT explained by M_fp; the Walker
score (WS) of the candidate is the mean over the informative gHets.

epsilon is estimated per cell from pairs of gHets linked by the same fragments: in a diploid region only two of the
four allele combinations should occur, so the minor combination rate is the empirical background discordance of the
cell (amplification and sequencing errors at either site, chimeric fragments, mismapping).

See README.md for the options, outputs and the differences to Walker 2.x (CHANGELOG.md).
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

__version__ = '3.0.0'

# ---------------------------------------------------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------------------------------------------------
CIGAR_MATCH = (0, 7, 8)     # M, =, X
CIGAR_INS = 1
CIGAR_DEL = 2
CIGAR_REFSKIP = 3
CIGAR_SOFTCLIP = 4
CIGAR_HARDCLIP = 5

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
        prog='walker.py',
        description='Walker %s: linked-read (read and mate-pair) phasing of somatic variants with germline '
                    'heterozygous SNVs; scores how well each variant is explained by a mutation on one haplotype.'
                    % __version__)
    io = p.add_argument_group('input / output')
    io.add_argument('-g', '--germline', required=True, help='Germline VCF (bgzipped, indexed) with the gHets')
    io.add_argument('-s', '--somatic', required=True, help='Somatic candidate VCF (bgzipped, indexed)')
    io.add_argument('-b', '--bam', action='append', nargs='*', required=True,
                    help='BAM file(s); the read-group SM tag links a BAM to a VCF sample (repeatable)')
    io.add_argument('-o', '--output', required=True, help='Output prefix')
    io.add_argument('-f', '--format', action='append', nargs='*', choices=['vcf', 'bed', 'txt', 'pdf'],
                    help='Output formats (repeatable; default vcf). <prefix>.walker.qc.tsv is always written; '
                         'pdf = <prefix>.walker.qc.pdf')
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
                         'signature), e.g. proposed PTA artefact signatures, compared with the Walker classes in the QC '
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
    sc.add_argument('--artefact-fraction', type=float, default=0.5,
                    help='Fraction of the mutated haplotype\'s copies carrying an artefact under the artefact model '
                         '(default 0.5, LiRA\'s expectation for lesion-derived artefacts)')
    sc.add_argument('--no-ghet-pooling', action='store_true',
                    help='Score as the mean of per-gHet scores instead of pooling fragments per haplotype block '
                         '(read-backed phase, blocks joined by --phased-vcf)')
    sc.add_argument('--legacy-scoring', action='store_true',
                    help='Walker 2.x scoring: base qualities as counts, asymmetric probabilities (1e-3/0.5/0.9), '
                         'uninformative gHets included in the mean (numerically stable version)')

    qc = p.add_argument_group('QC report')
    qc.add_argument('--qc-ws-low', type=float, default=1.0,
                    help='WS below this = "contradicted" in the QC report (default 1)')
    qc.add_argument('--qc-ws-high', type=float, default=10.0,
                    help='WS at or above this = "supported" in the QC report (default 10, about 3-4 ALT fragments on '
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
    if not 0 < args.epsilon_fixed < 0.5:
        p.error('--epsilon-fixed must be between 0 and 0.5')
    if args.threads < 1 or args.bin_size < 1 or args.epsilon_stride < 1:
        p.error('--threads, --bin-size and --epsilon-stride must be positive')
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


def ws_haplotype(a0, r0, a1, r1, eps, phi=0.5):
    """
    Walker 3 score of one haplotype block (or one gHet, its two alleles = the two haplotypes) from the fragments per
    haplotype: a = somatic ALT, r = somatic REF. Four models with equal priors, for each orientation (haplotype h
    mutated, the other not):
        true h     : ALT on h at 1 - eps, REF on h at eps
        artefact h : ALT on h at phi (the fraction of h's copies carrying the artefact), REF at 1 - phi
    and in both the other haplotype carries ALT at eps only. The other haplotype's fragments are therefore equally
    likely under both models of an orientation and carry no evidence (as in LiRA, where only the mutated haplotype's
    reads count: composite coverage = its ALT reads, discordant = its REF reads).
    WS = -10 log10 P(artefact | data).
    """
    l_err, l_ok = math.log10(eps), math.log10(1.0 - eps)
    l_phi, l_nphi = math.log10(phi), math.log10(1.0 - phi)
    lt, lf = [], []
    for am, rm, ao, ro in ((a0, r0, a1, r1), (a1, r1, a0, r0)):
        other = ao * l_err + ro * l_ok
        lt.append(am * l_ok + rm * l_err + other)
        lf.append(am * l_phi + rm * l_nphi + other)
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
        0 none; None when the read does not align pos0, the base quality is low, or the read ends / is clipped at pos0
        (the event after pos0 cannot be seen).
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
                    if nop == CIGAR_INS:
                        return nlen, bq
                    if nop == CIGAR_DEL:
                        return -nlen, bq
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


def is_known(rec, key):
    """INFO/<key> >= 1 for the first ALT allele (e.g. GNOMAD_COMMON from the gnomAD annotation step)."""
    if not key or key not in rec.info:
        return False
    v = rec.info[key]
    v = v[0] if isinstance(v, (tuple, list)) else v
    try:
        return v is not None and float(v) >= 1
    except (TypeError, ValueError):
        return False


def is_candidate(rec, call, known_key=None):
    """FILTER PASS (or empty), not a known population variant, and, if present, the cell's FORMAT/FT PASS (or empty)."""
    if is_known(rec, known_key):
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
        try:
            it = bam.fetch(chrom, max(0, start0), max(1, end0))
        except ValueError:
            continue
        for read in it:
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
        if sample not in vf.header.samples:
            continue
        try:
            it = vf.fetch(chrom, max(0, start0), min(end0, MAX_POS))
        except ValueError:
            continue
        for rec in it:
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
# Pass 2: score the somatic candidates
# ---------------------------------------------------------------------------------------------------------------------
def variant_info(rec):
    ref = rec.ref.upper()
    alt = rec.alts[0].upper() if rec.alts else None
    info = {'chrom': rec.chrom, 'pos': rec.pos, 'pos0': rec.pos - 1, 'ref': ref, 'alt': alt}
    if alt is None or alt.startswith('<') or '*' in alt or '[' in alt or ']' in alt:
        info['kind'] = None
        return info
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
    edges = {}
    for al in units:
        ks = sorted(al)
        for i in range(len(ks)):
            for j in range(i + 1, len(ks)):
                e = edges.setdefault((ks[i], ks[j]), [0, 0])
                e[0 if al[ks[i]] == al[ks[j]] else 1] += 1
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


def score_variant(var, cell, ghets, eps, phase=None):
    w = CFG['max_insert']
    min_bq = CFG['min_bq']
    pos0 = var['pos0']
    span = set(range(pos0, pos0 + len(var['ref'])))
    candidates = [g for g in ghets.between(pos0 - w, pos0 + w + 1) if g[0] not in span]
    nearest = ghets.nearest_distance(pos0, span)
    result = {'nearest_ghet': nearest, 'ghets_in_window': len(candidates)}
    per_ghet = collections.OrderedDict()
    inf_frags, same_read_frags = set(), set()
    units = []          # gHet alleles per fragment (per read without mate linkage), for read-backed phase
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
                inf_frags.add(qname)
                if gpos in carrier_obs:
                    same_read_frags.add(qname)

    phi = CFG['artefact_fraction']
    scores, scores_fixed = [], []
    n_cis = n_trans = n_other = g_alt = g_ref = 0
    details = []
    composite = None
    for gpos0, c in per_ghet.items():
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
        elif informative:
            s = ws_haplotype(c['Ra'], c['Rr'], c['Aa'], c['Ar'], eps, phi)
            scores.append(s)
            scores_fixed.append(ws_haplotype(c['Ra'], c['Rr'], c['Aa'], c['Ar'], CFG['epsilon_fixed'], phi))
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
        # connect two gHets of the candidate)
        assign, read_blocks = haplotype_blocks(
            [g[0] for g in candidates], units, phase or {}, {g[0]: (g[1], g[2]) for g in candidates},
            CFG['epsilon_max_pair_discordance'])
        linked = [g for g in per_ghet if per_ghet[g]['Ra'] + per_ghet[g]['Aa'] > 0]
        n_read_blocks = len({read_blocks[g][0] for g in linked})
        n_joined = len({read_blocks[g][0] for g in linked if assign[g][0] == 'phased'})
        for _, s_cls, gal in evidence:
            haps = collections.defaultdict(set)
            for gpos, a in gal.items():
                if gpos in assign and a != G_OTHER:
                    block, alt_hap = assign[gpos]
                    haps[block].add(alt_hap if a == G_ALT else 1 - alt_hap)
            for block, hs in haps.items():
                b = blocks.setdefault(block, {'h0r': 0, 'h0a': 0, 'h1r': 0, 'h1a': 0, 'other': 0})
                if len(hs) != 1 or s_cls == S_OTHER:
                    b['other'] += 1
                else:
                    b['h%d%s' % (hs.pop(), s_cls)] += 1
    pooled, pooled_fixed = [], []
    m_alt = m_ref = o_alt = o_ref = p_other = 0
    for b in blocks.values():
        p_other += b['other']
        if b['h0a'] + b['h1a'] == 0:
            continue                # no ALT fragment linked: no evidence either way
        (ma, mr), (oa, orf) = mutated_haplotype(b['h0a'], b['h0r'], b['h1a'], b['h1r'])
        m_alt, m_ref, o_alt, o_ref = m_alt + ma, m_ref + mr, o_alt + oa, o_ref + orf
        pooled.append(ws_haplotype(b['h0a'], b['h0r'], b['h1a'], b['h1r'], eps, phi))
        pooled_fixed.append(ws_haplotype(b['h0a'], b['h0r'], b['h1a'], b['h1r'], CFG['epsilon_fixed'], phi))
    ghet_mean = statistics.mean(scores) if scores else None
    ghet_mean_fixed = statistics.mean(scores_fixed) if scores_fixed else None
    use_pooled = CFG['ghet_pooling'] and not CFG['legacy_scoring']
    result.update({
        'composite_c': composite,
        'WS': (statistics.mean(pooled) if pooled else None) if use_pooled else ghet_mean,
        'WS_fixed': (statistics.mean(pooled_fixed) if pooled_fixed else None) if use_pooled else ghet_mean_fixed,
        'WS_ghet_mean': ghet_mean,
        'WS_min': min(scores) if scores else None,
        'haplotype_blocks': len(pooled),
        'read_backed_blocks': n_read_blocks, 'blocks_joined_by_phase': n_joined,
        'mut_hap_alt': m_alt, 'mut_hap_ref': m_ref, 'other_hap_alt': o_alt, 'other_hap_ref': o_ref,
        'pooled_other': p_other,
        'ghets_linked': len(per_ghet),
        'ghets_informative': sum(1 for c in per_ghet.values() if c['Ra'] + c['Aa'] > 0),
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


def score_bin(task):
    chrom, bin_start, bin_end = task
    w = CFG['max_insert']
    ghet_cache = {}
    phase_cache = {}
    results = []
    for rec in iter_bin_records(STATE['somatic'], chrom, bin_start, bin_end):
        var = variant_info(rec)
        per_cell = {}
        for cell in CFG['cells']:
            call = rec.samples[cell]
            if var['kind'] is None or not is_het(call['GT']):
                continue
            gs = ghet_sample_of(cell)
            if gs not in ghet_cache:
                ghet_cache[gs] = GhetIndex(gs, chrom, bin_start - 1 - 2 * w, bin_end + 2 * w + 1)
            if cell not in phase_cache:
                phase_cache[cell] = (phased_genotypes(cell, chrom, bin_start - 1 - 2 * w, bin_end + 2 * w + 1)
                                     if STATE['phased'] else {})
            res = score_variant(var, cell, ghet_cache[gs], CFG['epsilon_by_cell'][cell], phase_cache[cell])
            res['kind'] = var['kind']
            res['candidate'] = is_candidate(rec, call, CFG.get('known_info'))
            res['known'] = is_known(rec, CFG.get('known_info'))
            res['context'] = None
            if var['kind'] == 'SNV' and STATE['fasta'] is not None:
                res['context'] = sbs96_context(STATE['fasta'], var['chrom'], var['pos0'], var['ref'], var['alt'])
            res['vaf'] = None
            if 'AD' in rec.format:
                ad = call['AD']
                if ad is not None and len(ad) > 1 and None not in ad[:2] and sum(a for a in ad if a) > 0:
                    res['vaf'] = ad[1] / sum(a for a in ad if a)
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


def empirical_dc(pair_rows, cfg, eps, cs):
    """
    d_c = P(a true variant with c fragments on its haplotype shows >= 1 discordant fragment), LiRA-style from gHet pairs:
    the share of usable pairs with c concordant fragments that have any minor-combination fragment. Where fewer than
    20 pairs have that c: the model 1 - (1 - eps)^c. Returns {c: (d_c, 'empirical' / 'model')}.
    """
    cap = cfg['burden_max_c']
    obs = collections.defaultdict(lambda: [0, 0])
    for row in pair_rows:
        status, total, minor, _ = classify_pair(row, cfg)
        if status != 'usable':
            continue
        o = obs[min(total - minor, cap)]
        o[0] += int(minor > 0)
        o[1] += 1
    out = {}
    for c in cs:
        k, n = obs.get(c, (0, 0))
        out[c] = (k / n, 'empirical') if n >= 20 and k < n else (1 - (1 - eps) ** c, 'model')
    return out


def estimate_burden(cfg, cell, rows, power_hist, block_info, eps, pair_rows=()):
    """Rates per composite coverage c, the LiRA fit (p free and p = 0.5) and a pooled rate over c >= burden_min_c."""
    n_blocks, sampled_bp, autosomal_bp = block_info
    scale = autosomal_bp / sampled_bp if sampled_bp else float('nan')
    cap = cfg['burden_max_c']
    m = collections.Counter()
    for chrom, _, r in rows:
        if (r['kind'] == 'SNV' and r['candidate'] and AUTOSOME.match(chrom) and r['composite_c'] is not None
                and r['composite_c'] >= 2):
            m[min(r['composite_c'], cap)] += 1
    cs = list(range(2, cap + 1))
    # power lost because noise puts a discordant fragment on a true variant (LiRA's d_c, from gHet pairs)
    dc = empirical_dc(pair_rows, cfg, eps, cs)
    table = []
    for c in cs:
        d, source = dc[c]
        p_adj = power_hist.get(c, 0) * scale * (1 - d)
        r, lo, hi = rate_interval(m[c], p_adj)
        table.append({'c': c, 'M': m[c], 'P_sampled': power_hist.get(c, 0), 'P_adjusted': p_adj, 'd': d,
                      'd_source': source, 'rate': r, 'rate_low': lo, 'rate_high': hi})
    fit = fit_error_plus_true(cs, [t['M'] for t in table], [t['P_adjusted'] for t in table])
    fit05 = fit_error_plus_true(cs, [t['M'] for t in table], [t['P_adjusted'] for t in table], p_fixed=0.5)
    sel = [t for t in table if t['c'] >= cfg['burden_min_c']]
    pooled = rate_interval(sum(t['M'] for t in sel), sum(t['P_adjusted'] for t in sel))
    diploid = 2 * autosomal_bp
    powered = sum(v for c, v in power_hist.items() if c >= 2)
    return {
        'table': table, 'fit': fit, 'fit05': fit05, 'pooled': pooled, 'blocks': n_blocks, 'sampled_bp': sampled_bp,
        'autosomal_bp': autosomal_bp, 'powered_fraction': powered / (2 * sampled_bp) if sampled_bp else float('nan'),
        'variants_with_c': sum(m.values()),
        'burden_fit': fit[0] * diploid if fit else float('nan'),
        'burden_fit05': fit05[0] * diploid if fit05 else float('nan'),
        'burden_pooled': pooled[0] * diploid, 'burden_pooled_low': pooled[1] * diploid,
        'burden_pooled_high': pooled[2] * diploid,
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
                sys.exit('walker: no read group with an SM tag in %s' % path)
            if len(names) > 1:
                sys.exit('walker: more than one SM tag in %s (%s)' % (path, ', '.join(names)))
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
TXT_COLUMNS = ['sample', 'chrom', 'pos', 'ref', 'alt', 'type', 'WS', 'WS_ghet_mean', 'WS_min', 'WS_fixed_epsilon',
               'haplotype_blocks', 'read_backed_blocks', 'blocks_joined_by_phase', 'mut_hap_alt', 'mut_hap_ref',
               'other_hap_alt', 'other_hap_ref', 'pooled_other', 'ghets_in_window',
               'ghets_linked', 'ghets_informative', 'fragments', 'same_read_fragments', 'mate_only_fragments', 'n_cis',
               'n_trans', 'n_other', 'discordant_fraction', 'composite_c', 'nearest_ghet_bp', 'vaf', 'candidate', 'context',
               'ghets']


def fmt(x, digits=6):
    if x is None:
        return 'NA'
    if isinstance(x, float):
        if math.isnan(x):
            return 'NA'
        return '%.*g' % (digits, x)
    return str(x)


def add_header_lines(header, cfg, eps_res):
    header.add_line('##walkerVersion=%s' % __version__)
    header.add_line('##walkerCommand=%s' % ' '.join(cfg['argv']))
    for cell in cfg['cells']:
        e = eps_res[cell]
        header.add_line('##walkerEpsilon=<Sample=%s,Epsilon=%s,Status="%s">' % (cell, fmt(e['epsilon']), e['status']))
    defs = [
        ('WS', '1', 'Float', 'Walker score: phred-scaled probability that the linked-read pattern is not explained by '
                             'an artefact (mean over informative gHets)'),
        ('WSN', '1', 'Integer', 'Walker: number of informative gHets'),
        ('WSB', '1', 'Integer', 'Walker: number of informative haplotype blocks (WS = mean over blocks)'),
        ('WSF', '1', 'Integer', 'Walker: number of informative fragments (read pairs)'),
        ('WSD', '1', 'Float', 'Walker: discordant fraction (REF fragments on the mutated haplotype / all fragments on '
                              'it)'),
    ]
    for fid, num, typ, desc in defs:
        if fid in header.formats:
            continue
        header.formats.add(fid, num, typ, desc)


def write_outputs(cfg, bins, eps_res, pair_rows):
    prefix = cfg['output']
    formats = cfg['formats']
    vf_in = pysam.VariantFile(cfg['somatic'])
    add_header_lines(vf_in.header, cfg, eps_res)
    vcf_out = pysam.VariantFile(prefix + '.walker.vcf', 'w', header=vf_in.header) if 'vcf' in formats else None
    bed_out = open(prefix + '.walker.bed', 'w', encoding='utf-8') if 'bed' in formats else None
    txt_out = open(prefix + '.walker.txt', 'w', encoding='utf-8') if 'txt' in formats else None
    if txt_out:
        txt_out.write('\t'.join(TXT_COLUMNS) + '\n')
    qc_rows = collections.defaultdict(list)
    n_in = n_out = 0
    worker_cfg = dict(cfg)
    for (chrom, bs, be), results in zip(bins, run_tasks(score_bin, bins, worker_cfg, cfg['threads'])):
        records = list(iter_bin_records(vf_in, chrom, bs, be))
        if len(records) != len(results):
            sys.exit('walker: internal error, record count mismatch in %s:%d-%d' % (chrom, bs, be))
        for rec, (key, per_cell) in zip(records, results):
            if key != (rec.pos, rec.ref, rec.alts):
                sys.exit('walker: internal error, record order mismatch at %s:%d' % (chrom, rec.pos))
            n_in += 1
            for cell, res in per_cell.items():
                qc_rows[cell].append((chrom, rec.pos, res))
                alt = rec.alts[0] if rec.alts else '.'
                if res['WS'] is not None:
                    if vcf_out:
                        call = rec.samples[cell]
                        call['WS'] = round(res['WS'], 4)
                        call['WSN'] = res['ghets_informative']
                        call['WSB'] = res['haplotype_blocks']
                        call['WSF'] = res['fragments']
                        if res['discordant_fraction'] is not None:
                            call['WSD'] = round(res['discordant_fraction'], 4)
                    if bed_out:
                        bed_out.write('%s\t%d\t%d\t%s\t%s\n' % (chrom, rec.pos - 1, rec.pos, cell, fmt(res['WS'])))
                if txt_out:
                    txt_out.write('\t'.join([cell, chrom, str(rec.pos), rec.ref, alt, res['kind'], fmt(res['WS']),
                                             fmt(res['WS_ghet_mean']), fmt(res['WS_min']), fmt(res['WS_fixed']),
                                             fmt(res['haplotype_blocks']), fmt(res['read_backed_blocks']),
                                             fmt(res['blocks_joined_by_phase']), fmt(res['mut_hap_alt']),
                                             fmt(res['mut_hap_ref']), fmt(res['other_hap_alt']),
                                             fmt(res['other_hap_ref']), fmt(res['pooled_other']),
                                             fmt(res['ghets_in_window']),
                                             fmt(res['ghets_linked']), fmt(res['ghets_informative']),
                                             fmt(res['fragments']), fmt(res['same_read_fragments']),
                                             fmt(res['mate_only_fragments']), fmt(res['n_cis']), fmt(res['n_trans']),
                                             fmt(res['n_other']), fmt(res['discordant_fraction']),
                                             fmt(res['composite_c']),
                                             fmt(res['nearest_ghet']), fmt(res['vaf']),
                                             'yes' if res['candidate'] else 'no', res['context'] or 'NA',
                                             res['details']]) + '\n')
            if vcf_out:
                vcf_out.write(rec)
                n_out += 1
    total = sum(1 for _ in pysam.VariantFile(cfg['somatic']))
    if n_in != total or (vcf_out and n_out != total):
        sys.exit('walker: internal error, %d input records but %d processed / %d written' % (total, n_in, n_out))
    for f in (vcf_out, bed_out, txt_out):
        if f:
            f.close()
    if 'txt' in formats:
        with open(prefix + '.walker.pairs.txt', 'w', encoding='utf-8') as out:
            out.write('sample\tchrom\tpos1\tpos2\tRR\tRA\tAR\tAA\tshapeit\tstatus\n')
            for cell in cfg['cells']:
                for row in pair_rows[cell]:
                    status = classify_pair(row, cfg)[0]
                    out.write('\t'.join([cell] + [fmt(x) for x in row[:7]] + [row[7] or 'NA', status]) + '\n')
    return qc_rows, total


# ---------------------------------------------------------------------------------------------------------------------
# QC metrics and report
# ---------------------------------------------------------------------------------------------------------------------
def ws_class(ws, cfg):
    if ws is None:
        return 'unscored'
    if ws < cfg['qc_ws_low']:
        return 'contradicted'
    if ws >= cfg['qc_ws_high']:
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
        sys.exit('walker: %s lacks %d of the 96 channels (e.g. %s)' % (path, len(missing), missing[0]))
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
    for suffix, key in (('', 'WS'), (' (fixed eps)', 'WS_fixed')):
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
            if ws is None:
                counts['unscored' + suffix][i] += 1
            elif ws >= cfg['qc_ws_high']:
                counts['supported' + suffix][i] += 1
            elif ws < cfg['qc_ws_low'] and r['fragments'] >= cfg['profile_min_fragments']:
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
    m['walker_version'] = __version__
    m['epsilon'] = eps['epsilon']
    m['epsilon_status'] = eps['status']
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
    for kind in ('all', 'SNV', 'indel'):
        sel = [r for _, _, r in rows if kind == 'all' or r['kind'] == kind]
        scored = [r for r in sel if r['WS'] is not None]
        m['%s_eligible' % kind] = len(sel)
        m['%s_with_ghet_in_window' % kind] = sum(1 for r in sel if r['ghets_in_window'] > 0)
        m['%s_scored' % kind] = len(scored)
        m['%s_scored_fraction' % kind] = len(scored) / len(sel) if sel else float('nan')
        m['%s_scorable_same_read_only' % kind] = sum(1 for r in sel if r['same_read_fragments'] > 0)
        ws = sorted(r['WS'] for r in scored)
        m['%s_WS_median' % kind] = statistics.median(ws) if ws else float('nan')
        for cls in ('contradicted', 'intermediate', 'supported'):
            m['%s_%s' % (kind, cls)] = sum(1 for r in scored if ws_class(r['WS'], cfg) == cls)
            m['%s_%s_fixed_epsilon' % (kind, cls)] = sum(1 for r in scored if ws_class(r['WS_fixed'], cfg) == cls)
        m['%s_class_changed_vs_fixed_epsilon' % kind] = sum(
            1 for r in scored if ws_class(r['WS'], cfg) != ws_class(r['WS_fixed'], cfg))
        frag = [r['fragments'] for r in scored]
        m['%s_fragments_median' % kind] = statistics.median(frag) if frag else float('nan')
        disc = [r['discordant_fraction'] for r in scored if r['fragments'] >= 3 and r['discordant_fraction'] is not None]
        m['%s_discordant_fraction_median' % kind] = statistics.median(disc) if disc else float('nan')
    return m


def write_qc_tsv(cfg, metrics):
    with open(cfg['output'] + '.walker.qc.tsv', 'w', encoding='utf-8') as out:
        out.write('sample\tmetric\tvalue\n')
        for cell, m in metrics.items():
            for k, v in m.items():
                out.write('%s\t%s\t%s\n' % (cell, k, fmt(v)))


def write_qc_pdf(cfg, metrics, qc_rows, pair_rows, eps_res, burden=None):
    import tempfile
    os.environ.setdefault('MPLCONFIGDIR', os.path.join(tempfile.gettempdir(), 'walker_mpl'))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    colours = {'SNV': '#1f6fb2', 'indel': '#d95f02', 'fixed': '#7f7f7f', 'cell': '#1b9e77', 'mate': '#e7298a'}
    lo_thr, hi_thr = cfg['qc_ws_low'], cfg['qc_ws_high']

    def log1p10(x):
        return math.log10(1 + x)

    def thresholds(ax, axis='x', transform=log1p10):
        for t, ls in ((lo_thr, ':'), (hi_thr, '--')):
            (ax.axvline if axis == 'x' else ax.axhline)(transform(t), color='k', ls=ls, lw=0.8)

    def empty(ax, text):
        ax.text(0.5, 0.5, text, ha='center', va='center', transform=ax.transAxes, fontsize=9, color='0.4')
        ax.set_xticks([])
        ax.set_yticks([])

    with PdfPages(cfg['output'] + '.walker.qc.pdf') as pdf:
        for cell in cfg['cells']:
            rows = [r for _, _, r in qc_rows[cell]]
            scored = [r for r in rows if r['WS'] is not None]
            m = metrics[cell]
            eps = eps_res[cell]
            e_cell, e_fix = eps['epsilon'], cfg['epsilon_fixed']

            # Page 1: summary
            fig = plt.figure(figsize=(11.69, 8.27))
            fig.suptitle('Walker %s QC - %s' % (__version__, cell), fontsize=14, x=0.05, ha='left')
            lines = [
                'Somatic VCF: %s' % os.path.basename(cfg['somatic']),
                'Germline VCF: %s   (gHets: het in %s)' % (os.path.basename(cfg['germline']), cfg['ghet_sample'] or cell),
                'Settings: mate linkage %s, min MAPQ %d, min BQ %d, window %d bp, scoring %s' % (
                    'on' if cfg['mate_linkage'] else 'off', cfg['min_mapq'], cfg['min_bq'], cfg['max_insert'],
                    'legacy (2.x)' if cfg['legacy_scoring'] else 'symmetric'),
                '',
                'Background discordance epsilon = %s  [%s]' % (fmt(e_cell, 3), eps['status']),
                '   estimate %s (95%% CI %s-%s) from %d usable gHet pairs, %d / %d minor fragments; fixed epsilon %s' % (
                    fmt(eps['estimate'], 3), fmt(eps['ci_low'], 3), fmt(eps['ci_high'], 3), eps['pairs_usable'],
                    eps['minor_fragments'], eps['pair_fragments'], fmt(e_fix, 3)),
                '   pairs: %d total, %d < %d fragments, %d one haplotype only, %d discordance > %s; untrimmed %s' % (
                    eps['pairs_total'], eps['pairs_few_fragments'], cfg['epsilon_min_fragments'],
                    eps['pairs_one_haplotype'], eps['pairs_high_discordance'],
                    fmt(cfg['epsilon_max_pair_discordance']), fmt(eps['raw_discordance'], 3)),
                '   read-based phase vs phased VCF: %s' % (
                    'agreement %s over %d pairs' % (fmt(eps['phase_agreement'], 3), eps['phase_pairs_compared'])
                    if eps['phase_pairs_compared'] else 'not available'),
                '',
                '%-8s %9s %9s %9s %9s %11s %9s %9s %9s %9s' % ('', 'eligible', 'gHet<win', 'scored', 'same-read',
                                                            'contradict', 'interm.', 'supported', 'changed', 'med. WS'),
            ]
            for kind in ('all', 'SNV', 'indel'):
                lines.append('%-8s %9d %9d %9d %9d %11d %9d %9d %9d %9s' % (
                    kind, m['%s_eligible' % kind], m['%s_with_ghet_in_window' % kind], m['%s_scored' % kind],
                    m['%s_scorable_same_read_only' % kind], m['%s_contradicted' % kind],
                    m['%s_intermediate' % kind], m['%s_supported' % kind],
                    m['%s_class_changed_vs_fixed_epsilon' % kind], fmt(m['%s_WS_median' % kind], 4)))
            lines += ['',
                      'eligible = het in the cell; gHet<win = a gHet within %d bp; same-read = scorable without mate '
                      'linkage;' % cfg['max_insert'],
                      'changed = class differs from the fixed-epsilon score.',
                      'Classes: contradicted WS < %s, supported WS >= %s.' % (fmt(lo_thr), fmt(hi_thr))]
            fig.text(0.05, 0.88, '\n'.join(lines), family='monospace', fontsize=8.5, va='top')
            pdf.savefig(fig)
            plt.close(fig)

            # Page 2: background discordance
            fig, axes = plt.subplots(2, 2, figsize=(11.69, 8.27))
            fig.suptitle('%s - background discordance from gHet pairs' % cell, fontsize=12)
            classified = [(row, classify_pair(row, cfg)) for row in pair_rows[cell]]
            usable = [(row, c) for row, c in classified if c[0] == 'usable']
            high = [(row, c) for row, c in classified if c[0] == 'high_discordance']
            ax = axes[0][0]
            if usable or high:
                bins_d = [i / 40 for i in range(21)]
                ax.hist([c[2] / c[1] for _, c in usable], bins=bins_d, color=colours['cell'], label='usable')
                if high:
                    ax.hist([c[2] / c[1] for _, c in high], bins=bins_d, color='0.7', label='excluded (> max)')
                ax.axvline(e_cell, color=colours['cell'], ls='--', label='epsilon %s' % fmt(e_cell, 3))
                ax.axvline(e_fix, color=colours['fixed'], ls=':', label='fixed %s' % fmt(e_fix, 3))
                ax.set_yscale('log')
                ax.legend(fontsize=7)
            else:
                empty(ax, 'no gHet pairs with >= %d fragments' % cfg['epsilon_min_fragments'])
            ax.set_xlabel('minor-combination fraction per gHet pair')
            ax.set_ylabel('pairs')
            ax = axes[0][1]
            groups = collections.defaultdict(lambda: [0, 0])
            for row, c in usable:
                b = min(c[1], 30) // 5 * 5
                groups[b][0] += c[2]
                groups[b][1] += c[1]
            if groups:
                xs = sorted(groups)
                ys = [groups[x][0] / groups[x][1] for x in xs]
                ci = [wilson_interval(groups[x][0], groups[x][1]) for x in xs]
                ax.errorbar(xs, ys, yerr=[[y - c[0] for y, c in zip(ys, ci)], [c[1] - y for y, c in zip(ys, ci)]],
                            fmt='o-', color=colours['cell'])
                ax.axhline(e_cell, color=colours['cell'], ls='--')
                ax.axhline(e_fix, color=colours['fixed'], ls=':')
            else:
                empty(ax, 'no usable pairs')
            ax.set_xlabel('fragments per pair (binned, 30 = 30+)')
            ax.set_ylabel('pooled discordance')
            ax = axes[1][0]
            dist = collections.defaultdict(lambda: [0, 0])
            for row, c in usable:
                b = min((row[2] - row[1]) // 100 * 100, 900)
                dist[b][0] += c[2]
                dist[b][1] += c[1]
            if dist:
                xs = sorted(dist)
                ax.plot(xs, [dist[x][0] / dist[x][1] for x in xs], 'o-', color=colours['cell'])
                ax.axhline(e_cell, color=colours['cell'], ls='--')
            else:
                empty(ax, 'no usable pairs')
            ax.set_xlabel('distance between gHets (bp, binned)')
            ax.set_ylabel('pooled discordance')
            ax = axes[1][1]
            ph = collections.defaultdict(lambda: [0, 0])
            for row, c in usable:
                if row[7] is not None:
                    b = min((row[2] - row[1]) // 100 * 100, 900)
                    ph[b][0] += int(row[7] == c[3])
                    ph[b][1] += 1
            if ph:
                xs = sorted(ph)
                ax.plot(xs, [ph[x][0] / ph[x][1] for x in xs], 'o-', color='k')
                ax.set_ylim(0, 1.05)
                ax.set_ylabel('agreement read phase vs phased VCF')
                ax.set_xlabel('distance between gHets (bp, binned)')
            else:
                empty(ax, 'no phased VCF supplied (--phased-vcf)')
            fig.tight_layout(rect=(0, 0, 1, 0.95))
            pdf.savefig(fig)
            plt.close(fig)

            # Page 3: impact of the per-cell epsilon
            fig, axes = plt.subplots(2, 2, figsize=(11.69, 8.27))
            fig.suptitle('%s - impact of the per-cell epsilon (%s) vs fixed epsilon (%s)' % (
                cell, fmt(e_cell, 3), fmt(e_fix, 3)), fontsize=12)
            ax = axes[0][0]
            if scored:
                for kind in ('SNV', 'indel'):
                    sel = [r for r in scored if r['kind'] == kind]
                    ax.scatter([log1p10(r['WS_fixed']) for r in sel], [log1p10(r['WS']) for r in sel], s=6,
                               alpha=0.5, color=colours[kind], label=kind)
                lim = max(log1p10(max(r['WS'] for r in scored)), log1p10(max(r['WS_fixed'] for r in scored))) + 0.1
                ax.plot([0, lim], [0, lim], color='0.6', lw=0.8)
                thresholds(ax, 'x')
                thresholds(ax, 'y')
                ax.legend(fontsize=7)
            else:
                empty(ax, 'no scored variants')
            ax.set_xlabel('log10(1 + WS), fixed epsilon')
            ax.set_ylabel('log10(1 + WS), per-cell epsilon')
            ax = axes[0][1]
            ax.axis('off')
            classes = ['contradicted', 'intermediate', 'supported']
            table = [[sum(1 for r in scored if ws_class(r['WS_fixed'], cfg) == a and ws_class(r['WS'], cfg) == b)
                      for b in classes] for a in classes]
            tb = ax.table(cellText=[[str(v) for v in row] for row in table], rowLabels=['fixed: ' + c for c in classes],
                          colLabels=['cell: ' + c for c in classes], loc='center')
            tb.auto_set_font_size(False)
            tb.set_fontsize(8)
            tb.scale(1, 1.6)
            ax.set_title('class changes (rows: fixed epsilon, columns: per-cell epsilon)', fontsize=9)
            ax = axes[1][0]
            ns = list(range(1, 31))
            phi = cfg['artefact_fraction']
            for k_disc, col in ((0, '#1b9e77'), (1, '#d95f02'), (2, '#7570b3')):
                ax.plot(ns, [log1p10(ws_haplotype(n, k_disc, 0, 0, e_cell, phi)) for n in ns], color=col,
                        label='%d REF, per-cell' % k_disc)
                ax.plot(ns, [log1p10(ws_haplotype(n, k_disc, 0, 0, e_fix, phi)) for n in ns], color=col, ls=':',
                        label='%d REF, fixed' % k_disc)
            thresholds(ax, 'y')
            ax.set_xlabel('ALT fragments on the mutated haplotype (one block)')
            ax.set_ylabel('log10(1 + WS)')
            ax.legend(fontsize=6.5)
            ax.set_title('score vs evidence on the mutated haplotype (REF = discordant)', fontsize=9)
            ax = axes[1][1]
            if scored:
                hb = [i / 10 for i in range(0, int(10 * max(log1p10(max(r['WS'] for r in scored)),
                                                         log1p10(max(r['WS_fixed'] for r in scored)))) + 2)]
                ax.hist([log1p10(r['WS_fixed']) for r in scored], bins=hb, histtype='step', color=colours['fixed'],
                        label='fixed epsilon')
                ax.hist([log1p10(r['WS']) for r in scored], bins=hb, histtype='step', color=colours['cell'],
                        label='per-cell epsilon')
                thresholds(ax, 'x')
                ax.legend(fontsize=7)
            else:
                empty(ax, 'no scored variants')
            ax.set_xlabel('log10(1 + WS)')
            ax.set_ylabel('variants')
            fig.tight_layout(rect=(0, 0, 1, 0.95))
            pdf.savefig(fig)
            plt.close(fig)

            # Page 4: Walker scores
            fig, axes = plt.subplots(2, 2, figsize=(11.69, 8.27))
            fig.suptitle('%s - Walker scores' % cell, fontsize=12)
            ax = axes[0][0]
            if scored:
                hb = [i / 10 for i in range(0, int(10 * log1p10(max(r['WS'] for r in scored))) + 2)]
                ax.hist([[log1p10(r['WS']) for r in scored if r['kind'] == k] for k in ('SNV', 'indel')], bins=hb,
                        stacked=True, color=[colours['SNV'], colours['indel']], label=['SNV', 'indel'])
                thresholds(ax, 'x')
                ax.legend(fontsize=7)
            else:
                empty(ax, 'no scored variants')
            ax.set_xlabel('log10(1 + WS)')
            ax.set_ylabel('variants')
            ax = axes[0][1]
            sel = [r for r in scored if r['vaf'] is not None]
            if sel:
                for kind in ('SNV', 'indel'):
                    s2 = [r for r in sel if r['kind'] == kind]
                    ax.scatter([r['vaf'] for r in s2], [log1p10(r['WS']) for r in s2], s=6, alpha=0.5,
                               color=colours[kind], label=kind)
                thresholds(ax, 'y')
                ax.legend(fontsize=7)
            else:
                empty(ax, 'no VAF (FORMAT/AD) available')
            ax.set_xlabel('VAF in the cell')
            ax.set_ylabel('log10(1 + WS)')
            ax = axes[1][0]
            if scored:
                ax.scatter([r['fragments'] for r in scored], [log1p10(r['WS']) for r in scored], s=6, alpha=0.5,
                           c=[colours[r['kind']] for r in scored])
                thresholds(ax, 'y')
            else:
                empty(ax, 'no scored variants')
            ax.set_xlabel('informative fragments')
            ax.set_ylabel('log10(1 + WS)')
            ax = axes[1][1]
            disc = [r['discordant_fraction'] for r in scored if r['fragments'] >= 3 and r['discordant_fraction'] is not None]
            if disc:
                ax.hist(disc, bins=[i / 40 for i in range(21)], color=colours['SNV'])
                top = ax.get_ylim()[1]
                for x, lab in ((0.0, 'true'), (0.25, 'early ampl.'), (0.5, 'lesion')):
                    ax.axvline(x, color='k', ls=':', lw=0.8)
                    ax.text(x + 0.005, top * 0.97, lab, fontsize=7, va='top')
            else:
                empty(ax, 'no variants with >= 3 informative fragments')
            ax.set_xlabel('discordant fraction per variant (>= 3 fragments; LiRA expectations marked)')
            ax.set_ylabel('variants')
            fig.tight_layout(rect=(0, 0, 1, 0.95))
            pdf.savefig(fig)
            plt.close(fig)

            # Page 5: informativeness
            fig, axes = plt.subplots(2, 2, figsize=(11.69, 8.27))
            fig.suptitle('%s - informativeness' % cell, fontsize=12)
            ax = axes[0][0]
            edges = [0, 50, 100, 150, 200, 300, 400, 500, 750, 1000]
            xs, y_all, y_same, ns_ = [], [], [], []
            for a, b in zip(edges[:-1], edges[1:]):
                sel = [r for r in rows if r['nearest_ghet'] is not None and a <= r['nearest_ghet'] < b]
                if sel:
                    xs.append((a + b) / 2)
                    y_all.append(sum(1 for r in sel if r['WS'] is not None) / len(sel))
                    y_same.append(sum(1 for r in sel if r['same_read_fragments'] > 0) / len(sel))
                    ns_.append(len(sel))
            if xs:
                ax.plot(xs, y_all, 'o-', color=colours['mate'], label='scored (with mate linkage)'
                        if cfg['mate_linkage'] else 'scored')
                ax.plot(xs, y_same, 's--', color=colours['SNV'], label='scorable on the same read only')
                ax.set_ylim(0, 1.05)
                ax.legend(fontsize=7)
            else:
                empty(ax, 'no eligible variants')
            ax.set_xlabel('distance to the nearest gHet (bp)')
            ax.set_ylabel('fraction of eligible variants')
            ax = axes[0][1]
            if scored:
                top = max(r['fragments'] for r in scored)
                hb = list(range(0, min(top, 60) + 2))
                ax.hist([[min(r['same_read_fragments'], 60) for r in scored],
                         [min(r['mate_only_fragments'], 60) for r in scored]], bins=hb,
                        color=[colours['SNV'], colours['mate']], label=['same read', 'mate only'])
                ax.legend(fontsize=7)
            else:
                empty(ax, 'no scored variants')
            ax.set_xlabel('informative fragments per scored variant (60 = 60+)')
            ax.set_ylabel('variants')
            ax = axes[1][0]
            per_chrom = collections.OrderedDict()
            for chrom, _, r in qc_rows[cell]:
                c = per_chrom.setdefault(chrom, [0, 0])
                c[0] += 1
                c[1] += int(r['WS'] is not None)
            if per_chrom:
                names = list(per_chrom)
                ax.bar(range(len(names)), [per_chrom[n][0] for n in names], color='0.8', label='eligible')
                ax.bar(range(len(names)), [per_chrom[n][1] for n in names], color=colours['cell'], label='scored')
                ax.set_xticks(range(len(names)))
                ax.set_xticklabels(names, rotation=90, fontsize=6)
                ax.legend(fontsize=7)
            else:
                empty(ax, 'no eligible variants')
            ax.set_ylabel('variants')
            ax = axes[1][1]
            if scored:
                ax.hist([min(r['ghets_informative'], 10) for r in scored], bins=range(1, 12), color=colours['SNV'])
            else:
                empty(ax, 'no scored variants')
            ax.set_xlabel('informative gHets per scored variant (10 = 10+)')
            ax.set_ylabel('variants')
            fig.tight_layout(rect=(0, 0, 1, 0.95))
            pdf.savefig(fig)
            plt.close(fig)

            # Page 6: 96-channel profiles of the candidate SNVs by Walker class; page 7: burden
            if cfg['reference']:
                profile_page(pdf, plt, cfg, cell, rows, empty, fmt)
                if cfg.get('signatures'):
                    signature_page(pdf, plt, cfg, cell, rows)
            if burden and cell in burden:
                burden_page(pdf, plt, cfg, cell, burden[cell])


def burden_page(pdf, plt, cfg, cell, b):
    fig, axes = plt.subplots(1, 2, figsize=(11.69, 8.27), gridspec_kw={'width_ratios': [1.4, 1]})
    fig.suptitle('%s - linked-read SNV rate by composite coverage (after LiRA)' % cell, fontsize=12)
    ax = axes[0]
    tab = [t for t in b['table'] if t['P_adjusted'] > 0]
    if tab:
        cs = [t['c'] for t in tab]
        to_gbp = 1e9
        ax.errorbar(cs, [t['rate'] * to_gbp for t in tab],
                    yerr=[[(t['rate'] - t['rate_low']) * to_gbp for t in tab],
                          [(t['rate_high'] - t['rate']) * to_gbp for t in tab]], fmt='o', color='#1f6fb2',
                    label='M_c / P_c (Jeffreys 95%)')
        if b['fit']:
            T, K, p, _ = b['fit']
            ax.plot(cs, [(K * p ** (c - 2) + T) * to_gbp for c in cs], color='#d95f02',
                    label='fit K p^(c-2) + T (p = %.2f)' % p)
            ax.axhline(T * to_gbp, color='#d95f02', ls='--', label='T (p free)')
        if b['fit05']:
            T5, K5, _, _ = b['fit05']
            ax.plot(cs, [(K5 * 0.5 ** (c - 2) + T5) * to_gbp for c in cs], color='#7570b3',
                    label='fit with p = 0.5 (LiRA code)')
            ax.axhline(T5 * to_gbp, color='#7570b3', ls='--', label='T (p = 0.5)')
        pr = b['pooled']
        ax.axhline(pr[0] * to_gbp, color='#1b9e77', ls=':', label='pooled c >= %d' % cfg['burden_min_c'])
        ax.set_yscale('symlog', linthresh=1)
        ax.set_ylim(bottom=0)
        ax.legend(fontsize=7)
    else:
        ax.text(0.5, 0.5, 'no power (no linked positions in the sampled blocks)', ha='center', transform=ax.transAxes)
    ax.set_xlabel('composite coverage c (fragments on the mutated haplotype)')
    ax.set_ylabel('SNVs per Gbp (haploid)')
    ax = axes[1]
    ax.axis('off')
    lines = ['blocks: %d x %d bp (%s of %s autosomal bp)' % (
                 b['blocks'], cfg['burden_block_size'], fmt(b['sampled_bp'], 3), fmt(b['autosomal_bp'], 3)),
             'powered position-haplotypes (c >= 2): %s' % fmt(b['powered_fraction'], 3),
             'discordance-free candidate SNVs with c >= 2: %d' % b['variants_with_c'], '',
             'autosomal SNVs per diploid genome:',
             '  fit, p free (T x 2 x autosomal bp): %s  [p = %s]' % (
                 fmt(b['burden_fit'], 4), fmt(b['fit'][2], 2) if b['fit'] else 'NA'),
             '  fit, p = 0.5 (LiRA code): %s' % fmt(b['burden_fit05'], 4),
             '  pooled c >= %d: %s (95%% %s - %s)' % (cfg['burden_min_c'], fmt(b['burden_pooled'], 4),
                                                   fmt(b['burden_pooled_low'], 4), fmt(b['burden_pooled_high'], 4)),
             '', '%3s %5s %12s %12s %6s %s' % ('c', 'M_c', 'P_sampled', 'P_adjusted', 'd_c', 'source')]
    for t in b['table']:
        if t['P_sampled'] or t['M']:
            lines.append('%3d %5d %12d %12.4g %6.3f %s' % (t['c'], t['M'], t['P_sampled'], t['P_adjusted'], t['d'],
                                                         t['d_source']))
    lines += ['', 'free p ~ typical artefact fraction on the haplotype;',
              'p near 0.5 and similar T = robust estimate.',
              '', 'Rate among the candidate SNVs that reach Walker: upstream',
              'losses (QUAL, GQ, VAF, min ALT reads) are not included,',
              'so this is a lower bound on the true burden.']
    ax.text(0, 1, '\n'.join(lines), family='monospace', fontsize=7.5, va='top', transform=ax.transAxes)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    pdf.savefig(fig)
    plt.close(fig)


TYPE_COLOURS = ['#03BCEE', '#010101', '#E32926', '#CAC9C9', '#A1CE63', '#EBC6C4']


def signature_page(pdf, plt, cfg, cell, rows):
    """QC page: reference (PTA artefact) signatures next to the Walker classes: profiles, cosine table, shares."""
    ps = profile_summary(cfg, rows)
    sigs = ps['signatures']
    nrow = (len(sigs) + 1) // 2
    fig = plt.figure(figsize=(11.69, 8.27))
    fig.suptitle('%s - Walker classes vs reference signatures (%s)' % (cell, os.path.basename(cfg['signatures_path'])),
                 fontsize=12)
    gs = fig.add_gridspec(nrow + 1, 2, height_ratios=[1] * nrow + [1.3], hspace=0.6, wspace=0.12)
    for i, (name, sig, _, _) in enumerate(sigs):
        ax = fig.add_subplot(gs[i // 2, i % 2])
        ax.bar(range(96), sig, color=[TYPE_COLOURS[j // 16] for j in range(96)], width=0.8)
        ax.set_xlim(-0.6, 95.6)
        ax.set_xticks([])
        ax.tick_params(axis='y', labelsize=6)
        ax.set_title(name, fontsize=8, loc='left')
    ax = fig.add_subplot(gs[nrow, :])
    ax.axis('off')
    classes = list(PROFILE_CLASSES)
    lines = ['cosine similarity (rows: signatures; columns: Walker classes of the candidate SNVs, n in brackets)', '',
             '%-18s' % '' + ''.join('%20s' % ('%s (%d)' % (c.replace('all candidates', 'all'), ps['n'][c]))
                                    for c in classes) + '%14s %10s' % ('share unsc.', 'fit cos')]
    for name, _, cos, (w, fit) in sigs:
        lines.append('%-18s' % name[:18] + ''.join('%20s' % fmt(cos[c], 3) for c in classes)
                     + '%14s %10s' % (fmt(w, 3), fmt(fit, 3)))
    lines += ['', 'Expected if Walker separates artefacts from true mutations: contradicted similar to the PTA signatures, '
                  'supported not.',
              'share unsc. = least-squares w with unscored ~ w x signature + (1-w) x supported (indicative; compare with '
              'the contradicted-based share on the previous page).']
    ax.text(0, 1, '\n'.join(lines), family='monospace', fontsize=7.5, va='top', transform=ax.transAxes)
    pdf.savefig(fig)
    plt.close(fig)


def profile_page(pdf, plt, cfg, cell, rows, empty, fmt):
    """QC page: 96-channel profiles of the candidate SNVs by Walker class."""
    lo_thr, hi_thr = cfg['qc_ws_low'], cfg['qc_ws_high']
    ps = profile_summary(cfg, rows)
    type_colours = ['#03BCEE', '#010101', '#E32926', '#CAC9C9', '#A1CE63', '#EBC6C4']
    fig = plt.figure(figsize=(11.69, 8.27))
    fig.suptitle('%s - 96-channel profiles of candidate SNVs by Walker class (per-cell epsilon)' % cell,
                 fontsize=12)
    gs = fig.add_gridspec(5, 1, height_ratios=[1, 1, 1, 1, 0.9], hspace=0.45)
    for k, cls in enumerate(PROFILE_CLASSES):
        ax = fig.add_subplot(gs[k, 0])
        prof = ps['profiles'][cls]
        n = ps['n'][cls]
        if prof is None:
            empty(ax, '%s: no SNVs' % cls)
            continue
        ax.bar(range(96), prof, color=[type_colours[i // 16] for i in range(96)], width=0.8)
        ax.set_xlim(-0.6, 95.6)
        ax.set_xticks([])
        ax.tick_params(axis='y', labelsize=6)
        ax.set_ylabel('fraction', fontsize=7)
        label = {'supported': 'supported (WS >= %s)' % fmt(hi_thr),
                 'contradicted': 'contradicted (WS < %s, >= %d fragments)' % (
                     fmt(lo_thr), cfg['profile_min_fragments']),
                 'unscored': 'unscored (no informative gHet)',
                 'all candidates': 'all candidate SNVs'}[cls]
        ax.text(0.005, 0.95, '%s, n = %d' % (label, n), transform=ax.transAxes, fontsize=8, va='top')
        if k == 0:
            for t, name in enumerate(SBS_TYPES):
                ax.text(t * 16 + 7.5, 1.02, name, transform=ax.get_xaxis_transform(), ha='center',
                        fontsize=8, color=type_colours[t], weight='bold')
    ax = fig.add_subplot(gs[4, 0])
    ax.axis('off')
    pr = ps['profiles']
    lines = [
        'cosine similarity: supported vs contradicted %s; unscored vs contradicted %s; unscored vs supported %s'
        % (fmt(cosine(pr['supported'], pr['contradicted']), 3),
           fmt(cosine(pr['unscored'], pr['contradicted']), 3),
           fmt(cosine(pr['unscored'], pr['supported']), 3)),
        'per-cell vs fixed epsilon: supported %s (n %d vs %d), contradicted %s (n %d vs %d)' % (
            fmt(cosine(pr['supported'], pr['supported (fixed eps)']), 3), ps['n']['supported'],
            ps['n']['supported (fixed eps)'],
            fmt(cosine(pr['contradicted'], pr['contradicted (fixed eps)']), 3), ps['n']['contradicted'],
            ps['n']['contradicted (fixed eps)']),
    ]
    for target in ('unscored', 'all candidates'):
        w, fit = ps['share_' + target]
        lines.append('indicative artefact share of %s: %s (profile = w x contradicted + (1-w) x supported; '
                     'fit cosine %s)' % (target, fmt(w, 3), fmt(fit, 3)))
    lines.append('excluded SNVs: %d not candidates (FILTER/FT), %d REF differs from the FASTA, %d no context'
                 % (ps['non_candidate'], ps['mismatch'], ps['no_context']))
    if not (ps['n']['supported'] >= cfg['profile_min_variants']
            and ps['n']['contradicted'] >= cfg['profile_min_variants']):
        lines.append('artefact share not estimated: fewer than %d supported or contradicted SNVs'
                     % cfg['profile_min_variants'])
    ax.text(0, 1, '\n'.join(lines), family='monospace', fontsize=7.5, va='top', transform=ax.transAxes)
    pdf.savefig(fig)
    plt.close(fig)


# ---------------------------------------------------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------------------------------------------------
def main(argv=None):
    args = parse_args(argv)
    sm = bam_samples(args.bam)
    somatic = pysam.VariantFile(args.somatic)
    germline = pysam.VariantFile(args.germline)
    vcf_samples = list(somatic.header.samples)
    if args.sample:
        for s in args.sample:
            if s not in vcf_samples:
                sys.exit('walker: sample %s is not in %s' % (s, args.somatic))
            if s not in sm:
                sys.exit('walker: no BAM with SM %s' % s)
        cells = list(args.sample)
    else:
        cells = [s for s in vcf_samples if s in sm]
    if not cells:
        sys.exit('walker: no somatic VCF sample has a BAM (SM tags: %s)' % ', '.join(sm))
    for cell in cells:
        gs = args.ghet_sample or cell
        if gs not in germline.header.samples:
            sys.exit('walker: sample %s is not in the germline VCF %s' % (gs, args.germline))
    if args.reference and not os.path.exists(args.reference):
        sys.exit('walker: reference FASTA %s not found' % args.reference)
    signatures = []
    if args.signatures:
        if not os.path.exists(args.signatures):
            sys.exit('walker: signatures file %s not found' % args.signatures)
        signatures = load_signatures(args.signatures, args.signatures_exclude)
    for path in args.phased_vcf or []:
        if not os.path.exists(path):
            sys.exit('walker: phased VCF %s not found' % path)

    bam_contigs = set()
    with pysam.AlignmentFile(sm[cells[0]][0], 'rb') as bam:
        bam_contigs = set(bam.references)
    som_contigs = contig_order(args.somatic, somatic.header)
    missing = [c for c in som_contigs if c not in bam_contigs]
    if missing:
        sys.stderr.write('walker: warning: somatic contigs not in the BAM (check chromosome naming): %s\n'
                         % ', '.join(missing[:10]))
    lengths = {c: somatic.header.contigs[c].length for c in somatic.header.contigs}
    for c in germline.header.contigs:
        lengths.setdefault(c, germline.header.contigs[c].length)

    cfg = {
        'argv': ['walker.py'] + (argv if argv is not None else sys.argv[1:]),
        'germline': os.path.abspath(args.germline), 'somatic': os.path.abspath(args.somatic),
        'output': args.output, 'formats': args.format, 'threads': args.threads, 'cells': cells,
        'cell_bams': {c: sm[c] for c in cells}, 'ghet_sample': args.ghet_sample,
        'phased_vcfs': [os.path.abspath(p) for p in (args.phased_vcf or [])],
        'min_mapq': args.min_mapq, 'min_bq': args.min_bq, 'max_insert': args.max_insert,
        'mate_linkage': not args.no_mate_linkage, 'include_improper_pairs': args.include_improper_pairs,
        'legacy_scoring': args.legacy_scoring, 'ghet_pooling': not args.no_ghet_pooling,
        'artefact_fraction': args.artefact_fraction,
        'signatures': signatures, 'signatures_path': args.signatures, 'known_info': args.known_info, 'epsilon': args.epsilon, 'epsilon_fixed': args.epsilon_fixed,
        'epsilon_min': args.epsilon_min, 'epsilon_max': args.epsilon_max, 'epsilon_stride': args.epsilon_stride,
        'epsilon_min_fragments': args.epsilon_min_fragments, 'epsilon_min_pairs': args.epsilon_min_pairs,
        'epsilon_max_pair_discordance': args.epsilon_max_pair_discordance,
        'qc_ws_low': args.qc_ws_low, 'qc_ws_high': args.qc_ws_high,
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
    cfg['epsilon_by_cell'] = {cell: eps_res[cell]['epsilon'] for cell in cells}
    for cell in cells:
        e = eps_res[cell]
        sys.stderr.write('walker: %s epsilon %s (%s; %d usable gHet pairs)\n'
                         % (cell, fmt(e['epsilon'], 4), e['status'], e['pairs_usable']))

    # Pass 2: score and write
    som_bins = make_bins(som_contigs, lengths, args.bin_size)
    qc_rows, total = write_outputs(cfg, som_bins, eps_res, pair_rows)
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
            burden[cell] = estimate_burden(cfg, cell, qc_rows[cell], power[cell], info, cfg['epsilon_by_cell'][cell],
                                           pair_rows[cell])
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
            sys.stderr.write('walker: %s burden (autosomal SNVs per diploid genome): fit %s, pooled c>=%d %s\n'
                             % (cell, fmt(b['burden_fit'], 4), args.burden_min_c, fmt(b['burden_pooled'], 4)))
        if 'txt' in args.format:
            with open(args.output + '.walker.burden.txt', 'w', encoding='utf-8') as out:
                out.write('sample\tc\tM\tP_sampled\tP_adjusted\td\td_source\trate\trate_low\trate_high\n')
                for cell in cells:
                    for t in burden[cell]['table']:
                        out.write('\t'.join([cell] + [fmt(t[k]) for k in ('c', 'M', 'P_sampled', 'P_adjusted', 'd',
                                                                          'd_source', 'rate', 'rate_low',
                                                                          'rate_high')]) + '\n')
    write_qc_tsv(cfg, metrics)
    if 'pdf' in args.format:
        write_qc_pdf(cfg, metrics, qc_rows, pair_rows, eps_res, burden)
    sys.stderr.write('walker: %d records written\n' % total)
    return 0


if __name__ == '__main__':
    sys.exit(main())
