# Walker

Linked-read evidence for somatic variants in single-cell (PTA) whole-genome sequencing. Walker phases each somatic
candidate with nearby germline heterozygous SNVs (gHets) through the reads and read pairs that cover both, following the
idea of LiRA (Bohrson et al., *Nat Genet* 2019). It is used by [PTATO](https://github.com/ToolsVanBox/PTATO_2) to
calibrate the PTA-artefact probability cutoff per cell.

## Method

For a candidate that is heterozygous in a cell, Walker takes every read pair (fragment) that covers the candidate and a
gHet within `--max-insert` bp, on the same read or on the mate. Overlapping mates count once; if they disagree at a
site the fragment counts as "other". Each fragment is assigned to a haplotype by its gHet allele(s).

A PTA artefact arises on one template copy, so, like a true mutation, it sits on one haplotype. On that (mutated)
haplotype a true mutation shows ALT on every fragment (REF only at the background rate ε); an artefact shows ALT on
only part of the fragments. On the other haplotype both show REF. The other haplotype's fragments are therefore
equally likely under both hypotheses and carry no evidence - as in LiRA, where composite coverage is the ALT reads on
the mutated haplotype and discordant reads are its REF reads. Per haplotype block, with a = ALT and r = REF fragments
per haplotype, two models are compared with equal priors for each haplotype h that carries at least one ALT fragment
(the candidate was called from ALT reads, so "mutation on the haplotype without ALT, every ALT fragment an error" is
not scored; with ALT on both haplotypes both orientations are):

- true h: ALT on h at 1 - ε, REF on h at ε; the other haplotype ALT at ε;
- artefact h: ALT on h at φ (`--artefact-fraction`, default 0.5 = LiRA's expectation for lesion-derived artefacts),
  REF at 1 - φ; the other haplotype ALT at ε.

With the noise mixture (below) "at ε" becomes "at ε on a clean locus, at q on a noisy one", the locus being noisy with
probability w (depending on the link's depth and distance), in the true model and for the other haplotype.

WS = -10·log10 P(artefact | data). About 5 ALT fragments on the mutated haplotype without REF there give WS ≈ 15; one
REF fragment there with one ALT gives WS ≈ 0.03-0.3 (ε 0.001-0.01). Artefacts in (nearly) all copies of a haplotype (φ ≈ 1, the first
amplification round) cannot be told from true mutations by any linkage method. Walker 2.x (and the first 3.0.0
draft) counted the other haplotype's REF fragments as support, which inflated WS with the total linked depth.

**Haplotype-level pooling.** The gHets around a candidate are phased into haplotype blocks from the reads themselves
(read-backed phase: gHet pairs linked by >= 2 fragments with a minor fraction <= `--epsilon-max-pair-discordance`,
strongest links first; a gHet seen only in linking fragments can connect two others). Blocks that no fragment connects
are joined with `--phased-vcf` (e.g. SHAPEIT; the gHet sample's column) where a block has phased gHets, by majority
vote. Every fragment is assigned to a haplotype per block (fragments whose gHet alleles disagree within a block count
as "other") and counted once per block. `WS` is the mean over blocks with at least one ALT fragment.
`--no-ghet-pooling` scores the mean of per-gHet scores instead (`WS_ghet_mean` in the TXT output is always written).

**ε per cell.** In a diploid region, two gHets linked by fragments show only two of the four allele combinations. The
minor-combination rate over gHet pairs is the empirical background discordance of the cell (amplification and
sequencing errors at either site, chimeric fragments, mismapping) - the same kind of two-site observation as a
candidate-gHet link. Pairs are taken from every `--epsilon-stride`-th gHet; a pair is used when it has at least
`--epsilon-min-fragments` fragments, both haplotypes are seen on its majority diagonal (excludes false hets and
allelic dropout) and its minor fraction is at most `--epsilon-max-pair-discordance` (excludes copy-number and
mapping problems). The single pooled estimate is ε = (minor + 0.5) / (fragments + 1), bounded by
`--epsilon-min`/`--epsilon-max` (`--noise-model single`; always reported as `epsilon_single` and used for
`WS_single_epsilon`). With fewer than `--epsilon-min-pairs` usable pairs Walker falls back to `--epsilon-fixed`. Every
score is also computed with `--epsilon-fixed` (`WS_fixed_epsilon`).

**gHet QC.** A gHet with at least `--ghet-qc-min-pairs` (3) judged pairs (>= `--epsilon-min-fragments` fragments), of
which at least `--ghet-qc-bad-share` (50%) are discordant (>= 2 minor fragments and minor fraction
> `--ghet-qc-pair-discordance`, 5%), is out of step with its neighbours (false het call, copy number, paralogous
sequence, disturbed region) and is not used: genome-wide from the pass-1 pairs, and locally from the fragments in each
candidate's window. `--no-ghet-qc` switches it off.

**Noise mixture (default, `--noise-model mixture`).** In PTA data the pair discordance is not one number: it rises with
depth (over-amplified regions) and with the distance between the two sites (template switching between the homologues,
chimeras). Walker therefore fits, per cell and on the pairs after gHet QC, P(k discordant of n) =
(1 - w) Bin(k; n, ε) + w Bin(k; n, q) with logit w = a + b ln(depth) + c distance (EM; depth and distance capped at the
pairs' 99th percentiles). ε is the clean-locus rate, q the rate at noisy loci, w the share of noisy loci for a link
with that depth and distance. In scoring, each haplotype block uses w at its total fragment count and its distance to
the nearest gHet. Without a distinct noisy component (mean w < 0.5% or q < 3ε) Walker uses one ε from the pairs after
gHet QC. The QC report compares observed and model discordance per depth and distance bin.

**Learned artefact model (after scoring).** WS fixes φ at 0.5 and gives artefacts and true mutations equal priors.
After all candidates are scored, Walker fits per cell and variant type a mixture over the scored candidates
(`candidate = yes`, at least one informative block): a true mutation (prior 1 - π) or an artefact (prior π) on a
fraction φ of its haplotype's copies, φ from a discrete distribution on 0.1 ... 0.9 (EM; pseudo-count 0.5 per grid
point). Per block the likelihoods are those of WS (same orientations, same noise model); several blocks multiply.
Outputs per candidate: `P_artefact` (posterior with the learned prior; VCF `WSP`) and `WS_learned` (WS with the
learned φ distribution and equal priors). With φ fixed at 0.5 and π = 0.5 the posterior equals the WS probability.
Artefacts on (nearly) all copies of their haplotype (φ ≈ 1) look exactly like true mutations, so the grid stops at 0.9
and `P_artefact` and the expected FDR derived from it are lower bounds; the QC report compares them with a
signature-based artefact share (`--signature-check`). The fit needs `--artefact-model-min-candidates` (50) candidates
(indels with fewer use the SNV fit); not with `--legacy-scoring` or `--no-ghet-pooling`; off with
`--no-artefact-model`. WS and its classes are unchanged; "supported (posterior)" (`--posterior-supported`, 0.1) is a
QC-report class for now.

## Mutation burden (`--burden`)

A rate estimate after LiRA (Bohrson et al. 2019, Methods: power estimation, aggregate power, rate calculation):

- **Composite coverage** of a candidate SNV (LiRA's compare step): per gHet, the orientation with more ALT fragments;
  concordant = ALT fragments on that haplotype, discordant = REF fragments on it; composite coverage = the maximum
  over the candidate's discordance-free gHets (`composite_c` in the TXT output).
  M_c = number of such candidate SNVs (FILTER PASS, autosomes, het in the cell) with composite coverage c.
- **Power map** on `--burden-blocks` random autosomal blocks of `--burden-block-size` bp (fixed seed): for every position
  and haplotype, the number of fragments of that haplotype covering the position (BQ >= `--min-bq`) and a gHet within
  `--max-insert`, maximised over gHets. Haplotypes across gHets come from `--phased-vcf` when given (LiRA used SHAPEIT
  for the same purpose); otherwise each gHet's REF allele is taken as haplotype 0, exact where a position links to one
  gHet. P_c = the count of position-haplotypes with value c, scaled to the autosomes.
- **Adjustment** for true variants lost to a noise-discordant fragment: P_c x (1 - d_c), with d_c measured as in LiRA
  on the gHet pairs (share of usable pairs with c concordant fragments that have any discordant fragment); where
  fewer than 20 pairs have that c, d_c = 1 - (1 - ε)^c. LiRA's bulk term is not used (germline filtering is SMuRF's
  job).
- **Rate** per c: Jeffreys (M_c + 1/2) / (P_c + 1) with a 95% interval; Poisson ML fit of LiRA's
  rate(c) = K p^(c-2) + T (decaying error component plus true rate T), once with p free (the paper) and once with
  p = 0.5 (LiRA's code), and a pooled rate over c >= `--burden-min-c`. An artefact on half of a haplotype's copies
  shows c ALT and no REF fragments with probability 0.5^c, so the free p estimates the typical artefact fraction; p near
  0.5 with similar T values indicates a robust estimate (the short c range at 10-12x makes the free fit less stable).
  Burden = rate x 2 x autosomal bp (autosomal SNVs per diploid genome).
- **Posterior-weighted rate** (with the learned artefact model): M_c replaced by the expected number of true variants,
  the sum of 1 - P_artefact over the same candidates (`M_posterior` in the burden table), pooled over c >=
  `--burden-min-c` (`burden_snvs_posterior`). Removes the artefacts the model can see; haplotype-clonal artefacts remain.

The estimate covers the candidate SNVs that reach Walker: losses upstream (joint-calling QUAL, GQ, VAF, minimum ALT
reads) are not included, so it is a lower bound unless corrected with a separate sensitivity estimate (e.g. germline-het
sensitivity). Outputs: QC TSV `burden_*` metrics, `<prefix>.walker.burden.txt` (`-f txt`), the QC burden page (`-f pdf`).

## Usage

```
python walker.py -g germline.vcf.gz -s somatic.vcf.gz -b cell.bam -o CELL -t 8 -f vcf -f bed -f txt -f pdf
```

Both VCFs must be bgzipped and indexed; BAMs indexed. A BAM is matched to a VCF sample by its read-group `SM` tag.
Contig names must be the same in all inputs (Walker warns when somatic contigs are missing from the BAM).

| Option | Default | |
|---|---|---|
| `--sample` | all VCF samples with a BAM | cells to score (repeatable) |
| `--ghet-sample` | the cell | sample whose genotype defines the gHets (PTATO: the normal - recovers true hets that the cell genotypes as hom at low depth; the phased VCF column of this sample joins blocks) |
| `--no-ghet-pooling` | off | mean of per-gHet scores instead of haplotype-block pooling |
| `--min-mapq` / `--min-bq` | 20 / 20 | read and base filters (2.x: 0 / 0) |
| `--max-insert` | 1000 | window for mates and gHets (bp) |
| `--no-mate-linkage` | off | same-read linkage only (2.x) |
| `--include-improper-pairs` | off | also use reads that are not in a proper pair (2.x) |
| `--epsilon` | `auto` | per-cell estimate, or a fixed number (one ε, no mixture) |
| `--epsilon-fixed` | 0.001 | fallback and QC comparison |
| `--noise-model` | `mixture` | `mixture`: clean/noisy loci, share depending on depth and distance; `single`: one pooled ε (before 2026-11-30) |
| `--no-ghet-qc` | off | keep gHets that are discordant with most of their neighbours |
| `--ghet-qc-min-pairs` / `--ghet-qc-pair-discordance` / `--ghet-qc-bad-share` | 3 / 0.05 / 0.5 | gHet QC (above) |
| `--legacy-scoring` | off | 2.x scoring (base qualities as counts, probabilities 1e-3/0.5/0.9, uninformative gHets in the mean; numerically stable) |
| `--phased-vcf` | none | phased VCF(s) (e.g. SHAPEIT) to compare read-based and statistical phase in the QC report |
| `--reference` | none | indexed FASTA; enables the 96-channel profiles in the QC report |
| `--profile-min-fragments` | 3 | informative fragments needed to call a variant "contradicted" in the profiles |
| `--profile-min-variants` | 20 | supported and contradicted SNVs needed to estimate the artefact share of the unscored candidates |
| `--qc-ws-low` / `--qc-ws-high` | 1 / 10 | class boundaries in the QC report |
| `--artefact-fraction` | 0.5 | φ of the artefact model in WS |
| `--no-artefact-model` | off | do not fit the learned artefact model (no `P_artefact`, `WS_learned`) |
| `--artefact-model-min-candidates` | 50 | scored candidates needed to fit a variant type (indels with fewer use the SNV fit) |
| `--posterior-supported` | 0.1 | P_artefact at or below this = "supported (posterior)" in the QC report (provisional) |
| `--signature-check` | none | `ARTEFACT,TRUE1[,TRUE2...]` columns of `--signatures` (artefact first, then the signatures expected for true mutations, e.g. `PTA_f_proposed,SBS1,SBSblood,SBS18,SBS86,SBS87`): NNLS artefact share per P_artefact band; true signatures with cosine > 0.8 to the artefact (e.g. SBS30) are flagged |
| `--known-info` | none | INFO key of known population variants (e.g. `GNOMAD_COMMON`): scored, but not candidates in the QC profiles and the burden (PTATO passes it) |
| `--signatures` / `--signatures-exclude` | none | reference 96-channel signatures (TSV, `channel` column) compared with the Walker classes in the QC report (needs `--reference`) |
| `--burden` | off | LiRA-style rate / burden estimate (see above) |
| `--burden-blocks` / `--burden-block-size` | 300 / 100000 | sampled autosomal blocks for the power map |
| `--burden-min-c` / `--burden-max-c` | 5 / 30 | pooled-rate threshold / composite-coverage cap |
| `--bin-size` | 1e7 | parallel work unit |

Profiles use candidate SNVs only: FILTER PASS (or empty) and, if present, the cell's FORMAT/FT PASS (in PTATO the
input is SMuRF's per-cell filtered VCF, so all records are candidates). Only ~25% of candidates are typically within
reach of a gHet, so the unscored class still contains artefacts; the mixture estimate shows how many, assuming the
supported and contradicted profiles represent true mutations and artefacts.

Every candidate is scored only for cells in which it is heterozygous (GT); MNVs and symbolic alleles are not scored.
gHets are biallelic SNVs, heterozygous in the gHet sample.

## Outputs

| File | Content |
|---|---|
| `<prefix>.walker.vcf` (`-f vcf`) | the somatic VCF, every record exactly once, with FORMAT `WS`, `WSN` (informative gHets), `WSF` (informative fragments), `WSD` (discordant fraction), `WSP` (P_artefact, learned artefact model) for scored cells; header lines `##walkerVersion`, `##walkerCommand`, `##walkerEpsilon`, `##walkerArtefactModel` |
| `<prefix>.walker.bed` (`-f bed`) | chrom, start, end, sample, WS of scored candidates |
| `<prefix>.walker.txt` (`-f txt`) | one row per candidate and cell, with header: counts, WS, WS with the fixed ε and with the single pooled ε, gHets that failed QC, the noisy-locus share used (`noise_w`), `WS_learned` and `P_artefact`, `block_counts` (h0ALT,h0REF,h1ALT,h1REF,w per haplotype block), fragments on the same read / mate only, nearest gHet, VAF, per-gHet `pos:Ra,Rr,Aa,Ar,o:score` (score `qc` = gHet failed QC) |
| `<prefix>.walker.pairs.txt` (`-f txt`) | the gHet pairs used for ε: allele-combination counts, phased-VCF orientation, status |
| `<prefix>.walker.qc.tsv` (always) | QC metrics per cell (`sample`, `metric`, `value`) |
| `<prefix>.walker.qc.pdf` (`-f pdf`) | QC report per cell: overview (noise model, classes, burden headline, profile summary, warnings); background discordance (pairs by discordance and QC status, observed vs model by depth and distance, fitted share of noisy loci); impact of the noise model (WS vs single ε, class counts for fixed / single / model, score curves, WS vs depth); learned artefact model (φ distribution, posterior by WS class, expected FDR vs number of calls, model vs signature share); Walker scores (distribution, against VAF and fragments, discordant fraction with the LiRA expectations); informativeness; with `--reference` 96-channel profiles by class (shared y-axis); with `--signatures` the reference signatures and their cosine with each class; with `--burden` the rate by composite coverage (headline: pooled rate and p = 0.5 fit; free-p fit as a diagnostic with a warning when it collapses; c without SNVs as upper bounds) |

## Tests

```
python3 -m unittest discover -s tests -v
```

The tests build synthetic data (`tests/make_fixtures.py`; needs `samtools`, `bgzip`, `tabix`) covering cis/trans
symmetry, artefacts, mate-only linkage, overlapping mates, supplementary alignments, insertions, deletions, bin
boundaries, MAPQ-0 reads and the ε estimate, and check that 1 and n threads give identical output. If the PyVCF API is
installed (`pip install PyVCF3`), they also check that 3.0.0 with all 2.x switches reproduces 2.2.0 where 2.2.0 had no
bug.

## Container

```
docker build -t walker:3.0.0 .
docker run --rm walker:3.0.0 python /walker/walker.py --version
```

The image has no ENTRYPOINT (needed for Nextflow with Docker / Google Batch).

See [CHANGELOG.md](CHANGELOG.md) for the changes from 2.2.0.
