<p align="center"><img src="docs/logo/dioscuri_logo.png" alt="Dioscuri" width="560"></p>

# Dioscuri

**DI**scovery **O**f **S**omatic **C**hanges **U**sing **R**ead-linked **I**nference: telling true somatic mutations
from PTA artefacts in single cells with linked reads. Castor and Pollux, the Dioscuri, are twins who look alike - like a
true mutation and a PTA artefact, until the haplotype is checked.

Dioscuri phases each somatic candidate with nearby germline heterozygous SNVs (gHets) through the reads and read pairs
that cover both, following the idea of LiRA (Bohrson et al., *Nat Genet* 2019), learns per cell how noise and PTA
artefacts look, and reports per candidate a score (DS), the probability of an artefact (P_artefact) and a class with a
per-cell expected false discovery rate. It is used by [PTATO](https://github.com/ToolsVanBox/PTATO_2) to calibrate the
PTA-artefact probability cutoff per cell.

Dioscuri 1.0.0 is the successor of Walker (ToolsVanBox/Walker, v2.2.0). The changes - bug fixes and method - are
tracked in [docs/CHANGES.md](docs/CHANGES.md) (PDF: `docs/Dioscuri_changes.pdf`; all documents: [docs/README.md](docs/README.md)); the history since Walker 2.2.0 is in
this repository (tag `walker-2.2.0`). A corrected Walker 2.x (bug fixes and the haplotype-specific test only, same
outputs) is kept separately as Walker 3.0.0.

## Method

For a candidate that is heterozygous in a cell, Dioscuri takes every read pair (fragment) that covers the candidate and a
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

DS = -10·log10 P(artefact | data). About 5 ALT fragments on the mutated haplotype without REF there give DS ≈ 15; one
REF fragment there with one ALT gives DS ≈ 0.03-0.3 (ε 0.001-0.01). Artefacts in (nearly) all copies of a haplotype (φ ≈ 1, the first
amplification round) cannot be told from true mutations by any linkage method. Walker 2.x counted the other
haplotype's REF fragments as support, which inflated its score with the total linked depth.

**Haplotype-level pooling.** The gHets around a candidate are phased into haplotype blocks from the reads themselves
(read-backed phase: gHet pairs linked by >= 2 fragments with a minor fraction <= `--epsilon-max-pair-discordance`,
strongest links first; a gHet seen only in linking fragments can connect two others). Blocks that no fragment connects
are joined with `--phased-vcf` (e.g. SHAPEIT; the gHet sample's column) where a block has phased gHets, by majority
vote. Every fragment is assigned to a haplotype per block (fragments whose gHet alleles disagree within a block count
as "other") and counted once per block. `DS` is the mean over blocks with at least one ALT fragment.
`--no-ghet-pooling` scores the mean of per-gHet scores instead (`DS_ghet_mean` in the TXT output is always written).

**ε per cell.** In a diploid region, two gHets linked by fragments show only two of the four allele combinations. The
minor-combination rate over gHet pairs is the empirical background discordance of the cell (amplification and
sequencing errors at either site, chimeric fragments, mismapping) - the same kind of two-site observation as a
candidate-gHet link. Pairs are taken from every `--epsilon-stride`-th gHet; a pair is used when it has at least
`--epsilon-min-fragments` fragments, both haplotypes are seen on its majority diagonal (excludes false hets and
allelic dropout) and its minor fraction is at most `--epsilon-max-pair-discordance` (excludes copy-number and
mapping problems). The single pooled estimate is ε = (minor + 0.5) / (fragments + 1), bounded by
`--epsilon-min`/`--epsilon-max` (`--noise-model single`; always reported as `epsilon_single` and used for
`DS_single_epsilon`). With fewer than `--epsilon-min-pairs` usable pairs Dioscuri falls back to `--epsilon-fixed`. Every
score is also computed with `--epsilon-fixed` (`DS_fixed_epsilon`).

**gHet QC.** A gHet with at least `--ghet-qc-min-pairs` (3) judged pairs (>= `--epsilon-min-fragments` fragments), of
which at least `--ghet-qc-bad-share` (50%) are discordant (>= 2 minor fragments and minor fraction
> `--ghet-qc-pair-discordance`, 5%), is out of step with its neighbours (false het call, copy number, paralogous
sequence, disturbed region) and is not used: genome-wide from the pass-1 pairs, and locally from the fragments in each
candidate's window. `--no-ghet-qc` switches it off.

**Noise mixture (default, `--noise-model mixture`).** In PTA data the pair discordance is not one number: it rises with
depth (over-amplified regions) and with the distance between the two sites (template switching between the homologues,
chimeras). Dioscuri therefore fits, per cell and on the pairs after gHet QC, P(k discordant of n) =
(1 - w) Bin(k; n, ε) + w Bin(k; n, q) with logit w = a + b ln(depth) + c distance (EM; depth and distance capped at the
pairs' 99th percentiles). ε is the clean-locus rate, q the rate at noisy loci, w the share of noisy loci for a link
with that depth and distance. In scoring, each haplotype block uses w at its total fragment count and its distance to
the nearest gHet. Without a distinct noisy component (mean w < 0.5% or q < 3ε) Dioscuri uses one ε from the pairs after
gHet QC. The QC report compares observed and model discordance per depth and distance bin.

**Learned artefact model (after scoring).** DS fixes φ at 0.5 and gives artefacts and true mutations equal priors.
After all candidates are scored, Dioscuri fits per cell and variant type a mixture over the scored candidates
(`candidate = yes`, at least one informative block): a true mutation (prior 1 - π) or an artefact (prior π) on a
fraction φ of its haplotype's copies, φ from a discrete distribution on 0.1 ... 0.8 (EM; pseudo-count 0.5 per grid
point). Per block the likelihoods are those of DS (same orientations, same noise model); several blocks multiply.
Outputs per candidate: `P_artefact` (posterior with the learned prior; VCF `DSP`) and `DS_learned` (DS with the
learned φ distribution and equal priors). With φ fixed at 0.5, π = 0.5 and no admixture the posterior equals the DS
probability. Artefacts on (nearly) all copies of their haplotype look exactly like true mutations, so the grid stops at
0.8 and such artefacts count as true: the expected FDRs are model-based. The QC report compares P_artefact with a
signature-based artefact share (`--signature-check`, with `--signature-floor`: the share the fit assigns to true
mutations). The fit needs `--artefact-model-min-candidates` (50) candidates outside `--cnv-table` regions (indels with
fewer use the SNV fit); not with `--legacy-scoring` or `--no-ghet-pooling`; off with `--no-artefact-model`.

**Admixture (purity).** If part of a cell's DNA comes from another cell without the somatic mutations (ambient DNA, a
partial doublet), true mutations show REF on their haplotype at that share c - invisible to the gHet-pair noise model,
because germline pairs look the same in every cell of the person. The artefact model therefore includes c per cell (a
true mutation shows REF at c + (1 - c) ε, an artefact ALT at φ (1 - c)), chosen by maximum likelihood over 0-20% on the
SNVs (`--purity auto`, or a fixed value); DS and P_artefact use it. c >= 3% gives a QC warning. In the 8-cell test
(PQD6) one relapse blast had ~3% (its shared clonal mutations carried REF on the mutated haplotype in 27% vs 4-5% in
the other blasts); the other cells 0-2%.

**Context priors (1.1.0).** PTA artefacts are mostly C>T, so by default (`--artefact-prior context`) the artefact
prior is learned separately for C>T at CpG sites, other C>T and all other SNVs (needs `--reference`; indels keep one
prior). `--artefact-prior single` gives one prior per cell, as in 1.0.0. Both are always written (VCF `DSPS`/`DSCS`
and `DSPX`/`DSCX`, TXT `*_single` / `*_context`); `DSP`/`DSC` are the chosen one. See
`docs/method/Dioscuri_1.1.0_artefact_model.pdf`.

**Classes, per cell.** Every scored candidate gets a class (VCF `DSC`, TXT `class`): *contradicted* if DS <
`--qc-ds-low` (1; the reads favour an artefact - on the PQD6 blast truth set 1-3% of true mutations); *supported* if it
belongs to the largest set of candidates, ranked by P_artefact, whose expected false discovery rate (mean P_artefact) is
at most `--max-fdr` (0.1) and has P_artefact <= `--max-call-p` (0.5); *intermediate* otherwise. The threshold is set per
cell and variant type, so a supported call means the same in a hypermutated blast and in a healthy B cell - a fixed DS
threshold does not (PQD6: DS >= 10 had an expected FDR of 0.03-0.05 in blasts and 0.29-0.45 in B cells). Without a
fitted artefact model, supported falls back to DS >= `--qc-ds-high` (10).

**Copy number and LOH (`--cnv-table`): required for cells that carry them.** After a gain or copy-neutral LOH a true
mutation that arose later sits on part of its haplotype's copies and looks like an artefact. With a table of altered
regions per cell (TSV: `sample, chrom, start, end[, copy_number, loh]`), candidates there are left out of the
artefact-model fit and of the FDR threshold, and flagged (VCF `DSR`, TXT `cnv`); their class is reported but less
reliable. Cells without changes need no rows (e.g. healthy B cells). Numbers may be written as floats (`2.0`,
`1e+05`); a copy number equal to 2 without LOH is copy-neutral.

> **If a cell has copy-number changes or LOH, give them.** Without the table those candidates enter the artefact model
> as if they were artefact-like, which raises the learned artefact prior for the whole cell, tightens its FDR threshold
> and moves true mutations genome-wide from supported to intermediate; burdens and signatures built on the classes are
> then biased. PQD6 relapse blast BA92 (trunk events plus its own 4q deletion with LOH and distal 14q gain): without
> the table the prior was 0.47 and 64% of its truth-set mutations (shared with other blasts, outside every altered
> region) were supported; with a table read by eye from the chromosome plots, 0.37 and 85% (other blasts: 0.87-0.98
> -> 0.90-0.99). Use the most precise source available (the copy-number / BAF caller of the pipeline, e.g. PTATO's,
> rather than coordinates read off a plot). Dioscuri warns when run without a table; the batch report says for how
> many cells one was given.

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

The estimate covers the candidate SNVs that reach Dioscuri: losses upstream (joint-calling QUAL, GQ, VAF, minimum ALT
reads) are not included, so it is a lower bound unless corrected with a separate sensitivity estimate (e.g. germline-het
sensitivity). Outputs: QC TSV `burden_*` metrics, `<prefix>.dioscuri.burden.txt` (`-f txt`), the QC burden page (`-f pdf`).

## Usage

```
python dioscuri.py -g germline.vcf.gz -s somatic.vcf.gz -b cell.bam -o CELL -t 8 -f vcf -f bed -f txt -f pdf
```

Both VCFs must be bgzipped and indexed; BAMs indexed. A BAM is matched to a VCF sample by its read-group `SM` tag.
Contig names must be the same in all inputs (Dioscuri warns when somatic contigs are missing from the BAM).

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
| `--qc-ds-low` / `--qc-ds-high` | 1 / 10 | *contradicted* below DS 1; DS 10 = supported only without a fitted artefact model (and for comparisons in the QC report) |
| `--artefact-fraction` | 0.5 | φ of the artefact model in DS |
| `--no-artefact-model` | off | do not fit the learned artefact model (no `P_artefact`, `DS_learned`) |
| `--artefact-model-min-candidates` | 50 | scored candidates needed to fit a variant type (indels with fewer use the SNV fit) |
| `--max-fdr` / `--max-call-p` | 0.1 / 0.5 | class *supported*: largest set with expected FDR <= max-fdr, each call P_artefact <= max-call-p |
| `--purity` | `auto` | admixture per cell (0-0.2) or a fixed value (0 = off) |
| `--cnv-table` | none | copy-number / LOH regions per cell; **required for cells with copy-number changes or LOH** (see above) |
| `--signature-floor` | none | artefact share the signature fit assigns to true mutations (e.g. 0.17, PQD6 blasts), drawn in the QC report |
| `--signature-check` | none | `ARTEFACT,TRUE1[,TRUE2...]` columns of `--signatures` (artefact first, then the signatures expected for true mutations, e.g. `PTA_schweigkofler,SBS1,SBSblood,SBS18,SBS86,SBS87`): NNLS artefact share per P_artefact band; true signatures with cosine > 0.8 to the artefact (e.g. SBS30) are flagged |
| `--known-info` | none | INFO key of known population variants (e.g. `GNOMAD_COMMON`): scored, but not candidates in the QC profiles and the burden (PTATO passes it) |
| `--signatures` / `--signatures-exclude` | none | reference 96-channel signatures (TSV, `channel` column) compared with the Dioscuri classes in the QC report (needs `--reference`) |
| `--burden` | off | LiRA-style rate / burden estimate (see above) |
| `--burden-blocks` / `--burden-block-size` | 300 / 100000 | sampled autosomal blocks for the power map |
| `--burden-min-c` / `--burden-max-c` | 5 / 30 | pooled-rate threshold / composite-coverage cap |
| `--bin-size` | 1e7 | parallel work unit |

Profiles use candidate SNVs only: FILTER PASS (or empty) and, if present, the cell's FORMAT/FT PASS (in PTATO the
input is SMuRF's per-cell filtered VCF, so all records are candidates). Only ~25% of candidates are typically within
reach of a gHet, so the unscored class still contains artefacts; the mixture estimate shows how many, assuming the
supported and contradicted profiles represent true mutations and artefacts.

Every candidate is scored only for cells in which it is heterozygous (GT); MNVs and symbolic alleles are not scored.
In a multi-allelic record a cell is scored for the ALT allele it carries (GT 0/k: ALT k, its VAF from AD); cells
with two ALT alleles (e.g. 1/2) are not scored. An insertion read counts as ALT only if every inserted base has at
least `--min-bq`; a read with an insertion and a deletion side by side counts as another allele.
gHets are biallelic SNVs, heterozygous in the gHet sample.
Every BAM and VCF needs an index (Dioscuri stops otherwise). The somatic VCF must not already carry Dioscuri's
FORMAT fields (DS, DSC, DSR, ...; e.g. an earlier `.dioscuri.vcf`): remove them first with `bcftools annotate -x`.

## Outputs

| File | Content |
|---|---|
| `<prefix>.dioscuri.vcf` (`-f vcf`) | the somatic VCF, every record exactly once, with FORMAT `DS` (score), `DSP` (P_artefact), `DSC` (class), `DSN` (informative gHets), `DSB` (haplotype blocks), `DSF` (informative fragments), `DSD` (discordant fraction), `DSR` (copy-number region), `DSPS`/`DSCS`/`DSPX`/`DSCX` (both priors) for scored cells (all fields explained in `docs/method/Dioscuri_1.1.0_VCF_fields.pdf`); header lines `##dioscuriVersion`, `##dioscuriCommand`, `##dioscuriEpsilon`, `##dioscuriArtefactModel` (prior, φ distribution, purity, FDR threshold, supported count) |
| `<prefix>.dioscuri.bed` (`-f bed`) | chrom, start, end, sample, DS of scored candidates |
| `<prefix>.dioscuri.txt` (`-f txt`) | one row per candidate and cell, with header: counts, DS, DS with the fixed ε and with the single pooled ε, gHets that failed QC, the noisy-locus share used (`noise_w`), `DS_learned`, `P_artefact`, `class`, `cnv`, `block_counts` (h0ALT,h0REF,h1ALT,h1REF,w per haplotype block), fragments on the same read / mate only, nearest gHet, VAF, per-gHet `pos:Ra,Rr,Aa,Ar,o:score` (score `qc` = gHet failed QC) |
| `<prefix>.dioscuri.pairs.txt` (`-f txt`) | the gHet pairs used for ε: allele-combination counts, phased-VCF orientation, status |
| `<prefix>.dioscuri.qc.tsv` (always) | QC metrics per cell (`sample`, `metric`, `value`) |
| `<prefix>.dioscuri.qc.pdf` (`-f pdf`) | QC report per cell: overview (noise model, classes, burden headline, profile summary, warnings); background discordance (pairs by discordance and QC status, observed vs model by depth and distance, fitted share of noisy loci); impact of the noise model (DS vs single ε, class counts for fixed / single / model, score curves, DS vs depth); learned artefact model (φ distribution, purity, posterior by class, expected FDR vs number of calls, model vs signature share with the floor); Dioscuri scores (distribution, against VAF and fragments, discordant fraction with the LiRA expectations); informativeness; with `--reference` 96-channel profiles by class (shared y-axis); with `--signatures` the reference signatures and their cosine with each class; with `--burden` the rate by composite coverage (headline: pooled rate and p = 0.5 fit; free-p fit as a diagnostic with a warning when it collapses; c without SNVs as upper bounds) |

## Batch report (`dioscuri_batch.py`)

One report for a batch of cells (typically one PTATO run, ~10 cells; several runs can be combined), from the
per-cell `<cell>.dioscuri.qc.tsv` files; the per-cell reports stay as they are: find the cells to look at, then open
their own report.

```
python3 dioscuri_batch.py --dir <folder with the cells' outputs> -o <prefix> [--metadata cells.csv] [--name "batch"]
python3 dioscuri_batch.py -q A.dioscuri.qc.tsv B.dioscuri.qc.tsv ... -o <prefix>
```

| File | Content |
|---|---|
| `<prefix>.dioscuri.batch.pdf` | overview (medians and ranges per group, flag counts, the cells to look at with reasons); 12 metric panels per group (noise model, phase agreement, scored fraction, artefact prior, mean φ, purity, supported SNVs, contradicted share, P(artefact) threshold, burden, fragments); classes and burden scatter plots; one table row per cell |
| `<prefix>.dioscuri.batch.tsv` | one row per cell: key metrics, flags, outliers |
| `<prefix>.dioscuri.batch.metrics.tsv` | every metric of every cell (long format) |

Flags (same rules as the per-cell warnings): `ADMIX` (purity >= 0.03), `NOISE` (noise model fell back), `PHASE`
(phase agreement < 95%), `GHETQC` (> 5% of usable gHet pairs failed QC), `MODEL` (no SNV artefact model), `NOSCORE`
(no SNV scored), `SUPART` (supported profile resembles the contradicted one), `OUTLIER` (robust z > 3.5, >= 5 cells:
technical metrics - epsilon, q, scored fraction, fragments - within the group or else the batch; biological metrics -
artefact prior, supported SNVs, burden - only within metadata groups of >= 5 cells, because B cells and blasts differ
by nature). Up to 20 cells, every point in the scatter plots is labelled. `--metadata`: CSV / TSV with a `sample` column, optional group (`group`, `Cell-type` or
`--group-column`) and `batch` columns. Groups matter: compare like with like (B cells and blasts differ a lot).

## Tests

```
python3 -m unittest discover -s tests -v
```

The tests build synthetic data (`tests/make_fixtures.py`; needs `samtools`, `bgzip`, `tabix`) covering cis/trans
symmetry, artefacts, mate-only linkage, overlapping mates, supplementary alignments, insertions, deletions, bin
boundaries, MAPQ-0 reads and the ε estimate, and check that 1 and n threads give identical output. If the PyVCF API is
installed (`pip install PyVCF3`), they also check that Dioscuri with all 2.x switches reproduces Walker 2.2.0 where
2.2.0 had no bug. Model tests: noise-mixture and artefact-model EM recover simulated parameters, including the purity;
FDR threshold; classes and the copy-number table on the fixtures. Batch report: flags, outliers, TSVs and the PDF.

## Container

```
docker build -t dioscuri:1.1.2 .
docker run --rm dioscuri:1.1.2 python /dioscuri/dioscuri.py --version
```

The image has no ENTRYPOINT (needed for Nextflow with Docker / Google Batch).

See [docs/CHANGES.md](docs/CHANGES.md) for the changes from Walker 2.2.0 and [CHANGELOG.md](CHANGELOG.md) for the
development log.
