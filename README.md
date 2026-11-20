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
per haplotype, four models are compared with equal priors (haplotype h mutated, for both h):

- true h: ALT on h at 1 - ε, REF on h at ε; the other haplotype ALT at ε;
- artefact h: ALT on h at φ (`--artefact-fraction`, default 0.5 = LiRA's expectation for lesion-derived artefacts),
  REF at 1 - φ; the other haplotype ALT at ε.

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
mapping problems). ε = (minor + 0.5) / (fragments + 1), bounded by `--epsilon-min`/`--epsilon-max`. With fewer than
`--epsilon-min-pairs` usable pairs Walker falls back to `--epsilon-fixed`. Every score is also computed with
`--epsilon-fixed` so that the QC report can show the effect of the per-cell value.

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

The estimate covers the candidate SNVs that reach Walker: losses upstream (joint-calling QUAL, GQ, VAF, minimum ALT
reads) are not included, so it is a lower bound unless corrected with a separate sensitivity estimate (e.g. germline-het
sensitivity). Outputs: QC TSV `burden_*` metrics, `<prefix>.walker.burden.txt` (`-f txt`), QC page 7 (`-f pdf`).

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
| `--epsilon` | `auto` | per-cell estimate, or a fixed number |
| `--epsilon-fixed` | 0.001 | fallback and QC comparison |
| `--legacy-scoring` | off | 2.x scoring (base qualities as counts, probabilities 1e-3/0.5/0.9, uninformative gHets in the mean; numerically stable) |
| `--phased-vcf` | none | phased VCF(s) (e.g. SHAPEIT) to compare read-based and statistical phase in the QC report |
| `--reference` | none | indexed FASTA; enables the 96-channel profiles in the QC report |
| `--profile-min-fragments` | 3 | informative fragments needed to call a variant "contradicted" in the profiles |
| `--profile-min-variants` | 20 | supported and contradicted SNVs needed to estimate the artefact share of the unscored candidates |
| `--qc-ws-low` / `--qc-ws-high` | 1 / 10 | class boundaries in the QC report |
| `--artefact-fraction` | 0.5 | φ of the artefact model |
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
| `<prefix>.walker.vcf` (`-f vcf`) | the somatic VCF, every record exactly once, with FORMAT `WS`, `WSN` (informative gHets), `WSF` (informative fragments), `WSD` (discordant fraction) for scored cells; header lines `##walkerVersion`, `##walkerCommand`, `##walkerEpsilon` |
| `<prefix>.walker.bed` (`-f bed`) | chrom, start, end, sample, WS of scored candidates |
| `<prefix>.walker.txt` (`-f txt`) | one row per candidate and cell, with header: counts, WS, WS with the fixed ε, fragments on the same read / mate only, nearest gHet, VAF, per-gHet `pos:cis/trans/other:score` |
| `<prefix>.walker.pairs.txt` (`-f txt`) | the gHet pairs used for ε: allele-combination counts, phased-VCF orientation, status |
| `<prefix>.walker.qc.tsv` (always) | QC metrics per cell (`sample`, `metric`, `value`) |
| `<prefix>.walker.qc.pdf` (`-f pdf`) | QC report, 5 pages per cell: summary; background discordance (pair discordance, against fragment count and distance, agreement with the phased VCF); impact of the per-cell ε (score scatter, class-change table, score curves, distributions); Walker scores (distribution, against VAF and fragments, discordant fraction with the LiRA expectations); informativeness (scored fraction against distance to the nearest gHet with and without mate linkage, fragments on the same read vs mate only, per chromosome, gHets per candidate); with `--reference` a 6th page: 96-channel profiles of the candidate SNVs that are supported, contradicted, unscored and all, cosine similarities (also against the fixed-ε classes) and an indicative artefact share of the unscored candidates (least-squares mixture of the contradicted and supported profiles); with `--signatures` a further page: the reference signatures, their cosine similarity with each class and the artefact share of the unscored candidates with each signature as the artefact profile |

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
