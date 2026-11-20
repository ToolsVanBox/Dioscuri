# Walker

Linked-read evidence for somatic variants in single-cell (PTA) whole-genome sequencing. Walker phases each somatic
candidate with nearby germline heterozygous SNVs (gHets) through the reads and read pairs that cover both, following the
idea of LiRA (Bohrson et al., *Nat Genet* 2019). It is used by [PTATO](https://github.com/ToolsVanBox/PTATO_2) to
calibrate the PTA-artefact probability cutoff per cell.

## Method

For a candidate that is heterozygous in a cell, Walker takes every read pair (fragment) that covers the candidate and a
gHet within `--max-insert` bp, on the same read or on the mate. Overlapping mates count once; if they disagree at a
site the fragment counts as "other". Per gHet the fragments are classified as

| | somatic REF | somatic ALT |
|---|---|---|
| **gHet REF** | cis | trans |
| **gHet ALT** | trans | cis |

A true mutation sits on one haplotype, so all informative fragments are cis (mutation on the gHet-ALT haplotype) or
all are trans (gHet-REF haplotype), apart from background errors. Artefacts that arise during amplification appear
with both gHet alleles. Three models are compared with equal priors:

- `M_cis`: trans fragments at the background rate ε;
- `M_trans`: cis fragments at rate ε;
- `M_fp`: cis and trans equally likely (the somatic allele is independent of the haplotype).

**Haplotype-level pooling.** The gHets around a candidate are phased into haplotype blocks from the reads themselves
(read-backed phase: gHet pairs linked by >= 2 fragments with a minor fraction <= `--epsilon-max-pair-discordance`,
strongest links first; a gHet seen only in linking fragments can connect two others). Blocks that no fragment connects
are joined with `--phased-vcf` (e.g. SHAPEIT) where a block has phased gHets, by majority vote. Every fragment is then
assigned to a haplotype per block (fragments whose gHet alleles disagree within a block count as "other") and counted
once per block, as cis (hap 0 + REF or hap 1 + ALT) or trans. The block score is `-10·log10 P(M_fp | data)`; `WS` is the
mean over the informative blocks. One concordant fragment adds about 3 to the score; 5 concordant fragments without
discordance give WS ≈ 15. `--no-ghet-pooling` scores the mean of per-gHet scores instead (`WS_ghet_mean` in the TXT
output is always written). LiRA itself used the maximum over gHets for the composite coverage and filtered on any
discordant read; it used SHAPEIT only to assign positions to haplotypes in its power map.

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

- **Composite coverage** of a candidate SNV without any discordant fragment: the maximum over its gHets of the
  fragments carrying the ALT allele with the mutated haplotype's gHet allele (`composite_c` in the TXT output).
  M_c = number of such candidate SNVs (FILTER PASS, autosomes, het in the cell) with composite coverage c.
- **Power map** on `--burden-blocks` random autosomal blocks of `--burden-block-size` bp (fixed seed): for every position
  and haplotype, the number of fragments of that haplotype covering the position (BQ >= `--min-bq`) and a gHet within
  `--max-insert`, maximised over gHets. Haplotypes across gHets come from `--phased-vcf` when given (LiRA used SHAPEIT
  for the same purpose); otherwise each gHet's REF allele is taken as haplotype 0, exact where a position links to one
  gHet. P_c = the count of position-haplotypes with value c, scaled to the autosomes.
- **Adjustment** for true variants lost to a noise-discordant fragment: P_c x (1 - d_c), d_c = 1 - (1 - ε)^(2c) (LiRA
  measured d_c on gHet pairs; here it follows from the per-cell ε, which is itself measured on gHet pairs). LiRA's bulk
  term is not used (germline filtering is SMuRF's job).
- **Rate** per c: Jeffreys (M_c + 1/2) / (P_c + 1) with a 95% interval; Poisson ML fit of LiRA's
  rate(c) = K p^(c-2) + T (decaying error component plus true rate T), and a pooled rate over c >= `--burden-min-c`.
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
| `--qc-ws-low` / `--qc-ws-high` | 1 / 15 | class boundaries in the QC report |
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
| `<prefix>.walker.qc.pdf` (`-f pdf`) | QC report, 5 pages per cell: summary; background discordance (pair discordance, against fragment count and distance, agreement with the phased VCF); impact of the per-cell ε (score scatter, class-change table, score curves, distributions); Walker scores (distribution, against VAF and fragments, discordant fraction with the LiRA expectations); informativeness (scored fraction against distance to the nearest gHet with and without mate linkage, fragments on the same read vs mate only, per chromosome, gHets per candidate); with `--reference` a 6th page: 96-channel profiles of the candidate SNVs that are supported, contradicted, unscored and all, cosine similarities (also against the fixed-ε classes) and an indicative artefact share of the unscored candidates (least-squares mixture of the contradicted and supported profiles) |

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
