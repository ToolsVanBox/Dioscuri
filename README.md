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

The per-gHet score is `-10·log10 P(M_fp | data)`; the Walker score `WS` is the mean over the informative gHets. One
concordant fragment adds about 3 to the score; 5 concordant fragments without discordance give WS ≈ 15.

**ε per cell.** In a diploid region, two gHets linked by fragments show only two of the four allele combinations. The
minor-combination rate over gHet pairs is the empirical background discordance of the cell (amplification and
sequencing errors at either site, chimeric fragments, mismapping) - the same kind of two-site observation as a
candidate-gHet link. Pairs are taken from every `--epsilon-stride`-th gHet; a pair is used when it has at least
`--epsilon-min-fragments` fragments, both haplotypes are seen on its majority diagonal (excludes false hets and
allelic dropout) and its minor fraction is at most `--epsilon-max-pair-discordance` (excludes copy-number and
mapping problems). ε = (minor + 0.5) / (fragments + 1), bounded by `--epsilon-min`/`--epsilon-max`. With fewer than
`--epsilon-min-pairs` usable pairs Walker falls back to `--epsilon-fixed`. Every score is also computed with
`--epsilon-fixed` so that the QC report can show the effect of the per-cell value.

## Usage

```
python walker.py -g germline.vcf.gz -s somatic.vcf.gz -b cell.bam -o CELL -t 8 -f vcf -f bed -f txt -f pdf
```

Both VCFs must be bgzipped and indexed; BAMs indexed. A BAM is matched to a VCF sample by its read-group `SM` tag.
Contig names must be the same in all inputs (Walker warns when somatic contigs are missing from the BAM).

| Option | Default | |
|---|---|---|
| `--sample` | all VCF samples with a BAM | cells to score (repeatable) |
| `--ghet-sample` | the cell | sample whose genotype defines the gHets (e.g. the normal, to avoid losing gHets to allelic dropout) |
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
