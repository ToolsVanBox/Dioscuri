# Changelog

## 3.0.0 (in development)

WS values are on a new scale and are not comparable with 2.x. Thresholds used downstream (PTATO `ptatoCutoff.R`:
supported WS >= 1000, contradicted WS < 1) must be re-derived; about 5 concordant fragments now give WS ≈ 15.

### Method
- **Mate-pair linkage.** A candidate and a gHet are linked through the same read or through its mate, as in LiRA.
  2.x fetched gHets in the mate's span but then skipped every observation from the mate (`is_read1`/`is_read2` check).
  `--no-mate-linkage` restores the 2.x behaviour.
- **Fragments counted once.** Overlapping mates covering the candidate or a gHet were two observations in 2.x; now one
  (the mates' observations are combined; disagreement = other). gHets fetched twice (own span and mate span) were
  counted twice for one read in 2.x.
- **Haplotype-specific scoring (as in LiRA).** Only the mutated haplotype's fragments are evidence: ALT = concordant,
  REF = discordant; the other haplotype's fragments are equally likely under the true and the artefact model and
  cancel. 2.x counted them as support (cis), so WS grew with total linked depth (e.g. 2 ALT fragments plus 8 REF
  fragments of the other haplotype: WS ~30 instead of ~7). 2.x was also asymmetric: discordance tolerated at 0.001 in
  cis and 0.1 in trans (9 concordant + 1 discordant read: WS 6 in cis, 1183 in trans); both orientations are now
  scored alike. Artefact model: ALT on a fraction φ = 0.5 of the haplotype's copies (`--artefact-fraction`).
- **Haplotype-level pooling** of the evidence: read-backed phase of the gHets around a candidate, blocks joined by the
  phased VCF (`--phased-vcf`; the gHet sample's column), every fragment counted once per block; WS = mean over blocks
  (`--no-ghet-pooling`: mean of per-gHet scores, always reported as `WS_ghet_mean`). At 10-12x this roughly doubles the
  evidence for candidates linked to two gHets with few fragments each.
- **Per-cell ε** estimated from gHet pairs (see README), with fallback to `--epsilon-fixed`; every score is also
  computed with the fixed ε for the QC report. `--epsilon <number>` fixes it.
- **Fragment counts instead of base-quality sums.** 2.x summed the two base qualities per read as binomial counts (one
  clean read ≈ WS 200). Base qualities are now a filter (`--min-bq`).
- **Uninformative gHets** (only "other" fragments) are no longer averaged into WS (2.x gave them 4.8).
- `--legacy-scoring` keeps the 2.x model (for comparison), in its numerically stable form.

- **Mutation burden** (`--burden`): LiRA-style rate per composite coverage with a power map on sampled autosomal blocks,
  composite coverage = maximum over discordance-free gHets (LiRA's code), d_c measured on gHet pairs, the
  error-plus-true-rate fit with p free and with p = 0.5 (LiRA's code), and a pooled rate.
- **Known population variants** (`--known-info`, e.g. GNOMAD_COMMON): not candidates in the QC profiles and the burden.
- **Reference signatures** (`--signatures`): 96-channel PTA artefact signatures compared with the Walker classes.

### Bugs fixed
- **Underflow:** with many concordant trans observations all likelihoods underflowed to 0 and WS became 0
  (e.g. ~100 clean reads in trans: 0 instead of ~18 900). Scores now use log-sum-exp; the binomial coefficient, which
  cancels, is no longer computed.
- **Bin boundaries:** VCF fetches used 1-based starts on a 0-based interface, so SNVs at POS = k·10^7 + 1 were missing
  from the output VCF and multi-base REF alleles spanning a boundary were written twice. Each record is now in exactly
  one bin, and Walker checks that every input record is written once.
- **Indel classification:** two branches could never match (chained comparisons `x == len(REF) == 1` and
  `x == len(REF) > 1`), so reads with the gHet ALT allele but without the indel were "other" instead of discordant;
  any indel length at the position counted as the ALT allele. Reads now carry the indel only if its length matches.
- **Shared file handles:** the VCF readers were opened before forking and shared by all worker processes (one file
  offset). Every worker now opens its own files.
- **Read filters:** secondary, supplementary and QC-fail alignments were used (`stepper='nofilter'`; a supplementary
  alignment shares the read name and could create false links); improper pairs and MAPQ-0 reads were used. Defaults
  now: primary alignments in proper pairs, MAPQ >= 20, BQ >= 20 (all configurable; `--include-improper-pairs`).
- Reads whose variant base was the first base of the read were skipped (`not query_position` is true for 0).
- A possible hang when worker processes exited early with bins left in the queue.

### Speed and maintenance
- One fetch per candidate (window ± `--max-insert`), reads grouped into fragments, bases looked up from the alignment;
  2.x opened the BAM and ran a pileup at the gHet for every read x gHet combination, and opened every BAM for every
  sample of every record.
- BAM and VCF files opened once per worker; `multiprocessing.Pool` over bins instead of polling with sleeps.
- `pysam.VariantFile` instead of PyVCF (unmaintained, does not install with current setuptools); unused dependencies
  removed (pandas, scikit-learn, scipy, numpy as a direct dependency). Requirements: pysam, matplotlib (QC report).
- Output files written directly (no `walker_tmp/` and shell concatenation); TXT output has a header.
- New: `--reference` (96-channel profiles by Walker class and artefact share of the unscored candidates), `--sample`, `--ghet-sample`, `--phased-vcf`, `--min-mapq`, `--min-bq`, `--max-insert`, `--bin-size`, QC TSV/PDF,
  gHet pair table.
- Container: Python 3.12, no ENTRYPOINT (Nextflow with Docker/Google Batch), `procps` for Nextflow metrics.
- Unit and fixture tests (`tests/`).

## 2.2.0 and earlier
See the git history (tags v2.0.0 - v2.2.0).
