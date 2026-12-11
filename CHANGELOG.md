# Changelog

The changes from Walker 2.2.0, as tables (bugs, method), are in `docs/CHANGES.md`. This file is the development log.

## Dioscuri 1.1.2 (2026-12-11)

Bug fixes from the ultrareview of 1.1.1 (`audit/Dioscuri/ultrareview-rv1-dioscuri.md`, all ten findings).
- **Missing index**: Dioscuri stops at startup if a BAM, the germline / somatic VCF or a `--phased-vcf` has no index
  (was: every fetch failed silently, nothing was scored, exit 0). Contigs absent from a BAM or phased VCF are skipped
  explicitly instead of by catching every `ValueError`.
- **Dioscuri FORMAT fields already in the somatic VCF** (DS, DSC, DSR, ...; e.g. an earlier `.dioscuri.vcf`): Dioscuri
  stops with the `bcftools annotate -x` command that removes them (was: values of cells or candidates not scored in
  this run were kept, e.g. old classes and regions; another DS definition could clash).
- **Indel classes without an artefact model** (fewer than `--artefact-model-min-candidates` SNVs, or the model turned
  off): indels get classes from the DS thresholds, as SNVs do (was: class NA for every indel not contradicted, with the
  default `--artefact-prior context`).
- **`--cnv-table` numbers**: copy_number read as a number (`2.0` is copy-neutral, was flagged as `CN2.0`; labels `CN3`,
  `CN1.98`); start / end may be written as whole-number floats (`100000.0`, `1e+05`); other values stop the run with
  the line number. PTATO's `ptato_cnv.py` writes integers and was not affected.
- **Batch report**: NOISE flag fires when the noise mixture was requested but not fitted (qc.tsv
  `noise_model_requested`; it could never fire); no MODEL flag when the artefact model was turned off on purpose (qc.tsv
  `artefact_model_enabled`); biological metrics are outlier-tested only within groups when the metadata has a group
  column (was: across the whole batch when it had none); `--group-column` naming a missing column stops.
- QC PDF: the signatures page is split into pages of 10 (rows beyond about 11 ran off the page).
- `--epsilon-min`, `--epsilon-max`, `--epsilon-min-pairs` and the burden size options are range-checked (were late
  crashes).
- Test `test_legacy_matches_2_2_0` skips when the `v2.2.0` tag is not in the repository.
- Results: unchanged, except indel classes in cells without an artefact model. Checked: tests (64, 9 new); TXT and VCF
  identical to 1.1.1 on the fixtures (default, `--reference`, phased with `--min-bq 30`).

## Dioscuri 1.1.1 (2026-12-10)

Bug fixes from the code review of 1.1.0 (`audit/Dioscuri/dioscuri_code_review.md`, findings A-D and F; B only in
part; E was not a bug: a read covering a gHet in the window overlaps the fetch window; G, H and the tidy-ups left for
later).
- **FORMAT/AD as a single number** (header `Number=1`) no longer stops the run with a TypeError: VAF is NA there.
- **`--cnv-table`**: a row without a value for sample/chrom/start/end stops the run with its line number (was a
  KeyError traceback); fields are stripped. Windows line ends and blank lines were already handled (Python's universal
  newlines), contrary to the review; a test now covers them.
- **Multi-allelic somatic records**: a cell with GT 0/k is scored for ALT k (was always the first ALT: reads with the
  cell's allele counted as "other"); its context, VAF (AD[k]), INFO `--known-info` value and the TXT `alt` column
  follow the same allele, which is trimmed to its minimal form. Cells with two ALT alleles (e.g. 1/2) are not scored.
  Biallelic records are handled as before.
- **Indel reads**: an insertion read counts as ALT (or as another insertion) only if every inserted base has at least
  `--min-bq`, else the read is not counted, as for SNV bases (was: the anchor base only). An insertion and a deletion
  side by side in the CIGAR (e.g. `10M1I1D10M`) count as another allele (was: the first of the two).
- **`--signatures` / `--signature-check` without `--reference`**: a warning that the signature pages and check are
  left out (was silent).
- Results: unchanged for biallelic records, except indel candidates with insertion reads whose inserted bases are below
  `--min-bq` (fewer ALT reads; can lower DS) and reads with adjacent insertion + deletion. Checked: tests (55, 7 new,
  including a multi-allelic copy of the fixtures that scores exactly as the biallelic one); TXT and VCF identical to
  1.1.0 on the fixtures (default, `--reference`, phased with `--min-bq 30`).

## Dioscuri 1.1.0 (2026-12-07)

- **Context priors**: `--artefact-prior context` (new default) learns the artefact prior per cell for C>T at CpG, other
  C>T and all other SNVs, shrunk towards the single prior (weight of 20 candidates); `single` = 1.0.0 behaviour.
- Both fits are always written: FORMAT `DSPS`, `DSCS`, `DSPX`, `DSCX`; TXT `P_artefact_single`, `class_single`,
  `P_artefact_context`, `class_context`; qc.tsv priors per class and supported counts per fit; `PriorUsed` and
  `ContextPriors` in `##dioscuriArtefactModel`. The signature check keeps using the single-prior values.
- Results: **change** with the default (DSP, DSC, burden weighted by 1 - P_artefact). DS is unchanged. Checked: tests
  (48); `single` equal to the previous code in every TXT column of the fixtures; refit of 12 real cells reproduced the
  1.0.0 classes exactly.

## Dioscuri 1.0.0 (2026-12-01, in development)

Walker 3.0.0-dev renamed to **Dioscuri** (DIscovery Of Somatic Changes Using Read-linked Inference): the method has
gone well beyond correcting Walker. A corrected Walker 2.x (bug fixes and the haplotype-specific test only) stays
Walker 3.0.0.
- **Names**: `dioscuri.py`; outputs `<prefix>.dioscuri.{vcf,bed,txt,pairs.txt,qc.tsv,qc.pdf,burden.txt}`; VCF FORMAT
  `DS` (was WS), `DSN`, `DSB`, `DSF`, `DSD`, `DSP`, new `DSC` (class) and `DSR` (copy-number region); header lines
  `##dioscuri*`; TXT columns `DS*`; options `--qc-ds-low/high`.
- **Admixture (purity)**: per-cell share c of DNA from a cell without the mutations, estimated with the artefact model
  (`--purity auto|value`); used in DS and P_artefact; QC warning at c >= 3%. Found in the 8-cell test (one blast).
- **φ grid capped at 0.8** (0.9 absorbed admixed true mutations).
- **Classes per cell**: supported = largest set with expected FDR <= `--max-fdr` (0.1) and P_artefact <=
  `--max-call-p` (0.5); contradicted = DS < 1; VCF `DSC`. Replaces `--posterior-supported`. Without an artefact model:
  supported = DS >= 10.
- **`--cnv-table`**: copy-number / LOH regions per cell; candidates there leave the model fit and the FDR threshold and
  are flagged (`DSR`, TXT `cnv`).
- **`--signature-floor`**: drawn next to the signature-check band shares; without it the lowest band is marked as an
  upper bound of the floor.
- QC: overview classes = the per-cell classes; artefact page shows purity, FDR threshold, the floor; qc.tsv
  `purity_admixture`, `purity_loglik_gain`, `max_fdr`, `*_fdr_threshold`, `*_supported_expected_fdr`,
  `*_ds_high_expected_fdr`, `cnv_regions`, `candidates_in_cnv_regions`.
- Tests: purity recovery, FDR threshold, classes and the copy-number table (41 tests).
- Docs reorganised: `docs/README.md` (index), `docs/method/` (method PDFs), `docs/walker_2.2.0/` (the 2.2.0 issues),
  `docs/logo/` (with `drafts/`, `fonts/`), `docs/scripts/` (all generators). New: `docs/VCF_FIELDS.md` and
  `docs/method/Dioscuri_1.0.0_VCF_fields.pdf` (`make_vcf_fields_table.py`; checks the field list against `dioscuri.py`).
- Figures: one publication style for every plot (`dioscuri.PLOT_RC`, `dioscuri.axis_style`: black axis lines 1.3 pt,
  matching ticks; all text black unless coloured for meaning) and capitalised axis labels, in the QC PDF and all docs; leftover "Walker" names in the noise-model
  and artefact-model reports replaced.
- Walker 2.2.0 issue PDFs: Dioscuri drawn with DS (not WS) labels; DS >= 10 marked as a fixed reference (Dioscuri
  1.0.0 sets supported per cell); the outdated "provisional DS >= 10 / >= 20" note replaced.
- New method PDFs: `Dioscuri_1.0.0_genomic_distribution.pdf`, `Dioscuri_1.0.0_copy_number_LOH.pdf`; resource
  `resources/dioscuri_signatures.tsv` (COSMIC v3.2 + SBSblood + PTA signatures).
- 8-cell results (PQD6, run 2026-12-01): `docs/results/Dioscuri_1.0.0_PQD6_8cell_report.pdf`
  (`docs/scripts/make_8cell_report.py`).
- PTATO 2.0.0 uses Dioscuri by default (2026-12-02): DSC supported -> PASS, contradicted -> not PASS, intermediate,
  unscored and DSR-region calls -> PTAprob (PTATO_v2 `bin/functions/dioscuri.R`). `VCF_FIELDS.md` / PDF: DSC row says so.
- `docs/literature/`: annotated literature list (web + GitHub search, 2026-12-02) and `NOVELTY.md`.
- Artefact-model report text brought up to date (2026-12-03; `docs/scripts/make_artefact_model_report.py`): per-cell
  FDR classes in place of the fixed P_artefact <= 0.1, purity term, phi grid 0.1-0.8, page 3 coloured by class (DSC);
  the test design page replaced by the 8- / 12-cell results and current limits (quoted from those reports). Method
  and results unchanged.
- **Batch report** (`dioscuri_batch.py`, 2026-12-02): one PDF + TSVs for a batch of cells from the per-cell qc.tsv
  files (overview with flagged cells and reasons, metric panels per group, class / burden plots, per-cell table);
  flags = the per-cell warning rules + robust outliers (technical metrics always; biological ones - prior, supported,
  burden - only within cell-type groups, so a mixed ~10-cell PTATO run without metadata does not flag biology).
  Per-cell reports unchanged. In the image
  (Dockerfile). Tests: 3 (44 in total). Checked on the 8-cell results and on 300 simulated cells (12 pages, ~3 s).
  2026-12-03: a cell in more than one qc.tsv (a re-run, when combining runs with `--dir`) is taken from the last
  file with a warning (was silently merged). Test added (46 in total).
- **Copy-number table required for cells with copy-number changes / LOH** (2026-12-03): README states it (with the
  BA92 numbers from the 12-cell test: prior 0.47 -> 0.37, truth-set supported 64% -> 85% with the table); `dioscuri.py`
  warns when run without `--cnv-table`; the batch report overview says so when cells lack a table.

## Development history as Walker 3.0.0-dev (names as they were then: walker.py, WS, ...)

### 2026-12-01
- **Learned artefact model** (default on; `--no-artefact-model`, `--artefact-model-min-candidates`,
  `--posterior-supported`, `--signature-check`): per cell and variant type, EM over the scored candidates for the
  artefact prior and the distribution of the artefact fraction φ (0.1-0.9); per candidate `P_artefact` (VCF `WSP`) and
  `WS_learned`; txt `block_counts`; `##walkerArtefactModel`; qc.tsv `artefact_model_*`, expected true mutations and
  expected FDR of the supported sets; posterior-weighted burden (`burden_snvs_posterior`, burden table `M_posterior`,
  last column); new QC page. WS and its classes unchanged. Scoring is now done for all bins before writing (the model
  needs every candidate of a cell).
- QC overview: warnings in the right column, top 3 signatures only.
- `--signature-check` takes the artefact signature and any number of true signatures (NNLS, pure Python); warns when
  a true signature resembles the artefact signature (cosine > 0.8).
- Docs: `Walker_3.0.0_artefact_model.pdf` (`make_artefact_model_report.py`); signature fits in the earlier PDFs use
  the dataset signatures (no SBS30) instead of COSMIC SBS1/5/9.

### 2026-11-30 (after the first real-data test)
- **Noise mixture** (default; `--noise-model single` = previous behaviour): clean loci discordant at ε, noisy loci
  (PTA chimeras, disturbed amplification) at q, share of noisy loci logistic in log depth and distance; fitted per cell
  by EM on gHet pairs; used per haplotype block in the true-mutation model. The single pooled ε was dominated by deep
  pairs and bad gHets (test cell: 0.0445 vs clean-locus ε 0.0041).
- **gHet QC** (`--ghet-qc-min-pairs`, `--ghet-qc-pair-discordance`, `--ghet-qc-bad-share`, `--no-ghet-qc`): gHets
  discordant with most of their neighbours are not used (genome-wide and per candidate window).
- **Orientation fix** in `ws_haplotype`: only haplotypes with >= 1 ALT fragment can be the mutated one; WS is now
  monotonic in the ALT count (before, 1 ALT + 2 REF scored higher than 3 ALT + 2 REF).
- **Burden**: headline = pooled rate and p = 0.5 fit (`burden_snvs`, `burden_snvs_low/high`); free-p fit is a
  diagnostic with `burden_free_p_warning`; d_c from pairs without QC-failed gHets (model fallback from the mixture).
- **QC report redesigned**: overview page with warnings, noise-model calibration, impact page, shared y-axes for
  profiles and signatures, minimum n per plotted bin, upper bounds for c without SNVs.
- Outputs: txt columns `WS_single_epsilon`, `ghets_qc_failed`, `noise_w`; per-gHet score `qc`; `##walkerEpsilon` with
  model and parameters; qc.tsv keys `noise_*`, `ghets_qc_flagged`, `ghet_pairs_after_qc`, `epsilon_single`,
  `*_single_epsilon`, `*_class_changed_vs_single_epsilon`.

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
