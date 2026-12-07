# Dioscuri 1.0.0 (developed as Walker 3.0.0) - summary of changes and rationale

> **Names.** This report was written while the tool was developed as Walker 3.0.0. Sections 1-6c keep the names of that
> time (`walker.py`, score `WS`, FORMAT `WS*`, `<prefix>.walker.*`); in Dioscuri 1.0.0 they are `dioscuri.py`, `DS`,
> `DS*` and `<prefix>.dioscuri.*` (section 6d). The bug and method tables are maintained in `docs/CHANGES.md`.

Date: 2026-11-20 (updated after the comparison with LiRA's code; section 6b added 2026-11-30 after the first real-data
test; section 6c and bug 7 added 2026-12-01). Code: `ToolsVanBox/Walker`, local branch `dev/walker-3.0.0` (from `main` = v2.2.0); PTATO integration:
`ToolsVanBox/PTATO_2`, local branch `dev/ptato-2.0-takeover`. Neither branch is pushed yet; the image `walker:3.0.0` is
not built yet. Companion: `docs/method/Dioscuri_1.0.0_DS_table.pdf` (DS for a given read support / contradiction).

## 1. Summary

Walker scores each somatic candidate in a single PTA cell by how its alleles segregate with nearby germline
heterozygous SNVs (gHets) on the same reads or read pairs, the idea of LiRA (Bohrson et al., Nat Genet 2019): a true
mutation sits on one haplotype, a post-amplification artefact appears with both. PTATO uses the score (WS) to derive
the Walker half of each cell's PTAprob cutoff and to flag Walker-contradicted calls.

Walker 3.0.0 fixes one unintended restriction (mate pairs were not used), replaces a scoring model that counted
uninformative reads as support and depended on an arbitrary orientation by LiRA's haplotype-specific logic, replaces
fixed error assumptions by a per-cell estimate, pools the evidence per haplotype, fixes five bugs, runs much less I/O,
and adds a QC report with mutational profiles by Walker class, a comparison with proposed PTA artefact signatures and
a LiRA-style burden estimate. **WS is on a new scale and gives less support than before** (it now counts only the
mutated haplotype); downstream thresholds are provisional until the first real run.

## 2. Method changes and why

| Change | Walker 2.2.0 | Walker 3.0.0 | Rationale |
|---|---|---|---|
| Mate-pair linkage | gHets in the mate's span were fetched, but every observation from the mate was skipped (`is_read1`/`is_read2` check); linkage limited to one read (~150 bp) | candidate and gHet linked through the same read or its mate | Confirmed unintended by Walker's author. LiRA uses reads and mate pairs. Extends linkage to the insert size (~300-500 bp): more candidates scored and more fragments per candidate; matters most at 10-12x |
| Unit of evidence | each read; overlapping mates counted twice; a gHet fetched in both spans counted twice | each fragment (read pair) once; mates' observations combined (disagreement = "other") | Overlapping mates are not independent observations |
| Evidence weight | sum of the two base qualities per read used as binomial counts (one clean read ~ WS 200) | fragment counts; base quality is a filter (BQ >= 20) | Phred values are not counts; treating them as counts made the model hugely overconfident (2.2.0: 9 vs 10 concordant reads with one discordant read jump from WS 6 to 227) |
| Evidence and scoring model | cis = (gHet REF, somatic REF) + (gHet ALT, somatic ALT), trans = the rest; reads of **both** haplotypes counted; three models with P(trans) = 0.001 / 0.5 / 0.9 | **only the mutated haplotype is evidence** (ALT = concordant, REF = discordant), as in LiRA; true: ALT at 1 - ε on that haplotype; artefact: ALT on a fraction φ = 0.5 of its copies; the other haplotype (REF under both models) cancels; both orientations scored alike | A PTA artefact arises on one template copy, so it sits on one haplotype like a true mutation; the other haplotype shows REF either way and cannot discriminate. 2.2.0 counted those reads as support, so WS grew with total linked depth and with PTA allelic imbalance (2 ALT fragments + 8 REF fragments of the other haplotype: WS ~30 instead of ~7). 2.2.0 was also asymmetric (discordance tolerated at 0.1% in cis, 10% in trans: 9 concordant + 1 discordant read gave WS 6 in cis, 1183 in trans) |
| Background discordance | fixed | ε estimated per cell from gHet pairs (minor allele-combination rate; pairs showing one haplotype or > 30% discordance excluded); fallback 0.001 | The noise level differs between cells (amplification quality). gHet pairs are the same kind of two-site observation as a candidate-gHet link. Every score is also computed with the fixed ε so the QC report shows the effect |
| Several gHets | mean of per-gHet scores, including gHets with no informative fragment (score 4.8 each) | **pooled per haplotype block**: gHets phased from the reads (read-backed phase), blocks that no read connects joined with SHAPEIT (normal's genotypes); each fragment counted once per block; WS = mean over blocks | Uses all fragments of a haplotype together (two gHets with 3 fragments each: WS ~9 -> ~18) without double-counting fragments that span several gHets. Read-backed phase is direct and deterministic; SHAPEIT only joins blocks. LiRA itself took the maximum over gHets (and SHAPEIT only for its power map) |
| gHet definition | het in the cell's own genotype | het in the **normal** (PTATO default) | At 10-12x many true hets are genotyped hom in the cell and were discarded. A gHet that shows one allele because one haplotype dropped out locally still separates true mutations (concordant) from artefacts on the remaining haplotype (discordant). Risk: a false het in the normal behaves like a 50:50 discordant gHet; the normal is bulk-sequenced, so this is rare |
| Read filters | none (MAPQ 0, BQ 0; secondary, supplementary, QC-fail and improper pairs used) | primary alignments in proper pairs, MAPQ >= 20, BQ >= 20 | A supplementary alignment shares the read name and could create false links; MAPQ-0 reads are multi-mapped |

## 3. Bugs fixed

1. **Underflow**: with many consistent reads in trans orientation all three likelihoods underflowed to 0 and WS became
   **0** ("contradicted"); e.g. ~100 clean reads -> 0 instead of ~18 900. Now log-sum-exp.
2. **Bin boundaries**: VCF fetches mixed 1- and 0-based coordinates: SNVs at POS = k x 10^7 + 1 were missing from the
   output VCF and multi-base REF alleles spanning a boundary were written twice. Walker now checks that every input
   record is written exactly once.
3. **Indel classification**: two branches could never match (chained comparisons), so reads with the gHet ALT allele
   but without the indel counted as "other" instead of discordant (inflating indel support); any indel length counted
   as the ALT allele.
4. **Shared file handles** across forked worker processes (one file offset for all) - a possible source of errors or
   run-to-run differences.
5. Reads with the variant at query position 0 skipped; a possible hang of the process loop.
6. **Reads counted twice** (found in the side-by-side test, 2026-11-28): 2.2.0 collected the gHets in the read's own
   span *and* in its mate's span (`get_linked_gl_records` called for both) without removing duplicates. When the mates
   overlap, a gHet in the overlap is found twice and the same read is appended twice to the cis/trans list; both
   overlapping mates are then also counted as separate reads, with htslib's overlap base-quality adjustment (one mate
   gets the summed quality, e.g. 80, the other 0 - the identical pairs `(80,40),(80,40)` and `(0,0),(0,0)` in the 2.2.0
   txt). On PQD6GTDBBAE9 this explained 154 of the 220 SNV gHets whose counts differ from a faithful re-implementation
   (run B); combined with base-quality sums used as counts, one extra read can move WS from 0 to several hundred
   (cis 4 / trans 10: WS 0; cis 3 / trans 11: WS 569). 3.0.0 counts each fragment once (README, "fragments").
7. **Input BAM without base-quality recalibration** (an input mismatch rather than a code bug; noted 2026-12-01): in
   PTATO v1 Walker read the BAM published by ASAP, not the BQSR BAM the variants were called from. Because 2.2.0 used
   the summed base qualities as read counts, its scores depended directly on uncalibrated base qualities, and a few
   quality points could tip the cis/trans balance at the borderline sites described in item 6. In 3.0.0 base quality
   is only a filter (BQ >= 20) and fragments are counted, so the published BAM is fine (storing the BQSR BAMs is not
   an option); the remaining effect is which bases pass the BQ filter.

## 4. Speed and maintenance

2.2.0 opened the BAM and ran a full pileup at the gHet for every read x gHet combination, and opened every BAM for
every sample of every record. 3.0.0 fetches the reads once per candidate and looks the bases up in the alignment;
files are opened once per worker. PyVCF (unmaintained) replaced by pysam; unused dependencies removed (pandas,
scikit-learn, scipy). Image: Python 3.12, **no ENTRYPOINT** (required for Nextflow with Docker / Google Batch).

## 5. New outputs

- **QC report** (`<cell>.walker.qc.pdf`, 7 pages) and metrics (`.qc.tsv`): background discordance (pair discordance by
  fragment count and distance, agreement of read-based and SHAPEIT phase); effect of the per-cell ε (score scatter,
  class-change table, score curves); WS distributions, WS vs VAF, discordant fraction with LiRA's expectations;
  informativeness with and without mate linkage; **96-channel profiles** of candidate SNVs that are supported,
  contradicted, unscored and all, with cosine similarities and an indicative artefact share of the unscored ~75%
  (mixture of the contradicted and supported profiles); **burden** (below).
- **Reference signatures**: the proposed PTA artefact signatures (`extra_signatures.tsv`, SBSblood excluded) next to
  the Walker classes: cosine similarity per class and signature, and the artefact share of the unscored candidates
  with each signature as the artefact profile. Expected if Walker works: contradicted resembles the PTA signatures,
  supported does not.
- **Burden** (after LiRA): composite coverage = maximum over the candidate's discordance-free gHets (LiRA's code); a
  power map per position and haplotype on 300 random autosomal 100-kb blocks; d_c measured on gHet pairs (LiRA); rate
  per composite coverage with Jeffreys intervals; LiRA's fit rate(c) = K p^(c-2) + T with p free (paper) and p = 0.5
  (code) - the free p estimates the typical artefact fraction, and agreement of the two T values indicates a robust
  estimate - and a pooled rate (c >= 5); autosomal SNVs per diploid genome. A lower bound (losses before Walker are
  not included); an independent cross-check for ASAP's burden (note in `ASAP_exchange/`).
- TXT output with a header (per candidate: WS, WS by the old mean, blocks, counts, composite coverage, context, ...);
  gHet pair table; VCF FORMAT `WS`, `WSN`, `WSB`, `WSF`, `WSD`.

## 6. The WS scale (see the WS table PDF)

WS = -10 log10 P(artefact | data), equal priors, per haplotype block, counting only the mutated haplotype. With
ε = 0.001-0.01: one ALT fragment ~ WS 4.8; **5 ALT fragments without REF on that haplotype ~ WS 15**; 10 ~ 30;
1 ALT + 1 REF on it ~ 0.03-0.3. Because the other haplotype no longer counts, reaching a given WS needs about twice
the linked coverage of the first 3.0.0 draft. Provisional classes in `thresholds.ini [PTATO]`: supported WS >= 10
(decided 2026-11-20; about 3-4 ALT fragments without REF on the mutated haplotype at 10-12x; to be adapted to the
data),
contradicted WS < 1 (P(artefact) > 0.79; requires a REF fragment on the mutated haplotype). For the profiles a
contradicted SNV also needs >= 3 informative fragments.

## 6b. Update 2026-11-30: noise model, gHet QC, orientation fix, burden headline, QC report

Prompted by the first real-data test (PQD6GTDBBAE9, 15x; `~/PTATO/walker_side_by_side/`; communication PDF
`docs/method/Dioscuri_1.0.0_noise_model.pdf`, script `docs/scripts/make_noise_model_report.py`).

- **The single per-cell ε was wrong in shape.** gHet-pair discordance rose with depth (~1% at 4-6 fragments, 8.7% at
  30+) and with distance; the pooled ε (0.0445) was dominated by deep pairs and by a few gHets out of step with their
  neighbours. It was ~10x too high for the typical locus (one REF fragment on the mutated haplotype was forgiven).
- **gHet QC** (`--ghet-qc-*`, `--no-ghet-qc`): a gHet with >= 3 judged pairs of which >= 50% are discordant
  (>= 2 minor fragments, > 5%) is not used - genome-wide from the pass-1 pairs, and locally from the fragments in each
  candidate's window. On the test cell: 2,892 gHets.
- **Noise mixture** (`--noise-model mixture`, default; `single` = the previous behaviour): a locus is clean (fragments
  discordant at ε) or noisy (at q, PTA chimeras / disturbed amplification); the share of noisy loci
  w = logistic(a + b ln(depth) + c distance), fitted per cell by EM on the pairs after gHet QC (features capped at the
  pairs' 99th percentiles). In the score the true-mutation model of the mutated haplotype becomes
  (1 - w) Bin(ε) + w Bin(q), with w at the link's depth and distance; the artefact model is unchanged. Test cell:
  ε = 0.0041, q = 0.163, w 0.02 (8 fragments, 100 bp) to 0.38 (40 fragments, 300 bp); observed and model discordance
  agree in every depth and distance bin. Falls back to one ε when there is no distinct noisy component.
- **Orientation fix** in `ws_haplotype`: only orientations whose mutated haplotype has >= 1 ALT fragment are scored
  (the candidate was called from ALT reads). Before, "mutation on the haplotype without ALT, every ALT fragment an
  error" was scored too; it lifted weak evidence towards WS ~3 and made WS non-monotonic in the ALT count.
- **Burden**: headline = pooled rate (c >= `--burden-min-c`) and the p = 0.5 fit; the free-p fit is a diagnostic with a
  warning when it collapses (p >= 0.8 or far below the pooled rate; test cell: p = 0.86, burden 1.7); d_c from pairs
  without QC-failed gHets; c values without SNVs plotted as upper bounds. qc.tsv: `burden_snvs(_low/_high)`,
  `burden_free_p_warning`.
- **QC report redesigned** (8 pages): overview with warnings; noise model (pair discordance by QC status, observed vs
  model by depth and distance, fitted w); impact (noise model vs single ε vs fixed ε); scores; informativeness;
  profiles and signatures on shared y-axes; burden. New txt columns `WS_single_epsilon`, `ghets_qc_failed`,
  `noise_w`; gHets that fail QC appear in `ghets` with score `qc`. New qc.tsv keys `noise_*`, `ghets_qc_flagged`,
  `epsilon_single`, `*_single_epsilon`.
- **Effect on the test cell** (re-scored from the run's counts; exact for 838 of 848): contradicted 451 -> 550,
  intermediate 289 -> 194, supported 108 -> 104; the intermediates that move are mostly 1 REF fragment at shallow loci.
  Deep candidates stay contradicted: with >= 20 fragments their median REF share on the mutated haplotype is 0.50 while
  the expected noise there is ~1.7% - they look like artefacts, not noisy true mutations. The artefact share of the
  supported class (signature fit) is unchanged (~0.75): the noise model calibrates noise, it does not change what an
  artefact looks like. Next: a learned artefact model (φ distribution, artefact prior) - see
  `docs/FUTURE_METHOD_AND_PAPER.md`.

## 6c. Update 2026-12-01: learned artefact model

WS keeps two fixed assumptions: an artefact sits on half of its haplotype's copies (φ = 0.5), and a candidate is as
likely to be an artefact as a true mutation. On the test cell neither held (signature fits put the WS >= 10 set at
~0.75 artefact). After scoring, Walker now fits per cell and per variant type (`estimate_artefact_model`):

- **Model**: each scored candidate is a true mutation (prior 1 - π; ALT on every copy of its haplotype, reads under
  the noise model) or an artefact (prior π) on a fraction φ of the copies, with φ drawn from a discrete distribution
  on 0.1 ... 0.9 (pseudo-count 0.5 per grid point). The per-block likelihoods are exactly those of `ws_haplotype`
  (orientations with ALT, the other haplotype under the noise model); blocks multiply. π and the φ weights are fitted
  by EM over the candidates (`candidate = yes`, >= 1 informative block; >= `--artefact-model-min-candidates`, default
  50; indels with fewer use the SNV fit). Not with `--legacy-scoring` or `--no-ghet-pooling`; off with
  `--no-artefact-model`.
- **Outputs**: `P_artefact` (posterior with the learned prior; VCF FORMAT `WSP`), `WS_learned` (WS with the learned φ
  distribution, equal priors), txt column `block_counts` (fragments per haplotype block and w: enough to re-fit
  offline); header `##walkerArtefactModel`; qc.tsv `artefact_model_*`, `*_expected_true_among_scored_candidates`,
  `*_supported_posterior(_expected_fdr)`, `*_supported_ws_expected_fdr`, `burden_snvs_posterior(_low/_high)`; burden
  table column `M_posterior` (sum of 1 - P_artefact per c) and a pooled rate weighted by 1 - P_artefact; QC page
  "Learned artefact model" (φ distribution, posterior by WS class, expected FDR vs calls, model vs signature share per
  P_artefact band with `--signature-check ARTEFACT,TRUE`).
- **WS and the PTATO thresholds are unchanged.** "Supported (posterior)" (`--posterior-supported`, default 0.1) is
  reported in the QC only, until the new test cells.
- **Test cell** (re-scored from run D; `walker_side_by_side/analysis/*.preview_noise_model.walker.qc.pdf`): SNV prior
  π = 0.80, φ mostly 0.5-0.6 (weights 0.36 / 0.37, tail to 0.7-0.9; mean 0.58); log-likelihood +23 over φ = 0.5 only
  (8 extra parameters). Indels: π = 0.98, φ mostly 0.3-0.4. Expected true mutations among the 712 scored candidate
  SNVs: 143. WS >= 10 (101 SNVs): expected FDR 0.23; P_artefact <= 0.1: 15 SNVs, expected FDR 0.07. Burden weighted by
  1 - P_artefact: 610 (95% 447-797) vs 804 pooled.
- **Calibration against signatures** (NNLS: PTA_schweigkofler + the dataset signatures SBS1, SBSblood, SBS17a/b,
  SBS18, SBS37, SBS86, SBS87; SBS30 left out because its cosine with PTA_schweigkofler is 0.89): the artefact share
  falls with P_artefact (0.59 / 0.86 / 0.86 / 0.93 / 0.92 for P < 0.2 / 0.2-0.5 / 0.5-0.9 / 0.9-0.99 / >= 0.99;
  WS >= 10: 0.74), so the model points the right way. In the lowest band it is above the model (0.59 vs 0.12):
  artefacts on (nearly) all copies of their haplotype look exactly like true mutations, so P_artefact and its FDR
  are **lower bounds**. The size of the gap depends on the signature set (with SBS30 in the fit it disappears, because
  SBS30 takes the artefact mutations) and n = 35 there. The confident band carries SBS86 / SBS87 / SBS18.
- **Burden context**: PQD6GTDBBAE9 is a B cell from the chemotherapy relapse (~4.5 years), not from diagnosis, so the
  untreated expectation (~100-200 SNVs at age 4) does not apply directly: treatment (e.g. thiopurines, SBS87) adds
  mutations. The diagnosis B cells of the 8-cell test give the untreated baseline.
- **Signature numbers in the earlier PDFs** were recomputed on 2026-12-01 with the dataset set (they used COSMIC
  SBS1/5/9): 2.2.0 "true" set 0.78 artefact-like (was 0.86), 3.0.0 WS 10-20: 0.81 (0.83), WS >= 20: 0.46 (0.37),
  supported: 0.74-0.77 (0.78). Conclusions unchanged.
- Communication PDF: `docs/method/Dioscuri_1.0.0_artefact_model.pdf` (script `docs/scripts/make_artefact_model_report.py`).

## 6d. Update 2026-12-01: renamed Dioscuri 1.0.0; admixture, per-cell classes, copy-number table

After the 8-cell test (PQD6: 4 diagnosis B cells, 4 chemo-relapse blasts; `~/PTATO/walker_side_by_side/`):
- **Renamed** Dioscuri 1.0.0 (see CHANGELOG). A corrected Walker 2.x (bug fixes and the haplotype-specific test only,
  same outputs as 2.2.0) is kept as Walker 3.0.0, for re-running old PTATO.
- **Admixture**: in one blast (PQD6GTDBBA89) 27% of the shared, clonal (true) mutations showed REF on the mutated
  haplotype (others 4-5%), on every chromosome, with slightly lower VAF: DNA from a cell without the mutations. The
  learned model had absorbed it as artefacts at φ = 0.9 (weight 0.35) and supported almost nothing. Dioscuri now
  estimates the purity per cell and caps φ at 0.8: offline on the run's counts c = 0.03 for that blast (0-0.02 for the
  others), prior 0.62 -> 0.49, true mutations contradicted 12% -> 6%.
- **Classes per cell by expected FDR <= 0.1** (P_artefact <= 0.5 per call): offline, 87-99% of the shared blast
  mutations supported in the three pure blasts (59% in the admixed one), 5-25 supported SNVs per B cell; contradicted
  (DS < 1) 1-3% of true mutations. A fixed DS threshold was not portable (DS >= 10: expected FDR 0.03-0.05 in blasts,
  0.29-0.45 in B cells).
- **Copy-number table** (optional), **signature floor**: the PQD6 truth set fits as 0.16-0.18 PTA_schweigkofler, so
  signature-based artefact shares carry a floor of ~0.17.
- Final numbers after the re-run of the 8 cells with Dioscuri 1.0.0.

## 6a. Comparison with LiRA's code (`parklab/LiRA`)

Same as LiRA: fragment = read name (mates combined; disagreeing mates excluded); gHets = het in the bulk/normal and
known polymorphisms; composite coverage = ALT reads on the mutated haplotype, discordant = REF reads on it; power map
per gHet allele and position, haplotypes from SHAPEIT, maximum over gHets; d_c from gHet pairs; Jeffreys rates; error
component p^(c-2) (p = 0.5 in LiRA's code). Deliberate differences: no bulk BAM (LiRA caps composite coverage by bulk
coverage and checks bulk ALT reads; here SMuRF filters germline variants); indels scored too (LiRA: SNVs only); read
filters MAPQ >= 20, BQ >= 20, proper pairs (LiRA: MAPQ 60, ungapped unclipped reads, no BQ filter); power counted in
fragments (LiRA: `samtools depth`, overlapping mates twice); LiRA's true component is shaped by a germline control,
ours is constant T (plus the pooled c >= 5 rate); a continuous WS per candidate in addition to LiRA's filter logic.

## 7. PTATO integration

New module `modules/local/ShortVariants/Walker/3.0.0/` (2.2.0 kept): reference FASTA (profiles), SHAPEIT's phased VCFs
of the donor (`params.walker_phased_qc`, default true: phase QC and joining of blocks), the normal as gHet sample
(`params.walker_ghet_from_normal`, default true), Walker options in `thresholds.ini [Walker]` (burden on). The WS
classes moved from hard-coded values (1000 / 1 in `ptatoCutoff.R`, 1 in `ptatoFilter.R` and the donor VCF) to
`thresholds.ini [PTATO] walker_supported_ws` / `walker_contradicted_ws` (15 / 1, provisional; the scripts default to
1000 / 1). QC report and metrics are always published (`qc/walker/<cell>/`).

## 8. Validation so far

- 37 unit and synthetic-fixture tests (Walker; 2026-11-30: + orientation monotonicity, noise mixture score, EM
  recovery of ε / q / w, gHet QC; 2026-12-01: posterior = WS with φ = 0.5 and equal priors, blocks multiply, EM recovery
  of π and the φ distribution with calibrated posteriors, artefact-model outputs on the fixture), including the haplotype-specific model (label symmetry, other
  haplotype cancels, artefact fraction), the fixed-p fit and the signature comparison; cis/trans symmetry, artefact, mate-only linkage, overlapping mates,
  supplementary alignments, insertion and deletion classification, bin boundaries, MAPQ-0 reads, ε estimate,
  phased-VCF agreement, 96-channel contexts, exact power map on a fixture block, recovery of T and p by the burden
  fit, read-backed pooling, joining by phase, gHets from the normal, identical output with 1 and n threads, and
  agreement with Walker 2.2.0 when all 2.x switches are set (where 2.2.0 had no bug).
- PTATO: R tests pass (incl. new tests for the threshold arguments); the Nextflow stub run is to be repeated after the
  latest fixes.
- Real data: side-by-side test on one cell (2026-11-27; section 6b). To do: re-run with the noise model, more cells
  (normal and tumour).

## 9. Open items

1. Stub run of PTATO; build and push `walker:3.0.0` (Docker Hub for the HPC, Artifact Registry for GCP) when ready.
2. Test run on the HPC batch; review the QC reports.
3. Then set the WS thresholds (Q2: supported 15 may be too strict at 10-12x) and `walker_min_precision` (Q1: 0.5 vs
   the paper's 0.7).
4. SHAPEIT seed / thread count (HANDOVER item 1) - also because SHAPEIT now joins Walker's haplotype blocks.
5. Optional: compare with LiRA's code (`parklab/LiRA`) for the composite coverage and power-map details.
6. Post-QC port: use the same `thresholds.ini` WS keys.
