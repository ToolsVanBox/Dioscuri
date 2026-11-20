# Walker 3.0.0 - summary of changes and rationale

Date: 2026-11-20 (updated after the comparison with LiRA's code). Code: `ToolsVanBox/Walker`, local branch `dev/walker-3.0.0` (from `main` = v2.2.0); PTATO integration:
`ToolsVanBox/PTATO_2`, local branch `dev/ptato-2.0-takeover`. Neither branch is pushed yet; the image `walker:3.0.0` is
not built yet. Companion: `docs/Walker_3.0.0_WS_table.pdf` (WS for a given read support / contradiction).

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

- 29 unit and synthetic-fixture tests (Walker), including the haplotype-specific model (label symmetry, other
  haplotype cancels, artefact fraction), the fixed-p fit and the signature comparison; cis/trans symmetry, artefact, mate-only linkage, overlapping mates,
  supplementary alignments, insertion and deletion classification, bin boundaries, MAPQ-0 reads, ε estimate,
  phased-VCF agreement, 96-channel contexts, exact power map on a fixture block, recovery of T and p by the burden
  fit, read-backed pooling, joining by phase, gHets from the normal, identical output with 1 and n threads, and
  agreement with Walker 2.2.0 when all 2.x switches are set (where 2.2.0 had no bug).
- PTATO: R tests pass (incl. new tests for the threshold arguments); the Nextflow stub run is to be repeated after the
  latest fixes.
- **Not yet done**: a run on real data. Expected effects there: more candidates scored (mate linkage, gHets from the
  normal, pooling), a different WS distribution, different Walker-half cutoffs.

## 9. Open items

1. Stub run of PTATO; build and push `walker:3.0.0` (Docker Hub for the HPC, Artifact Registry for GCP) when ready.
2. Test run on the HPC batch; review the QC reports.
3. Then set the WS thresholds (Q2: supported 15 may be too strict at 10-12x) and `walker_min_precision` (Q1: 0.5 vs
   the paper's 0.7).
4. SHAPEIT seed / thread count (HANDOVER item 1) - also because SHAPEIT now joins Walker's haplotype blocks.
5. Optional: compare with LiRA's code (`parklab/LiRA`) for the composite coverage and power-map details.
6. Post-QC port: use the same `thresholds.ini` WS keys.
