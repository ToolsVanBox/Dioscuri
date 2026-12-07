# Changes from Walker 2.2.0

Maintained with `docs/scripts/make_changes_report.py` (also writes `docs/Dioscuri_changes.pdf`). Updated 2026-12-07.

Walker 3.0.0 (corrected) = the corrected Walker 2.x (bug fixes and the haplotype-specific test only, same outputs); Dioscuri 1.1.0 = the new method.

## A. Bugs in Walker 2.2.0

| # | Bug | Effect / evidence | Walker 3.0.0 (corrected) | Dioscuri 1.1.0 |
|---|---|---|---|---|
| 1 | Likelihood underflow | Many consistent trans reads: all three likelihoods 0, WS 0 ("contradicted"); ~100 clean reads gave 0 instead of ~18,900 | fixed | fixed |
| 2 | Bin boundaries (1- and 0-based coordinates mixed) | SNVs at position k x 10^7 + 1 missing from the output; multi-base REF alleles across a boundary written twice | fixed | fixed |
| 3 | Indel classification (chained comparisons that never match) | Reads with the gHet ALT allele but without the indel counted as "other", not discordant: indel support inflated (91 of 99 indel gHets in PQD6GTDBBAE9) | fixed | fixed |
| 4 | File handles shared across worker processes | Possible errors and run-to-run differences | fixed | fixed |
| 5 | Variant at read position 0 skipped; possible hang of the process loop | Lost reads | fixed | fixed |
| 6 | Reads counted twice (gHets fetched for the read and the mate span, no de-duplication) | Overlapping mates double-counted with htslib overlap qualities (80/0); 154 of 220 differing SNV gHets in PQD6GTDBBAE9 | fixed | fixed |
| 7 | Mates never used (every observation from the mate skipped) | Linkage limited to one read (~150 bp); confirmed unintended by the author | fixed | fixed |
| 8 | Input BAM without base-quality recalibration (input mismatch) | Raw base qualities fed the score directly (bases used as counts) | harmless (BQ only a filter) | harmless (BQ only a filter) |

## B. Model flaws in Walker 2.2.0 (not bugs)

| Flaw | Effect / evidence | Walker 3.0.0 (corrected) | Dioscuri 1.1.0 |
|---|---|---|---|
| Other haplotype counted as support (cis/trans over both haplotypes) | Score follows depth and allelic imbalance: Spearman 0.80-0.99 with the other haplotype's REF at fixed evidence, all 8 test cells; 33-77 artefact-like "true" calls per cell | fixed: only the mutated haplotype | fixed: only the mutated haplotype |
| Base qualities used as read counts | One read moved WS from 0 to 569 (cis 4 / trans 10 vs 3 / 11) | fixed: fragment counts | fixed: fragment counts |
| Asymmetric error rates (0.1% cis, 10% trans) | 9 + 1 discordant: WS 6 in cis, 1183 in trans | fixed: symmetric | fixed: symmetric |
| Uninformative gHets in the mean (4.8 each) | Score diluted / inflated by gHets without evidence | fixed: informative gHets only | fixed: pooled per haplotype block |
| MAPQ 0, secondary, supplementary, improper reads used | False links through mismapped reads | fixed: MAPQ/BQ 20, proper pairs | fixed: MAPQ/BQ 20, proper pairs |
| gHets het in the cell, not the normal | At 10-15x many true hets look hom in the cell and are lost | option (--ghet-sample) | normal by default |
| Fixed WS thresholds in PTATO (1000 / 1) | Not portable between cells | supported >= 10, contradicted < 1 | per-cell classes (expected FDR) |

## C. Method: Walker 2.2.0 vs Dioscuri 1.1.0

| Walker 2.2.0 | Dioscuri 1.1.0 | Status |
|---|---|---|
| Counts both haplotypes (the conceptual flaw) | Only the haplotype carrying the variant is evidence | done |
| One read at a time | Read pairs, pooled per haplotype block, joined by SHAPEIT | done |
| Fixed error rates | Noise model per cell (clean / noisy loci, by depth and distance) plus gHet QC | done |
| Artefacts on half the copies, equal priors | phi distribution (0.1-0.8) and artefact prior learned per cell: P_artefact | done |
| No account of the mutation type | Separate artefact priors for C>T at CpG, other C>T and other SNVs (1.1.0) | done |
| No check for mixed cells | Admixture: per-cell purity in the model, QC warning at >= 3% | done |
| Fixed WS thresholds | Classes per cell: supported = expected FDR <= 0.1 (VCF DSC) | done |
| No copy-number awareness | Optional per-cell copy-number / LOH table (--cnv-table) | done |
| No burden estimate | LiRA-style burden with a posterior-weighted estimate | done |
| No QC | QC report incl. signature check with the signature floor | done |
| - | Validation on the 8-cell test with Dioscuri 1.0.0 (blast truth set) | pending re-run |
| - | PTATO_v2 module switched from Walker to Dioscuri | done |
