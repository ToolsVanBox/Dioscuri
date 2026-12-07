# Beyond Walker 3.0.0 (and LiRA): ideas for an improved method and a methods paper

Status (2026-12-01): the tool is now **Dioscuri 1.0.0** (renamed after the 8-cell test; a corrected Walker 2.x is kept as Walker 3.0.0). Section 3 items 1-5 implemented, plus admixture (purity), per-cell FDR classes and a copy-number table. Reference notes from the Walker side-by-side test (cell PQD6GTDBBAE9, 15x, run
2026-11-27; analysis in `~/PTATO/walker_side_by_side/`). Two tracks:

- **Now (no new data needed):** refine Walker 3.0.0 with a better noise model and a learned PTA artefact model
  (section 3), re-run the side-by-side test, then more cells.
- **Later (needs new validation data):** a novel method and a small computational methods paper (sections 4-6).

## 1. Working name (parked until the method is novel and tested)

Favourite: **Dioscuri** (Castor and Pollux: twins who look identical, one mortal and one divine - a PTA artefact and a
true mutation look identical until the haplotype is checked; also the two homologous haplotypes). Tagline: *telling
the twins apart*. Wish: get **discovery** into the description or acronym (alliteration). Draft acronyms:

- **D**etecting **I**n-phase **O**rigins of **S**omatic **C**hanges **U**sing **R**ead-linked **I**nference
- **DI**stinguishing **O**riginal **S**omatic mutations from **C**opying artefacts **U**sing **R**ead-linked haplotype
  **I**nformation

Also considered: **Proteus** (shape-shifter who must reveal his true form when held fast; draft "PRObabilistic Test
of haplotype Exclusivity Using Sparse reads"; drawback: *Proteus* is a bacterial genus, noisy literature searches) and
**HapTA** (Haplotype-based PTA Analysis, echoing PTATO; clear but forgettable; could name the PTATO module). Rejected:
Ariadne (an existing linked-read tool), Clotho (Klotho gene), Janus (overused), LyRA, Aletheia, Echo, TETHER.
Check GitHub, bioconda, PyPI and PubMed for clashes before choosing.

## 2. What is LiRA, what is new in Walker 3.0.0

Already in LiRA (Bohrson et al., Nat Genet 2019; code `parklab/LiRA`): candidate linked to germline hets (gHets) by
the read and its mate; only the mutated haplotype is evidence (ALT concordant, REF discordant); gHets from the bulk;
discordance measured on gHet pairs; composite coverage, power map, burden extrapolation.

New in 3.0.0 (useful, each incremental on its own): continuous probabilistic score instead of a pass/fail rule;
pooling across gHets per haplotype block (LiRA: maximum over gHets); SHAPEIT joins read-backed blocks; indels;
per-cell epsilon; QC report. See `WALKER_3.0.0_REPORT.md` section 6a.

## 3. Near-term development (current data is enough)

Evidence from the test cell (D_default QC report, `walker.pairs.txt`, signature fits):

1. **Epsilon is not one number per cell.** gHet-pair discordance rises with depth (~1% at 4-6 fragments, 8% at 30+)
   and with distance between the gHets (4% < 100 bp, 7% at 300-500 bp: chimeras / template switching). Pooled
   estimate 0.0445 is dominated by deep pairs. Two-component mixture: ε = 0.0048 for 89% of pairs + 11% "bad" pairs
   (minor share ~0.17). Excluding 1,332 gHets discordant with >= 50% of their neighbours: pooled 0.021, still rising
   with depth (0.009 -> 0.046). The same problem inflates LiRA-style d_c in the burden estimate (0.04 -> 0.40).
   - Plan: **gHet QC** (flag gHets discordant with most neighbours; drop from scoring, ε and d_c) + **robust,
     depth- and distance-aware ε** (mixture or beta-binomial, per cell). Report old and new estimate in the QC.
   - Impact check (re-scoring the 848 scored candidates): supported stable (104-108); 70-107 intermediates (mostly
     1 REF fragment) move to contradicted.
2. **Learned PTA artefact model + honest error rate for "supported".** Fixed φ = 0.5 and equal priors make WS
   over-confident: with ε 0.0445, 4 clean fragments give WS 11.6, 7-8 give ~20-22. Signature fits (PTA_schweigkofler vs
   COSMIC SBS1/5/9, NNLS) by WS band: < 1: ~0.98 artefact; 1-3: ~1.0; 3-10: ~0.96; **10-20: 0.83**; >= 20 (n = 17):
   0.37; unscored: 0.98. The 2.2.0 "true" set (WS >= 1000) was 0.86 artefact-like. (Recomputed 2026-12-01 with the
   dataset signatures SBS1, SBSblood, SBS17a/b, SBS18, SBS37, SBS86, SBS87 - no SBS30, cosine 0.89 with PTA: 10-20
   0.81, >= 20 0.46, 2.2.0 "true" set 0.78.) So artefacts on most of their
   haplotype's copies (early copy error + dropout of sister copies) are common, and the candidate prior is ~80-98%
   artefact.
   - Plan: estimate per cell the **φ distribution and the artefact prior** across candidates (EM), so WS becomes a
     calibrated posterior; thresholds then on P(artefact), not on fixed WS values. Estimate the residual artefact
     share of "supported" by signature fitting -> a **calibrated FDR for supported calls**.
   - **Implemented 2026-12-01** (report section 6c): `P_artefact`, `WS_learned`, posterior-weighted burden, QC page.
     Test cell: π = 0.80, φ mostly 0.5-0.6; signature share falls with P_artefact (0.59 at P < 0.2 vs 0.74 for
     WS >= 10, dataset signatures without SBS30) but the model is a lower bound (0.12 vs 0.59 at P < 0.2).
     Report: `Walker_3.0.0_artefact_model.pdf`.
     Next: validate on 8 cells (4 B cells, 4 blasts of one relapse; shared clonal mutations as truth); then choose
     thresholds on P_artefact; consider adding the 96-channel context to the model (risk: circular with the
     signature check) and a depth term for the noisy-locus discordance q (calibration at 30+ fragments).
3. **Scoring quirk:** `ws_haplotype` also scores the reverse orientation (mutation on the haplotype without ALT
   reads), which lifts weak evidence to WS ~1-3 and makes the score non-monotonic in ALT count (QC p3). Down-weight
   the orientation with 0 ALT on the mutated haplotype without breaking ALT-on-both-haplotypes.
4. **Burden:** pooled (829, 95% 635-1048) and p = 0.5 fit (864) agree; free-p fit degenerate (1.7). Make pooled /
   p = 0.5 primary, free p a diagnostic; plot c with M_c = 0 as upper bounds.
5. **QC report:** one-page verdict; min n per binned point; shared y-axes and COSMIC colours for profiles; a
   calibration panel (germline-pair vs candidate discordance by depth).
6. **Side-by-side test next time:** submit B, C, D, D0 in parallel (sbatch per run); fix the cutoff-file display in
   `run_compare.sh` (it shows the ptatotable).

## 4. Candidate contributions for a paper (strongest first)

1. **PTA-calibrated noise model** (section 3.1): LiRA's zero-tolerance rule assumes almost no background
   discordance; in PTA it is substantial, depth- and distance-structured, and partly gHet-specific. A fixed rule
   always fails true mutations at deep/over-amplified loci.
2. **Explicit, learned PTA artefact model with an honest error rate** (section 3.2): φ distribution per cell (PTA's
   quasi-linear amplification), artefact prior, and the residual share of haplotype-clonal artefacts that no linkage
   method can resolve, estimated by signatures -> calibrated FDR for "supported". Not quantified by LiRA or (to our
   knowledge) anyone else.
3. **Built for sparse coverage:** mate linkage, block pooling, SHAPEIT joining, gHets from the normal. Needs
   downsampling (30x -> 15x -> 10x): scored fraction and sensitivity vs LiRA.
4. **From ~30% scorable to all candidates:** haplotype-validated labels calibrate a genome-wide classifier (PTATO's
   random forest / cutoff); signature-based artefact share of the unscored as a check. Framing: sparse direct
   evidence calibrates dense indirect evidence.
5. Supporting: cell-level amplification QC (ε, chimera vs distance, artefact share); burden with honest uncertainty;
   indels; the Walker 2.x cis/trans flaw as a cautionary analysis (careful: published PTATO results used 2.x).

**Positioning vs SCAN2** (Luquette et al., Nat Genet 2022; the PTA-specific caller): to our knowledge it uses local
allele balance from germline hets (dense, indirect) and signature-based rescue, not read linkage. Angle: direct
haplotype evidence, sparse but decisive. Combining both kinds of evidence could be the headline (bigger project).

## 5. Validation needed (new data)

- **Mutations shared by clonally related cells** as true positives (carTracing clones, if expanded clones exist) -
  the best truth set.
- Downsampling of deeper cells; in-silico artefacts with realistic φ.
- Head-to-head: LiRA, SCAN2, Walker 2.2.0, PTATO with each.
- Metrics: sensitivity at fixed FDR, calibration of P(artefact), scored fraction vs depth, burden accuracy.
- Venue estimate with 1-3 + truth benchmark + comparisons: Bioinformatics / NAR Genomics & Bioinformatics level.

### Preprint plan (2026-12-03)

- Dataset 1: the 12-cell PQD6 set (4 diagnosis B cells, 4 chemo-relapse blasts, 4 CAR-T-relapse blasts; two
  relapse clades give a shared-mutation truth set). Copy-number / LOH table supplied per cell.
- Dataset 2 (one more model dataset): first choice is the dataset used for the PTATO paper (the user is locating
  it). Other options, in order: PTA cells from clonal expansions with bulk WGS per clone; a second leukaemia with
  relapse; low-burden public PTA data (e.g. neurons); spike-ins / BAM mixtures as computational controls.

## 6. Walker 2.2.0 findings to report (communication)

- Conceptual flaw: reads of the haplotype without the variant counted as support -> WS follows depth and allelic
  imbalance. Model and real data: `Walker_2.2.0_coverage_imbalance.pdf` (script `make_walker_2x_impact.py`), with
  `Walker_2.2.0_concordance_issue.pdf`. Real data: per gHet the 2.x score rises 0.5-0.8 log10 with other-haplotype
  REF reads at fixed mutated-haplotype evidence; per candidate Spearman 0.85 (clean mutated haplotype) between the
  2.2.0 WS and the other haplotype's reads; 56 of 315 artefact-like candidates in the 2.2.0 "true" set.
- Formula reproduced exactly (464 of 465; the one exception is the known underflow bug). Disagreements with a
  faithful re-implementation (run B) come from 2.2.0 read counting: the indel bug (discordant reads in "other";
  91 of 99 indel gHets), **reads counted twice when mates overlap** (gHets fetched for the read's and the mate's span;
  154 of 220 differing SNV gHets; not yet in the report's bug list), secondary/supplementary alignments, and the
  knife-edge of base-quality-weighted counts (cis 3 / trans 11 -> WS 569; cis 4 / trans 10 -> WS 0).
- Cleanest examples: 21:22457663 (one REF read, no ALT read: 2.x WS 240); 10:84095977 (3 ALT / 4 REF on the mutated
  haplotype: 2.2.0 WS 671, one read changes it to 0).
