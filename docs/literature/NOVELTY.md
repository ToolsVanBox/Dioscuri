# What is new in Dioscuri 1.0.0 (against the literature in README.md)

Status 2026-12-02. This rests on a web search plus the papers in `~/PTATO/documentation/`, not on a systematic review.
Before the paper, check the "cited by" lists of LiRA (Bohrson 2019) and Conbase (Hård 2019) again.

## Not new (Dioscuri builds on these)

- **Read-backed linkage of somatic candidates to germline hets in single cells, including mate pairs**: LiRA
  (Bohrson 2019, MDA); also used in Conbase (Hård 2019) and PTATO v1 (Middelkamp 2023, via Walker 2.x).
- **Power map / composite coverage for a genome-wide burden estimate**: LiRA. Dioscuri's burden estimate follows it.
- **Haplotype evidence as labels for a genome-wide classifier**: MosaicForecast (Dou 2020) and Samovar (Darby 2019),
  in bulk / barcoded linked reads; PTATO v1 used linked reads to set its PTAprob cutoff.
- **FDR control for single-cell SNV calls**: ProSolo (Lähnemann 2021), without haplotype linkage.
- **Haplotype-specific copy number in single cells**: CHISEL (Zaccaria 2021), SIGNALS (Funnell 2022).
- **Timing mutations relative to copy-number gains by multiplicity**: Gerstung 2020 (bulk).

## New (to our knowledge)

**1. A calibrated, per-cell probabilistic model for linked-read evidence in PTA data.** LiRA, Conbase and Walker
classify candidate–gHet pairs with fixed rules or counts.
- Dioscuri scores each candidate by a likelihood ratio: a true mutation on the haplotype versus an artefact on a
  fraction φ of that haplotype's copies.
- Only the mutated haplotype's fragments count. The other haplotype's fragments carry no information, and Walker 2.x
  wrongly counted them as support.

**2. A per-cell noise model fitted on germline het pairs.**
- Background discordance is a mixture: clean loci at ε, plus a share w of noisy loci at q (PTA chimeras / locally
  disturbed amplification).
- w depends on depth and link distance.
- It is fitted by EM on gHet–gHet pairs after a gHet QC step.
- Earlier tools used no noise model or a fixed error rate.

**3. A learned per-cell artefact model, giving a calibrated posterior P(artefact).**
- EM over the artefact prior π and the distribution of the artefact fraction φ (grid 0.1–0.8), per cell and variant
  type.
- PTA artefacts are not fixed at φ = 0.5 (LiRA's MDA expectation): the cell's own data decide.

**4. Per-cell false-discovery-rate control on linked-read evidence.**
- "Supported" is the largest set of a cell's candidates whose expected FDR (mean posterior) is ≤ 10%.
- So supported calls mean the same error rate in every cell, which a fixed score threshold does not give. In the
  8-cell test, a fixed DS ≥ 10 meant an expected FDR of 0.29–0.45 in B cells against 0.03–0.05 in blasts.

**5. Admixture (purity) estimated per cell.**
- A term for DNA from a cell without the mutations (ambient DNA, partial doublets): true mutations then show REF on
  their own haplotype.
- Estimated per cell (0–0.20) and used in the scores, with a QC warning. It was found and checked on an admixed blast.

**6. Evidence pooled per haplotype block.**
- Fragments are pooled over all gHets of a block: read-backed phase, with blocks joined by statistical phasing
  (SHAPEIT5).
- gHets are defined in the matched normal. Cell-level genotyping misses true hets at 10–15x.
- Together with mate-pair linkage, this scores about twice as many candidates as Walker 2.x on the same data.

**7. Copy-number-aware interpretation.**
- A mutation on m of the k copies of its haplotype shows ALT on m/k of that haplotype's fragments.
- After copy-neutral LOH or a gain, mutations younger than the event therefore look like artefacts. This was shown on
  the blasts: 86% of shared mutations in cnLOH regions were contradicted.
- Dioscuri takes a per-cell copy-number / LOH table, leaves those regions out of the model fit and flags them (DSR).
- In those regions a "contradiction" is timing information, not an artefact call. This is a haplotype-resolved,
  single-cell counterpart of bulk multiplicity timing.
- Planned: explicit m/k scoring and an LOH detector from gHet allele balance.

**8. Linked reads decide calls in a production pipeline.**
- In PTATO 2.0.0, the Dioscuri class decides PASS for every call it scores (supported → PASS, contradicted → not
  PASS). The random-forest PTAprob decides the rest.
- Each call records which one decided it.
- Earlier, linked reads only calibrated a cutoff (PTATO v1) or produced training labels (MosaicForecast).

**9. Built-in checks against independent evidence.** The per-cell QC report has:
- a mutational-signature check per posterior band, against a "signature floor" measured on a truth set (true
  mutations fit as about 17% "PTA artefact");
- a posterior-weighted burden estimate;
- read-based vs statistical phase agreement.

**10. Validation design.** The truth set is mutations shared by clonally related cells (one leukaemic clade),
outside copy-number regions. Against it:
- 87–98% supported, 1–3% contradicted, in pure blasts;
- 60% supported in the admixed cell, which is why the purity term exists.

Planned extension: 12 cells, three clades with known trees.

## Limits to state in the paper

- Only candidates linked to a gHet can be scored (read + mate, ≤ 1 kb). This is the same limit as LiRA and Conbase;
  sensitivity depends on heterozygosity and insert size.
- Artefacts present on all copies of their haplotype (φ = 1) are indistinguishable from true mutations by any
  linked-read method.
- In copy-number-altered regions the model needs the CN/LOH table, and copy-neutral LOH needs BAF to be detected.
- The posterior assumes the learned φ distribution and prior describe the cell. With few candidates (fewer than 50)
  the model falls back to fixed thresholds.
