# Literature and resources: linked-read (read-backed phasing) analysis of somatic mutations

Compiled 2026-12-02 from a web search (papers + GitHub) and the PDFs in `~/PTATO/documentation/`. Novelty of
Dioscuri relative to this list: [NOVELTY.md](NOVELTY.md).

**Terminology.** In this field "linked reads" means two different things:
- **Read-backed linkage** (LiRA's sense, and Dioscuri's): a somatic candidate and a nearby germline heterozygous SNV
  (gHet) are covered by the same read or read pair, so the candidate can be placed on a haplotype.
- **10x Genomics / stLFR / TELL-Seq barcoded "linked reads"**: long molecules carry a shared barcode. Methods for these
  (e.g. Samovar) use the same haplotype logic over longer distances.

Only DOIs and details confirmed in the search are given; author lists are shortened to what was confirmed. "Local copy" = PDF in `~/PTATO/documentation/`.

## 1. Linked-read / read-phasing methods for somatic mutations in single cells

| Paper | What it does | Relevance to Dioscuri |
|---|---|---|
| Bohrson CL, Barton AR, Lodato MA, ... Park PJ. **Linked-read analysis identifies mutations in single-cell DNA-sequencing data.** *Nat Genet* 51:749-754 (2019). doi:10.1038/s41588-019-0366-2. Code: `github.com/parklab/LiRA` (local clone `~/PTATO/LiRA`). Local copy (+ suppl.). | **LiRA**: read-backed phasing of candidate SNVs with nearby gHets in MDA single-cell data (read and mate pair). Candidates seen only in discordant pairs are artefacts. Composite coverage / power map gives a genome-wide mutation-rate estimate. Most candidates are too far from a gHet (~73% in the paper; ~17% analysable in ~45x neurons in the preprint). | The direct ancestor. Dioscuri's burden estimate is LiRA-style (power map, p = 0.5 fit). Dioscuri replaces the rule-based pair classification with a likelihood model and per-cell learned artefact model. |
| Hård J et al. **Conbase: a software for unsupervised discovery of clonal somatic mutations in single cells through read phasing.** *Genome Biol* 20:68 (2019). doi:10.1186/s13059-019-1673-8. Code: `github.com/joannahard/Genome_Biology_2019`. | Read phasing with gSNVs **across many cells** to find **clonal** mutations (shared by cells). Benchmarked best in FDR / specificity vs Monovar, SCcaller and LiRA (simulations, clonal lymphocytes). ~50% of the genome phasable at 650-bp libraries. | Closest relative for multi-cell use. Dioscuri works per cell (private mutations too) and uses shared mutations only as a truth set. |
| Middelkamp S et al. **Comprehensive single-cell genome analysis at nucleotide resolution using the PTA Analysis Toolbox.** *Cell Genomics* 3(9):100389 (2023). Code: `github.com/ToolsVanBox/PTATO`. Local copy. | **PTATO**: PTA artefact filtering by a random forest (PTAprob) with a per-cell cutoff set from linked-read evidence (Walker 2.x) and cosine similarity. Linked reads detect a small subset of artefacts with high specificity, low sensitivity. | The pipeline Dioscuri replaces Walker in (PTATO 2.0.0, 2026-12-02: Dioscuri decides the calls it scores). Walker 2.2.0's flaws: `docs/walker_2.2.0/`. |
| Middelkamp et al. **STAR Protocols** (2025): protocol for genome-wide analysis of somatic variants at single-cell resolution with PTA (PTATO). | How-to for PTATO v1. | Context only. |

## 2. Phasing-based mosaic / somatic callers outside single cells

| Paper | What it does | Relevance |
|---|---|---|
| Dou Y et al. (Park PJ). **Accurate detection of mosaic variants in sequencing data without matched controls.** *Nat Biotechnol* (2020). doi:10.1038/s41587-019-0368-8. Code: `github.com/parklab/MosaicForecast`. | **MosaicForecast**: read-based phasing labels phasable candidates (mosaic = three haplotypes; >3 = artefact) as training data for a random forest on read features, then predicts genome-wide. Only ~10-30% of variants phasable with short reads. | Same idea as PTATO's design (phasing as labels for a genome-wide classifier). Dioscuri's per-cell posterior is the analogue of those labels, with a calibrated FDR. |
| Darby C et al. **Samovar: single-sample mosaic single-nucleotide variant calling with linked reads.** *iScience* (2019). PMC6609817. Code: `github.com/cdarby/samovar`. | Mosaic SNVs from 10x barcoded linked reads: all variant reads on one haplotype; random forest on haplotype features. | Barcoded linked reads; same haplotype principle over long distances. Cites LiRA as the single-cell predecessor. |
| (2026, *AJHG*) Accurate detection of sub-1% frequency somatic mutations by WGS. ScienceDirect S0002929726003502. | Phases low-VAF mutations to nearby germline SNPs: exactly three haplotypes = confirmed, more = alignment artefact. | Recent bulk use of the same haplotype count logic. Details not checked beyond the search summary. |
| smrest (bioRxiv 2024, 10.1101/2024.02.26.582089). **Detecting somatic mutations without matched normal samples using long reads.** | Long-read somatic calling; haplotype phasing is a key signal. | Long-read analogue. |

## 3. Other single-cell somatic callers (no read-backed linkage, or only as a filter)

| Paper | Approach | Relevance |
|---|---|---|
| Dong X et al. (Vijg J). **Accurate identification of single-nucleotide variants in whole-genome-amplified single cells.** *Nat Methods* (2017). doi:10.1038/nmeth.4227 (corrected Oct 2017). Code: `github.com/biosinodx/SCcaller`. | **SCcaller** (+ SCMDA): local allelic amplification bias from nearby gHets; likelihoods for artefact / het / hom. Diploid only. | Uses gHets for allele balance, not for haplotype linkage. |
| Luquette LJ, Bohrson CL, Sherman MA, Park PJ. **Identification of somatic mutations in single cell DNA-seq using a spatial model of allelic imbalance.** *Nat Commun* 10:3908 (2019). doi:10.1038/s41467-019-11857-8. Code: `github.com/parklab/scan-snv`. Local copy. | **SCAN-SNV**: spatial (Gaussian process) model of allelic imbalance from gHets; >3-fold lower FDR than Monovar / SCcaller. | Successor SCAN2 is the main PTA alternative. |
| Luquette LJ et al. (Park PJ). **Single-cell genome sequencing of human neurons identifies somatic point mutation and indel enrichment in regulatory elements.** *Nat Genet* 54:1564-1571 (2022). doi:10.1038/s41588-022-01180-2. Code: `github.com/parklab/SCAN2`. Local copy. | **SCAN2**: allele balance + per-cell artefact-signature weighting (PTA); SNVs and indels; 52 PTA neurons. | Main comparison for a Dioscuri paper: signature-based vs linked-read artefact evidence. |
| Lähnemann D, Köster J, Fischer U, Borkhardt A, McHardy AC, Schönhuth A. **Accurate and scalable variant calling from single cell DNA sequencing data with ProSolo.** *Nat Commun* 12:6744 (2021). doi:10.1038/s41467-021-26938-w. Code: `github.com/prosolo/prosolo`. | MDA single cell + bulk; models amplification bias and copy errors varying along the genome; **first reliable FDR control** for single-cell SNVs. | FDR control precedent (Dioscuri: per-cell FDR from the learned linked-read posterior). |
| **Single-nucleotide variant calling in single-cell sequencing data with Monopogen.** *Nat Biotechnol* (2023). doi:10.1038/s41587-023-01873-x. | Single-cell (incl. sparse) SNV calling: germline by LD with reference panels, somatic by co-segregation across cells. | Population-level, low-coverage; different regime. |
| **Monovar** (Zafar H et al.). | Multi-cell consensus SNV calling. | Benchmark baseline in Conbase / SCAN-SNV. Not re-checked in this search. |

## 4. Amplification chemistry and datasets

| Paper | Relevance |
|---|---|
| Gonzalez-Pena V et al. **Accurate genomic variant detection in single cells with primary template-directed amplification.** *PNAS* (2021). doi:10.1073/pnas.2024176118. | PTA chemistry (terminators make amplification quasi-linear). The data Dioscuri targets. |
| Lodato MA et al. **Somatic mutation in single human neurons tracks developmental and transcriptional history.** *Science* 350:94-98 (2015). doi:10.1126/science.aab1785. | MDA single-neuron sSNVs; the dataset behind LiRA. |
| Zhang L et al. (Vijg J). **Single-cell whole-genome sequencing reveals the functional landscape of somatic mutations in B lymphocytes across the human lifespan.** *PNAS* 116:9014-9019 (2019). doi:10.1073/pnas.1902510116. | Expected B-cell burden with age (<500 per cell in newborns, >3,000 in centenarians); relevant to the B-cell burden check. |
| Hård J, Mold J, ... Ameur A et al. **Long-read whole-genome analysis of human single cells.** *Nat Commun* 14:5164 (2023). doi:10.1038/s41467-023-40898-3. | Droplet MDA + PacBio HiFi in single T cells; better haplotype phasing; future long-read version of linkage. |
| Zhang L, Lee M, Maslov A, Montagna C, Vijg J, Dong X. **Analyzing somatic mutations by single-cell whole-genome sequencing.** *Nat Protoc* (2024). doi:10.1038/s41596-023-00914-8. | SCMDA + SCcaller protocol, incl. sensitivity from germline hets. |
| SMaHT Network preprint: **A comprehensive view of somatic mosaicism by single-cell DNA analysis.** bioRxiv (2025). doi:10.1101/2025.10.31.685648. | 102 PTA nuclei (lung, colon) called with SCAN2 and validated by duplex sequencing: a benchmark design for Dioscuri. |
| Huang AY, Lee EA. **Identification of somatic mutations from bulk and single-cell sequencing data.** *Front Aging* (2022). PMC9261417. | Review: phasing and linked reads as strategies. |

## 5. Phasing tools (used or relevant)

| Tool | Reference |
|---|---|
| SHAPEIT5 (used by PTATO; joins Dioscuri's read-backed blocks) | Hofmeister RJ et al. *Nat Genet* (2023). doi:10.1038/s41588-023-01415-w. |
| HapCUT2 (read-backed haplotype assembly) | Edge P, Bafna V, Bansal V. *Genome Res* 27:801-812 (2017). doi:10.1101/gr.213462.116. `github.com/vibansal/HapCUT2`. |
| WhatsHap (read-based phasing) | Patterson M, Marschall T, Pisanti N, van Iersel L, Stougie L, Klau GW, Schönhuth A. *J Comput Biol* 22:498-509 (2015). doi:10.1089/cmb.2014.0157. |
| Barcoded linked-read toolkits | LRTK (`github.com/ericcombiolab/LRTK`), LRez (PMC9710615). Not needed for PTA short reads. |

## 6. Copy number, haplotypes and mutation timing (Dioscuri's copy-number reasoning)

| Paper | Relevance |
|---|---|
| Zaccaria S, Raphael BJ. **Characterizing allele- and haplotype-specific copy numbers in single cells with CHISEL.** *Nat Biotechnol* 39:207-214 (2021). doi:10.1038/s41587-020-0661-6. Code: `github.com/raphael-group/chisel`. | Haplotype-specific CN (incl. copy-neutral LOH) from low-coverage single-cell DNA via BAF on phased blocks: a model for PTATO's planned BAF / CNV-LOH table. |
| Funnell T et al. **Single-cell genomic variation induced by mutational processes in cancer.** *Nature* 612:106-115 (2022). doi:10.1038/s41586-022-05249-0. | **SIGNALS**: HMM phasing CN events to homologues in single-cell genomes. Same goal. |
| Gerstung M et al. (PCAWG). **The evolutionary history of 2,658 cancers.** *Nature* 578:122-128 (2020). doi:10.1038/s41586-019-1907-7. | Timing point mutations relative to copy-number gains from their multiplicity (bulk VAF). Dioscuri's m/k argument is the per-cell, haplotype-resolved counterpart. |

## 7. Search notes

- Searched for linked-read / read-backed phasing methods in single-cell somatic calling, phasing-based mosaic callers,
  PTA-specific callers and artefact signatures (2024-2025), haplotype-specific CN in single cells, and GitHub
  repositories. No published single-cell method was found that combines read-backed haplotype linkage with a learned
  per-cell artefact model and FDR control (the search summary for 2023-2025 said the same: phasing and artefact models
  appear separately). This is a search result, not proof of absence: re-check before writing the paper (Google
  Scholar "cited by" of LiRA and Conbase).
- Not checked in full text: the Nature pages were mostly previews; numbers above come from abstracts and PMC copies.
