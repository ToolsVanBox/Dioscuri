# Dioscuri documentation

| Where | What |
|---|---|
| [CHANGES.md](CHANGES.md), `Dioscuri_changes.pdf` | **Change tracking**: bugs in Walker 2.2.0, model flaws, method changes, with their status in the corrected Walker 3.0.0 and in Dioscuri. Updated with every change. |
| [VCF_FIELDS.md](VCF_FIELDS.md), `method/Dioscuri_1.1.0_VCF_fields.pdf` | **Output fields**: DS, DSP, DSC, DSR, DSN, DSB, DSF, DSD, DSPS, DSCS, DSPX, DSCX; TXT-only score columns; `##dioscuri*` header lines; worked examples. |
| [DIOSCURI_1.0.0_REPORT.md](DIOSCURI_1.0.0_REPORT.md) | Development report: the evidence behind each method decision. |
| [FUTURE_METHOD_AND_PAPER.md](FUTURE_METHOD_AND_PAPER.md) | Plans: next method steps and the paper. |
| `method/` | Method PDFs: `Dioscuri_1.0.0_how_it_works.pdf` (the steps, read-level pictures, DS scale), `Dioscuri_1.0.0_DS_table.pdf` (DS for given read counts), `Dioscuri_1.1.0_VCF_fields.pdf`, `Dioscuri_1.0.0_noise_model.pdf`, `Dioscuri_1.1.0_artefact_model.pdf`. |
| `results/` | Test results: `Dioscuri_1.0.0_PQD6_12cell_report.pdf` (final test set: 4 healthy B cells, 4 chemo-relapse and 4 CAR-T-relapse blasts; truth set at two depths of the tree, copy-number regions, old PTATO calls, signatures, burden) and the earlier `Dioscuri_1.0.0_PQD6_8cell_report.pdf` (incl. the BA89 admixture analysis). |
| `method/` (more) | `Dioscuri_1.0.0_genomic_distribution.pdf` (per chromosome, along the arms, stratification regions), `Dioscuri_1.0.0_copy_number_LOH.pdf` (copy number / LOH and linked reads). |
| `literature/` | [README.md](literature/README.md): linked-read / read-phasing papers and resources (single-cell callers, mosaic callers, PTA, phasing tools, copy number and timing); [NOVELTY.md](literature/NOVELTY.md): what is new in Dioscuri against them, and its limits. |
| `walker_2.2.0/` | The issues found in Walker 2.2.0: `Walker_2.2.0_concordance_issue.pdf` (the other haplotype's reads counted as support), `Walker_2.2.0_coverage_imbalance.pdf` (effect on real data). |
| `logo/` | Final logo (light, dark, mark only; PDF / SVG / PNG); `drafts/` the design drafts; `fonts/` JetBrainsMono Nerd Font (OFL licence). |
| `scripts/` | The code that generates every document above (needs matplotlib; some need numpy / scipy and the side-by-side test data). |

## Regenerating

From the repository root:

| Script | Writes |
|---|---|
| `python3 docs/scripts/make_changes_report.py` | `CHANGES.md`, `Dioscuri_changes.pdf` |
| `python3 docs/scripts/make_vcf_fields_table.py` | `VCF_FIELDS.md`, `method/Dioscuri_1.1.0_VCF_fields.pdf` (stops if the FORMAT fields in `dioscuri.py` changed) |
| `python3 docs/scripts/make_dioscuri_diagrams.py` | `method/Dioscuri_1.0.0_how_it_works.pdf`, `walker_2.2.0/Walker_2.2.0_concordance_issue.pdf` |
| `python3 docs/scripts/make_ds_table.py` | `method/Dioscuri_1.0.0_DS_table.pdf` |
| `python3 docs/scripts/make_noise_model_report.py [--run DIR]` | `method/Dioscuri_1.0.0_noise_model.pdf` (data: `~/PTATO/walker_side_by_side`) |
| `python3 docs/scripts/make_artefact_model_report.py [--run DIR]` | `method/Dioscuri_1.1.0_artefact_model.pdf` (data as above) |
| `python3 docs/scripts/make_walker_2x_impact.py [--runs DIR]` | `walker_2.2.0/Walker_2.2.0_coverage_imbalance.pdf` (data as above) |
| `python3 docs/scripts/make_12cell_report.py [--runs NAME]` | `results/Dioscuri_1.0.0_PQD6_12cell_report.pdf` (data: `~/PTATO/walker_side_by_side/analysis`, run `dioscuri_runs_20261203_bab3`) |
| `python3 docs/scripts/make_8cell_report.py [--runs NAME]` | `results/Dioscuri_1.0.0_PQD6_8cell_report.pdf` (data: `~/PTATO/walker_side_by_side/analysis`) |
| `python3 docs/scripts/make_genomic_distribution_report.py` | `method/Dioscuri_1.0.0_genomic_distribution.pdf` (data as the 8-cell report + `~/PTATO/resources/stratifications_ASAP`) |
| `python3 docs/scripts/make_cnv_report.py` | `method/Dioscuri_1.0.0_copy_number_LOH.pdf` |
| `python3 docs/scripts/make_dioscuri_logo.py [--final]` | `logo/drafts/Dioscuri_logo_drafts.pdf`; with `--final` also the files in `logo/` |

Every number in the figures is computed by the scripts (most import `dioscuri.py`), not typed in.
