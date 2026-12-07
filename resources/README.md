# Dioscuri resources

`dioscuri_signatures.tsv` - 96-channel SNV signatures for `--signatures` / `--signature-check` (built 2026-12-02).
Channel format `A[C>A]A`; every column sums to 1. Intended location in the PTATO resource bucket:
`resources/hg38/signatures/dioscuri_signatures.tsv` (next to `extra_signatures.tsv`).

| Columns | Source |
|---|---|
| SBS1, SBS5, SBS9, SBS17a, SBS17b, SBS18, SBS30, SBS37, SBS86, SBS87 | COSMIC v3.2, GRCh38 (MutationalPatterns `snv_COSMIC_v3.2_reference_GRCh38.txt`) |
| SBSblood | Machado et al. 2022 (blood signature; from `extra_signatures.tsv`) |
| PTA_schweigkofler, PTA_middelkamp, PTA_luquette, PTAv2, gtPTAv1, gtPTAv2 | PTA artefact signatures (from `extra_signatures.tsv` / the PTATO work) |

`PTA_schweigkofler` (named `PTA_f_proposed` until 2026-12-05; values unchanged): PTA artefact signature proposed by
Schweigkofler (PhD project) from phylogenetic analysis of artefacts in other datasets, independent of the PQD6 test
data. A study describing it, with Schweigkofler as first author, is in preparation (unpublished).

Use: the first name in `--signature-check` is the artefact signature, the rest are the true signatures of the
dataset, e.g. `PTA_schweigkofler,SBS1,SBS5,SBSblood,SBS18` for healthy blood cells, adding SBS17a/b, SBS86, SBS87 (and
SBS9 for memory B cells) where they apply. SBS30 is collinear with the PTA signature (cosine ~0.89): leave it out of
the check.
