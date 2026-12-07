#!/usr/bin/env python3
"""
Change tracking for Dioscuri: the bugs found in Walker 2.2.0, its model flaws and the method changes, with their status
in the corrected Walker 3.0.0 and in Dioscuri. One source (the tables below) -> docs/CHANGES.md and
docs/Dioscuri_changes.pdf. Update the tables when something changes and re-run:

    python3 docs/scripts/make_changes_report.py
"""
import datetime
import os
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))     # docs/scripts
DOCS = os.path.dirname(HERE)                          # docs
ROOT = os.path.dirname(DOCS)                          # the repo (dioscuri.py)
os.environ.setdefault('MPLCONFIGDIR', os.path.join(os.environ.get('TMPDIR', '/tmp'), 'dioscuri_mpl'))

UPDATED = '2026-12-07'
DIOSCURI = 'Dioscuri 1.1.0'
WALKER3 = 'Walker 3.0.0 (corrected)'
DONE, PLANNED, NA = 'fixed', 'planned', '-'

# (number, bug, effect / evidence, Walker 3.0.0 corrected, Dioscuri)
BUGS = [
    ('1', 'Likelihood underflow',
     'Many consistent trans reads: all three likelihoods 0, WS 0 ("contradicted"); ~100 clean reads gave 0 instead of '
     '~18,900', DONE, DONE),
    ('2', 'Bin boundaries (1- and 0-based coordinates mixed)',
     'SNVs at position k x 10^7 + 1 missing from the output; multi-base REF alleles across a boundary written twice',
     DONE, DONE),
    ('3', 'Indel classification (chained comparisons that never match)',
     'Reads with the gHet ALT allele but without the indel counted as "other", not discordant: indel support inflated '
     '(91 of 99 indel gHets in PQD6GTDBBAE9)', DONE, DONE),
    ('4', 'File handles shared across worker processes', 'Possible errors and run-to-run differences', DONE, DONE),
    ('5', 'Variant at read position 0 skipped; possible hang of the process loop', 'Lost reads', DONE, DONE),
    ('6', 'Reads counted twice (gHets fetched for the read and the mate span, no de-duplication)',
     'Overlapping mates double-counted with htslib overlap qualities (80/0); 154 of 220 differing SNV gHets in '
     'PQD6GTDBBAE9', DONE, DONE),
    ('7', 'Mates never used (every observation from the mate skipped)',
     'Linkage limited to one read (~150 bp); confirmed unintended by the author', DONE, DONE),
    ('8', 'Input BAM without base-quality recalibration (input mismatch)',
     'Raw base qualities fed the score directly (bases used as counts)', 'harmless (BQ only a filter)',
     'harmless (BQ only a filter)'),
]

# (flaw, effect / evidence, Walker 3.0.0 corrected, Dioscuri)
FLAWS = [
    ('Other haplotype counted as support (cis/trans over both haplotypes)',
     'Score follows depth and allelic imbalance: Spearman 0.80-0.99 with the other haplotype\'s REF at fixed '
     'evidence, all 8 test cells; 33-77 artefact-like "true" calls per cell', 'fixed: only the mutated haplotype',
     'fixed: only the mutated haplotype'),
    ('Base qualities used as read counts', 'One read moved WS from 0 to 569 (cis 4 / trans 10 vs 3 / 11)',
     'fixed: fragment counts', 'fixed: fragment counts'),
    ('Asymmetric error rates (0.1% cis, 10% trans)', '9 + 1 discordant: WS 6 in cis, 1183 in trans',
     'fixed: symmetric', 'fixed: symmetric'),
    ('Uninformative gHets in the mean (4.8 each)', 'Score diluted / inflated by gHets without evidence',
     'fixed: informative gHets only', 'fixed: pooled per haplotype block'),
    ('MAPQ 0, secondary, supplementary, improper reads used', 'False links through mismapped reads',
     'fixed: MAPQ/BQ 20, proper pairs', 'fixed: MAPQ/BQ 20, proper pairs'),
    ('gHets het in the cell, not the normal', 'At 10-15x many true hets look hom in the cell and are lost',
     'option (--ghet-sample)', 'normal by default'),
    ('Fixed WS thresholds in PTATO (1000 / 1)', 'Not portable between cells', 'supported >= 10, contradicted < 1',
     'per-cell classes (expected FDR)'),
]

# (Walker 2.2.0, Dioscuri, status)
METHODS = [
    ('Counts both haplotypes (the conceptual flaw)', 'Only the haplotype carrying the variant is evidence', 'done'),
    ('One read at a time', 'Read pairs, pooled per haplotype block, joined by SHAPEIT', 'done'),
    ('Fixed error rates', 'Noise model per cell (clean / noisy loci, by depth and distance) plus gHet QC', 'done'),
    ('Artefacts on half the copies, equal priors',
     'phi distribution (0.1-0.8) and artefact prior learned per cell: P_artefact', 'done'),
    ('No account of the mutation type', 'Separate artefact priors for C>T at CpG, other C>T and other SNVs (1.1.0)',
     'done'),
    ('No check for mixed cells', 'Admixture: per-cell purity in the model, QC warning at >= 3%', 'done'),
    ('Fixed WS thresholds', 'Classes per cell: supported = expected FDR <= 0.1 (VCF DSC)', 'done'),
    ('No copy-number awareness', 'Optional per-cell copy-number / LOH table (--cnv-table)', 'done'),
    ('No burden estimate', 'LiRA-style burden with a posterior-weighted estimate', 'done'),
    ('No QC', 'QC report incl. signature check with the signature floor', 'done'),
    ('-', 'Validation on the 8-cell test with Dioscuri 1.0.0 (blast truth set)', 'pending re-run'),
    ('-', 'PTATO_v2 module switched from Walker to Dioscuri', 'done'),
]


def markdown():
    out = ['# Changes from Walker 2.2.0', '',
           'Maintained with `docs/scripts/make_changes_report.py` (also writes `docs/Dioscuri_changes.pdf`). Updated %s.' % UPDATED,
           '', '%s = the corrected Walker 2.x (bug fixes and the haplotype-specific test only, same outputs); '
           '%s = the new method.' % (WALKER3, DIOSCURI), '',
           '## A. Bugs in Walker 2.2.0', '',
           '| # | Bug | Effect / evidence | %s | %s |' % (WALKER3, DIOSCURI), '|---|---|---|---|---|']
    out += ['| %s | %s | %s | %s | %s |' % r for r in BUGS]
    out += ['', '## B. Model flaws in Walker 2.2.0 (not bugs)', '',
            '| Flaw | Effect / evidence | %s | %s |' % (WALKER3, DIOSCURI), '|---|---|---|---|']
    out += ['| %s | %s | %s | %s |' % r for r in FLAWS]
    out += ['', '## C. Method: Walker 2.2.0 vs %s' % DIOSCURI, '', '| Walker 2.2.0 | %s | Status |' % DIOSCURI,
            '|---|---|---|']
    out += ['| %s | %s | %s |' % r for r in METHODS]
    return '\n'.join(out) + '\n'


def pdf(path):
    import matplotlib
    matplotlib.use('Agg')
    matplotlib.rcParams['pdf.fonttype'] = 42
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    ink, ink2, line = '#000000', '#000000', '#d9d9d9'
    col = {'fixed': '#2e8b57', 'done': '#2e8b57', 'planned': '#e0a100', 'pending re-run': '#e0a100',
           'after the re-run': '#e0a100'}

    def table(fig, top, title, header, rows, widths, wraps, status_cols=()):
        fig.text(0.04, top, title, fontsize=13, weight='bold', color=ink, va='top')
        y = top - 0.045
        x = 0.04
        xs = []
        for w in widths:
            xs.append(x)
            x += w
        for xx, h in zip(xs, header):
            fig.text(xx, y, h, fontsize=8.5, weight='bold', color=ink2, va='top')
        y -= 0.03
        for r in rows:
            cells = [textwrap.fill(str(v), w) for v, w in zip(r, wraps)]
            n = max(c.count('\n') + 1 for c in cells)
            fig.lines.append(plt.Line2D([0.04, 0.96], [y + 0.008, y + 0.008], color=line, lw=0.6,
                                        transform=fig.transFigure))
            for j, (xx, c) in enumerate(zip(xs, cells)):
                colour = col.get(r[j].split(':')[0], ink) if j in status_cols else ink
                fig.text(xx, y, c, fontsize=8, color=colour, va='top', linespacing=1.3,
                         weight='bold' if j in status_cols and colour != ink else 'normal')
            y -= 0.0165 * n + 0.012
        return y

    with PdfPages(path) as pp:
        fig = plt.figure(figsize=(11.69, 8.27))
        fig.text(0.04, 0.96, 'Dioscuri - changes from Walker 2.2.0', fontsize=17, weight='bold', color=ink, va='top')
        fig.text(0.04, 0.925, 'Updated %s. %s: bug fixes and the haplotype-specific test only (same outputs as 2.2.0); '
                              '%s: the new method.' % (UPDATED, WALKER3, DIOSCURI), fontsize=9.5, color=ink2, va='top')
        table(fig, 0.88, 'A. Bugs in Walker 2.2.0', ['#', 'Bug', 'Effect / evidence', WALKER3, DIOSCURI], BUGS,
              [0.03, 0.26, 0.36, 0.165, 0.15], [3, 46, 66, 24, 24], status_cols=(3, 4))
        fig.text(0.04, 0.02, 'Source: docs/scripts/make_changes_report.py (also docs/CHANGES.md).', fontsize=7.5, color=ink2)
        pp.savefig(fig)
        plt.close(fig)
        fig = plt.figure(figsize=(11.69, 8.27))
        y = table(fig, 0.96, 'B. Model flaws in Walker 2.2.0 (not bugs)', ['Flaw', 'Effect / evidence', WALKER3, DIOSCURI],
                  FLAWS, [0.25, 0.35, 0.18, 0.17], [44, 64, 30, 28], status_cols=(2, 3))
        table(fig, y - 0.03, 'C. Method: Walker 2.2.0 vs %s' % DIOSCURI, ['Walker 2.2.0', DIOSCURI, 'Status'], METHODS,
              [0.3, 0.5, 0.12], [55, 95, 20], status_cols=(2,))
        fig.text(0.04, 0.02, 'Status: green = done / fixed; amber = pending.', fontsize=7.5, color=ink2)
        pp.savefig(fig)
        plt.close(fig)


def main():
    with open(os.path.join(DOCS, 'CHANGES.md'), 'w') as f:
        f.write(markdown())
    pdf(os.path.join(DOCS, 'Dioscuri_changes.pdf'))
    print('written: docs/CHANGES.md, docs/Dioscuri_changes.pdf (%s)' % datetime.date.today())


if __name__ == '__main__':
    main()
