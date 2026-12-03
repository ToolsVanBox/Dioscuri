#!/usr/bin/env python3
"""
Copy number and LOH in linked-read scoring: why a mutation younger than a copy-number event looks like a PTA
artefact, what the PQD6 blasts show, and how Dioscuri handles it (--cnv-table). One PDF.

    python3 docs/scripts/make_cnv_report.py [--base DIR] [--runs NAME] [--out PDF]

Data pages read the PQD6 8-cell runs as make_8cell_report.py does. Needs matplotlib and numpy.
"""
import argparse
import collections
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))     # docs/scripts
DOCS = os.path.dirname(HERE)
ROOT = os.path.dirname(DOCS)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ.setdefault('MPLCONFIGDIR', os.path.join(os.environ.get('TMPDIR', '/tmp'), 'dioscuri_mpl'))

import numpy as np  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402
import make_8cell_report as r8  # noqa: E402
from make_8cell_report import plt, PdfPages, INK, CLS, title, footer, panel, style, text_block, frac  # noqa: E402

HAP_A, HAP_B = '#257de0', '#f47230'          # the two parental haplotypes (as in the other Dioscuri figures)
MUT = '#000000'

# (title, copies [(haplotype, mutated)], verdict, note)
SCENARIOS = [
    ('Diploid', [('A', True), ('B', False)], 'true',
     'm/k = 1/1. Every fragment of haplotype A carries ALT.'),
    ('Copy-neutral LOH,\nmutation before the LOH', [('A', True), ('A', True)], 'true',
     'm/k = 2/2. Homozygous (VAF ~1); looks like a true mutation.'),
    ('Copy-neutral LOH,\nmutation after the LOH', [('A', True), ('A', False)], 'artefact',
     'm/k = 1/2. Half of the A fragments carry REF: the pattern of a PTA artefact on half of the copies.'),
    ('Gain of A,\nmutation before the gain', [('A', True), ('A', True), ('B', False)], 'true',
     'm/k = 2/2 (VAF ~2/3).'),
    ('Gain of A,\nmutation after the gain', [('A', True), ('A', False), ('B', False)], 'artefact',
     'm/k = 1/2 (VAF ~1/3): artefact-like.'),
    ('Gain of A,\nmutation on B', [('A', False), ('A', False), ('B', True)], 'true',
     'm/k = 1/1 (VAF ~1/3): true, although its VAF is low.'),
    ('Deletion of B', [('A', True)], 'unscored',
     'm/k = 1/1, but no heterozygous gHet is left to link to: usually not scorable.'),
]
VERDICT = {'true': ('Looks true', CLS['supported']), 'artefact': ('Looks like an artefact', CLS['contradicted']),
           'unscored': ('Not scorable', CLS['unscored'])}


def page_concept(pdf):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Copies of the mutated haplotype decide what the linked reads show',
          'Dioscuri links each candidate to germline heterozygous SNPs (gHets) and asks whether the haplotype carrying '
          'the ALT allele carries it on every fragment. A mutation on m of the k copies of its haplotype shows ALT on '
          'm/k of that haplotype\'s fragments; only m = k looks like a true mutation.')
    ax = fig.add_axes([0.03, 0.08, 0.94, 0.74])
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis('off')
    row_h = 100 / len(SCENARIOS)
    for i, (name, copies, verdict, note) in enumerate(SCENARIOS):
        y0 = 100 - (i + 1) * row_h
        yc = y0 + row_h / 2
        ax.text(0, yc, name, fontsize=9, weight='bold', color=INK, va='center', linespacing=1.25)
        n = len(copies)
        for j, (hap, mut) in enumerate(copies):
            yy = yc + (n - 1) * 1.8 - j * 3.6
            ax.add_patch(FancyBboxPatch((22, yy - 1.1), 26, 2.2, boxstyle='round,pad=0,rounding_size=1',
                                        facecolor=HAP_A if hap == 'A' else HAP_B, edgecolor='none', alpha=0.85))
            ax.text(21, yy, hap, fontsize=8, color=INK, ha='right', va='center')
            ax.plot([27], [yy], marker='|', color=INK, ms=9, mew=1.6)            # the gHet
            if mut:
                ax.plot([40], [yy], marker='*', color=MUT, ms=11, mec='white', mew=0.6)
        lab, col = VERDICT[verdict]
        ax.add_patch(FancyBboxPatch((52, yc - 2.3), 17, 4.6, boxstyle='round,pad=0,rounding_size=1.2', facecolor=col,
                                    edgecolor='none'))
        ax.text(60.5, yc, lab, fontsize=9, color=INK, ha='center', va='center', weight='bold')
        ax.text(71, yc, note, fontsize=8.6, color=INK, va='center', wrap=True)
        if i:
            ax.plot([0, 100], [y0 + row_h, y0 + row_h], color='#e3e3e3', lw=0.8)
    ax.text(22, 101, 'Copies in the cell  ( | gHet,  * mutation)', fontsize=8.5, color=INK)
    footer(fig, 'The same logic holds for higher copy numbers (m/k = 1/3, 2/3, ...). In altered regions Dioscuri therefore '
                'contradicts the mutations that are younger than the copy-number event: information about timing, not '
                'a true / false call.', 1)
    pdf.savefig(fig)
    plt.close(fig)


def page_data(pdf, d):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'PQD6 blasts: the prediction holds',
          'All four chemo-relapse blasts pooled, run D (regions not excluded). Shared = in >= 2 blasts (clonal, mostly '
          'older than the late events); private = one blast (younger, plus PTA artefacts). Regions from the chromosome '
          'plots (cnv_PQD6_blasts.tsv).')
    order = ('normal', 'cnLOH', 'gain', 'deletion')
    labels = {'normal': 'CN 2', 'cnLOH': 'Copy-neutral\nLOH', 'gain': 'Gain\n(CN 3)', 'deletion': 'Deletion\n(CN 1)'}
    data = {}
    for reg in order:
        for g in ('shared', 'private'):
            rows = [r for c in d['blasts'] for r in d['D'][c] if r['region'] == reg and r['group'] == g
                    and r['DS'] is not None]
            refs = sum(r['mut_hap_ref'] for r in rows)
            alts = sum(r['mut_hap_alt'] for r in rows)
            data[(reg, g)] = (len(rows), refs / (refs + alts) if refs + alts else float('nan'),
                              frac(rows, lambda r: r['class'] == 'contradicted'))
    for k, (idx, ylab, letter, ttl, ymax) in enumerate([(1, 'REF share on the mutated haplotype', 'A',
                                                         'Discordant fragments', 0.8),
                                                        (2, 'Share contradicted', 'B', 'Contradicted candidates', 1.1)]):
        ax = fig.add_axes([0.07 + k * 0.33, 0.3, 0.27, 0.5])
        for j, (g, col) in enumerate((('shared', '#2171b5'), ('private', '#bdbdbd'))):
            xs = np.arange(len(order)) + (j - 0.5) * 0.38
            vals = [data[(reg, g)][idx] for reg in order]
            ax.bar(xs, vals, 0.36, color=col, edgecolor='white', lw=0.8, label=g.capitalize())
            for x, reg in zip(xs, order):
                ax.text(x, -0.012 * ymax, '%d' % data[(reg, g)][0], ha='center', fontsize=6.8, color=INK, va='top')
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels([labels[r] for r in order], fontsize=8)
        ax.tick_params(axis='x', pad=12)
        ax.set_ylim(0, ymax)
        ax.set_ylabel(ylab)
        if k == 0:
            ax.axhline(0.5, color=INK, lw=0.9, ls='--')
            ax.text(-0.45, 0.515, 'Artefact on half of the copies (m/k = 1/2)', fontsize=7.5, color=INK)
            ax.legend(frameon=False, fontsize=8.5, loc='upper right')
        style(ax)
        panel(ax, letter, ttl)
    g_sh, g_pr, n_pr = data[('gain', 'shared')], data[('gain', 'private')], data[('normal', 'private')]
    l_sh = data[('cnLOH', 'shared')]
    text_block(fig, 0.73, 0.8, [
        '# Reading',
        '- Copy-neutral LOH: shared mutations have a REF share of %.2f and %.0f%% are contradicted - most clonal '
        'mutations in these regions arose after the LOH (m/k = 1/2).' % (l_sh[1], 100 * l_sh[2]),
        '- Gain: shared mutations look true (%.0f%% contradicted; mostly before the gain), private ones are contradicted '
        '%.0f%% against %.0f%% in CN 2 - the excess are mutations after the gain.' % (100 * g_sh[2], 100 * g_pr[2],
                                                                                    100 * n_pr[2]),
        '- Deletion: few scorable candidates (no heterozygous gHets left), as expected.',
        '',
        '# Consequence',
        '- Without copy-number information these regions bias the cell\'s artefact model (more apparent artefacts) and '
        'mislabel younger true mutations. The 8-cell report (page 4) shows the effect of the CNV table on the fit.'],
        width=46, size=8.8, gap=0.008)
    footer(fig, 'Numbers under the bars: scored SNVs. Shared/private as in the 8-cell report.', 2)
    pdf.savefig(fig)
    plt.close(fig)


def page_handling(pdf):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Handling copy number in Dioscuri, and what comes next')
    text_block(fig, 0.04, 0.88, [
        '# Now (Dioscuri 1.0.0)',
        '- --cnv-table: per-cell regions (sample, chrom, start, end, copy_number, loh). Candidates inside are left out of '
        'the artefact-model fit and of the FDR threshold, are still classed, and are flagged (VCF DSR, TXT cnv).',
        '- Without a table Dioscuri assumes two copies everywhere; altered regions then add apparent artefacts to the fit.',
        '',
        '# Where the table comes from (PTATO 2)',
        '- The CNV branch (COBALT read depth + BAF) runs on the BAMs in parallel with SMuRF; it writes the per-cell table '
        'that Dioscuri reads. BAF is needed: copy-neutral LOH, the most harmful event here, is invisible to depth.',
        '- Noisy cells: CNV/BAF calls in low-quality cells can be unreliable. The two kinds of error are not equal for '
        'Dioscuri - a false region costs little (its candidates are only left out of the fit and flagged), a missed '
        'copy-neutral LOH or gain mislabels the younger true mutations and biases the fit. So the table can be '
        'inclusive; options to keep it sound: a confidence column (segment length, depth and BAF agreeing) with a '
        'minimum used by Dioscuri; events shared by several cells of a clone given priority; cells whose CNV profile '
        'fails QC run without a table and are flagged.',
        '',
        '# Next (method)',
        '- A check inside Dioscuri: candidates and gHets in a region already tell where the two-haplotype model fails '
        '(blocks of artefact-like candidates, gHets with one allele in the cell). In PQD6, chr17 below the table\'s '
        'boundary shows it. This can confirm or extend the table without a second CNV caller.',
        '- Timing: in a region with a known event, the share of contradicted (m < k) among the scored mutations '
        'estimates how many mutations are younger than the event - single-cell event timing, as done for bulk '
        'genomes from VAFs.',
        '- Model m/k explicitly: with the copy number known, score a candidate against "true on m of k copies" instead '
        'of "artefact", turning these regions from flagged into scored.',
        '',
        '# Novelty (to be checked against the literature)',
        '- As far as we know, linked-read scoring for single-cell data (e.g. LiRA) treats every region as two haplotypes '
        'with one copy each. Treating copy number and LOH explicitly in the linked-read test - and using it for timing - '
        'may be new; a literature check (incl. SCAN2) is part of the paper preparation.',
    ], width=160, size=9.2, gap=0.008)
    footer(fig, 'See also docs/results/Dioscuri_1.0.0_PQD6_8cell_report.pdf (page 4) and OPEN_ITEMS.md.', 3)
    pdf.savefig(fig)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('--base', default=r8.DEFAULT_BASE)
    ap.add_argument('--runs', default='dioscuri_runs_20261201')
    ap.add_argument('--out', default=os.path.join(DOCS, 'method', 'Dioscuri_1.0.0_copy_number_LOH.pdf'))
    a = ap.parse_args()
    d = r8.load(a.base, a.runs)
    with PdfPages(a.out) as pdf:
        page_concept(pdf)
        page_data(pdf, d)
        page_handling(pdf)
    print(a.out)


if __name__ == '__main__':
    main()
