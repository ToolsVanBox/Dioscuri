#!/usr/bin/env python3
"""
Tables of the Dioscuri score (DS) for a given linked-read evidence, as a PDF.

    python3 docs/scripts/make_ds_table.py [out.pdf]        (needs matplotlib; imports dioscuri.py for the scoring functions)

Pages 1-3: Dioscuri 1.0.0 (DS), one haplotype block, n ALT and k REF fragments on the mutated haplotype (the other
haplotype's fragments carry no evidence and do not change the score), for three background discordance values
epsilon; artefact model: ALT on half of the haplotype's copies. Page 4: Walker 2.2.0 for the same reads (base quality 37 at both sites, i.e. 74 per read),
in both orientations, to show the asymmetry that Dioscuri (and the corrected Walker 3.0.0) removes.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))     # docs/scripts
DOCS = os.path.dirname(HERE)                          # docs
ROOT = os.path.dirname(DOCS)                          # the repo (dioscuri.py)
sys.path.insert(0, ROOT)
os.environ.setdefault('MPLCONFIGDIR', os.path.join(os.environ.get('TMPDIR', '/tmp'), 'dioscuri_mpl'))

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

import dioscuri  # noqa: E402

LOW, HIGH = 1.0, 10.0              # provisional classes (thresholds.ini [PTATO])
COLOURS = {'contradicted': '#f4a6a6', 'intermediate': '#fde7a9', 'supported': '#b7e1b0', 'na': '#eeeeee'}
N_MAX, K_MAX = 20, 6


def cls(ws):
    if ws < LOW:
        return 'contradicted'
    return 'supported' if ws >= HIGH else 'intermediate'


def fmt(ws):
    if ws >= 1000:
        return '%.0f' % ws
    if ws >= 100:
        return '%.1f' % ws
    if ws >= 0.01:
        return '%.2f' % ws
    return '<0.01'


def table_page(pdf, title, subtitle, value):
    rows = list(range(1, N_MAX + 1))
    cols = list(range(0, K_MAX + 1))
    fig, ax = plt.subplots(figsize=(8.27, 11.69))
    ax.axis('off')
    fig.subplots_adjust(top=0.88, bottom=0.03)
    fig.suptitle(title, fontsize=13, y=0.985)
    fig.text(0.5, 0.955, subtitle, ha='center', va='top', fontsize=8)
    text, colours = [], []
    for n in rows:
        trow, crow = [], []
        for k in cols:
            v = value(n, k)
            if v is None:
                trow.append('-')
                crow.append(COLOURS['na'])
            else:
                trow.append(fmt(v))
                crow.append(COLOURS[cls(v)])
        text.append(trow)
        colours.append(crow)
    tb = ax.table(cellText=text, cellColours=colours, rowLabels=[str(n) for n in rows],
                  colLabels=['k = %d' % k for k in cols], loc='upper center', cellLoc='center',
                  bbox=[0.08, 0.08, 0.9, 0.82])
    tb.auto_set_font_size(False)
    tb.set_fontsize(8.5)
    ax.text(0.0, 0.905, 'n ALT fragments\n(mutated hap.)', transform=ax.transAxes, fontsize=8, va='bottom')
    ax.text(0.53, 0.915, 'k REF fragments on the mutated haplotype (discordant)', transform=ax.transAxes, fontsize=8, ha='center')
    handles = [plt.Rectangle((0, 0), 1, 1, color=COLOURS[c]) for c in ('contradicted', 'intermediate', 'supported')]
    ax.legend(handles, ['contradicted (DS < %g)' % LOW, 'intermediate', 'DS >= %g (fixed threshold; Dioscuri: per-cell FDR)' % HIGH],
              loc='lower center', ncol=3, fontsize=8, frameon=False, bbox_to_anchor=(0.53, 0.02))
    pdf.savefig(fig)
    plt.close(fig)


def main(out):
    with PdfPages(out) as pdf:
        for eps, note in ((0.001, 'the fixed fallback value'), (0.01, 'about the value in the test data'),
                          (0.03, 'a noisy cell')):
            table_page(
                pdf, 'Dioscuri score (DS), epsilon = %g (%s)' % (eps, note),
                'One haplotype block, mutated haplotype: n ALT fragments (concordant), k REF fragments (discordant).\n'
                'Fragments of the other haplotype do not change DS. Artefact model: ALT on half of the copies.\n'
                'DS = -10 log10 P(artefact), equal priors, no admixture; mean over blocks. k > n: other orientation (-).',
                lambda n, k, e=eps: dioscuri.ds_haplotype(n, k, 0, 0, e) if k <= n else None)
        table_page(
            pdf, 'Walker 2.2.0 score (base quality 37), mutated haplotype only',
            'Same evidence as pages 1-3: n ALT and k REF reads on the mutated haplotype, in cis with the gHet ALT\n'
            'allele, no reads from the other haplotype. 2.2.0 also counted every REF read of the other haplotype as\n'
            'support (cis), and summed base qualities as counts (74 per read). 2.2.0 classes: WS >= 1000 / WS < 1.',
            lambda n, k: dioscuri.ws_legacy(74 * n, 74 * k) if k <= n else None)
        # page 4 shows cis only in colour; add a compact cis-vs-trans page
        rows = list(range(1, N_MAX + 1))
        cols = list(range(0, K_MAX + 1))
        fig, ax = plt.subplots(figsize=(8.27, 11.69))
        ax.axis('off')
        fig.subplots_adjust(top=0.88, bottom=0.03)
        fig.suptitle('Walker 2.2.0: the same reads in cis / in trans (base quality 37)', fontsize=13, y=0.985)
        fig.text(0.5, 0.955, 'cell = WS(cis) / WS(trans). The orientation is arbitrary biologically (which gHet allele '
                 'the mutation\nhappens to share a haplotype with), yet one discordant read in ten gives WS ~6 in cis '
                 'and ~1180 in trans. Dioscuri scores both orientations identically.', ha='center', va='top', fontsize=8)
        text = [['%s / %s' % (fmt(dioscuri.ws_legacy(74 * n, 74 * k)), fmt(dioscuri.ws_legacy(74 * k, 74 * n)))
                 if k <= n else '-' for k in cols] for n in rows]
        tb = ax.table(cellText=text, rowLabels=[str(n) for n in rows], colLabels=['k = %d' % k for k in cols],
                      loc='upper center', cellLoc='center', bbox=[0.08, 0.08, 0.9, 0.82])
        tb.auto_set_font_size(False)
        tb.set_fontsize(7.5)
        pdf.savefig(fig)
        plt.close(fig)


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(DOCS, 'method', 'Dioscuri_1.0.0_DS_table.pdf'))
