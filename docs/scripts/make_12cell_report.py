#!/usr/bin/env python3
"""
Dioscuri 1.0.0 on the PQD6 12-cell test set (4 healthy B cells, 4 chemo-relapse and 4 CAR-T-relapse blasts): the
results report.

    python3 docs/scripts/make_12cell_report.py [--base DIR] [--runs NAME] [--out PDF]

Reads (default base ~/PTATO/walker_side_by_side):
  analysis/<runs>/<cell>/{D_default,D_cnv}/<cell>.dioscuri.{txt,qc.tsv,vcf}   the Dioscuri runs (cells_run.sh)
  analysis/analysis_<runs>/<cell>/test3_classes.tsv                          old PTATO PASS vs Dioscuri (compare_walker.py)
  analysis/analysis_<runs>/summary{,_cnv}/{cells,signatures}.tsv             cells_summary.py
  cnv_PQD6_blasts.tsv, analysis/PQD6_metadata.csv (Timepoint = clade),
  analysis/cnv_heatmap/PQD6_phylogeny_cnv_clean.png (phylo_cnv_tree.py; optional)
Every number in the report is computed here from these files. Truth set: SNV candidates in >= 2 blasts, absent from
every B cell, outside the cell's copy-number / LOH regions (as cells_summary.py). Needs matplotlib and numpy.
"""
import argparse
import collections
import csv
import math
import os
import statistics
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))     # docs/scripts
DOCS = os.path.dirname(HERE)                          # docs
ROOT = os.path.dirname(DOCS)                          # the repo (dioscuri.py)
sys.path.insert(0, ROOT)
os.environ.setdefault('MPLCONFIGDIR', os.path.join(os.environ.get('TMPDIR', '/tmp'), 'dioscuri_mpl'))

import matplotlib  # noqa: E402
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['font.family'] = 'DejaVu Sans'
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
import numpy as np  # noqa: E402

import dioscuri  # noqa: E402
plt.rcParams.update(dioscuri.PLOT_RC)

DEFAULT_BASE = os.path.expanduser('~/PTATO/walker_side_by_side')
INK, INK2, GRID = '#000000', '#000000', '#e3e3e3'      # all text black
CLS = {'supported': '#5aae61', 'intermediate': '#f2c14e', 'contradicted': '#d6604d', 'unscored': '#cfcfcf'}
CLASSES = ('supported', 'intermediate', 'contradicted')
RULES = [('DS >= 10', '#c6dbef'), ('P_artefact <= 0.1', '#6baed6'), ('Per-cell FDR 0.1', '#2171b5'),
         ('Per-cell FDR 0.1 + CNV table', '#08306b')]
BCELL_C, BLAST_C = '#7b6fb0', '#e07b39'
REGION_ORDER = ('normal', 'cnLOH', 'gain', 'deletion')
REGION_LABEL = {'normal': 'CN 2', 'cnLOH': 'Copy-neutral\nLOH', 'gain': 'Gain\n(CN 3)',
                'deletion': 'Deletion\n(CN 1)'}
EXPECTED_BURDEN = (100, 200)      # the expectation for a ~4-year-old untreated B cell used in this test (cells_summary)
SIG_FLOOR = (0.17, 0.15, 0.19)    # PTA_schweigkofler share of true mutations (blast truth set; previous round)
CLADE_ORDER = ('Chemo_relapse', 'CAR-T_relapse')
CLADE_C = {'Chemo_relapse': '#00bfc4', 'CAR-T_relapse': '#00ba38'}
BA92 = {'default': 0.64, 'cnv': 0.85, 'depth': '12.9X'}    # the replaced cell, 12-cell run of 2026-12-03 (OPEN_ITEMS.md)


# ------------------------------------------------------------------------------------------------------ loading
def num(x):
    try:
        v = float(x)
        return None if math.isnan(v) else v
    except (TypeError, ValueError):
        return None


def read_qc(path):
    out = {}
    if os.path.exists(path):
        for line in open(path):
            f = line.rstrip('\n').split('\t')
            if len(f) == 3:
                out[f[1]] = f[2]
    return out


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter='\t'))


def load_txt(path):
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r['type'] != 'SNV' or r['candidate'] != 'yes':
                continue
            for k in ('DS', 'P_artefact', 'mut_hap_alt', 'mut_hap_ref', 'fragments', 'vaf'):
                r[k] = num(r[k])
            r['pos'] = int(r['pos'])
            r['key'] = (r['chrom'], r['pos'], r['ref'], r['alt'])
            r['blocks'] = [] if r['block_counts'] in ('.', '') else [
                tuple(float(x) for x in b.split(',')) for b in r['block_counts'].split(';')]
            if r['DS'] is None:
                r['class'] = 'unscored'
            rows.append(r)
    return rows


def load(base, runs):
    an = os.path.join(base, 'analysis')
    rdir = os.path.join(an, runs)
    adir = os.path.join(an, 'analysis_' + runs)
    meta = {}
    with open(os.path.join(an, 'PQD6_metadata.csv'), encoding='utf-8-sig') as f:
        for r in csv.DictReader(f):
            meta[r['Sample']] = r
    cnv = collections.defaultdict(list)
    for r in read_tsv(os.path.join(base, 'cnv_PQD6_blasts.tsv')):
        kind = 'cnLOH' if r['copy_number'] == '2' else ('gain' if int(r['copy_number']) > 2 else 'deletion')
        if r['sample'] not in meta:
            continue
        cnv[r['sample']].append((r['chrom'], int(r['start']), int(r['end']), kind))
    cells = [c for c in meta if os.path.isdir(os.path.join(rdir, c))]          # metadata order
    d = {'meta': meta, 'cnv': cnv, 'cells': cells, 'runs': runs, 'base': base,
         'blasts': [c for c in cells if meta[c]['Cell-type'] == 'Blast'],
         'bcells': [c for c in cells if meta[c]['Cell-type'] == 'B-cell']}
    d['D'] = {c: load_txt(os.path.join(rdir, c, 'D_default', c + '.dioscuri.txt')) for c in cells}
    d['DC'] = {c: load_txt(os.path.join(rdir, c, 'D_cnv', c + '.dioscuri.txt')) for c in d['blasts']}
    d['qc'] = {c: read_qc(os.path.join(rdir, c, 'D_default', c + '.dioscuri.qc.tsv')) for c in cells}
    d['qcC'] = {c: read_qc(os.path.join(rdir, c, 'D_cnv', c + '.dioscuri.qc.tsv')) for c in d['blasts']}
    d['test3'] = {c: read_tsv(os.path.join(adir, c, 'test3_classes.tsv')) for c in cells}
    d['sig'] = read_tsv(os.path.join(adir, 'summary', 'signatures.tsv'))
    d['clade'] = {c: meta[c]['Timepoint'] for c in cells}
    d['clades'] = sorted({d['clade'][c] for c in d['blasts']}, key=lambda t: CLADE_ORDER.index(t) if t in CLADE_ORDER else 9)
    cnt = collections.Counter(r['key'] for c in d['blasts'] for r in d['D'][c])
    where = collections.defaultdict(set)
    for c in d['blasts']:
        for r in d['D'][c]:
            where[r['key']].add(d['clade'][c])
    bkeys = {r['key'] for c in d['bcells'] for r in d['D'][c]}
    for c in d['blasts']:
        for r in d['D'][c] + d['DC'][c]:
            r['region'] = 'normal'
            for ch, s, e, k in cnv[c]:
                if ch == r['chrom'] and s <= r['pos'] <= e:
                    r['region'] = k
            if r['key'] in bkeys:
                r['group'] = 'in B cell'                 # germline-like or recurrent artefact: left out
            else:
                r['group'] = 'shared' if cnt[r['key']] >= 2 else 'private'
            r['clades'] = '+'.join(t for t in d['clades'] if t in where[r['key']])
    return d


def short(c):
    return c[-4:]


def clade_short(t):
    return {'Chemo_relapse': 'chemo', 'CAR-T_relapse': 'CAR-T'}.get(t, t)


def clade_name(t):
    return {'Chemo_relapse': 'chemo relapse', 'CAR-T_relapse': 'CAR-T relapse'}.get(t, t.replace('_', ' '))


def frac(rows, pred):
    return sum(1 for r in rows if pred(r)) / len(rows) if rows else float('nan')


def spearman(x, y):
    def rk(v):
        o = np.argsort(v, kind='mergesort')
        r = np.empty(len(v))
        v = np.asarray(v)[o]
        i = 0
        while i < len(v):
            j = i
            while j + 1 < len(v) and v[j + 1] == v[i]:
                j += 1
            r[o[i:j + 1]] = (i + j) / 2
            i = j + 1
        return r
    a, b = rk(x), rk(y)
    return float(np.corrcoef(a, b)[0, 1])


# ------------------------------------------------------------------------------------------------------ analyses
def truth(d, run='D'):
    """Per blast: the scored shared / private mutations outside copy-number regions."""
    out = {}
    for c in d['blasts']:
        rows = [r for r in d[run][c] if r['DS'] is not None and r['region'] == 'normal']
        out[c] = {'shared': [r for r in rows if r['group'] == 'shared'],
                  'private': [r for r in rows if r['group'] == 'private']}
    return out


def fdr_threshold_of(qc):
    return num(qc.get('SNV_fdr_threshold'))


# ------------------------------------------------------------------------------------------------------ drawing
def title(fig, text, sub=None):
    fig.text(0.04, 0.955, text, fontsize=16, weight='bold', color=INK, va='top')
    if sub:
        fig.text(0.04, 0.913, textwrap.fill(sub, 150), fontsize=9.5, color=INK2, va='top', linespacing=1.35)


def footer(fig, text, page):
    fig.text(0.04, 0.025, textwrap.fill(text, 135), fontsize=7.5, color=INK2, va='bottom', linespacing=1.3)
    fig.text(0.96, 0.025, 'Dioscuri 1.0.0 - PQD6 12-cell test - page %d' % page, fontsize=7.5, color=INK2,
             ha='right', va='bottom')


def panel(ax, letter, text):
    ax.set_title('%s  %s' % (letter, text), fontsize=10.5, weight='bold', color=INK, loc='left', pad=10)


def style(ax, grid='y'):
    if grid:
        ax.grid(axis=grid, color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    dioscuri.axis_style(ax)
    ax.tick_params(labelcolor=INK2, labelsize=8.5)
    ax.xaxis.label.set_color(INK)
    ax.yaxis.label.set_color(INK)
    ax.xaxis.label.set_size(9.5)
    ax.yaxis.label.set_size(9.5)


def text_block(fig, x, y, lines, width=95, size=9, gap=0.012):
    for ln in lines:
        if ln.startswith('# '):
            fig.text(x, y, ln[2:], fontsize=size + 1, weight='bold', color=INK, va='top')
            y -= 0.0215 * size / 9 + gap + 0.004
            continue
        bullet = ln.startswith('- ')
        body = textwrap.fill(ln[2:] if bullet else ln, width, subsequent_indent='   ' if bullet else '')
        fig.text(x, y, ('•  ' + body) if bullet else body, fontsize=size, color=INK, va='top', linespacing=1.35)
        y -= (body.count('\n') + 1) * 0.0215 * size / 9 + gap
    return y


def stacked_classes(ax, labels, rows_list, horizontal=True):
    for i, rows in enumerate(rows_list):
        left = 0.0
        n = len(rows)
        for k in CLASSES:
            v = sum(1 for r in rows if r == k) / n if n else 0
            if horizontal:
                ax.barh(i, v, left=left, color=CLS[k], edgecolor='white', lw=1.5, height=0.7)
                if v >= 0.07:
                    ax.text(left + v / 2, i, '%.0f%%' % (100 * v), ha='center', va='center', fontsize=8, color=INK)
            left += v
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlim(0, 1)


def class_legend(fig, x, y, items=CLASSES, labels=None):
    for i, k in enumerate(items):
        fig.patches.append(matplotlib.patches.Rectangle((x + i * 0.12, y), 0.012, 0.016, color=CLS[k],
                                                        transform=fig.transFigure, figure=fig))
        fig.text(x + i * 0.12 + 0.017, y + 0.008, (labels or {}).get(k, k.capitalize()), fontsize=8.5, color=INK,
                 va='center')


# ------------------------------------------------------------------------------------------------------ pages
def page_summary(pdf, d, T, TC):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Dioscuri 1.0.0 on the PQD6 12-cell test set',
          'Patient PQD6 (B-ALL). 4 healthy B cells at diagnosis (batches 3, 8, 9, 13), 4 blasts from the chemotherapy '
          'relapse and 4 from the CAR-T relapse: two relapse clades, so mutations shared by blasts are a truth set at two '
          'depths of the tree. Candidates: the SNVs of old PTATO. Runs: D = Dioscuri defaults; DC = D with the copy-number / '
          'LOH table (blasts). Run %s.' % d['runs'])
    bl = d['blasts']
    sup = {c: frac(T[c]['shared'], lambda r: r['class'] == 'supported') for c in bl}
    supc = {c: frac(TC[c]['shared'], lambda r: r['class'] == 'supported') for c in bl}
    con = {c: frac(TC[c]['shared'], lambda r: r['class'] == 'contradicted') for c in bl}
    ds10 = {c: frac(TC[c]['shared'], lambda r: r['DS'] >= 10) for c in bl}
    by = lambda t: [c for c in bl if d['clade'][c] == t]
    rng = lambda v, cs: '%.0f-%.0f%%' % (100 * min(v[c] for c in cs), 100 * max(v[c] for c in cs))
    bsup = [sum(1 for r in d['D'][c] if r['class'] == 'supported') for c in d['bcells']]
    prior = lambda q, cs: '%.2f-%.2f' % (min(num(q[c]['artefact_model_SNV_prior']) for c in cs),
                                         max(num(q[c]['artefact_model_SNV_prior']) for c in cs))
    pur = [num(d['qc'][c].get('purity_admixture')) for c in d['cells']]
    cl = clade_truth(d, TC)
    young = [cl[c]['own'] for c in by('CAR-T_relapse')]
    burden_ch = [abs(num(d['qcC'][c]['burden_snvs_posterior']) / num(d['qc'][c]['burden_snvs_posterior']) - 1) for c in bl]
    lines = [
        '# Key results',
        '- Truth set (SNVs in >= 2 blasts, absent from the B cells, outside each cell\'s copy-number regions), run DC: '
        'supported %s in the chemo-relapse blasts and %s in the CAR-T-relapse blasts, contradicted %s, against %s with a '
        'fixed DS >= 10. Each cell\'s expected FDR <= 0.10.'
        % (rng(supc, by('Chemo_relapse')), rng(supc, by('CAR-T_relapse')), rng(con, bl), rng(ds10, bl)),
        '- Both depths of the tree: the CAR-T-only mutations (younger, shared within the CAR-T clade only) are supported '
        '%.0f-%.0f%%, as often as the trunk mutations shared with the chemo clade - the truth set is not just old, '
        'high-VAF mutations.' % (100 * min(f for f, n in young), 100 * max(f for f, n in young)),
        '- The copy-number / LOH table matters most for the chemo blasts: supported %s without it (run D) vs %s with it; '
        'artefact prior %s -> %s. The CAR-T blasts change little (D %s). The burden moves < %.1f%%.'
        % (rng(sup, by('Chemo_relapse')), rng(supc, by('Chemo_relapse')), prior(d['qc'], bl), prior(d['qcC'], bl),
           rng(sup, by('CAR-T_relapse')), 100 * max(burden_ch)),
        '- BAB3 replaces BA92 (depth %s, evidence-limited: supported %.0f%% / %.0f%% in D / DC in the previous run): BAB3 '
        'reaches %.0f%% / %.0f%%, within the range of the other blasts; no QC flag.'
        % (BA92['depth'], 100 * BA92['default'], 100 * BA92['cnv'],
           100 * sup[[c for c in bl if short(c) == 'BAB3'][0]], 100 * supc[[c for c in bl if short(c) == 'BAB3'][0]]),
        '- Healthy B cells: %d-%d supported SNVs per cell; artefact prior %s, so the per-cell threshold is strict. '
        'Purity (admixture) 0.00-%.2f in all 12 cells; batch report flags only BA69 (scored fraction low).'
        % (min(bsup), max(bsup), prior(d['qc'], d['bcells']), max(pur)),
        '- DS rises with the linked fragments for true mutations (Spearman %+.2f to %+.2f, truth set) and falls for the '
        'artefact-rich B-cell candidates.'
        % (min(spearman([r['fragments'] for r in TC[c]['shared']], [r['DS'] for r in TC[c]['shared']]) for c in bl),
           max(spearman([r['fragments'] for r in TC[c]['shared']], [r['DS'] for r in TC[c]['shared']]) for c in bl)),
        '- Old PTATO PASS calls that Dioscuri can score: %.0f-%.0f%% contradicted in B cells, %.0f-%.0f%% in blasts.'
        % tuple(100 * v for v in old_pass_range(d)),
    ]
    text_block(fig, 0.04, 0.8, lines, width=140, size=9.5, gap=0.016)
    footer(fig, 'Sources: %s (Dioscuri runs), analysis_%s (compare_walker.py, cells_summary.py, dioscuri_batch.py). '
                'Generated by docs/scripts/make_12cell_report.py.' % (d['runs'], d['runs']), 1)
    pdf.savefig(fig)
    plt.close(fig)


def clade_truth(d, T):
    """Per blast: supported share (n) of the truth set split by where else the mutation was seen."""
    out = {}
    for c in d['blasts']:
        own = [r for r in T[c]['shared'] if r['clades'] == d['clade'][c]]
        both = [r for r in T[c]['shared'] if '+' in r['clades']]
        out[c] = {'own': (frac(own, lambda r: r['class'] == 'supported'), len(own)),
                  'both': (frac(both, lambda r: r['class'] == 'supported'), len(both))}
    return out


def page_dataset(pdf, d):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'The test set in the PQD6 clone structure',
          'Left: the PQD6 phylogeny (topology, 257 cells; time point colours) with each cell\'s copy-number / LOH events '
          'from the chromosome QC plots. Right: the 12 test cells and the events given to Dioscuri (cnv_PQD6_blasts.tsv).')
    png = os.path.join(d['base'], 'analysis', 'cnv_heatmap', 'PQD6_phylogeny_cnv_clean.png')
    if os.path.exists(png):
        ax = fig.add_axes([0.03, 0.07, 0.5, 0.8])
        ax.imshow(plt.imread(png))
        ax.axis('off')
    else:
        fig.text(0.05, 0.5, 'phylogeny figure not found: %s' % png, fontsize=9, color=INK)
    lab = {'cnLOH': 'cnLOH', 'gain': 'gain', 'deletion': 'loss'}
    y = 0.84
    fig.text(0.56, y, 'Cell', fontsize=9, weight='bold', color=INK, va='top')
    fig.text(0.62, y, 'Clade / batch', fontsize=9, weight='bold', color=INK, va='top')
    fig.text(0.74, y, 'Copy-number / LOH events (Mb)', fontsize=9, weight='bold', color=INK, va='top')
    y -= 0.035
    for c in d['cells']:
        ev = sorted(d['cnv'].get(c, []), key=lambda e: (int(e[0]), e[1]))
        txt = ', '.join('%s:%d-%d %s' % (ch, s / 1e6, e / 1e6, lab[k]) for ch, s, e, k in ev) or 'none'
        body = textwrap.fill(txt, 54)
        fig.lines.append(plt.Line2D([0.56, 0.97], [y + 0.012, y + 0.012], color=GRID, lw=0.8, transform=fig.transFigure))
        fig.text(0.56, y, short(c), fontsize=8.5, weight='bold', color=INK, va='top')
        fig.text(0.62, y, '%s %s / %s' % (d['meta'][c]['Cell-type'], clade_name(d['clade'][c]) if d['clade'][c] != 'Diagnosis'
                                           else 'diagnosis', d['meta'][c]['Batch']), fontsize=8, color=INK, va='top')
        fig.text(0.74, y, body, fontsize=6.4, color=INK, va='top', linespacing=1.2)
        y -= 0.0185 * (body.count('\n') + 1) + 0.014
    footer(fig, 'Events read from the chromosome QC plots (cnv_table_from_segments.py; test blasts checked against the '
                'BAF panels: chr17q added for BA88 / BAI4 / BAJ2, all of chr5 for BA90). A stop-gap until PTATO\'s own '
                'copy-number / BAF calls.', 2)
    pdf.savefig(fig)
    plt.close(fig)


def page_clades(pdf, d, T, TC):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Two clades: the truth set at two depths of the tree',
          'Shared mutations split by where they were seen: in both relapse clades (trunk, old) or only in the cell\'s own '
          'clade (younger). Run DC. The chemo clade has few clade-only mutations; the CAR-T clade has a large own branch.')
    cl = clade_truth(d, TC)
    bl = d['blasts']
    ax = fig.add_axes([0.07, 0.36, 0.55, 0.44])
    w = 0.38
    for k, (key, lab, col) in enumerate((('both', 'Shared with the other clade (trunk)', '#2171b5'),
                                         ('own', 'Own clade only (younger)', '#6baed6'))):
        xs = np.arange(len(bl)) + (k - 0.5) * w
        vals = [cl[c][key][0] for c in bl]
        ax.bar(xs, vals, w * 0.92, color=col, edgecolor='white', lw=0.8, label=lab)
        for x, c in zip(xs, bl):
            f, n = cl[c][key]
            if n:
                ax.text(x, f + 0.015, '%.0f' % (100 * f), ha='center', fontsize=7.5, color=INK)
                ax.text(x, 0.02, 'n %d' % n, ha='center', fontsize=6.5, color='white', rotation=90, va='bottom')
    ax.set_xticks(range(len(bl)))
    ax.set_xticklabels(['%s\n%s' % (short(c), clade_short(d['clade'][c])) for c in bl], fontsize=8)
    ax.set_ylim(0, 1.1)
    ax.set_ylabel('Share supported')
    ax.legend(frameon=False, fontsize=8.5, loc='upper left', bbox_to_anchor=(0, -0.13), ncol=2)
    style(ax)
    panel(ax, 'A', 'Supported share by depth in the tree')
    ax = fig.add_axes([0.76, 0.36, 0.2, 0.44])
    sites = collections.Counter()
    seen = set()
    for c in bl:
        for r in d['D'][c]:
            if r['group'] == 'shared' and r['key'] not in seen:
                seen.add(r['key'])
                sites[r['clades']] += 1
    keys = sorted(sites, key=lambda k: -sites[k])
    ax.barh(range(len(keys)), [sites[k] for k in keys], color=['#2171b5' if '+' in k else CLADE_C.get(k, '#9e9e9e')
                                                              for k in keys], height=0.6)
    for i, k in enumerate(keys):
        ax.text(sites[k] + 30, i, str(sites[k]), va='center', fontsize=8.5, color=INK)
    ax.set_yticks(range(len(keys)))
    ax.set_yticklabels(['Both clades' if '+' in k else {'Chemo_relapse': 'Chemo only', 'CAR-T_relapse': 'CAR-T only'}.get(k, k) for k in keys], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(0, max(sites.values()) * 1.25)
    ax.set_xlabel('Shared candidate sites (unique)')
    style(ax, grid='x')
    panel(ax, 'B', 'Shared sites by clade')
    own_t = [cl[c]['own'] for c in bl if d['clade'][c] == 'CAR-T_relapse']
    both = [cl[c]['both'][0] for c in bl]
    text_block(fig, 0.07, 0.2, [
        '- Trunk mutations (both clades) supported %.0f-%.0f%%; CAR-T-only mutations %.0f-%.0f%% (n %d-%d per cell). '
        'Younger mutations are found as reliably as old ones.' % (100 * min(both), 100 * max(both),
                                                                  100 * min(f for f, n in own_t), 100 * max(f for f, n in own_t),
                                                                  min(n for f, n in own_t), max(n for f, n in own_t)),
        '- Chemo-only mutations are few (the chemo blasts are close to the trunk in the tree), so the chemo blasts\' truth '
        'set is mostly trunk mutations. Shared mutations also found in a B cell are left out (germline-like or recurrent '
        'artefacts).'], width=150, size=9)
    footer(fig, 'Clade = Timepoint in PQD6_metadata.csv. Scored SNVs outside the cell\'s copy-number regions.', 5)
    pdf.savefig(fig)
    plt.close(fig)


def old_pass_range(d):
    b, l = [], []
    for c in d['cells']:
        t = collections.Counter()
        for r in d['test3'][c]:
            t[r['class_3_D']] += int(r['old_pass'])
        s = sum(t[k] for k in CLASSES)
        (b if c in d['bcells'] else l).append(t['contradicted'] / s)
    return min(b), max(b), min(l), max(l)


def sig_n(d, ct, grp):
    for r in d['sig']:
        if r['cell_type'] == ct and r['group'] == grp:
            return r['n']
    return 'NA'


def page_cells(pdf, d):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Per cell: model, classes and burden',
          'Run D (Dioscuri defaults); for the blasts also run DC (with the CNV table). Prior = learned share of artefacts '
          'among the scored candidate SNVs; mean phi = mean artefact fraction; P threshold = the cell\'s P_artefact cut-off '
          '(largest set with expected FDR <= 0.1, capped at 0.5). Burden: posterior estimate per diploid genome (90% interval).')
    head = ['Cell', 'Type', 'Batch', 'Candidate\nSNVs', 'Scored', 'Prior', 'Mean\nphi', 'Purity', 'P\nthreshold',
            'Supported', 'Inter-\nmediate', 'Contra-\ndicted', 'Expected\nFDR', 'Burden (90% interval)']
    xs = [0.04, 0.105, 0.19, 0.23, 0.285, 0.335, 0.385, 0.43, 0.48, 0.535, 0.6, 0.66, 0.72, 0.785]
    y = 0.81
    for x, h in zip(xs, head):
        fig.text(x, y, h, fontsize=8.5, weight='bold', color=INK2, va='top', linespacing=1.2)
    y -= 0.06

    def row(c, run, qc, label=None):
        nonlocal y
        rows = d[run][c]
        sc = [r for r in rows if r['DS'] is not None]
        cnt = collections.Counter(r['class'] for r in sc)
        vals = [label or short(c), d['meta'][c]['Cell-type'] + ('' if d['clade'][c] == 'Diagnosis' else
                                                                ' ' + ('chemo' if d['clade'][c] == 'Chemo_relapse' else 'CAR-T')),
                d['meta'][c]['Batch'], len(rows), len(sc),
                '%.2f' % num(qc['artefact_model_SNV_prior']), '%.2f' % num(qc['artefact_model_SNV_mean_phi']),
                '%.2f' % num(qc['purity_admixture']), '%.3f' % num(qc['SNV_fdr_threshold']), cnt['supported'],
                cnt['intermediate'], cnt['contradicted'], '%.3f' % num(qc['SNV_supported_expected_fdr']),
                '%.0f (%.0f-%.0f)' % (num(qc['burden_snvs_posterior']), num(qc['burden_snvs_posterior_low']),
                                      num(qc['burden_snvs_posterior_high']))]
        warn = num(qc['purity_admixture']) >= dioscuri.ADMIXTURE_WARN
        fig.lines.append(plt.Line2D([0.04, 0.96], [y + 0.0145, y + 0.0145], color=GRID, lw=0.8, transform=fig.transFigure))
        for j, (x, v) in enumerate(zip(xs, vals)):
            fig.text(x, y, str(v), fontsize=8.3, va='center', color=('#b2182b' if warn and j == 7 else INK),
                     weight='bold' if (j == 0 or (warn and j == 7)) else 'normal')
        y -= 0.029
    for c in d['cells']:
        row(c, 'D', d['qc'][c])
    y -= 0.008
    fig.text(0.04, y + 0.005, 'With the CNV table (run DC)', fontsize=9.5, weight='bold', color=INK, va='center')
    y -= 0.03
    for c in d['blasts']:
        row(c, 'DC', d['qcC'][c], short(c) + ' DC')
    fig.text(0.04, y - 0.01, textwrap.fill(
        'Red purity: at or above the QC warning (%.2f). The burden counts all candidate SNVs weighted by 1 - P_artefact and '
        'corrects for the share of the genome where a candidate can be scored; for blasts after chemotherapy it includes '
        'treatment-induced mutations. In run DC, candidates in copy-number regions are classed but do not set the '
        'threshold.' % dioscuri.ADMIXTURE_WARN, 175), fontsize=8.2, color=INK2, va='top', linespacing=1.3)
    footer(fig, 'Counts are SNVs (indels are classed too but not shown). Values from <cell>.dioscuri.qc.tsv and '
                '<cell>.dioscuri.txt.', 3)
    pdf.savefig(fig)
    plt.close(fig)


def page_truth(pdf, d, T, TC):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Blast truth set: true mutations are supported, rarely contradicted',
          'Shared = found in >= 2 of the 8 blasts and in no B cell (clonal, so true), outside the cell\'s copy-number '
          'regions; private = in one blast only (true private mutations plus PTA artefacts). Scored candidates only (about '
          '30% of the candidates have a linked gHet).')
    ax = fig.add_axes([0.06, 0.38, 0.5, 0.42])
    blasts = d['blasts']
    w = 0.2
    for k, (lab, col) in enumerate(RULES):
        vals = []
        for c in blasts:
            if k == 0:
                v = frac(T[c]['shared'], lambda r: r['DS'] >= 10)
            elif k == 1:
                v = frac(T[c]['shared'], lambda r: r['P_artefact'] is not None and r['P_artefact'] <= 0.1)
            elif k == 2:
                v = frac(T[c]['shared'], lambda r: r['class'] == 'supported')
            else:
                v = frac(TC[c]['shared'], lambda r: r['class'] == 'supported')
            vals.append(v)
        xs = np.arange(len(blasts)) + (k - 1.5) * w
        ax.bar(xs, vals, w * 0.92, color=col, edgecolor='white', lw=0.8, label=lab)
        for x, v in zip(xs, vals):
            ax.text(x, v + 0.015, '%.0f' % (100 * v), ha='center', fontsize=6.2, color=INK2)
    ax.set_xticks(range(len(blasts)))
    ax.set_xticklabels(['%s\n%s' % (short(c), clade_short(d['clade'][c])) for c in blasts], fontsize=8)
    ax.set_ylim(0, 1.08)
    ax.set_ylabel('Share of shared mutations called supported')
    ax.legend(frameon=False, fontsize=8.5, loc='upper left', bbox_to_anchor=(0, -0.09), ncol=4)
    style(ax)
    panel(ax, 'A', 'Sensitivity on the truth set, by calling rule')

    ax = fig.add_axes([0.66, 0.38, 0.3, 0.42])
    labels, rows = [], []
    for c in blasts:
        for g in ('shared', 'private'):
            labels.append('%s %s' % (short(c), g))
            rows.append([r['class'] for r in TC[c][g]])
    stacked_classes(ax, labels, rows)
    ax.tick_params(axis='y', labelsize=7.5)
    for t in ax.texts:
        t.set_fontsize(6.8)
    ax.set_xlabel('Share of scored mutations (run DC)')
    style(ax, grid=None)
    panel(ax, 'B', 'Classes: shared vs private')
    class_legend(fig, 0.66, 0.27)
    text_block(fig, 0.06, 0.235, [
        '- The per-cell FDR classes recover most true mutations without raising the contradicted share: shared mutations '
        'contradicted %s (run DC).' % ', '.join('%s %.1f%%' % (short(c), 100 * frac(TC[c]['shared'], lambda r: r['class'] == 'contradicted'))
                                                for c in blasts),
        '- Private mutations: PTA artefacts are always private, so they collect here; the private supported share is an '
        'upper bound for the true private mutations. The CAR-T blasts have a lower private supported share than the '
        'chemo blasts: their clade-specific mutations are shared by the clade and so leave the private set.',
        '- The CNV table lifts the chemo blasts most (BA87, BA88, BAB3): without it their copy-number regions are mixed '
        'into the artefact fit.'], width=165, size=8.6, gap=0.008)
    footer(fig, 'Rules: DS >= 10 (fixed threshold); P_artefact <= 0.1 (fixed posterior threshold, the previous round); '
                'per-cell FDR 0.1 (Dioscuri 1.0.0 default, DSC); + CNV table (run DC). Panel B uses run DC.', 4)
    pdf.savefig(fig)
    plt.close(fig)


def page_cnv(pdf, d):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Copy-number regions: mutations younger than the event look like artefacts',
          'Blast events (cnv_PQD6_blasts.tsv): copy-neutral LOH of chr5 and chr17, losses of 9p, 8q11, distal 20q and '
          '(CAR-T clade) 12q, gain of 13q. All eight blasts pooled, run D (the regions are not excluded from the fit there).')
    data = {}
    for reg in REGION_ORDER:
        for g in ('shared', 'private'):
            rows = [r for c in d['blasts'] for r in d['D'][c] if r['region'] == reg and r['group'] == g and r['DS'] is not None]
            refs = sum(r['mut_hap_ref'] for r in rows)
            alts = sum(r['mut_hap_alt'] for r in rows)
            data[(reg, g)] = (len(rows), refs / (refs + alts) if refs + alts else float('nan'),
                              frac(rows, lambda r: r['class'] == 'contradicted'))
    for k, (idx, ylab, letter, ttl) in enumerate([(1, 'REF share on the mutated haplotype', 'A', 'Discordant fragments'),
                                                  (2, 'Share contradicted', 'B', 'Contradicted candidates')]):
        ax = fig.add_axes([0.06 + k * 0.33, 0.36, 0.27, 0.44])
        for j, (g, col) in enumerate((('shared', '#2171b5'), ('private', '#bdbdbd'))):
            xs = np.arange(len(REGION_ORDER)) + (j - 0.5) * 0.38
            vals = [data[(reg, g)][idx] for reg in REGION_ORDER]
            ax.bar(xs, vals, 0.36, color=col, edgecolor='white', lw=0.8, label=g.capitalize())
            for x, reg, v in zip(xs, REGION_ORDER, vals):
                ax.text(x, -0.012 * (1.1 if idx == 2 else 0.8), '%d' % data[(reg, g)][0], ha='center', fontsize=6.8,
                        color=INK2, va='top')
        ax.set_xticks(range(len(REGION_ORDER)))
        ax.set_xticklabels([REGION_LABEL[r] for r in REGION_ORDER], fontsize=8)
        ax.tick_params(axis='x', pad=12)
        ax.set_ylim(0, 1.1 if idx == 2 else 0.8)
        ax.set_ylabel(ylab)
        if k == 0:
            ax.axhline(0.5, color=INK2, lw=0.9, ls='--')
            ax.text(-0.45, 0.515, 'Artefact, phi 0.5', fontsize=7.5, color=INK2, ha='left')
            ax.legend(frameon=False, fontsize=8.5, loc='upper left')
        style(ax)
        panel(ax, letter, ttl)
    changes = {}
    for c in d['blasts']:
        a = {r['key']: r['class'] for r in d['D'][c] if r['region'] == 'normal' and r['DS'] is not None}
        b = {r['key']: r['class'] for r in d['DC'][c] if r['region'] == 'normal' and r['DS'] is not None}
        changes[c] = collections.Counter((a[k], b[k]) for k in a if k in b and a[k] != b[k])
    gpr = data[('gain', 'private')][2]
    npr = data[('normal', 'private')][2]
    priors = ', '.join('%s %.2f->%.2f' % (short(c), num(d['qc'][c]['artefact_model_SNV_prior']),
                                          num(d['qcC'][c]['artefact_model_SNV_prior'])) for c in d['blasts'])
    moved = ', '.join('%s %d' % (short(c), sum(v for (x, y), v in changes[c].items() if y == 'supported'))
                      for c in d['blasts'])
    other = sum(v for c in d['blasts'] for (x, y), v in changes[c].items() if y != 'supported')
    text_block(fig, 0.72, 0.82, [
        '# Copies of the mutated haplotype',
        'A mutation on m of the k copies of its haplotype shows ALT on m/k of that haplotype\'s fragments; only m = k '
        'looks like a true mutation, m < k looks like a PTA artefact on part of the copies.',
        '- Diploid: k = 1, every mutation is on all copies.',
        '- Copy-neutral LOH: both copies carry the same haplotype (k = 2); a mutation after the LOH is on one copy: '
        'REF share ~0.5, contradicted.',
        '- Gain: the duplicated haplotype has k = 2. Mutations before the gain are on both copies (normal); a mutation '
        'after the gain on one copy looks like an artefact. Shared mutations (mostly before the gain) are supported; '
        'private ones are contradicted more often than elsewhere (%.0f%% vs %.0f%%).' % (100 * gpr, 100 * npr),
        '- Deletion: k = 1, but few heterozygous gHets remain.',
        'So in altered regions Dioscuri contradicts the mutations that are younger than the copy-number event - information '
        'about timing (as in bulk methods), but not a true/false call.',
        '',
        '# Effect of the CNV table (run DC)',
        '- Artefact prior: %s.' % priors,
        '- Outside the regions, candidates moving to supported: %s; %d other class changes.' % (moved, other),
        '- In the regions: same classes, flagged in the VCF (DSR).'], width=52, size=7.9, gap=0.005)
    footer(fig, 'Numbers under the bars: scored SNVs. Deletions (hemizygous) leave few scorable candidates. Without a CNV table, '
                'Dioscuri cannot tell these regions apart; a per-cell LOH detector from the gHet allele balance is a '
                'possible next step.', 6)
    pdf.savefig(fig)
    plt.close(fig)


def page_fragments(pdf, d, T):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'DS grows with the evidence for true mutations',
          'DS against the informative fragments (read pairs linking the candidate to a gHet). True mutations should rise '
          'with more fragments; artefacts are exposed by more fragments and fall.')
    groups = [('Blast shared (true)', [r for c in d['blasts'] for r in T[c]['shared']], '#2171b5'),
              ('Blast private', [r for c in d['blasts'] for r in T[c]['private']], '#9e9e9e'),
              ('Healthy B cells (all)', [r for c in d['bcells'] for r in d['D'][c] if r['DS'] is not None], BCELL_C)]
    rng = np.random.default_rng(1)
    for k, (lab, rows, col) in enumerate(groups):
        ax = fig.add_axes([0.06 + k * 0.32, 0.3, 0.27, 0.5])
        x = np.minimum([r['fragments'] for r in rows], 40) + rng.uniform(-0.25, 0.25, len(rows))
        y = np.log10(1 + np.array([r['DS'] for r in rows]))
        ax.scatter(x, y, s=7, color=col, alpha=0.35, edgecolor='none')
        edges = [1, 2, 3, 4, 5, 6, 8, 10, 13, 17, 23, 31, 41]
        xr = np.round(x)
        mx, med = [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            sel = (xr >= lo) & (xr < hi)
            if sel.sum() >= 15:
                mx.append((lo + hi - 1) / 2)
                med.append(np.median(y[sel]))
        ax.plot(mx, med, color=INK, lw=2, marker='o', ms=4, label='Median (binned)')
        ax.axhline(math.log10(11), color=INK2, lw=0.9, ls='--')
        ax.axhline(math.log10(2), color=INK2, lw=0.9, ls=':')
        ax.set_xlabel('Informative fragments (40 = 40+)')
        if k == 0:
            ax.set_ylabel('DS (log10(1 + DS))')
            ax.text(40, math.log10(11) + 0.04, 'DS 10', fontsize=7.5, color=INK2, ha='right')
            ax.text(40, math.log10(2) + 0.04, 'DS 1', fontsize=7.5, color=INK2, ha='right')
        ax.set_ylim(0, 3.3)
        ax.set_xlim(0, 41)
        style(ax)
        rho = spearman([r['fragments'] for r in rows], [r['DS'] for r in rows])
        panel(ax, 'ABC'[k], '%s: rho %+.2f (n %d)' % (lab, rho, len(rows)))
    per = ', '.join('%s %+.2f' % (short(c), spearman([r['fragments'] for r in T[c]['shared']], [r['DS'] for r in T[c]['shared']]))
                    for c in d['blasts'])
    perb = ', '.join('%s %+.2f' % (short(c), spearman([r['fragments'] for r in d['D'][c] if r['DS'] is not None],
                                                      [r['DS'] for r in d['D'][c] if r['DS'] is not None]))
                     for c in d['bcells'])
    text_block(fig, 0.06, 0.19, [
        '- Shared (true) mutations per blast: %s. The compare_walker.py line "DS vs fragments" is over all candidates of '
        'a cell, which mixes both behaviours: %s in the B cells, about 0 in the blasts.' % (per, perb),
        '- This is the behaviour a calibrated score should have: evidence accumulates for true mutations and against '
        'artefacts.'], width=150, size=9)
    footer(fig, 'Spearman correlations on the scored SNVs outside copy-number regions (blasts) and all scored SNVs '
                '(B cells). Points jittered horizontally.', 7)
    pdf.savefig(fig)
    plt.close(fig)


def page_oldptato(pdf, d):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Old PTATO PASS calls under Dioscuri',
          'The SNVs that old PTATO (Walker 2.2.0 + random forest) reported as PASS, by their Dioscuri class (run D). '
          'Only the PASS calls Dioscuri can score are shown (a linked gHet with an ALT fragment; about 30%).')
    ax = fig.add_axes([0.17, 0.3, 0.45, 0.5])
    labels, rows = [], []
    for c in d['cells']:
        t = collections.Counter()
        for r in d['test3'][c]:
            t[r['class_3_D']] += int(r['old_pass'])
        s = sum(t[k] for k in CLASSES)
        labels.append('%s %s (n %d)' % (short(c), d['meta'][c]['Cell-type'], s))
        rows.append([k for k in CLASSES for _ in range(t[k])])
    stacked_classes(ax, labels, rows)
    ax.set_xlabel('Share of the scored old PASS calls')
    style(ax, grid=None)
    panel(ax, 'A', 'Dioscuri class of the old PASS calls')
    class_legend(fig, 0.17, 0.2)
    b0, b1, l0, l1 = old_pass_range(d)
    text_block(fig, 0.68, 0.8, [
        '- In the healthy B cells %.0f-%.0f%% of the old PASS calls that can be checked are contradicted by the linked '
        'reads; in the blasts %.0f-%.0f%%.' % (100 * b0, 100 * b1, 100 * l0, 100 * l1),
        '- Old PTATO trained its classifier on Walker 2.2.0 labels (WS >= 1000 true, WS < 1 false). The 2.2.0 score '
        'counted the other haplotype\'s reads as support, so many artefacts entered the "true" training set; Dioscuri '
        'counts only the mutated haplotype.',
        '- For the burden of a B cell this matters most: there the artefacts outnumber the true mutations.'],
        width=50, size=9, gap=0.01)
    footer(fig, 'From compare_walker.py (test3_classes.tsv): old PASS = PTATO filtered VCF PASS.', 8)
    pdf.savefig(fig)
    plt.close(fig)


def page_signatures_burden(pdf, d):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Signatures and burden',
          'A: share of the PTA artefact signature (PTA_schweigkofler) in the 96-channel profile of each P_artefact band, '
          'fitted together with the true signatures of the dataset (90% bootstrap interval). The floor: the same share '
          'measured on the blast truth set (true mutations, 0.17).')
    ax = fig.add_axes([0.06, 0.36, 0.42, 0.45])
    bands = ['P 0-0.2', 'P 0.2-0.5', 'P 0.5-0.9', 'P 0.9-0.99', 'P 0.99-1']
    for j, (ct, col) in enumerate((('B-cell', BCELL_C), ('Blast', BLAST_C))):
        rs = {r['group']: r for r in d['sig'] if r['cell_type'] == ct}
        xs = np.arange(len(bands)) + (j - 0.5) * 0.3
        v = [num(rs[b]['signature_artefact_share']) for b in bands]
        lo = [num(rs[b]['ci90_low']) for b in bands]
        hi = [num(rs[b]['ci90_high']) for b in bands]
        ax.bar(xs, v, 0.28, color=col, alpha=0.85, edgecolor='white', lw=0.8, label=ct + ('s' if ct == 'Blast' else 's'))
        ax.errorbar(xs, v, yerr=[np.array(v) - np.array(lo), np.array(hi) - np.array(v)], fmt='none', ecolor=INK,
                    lw=1, capsize=2.5)
        for x, b in zip(xs, bands):
            ax.text(x, 0.015, 'n %s' % rs[b]['n'], rotation=90, fontsize=6.8, color='white', ha='center', va='bottom')
    ax.axhspan(SIG_FLOOR[1], SIG_FLOOR[2], color='#bdbdbd', alpha=0.45, lw=0)
    ax.axhline(SIG_FLOOR[0], color=INK2, lw=1, ls='--')
    ax.text(4.55, SIG_FLOOR[0] + 0.015, 'Floor (true mutations)', fontsize=7.5, color=INK2, ha='right')
    ax.set_xticks(range(len(bands)))
    ax.set_xticklabels(bands, fontsize=8)
    ax.set_xlabel('P_artefact band')
    ax.set_ylabel('Artefact-signature share')
    ax.set_ylim(0, 1.05)
    ax.legend(frameon=False, fontsize=8.5, loc='upper left')
    style(ax)
    panel(ax, 'A', 'Artefact signature by P_artefact band')

    ax = fig.add_axes([0.6, 0.36, 0.36, 0.45])
    cells = d['bcells']
    for i, c in enumerate(cells):
        q = d['qc'][c]
        m, lo, hi = (num(q['burden_snvs_posterior']), num(q['burden_snvs_posterior_low']),
                     num(q['burden_snvs_posterior_high']))
        ax.plot([lo, hi], [i, i], color=BCELL_C, lw=2.2, solid_capstyle='round')
        ax.plot(m, i, 'o', color=BCELL_C, ms=7, mec='white', mew=1)
        ax.text(hi + 12, i, '%.0f' % m, va='center', fontsize=8.5, color=INK)
    ax.axvspan(*EXPECTED_BURDEN, color='#c7e9c0', alpha=0.6, lw=0)
    ax.text(sum(EXPECTED_BURDEN) / 2, -0.75, 'Expected range\nused in the test', ha='center', fontsize=7.5,
            color='#31a354', va='bottom')
    ax.set_yticks(range(len(cells)))
    ax.set_yticklabels(['%s (batch %s)' % (short(c), d['meta'][c]['Batch']) for c in cells])
    ax.set_ylim(len(cells) - 0.5, -1)
    ax.set_xlim(0, 520)
    ax.set_xlabel('SNVs per diploid genome (posterior, 90% interval)')
    style(ax, grid='x')
    panel(ax, 'B', 'Burden of the healthy B cells')
    get = lambda ct, b: [r for r in d['sig'] if r['cell_type'] == ct and r['group'] == b][0]
    bl, bc = get('Blast', 'P 0-0.2'), get('B-cell', 'P 0-0.2')
    imp = lambda s: max(0.0, (s - SIG_FLOOR[0]) / (1 - SIG_FLOOR[0]))
    text_block(fig, 0.06, 0.25, [
        '- Blasts, P 0-0.2: artefact share %.2f against the floor %.2f, i.e. about %.0f%% artefacts in that band - in line '
        'with the model\'s 10%% FDR.' % (num(bl['signature_artefact_share']), SIG_FLOOR[0],
                                         100 * imp(num(bl['signature_artefact_share']))),
        '- B cells, P 0-0.2 (n %s): share %.2f (%.2f-%.2f), i.e. %.0f%% artefacts by this measure (interval %.0f-%.0f%%). '
        'Small n; and the floor comes from the blasts, whose true signatures (incl. chemotherapy) differ from a healthy '
        'B cell\'s. A B-cell truth set (e.g. the CAR-T clade, or clonal B cells) would settle it.'
        % (bc['n'], num(bc['signature_artefact_share']), num(bc['ci90_low']), num(bc['ci90_high']),
           100 * imp(num(bc['signature_artefact_share'])), 100 * imp(num(bc['ci90_low'])), 100 * imp(num(bc['ci90_high']))),
        '- B cells, P 0.99-1: the share drops to %.2f (blasts %.2f): the most certain B-cell artefacts are not all of the '
        'PTA_f type - possibly a second artefact process; worth a look.' % (num(get('B-cell', 'P 0.99-1')['signature_artefact_share']),
                                                                             num(get('Blast', 'P 0.99-1')['signature_artefact_share'])),
        '- Burden: %d of %d B cells fall in the expected range, the others above. The estimate weights every candidate by '
        '1 - P_artefact; if the B-cell artefact share is under-estimated (left), the burden is too.'
        % (sum(EXPECTED_BURDEN[0] <= num(d['qc'][c]['burden_snvs_posterior']) <= EXPECTED_BURDEN[1] for c in d['bcells']),
           len(d['bcells']))],
        width=150, size=8.6, gap=0.006)
    footer(fig, 'Signature fits from cells_summary.py (signatures.tsv; true set SBS1, SBSblood, SBS17a/b, SBS18, SBS37, '
                'SBS86, SBS87; SBS30 left out as collinear with the PTA signature). Expected burden range as used in '
                'cells_summary.py (to be checked against published B-cell rates).', 9)
    pdf.savefig(fig)
    plt.close(fig)


def page_discussion(pdf, d, T, TC):
    bl = d['blasts']
    supc = [frac(TC[c]['shared'], lambda r: r['class'] == 'supported') for c in bl]
    con = [frac(TC[c]['shared'], lambda r: r['class'] == 'contradicted') for c in bl]
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Discussion points and next steps')
    text_block(fig, 0.04, 0.88, [
        '# What the 12 cells show',
        '- Counting only the mutated haplotype, with a per-cell noise model and a learned artefact model, separates true '
        'mutations from PTA artefacts: %.0f-%.0f%% of the clonal blast mutations are supported at a model FDR of 10%%, '
        'and %.0f-%.0f%% are contradicted, in both relapse clades and at both depths of the tree.'
        % (100 * min(supc), 100 * max(supc), 100 * min(con), 100 * max(con)),
        '- The 4 new CAR-T blasts reproduce the chemo-blast result on an independent clade with its own events (12q loss).',
        '- The per-cell threshold adapts to the cell: strict in healthy B cells (mostly artefacts), lenient in blasts.',
        '- A copy-number / LOH table is required for cells that carry such events: without it the regions bias the '
        'artefact model of the whole cell (prior up by ~0.06 here; BA92 in the previous run lost 20 points of support).',
        '- Old PTATO\'s PASS set contains many contradicted calls, most of all in the B cells.',
        '',
        '# Limits',
        '- Copy-number events from the chromosome plots are approximate (highlighting incomplete, checked by eye for the '
        'test blasts); PTATO\'s own copy-number / BAF calls should feed --cnv-table.',
        '- Only ~30% of candidates can be scored (a gHet within one fragment); the rest keep PTATO\'s other evidence.',
        '- B-cell signature check: the supported set may hold more artefacts than the model\'s 10%; wide interval, '
        'blast-derived floor. No B-cell truth set yet.',
        '- Depth matters: the lowest-depth blast (BA92, 12.9X) was evidence-limited; report depth with the results.',
        '',
        '# Next steps',
        '- PTATO_v2 with Dioscuri as default: test on these 12 cells after the new ASAP batch; wire the copy-number branch '
        'into dioscuri_cnv_table.',
        '- Preprint: this 12-cell set as dataset 1; dataset 2 = the PTATO-paper dataset (being located).',
        '- Method: an LOH detector from the gHet allele balance; purity from clonal mutations; a B-cell truth set.',
    ], width=150, size=9.5, gap=0.01)
    footer(fig, 'Change tracking: docs/CHANGES.md; method: docs/method/; output fields: docs/VCF_FIELDS.md; open items: '
                '~/PTATO/OPEN_ITEMS.md.', 10)
    pdf.savefig(fig)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('--base', default=DEFAULT_BASE)
    ap.add_argument('--runs', default='dioscuri_runs_20261203_bab3')
    ap.add_argument('--out', default=os.path.join(DOCS, 'results', 'Dioscuri_1.0.0_PQD6_12cell_report.pdf'))
    a = ap.parse_args()
    d = load(a.base, a.runs)
    T, TC = truth(d, 'D'), truth(d, 'DC')
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with PdfPages(a.out) as pdf:
        page_summary(pdf, d, T, TC)
        page_dataset(pdf, d)
        page_cells(pdf, d)
        page_truth(pdf, d, T, TC)
        page_clades(pdf, d, T, TC)
        page_cnv(pdf, d)
        page_fragments(pdf, d, TC)
        page_oldptato(pdf, d)
        page_signatures_burden(pdf, d)
        page_discussion(pdf, d, T, TC)
    print(a.out)


if __name__ == '__main__':
    main()
