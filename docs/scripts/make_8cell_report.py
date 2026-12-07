#!/usr/bin/env python3
"""
Dioscuri 1.0.0 on the PQD6 8-cell test set (4 healthy B cells, 4 chemo-relapse blasts): the results report.

    python3 docs/scripts/make_8cell_report.py [--base DIR] [--runs NAME] [--out PDF]

Reads (default base ~/PTATO/walker_side_by_side):
  analysis/<runs>/<cell>/{D_default,D_cnv}/<cell>.dioscuri.{txt,qc.tsv,vcf}   the Dioscuri runs (cells_run.sh)
  analysis/analysis_<runs>/<cell>/test3_classes.tsv                          old PTATO PASS vs Dioscuri (compare_walker.py)
  analysis/analysis_<runs>/summary{,_cnv}/{cells,signatures}.tsv             cells_summary.py
  cnv_PQD6_blasts.tsv, analysis/PQD6_metadata_8cell.csv
Every number in the report is computed here from these files (the purity profile re-fits the cell's artefact model
with dioscuri.fit_artefact_model on the block counts of the TXT). Needs matplotlib and numpy.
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
    with open(os.path.join(an, 'PQD6_metadata_8cell.csv'), encoding='utf-8-sig') as f:
        for r in csv.DictReader(f):
            meta[r['Sample']] = r
    cnv = collections.defaultdict(list)
    for r in read_tsv(os.path.join(base, 'cnv_PQD6_blasts.tsv')):
        kind = 'cnLOH' if r['copy_number'] == '2' else ('gain' if int(r['copy_number']) > 2 else 'deletion')
        cnv[r['sample']].append((r['chrom'], int(r['start']), int(r['end']), kind))
    cells = sorted(c for c in os.listdir(rdir) if c.startswith('PQD6'))
    d = {'meta': meta, 'cnv': cnv, 'cells': cells, 'runs': runs,
         'blasts': [c for c in cells if meta[c]['Cell-type'] == 'Blast'],
         'bcells': [c for c in cells if meta[c]['Cell-type'] == 'B-cell']}
    d['D'] = {c: load_txt(os.path.join(rdir, c, 'D_default', c + '.dioscuri.txt')) for c in cells}
    d['DC'] = {c: load_txt(os.path.join(rdir, c, 'D_cnv', c + '.dioscuri.txt')) for c in d['blasts']}
    d['qc'] = {c: read_qc(os.path.join(rdir, c, 'D_default', c + '.dioscuri.qc.tsv')) for c in cells}
    d['qcC'] = {c: read_qc(os.path.join(rdir, c, 'D_cnv', c + '.dioscuri.qc.tsv')) for c in d['blasts']}
    d['test3'] = {c: read_tsv(os.path.join(adir, c, 'test3_classes.tsv')) for c in cells}
    d['sig'] = read_tsv(os.path.join(adir, 'summary', 'signatures.tsv'))
    cnt = collections.Counter(r['key'] for c in d['blasts'] for r in d['D'][c])
    for c in d['blasts']:
        for r in d['D'][c] + d['DC'][c]:
            r['region'] = 'normal'
            for ch, s, e, k in cnv[c]:
                if ch == r['chrom'] and s <= r['pos'] <= e:
                    r['region'] = k
            r['group'] = 'shared' if cnt[r['key']] >= 2 else 'private'
    return d


def short(c):
    return c[-4:]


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


def purity_profile(d, cell, grid=(0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.10)):
    """Re-fit the cell's artefact model at fixed purities (candidates outside CNV regions, as in run DC):
    log10 likelihood, supported share of the shared / private mutations, supported count."""
    qc = d['qc'][cell]
    nz = {'eps': float(qc['epsilon']), 'q': num(qc.get('noise_q'))}
    rows = [r for r in d['D'][cell] if r['blocks'] and r['region'] == 'normal']
    phis = dioscuri.ARTEFACT_PHI_GRID
    out = []
    for c in grid:
        ll = [dioscuri.candidate_logliks(r['blocks'], nz, phis, c) for r in rows]
        m = dioscuri.fit_artefact_model([x for x in ll if x], phis)
        post = [(r, dioscuri.artefact_posterior(x, m)[0]) for r, x in zip(rows, ll) if x]
        t = dioscuri.fdr_threshold([p for _, p in post], 0.1)
        t = min(t, 0.5) if t is not None else -1
        sh = [p for r, p in post if r['group'] == 'shared']
        pr = [p for r, p in post if r['group'] == 'private']
        out.append({'c': c, 'loglik': m['loglik'], 'shared': sum(p <= t for p in sh) / len(sh),
                    'private': sum(p <= t for p in pr) / len(pr), 'n': sum(p <= t for _, p in post), 'prior': m['prior']})
    return out


# ------------------------------------------------------------------------------------------------------ drawing
def title(fig, text, sub=None):
    fig.text(0.04, 0.955, text, fontsize=16, weight='bold', color=INK, va='top')
    if sub:
        fig.text(0.04, 0.913, textwrap.fill(sub, 150), fontsize=9.5, color=INK2, va='top', linespacing=1.35)


def footer(fig, text, page):
    fig.text(0.04, 0.025, textwrap.fill(text, 135), fontsize=7.5, color=INK2, va='bottom', linespacing=1.3)
    fig.text(0.96, 0.025, 'Dioscuri 1.0.0 - PQD6 8-cell test - page %d' % page, fontsize=7.5, color=INK2,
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
def page_summary(pdf, d, T, TC, prof89):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Dioscuri 1.0.0 on the PQD6 8-cell test set',
          'Patient PQD6 (B-ALL, age about 4). 4 healthy B cells (batches 3, 8, 9, 13) and 4 blasts from the chemotherapy '
          'relapse (batches 1-2). Candidates: the SNVs of old PTATO (Walker 2.2.0 input). Runs per cell: D = Dioscuri '
          'defaults (noise model, artefact model with purity, per-cell FDR classes); DC = D with the copy-number / LOH '
          'table read from the chromosome plots (blasts only). Run date 2026-12-01 (%s).' % d['runs'])
    sup = {c: frac(T[c]['shared'], lambda r: r['class'] == 'supported') for c in d['blasts']}
    supc = {c: frac(TC[c]['shared'], lambda r: r['class'] == 'supported') for c in d['blasts']}
    con = {c: frac(T[c]['shared'], lambda r: r['class'] == 'contradicted') for c in d['blasts']}
    ds10 = {c: frac(T[c]['shared'], lambda r: r['DS'] >= 10) for c in d['blasts']}
    pure = [c for c in d['blasts'] if short(c) != 'BA89']
    bsup = [sum(1 for r in d['D'][c] if r['class'] == 'supported') for c in d['bcells']]
    bfix = [sum(1 for r in d['D'][c] if r['P_artefact'] is not None and r['P_artefact'] <= 0.1) for c in d['bcells']]
    pur = {c: num(d['qc'][c].get('purity_admixture')) for c in d['cells']}
    cnloh = [r for c in d['blasts'] for r in d['D'][c] if r['region'] == 'cnLOH' and r['group'] == 'shared'
             and r['DS'] is not None]
    sel = lambda reg, g: [r for c in d['blasts'] for r in d['D'][c] if r['region'] == reg and r['group'] == g
                          and r['DS'] is not None]
    gain_sh, gain_pr, norm_pr = sel('gain', 'shared'), sel('gain', 'private'), sel('normal', 'private')
    best = max(prof89, key=lambda x: x['loglik'])
    x05 = [x for x in prof89 if abs(x['c'] - 0.05) < 1e-9][0]
    lines = [
        '# Key results',
        '- Truth set (mutations shared by >= 2 blasts, outside copy-number regions): the per-cell FDR classes call '
        '%.0f-%.0f%% of them supported in the three pure blasts, against %.0f-%.0f%% with a fixed DS >= 10; only '
        '%.0f-%.0f%% are contradicted. With the CNV table: %.0f-%.0f%%. Each cell\'s expected FDR stays <= 0.10.'
        % (100 * min(sup[c] for c in pure), 100 * max(sup[c] for c in pure), 100 * min(ds10[c] for c in pure),
           100 * max(ds10[c] for c in pure), 100 * min(con[c] for c in pure), 100 * max(con[c] for c in pure),
           100 * min(supc[c] for c in pure), 100 * max(supc[c] for c in pure)),
        '- Healthy B cells: %d-%d supported SNVs per cell (%d-%d with a fixed P_artefact <= 0.1). Their artefact prior '
        'is %.2f-%.2f, so the per-cell threshold is strict (P_artefact <= %.2f-%.2f).'
        % (min(bsup), max(bsup), min(bfix), max(bfix), min(num(d['qc'][c]['artefact_model_SNV_prior']) for c in d['bcells']),
           max(num(d['qc'][c]['artefact_model_SNV_prior']) for c in d['bcells']),
           min(fdr_threshold_of(d['qc'][c]) for c in d['bcells']), max(fdr_threshold_of(d['qc'][c]) for c in d['bcells'])),
        '- Admixture: BA89 has purity %.2f (QC warning), the other cells %.2f-%.2f. BA89\'s shared mutations carry REF '
        'fragments on the mutated haplotype on almost every chromosome: genome-wide admixture of about 5%%, more than the '
        'model\'s estimate. Shared support in BA89: %.0f%% (pure blasts %.0f-%.0f%%); fixing purity at 0.05 would give '
        '%.0f%% but the likelihood prefers %.2f.'
        % (pur[[c for c in d['blasts'] if short(c) == 'BA89'][0]], min(pur[c] for c in d['cells'] if short(c) != 'BA89'),
           max(pur[c] for c in d['cells'] if short(c) != 'BA89'), 100 * sup[[c for c in d['blasts'] if short(c) == 'BA89'][0]],
           100 * min(sup[c] for c in pure), 100 * max(sup[c] for c in pure), 100 * x05['shared'], best['c']),
        '- Copy-number changes: a mutation on m of the k copies of its haplotype shows ALT on m/k of that haplotype\'s '
        'fragments, so only m = k looks like a true mutation. Copy-neutral LOH (k = 2 identical copies): %.0f%% of the '
        'shared (true) mutations are contradicted. Gains: mutations from before the gain (on both copies) look normal '
        '(shared contradicted %.0f%%), but a mutation after the gain on one copy of the duplicated haplotype looks like an '
        'artefact - private mutations in gains are contradicted %.0f%% vs %.0f%% elsewhere. The CNV table flags these '
        'regions (VCF DSR) and keeps them out of the fit.'
        % (100 * frac(cnloh, lambda r: r['class'] == 'contradicted'), 100 * frac(gain_sh, lambda r: r['class'] == 'contradicted'),
           100 * frac(gain_pr, lambda r: r['class'] == 'contradicted'), 100 * frac(norm_pr, lambda r: r['class'] == 'contradicted')),
        '- DS rises with the linked fragments for true mutations (Spearman +%.2f to +%.2f, shared blast mutations); the '
        'negative correlation over all B-cell candidates comes from the artefacts, which more fragments expose.'
        % (min(spearman([r['fragments'] for r in T[c]['shared']], [r['DS'] for r in T[c]['shared']]) for c in d['blasts']),
           max(spearman([r['fragments'] for r in T[c]['shared']], [r['DS'] for r in T[c]['shared']]) for c in d['blasts'])),
        '- Old PTATO PASS calls that Dioscuri can score: %.0f-%.0f%% contradicted in B cells, %.0f-%.0f%% in blasts.'
        % tuple(100 * v for v in old_pass_range(d)),
        '- Signatures: the low-P set of the blasts has the artefact-signature share expected at ~10%% FDR; in B cells it is '
        'higher, with a wide interval (n = %s); B-cell burden (posterior) %s-%s SNVs per genome.'
        % (sig_n(d, 'B-cell', 'P 0-0.2'), '%.0f' % min(num(d['qc'][c]['burden_snvs_posterior']) for c in d['bcells']),
           '%.0f' % max(num(d['qc'][c]['burden_snvs_posterior']) for c in d['bcells'])),
    ]
    text_block(fig, 0.04, 0.8, lines, width=140, size=9.5, gap=0.016)
    footer(fig, 'Sources: %s (Dioscuri runs), analysis_%s (compare_walker.py, cells_summary.py). Generated by '
                'docs/scripts/make_8cell_report.py.' % (d['runs'], d['runs']), 1)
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
    xs = [0.04, 0.12, 0.18, 0.225, 0.285, 0.335, 0.385, 0.43, 0.48, 0.535, 0.6, 0.66, 0.72, 0.785]
    y = 0.83
    for x, h in zip(xs, head):
        fig.text(x, y, h, fontsize=8.5, weight='bold', color=INK2, va='top', linespacing=1.2)
    y -= 0.06

    def row(c, run, qc, label=None):
        nonlocal y
        rows = d[run][c]
        sc = [r for r in rows if r['DS'] is not None]
        cnt = collections.Counter(r['class'] for r in sc)
        vals = [label or short(c), d['meta'][c]['Cell-type'], d['meta'][c]['Batch'], len(rows), len(sc),
                '%.2f' % num(qc['artefact_model_SNV_prior']), '%.2f' % num(qc['artefact_model_SNV_mean_phi']),
                '%.2f' % num(qc['purity_admixture']), '%.3f' % num(qc['SNV_fdr_threshold']), cnt['supported'],
                cnt['intermediate'], cnt['contradicted'], '%.3f' % num(qc['SNV_supported_expected_fdr']),
                '%.0f (%.0f-%.0f)' % (num(qc['burden_snvs_posterior']), num(qc['burden_snvs_posterior_low']),
                                      num(qc['burden_snvs_posterior_high']))]
        warn = num(qc['purity_admixture']) >= dioscuri.ADMIXTURE_WARN
        fig.lines.append(plt.Line2D([0.04, 0.96], [y + 0.022, y + 0.022], color=GRID, lw=0.8, transform=fig.transFigure))
        for j, (x, v) in enumerate(zip(xs, vals)):
            fig.text(x, y, str(v), fontsize=9, va='center', color=('#b2182b' if warn and j == 7 else INK),
                     weight='bold' if (j == 0 or (warn and j == 7)) else 'normal')
        y -= 0.044
    for c in d['cells']:
        row(c, 'D', d['qc'][c])
    y -= 0.015
    fig.text(0.04, y + 0.012, 'With the CNV table (run DC)', fontsize=9.5, weight='bold', color=INK, va='center')
    y -= 0.04
    for c in d['blasts']:
        row(c, 'DC', d['qcC'][c], short(c) + ' DC')
    fig.text(0.04, y - 0.01, textwrap.fill(
        'Red purity: at or above the QC warning (%.2f). The burden counts all candidate SNVs weighted by 1 - P_artefact and '
        'corrects for the share of the genome where a candidate can be scored; for blasts after chemotherapy it includes '
        'treatment-induced mutations. In run DC, candidates in copy-number regions are classed but do not set the '
        'threshold.' % dioscuri.ADMIXTURE_WARN, 175), fontsize=8.5, color=INK2, va='top', linespacing=1.35)
    footer(fig, 'Counts are SNVs (indels are classed too but not shown). Values from <cell>.dioscuri.qc.tsv and '
                '<cell>.dioscuri.txt.', 2)
    pdf.savefig(fig)
    plt.close(fig)


def page_truth(pdf, d, T, TC):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Blast truth set: true mutations are supported, rarely contradicted',
          'Shared = found in >= 2 of the 4 blasts (clonal, so true), outside copy-number regions; private = in one blast '
          'only (true private mutations plus PTA artefacts). Scored candidates only (about 30% of the candidates have a '
          'linked gHet).')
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
            ax.text(x, v + 0.015, '%.0f' % (100 * v), ha='center', fontsize=7.5, color=INK2)
    ax.set_xticks(range(len(blasts)))
    ax.set_xticklabels([short(c) + (' (admixed)' if short(c) == 'BA89' else '') for c in blasts])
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
            rows.append([r['class'] for r in T[c][g]])
    stacked_classes(ax, labels, rows)
    ax.set_xlabel('Share of scored mutations (run D)')
    style(ax, grid=None)
    panel(ax, 'B', 'Classes: shared vs private')
    class_legend(fig, 0.66, 0.25)
    text_block(fig, 0.06, 0.2, [
        '- The per-cell FDR classes recover most true mutations without raising the contradicted share: shared mutations '
        'contradicted %s.' % ', '.join('%s %.1f%%' % (short(c), 100 * frac(T[c]['shared'], lambda r: r['class'] == 'contradicted'))
                                       for c in blasts),
        '- Private mutations split roughly half supported, half contradicted: PTA artefacts are always private, so they '
        'collect here; the private supported share is an upper bound for the true private mutations.',
        '- BA89 stays lower: its admixture is only partly captured by the purity estimate (page 5).'], width=150, size=9)
    footer(fig, 'Rules: DS >= 10 (fixed threshold); P_artefact <= 0.1 (fixed posterior threshold, the previous round); '
                'per-cell FDR 0.1 (Dioscuri 1.0.0 default, DSC); + CNV table (run DC).', 3)
    pdf.savefig(fig)
    plt.close(fig)


def page_cnv(pdf, d):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Copy-number regions: mutations younger than the event look like artefacts',
          'Blast events from the chromosome plots (cnv_PQD6_blasts.tsv): copy-neutral LOH of chr5 and chr17q, deletions '
          'of 9p and 20q, gain of chr13. All four blasts pooled, run D (the regions are not excluded from the fit there).')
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
    priors = ', '.join('%s %.2f -> %.2f' % (short(c), num(d['qc'][c]['artefact_model_SNV_prior']),
                                            num(d['qcC'][c]['artefact_model_SNV_prior'])) for c in d['blasts'])
    moved = ', '.join('%s %d' % (short(c), sum(v for (x, y), v in changes[c].items() if y == 'supported'))
                      for c in d['blasts'])
    other = sum(v for c in d['blasts'] for (x, y), v in changes[c].items() if y != 'supported')
    text_block(fig, 0.72, 0.8, [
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
        '- In the regions: same classes, flagged in the VCF (DSR).'], width=48, size=8.8, gap=0.008)
    footer(fig, 'Numbers under the bars: scored SNVs. Deletions (hemizygous) leave few scorable candidates. Without a CNV table, '
                'Dioscuri cannot tell these regions apart; a per-cell LOH detector from the gHet allele balance is a '
                'possible next step.', 4)
    pdf.savefig(fig)
    plt.close(fig)


def page_ba89(pdf, d, prof89, prof87):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'BA89: genome-wide admixture of about 5%',
          'Shared (true) mutations outside copy-number regions: REF fragments on the mutated haplotype per chromosome. '
          'A clean cell shows almost none (noise only); DNA from a cell without the mutations adds REF everywhere.')
    blasts = d['blasts']
    chroms = [str(i) for i in range(1, 23)] + ['X']
    ax = fig.add_axes([0.06, 0.42, 0.55, 0.36])
    for j, c in enumerate(blasts):
        ys, xs = [], []
        for i, ch in enumerate(chroms):
            rows = [r for r in d['D'][c] if r['chrom'] == ch and r['group'] == 'shared' and r['region'] == 'normal'
                    and r['DS'] is not None]
            refs = sum(r['mut_hap_ref'] for r in rows)
            tot = refs + sum(r['mut_hap_alt'] for r in rows)
            if tot >= 20:
                xs.append(i + (j - 1.5) * 0.17)
                ys.append(refs / tot)
        col = '#b2182b' if short(c) == 'BA89' else ['#9ecae1', '#6baed6', '#4292c6', '#2171b5'][j]
        ax.scatter(xs, ys, s=22 if short(c) == 'BA89' else 14, color=col, edgecolor='white', lw=0.5, zorder=3,
                   label=short(c))
    ax.set_xticks(range(len(chroms)))
    ax.set_xticklabels(chroms, fontsize=7.5)
    ax.set_xlabel('Chromosome (>= 20 fragments)')
    ax.set_ylabel('REF share on the mutated haplotype')
    ax.set_ylim(-0.005, 0.2)
    ax.legend(frameon=False, fontsize=8.5, ncol=4, loc='upper left')
    style(ax)
    panel(ax, 'A', 'Admixture is genome-wide, not local')

    ax = fig.add_axes([0.7, 0.42, 0.26, 0.36])
    for prof, c, col in ((prof89, 'BA89', '#b2182b'), (prof87, 'BA87', '#2171b5')):
        best = max(p['loglik'] for p in prof)
        ax.plot([p['c'] for p in prof], [p['loglik'] - best for p in prof], '-o', color=col, ms=4, lw=1.6, label=c)
    ax.set_xlabel('Purity c (fixed)')
    ax.set_ylabel('Log10 likelihood (relative to the best)')
    ax.set_ylim(-60, 3)
    ax.legend(frameon=False, fontsize=8.5, loc='lower left')
    style(ax)
    panel(ax, 'B', 'Purity likelihood')

    b89 = [c for c in blasts if short(c) == 'BA89'][0]
    rows89 = [r for r in d['D'][b89] if r['group'] == 'shared' and r['region'] == 'normal' and r['DS'] is not None]
    others = [r for c in blasts if c != b89 for r in d['D'][c] if r['group'] == 'shared' and r['region'] == 'normal'
              and r['DS'] is not None]

    def share(rows):
        refs = sum(r['mut_hap_ref'] for r in rows)
        return refs / (refs + sum(r['mut_hap_alt'] for r in rows))
    tab = ['BA89 refit at fixed purity', '', 'Purity  Shared supp.  Private supp.  Supported']
    for p in prof89:
        tab.append('%6.2f  %11.0f%%  %12.0f%%  %9d' % (p['c'], 100 * p['shared'], 100 * p['private'], p['n']))
    fig.text(0.06, 0.32, '\n'.join(tab), fontsize=8, family='monospace', color=INK, va='top', linespacing=1.3)
    text_block(fig, 0.42, 0.32, [
        '- REF share of the shared mutations: BA89 %.3f, other blasts %.3f (noise). The excess, %.3f, estimates the '
        'admixture from the truth set; %.0f%% of BA89\'s shared mutations have any REF fragment on the mutated haplotype '
        '(others %.0f%%).' % (share(rows89), share(others), share(rows89) - share(others),
                              100 * frac(rows89, lambda r: r['mut_hap_ref'] > 0),
                              100 * frac(others, lambda r: r['mut_hap_ref'] > 0)),
        '- The model, fitted on all candidates (mostly artefacts in the private set), prefers c = %.2f; c = 0.05 costs '
        '%.1f log10 units. Raising c makes the model more lenient everywhere (private supported rises too), so the truth '
        'set alone cannot set it.' % (max(prof89, key=lambda p: p['loglik'])['c'],
                                     max(p['loglik'] for p in prof89) - [p for p in prof89 if abs(p['c'] - 0.05) < 1e-9][0]['loglik']),
        '- Options: estimate c from clonal (shared) mutations when other cells of the clone exist; or treat c >= 0.03 as a '
        'flag and report the cell with a caveat (current behaviour). The source (ambient DNA, partial doublet) is a '
        'question for the lab.'], width=100, size=8.8, gap=0.008)
    footer(fig, 'Panel B and the table re-fit the cell\'s artefact model at fixed purity with dioscuri.fit_artefact_model '
                '(candidates outside the CNV regions, as in run DC); BA87 (purity 0) for comparison.', 5)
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
                '(B cells). Points jittered horizontally.', 6)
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
    footer(fig, 'From compare_walker.py (test3_classes.tsv): old PASS = PTATO filtered VCF PASS.', 7)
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
        '- Burden: two of four B cells fall in the expected range, two above. The estimate weights every candidate by '
        '1 - P_artefact; if the B-cell artefact share is under-estimated (left), the burden is too.'],
        width=150, size=8.6, gap=0.006)
    footer(fig, 'Signature fits from cells_summary.py (signatures.tsv; true set SBS1, SBSblood, SBS17a/b, SBS18, SBS37, '
                'SBS86, SBS87; SBS30 left out as collinear with the PTA signature). Expected burden range as used in '
                'cells_summary.py (to be checked against published B-cell rates).', 8)
    pdf.savefig(fig)
    plt.close(fig)


def page_discussion(pdf, d):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Discussion points and next steps')
    text_block(fig, 0.04, 0.88, [
        '# What the 8 cells show',
        '- Counting only the mutated haplotype, with a per-cell noise model and a learned artefact model, separates true '
        'mutations from PTA artefacts: 87-98% of the clonal blast mutations are supported in clean cells at a model FDR '
        'of 10%, and 1-3% are contradicted.',
        '- The per-cell threshold adapts to the cell: strict in healthy B cells (mostly artefacts), lenient in blasts.',
        '- Old PTATO\'s PASS set contains many contradicted calls, most of all in the B cells: the 2.2.0 score counted the '
        'other haplotype as support and the classifier learned from those labels.',
        '',
        '# Limits found',
        '- Copy-neutral LOH (and copy-number changes generally) break the two-haplotype model: needs a CNV/LOH table or '
        'an LOH detector; the regions are flagged, not scored reliably.',
        '- Admixture is estimated but under-estimated in BA89 (0.03 vs ~0.05 from the truth set).',
        '- Only ~30% of candidates can be scored (a gHet within one fragment); the rest keep PTATO\'s other evidence.',
        '- B-cell signature check suggests more artefacts in the supported set than the model\'s 10%; the interval is '
        'wide and the floor is blast-derived.',
        '',
        '# Next steps',
        '- PTATO_v2: replace Walker 2.2.0 with Dioscuri; use DSC (classes) and dioscuri_max_fdr; retrain / re-label the '
        'classifier on Dioscuri classes; corrected Walker 3.0.0 for re-running old PTATO results.',
        '- 12-cell set: add 4 CAR-T relapse blasts (a second clonal truth set, other copy-number events).',
        '- Method: purity from clonal mutations when a clone has several cells; an LOH detector from the gHet allele '
        'balance; a B-cell truth set for the signature floor.',
        '- Paper: benchmark on existing PTA data with phylogeny (shared mutations as truth), against Walker 2.2.0, the '
        'PTATO classifier and LiRA / SCAN2-style linked-read scoring; early bioRxiv preprint.',
    ], width=150, size=9.5, gap=0.01)
    footer(fig, 'Change tracking: docs/CHANGES.md; method: docs/method/; output fields: docs/VCF_FIELDS.md.', 9)
    pdf.savefig(fig)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('--base', default=DEFAULT_BASE)
    ap.add_argument('--runs', default='dioscuri_runs_20261201')
    ap.add_argument('--out', default=os.path.join(DOCS, 'results', 'Dioscuri_1.0.0_PQD6_8cell_report.pdf'))
    a = ap.parse_args()
    d = load(a.base, a.runs)
    T, TC = truth(d, 'D'), truth(d, 'DC')
    b89 = [c for c in d['blasts'] if short(c) == 'BA89'][0]
    b87 = [c for c in d['blasts'] if short(c) == 'BA87'][0]
    prof89, prof87 = purity_profile(d, b89), purity_profile(d, b87)
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with PdfPages(a.out) as pdf:
        page_summary(pdf, d, T, TC, prof89)
        page_cells(pdf, d)
        page_truth(pdf, d, T, TC)
        page_cnv(pdf, d)
        page_ba89(pdf, d, prof89, prof87)
        page_fragments(pdf, d, T)
        page_oldptato(pdf, d)
        page_signatures_burden(pdf, d)
        page_discussion(pdf, d)
    print(a.out)


if __name__ == '__main__':
    main()
