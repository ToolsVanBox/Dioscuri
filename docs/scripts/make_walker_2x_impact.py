#!/usr/bin/env python3
"""
How local coverage and allelic imbalance drove the Walker 2.2.0 score: model and real data, as one PDF.

    python3 docs/scripts/make_walker_2x_impact.py [--runs DIR] [--signatures TSV] [--cosmic TSV] [--out PDF]

Needs matplotlib, numpy and scipy (scipy only for the signature fit on page 5); imports dioscuri.py and
make_dioscuri_diagrams.py (scoring functions, colours, page helpers).

Data: the Walker side-by-side test on one cell (PQD6GTDBBAE9, 15x; 2026-11-27), default ~/PTATO/walker_side_by_side:
  runs/B_original/Walker/*.walker.txt  A = the Walker 2.2.0 output of old PTATO
  runs/B_legacy/                       B = 2.x formula and read selection, read counting corrected (per-gHet counts)
  runs/C_model_2x_evidence/            C = Dioscuri model on the same reads as B
  runs/D_default/                      D = Dioscuri as PTATO 2.0 runs it (gHet pairs for the genome tracks; DS classes)
Pages:
  1 model: the class each version gives a true mutation and a PTA artefact, over local depth and haplotype balance
  2 along one chromosome: local PTA depth and imbalance, each candidate's reads per haplotype, 2.2.0 vs Dioscuri scores
  3 per gHet, all candidates: 2.x score vs clean REF reads of the other haplotype, at fixed mutated-haplotype evidence
  4 per candidate, the scores 2.2.0 actually wrote: against the other haplotype's depth and share
  5 consequence: artefact share (signature fit) of the 2.2.0 calibration sets and of the Dioscuri DS bands
"""
import argparse
import collections
import math
import os
import re
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))     # docs/scripts
DOCS = os.path.dirname(HERE)                          # docs
ROOT = os.path.dirname(DOCS)                          # the repo (dioscuri.py)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ.setdefault('MPLCONFIGDIR', os.path.join(os.environ.get('TMPDIR', '/tmp'), 'dioscuri_mpl'))

import numpy as np  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import ConnectionPatch, Patch  # noqa: E402

import dioscuri  # noqa: E402
plt.rcParams.update(dioscuri.PLOT_RC)                 # shared publication-style axes
import make_dioscuri_diagrams as mwd  # noqa: E402
from make_dioscuri_diagrams import (INK, INK2, GRID, MUT_EDGE, OTH_EDGE, CLS, title, footer,  # noqa: E402
                                  OLD_TRUE, OLD_FALSE, SUPPORTED, CONTRADICTED)

CLEAN, DISC = MUT_EDGE, '#8e44ad'     # mutated haplotype clean (blue) / with REF fragments (purple, artefact-like)
BQ40 = 80                              # 2.x weight of one read in this BAM (binned base qualities: 40 at both sites)
DEFAULT_BASE = os.path.expanduser('~/PTATO/walker_side_by_side')
TRUE_SET = ('SBS1', 'SBSblood', 'SBS17a', 'SBS17b', 'SBS18', 'SBS37', 'SBS86', 'SBS87')   # dataset set, no SBS30


# --------------------------------------------------------------------------------------------------------- data
def key_of(chrom, pos, ref, alt):
    return (str(chrom), int(pos), ref, alt)


def load_v3(path):
    """Dioscuri txt -> {key: row}; row['ghet_list'] = [(gpos, Ra, Rr, Aa, Ar, o, score or None)]."""
    out, header = {}, None
    with open(path) as f:
        for line in f:
            c = line.rstrip('\n').split('\t')
            if header is None:
                header = c
                continue
            r = dict(zip(header, c))
            r['ws'] = None if r['WS'] == 'NA' else float(r['WS'])
            gl = []
            for d in (r.get('ghets') or '.').split(';'):
                if d in ('', '.'):
                    continue
                pos, cnt, s = d.split(':')
                v = {x[:2]: int(x[2:]) for x in cnt.split(',') if not x.startswith('o')}
                o = int(cnt.split(',')[-1][1:])
                gl.append((int(pos), v['Ra'], v['Rr'], v['Aa'], v['Ar'], o,
                           None if s in ('.', 'qc') else float(s)))      # qc: gHet failed QC (Walker >= 2026-11-30)
            r['ghet_list'] = gl
            for k in ('mut_hap_alt', 'mut_hap_ref', 'other_hap_alt', 'other_hap_ref'):
                r[k] = int(float(r[k])) if r[k] != 'NA' else 0
            out[key_of(r['chrom'], r['pos'], r['ref'], r['alt'])] = r
    return out


def load_v220(path):
    """Walker 2.2.0 txt -> {key: WS}."""
    out = {}
    pat = re.compile(r"Record\(CHROM=(\S+), POS=(\d+), REF=(\S+), ALT=\[(.*)\]\)")
    with open(path) as f:
        for line in f:
            c = line.rstrip('\n').split('\t')
            m = pat.match(c[1])
            out[key_of(m.group(1), m.group(2), m.group(3), m.group(4))] = float(c[2])
    return out


def load_pairs(path):
    """Usable gHet pairs of run D -> [(chrom, mid position, fragments, haplotype counts (h1, h2))]."""
    out = []
    with open(path) as f:
        next(f)
        for line in f:
            c = line.rstrip('\n').split('\t')
            if c[9] != 'usable':
                continue
            rr, ra, ar, aa = (int(x) for x in c[4:8])
            h = (rr, aa) if rr + aa >= ra + ar else (ra, ar)
            out.append((c[1], (int(c[2]) + int(c[3])) // 2, rr + ra + ar + aa, h))
    return out


def load_signatures(path):
    rows = [line.rstrip('\n').split('\t') for line in open(path)]
    names = rows[0][1:]
    chans = [r[0] for r in rows[1:]]
    mat = np.array([[float(v) for v in r[1:]] for r in rows[1:]])
    return chans, {n: mat[:, i] for i, n in enumerate(names)}


def lws(ws):
    return math.log10(1 + ws)


def style(ax, grid_axis='y'):
    if grid_axis:
        ax.grid(axis=grid_axis, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    dioscuri.axis_style(ax)
    ax.tick_params(labelcolor=INK2, labelsize=8.5)


def ws_ticks(ax, top, axis='y'):
    vals = [v for v in (0, 1, 10, 100, 1000, 10000) if lws(v) <= top]
    (ax.set_yticks if axis == 'y' else ax.set_xticks)([lws(v) for v in vals])
    (ax.set_yticklabels if axis == 'y' else ax.set_xticklabels)([str(v) for v in vals])


def legend_handles(items, fig, x, y, step=0.16):
    for lab, col, kind in items:
        if kind == 'dot':
            fig.lines.append(plt.Line2D([x + 0.006], [y], marker='o', ms=7, color=col, mec='white', mew=1,
                                        transform=fig.transFigure))
        else:
            fig.patches.append(plt.Rectangle((x, y - 0.008), 0.014, 0.016, color=col, transform=fig.transFigure))
        fig.text(x + 0.02, y, lab, fontsize=9, color=INK, va='center')
        x += step


# ----------------------------------------------------------------------------------------------- page 1: model
def page_model(pdf):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'Walker 2.2.0 - support came from depth and from the haplotype without the variant',
          'Class of one site by local depth (linked fragments, both haplotypes) and haplotype balance (share of '
          'those fragments on the haplotype that carries the variant). Expected fragment counts.')
    ns = np.linspace(2, 40, 153)
    hs = np.linspace(0.05, 0.95, 91)
    cmap = ListedColormap([CLS['contradicted'], CLS['intermediate'], CLS['supported']])
    sites = [('True mutation: ALT on every copy of its haplotype', lambda m: (m, 0.0)),
             ('PTA artefact on half of its haplotype\'s copies', lambda m: (m / 2, m / 2)),
             ('PTA artefact on three quarters of its haplotype\'s copies', lambda m: (0.75 * m, 0.25 * m))]
    versions = [('Walker 2.2.0', mwd.ws_old, OLD_TRUE, OLD_FALSE),
                ('Dioscuri', mwd.ws_new, SUPPORTED, CONTRADICTED)]
    for col, (ver, _, _, _) in enumerate(versions):
        fig.text(0.07 + col * 0.36, 0.865, ver, fontsize=13, weight='bold', color=INK)
    ph, top0, step = 0.2, 0.62, 0.265
    for row, (site, ev) in enumerate(sites):
        fig.text(0.07, top0 + ph + 0.012 - row * step, site, fontsize=10, weight='bold', color=INK2)
        for col, (ver, f, hi, lo) in enumerate(versions):
            grid = np.zeros((len(hs), len(ns)))
            for i, h in enumerate(hs):
                for j, n in enumerate(ns):
                    m_alt, m_ref = ev(n * h)
                    ws = f(m_alt, m_ref, 0, n * (1 - h))
                    grid[i, j] = 0 if ws < lo else (2 if ws >= hi else 1)
            ax = fig.add_axes([0.07 + col * 0.36, top0 - row * step, 0.3, ph])
            ax.imshow(grid, origin='lower', aspect='auto', cmap=cmap, vmin=0, vmax=2,
                      extent=(ns[0], ns[-1], hs[0], hs[-1]), interpolation='nearest')
            ax.axhline(0.5, color=INK2, lw=0.8, ls=':')
            ax.text(39.5, 0.51, 'balanced', fontsize=7.5, color=INK2, ha='right', va='bottom')
            ax.text(39.5, 0.07, 'other haplotype over-amplified', fontsize=7.5, color=INK2, ha='right', va='bottom')
            ax.text(39.5, 0.93, 'mutated haplotype over-amplified', fontsize=7.5, color=INK2, ha='right', va='top')
            ax.set_xlim(ns[0], ns[-1])
            ax.set_ylim(hs[0], hs[-1])
            ax.set_yticks([0.1, 0.3, 0.5, 0.7, 0.9])
            style(ax, None)
            if col == 0:
                ax.set_ylabel('Share on the\nmutated haplotype', fontsize=9, color=INK)
            if row == len(sites) - 1:
                ax.set_xlabel('Linked fragments at the site (both haplotypes)', fontsize=9.5, color=INK)
            # worked example: 20 fragments, 30% on the mutated haplotype
            m_alt, m_ref = ev(20 * 0.3)
            ws = f(m_alt, m_ref, 0, 20 * 0.7)
            ax.plot(20, 0.3, 'o', ms=6, color=INK, mec='white', mew=1.2)
            ax.annotate('20 fragments, 30%%: %s %s' % ('WS' if '2.2.0' in ver else 'DS', fmt_ws(ws)), xy=(20, 0.3), xytext=(22, 0.24), fontsize=8,
                        color=INK, va='center', arrowprops=dict(arrowstyle='-', color=INK2, lw=0.6))
    # class legend, per version
    fig.text(0.79, 0.82, 'Classes', fontsize=10.5, weight='bold', color=INK)
    for i, (lab, c) in enumerate([('2.2.0: "true" set (WS >= %g)\nDioscuri: DS >= %g (fixed reference)' % (OLD_TRUE, SUPPORTED),
                                   'supported'),
                                  ('in between', 'intermediate'),
                                  ('2.2.0: "false" set (WS < %g)\nDioscuri: contradicted (DS < %g)' % (OLD_FALSE,
                                                                                                    CONTRADICTED),
                                   'contradicted')]):
        y = 0.77 - i * 0.06
        fig.patches.append(plt.Rectangle((0.79, y - 0.012), 0.016, 0.024, color=CLS[c], transform=fig.transFigure))
        fig.text(0.812, y, lab, fontsize=8.8, color=INK, va='center', linespacing=1.3)
    fig.text(0.79, 0.57,
             'Read it like this\n\n'
             '2.2.0, true mutation: the class depends only on\nthe total depth. The share on the mutated\n'
             'haplotype does not matter, because REF reads\nof the other haplotype count as support.\n\n'
             '2.2.0, artefacts: the more PTA amplified the\nother haplotype, the more likely the artefact\n'
             'lands in the "true" set. An artefact on three\nquarters of its copies needs only ~60% of the\n'
             'reads on the other haplotype.\n\n'
             'Dioscuri: only the mutated haplotype counts. Both\nartefacts are contradicted wherever REF\n'
             'fragments show up on their haplotype; the true\nmutation needs about 4 clean fragments on its\n'
             'own haplotype, wherever the rest of the depth is.',
             fontsize=9, color=INK, va='top', linespacing=1.4)
    fig.text(0.79, 0.21, 'Cut-offs. 2.2.0: WS >= %g / < %g are the "true" /\n"false" labels old PTATO calibrated its '
                          'PTAprob\ncut-off on. Dioscuri: DS < %g is its contradicted\nclass; DS >= %g (P(artefact) <= 0.1 at '
                          'equal\npriors) is a fixed reference so that one picture\nserves every cell. Dioscuri 1.0.0 sets '
                          '"supported"\nper cell (expected FDR <= 0.1); DS >= %g is only\nits fallback without an artefact '
                          'model.' % (OLD_TRUE, OLD_FALSE, CONTRADICTED, SUPPORTED, SUPPORTED),
             fontsize=8.3, color=INK, va='top', linespacing=1.35)
    footer(fig, '2.2.0: dioscuri.ws_legacy, base quality 37 at both sites (74 per read); Dioscuri: dioscuri.ds_haplotype, '
                'ε = %g, artefact fraction φ = 0.5. Thresholds: ptatoCutoff.R defaults for 2.2.0; Dioscuri as in the note.'
                % mwd.EPS)
    pdf.savefig(fig)
    plt.close(fig)


def fmt_ws(ws):
    return '%.0f' % ws if ws >= 100 else ('%.1f' % ws if ws >= 1 else '%.2f' % ws)


# ------------------------------------------------------------------------------------ page 2: along a chromosome
def binned_tracks(pairs, chrom, bin_bp):
    """Per bin: median fragments per usable gHet pair, and excess major-haplotype share (observed - expected if the
    two haplotypes were amplified equally, binomial), pairs with >= 6 fragments."""
    by = collections.defaultdict(list)
    for c, pos, n, h in pairs:
        if c == chrom:
            by[pos // bin_bp].append((n, h))
    xs, depth, excess = [], [], []
    for b in sorted(by):
        v = by[b]
        if len(v) < 20:
            continue
        xs.append((b + 0.5) * bin_bp / 1e6)
        depth.append(statistics.median(n for n, _ in v))
        big = [(sum(h), max(h)) for n, h in v if sum(h) >= 6]
        if len(big) >= 10:
            obs = sum(mx / t for t, mx in big) / len(big)
            exp = sum(expected_major(t) for t, _ in big) / len(big)
            excess.append(obs - exp)
        else:
            excess.append(float('nan'))
    return xs, depth, excess


_EXP = {}


def expected_major(n):
    """E[max(X, n - X) / n] for X ~ Binomial(n, 0.5)."""
    if n not in _EXP:
        _EXP[n] = sum(math.comb(n, k) * max(k, n - k) for k in range(n + 1)) / (n * 2 ** n)
    return _EXP[n]


def page_chromosome(pdf, chrom, A, C, pairs):
    keys = sorted((k for k in C if k[0] == chrom and C[k]['ws'] is not None and k in A), key=lambda k: k[1])
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'Along chromosome %s: the 2.2.0 score tracked local depth, not the evidence on the mutated haplotype'
          % chrom,
          'Cell PQD6GTDBBAE9 (15x). Top: PTA amplification along the chromosome. Below: every candidate scored by '
          'both versions, in genome order, with the same reads (2.2.0 read selection).')
    xs, depth, excess = binned_tracks(pairs, chrom, 2_000_000)
    clen = max(k[1] for k in keys) / 1e6 if keys else 1
    clen = max(clen, max(xs) if xs else 1)
    ax_d = fig.add_axes([0.07, 0.74, 0.86, 0.1])
    ax_d.plot(xs, depth, color=INK, lw=1.2)
    ax_d.set_ylabel('Fragments per\ngHet pair', fontsize=8.5, color=INK)
    style(ax_d)
    ax_d.set_xlim(0, clen)
    ax_d.tick_params(labelbottom=False)
    ax_i = fig.add_axes([0.07, 0.63, 0.86, 0.09])
    ax_i.plot(xs, excess, color=OTH_EDGE, lw=1.2)
    ax_i.axhline(0, color=INK2, lw=0.6, ls=':')
    ax_i.set_ylabel('Haplotype\nimbalance', fontsize=8.5, color=INK)
    ax_i.set_xlim(0, clen)
    finite = [v for v in excess if v == v]
    ax_i.set_ylim(min(finite + [0]) - 0.05, max(finite + [0]) + 0.02)
    style(ax_i)
    ax_i.set_xlabel('Position on chromosome %s (Mb; 2 Mb bins; ticks: candidates)' % chrom, fontsize=8.5,
                    color=INK2, labelpad=2)
    for k in keys:
        ax_i.plot([k[1] / 1e6] * 2, [0, 0.14], color=INK, lw=0.8, transform=ax_i.get_xaxis_transform())
    n = len(keys)
    idx = np.arange(n)
    mut_alt = np.array([C[k]['mut_hap_alt'] for k in keys])
    mut_ref = np.array([C[k]['mut_hap_ref'] for k in keys])
    oth = np.array([C[k]['other_hap_alt'] + C[k]['other_hap_ref'] for k in keys])
    disc = mut_ref > 0
    ax_r = fig.add_axes([0.07, 0.385, 0.86, 0.175])
    ax_r.bar(idx, mut_alt, color=CLEAN, width=0.7, label='ALT, mutated haplotype')
    ax_r.bar(idx, mut_ref, bottom=mut_alt, color=DISC, width=0.7, label='REF, mutated haplotype')
    ax_r.bar(idx, -oth, color=OTH_EDGE, width=0.7, label='other haplotype')
    ax_r.axhline(0, color=INK2, lw=0.6)
    ax_r.set_xlim(-0.7, n - 0.3)
    ax_r.set_ylabel('Reads\n(down: other haplotype)', fontsize=8.5, color=INK)
    yl = ax_r.get_ylim()
    ax_r.set_yticks([t for t in ax_r.get_yticks() if yl[0] <= t <= yl[1]])
    ax_r.set_yticklabels(['%d' % abs(t) for t in ax_r.get_yticks()])
    style(ax_r)
    ax_r.tick_params(labelbottom=False)
    for i, k in enumerate(keys):   # connectors from the genome position to the candidate's slot
        fig.add_artist(ConnectionPatch(xyA=(k[1] / 1e6, ax_i.get_ylim()[0]), coordsA=ax_i.transData,
                                       xyB=(i, yl[1]), coordsB=ax_r.transData, color='#bdbdbd', lw=0.5))
    a_ws = np.array([lws(A[k]) for k in keys])
    c_ws = np.array([lws(C[k]['ws']) for k in keys])
    for row, (vals, hi, lo, lab) in enumerate([(a_ws, OLD_TRUE, OLD_FALSE, 'Walker 2.2.0 WS\n(as written by PTATO 1)'),
                                               (c_ws, SUPPORTED, CONTRADICTED, 'Dioscuri DS\n(same reads)')]):
        ax = fig.add_axes([0.07, 0.25 - row * 0.125, 0.86, 0.105])
        top = max(vals.max() * 1.1, lws(hi) * 1.15)
        ax.axhspan(lws(hi), top, color=CLS['supported'], alpha=0.45, lw=0)
        ax.axhspan(0, lws(lo), color=CLS['contradicted'], alpha=0.6, lw=0)
        for i in idx:
            ax.plot([i, i], [0, vals[i]], color='#cfcfcf', lw=0.8, zorder=1)
        ax.scatter(idx[~disc], vals[~disc], s=30, color=CLEAN, edgecolor='white', lw=0.8, zorder=3)
        ax.scatter(idx[disc], vals[disc], s=30, color=DISC, edgecolor='white', lw=0.8, zorder=3)
        ax.set_xlim(-0.7, n - 0.3)
        ax.set_ylim(0, top)
        ws_ticks(ax, top)
        ax.set_ylabel(lab, fontsize=8.5, color=INK)
        style(ax)
        ax.set_xticks(idx)
        ax.set_xticklabels(['%.0f' % (k[1] / 1e6) for k in keys] if row == 1 else [], fontsize=6.5, rotation=90)
        if row == 1:
            ax.set_xlabel('Candidate position (Mb)', fontsize=8.5, color=INK2, labelpad=2)
    legend_handles([('ALT on the mutated haplotype', CLEAN, 'box'), ('REF on the mutated haplotype', DISC, 'box'),
                    ('reads of the other haplotype', OTH_EDGE, 'box'),
                    ('candidate: mutated haplotype clean', CLEAN, 'dot'),
                    ('candidate: REF on the mutated haplotype (artefact-like)', DISC, 'dot')],
                   fig, 0.07, 0.875, step=0.17)
    n_disc_true = int(sum(1 for i in idx if disc[i] and a_ws[i] >= lws(OLD_TRUE)))
    footer(fig, 'Haplotype imbalance = mean share of the more covered haplotype in gHet pairs with >= 6 fragments, '
                'minus its expectation for equal amplification (run D: MAPQ/BQ 20, mates).\nReads per haplotype: '
                'run C (2.2.0 read selection, gHets het in the cell). On this chromosome %d of %d artefact-like '
                'candidates were in the 2.2.0 "true" set.' % (n_disc_true, int(disc.sum())))
    pdf.savefig(fig)
    plt.close(fig)


# ------------------------------------------------------------------------------------ page 3: per gHet, real data
def ghet_rows(B, C):
    """Per gHet with >= 1 ALT read: (mutated ALT, mutated REF, other REF, 2.x score, Dioscuri score)."""
    out = []
    for k, b in B.items():
        c = C.get(k)
        if c is None:
            continue
        cg = {g[0]: g for g in c['ghet_list']}
        for pos, ra, rr, aa, ar, o, s in b['ghet_list']:
            if ra + aa == 0 or s is None or pos not in cg or cg[pos][6] is None:   # incl. gHets that failed QC
                continue
            (ma, mr), (oa, orf) = dioscuri.mutated_haplotype(ra, rr, aa, ar)
            out.append((ma, mr, orf, s, cg[pos][6]))
    return out


def page_ghets(pdf, rows):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'Real data, per gHet: the 2.x score rose with reads of the other haplotype; Dioscuri did not',
          'All candidates of PQD6GTDBBAE9 with a linked gHet. Columns: ALT reads on the mutated haplotype. Points: '
          'one gHet. x: clean REF reads of the other haplotype.')
    groups = [(1, '1 ALT read'), (2, '2 ALT reads'), (3, '3 ALT reads'), (4, '4 or more ALT reads')]
    xmax = 12
    rng = np.random.default_rng(7)
    for col, (a, lab) in enumerate(groups):
        sel = [r for r in rows if (r[0] == a if a < 4 else r[0] >= 4)]
        for row, (si, name, hi, lo) in enumerate([(3, 'Walker 2.x score', OLD_TRUE, OLD_FALSE),
                                                  (4, 'Dioscuri DS', SUPPORTED, CONTRADICTED)]):
            ax = fig.add_axes([0.07 + col * 0.225, 0.5 - row * 0.38, 0.19, 0.3])
            top = 4.3 if row == 0 else 2.0
            ax.axhspan(lws(hi), top, color=CLS['supported'], alpha=0.45, lw=0)
            ax.axhspan(0, lws(lo), color=CLS['contradicted'], alpha=0.6, lw=0)
            for disc, colr in ((False, CLEAN), (True, DISC)):
                pts = [r for r in sel if (r[1] > 0) == disc]
                x = np.array([min(r[2], xmax) for r in pts], float) + rng.uniform(-0.25, 0.25, len(pts))
                y = np.array([lws(r[si]) for r in pts])
                ax.scatter(x, y, s=14, color=colr, alpha=0.55, edgecolor='none', zorder=2)
                if disc:          # mostly 0 with a few high values: a median line would mislead
                    continue
                med_x, med_y = [], []
                for xv in range(0, xmax + 1):
                    v = [lws(r[si]) for r in pts if min(r[2], xmax) == xv]
                    if len(v) >= 3:
                        med_x.append(xv)
                        med_y.append(statistics.median(v))
                ax.plot(med_x, med_y, color=colr, lw=2, zorder=3)
            if row == 0:          # the 2.x formula for a clean mutated haplotype, base quality 40 at both sites
                xs = np.arange(0, xmax + 1)
                ax.plot(xs, [lws(dioscuri.ws_legacy((a + o) * BQ40, 0)) for o in xs], color=INK2, lw=1, ls='--',
                        zorder=4)
            ax.set_xlim(-0.6, xmax + 0.6)
            ax.set_ylim(0, top)
            ws_ticks(ax, top)
            style(ax)
            if row == 0:
                ax.set_title('%s (n = %d gHets)' % (lab, len(sel)), fontsize=10.5, weight='bold', color=INK,
                             loc='left')
            if col == 0:
                ax.set_ylabel(name + ('\n(WS, log scale)' if row == 0 else '\n(log scale)'), fontsize=9.5, color=INK)
            if row == 1:
                ax.set_xlabel('REF reads of the other haplotype (%d = %d+)' % (xmax, xmax), fontsize=9, color=INK)
    legend_handles([('mutated haplotype clean (points, median line)', CLEAN, 'dot'),
                    ('REF on the mutated haplotype (artefact-like; points only)', DISC, 'dot')], fig, 0.07, 0.86,
                   step=0.26)
    fig.lines.append(plt.Line2D([0.6, 0.625], [0.86, 0.86], color=INK2, lw=1, ls='--', transform=fig.transFigure))
    fig.text(0.63, 0.86, '2.x formula, clean reads, base quality 40 at both sites', fontsize=9, color=INK,
             va='center')
    footer(fig, 'Counts and 2.x scores: run B (2.2.0 formula and read selection; reproduces 464 of 465 2.2.0 scores '
                'from 2.2.0\'s own read lists, with reads counted once). Dioscuri: run C, same reads, ε per cell, no '
                'pooling. Median lines where >= 3 gHets.\nShaded: 2.2.0 "true"/"false" sets (WS >= 1000 / < 1); '
                'Dioscuri DS >= 10 (fixed reference) / DS < 1 (contradicted).')
    pdf.savefig(fig)
    plt.close(fig)


# ------------------------------------------------------------------------------- page 4: per candidate, 2.2.0 output
def page_candidates(pdf, A, C):
    keys = [k for k in C if C[k]['ws'] is not None and k in A and C[k]['mut_hap_alt'] > 0]
    oth = np.array([C[k]['other_hap_alt'] + C[k]['other_hap_ref'] for k in keys])
    mut = np.array([C[k]['mut_hap_alt'] + C[k]['mut_hap_ref'] for k in keys])
    disc = np.array([C[k]['mut_hap_ref'] > 0 for k in keys])
    a_ws = np.array([lws(A[k]) for k in keys])
    share = oth / (oth + mut)
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'The scores 2.2.0 actually wrote: higher with more, and relatively more, reads of the other haplotype',
          'Every candidate scored by Walker 2.2.0 in old PTATO for PQD6GTDBBAE9 (y). Reads per haplotype from the '
          'same reads (run C).')
    rng = np.random.default_rng(3)
    top = max(a_ws.max() * 1.05, 4.2)
    for i, (x, xl) in enumerate([(np.minimum(oth, 30) + rng.uniform(-0.3, 0.3, len(oth)),
                                  'Reads of the other haplotype (30 = 30+)'),
                                 (share, 'Share of linked reads on the other haplotype')]):
        ax = fig.add_axes([0.07 + i * 0.31, 0.2, 0.26, 0.58])
        ax.axhspan(lws(OLD_TRUE), top, color=CLS['supported'], alpha=0.45, lw=0)
        ax.axhspan(0, lws(OLD_FALSE), color=CLS['contradicted'], alpha=0.6, lw=0)
        ax.scatter(x[~disc], a_ws[~disc], s=18, color=CLEAN, alpha=0.7, edgecolor='none')
        ax.scatter(x[disc], a_ws[disc], s=18, color=DISC, alpha=0.7, edgecolor='none')
        ax.set_ylim(0, top)
        ws_ticks(ax, top)
        style(ax)
        ax.set_xlabel(xl, fontsize=9.5, color=INK)
        if i == 0:
            ax.set_ylabel('Walker 2.2.0 WS (log scale)', fontsize=9.5, color=INK)
        ax.text(0.98, 0.985, '"true" set (WS >= %g)' % OLD_TRUE, transform=ax.transAxes, fontsize=8, color=INK2,
                ha='right', va='top')
    # bars: share of candidates in the 2.2.0 "true" set by depth of the other haplotype
    ax = fig.add_axes([0.71, 0.2, 0.25, 0.58])
    bins = [(0, 2, '0-2'), (3, 5, '3-5'), (6, 10, '6-10'), (11, 10 ** 6, '11+')]
    w = 0.38
    for j, (dflag, colr, lab) in enumerate([(False, CLEAN, 'mutated haplotype clean'),
                                            (True, DISC, 'REF on the mutated haplotype')]):
        for b, (lo, hi, _) in enumerate(bins):
            sel = (oth >= lo) & (oth <= hi) & (disc == dflag)
            nsel = int(sel.sum())
            frac = float((a_ws[sel] >= lws(OLD_TRUE)).mean()) if nsel else 0
            x = b + (j - 0.5) * w
            ax.bar(x, frac, width=w * 0.92, color=colr)
            ax.text(x, frac + 0.015, 'n=%d' % nsel, fontsize=7.5, color=INK2, ha='center', va='bottom')
    ax.set_xticks(range(len(bins)))
    ax.set_xticklabels([b[2] for b in bins])
    ax.set_ylim(0, 1.05)
    ax.set_xlabel('Reads of the other haplotype', fontsize=9.5, color=INK)
    ax.set_ylabel('Share in the 2.2.0 "true" set (WS >= %g)' % OLD_TRUE, fontsize=9.5, color=INK)
    style(ax)
    legend_handles([('mutated haplotype clean', CLEAN, 'dot'),
                    ('REF on the mutated haplotype (artefact-like)', DISC, 'dot')], fig, 0.07, 0.86, step=0.2)
    n_d = int(disc.sum())
    n_dt = int((disc & (a_ws >= lws(OLD_TRUE))).sum())
    rho_c = spearman(oth[~disc], a_ws[~disc])
    fig.text(0.07, 0.075,
             '%d of %d artefact-like candidates (REF reads on the mutated haplotype) were in the 2.2.0 "true" set. '
             'Among candidates with a clean mutated haplotype,\nthe 2.2.0 score rose with the reads of the other '
             'haplotype (Spearman %.2f), although those reads cannot tell a mutation from an artefact.'
             % (n_dt, n_d, rho_c), fontsize=9.5, color=INK, linespacing=1.5)
    footer(fig, 'y: the WS in the 2.2.0 txt of old PTATO (run A). x and colour: run C (the 2.2.0 read selection, '
                'reads counted once). One REF read on the mutated haplotype can be background noise, so '
                '"artefact-like" is a tendency, not a verdict.')
    pdf.savefig(fig)
    plt.close(fig)


def spearman(x, y):
    def ranks(v):
        order = np.argsort(v, kind='mergesort')
        r = np.empty(len(v))
        r[order] = np.arange(len(v))
        vs = np.asarray(v)[order]
        i = 0
        while i < len(v):          # average ties
            j = i
            while j + 1 < len(v) and vs[j + 1] == vs[i]:
                j += 1
            r[order[i:j + 1]] = (i + j) / 2
            i = j + 1
        return r
    if len(x) < 3:
        return float('nan')
    return float(np.corrcoef(ranks(x), ranks(y))[0, 1])


# ------------------------------------------------------------------------------- page 5: artefact share by class
def artefact_share(rows, chans, art, true_sigs, n_boot=300, seed=1):
    from scipy.optimize import nnls
    idx = {c: i for i, c in enumerate(chans)}
    M = np.column_stack([art] + true_sigs)

    def fit(sample):
        v = np.zeros(96)
        for r in sample:
            v[idx[r]] += 1
        w, _ = nnls(M, v / v.sum())
        return w[0] / w.sum() if w.sum() > 0 else float('nan')
    est = fit(rows)
    rng = np.random.default_rng(seed)
    boot = [fit([rows[i] for i in rng.integers(0, len(rows), len(rows))]) for _ in range(n_boot)]
    return est, np.percentile(boot, 5), np.percentile(boot, 95)


def page_signatures(pdf, A, D, chans, sigs, cosmic, art_name):
    idx = set(chans)
    ctx = {k: r['context'] for k, r in D.items() if r['type'] == 'SNV' and r['context'] in idx}
    art = sigs[art_name]
    true_names = list(TRUE_SET)
    true_sigs = [cosmic[n] for n in true_names]
    groups = []
    for lab, lo, hi in (('WS < 1\n"false" set', 0, OLD_FALSE), ('1 - 1000', OLD_FALSE, OLD_TRUE),
                        ('WS >= 1000\n"true" set', OLD_TRUE, float('inf'))):
        groups.append(('2.2.0', lab, [ctx[k] for k, w in A.items() if k in ctx and lo <= w < hi]))
    for lab, lo, hi in (('< 1', 0, 1), ('1 - 3', 1, 3), ('3 - 10', 3, 10), ('10 - 20', 10, 20), ('>= 20', 20, 1e18)):
        groups.append(('Dioscuri', lab, [ctx[k] for k, r in D.items() if k in ctx and r['ws'] is not None
                                      and lo <= r['ws'] < hi]))
    groups.append(('Dioscuri', 'unscored', [ctx[k] for k, r in D.items() if k in ctx and r['ws'] is None]))
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'Consequence: the 2.2.0 "true" set was mostly artefact-like - and so is Dioscuri below DS ~20',
          'Share of the mutation profile explained by the PTA artefact signature (%s) rather than by the signatures '
          'used for this dataset (%s). Bars: estimate; whiskers: bootstrap 90%%.' % (art_name, ', '.join(TRUE_SET)))
    ax = fig.add_axes([0.07, 0.24, 0.6, 0.56])
    xs, lbls = [], []
    x, prev = 0, None
    for ver, lab, rows in groups:
        if not rows:
            continue
        if prev is not None and ver != prev:
            x += 0.8                      # gap between the 2.2.0 and the Dioscuri groups
        prev = ver
        est, lo, hi = artefact_share(rows, chans, art, true_sigs)
        print('signature share %s %s: n=%d %.2f (%.2f-%.2f)' % (ver, lab.replace(chr(10), ' '), len(rows), est, lo, hi))
        colr = '#9e9e9e' if ver == '2.2.0' else MUT_EDGE
        ax.bar(x, est, width=0.7, color=colr)
        ax.plot([x, x], [lo, hi], color=INK, lw=1)
        ax.text(x, max(hi, est) + 0.02, 'n=%d' % len(rows), fontsize=8, color=INK2, ha='center', va='bottom')
        xs.append(x)
        lbls.append(lab)
        x += 1
    ax.set_xticks(xs)
    ax.set_xticklabels(lbls, fontsize=8.5)
    ax.set_ylim(0, 1.12)
    ax.set_ylabel('Artefact share of the profile', fontsize=9.5, color=INK)
    style(ax)
    ax.text(1, 1.1, 'Walker 2.2.0 classes (old PTATO)', fontsize=9.5, weight='bold', color=INK, ha='center')
    ax.text(6.3, 1.1, 'Dioscuri DS bands (run D)', fontsize=9.5, weight='bold', color=MUT_EDGE, ha='center')
    # profiles of the 2.2.0 "true" set and the Dioscuri DS >= 20 band
    pr = [('2.2.0 "true" set (WS >= 1000)', groups[2][2]), ('Dioscuri, DS >= 20', groups[7][2])]
    cols96 = ['#1ebff0', '#050708', '#e62725', '#cbcacb', '#a1cf64', '#edc8c5']
    for i, (lab, rows) in enumerate(pr):
        a2 = fig.add_axes([0.72, 0.56 - i * 0.3, 0.25, 0.22])
        v = np.zeros(96)
        ci = {c: j for j, c in enumerate(chans)}
        for r in rows:
            v[ci[r]] += 1
        v = v / max(v.sum(), 1)
        a2.bar(range(96), v, color=[cols96[j // 16] for j in range(96)], width=0.8)
        a2.set_xticks([8 + 16 * j for j in range(6)])
        a2.set_xticklabels(['C>A', 'C>G', 'C>T', 'T>A', 'T>C', 'T>G'], fontsize=8)
        a2.set_xlim(-1, 96)
        a2.set_title('%s, n = %d' % (lab, len(rows)), fontsize=9.5, color=INK, loc='left')
        style(a2)
    fig.text(0.07, 0.1,
             'Reading: below DS ~20 the Dioscuri bands are about as artefact-like as the 2.2.0 "true" set, because with '
             'φ = 0.5 and equal priors 4 clean fragments\nalready give DS 10, while artefacts that sit on most of '
             'their haplotype\'s copies are common in PTA. Only DS >= 20 (about 7+ clean fragments) is clearly less '
             'artefact-like.\nThis finding (fixed DS bands, before the artefact model) led to Dioscuri 1.0.0\'s learned '
             'artefact model and per-cell FDR classes; see docs/results/Dioscuri_1.0.0_PQD6_8cell_report.pdf.',
             fontsize=9.5, color=INK, linespacing=1.5)
    footer(fig, 'NNLS fit of each group\'s 96-channel profile to [%s + the dataset signatures]; SBS30 left out '
                '(cosine 0.89 with PTA_schweigkofler). Indicative only (one cell, small groups; depends on the artefact '
                'signature chosen). SNVs only.' % art_name)
    pdf.savefig(fig)
    plt.close(fig)


# ------------------------------------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', default=os.path.join(DEFAULT_BASE, 'analysis', 'runs'))
    ap.add_argument('--cell', default='PQD6GTDBBAE9')
    ap.add_argument('--old-txt', default=None, help='Walker 2.2.0 txt (default: runs/B_original/Walker/*<cell>*.txt)')
    ap.add_argument('--signatures', default=os.path.join(DEFAULT_BASE, 'extra_signatures.tsv'))
    ap.add_argument('--cosmic', default=os.path.join(DEFAULT_BASE, 'signatures_PQD6.tsv'),
                    help='TSV with the true-mutation signatures (TRUE_SET columns)')
    ap.add_argument('--artefact-signature', default='PTA_schweigkofler')
    ap.add_argument('--chrom', default=None, help='chromosome for page 2 (default: the one with most candidates)')
    ap.add_argument('--out', default=os.path.join(DOCS, 'walker_2.2.0', 'Walker_2.2.0_coverage_imbalance.pdf'))
    a = ap.parse_args()

    old = a.old_txt
    if old is None:
        d = os.path.join(a.runs, 'B_original', 'Walker')
        old = os.path.join(d, next(f for f in sorted(os.listdir(d)) if a.cell in f and f.endswith('.walker.txt')))
    A = load_v220(old)
    B = load_v3(os.path.join(a.runs, 'B_legacy', a.cell + '.walker.txt'))
    C = load_v3(os.path.join(a.runs, 'C_model_2x_evidence', a.cell + '.walker.txt'))
    D = load_v3(os.path.join(a.runs, 'D_default', a.cell + '.walker.txt'))
    pairs = load_pairs(os.path.join(a.runs, 'D_default', a.cell + '.walker.pairs.txt'))
    chans, sigs = load_signatures(a.signatures)
    chans2, cosmic = load_signatures(a.cosmic)
    if chans2 != chans:
        sys.exit('channel order differs between %s and %s' % (a.signatures, a.cosmic))
    chrom = a.chrom or collections.Counter(k[0] for k in C if C[k]['ws'] is not None and k in A).most_common(1)[0][0]
    with PdfPages(a.out) as pdf:
        page_model(pdf)
        page_chromosome(pdf, chrom, A, C, pairs)
        page_ghets(pdf, ghet_rows(B, C))
        page_candidates(pdf, A, C)
        page_signatures(pdf, A, D, chans, sigs, cosmic, a.artefact_signature)
    print(a.out)


if __name__ == '__main__':
    main()
