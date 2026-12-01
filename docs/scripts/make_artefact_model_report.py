#!/usr/bin/env python3
"""
The learned PTA artefact model of Dioscuri 1.0.0 (2026-12-01): why it is needed, what it does, how it compares with
mutational signatures, and what it changes for the burden. One PDF from a finished Walker run.

    python3 docs/scripts/make_artefact_model_report.py [--run DIR] [--cell CELL] [--out PDF]

Needs matplotlib, numpy, scipy (signature bootstrap); imports dioscuri.py and make_noise_model_report.py (re-scoring of
run D with the noise model, as in Dioscuri_1.0.0_noise_model.pdf; the run was made before the artefact model existed,
so candidates are re-scored from the counts in its txt - exact for single-block candidates, ~1% approximated).
"""
import argparse
import collections
import math
import os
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
from matplotlib.patches import FancyBboxPatch, Rectangle  # noqa: E402
from scipy.optimize import nnls  # noqa: E402

import dioscuri  # noqa: E402
import make_noise_model_report as mnr  # noqa: E402
import make_walker_2x_impact as imp  # noqa: E402
from make_dioscuri_diagrams import INK, INK2, GRID, MUT_FILL, MUT_EDGE, title, footer, canvas, base  # noqa: E402

DEFAULT_BASE = os.path.expanduser('~/PTATO/walker_side_by_side')
CLS_COL = mnr.CLS_COL
MODEL, SIGC, WSC = '#1b9e77', '#7570b3', '#7f7f7f'
TRUE_SET = ('SBS1', 'SBSblood', 'SBS17a', 'SBS17b', 'SBS18', 'SBS37', 'SBS86', 'SBS87')
BANDS = dioscuri.POSTERIOR_BANDS


def style(ax, grid='y'):
    imp.style(ax, grid)


def panel_title(ax, text):
    ax.set_title(text, fontsize=11, weight='bold', loc='left', color=INK)


# ------------------------------------------------------------------------------------------------------- data
def prepare(run, cell):
    cfg = {'epsilon': 'auto', 'epsilon_min': 1e-4, 'epsilon_max': 0.2, 'epsilon_min_fragments': 4,
           'epsilon_min_pairs': 100, 'epsilon_max_pair_discordance': 0.3, 'epsilon_fixed': 0.001,
           'noise_model': 'mixture', 'no_ghet_qc': False, 'ghet_qc_min_pairs': 3, 'ghet_qc_pair_discordance': 0.05,
           'ghet_qc_bad_share': 0.5, 'artefact_fraction': 0.5, 'artefact_model_min_candidates': 50,
           'max_fdr': 0.1, 'max_call_p': 0.5, 'purity': None, 'cnv': {}, 'qc_ds_low': 1.0, 'qc_ds_high': 10.0, 'burden_min_c': 5, 'burden_max_c': 30}
    pairs = mnr.load_pairs(os.path.join(run, cell + '.walker.pairs.txt'))
    eps_res = dioscuri.estimate_epsilon(pairs, cfg)
    nz = dioscuri.estimate_noise(pairs, cfg, eps_res)
    rows = mnr.rescore(mnr.load_txt(os.path.join(run, cell + '.walker.txt')), nz)
    qrows = []
    for r in rows:
        r['block_counts'] = [tuple(r['counts']) + (r['noise_w'],)] if r.get('counts') else []
        qrows.append((r['chrom'], r['pos'], r))
    models = dioscuri.estimate_artefact_model(cfg, qrows, nz)
    dioscuri.apply_artefact_model(qrows, nz, models, cfg)
    burden = None
    bpath = os.path.join(run, cell + '.walker.burden.txt')
    qc_old = mnr.load_qc(os.path.join(run, cell + '.walker.qc.tsv'))
    if os.path.exists(bpath):
        power = collections.Counter()
        with open(bpath) as f:
            next(f)
            for line in f:
                c = line.split('\t')
                power[int(c[1])] = int(c[3])
        info = (int(qc_old['burden_blocks']), int(qc_old['burden_sampled_bp']), int(qc_old['burden_autosomal_bp']))
        burden = dioscuri.estimate_burden(cfg, cell, qrows, power, info, nz, pairs, models)
    return cfg, nz, rows, models, burden


def snv_candidates(rows):
    return [r for r in rows if r['kind'] == 'SNV' and r['candidate'] and r.get('P_artefact') is not None]


class SigFit:
    def __init__(self, path):
        self.sigs = dict(dioscuri.load_signatures(path, []))
        self.idx = {c: i for i, c in enumerate(dioscuri.SBS96)}

    def share(self, rows, art, trues, n_boot=300, seed=1):
        """NNLS artefact share (artefact weight / all weights) with a 90% bootstrap interval, and the true weights."""
        ctx = np.array([self.idx[r['context']] for r in rows if r.get('context') in self.idx])
        if len(ctx) < 10:
            return None
        m = np.column_stack([self.sigs[art]] + [self.sigs[t] for t in trues])

        def one(c):
            v = np.bincount(c, minlength=96).astype(float)
            w, _ = nnls(m, v / v.sum())
            return w / w.sum() if w.sum() > 0 else w
        w = one(ctx)
        rng = np.random.default_rng(seed)
        boot = [one(rng.choice(ctx, len(ctx)))[0] for _ in range(n_boot)]
        return {'n': len(ctx), 'share': w[0], 'lo': np.percentile(boot, 5), 'hi': np.percentile(boot, 95),
                'weights': dict(zip(trues, w[1:]))}


# ------------------------------------------------------------------------------------------------------- pages
def page_why(pdf, cell, sc, sf):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'Why DS alone is not enough: two fixed assumptions',
          'DS compares "true mutation" with "artefact on half of its haplotype\'s copies" and treats both as equally '
          'likely. In PTA neither holds: when a copy error happens decides how many copies carry it.')
    ax = canvas(fig, [0.03, 0.36, 0.94, 0.52], xlim=(0, 200), ylim=(0, 100))
    scen = [('True mutation', 'in the cell before amplification:\nevery copy of the haplotype', 'all'),
            ('Artefact, first round', 'copy error when the template is\nfirst copied: about half of the copies',
             'half'),
            ('Artefact, later round', 'copy error in a later round:\na smaller share of the copies', 'quarter'),
            ('Artefact + lost copies', 'early copy error, sister copies lost (faded):\nall surviving copies '
             'carry it', 'dropout')]
    levels = [(1, 87), (2, 77), (4, 67), (8, 57)]
    for k, (head, sub, kind) in enumerate(scen):
        x0 = 4 + k * 50
        ax.text(x0, 101, head, fontsize=11.5, weight='bold', color=INK, va='top')
        ax.text(x0, 96.5, sub, fontsize=8.5, color=INK2, va='top', linespacing=1.35)
        xs_prev = None
        for li, (n, y) in enumerate(levels):
            xs = [x0 + 22 + (j - (n - 1) / 2) * (40 / max(n, 1) if n > 1 else 0) for j in range(n)]
            for j, x in enumerate(xs):
                if xs_prev is not None:
                    ax.plot([xs_prev[j // 2], x], [levels[li - 1][1] - 1.5, y + 1.5],
                            color='#bdbdbd', lw=0.8, zorder=1)
                alt = (kind == 'all' or (kind == 'half' and li >= 1 and j < n / 2)
                       or (kind == 'quarter' and li >= 2 and j < n / 4)
                       or (kind == 'dropout' and li >= 1 and j < n / 2))
                lost = kind == 'dropout' and li >= 1 and j >= n / 2
                if li == 0:
                    alt = kind == 'all'
                w = 3.4 if n < 8 else 3.0
                ax.add_patch(Rectangle((x - w / 2, y - 1.5), w, 3, facecolor=INK if alt else MUT_FILL,
                                       edgecolor=MUT_EDGE, lw=0.8, alpha=0.25 if lost else 1, zorder=2))
            xs_prev = xs
        phi = {'all': '1', 'half': '0.5', 'quarter': '0.25', 'dropout': '~1'}[kind]
        ax.text(x0 + 22, 50, 'share of copies with ALT  φ = %s' % phi, ha='center', fontsize=9.5, color=INK,
                weight='bold')
        # reads drawn from the copies
        pat = {'all': 'AAAAAAAA', 'half': 'AARARRAR', 'quarter': 'RRARRRAR', 'dropout': 'AAAAAAAA'}[kind]
        for j, a in enumerate(pat):
            base(ax, x0 + 6 + j * 4.6, 40, 'T' if a == 'A' else 'C', a == 'A', h=4.2, w=3.2)
        ax.text(x0 + 4, 34, 'fragments of this haplotype\n(T = ALT, C = REF)', fontsize=8, color=INK2, va='top')
    ax.text(4, 22, 'DS assumes φ = 0.5 for every artefact and a 50:50 prior. An artefact at φ = 0.6-0.7 shows fewer '
                   'REF fragments than DS expects and can reach "supported" with a handful of clean fragments;\n'
                   'one at φ ≈ 1 cannot be told apart from a true mutation by any read-linkage method. And in a PTA cell '
                   'most candidates are artefacts, so equal priors overstate the support.',
            fontsize=10, color=INK, va='top', linespacing=1.5)
    # evidence from the cell
    ax2 = fig.add_axes([0.06, 0.08, 0.36, 0.22])
    groups = [('DS < 1', [r for r in sc if r['DS'] < 1]), ('DS 1-10', [r for r in sc if 1 <= r['DS'] < 10]),
              ('DS 10-20', [r for r in sc if 10 <= r['DS'] < 20]), ('DS >= 20', [r for r in sc if r['DS'] >= 20])]
    xs, vals = [], []
    for i, (lab, sel) in enumerate(groups):
        s = sf.share(sel, 'PTA_f_proposed', TRUE_SET)
        if s:
            ax2.bar(i, s['share'], color=SIGC, width=0.6)
            ax2.plot([i, i], [s['lo'], s['hi']], color=INK, lw=1)
            ax2.text(i, min(1.02, s['hi'] + 0.03), 'n=%d' % s['n'], ha='center', fontsize=8, color=INK2)
        xs.append(i)
        vals.append(lab)
    ax2.set_xticks(xs)
    ax2.set_xticklabels(vals)
    ax2.set_ylim(0, 1.12)
    ax2.set_ylabel('artefact share\n(signature fit)', fontsize=9.5)
    style(ax2)
    panel_title(ax2, 'Signature fit by DS band (%s)' % cell)
    fig.text(0.48, 0.28,
             'In this cell even the DS >= 10 candidates look largely artefact-like by their mutational profile\n'
             '(non-negative fit of PTA_f_proposed plus the signatures expected for true mutations in this dataset:\n'
             '%s; bars: 90%% bootstrap intervals).\n\n'
             'The learned artefact model (next pages) replaces the two fixed assumptions by estimates from the cell\n'
             'itself: the distribution of φ among its artefacts and the share of artefacts among its candidates.'
             % ', '.join(TRUE_SET), fontsize=10, color=INK, va='top', linespacing=1.5)
    footer(fig, 'Cartoon simplified (copies of one haplotype through PTA rounds). SBS30 is left out of the fit: cosine '
                '0.89 with PTA_f_proposed (page 4).')
    pdf.savefig(fig)
    plt.close(fig)


def page_model(pdf, cell, nz, models, cfg):
    snv, ind = models['SNV'], models['indel']
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'The model: learn φ and the share of artefacts from the cell\'s own candidates',
          'Every scored candidate is a true mutation or an artefact with some φ; the mixture is fitted by EM over all '
          'candidates of the cell (separately for SNVs and indels).')
    ax = fig.add_axes([0.06, 0.5, 0.27, 0.33])
    phis = snv['phis']
    ax.bar([p - 0.02 for p in phis], snv['weights'], width=0.04, color='#1f6fb2', label='SNVs (%d)' % snv['n_fit'])
    if 'weights' in ind and ind.get('source') == 'indel':
        ax.bar([p + 0.02 for p in phis], ind['weights'], width=0.04, color='#d95f02',
               label='indels (%d)' % ind['n_fit'])
    ax.axvline(0.5, color=INK2, ls='--', lw=1, label='φ assumed by DS')
    ax.set_xlim(0, 1)
    ax.set_xlabel('artefact fraction φ', fontsize=9.5)
    ax.set_ylabel('share of the artefacts', fontsize=9.5)
    ax.legend(fontsize=8.5, frameon=False, loc='upper right')
    style(ax)
    panel_title(ax, 'A. Learned φ distribution')
    # B: P(artefact) against clean fragments, three versions
    ax = fig.add_axes([0.40, 0.5, 0.27, 0.33])
    ns = list(range(1, 21))
    w_ = 0.02
    fixed = {'prior': 0.5, 'weights': [1.0], 'phis': (0.5,)}
    learned_eq = dict(snv, prior=0.5)
    for r_, ls in ((0, '-'), (1, '--')):
        for model, colr, lab in ((fixed, WSC, 'DS: φ = 0.5, prior 0.5'),
                                 (learned_eq, SIGC, 'learned φ, prior 0.5 (DS_learned)'),
                                 (snv, MODEL, 'learned φ and prior (P_artefact)')):
            ys = [dioscuri.artefact_posterior(dioscuri.candidate_logliks([(a, r_, 0, 0, w_)], nz, model['phis']),
                                            model)[0] for a in ns]
            ax.plot(ns, ys, color=colr, lw=2.2 if r_ == 0 else 1.4, ls=ls, label=lab if r_ == 0 else None)
    ax.axhline(cfg['max_fdr'], color=INK2, ls=':', lw=1)
    ax.set_yscale('log')
    ax.set_ylim(1e-4, 1.1)
    ax.set_xlim(1, 20)
    ax.set_xlabel('ALT fragments on the mutated haplotype\n(solid: no REF there; dashed: 1 REF there)', fontsize=9.5)
    ax.set_ylabel('probability of an artefact', fontsize=9.5)
    ax.legend(fontsize=8, frameon=False, loc='lower left')
    style(ax)
    panel_title(ax, 'B. One candidate, three models')
    # C: likelihood comparison
    ax = fig.add_axes([0.74, 0.5, 0.23, 0.33])
    vals = [snv['loglik_phi05'], snv['loglik']]
    ax.bar([0, 1], [v - min(vals) + 1 for v in vals], color=[WSC, MODEL], width=0.55)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(['φ = 0.5,\nprior learned', 'φ learned,\nprior learned'])
    ax.set_ylabel('log-likelihood (relative)', fontsize=9.5)
    ax.text(1, vals[1] - min(vals) + 1.5, '+%.1f' % (vals[1] - vals[0]), ha='center', fontsize=10, color=INK)
    style(ax)
    panel_title(ax, 'C. Fit to the candidates')
    fig.text(0.06, 0.38,
             'Model (per haplotype block, the same likelihoods as DS: orientations with ALT, other haplotype under the '
             'noise model; several blocks multiply):\n'
             '    P(data) = (1 - π) · P(data | true)  +  π · Σ_k  w_k · P(data | artefact, φ_k),      φ_k = 0.1, 0.2, '
             '..., 0.9\n'
             '    P_artefact = π Σ_k w_k P(data | φ_k) / P(data)            DS_learned = -10 log10 of the same with π = 0.5'
             '\n\n'
             'Fitted for %s: artefact prior π = %.2f; φ mostly 0.5-0.6 (weights %.2f / %.2f), tail to 0.7-0.9 '
             '(%.2f); mean φ %.2f.\n'
             'Indels: π = %.2f, φ mostly 0.3-0.4 (mean %.2f): indel artefacts sit on fewer copies, or indel calls '
             'carry more REF noise.\n'
             'The learned φ fits clearly better than φ = 0.5 alone (log-likelihood +%.1f for 8 extra parameters).\n\n'
             'Why φ stops at 0.9: an artefact on (nearly) all copies looks exactly like a true mutation, so the reads '
             'cannot estimate how many there are.\n'
             'Such artefacts end up in the "true" class; P_artefact is therefore a lower bound (page 4).'
             % (cell, snv['prior'], snv['weights'][4], snv['weights'][5],
                sum(snv['weights'][6:]), snv['mean_phi'], ind.get('prior', float('nan')),
                ind.get('mean_phi', float('nan')), snv['loglik'] - snv['loglik_phi05']),
             fontsize=10, color=INK, va='top', linespacing=1.55)
    footer(fig, 'EM: dioscuri.fit_artefact_model; pseudo-count 0.5 per φ grid point. B: a shallow clean locus '
                '(w = 0.02), other haplotype without fragments; dotted line = --posterior-supported (0.1).')
    pdf.savefig(fig)
    plt.close(fig)


def page_candidates(pdf, cell, nz, sc, models, cfg):
    snv = models['SNV']
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'What changes for the candidates',
          'P_artefact against DS for the scored candidate SNVs of %s, the posterior by DS class, and the expected '
          'false discovery rate of a call set.' % cell)
    ax = fig.add_axes([0.06, 0.47, 0.27, 0.36])
    for has_ref, colr, lab in ((False, MODEL, 'no REF on the mutated haplotype'),
                               (True, '#d95f02', '>= 1 REF there')):
        sel = [r for r in sc if (dioscuri.mutated_haplotype(*r['counts'])[0][1] > 0) == has_ref]
        ax.scatter([imp.lws(r['DS']) for r in sel], [r['P_artefact'] for r in sel], s=10, color=colr, alpha=0.6,
                   lw=0, label=lab)
    ax.set_yscale('log')
    ax.set_ylim(5e-3, 1.2)
    imp.ws_ticks(ax, 2.0, axis='x')
    ax.axvline(imp.lws(10), color=INK2, ls=':', lw=1)
    ax.axhline(cfg['max_fdr'], color=INK2, ls=':', lw=1)
    ax.set_xlabel('DS', fontsize=9.5)
    ax.set_ylabel('P_artefact', fontsize=9.5)
    ax.legend(fontsize=8, frameon=False, loc='lower left')
    style(ax, None)
    panel_title(ax, 'A. P_artefact vs DS')
    ax = fig.add_axes([0.40, 0.47, 0.25, 0.36])
    hb = [i / 20 for i in range(21)]
    classes = ('contradicted', 'intermediate', 'supported')
    ax.hist([[r['P_artefact'] for r in sc if mnr.ds_class(r['DS']) == c] for c in classes], bins=hb, stacked=True,
            color=[CLS_COL[c] for c in classes], label=['DS ' + c for c in classes])
    ax.set_yscale('log')
    ax.set_xlabel('P_artefact', fontsize=9.5)
    ax.set_ylabel('candidate SNVs', fontsize=9.5)
    ax.legend(fontsize=8, frameon=False, loc='upper center')
    style(ax)
    panel_title(ax, 'B. Posterior by DS class')
    ax = fig.add_axes([0.72, 0.47, 0.25, 0.36])
    post = sorted(r['P_artefact'] for r in sc)
    cum = np.cumsum(post) / np.arange(1, len(post) + 1)
    ax.plot(np.arange(1, len(post) + 1), cum, color=MODEL, lw=2.2, label='ranked by P_artefact')
    ds_rank = [r['P_artefact'] for r in sorted(sc, key=lambda r: -r['DS'])]
    cum_ws = np.cumsum(ds_rank) / np.arange(1, len(ds_rank) + 1)
    n_sup = sum(1 for r in sc if r.get('class') == 'supported')
    n_ws = sum(1 for r in sc if r['DS'] >= 10)
    ax.plot([n_sup], [cum[n_sup - 1]], 'o', color=INK, ms=5)
    ax.annotate('P_artefact <= 0.1: %d, FDR %.2f' % (n_sup, cum[n_sup - 1]), (n_sup, cum[n_sup - 1]),
                xytext=(6, 8), textcoords='offset points', fontsize=8)
    ax.plot([n_ws], [cum_ws[n_ws - 1]], 's', color=CLS_COL['supported'], ms=6)
    ax.annotate('DS >= 10: %d, FDR %.2f' % (n_ws, cum_ws[n_ws - 1]), (n_ws, cum_ws[n_ws - 1]), xytext=(-6, 12),
                textcoords='offset points', fontsize=8, ha='right')
    ax.set_xscale('log')
    ax.set_ylim(0, 1)
    ax.set_xlabel('calls', fontsize=9.5)
    ax.set_ylabel('expected FDR (model; lower bound)', fontsize=9.5)
    style(ax)
    panel_title(ax, 'C. Expected FDR of a call set')
    # table of examples
    rows_t = [(3, 0), (5, 0), (8, 0), (12, 0), (20, 0), (6, 1), (10, 1), (15, 2), (6, 6)]
    fixed = {'prior': 0.5, 'weights': [1.0], 'phis': (0.5,)}
    lines = ['%-26s %8s %11s %11s' % ('mutated haplotype', 'DS', 'DS_learned', 'P_artefact')]
    ex = {}
    for a, r_ in rows_t:
        ll = dioscuri.candidate_logliks([(a, r_, 0, 0, 0.02)], nz, snv['phis'])
        ws = -10 * math.log10(dioscuri.artefact_posterior(dioscuri.candidate_logliks([(a, r_, 0, 0, 0.02)], nz, (0.5,)),
                                                          fixed)[0])
        p, wsl = dioscuri.artefact_posterior(ll, snv)
        lines.append('%-26s %8.1f %11.1f %11.3f' % ('%d ALT, %d REF' % (a, r_), ws, wsl, p))
        ex[(a, r_)] = (ws, p)
    fig.text(0.06, 0.37, '\n'.join(lines), family='monospace', fontsize=9.5, color=INK, va='top', linespacing=1.4)
    fig.text(0.42, 0.37,
             'How to read this\n\n'
             '- DS is unchanged. P_artefact adds what DS leaves out: how artefacts in this cell actually look (φ)\n'
             '  and how common they are (prior %.1f). Clean evidence must now be stronger: 5 clean fragments give\n'
             '  DS %.0f but P_artefact %.2f; about 12 are needed for P_artefact < 0.05.\n'
             '- One REF fragment on the mutated haplotype still counts heavily (clean loci: ε ≈ %.3f).\n'
             '- DS and P_artefact order the candidates almost identically (both follow the same counts; A); what\n'
             '  changes is the scale: DS >= 10 means an expected FDR of %.2f, not "supported" (C).\n'
             '- In this 15x cell only %d SNVs reach P_artefact <= 0.1: honest support from linked reads is sparse.\n'
             '  The value of the model is less in "more calls" than in knowing how reliable the calls are, and in\n'
             '  giving PTATO\'s classifier cleaner labels.' % (snv['prior'], ex[(5, 0)][0], ex[(5, 0)][1], nz['eps'],
                                                             cum_ws[n_ws - 1], n_sup),
             fontsize=10, color=INK, va='top', linespacing=1.5)
    footer(fig, 'Table: one haplotype block at a clean shallow locus (w = 0.02), other haplotype without fragments. '
                'FDR = mean P_artefact of the calls.')
    pdf.savefig(fig)
    plt.close(fig)


def page_signatures(pdf, cell, sc, sf):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'Checking the model against mutational signatures',
          'Independent evidence: the 96-channel profile of the candidates in each P_artefact band, fitted with the PTA '
          'artefact signature plus the signatures expected for true mutations (non-negative least squares).')
    ax = fig.add_axes([0.06, 0.47, 0.42, 0.36])
    xs = np.arange(len(BANDS))
    labels = []
    for i, (lo, hi) in enumerate(BANDS):
        sel = [r for r in sc if lo <= r['P_artefact'] < hi]
        s = sf.share(sel, 'PTA_f_proposed', TRUE_SET)
        labels.append('%g-%g\nn=%d' % (lo, min(hi, 1), len(sel)))
        if sel:
            ax.bar(i - 0.2, np.mean([r['P_artefact'] for r in sel]), width=0.38, color=MODEL,
                   label='model: mean P_artefact' if i == 0 else None)
        if s:
            ax.bar(i + 0.2, s['share'], width=0.38, color=SIGC, label='signature fit (90% CI)' if i == 0 else None)
            ax.plot([i + 0.2] * 2, [s['lo'], s['hi']], color=INK, lw=1)
    ax.set_xticks(xs)
    ax.set_xticklabels(labels)
    ax.set_ylim(0, 1.25)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_xlabel('P_artefact band', fontsize=9.5)
    ax.set_ylabel('artefact share', fontsize=9.5)
    ax.legend(fontsize=8.5, frameon=False, loc='upper left', ncol=2)
    style(ax)
    panel_title(ax, 'A. Model vs signatures (PTA_f_proposed + %d true signatures)' % len(TRUE_SET))
    # B: sensitivity to the signature set
    ax = fig.add_axes([0.56, 0.47, 0.41, 0.36])
    sets = [('SBSblood only', 'PTA_f_proposed', ('SBSblood',)),
            ('dataset set,\nno SBS30', 'PTA_f_proposed', TRUE_SET),
            ('dataset set\nwith SBS30', 'PTA_f_proposed', TRUE_SET + ('SBS30',)),
            ('no SBS30,\nPTA_middelkamp', 'PTA_middelkamp', TRUE_SET)]
    low = [r for r in sc if r['P_artefact'] < 0.2]
    wsup = [r for r in sc if r['DS'] >= 10]
    for j, (sel, lab, colr) in enumerate(((low, 'P_artefact < 0.2 (model %.2f)' % np.mean(
            [r['P_artefact'] for r in low]), '#1b9e77'), (wsup, 'DS >= 10 (model %.2f)' % np.mean(
            [r['P_artefact'] for r in wsup]), '#9e9e9e'))):
        for i, (_, art, trues) in enumerate(sets):
            s = sf.share(sel, art, trues)
            x = i + (j - 0.5) * 0.38
            ax.bar(x, s['share'], width=0.36, color=colr, alpha=0.85, label=lab if i == 0 else None)
            ax.plot([x, x], [s['lo'], s['hi']], color=INK, lw=1)
    ax.set_xticks(range(len(sets)))
    ax.set_xticklabels([s[0] for s in sets], fontsize=8.5)
    ax.set_ylim(0, 1.25)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_ylabel('artefact share (signature fit)', fontsize=9.5)
    ax.legend(fontsize=8.5, frameon=False, loc='upper left', ncol=2)
    style(ax)
    panel_title(ax, 'B. How much depends on the signature set')
    # C: cosine of PTA_f_proposed with the others
    ax = fig.add_axes([0.1, 0.09, 0.27, 0.26])
    names = [n for n in ('SBS1', 'SBSblood', 'SBS17a', 'SBS17b', 'SBS18', 'SBS30', 'SBS37', 'SBS86', 'SBS87',
                         'PTA_middelkamp')]
    cs = [dioscuri.cosine(sf.sigs['PTA_f_proposed'], sf.sigs[n]) for n in names]
    ax.barh(range(len(names)), cs, color=['#c0392b' if c > 0.8 and n != 'PTA_middelkamp' else '#9e9e9e'
                                          for n, c in zip(names, cs)])
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels(names, fontsize=8.5)
    ax.invert_yaxis()
    ax.axvline(0.8, color=INK2, ls=':', lw=1)
    ax.set_xlim(0, 1)
    ax.set_xlabel('cosine with PTA_f_proposed', fontsize=9.5)
    style(ax, 'x')
    panel_title(ax, 'C. Which signatures look like the artefact')
    s_low = sf.share(low, 'PTA_f_proposed', TRUE_SET)
    top = sorted(s_low['weights'].items(), key=lambda x: -x[1])[:3]
    fig.text(0.42, 0.34,
             'What this shows\n\n'
             '- Direction: the signature-based artefact share falls with P_artefact (A), so the model points the right '
             'way; the stricter\n'
             '  set P_artefact < 0.2 is less artefact-like than the DS >= 10 set (B).\n'
             '- Calibration: in the lowest band the signatures say ~%.0f%% artefact where the model says ~%.0f%%. The '
             'difference is what\n'
             '  the reads cannot see: artefacts on (nearly) all copies of their haplotype. So P_artefact and its FDR '
             'are lower bounds.\n'
             '- The size of that gap depends on the signature set (B): SBS30 has cosine 0.89 with PTA_f_proposed (C), '
             'so with SBS30\n'
             '  in the fit the two signatures share the artefact mutations and the gap disappears. SBS30 '
             '(base-excision repair defect)\n'
             '  is not an obvious process in these cells; leaving it out is the safer choice. This also affects '
             'routine refits of PTA data\n'
             '  (and SBSblood, cosine 0.76, is only partly separable from the artefact signature).\n'
             '- The confident band carries treatment signatures (%s): plausible true mutations in a\n'
             '  B cell sampled at the chemotherapy relapse.\n'
             '- n = 35 in the lowest band: wide intervals. The 8 test cells, with shared blast mutations as a truth set, '
             'will calibrate this properly.'
             % (100 * s_low['share'], 100 * np.mean([r['P_artefact'] for r in low]),
                ', '.join('%s %.2f' % t for t in top)),
             fontsize=10, color=INK, va='top', linespacing=1.5)
    footer(fig, 'Signatures: COSMIC v3.2 (GRCh38, via MutationalPatterns), SBSblood (Machado et al. 2022), PTA_f_proposed '
                'and PTA_middelkamp (extra_signatures.tsv). Intervals: 300 bootstrap resamples of the candidates.')
    pdf.savefig(fig)
    plt.close(fig)


def pooled_at(b, cmin, key):
    sel = [t for t in b['table'] if t['c'] >= cmin]
    r = dioscuri.rate_interval(sum(t[key] for t in sel), sum(t['P_adjusted'] for t in sel))
    d = 2 * b['autosomal_bp']
    return r[0] * d, r[1] * d, r[2] * d


def page_burden(pdf, cell, b):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'Burden: what the model removes, and what to expect',
          'Autosomal SNVs per diploid genome from linked reads (LiRA-style power), counting candidates (M_c) or '
          'expected true mutations (sum of 1 - P_artefact).')
    ax = fig.add_axes([0.06, 0.2, 0.45, 0.6])
    groups = []
    for cmin in (5, 8, 10):
        groups.append(('c >= %d' % cmin, pooled_at(b, cmin, 'M'), pooled_at(b, cmin, 'M_posterior')))
    for i, (lab, cnt, post) in enumerate(groups):
        for j, (v, colr, name) in enumerate(((cnt, WSC, 'all discordance-free candidates'),
                                             (post, MODEL, 'weighted by 1 - P_artefact'))):
            x = i + (j - 0.5) * 0.36
            ax.bar(x, v[0], width=0.34, color=colr, label=name if i == 0 else None)
            ax.plot([x, x], [v[1], v[2]], color=INK, lw=1)
            ax.text(x, v[2] + 25, '%.0f' % v[0], ha='center', fontsize=9, color=INK)
    ax.axhspan(100, 200, color='#fde7a9', alpha=0.6, lw=0, zorder=0)
    ax.text(2.55, 150, 'untreated B cell,\nage ~4 (rough\nexpectation)', fontsize=8.5, color=INK2, va='center')
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([g[0] for g in groups])
    ax.set_xlim(-0.6, 3.1)
    ax.set_xlabel('composite coverage used (pooled rate)', fontsize=9.5)
    ax.set_ylabel('SNVs per diploid genome', fontsize=9.5)
    ax.legend(fontsize=9, frameon=False, loc='upper right')
    style(ax)
    panel_title(ax, 'Burden estimates for %s (95%% intervals)' % cell)
    fig.text(0.56, 0.8,
             'Reading the numbers\n\n'
             '- Weighting by 1 - P_artefact removes the artefacts the reads can see: %.0f -> %.0f at c >= 5.\n'
             '- At higher composite coverage both estimates fall: low-c candidates are rich in artefacts that\n'
             '  happen to look clean. The counts at c >= 8 are small, so the intervals are wide.\n'
             '- The remaining excess is most likely artefacts on (nearly) all copies of their haplotype, which no\n'
             '  read-linkage method removes (page 4).\n\n'
             'What to expect for this cell\n\n'
             '- PQD6 was ~4 years old at diagnosis. Untreated blood stem/progenitor and naive B cells gain\n'
             '  roughly 15-20 SNVs per year after a few dozen at birth (literature, from memory): ~100-200\n'
             '  at age 4.\n'
             '- %s, however, was sampled at the chemotherapy relapse (~4.5 years).\n'
             '  Chemotherapy, e.g. thiopurines (SBS87), adds mutations to normal blood cells, so a higher\n'
             '  burden is plausible here; the confident candidates indeed carry SBS86/SBS87/SBS18 (page 4).\n'
             '- The 4 diagnosis B cells of the test set give the untreated baseline; one or two chemo-relapse\n'
             '  B cells with excellent amplification (e.g. PQD6GTDBBAF7, PQD6GTDBBAF8) would show the\n'
             '  treatment effect next to %s.\n\n'
             'Lower bound in another sense: candidates lost before Walker (calling filters) are not counted.'
             % (b['burden_pooled'], b['burden_posterior'], cell, cell),
             fontsize=10, color=INK, va='top', linespacing=1.5)
    footer(fig, 'Pooled Jeffreys rate over c >= c_min, power from the run\'s sampled blocks, d_c from gHet pairs. '
                'Shaded band: rough literature expectation for an untreated cell, not a measurement.')
    pdf.savefig(fig)
    plt.close(fig)


def page_next(pdf):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'Limits and the test on 8 cells',
          'What the model cannot do, and how the next test is designed to measure what it can.')
    fig.text(0.06, 0.86,
             'Limits\n\n'
             '1. Artefacts on (nearly) all copies of their haplotype are invisible to read linkage; P_artefact and the '
             'expected FDR are lower bounds.\n'
             '2. Copy-number changes: after a gain of the mutated haplotype a true mutation that arose after the gain '
             'sits on 1 of 2 copies (φ = 0.5)\n'
             '    and looks like an artefact; in copy-neutral LOH the same applies. Such regions need separate '
             'treatment (blasts, below).\n'
             '3. One φ distribution and one prior per cell: no dependence on depth, context or region yet.\n'
             '4. DS and the PTATO thresholds are unchanged; "supported (posterior)" (P_artefact <= 0.1) is a QC class '
             'until the test.\n\n'
             'Test design (cells and copy number from the chromosome QC plots)\n\n'
             '- B cells at diagnosis (age ~4): PQD6GTDBBA69 (batch 3), PQD6GTDBBA74 (batch 8; excellent), '
             'PQD6GTDBBA75 (batch 9), PQD6GTDBBA79\n'
             '  (batch 13; excellent). No clonal copy-number change or LOH; BA69 / BA75 noisier amplification '
             '(coverage s.d. ~0.24).\n'
             '- Blasts at the chemotherapy relapse (~4.5 y): PQD6GTDBBA87, BA88 (batch 1), BA89, BA90 (batch 2). '
             'Shared clonal events:\n'
             '  copy-neutral LOH of chr5, deletion at the start of chr9 (9p; CDKN2A region), gain of chr13 (most of '
             'it in BA87 / BA90,\n'
             '  the distal part in BA88 / BA89: subclones), copy-neutral LOH of most of chr17 (17q), a deletion near '
             'the end of chr20.\n'
             '- Truth set: mutations shared by >= 2 of the 4 blasts (independent amplifications; artefacts are '
             'private). Measure how often they\n'
             '  are scored, their P_artefact and DS: sensitivity and calibration. Exclude the altered regions above '
             '(or analyse them apart).\n'
             '- Burden: diagnosis B cells against the ~100-200 expectation. All 8 cells are new to the tests (the '
             'side-by-side cell is not one of them).\n'
             '- Then: choose thresholds on P_artefact, decide the noise-model refinement at 30+ fragments, and '
             'consider using the\n'
             '  96-channel context inside the model (careful: the signature check would no longer be independent).',
             fontsize=10.5, color=INK, va='top', linespacing=1.55)
    # schematic of the blasts' clonal events
    lengths = [248, 242, 198, 190, 181, 171, 159, 145, 138, 134, 135, 133, 114, 107, 102, 90, 83, 80, 59, 64, 47, 51]
    events = {5: [(0, 181, 'cnloh')], 9: [(0, 40, 'del')], 13: [(20, 114, 'gain')], 17: [(30, 83, 'cnloh')],
              20: [(45, 64, 'del')]}
    colours = {'cnloh': '#f1c40f', 'del': '#2f6fb0', 'gain': '#d9472b'}
    ax = fig.add_axes([0.06, 0.08, 0.88, 0.2])
    for i, ln in enumerate(lengths):
        ax.add_patch(Rectangle((i - 0.3, 0), 0.6, ln, facecolor='#f3f3f3', edgecolor='#9e9e9e', lw=0.8))
        for lo, hi, kind in events.get(i + 1, []):
            ax.add_patch(Rectangle((i - 0.3, lo), 0.6, hi - lo, facecolor=colours[kind],
                                   edgecolor='none', alpha=0.85, hatch='//' if kind == 'gain' else None))
    ax.set_xlim(-0.8, 21.8)
    ax.set_ylim(-5, 255)
    ax.set_xticks(range(22))
    ax.set_xticklabels([str(i + 1) for i in range(22)], fontsize=9)
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.invert_yaxis()
    for j, (kind, lab) in enumerate((('cnloh', 'copy-neutral LOH'), ('del', 'deletion (LOH)'),
                                     ('gain', 'gain (extent differs between blasts)'))):
        ax.add_patch(Rectangle((14 + j * 2.6, 205), 0.4, 25, facecolor=colours[kind], edgecolor='none',
                               hatch='//' if kind == 'gain' else None))
        ax.text(14.55 + j * 2.6, 218, lab, fontsize=8.5, va='center', color=INK)
    ax.set_title('Clonal copy-number events shared by the 4 relapse blasts (schematic, top = p arm)', fontsize=11,
                 weight='bold', loc='left', color=INK)
    footer(fig, 'Copy-number reading by eye from walker_side_by_side/analysis/Chromosome_plots (depth per 100 kb and '
                'median BAF); boundaries approximate.')
    pdf.savefig(fig)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', default=os.path.join(DEFAULT_BASE, 'analysis', 'runs', 'D_default'))
    ap.add_argument('--cell', default='PQD6GTDBBAE9')
    ap.add_argument('--signatures', default=os.path.join(DEFAULT_BASE, 'signatures_PQD6.tsv'))
    ap.add_argument('--out', default=os.path.join(DOCS, 'method', 'Dioscuri_1.0.0_artefact_model.pdf'))
    a = ap.parse_args()
    cfg, nz, rows, models, burden = prepare(a.run, a.cell)
    sc = snv_candidates(rows)
    sf = SigFit(a.signatures)
    with PdfPages(a.out) as pdf:
        page_why(pdf, a.cell, sc, sf)
        page_model(pdf, a.cell, nz, models, cfg)
        page_candidates(pdf, a.cell, nz, sc, models, cfg)
        page_signatures(pdf, a.cell, sc, sf)
        if burden:
            page_burden(pdf, a.cell, burden)
        page_next(pdf)
    print(a.out)
    print('SNV model: prior %.3f mean phi %.3f; candidates %d; expected true %.1f' % (
        models['SNV']['prior'], models['SNV']['mean_phi'], len(sc), sum(1 - r['P_artefact'] for r in sc)))
    if burden:
        for cmin in (5, 8, 10):
            print('c>=%d: count %s, posterior %s' % (cmin, ['%.0f' % x for x in pooled_at(burden, cmin, 'M')],
                                                     ['%.0f' % x for x in pooled_at(burden, cmin, 'M_posterior')]))


if __name__ == '__main__':
    main()
