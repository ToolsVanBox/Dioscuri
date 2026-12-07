#!/usr/bin/env python3
"""
The learned PTA artefact model of Dioscuri 1.1.0 (2026-12-07: context priors added, pages 6-7): why it is needed, what it does, how it
sets the classes, how it compares with mutational signatures, and what it changes for the burden. One PDF from a finished
Dioscuri run (one cell), plus the results of the 12-cell test quoted from results/Dioscuri_1.0.0_PQD6_12cell_report.pdf.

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
plt.rcParams.update(dioscuri.PLOT_RC)                 # shared publication-style axes
import make_noise_model_report as mnr  # noqa: E402
import make_walker_2x_impact as imp  # noqa: E402
from make_dioscuri_diagrams import INK, INK2, GRID, MUT_FILL, MUT_EDGE, title, footer, canvas, base  # noqa: E402

DEFAULT_BASE = os.path.expanduser('~/PTATO/walker_side_by_side')
CLS_COL = mnr.CLS_COL
MODEL, SIGC, WSC = '#1b9e77', '#7570b3', '#7f7f7f'
TRUE_SET = ('SBS1', 'SBSblood', 'SBS17a', 'SBS17b', 'SBS18', 'SBS37', 'SBS86', 'SBS87')
BANDS = dioscuri.POSTERIOR_BANDS
# quoted from results/Dioscuri_1.0.0_PQD6_12cell_report.pdf (run dioscuri_runs_20261203_bab3), not computed here
SIG_FLOOR = 0.17              # PTA_schweigkofler share of the blast truth set (true mutations)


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
           'max_fdr': 0.1, 'max_call_p': 0.5, 'artefact_prior': 'single', 'purity': None, 'cnv': {}, 'qc_ds_low': 1.0, 'qc_ds_high': 10.0, 'burden_min_c': 5, 'burden_max_c': 30}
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
        s = sf.share(sel, 'PTA_schweigkofler', TRUE_SET)
        if s:
            ax2.bar(i, s['share'], color=SIGC, width=0.6)
            ax2.plot([i, i], [s['lo'], s['hi']], color=INK, lw=1)
            ax2.text(i, min(1.02, s['hi'] + 0.03), 'n=%d' % s['n'], ha='center', fontsize=8, color=INK2)
        xs.append(i)
        vals.append(lab)
    ax2.set_xticks(xs)
    ax2.set_xticklabels(vals)
    ax2.set_ylim(0, 1.12)
    ax2.set_ylabel('Artefact share\n(signature fit)', fontsize=9.5)
    style(ax2)
    panel_title(ax2, 'Signature fit by DS band (%s)' % cell)
    fig.text(0.48, 0.28,
             'In this cell even the DS >= 10 candidates look largely artefact-like by their mutational profile\n'
             '(non-negative fit of PTA_schweigkofler plus the signatures expected for true mutations in this dataset:\n'
             '%s; bars: 90%% bootstrap intervals).\n\n'
             'Pages 2-5 use one artefact prior per cell; pages 6-7 add the separate C>T priors of 1.1.0.\n'
             'The learned artefact model (next pages) replaces the two fixed assumptions by estimates from the cell\n'
             'itself: the distribution of φ among its artefacts and the share of artefacts among its candidates.'
             % ', '.join(TRUE_SET), fontsize=10, color=INK, va='top', linespacing=1.5)
    footer(fig, 'Cartoon simplified (copies of one haplotype through PTA rounds). SBS30 is left out of the fit: cosine '
                '0.89 with PTA_schweigkofler (page 4).')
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
    ax.set_xlabel('Artefact fraction φ', fontsize=9.5)
    ax.set_ylabel('Share of the artefacts', fontsize=9.5)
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
    ax.axhline(snv['fdr_threshold'], color=INK2, ls=':', lw=1)
    ax.set_yscale('log')
    ax.set_ylim(1e-4, 1.1)
    ax.set_xlim(1, 20)
    ax.set_xlabel('ALT fragments on the mutated haplotype\n(solid: no REF there; dashed: 1 REF there)', fontsize=9.5)
    ax.set_ylabel('Probability of an artefact', fontsize=9.5)
    ax.legend(fontsize=8, frameon=False, loc='lower left')
    style(ax)
    panel_title(ax, 'B. One candidate, three models')
    # C: likelihood comparison
    ax = fig.add_axes([0.74, 0.5, 0.23, 0.33])
    vals = [snv['loglik_phi05'], snv['loglik']]
    ax.bar([0, 1], [v - min(vals) + 1 for v in vals], color=[WSC, MODEL], width=0.55)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(['φ = 0.5,\nprior learned', 'φ learned,\nprior learned'])
    ax.set_ylabel('Log-likelihood (relative)', fontsize=9.5)
    ax.text(1, vals[1] - min(vals) + 1.5, '+%.1f' % (vals[1] - vals[0]), ha='center', fontsize=10, color=INK)
    style(ax)
    panel_title(ax, 'C. Fit to the candidates')
    w5, w6 = (snv['weights'][phis.index(x)] for x in (0.5, 0.6))
    tail = sum(w for p, w in zip(phis, snv['weights']) if p > 0.65)
    fig.text(0.06, 0.38,
             'Model (per haplotype block, the same likelihoods as DS: orientations with ALT, other haplotype under the '
             'noise model; several blocks multiply):\n'
             '    P(data) = (1 - π) · P(data | true, c)  +  π · Σ_k  w_k · P(data | artefact, φ_k, c),      φ_k = %.1f, '
             '%.1f, ..., %.1f\n'
             '    P_artefact = π Σ_k w_k P(data | φ_k) / P(data)            DS_learned = -10 log10 of the same with π = 0.5\n'
             '    c = purity (admixture): share of the cell\'s DNA from a cell without the mutations. A true mutation then '
             'shows REF with probability c + (1 - c) ε, an artefact ALT with φ (1 - c).\n'
             '    c is chosen per cell on the SNVs by maximum likelihood (0 - %.0f%%); QC warning from %.0f%%; with c > 0, '
             'DS is recomputed with it.\n\n'
             'Fitted for %s: artefact prior π = %.2f; φ mostly 0.5-0.6 (weights %.2f / %.2f), %.2f at 0.7 and above; '
             'mean φ %.2f; purity c = %.2f.\n'
             'Indels: π = %.2f, mean φ %.2f: indel artefacts sit on fewer copies, or indel calls carry more REF '
             'noise.\n'
             'The learned φ fits better than φ = 0.5 alone (log-likelihood +%.1f for %d extra parameters).\n\n'
             'Why φ stops at %.1f: an artefact on (nearly) all copies looks exactly like a true mutation, so the reads '
             'cannot estimate how many there are; a grid up to 0.9\n'
             'also absorbed admixed true mutations. Such artefacts end up in the "true" class: P_artefact is a lower '
             'bound (page 4).'
             % (phis[0], phis[1], phis[-1], 100 * max(dioscuri.PURITY_GRID), 100 * dioscuri.ADMIXTURE_WARN, cell,
                snv['prior'], w5, w6, tail, snv['mean_phi'], snv.get('purity') or 0.0,
                ind.get('prior', float('nan')), ind.get('mean_phi', float('nan')),
                snv['loglik'] - snv['loglik_phi05'], len(phis) - 1, phis[-1]),
             fontsize=10, color=INK, va='top', linespacing=1.55)
    footer(fig, 'EM: dioscuri.fit_artefact_model; pseudo-count 0.5 per φ grid point. B: a shallow clean locus '
                '(w = 0.02), other haplotype without fragments; dotted line = the P_artefact threshold of this cell (%.3f; page 3).'
                % snv['fdr_threshold'])
    pdf.savefig(fig)
    plt.close(fig)


def page_candidates(pdf, cell, nz, sc, models, cfg):
    snv = models['SNV']
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'What changes for the candidates: per-cell classes',
          'P_artefact against DS for the scored candidate SNVs of %s, the posterior by class, and the expected '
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
    ax.axhline(snv['fdr_threshold'], color=INK2, ls=':', lw=1)
    ax.set_xlabel('DS', fontsize=9.5)
    ax.set_ylabel('P_artefact', fontsize=9.5)
    ax.legend(fontsize=8, frameon=False, loc='lower left')
    style(ax, None)
    panel_title(ax, 'A. P_artefact vs DS')
    ax = fig.add_axes([0.40, 0.47, 0.25, 0.36])
    hb = [i / 20 for i in range(21)]
    classes = ('contradicted', 'intermediate', 'supported')
    ax.hist([[r['P_artefact'] for r in sc if r['class'] == c] for c in classes], bins=hb, stacked=True,
            color=[CLS_COL[c] for c in classes], label=[c.capitalize() for c in classes])
    ax.set_yscale('log')
    ax.set_xlabel('P_artefact', fontsize=9.5)
    ax.set_ylabel('Candidate SNVs', fontsize=9.5)
    ax.legend(fontsize=8, frameon=False, loc='upper center')
    style(ax)
    panel_title(ax, 'B. Posterior by class (DSC)')
    ax = fig.add_axes([0.72, 0.47, 0.25, 0.36])
    post = sorted(r['P_artefact'] for r in sc)
    cum = np.cumsum(post) / np.arange(1, len(post) + 1)
    ax.plot(np.arange(1, len(post) + 1), cum, color=MODEL, lw=2.2, label='ranked by P_artefact')
    ds_rank = [r['P_artefact'] for r in sorted(sc, key=lambda r: -r['DS'])]
    cum_ws = np.cumsum(ds_rank) / np.arange(1, len(ds_rank) + 1)
    n_sup, t_sup = snv['n_supported'], snv['fdr_threshold']
    n_ws = sum(1 for r in sc if r['DS'] >= 10)
    ax.plot([n_sup], [cum[n_sup - 1]], 'o', color=INK, ms=5)
    ax.annotate('Supported: %d, FDR %.2f' % (n_sup, cum[n_sup - 1]), (n_sup, cum[n_sup - 1]),
                xytext=(6, -10), textcoords='offset points', fontsize=8)
    ax.plot([n_ws], [cum_ws[n_ws - 1]], 's', color=CLS_COL['supported'], ms=6)
    ax.annotate('DS >= 10: %d, FDR %.2f' % (n_ws, cum_ws[n_ws - 1]), (n_ws, cum_ws[n_ws - 1]), xytext=(-6, 12),
                textcoords='offset points', fontsize=8, ha='right')
    ax.set_xscale('log')
    ax.set_ylim(0, 1)
    ax.set_xlabel('Calls', fontsize=9.5)
    ax.set_ylabel('Expected FDR (model; lower bound)', fontsize=9.5)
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
    p5 = ex[(5, 0)]
    n_clean = next((a for a in range(1, 41) if dioscuri.artefact_posterior(
        dioscuri.candidate_logliks([(a, 0, 0, 0, 0.02)], nz, snv['phis'], snv.get('purity') or 0.0), snv)[0]
        <= t_sup), None)
    fig.text(0.42, 0.37,
             'The classes (DSC), set per cell and per variant type\n'
             '- supported: the largest set, ranked by P_artefact, whose expected FDR (mean P_artefact) is at most '
             '%.2f (--max-fdr), and\n   each call has P_artefact <= %.2f (--max-call-p). This cell: P_artefact <= %.3f.\n'
             '- contradicted: DS < %g.   - intermediate: the rest.   Without a fitted model (< %d candidates): '
             'supported = DS >= %g.\n'
             '- Candidates in --cnv-table regions get a class too, but do not enter the fit or set the threshold '
             '(VCF DSR).\n\n'
             'How to read this\n'
             '- P_artefact adds what DS leaves out: how artefacts in this cell look (φ) and how common they are '
             '(prior %.2f). 5 clean\n   fragments give DS %.0f but P_artefact %.2f; %s are needed to be supported '
             'here.\n'
             '- One REF fragment on the mutated haplotype still counts heavily (clean loci: ε ≈ %.3f).\n'
             '- DS and P_artefact order the candidates almost identically (A); what changes is the scale: here DS >= '
             '10 has an expected\n   FDR of %.2f (C). The threshold moves with the cell: in the 12-cell test 0.14-0.21 '
             'in healthy B cells and 0.26-0.50 in\n   blasts, so one fixed DS or P cut-off does not carry across cells.\n'
             '- PTATO (option 3): supported = PASS, contradicted = not PASS; intermediate, unscored and CN-region calls '
             'are left to PTAprob.'
             % (cfg['max_fdr'], cfg['max_call_p'], t_sup, cfg['qc_ds_low'], cfg['artefact_model_min_candidates'],
                cfg['qc_ds_high'], snv['prior'], p5[0], p5[1], n_clean if n_clean else 'more than 40', nz['eps'],
                cum_ws[n_ws - 1]),
             fontsize=10, color=INK, va='top', linespacing=1.45)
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
        s = sf.share(sel, 'PTA_schweigkofler', TRUE_SET)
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
    ax.set_ylabel('Artefact share', fontsize=9.5)
    ax.legend(fontsize=8.5, frameon=False, loc='upper left', ncol=2)
    style(ax)
    panel_title(ax, 'A. Model vs signatures (PTA_schweigkofler + %d true signatures)' % len(TRUE_SET))
    # B: sensitivity to the signature set
    ax = fig.add_axes([0.56, 0.47, 0.41, 0.36])
    sets = [('SBSblood only', 'PTA_schweigkofler', ('SBSblood',)),
            ('dataset set,\nno SBS30', 'PTA_schweigkofler', TRUE_SET),
            ('dataset set\nwith SBS30', 'PTA_schweigkofler', TRUE_SET + ('SBS30',)),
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
    ax.set_ylabel('Artefact share (signature fit)', fontsize=9.5)
    ax.legend(fontsize=8.5, frameon=False, loc='upper left', ncol=2)
    style(ax)
    panel_title(ax, 'B. How much depends on the signature set')
    # C: cosine of PTA_schweigkofler with the others
    ax = fig.add_axes([0.1, 0.09, 0.27, 0.26])
    names = [n for n in ('SBS1', 'SBSblood', 'SBS17a', 'SBS17b', 'SBS18', 'SBS30', 'SBS37', 'SBS86', 'SBS87',
                         'PTA_middelkamp')]
    cs = [dioscuri.cosine(sf.sigs['PTA_schweigkofler'], sf.sigs[n]) for n in names]
    ax.barh(range(len(names)), cs, color=['#c0392b' if c > 0.8 and n != 'PTA_middelkamp' else '#9e9e9e'
                                          for n, c in zip(names, cs)])
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels(names, fontsize=8.5)
    ax.invert_yaxis()
    ax.axvline(0.8, color=INK2, ls=':', lw=1)
    ax.set_xlim(0, 1)
    ax.set_xlabel('Cosine with PTA_schweigkofler', fontsize=9.5)
    style(ax, 'x')
    panel_title(ax, 'C. Which signatures look like the artefact')
    s_low = sf.share(low, 'PTA_schweigkofler', TRUE_SET)
    s_30 = sf.share(low, 'PTA_schweigkofler', TRUE_SET + ('SBS30',))
    top = sorted(s_low['weights'].items(), key=lambda x: -x[1])[:3]
    p_low = float(np.mean([r['P_artefact'] for r in low]))
    fig.text(0.42, 0.34,
             'What this shows (this cell)\n'
             '- Direction: the highest P_artefact bands are the most artefact-like and the lowest band the least (A); '
             'the bands between\n   are not strictly ordered.\n'
             '- Lowest band (P_artefact < 0.2, n = %d): signatures %.0f%% artefact, model %.0f%%. Part of this gap is '
             'the signature fit itself: true\n   mutations (blast truth set) already fit as %.0f%% PTA_schweigkofler. The '
             'rest may be artefacts on (nearly) all copies, which\n   the reads cannot see.\n'
             '- The signature set matters (B): SBS30 has cosine %.2f with PTA_schweigkofler (C); with SBS30 in the fit the '
             'share falls to %.0f%%\n   with a wide interval. SBS30 is not an obvious process in these cells, so it is '
             'left out.\n'
             '- The confident band carries %s: plausible true mutations in a B cell sampled at\n'
             '   the chemotherapy relapse.\n\n'
             '12-cell test (pooled per cell group)\n'
             '- Blasts, P_artefact < 0.2: share 0.23 against the floor of %.2f, in line with the 10%% FDR of the '
             'supported class.\n'
             '- Healthy B cells, P_artefact < 0.2: 0.46 (0.18-0.66, n = 66): the supported set may hold more artefacts '
             'than the model says.\n   Open: the floor comes from blasts, and there is no B-cell truth set yet.'
             % (len(low), 100 * s_low['share'], 100 * p_low, 100 * SIG_FLOOR,
                dioscuri.cosine(sf.sigs['PTA_schweigkofler'], sf.sigs['SBS30']), 100 * s_30['share'],
                ', '.join('%s %.2f' % t for t in top), SIG_FLOOR),
             fontsize=10, color=INK, va='top', linespacing=1.4)
    footer(fig, 'Signatures: COSMIC v3.2 (GRCh38, via MutationalPatterns), SBSblood (Machado et al. 2022), PTA_schweigkofler '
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
    ax.set_xlabel('Composite coverage used (pooled rate)', fontsize=9.5)
    ax.set_ylabel('SNVs per diploid genome', fontsize=9.5)
    ax.legend(fontsize=9, frameon=False, loc='upper right')
    style(ax)
    panel_title(ax, 'Burden estimates for %s (95%% intervals)' % cell)
    fig.text(0.56, 0.8,
             'Reading the numbers\n\n'
             '- Weighting by 1 - P_artefact removes the artefacts the reads can see: %.0f -> %.0f at c >= 5.\n'
             '- At higher composite coverage both estimates fall: low-c candidates are rich in artefacts that\n'
             '  happen to look clean. The counts at c >= 8 are small, so the intervals are wide.\n'
             '- A remaining excess can come from artefacts on (nearly) all copies of their haplotype, which no\n'
             '  read-linkage method removes (page 4).\n\n'
             'What to expect for this cell\n\n'
             '- PQD6 was ~4 years old at diagnosis. Untreated blood stem/progenitor and naive B cells gain\n'
             '  roughly 15-20 SNVs per year after a few dozen at birth (literature, from memory): ~100-200\n'
             '  at age 4.\n'
             '- %s, however, was sampled at the chemotherapy relapse (~4.5 years). Chemotherapy,\n'
             '  e.g. thiopurines (SBS87), adds mutations to normal blood cells, so a higher burden is\n'
             '  plausible here.\n'
             '- 12-cell test, 4 healthy B cells at diagnosis (the untreated baseline): 164-310 SNVs\n'
             '  (posterior), at or above the expectation; blasts 3,500-4,900.\n\n'
             'Lower bound in another sense: candidates lost before Dioscuri (calling filters) are not counted.'
             % (b['burden_pooled'], b['burden_posterior'], cell),
             fontsize=10, color=INK, va='top', linespacing=1.5)
    footer(fig, 'Pooled Jeffreys rate over c >= c_min, power from the run\'s sampled blocks, d_c from gHet pairs. '
                'Shaded band: rough literature expectation for an untreated cell, not a measurement.')
    pdf.savefig(fig)
    plt.close(fig)


# first 12-cell PTATO run (20261204) refitted with Dioscuri 1.1.0 and re-filtered with the real ptatoCutoff.R /
# ptatoFilter.R; quoted, not computed here. cell: (single prior, CT_CpG, CT_other, other, supported single, context,
# PASS single, context)
CTX12 = [('BA69', .869, .786, .914, .796, 3, 4, 242, 242), ('BA74', .872, .782, .908, .839, 9, 10, 344, 343),
         ('BA75', .814, .583, .880, .758, 28, 31, 263, 262), ('BA79', .882, .728, .829, .957, 11, 22, 358, 363),
         ('BA87', .326, .145, .661, .098, 850, 828, 3736, 3689), ('BA88', .322, .215, .621, .113, 880, 886, 3748, 3745),
         ('BA90', .297, .140, .636, .087, 1006, 1006, 3776, 3774), ('BAB3', .357, .199, .679, .091, 1018, 956, 3950, 3825),
         ('BAH4', .259, .122, .616, .073, 1291, 1291, 4845, 4843), ('BAI4', .224, .104, .546, .070, 1280, 1274, 4847, 4846),
         ('BAI7', .258, .119, .619, .063, 1220, 1221, 4680, 4678), ('BAJ2', .222, .105, .548, .073, 1185, 1186, 4620, 4618)]
GROUP_STYLE = (('CT_CpG', 'C>T at CpG', '#1f6fb2'), ('CT_other', 'C>T elsewhere', '#c0392b'), ('other', 'All other SNVs', '#9e9e9e'))


def page_context(pdf, nz, models):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'New in 1.1.0: separate artefact priors for C>T',
          'Most PTA artefacts are C>T, so a C>T candidate is more likely an artefact before its reads are looked at. '
          'The share of artefacts is now learned per cell for three classes of SNV.')
    ax = fig.add_axes([0.06, 0.48, 0.55, 0.35])
    xs = np.arange(len(CTX12))
    for k, (_, lab, colr) in enumerate(GROUP_STYLE):
        ax.bar(xs + (k - 1) * 0.26, [c[2 + k] for c in CTX12], width=0.25, color=colr, label=lab)
    ax.plot(xs, [c[1] for c in CTX12], 'o', color=INK, ms=5, label='Single prior (1.0.0)')
    ax.set_xticks(xs)
    ax.set_xticklabels([c[0] for c in CTX12], fontsize=8.5)
    ax.set_ylim(0, 1.2)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_ylabel('Learned artefact prior', fontsize=9.5)
    ax.set_xlabel('Cell (BA69-BA79: healthy B cells; the rest: blasts)', fontsize=9.5)
    ax.legend(fontsize=8.5, frameon=False, loc='upper right', ncol=2)
    style(ax)
    panel_title(ax, 'A. Priors learned in 12 cells')
    ax = fig.add_axes([0.69, 0.48, 0.28, 0.35])
    blast = next(c for c in CTX12 if c[0] == 'BAH4')
    snv = models['SNV']
    ns = list(range(1, 21))
    lls = [dioscuri.candidate_logliks([(a, 0, 0, 0, 0.02)], nz, snv['phis']) for a in ns]
    for k, (_, lab, colr) in enumerate(GROUP_STYLE):
        ax.plot(ns, [dioscuri.artefact_posterior(x, snv, blast[2 + k])[0] for x in lls], color=colr, lw=2.2, label=lab)
    ax.plot(ns, [dioscuri.artefact_posterior(x, snv, blast[1])[0] for x in lls], color=INK, lw=1.4, ls='--',
            label='Single prior')
    ax.set_yscale('log')
    ax.set_xlim(1, 20)
    ax.set_xlabel('ALT fragments, no REF, on the mutated haplotype', fontsize=9.5)
    ax.set_ylabel('Probability of an artefact', fontsize=9.5)
    ax.legend(fontsize=8.5, frameon=False, loc='lower left')
    style(ax)
    panel_title(ax, 'B. Same reads, different class (priors of BAH4)')
    fig.text(0.06, 0.36,
             'Model\n'
             '- As before, but π depends on the class g of the SNV: C>T at a CpG site, any other C>T, or any other '
             'substitution (pyrimidine strand; needs --reference).\n'
             '- The φ distribution and the purity are shared. The three π and φ are fitted together by EM; purity is '
             'taken from the single-prior fit.\n'
             '- Each π_g is pulled towards the cell\'s single prior with the weight of %d candidates: '
             'π_g = (expected artefacts + %d π) / (n_g + %d).\n'
             '- Indels keep the single prior. DS and "contradicted" (DS < 1) do not depend on any prior.\n\n'
             'What the cells show\n'
             '- Blasts: C>T outside CpG is far more often an artefact (0.55-0.68) than C>T at CpG (0.10-0.22) or other '
             'SNVs (0.06-0.11). The single prior (0.22-0.36) is a compromise.\n'
             '- Healthy B cells: most candidates are artefacts in every class (0.58-0.96), so the split changes little. '
             'CpG groups there are small (25-35 candidates).' % ((dioscuri.PRIOR_STRENGTH,) * 3),
             fontsize=10, color=INK, va='top', linespacing=1.55)
    footer(fig, 'A: first 12-cell run (20261204) refitted with 1.1.0; the single-prior refit reproduced that run\'s classes '
                'exactly. B: likelihoods of the example cell of pages 2-3, one clean haplotype block (w = 0.02).')
    pdf.savefig(fig)
    plt.close(fig)


def page_context_effect(pdf):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'What the C>T priors change, and what to keep in mind',
          'PASS calls of PTATO with each prior: the PTAprob cutoff re-learned from the Dioscuri classes, then the '
          'PASS rule applied.')
    ax = fig.add_axes([0.06, 0.5, 0.5, 0.32])
    xs = np.arange(len(CTX12))
    diff = [c[8] - c[7] for c in CTX12]
    ax.bar(xs, diff, color=[INK] * len(diff), width=0.6)
    for x, d in zip(xs, diff):
        ax.text(x, d - 3 if d < 0 else d + 3, '%+d' % d, ha='center', va='top' if d < 0 else 'bottom', fontsize=8.5)
    ax.axhline(0, color=INK, lw=1)
    ax.set_xticks(xs)
    ax.set_xticklabels(['%s\n%d' % (c[0], c[7]) for c in CTX12], fontsize=8)
    ax.set_ylim(min(diff) - 22, 22)
    ax.set_ylabel('Change in PASS SNVs', fontsize=9.5)
    ax.set_xlabel('Cell, with its PASS SNVs under the single prior', fontsize=9.5)
    style(ax)
    panel_title(ax, 'A. Change per cell: 35,409 -> 35,228 PASS SNVs (-0.5%)')
    table = ['PASS calls, 8 related blasts (autosomes)',
             '',
             '%-22s %8s %9s %8s' % ('', 'single', 'context', 'change'),
             '%-22s %8d %9d %8d' % ('Shared by >= 4 cells', 3468, 3466, -2),
             '%-22s %8d %9d %8d' % ('Private to one cell', 8775, 8657, -118),
             '',
             'C>T outside CpG among',
             '%-22s %7.1f%% %8.1f%%' % ('  shared calls', 11.0, 11.0),
             '%-22s %7.1f%% %8.1f%%' % ('  private calls', 49.1, 48.5)]
    fig.text(0.61, 0.82, '\n'.join(table), family='monospace', fontsize=10, color=INK, va='top', linespacing=1.5)
    fig.text(0.06, 0.4,
             'Reading this\n'
             '- The calls removed are almost all private ones, which are the ones suspected to be artefacts. Shared '
             'calls are kept.\n'
             '- The effect is small. Private calls still carry about 4.4 times the share of non-CpG C>T of shared calls: '
             'this does not remove the artefact excess.\n'
             '- Most of the change is in two cells, where the PTAprob cutoff moved too (BA87 0.556 -> 0.551, BAB3 0.531 -> '
             '0.521) and so removed a few calls of other classes.\n\n'
             'Cautions\n'
             '- Real C>T mutations outside CpG (a treatment or other late process) now need more linked-read evidence. '
             'Signature results then depend partly on this assumption.\n'
             '- PTAprob already uses the sequence context, and the classes are the labels for its cutoff: context now '
             'enters at both places.\n'
             '- The signature check (page 4, QC panel D) keeps using the single-prior values, so that it stays '
             'independent of the substitution.\n\n'
             'Choosing\n'
             '- --artefact-prior context (default) or single; PTATO: thresholds.ini [Dioscuri] artefact_prior.\n'
             '- Both are always written: VCF DSPS / DSCS (single) and DSPX / DSCX (context); DSP / DSC are the chosen '
             'one. PTATO\'s annotated VCFs: DIOSCURI_*_SINGLE / _CONTEXT.\n'
             '- PASS and the PTAprob cutoff follow the chosen prior only.',
             fontsize=10, color=INK, va='top', linespacing=1.5)
    footer(fig, 'First 12-cell run (20261204), same inputs for both; refit from the Dioscuri tables, not from the BAMs. '
                'Private: PASS in one cell and not a candidate in any other. Numbers quoted, not computed by this script.')
    pdf.savefig(fig)
    plt.close(fig)


def page_next(pdf):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'What the tests showed, and the limits',
          'PQD6: 4 healthy B cells and 8 blasts from two relapses. Truth set: SNVs shared by >= 2 blasts and absent '
          'from the B cells (independent amplifications; PTA artefacts are private).')
    fig.text(0.06, 0.86,
             '12-cell test (details and figures: results/Dioscuri_1.0.0_PQD6_12cell_report.pdf)\n\n'
             '- Truth set, per-cell classes with the copy-number table: supported 90-98% (chemo relapse) and 97-98% '
             '(CAR-T relapse), contradicted 2-3%;\n   a fixed DS >= 10 reaches 52-60%.\n'
             '- Artefact prior: 0.81-0.90 in healthy B cells, 0.25-0.44 in blasts. Mean φ 0.50-0.57. Purity 0.00-0.02 '
             'in all 12 cells.\n'
             '- Supported SNVs in healthy B cells: 5-25 per cell (honest support is sparse there).\n'
             '- Admixture (8-cell test): one blast (BA89) had purity 0.03, flagged; its truth set suggests about 5%, so '
             'c can be underestimated.\n\n'
             'Limits\n\n'
             '1. Artefacts on (nearly) all copies of their haplotype are invisible to read linkage; P_artefact and the '
             'expected FDR are lower bounds.\n'
             '2. Copy number: after a gain or copy-neutral LOH a true mutation younger than the event sits on part of '
             'its haplotype\'s copies and looks like an artefact.\n'
             '   Give the regions with --cnv-table: required for cells that carry such events (otherwise they bias the '
             'model of the whole cell).\n'
             '3. One φ distribution and one purity per cell; the prior depends only on the substitution class (page 6), not on '
             'depth or region.\n'
             '4. Only about 30% of the candidates have a linked germline het and can be scored.\n'
             '5. Depth matters: a 12.9X blast was limited by its evidence (supported 85% with the table).\n\n'
             'Open\n\n'
             '- A B-cell truth set (signature floor; page 4) and the possible second artefact process in B cells.\n'
             '- Purity from clonal mutations when a clone has several cells.\n'
             '- Copy-number / LOH regions from PTATO itself; explicit m/k scoring for timing.',
             fontsize=10.5, color=INK, va='top', linespacing=1.55)
    footer(fig, 'Numbers on this page are quoted from the 8-cell and 12-cell reports, not computed by this script.')
    pdf.savefig(fig)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', default=os.path.join(DEFAULT_BASE, 'analysis', 'runs', 'D_default'))
    ap.add_argument('--cell', default='PQD6GTDBBAE9')
    ap.add_argument('--signatures', default=os.path.join(DEFAULT_BASE, 'signatures_PQD6.tsv'))
    ap.add_argument('--out', default=os.path.join(DOCS, 'method', 'Dioscuri_1.1.0_artefact_model.pdf'))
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
        page_context(pdf, nz, models)
        page_context_effect(pdf)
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
