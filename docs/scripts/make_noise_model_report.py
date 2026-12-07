#!/usr/bin/env python3
"""
Why Dioscuri needs a robust, depth-aware background discordance model, and what it changes: one PDF from a finished
Dioscuri run (its pairs.txt, txt, burden.txt and qc.tsv), plus a preview of the new QC report on the same data.

    python3 docs/scripts/make_noise_model_report.py [--run DIR] [--cell CELL] [--out PDF] [--preview-dir DIR]

Needs matplotlib, numpy, scipy (signature fit); imports dioscuri.py (the noise model, scoring, QC report) and
make_walker_2x_impact.py (signature helpers).

The run (default: the side-by-side run D of PQD6GTDBBAE9, Dioscuri 1.0.0 with one pooled epsilon) was made before the
noise model existed. Candidates are re-scored from the counts in its txt:
  - candidates linked through one haplotype block: exact (the block's fragments per haplotype are in the txt);
  - gHets that fail the genome-wide gHet QC are dropped; a candidate whose informative gHets all fail becomes
    unscored; with several blocks the pooled counts are scored as one block (approximation, ~1% of candidates);
  - the local gHet QC (neighbours within the candidate's window) needs the reads and is not applied.
The definitive numbers come from re-running Dioscuri; this report shows the expected direction and size.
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

import dioscuri  # noqa: E402
plt.rcParams.update(dioscuri.PLOT_RC)                 # shared publication-style axes
import make_walker_2x_impact as imp  # noqa: E402
from make_dioscuri_diagrams import (INK, INK2, GRID, MUT_FILL, MUT_EDGE, OTH_FILL, OTH_EDGE, title, footer,  # noqa: E402
                                  canvas, base, arrow)
from matplotlib.patches import FancyBboxPatch, Rectangle  # noqa: E402

DEFAULT_BASE = os.path.expanduser('~/PTATO/walker_side_by_side')
OLD, NEW, MODEL = '#7f7f7f', '#1b9e77', '#1b9e77'
CLASSES = ('contradicted', 'intermediate', 'supported')
NOISE = {}                    # the fitted noise model (set in main)
SIGNATURE_CHECK_TRUE = ('SBS1', 'SBSblood', 'SBS17a', 'SBS17b', 'SBS18', 'SBS37', 'SBS86', 'SBS87')  # no SBS30 (~PTA)
CLS_COL = {'contradicted': '#c0392b', 'intermediate': '#e0a100', 'supported': '#2e8b57', 'unscored': '#9e9e9e'}


# ------------------------------------------------------------------------------------------------------- loading
def load_pairs(path):
    rows = []
    with open(path) as f:
        next(f)
        for line in f:
            c = line.rstrip('\n').split('\t')
            rows.append((c[1], int(c[2]), int(c[3]), int(c[4]), int(c[5]), int(c[6]), int(c[7]),
                         None if c[8] == 'NA' else c[8]))
    return rows


def load_qc(path):
    out = {}
    with open(path) as f:
        next(f)
        for line in f:
            _, k, v = line.rstrip('\n').split('\t')
            out[k] = v
    return out


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def load_txt(path):
    out = []
    with open(path) as f:
        head = f.readline().rstrip('\n').split('\t')
        for line in f:
            r = dict(zip(head, line.rstrip('\n').split('\t')))
            r = {('DS' + k[2:] if k.startswith('WS') else k): v for k, v in r.items()}    # Walker-era column names
            gl = []
            for d in r['ghets'].split(';'):
                if d in ('', '.'):
                    continue
                pos, cnt, s = d.split(':')
                v = {x[:2]: int(x[2:]) for x in cnt.split(',') if not x.startswith('o')}
                gl.append((int(pos), v['Ra'], v['Rr'], v['Aa'], v['Ar']))
            r['ghet_list'] = gl
            out.append(r)
    return out


def ds_old(a0, r0, a1, r1, eps, phi=0.5):
    """The 3.0.0 score before 2026-11-30 (both orientations scored), for the decomposition of the changes."""
    lt, lf = [], []
    for am, rm, ao, ro in ((a0, r0, a1, r1), (a1, r1, a0, r0)):
        other = ao * math.log10(eps) + ro * math.log10(1 - eps)
        lt.append(am * math.log10(1 - eps) + rm * math.log10(eps) + other)
        lf.append(am * math.log10(phi) + rm * math.log10(1 - phi) + other)
    ws = -10 * (dioscuri.log10_sum_exp(lf) - dioscuri.log10_sum_exp(lt + lf))
    return max(ws, 0.0)


def rescore(txt_rows, nz, phi=0.5):
    """Per candidate: old DS (as run), orientation fix only, noise model; plus the QC-report fields."""
    flags = nz['flags']
    out = []
    for r in txt_rows:
        res = {'chrom': r['chrom'], 'pos': int(r['pos']), 'kind': r['type'], 'context': r['context'],
               'candidate': r['candidate'] == 'yes', 'known': False, 'vaf': num(r['vaf']),
               'nearest_ghet': num(r['nearest_ghet_bp']), 'ghets_in_window': int(num(r['ghets_in_window']) or 0),
               'same_read_fragments': int(num(r['same_read_fragments']) or 0),
               'mate_only_fragments': int(num(r['mate_only_fragments']) or 0),
               'fragments': int(num(r['fragments']) or 0), 'ghets_informative': int(num(r['ghets_informative']) or 0),
               'discordant_fraction': num(r['discordant_fraction']),
               'composite_c': None if r['composite_c'] == 'NA' else int(r['composite_c']),
               'DS_as_run': num(r['DS'])}
        pos = res['pos']
        inf = [g for g in r['ghet_list'] if g[1] + g[3] > 0]
        ok = [g for g in inf if (r['chrom'], g[0] - 1) not in flags]
        res['ghets_qc_failed'] = len(inf) - len(ok)
        if res['DS_as_run'] is None or not ok:
            res.update(DS=None, DS_single=None, DS_fixed=None, DS_orient=None, noise_w=None, n_link=None,
                       d_link=None, exact=None)
            out.append(res)
            continue
        blocks = int(num(r['haplotype_blocks']) or 0)
        if res['ghets_qc_failed'] == 0 and blocks == 1:
            counts = (int(r['mut_hap_alt']), int(r['mut_hap_ref']), int(r['other_hap_alt']), int(r['other_hap_ref']))
            exact = True
        elif len(ok) == 1:
            g = ok[0]
            counts = (g[1], g[2], g[3], g[4])
            exact = res['ghets_qc_failed'] == 0 or len(inf) - 1 == res['ghets_qc_failed']
        else:
            counts = (int(r['mut_hap_alt']), int(r['mut_hap_ref']), int(r['other_hap_alt']), int(r['other_hap_ref']))
            exact = False
        n = sum(counts)
        d = min(abs(g[0] - pos) for g in ok)
        w = dioscuri.noise_w(nz, n, d)
        res.update(DS=dioscuri.ds_haplotype(*counts, nz['eps'], phi, w, nz['q']),
                   DS_single=dioscuri.ds_haplotype(*counts, nz['eps_single'], phi),
                   DS_fixed=dioscuri.ds_haplotype(*counts, 0.001, phi),
                   DS_orient=dioscuri.ds_haplotype(*counts, nz['eps_single'], phi),
                   DS_old_check=ds_old(*counts, nz['eps_single'], phi), noise_w=w, n_link=n, d_link=d, exact=exact,
                   counts=counts)
        out.append(res)
    return out


def ds_class(ws):
    if ws is None:
        return 'unscored'
    return 'contradicted' if ws < 1 else ('supported' if ws >= 10 else 'intermediate')


# ------------------------------------------------------------------------------------------------------- pages
def style(ax, grid='y'):
    imp.style(ax, grid)


def page_need(pdf, cell, pairs, cfg, eps_res, nz):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'Why one epsilon per cell is not enough',
          'Germline het pairs linked by the same fragments (cell %s): a discordant fragment shows the alleles of '
          'both haplotypes. A true mutation shows such noise too; Dioscuri must know how much to expect.' % cell)
    usable = []
    for row in pairs:
        status, total, minor, _ = dioscuri.classify_pair(row, cfg)
        if status == 'usable':
            flagged = (row[0], row[1] - 1) in nz['flags'] or (row[0], row[2] - 1) in nz['flags']
            usable.append((total, minor, row[2] - row[1], flagged))
    # A: depth, before and after gHet QC
    ax = fig.add_axes([0.06, 0.5, 0.26, 0.32])
    edges = dioscuri.NOISE_DEPTH_BINS
    labs = ['%d-%d' % (a, b - 1) for a, b in zip(edges, edges[1:])] + ['%d+' % edges[-1]]

    def by_bin(sel, key):
        g = collections.defaultdict(lambda: [0, 0, 0])
        for t in sel:
            v = key(t)
            i = max(j for j, e in enumerate(edges) if v >= e)
            g[i][0] += t[1]
            g[i][1] += t[0]
            g[i][2] += 1
        return g
    allp = by_bin(usable, lambda t: t[0])
    okp = by_bin([t for t in usable if not t[3]], lambda t: t[0])
    xs = np.arange(len(edges))
    ax.plot(xs, [allp[i][0] / allp[i][1] for i in range(len(edges))], 'o-', color=OLD, lw=2,
            label='all usable pairs')
    ax.plot(xs, [okp[i][0] / okp[i][1] for i in range(len(edges))], 'o-', color=NEW, lw=2,
            label='after gHet QC')
    ax.axhline(nz['eps_single'], color=OLD, ls='--', lw=1)
    ax.text(len(edges) - 1, nz['eps_single'], 'single epsilon %.4f  ' % nz['eps_single'], fontsize=8.5, color=OLD,
            ha='right', va='bottom')
    ax.set_xticks(xs)
    ax.set_xticklabels(labs)
    ax.set_xlabel('Fragments linking the pair (depth)', fontsize=9.5)
    ax.set_ylabel('Discordant fragments per fragment', fontsize=9.5)
    ax.legend(fontsize=8.5, frameon=False, loc='upper left')
    style(ax)
    ax.set_title('A. Discordance rises with depth', fontsize=11, weight='bold', loc='left', color=INK)
    # B: share of all fragments and of discordant fragments by depth (why the pooled estimate is high)
    ax = fig.add_axes([0.39, 0.5, 0.26, 0.32])
    tot_f = sum(allp[i][1] for i in allp)
    tot_k = sum(allp[i][0] for i in allp)
    ax.bar(xs - 0.2, [allp[i][1] / tot_f for i in range(len(edges))], width=0.38, color='#c6dbef',
           label='share of all fragments')
    ax.bar(xs + 0.2, [allp[i][0] / tot_k for i in range(len(edges))], width=0.38, color='#08519c',
           label='share of discordant fragments')
    ax.set_xticks(xs)
    ax.set_xticklabels(labs)
    ax.set_xlabel('Fragments linking the pair (depth)', fontsize=9.5)
    ax.set_ylabel('Share', fontsize=9.5)
    ax.legend(fontsize=8.5, frameon=False)
    style(ax)
    ax.set_title('B. Deep pairs dominate the pooled estimate', fontsize=11, weight='bold', loc='left', color=INK)
    # C: discordance per pair, flagged vs not
    ax = fig.add_axes([0.72, 0.5, 0.25, 0.32])
    bins_d = [i / 40 for i in range(13)]
    ax.hist([[t[1] / t[0] for t in usable if not t[3]], [t[1] / t[0] for t in usable if t[3]]], bins=bins_d,
            stacked=True, color=[NEW, '#e08214'], label=['pairs of QC-passed gHets', 'pair with a QC-failed gHet'])
    ax.set_yscale('log')
    ax.set_xlabel('Minor-combination fraction per pair', fontsize=9.5)
    ax.set_ylabel('Pairs', fontsize=9.5)
    ax.legend(fontsize=8.5, frameon=False)
    style(ax)
    ax.set_title('C. A few gHets are out of step', fontsize=11, weight='bold', loc='left', color=INK)
    # D: distance
    ax = fig.add_axes([0.06, 0.1, 0.26, 0.28])
    dedges = dioscuri.NOISE_DIST_BINS
    dl = ['%d-%d' % (a, b) for a, b in zip(dedges, dedges[1:])] + ['%d+' % dedges[-1]]
    g = collections.defaultdict(lambda: [0, 0, 0])
    for t in usable:
        if t[3]:
            continue
        i = max(j for j, e in enumerate(dedges) if t[2] >= e)
        g[i][0] += t[1]
        g[i][1] += t[0]
        g[i][2] += 1
    keep = [i for i in sorted(g) if g[i][2] >= 50]
    ax.plot(range(len(keep)), [g[i][0] / g[i][1] for i in keep], 'o-', color=NEW, lw=2)
    for j, i in enumerate(keep):
        ax.text(j, g[i][0] / g[i][1], '  n=%d' % g[i][2], fontsize=7.5, color=INK2, va='center')
    ax.set_xticks(range(len(keep)))
    ax.set_xticklabels([dl[i] for i in keep])
    ax.set_xlabel('Distance between the gHets (bp)', fontsize=9.5)
    ax.set_ylabel('Discordant fragments per fragment', fontsize=9.5)
    style(ax)
    ax.set_title('D. ... and with distance (after gHet QC)', fontsize=11, weight='bold', loc='left', color=INK)
    fig.text(0.39, 0.37,
             'What this means\n\n'
             '- Most loci are clean: about %.1f discordant fragments per 1,000 (a few at most at 15x).\n'
             '- Deeper and longer links are noisier. The pattern fits PTA: over-amplified regions and template\n'
             '  switching (chimeras) between the two homologues during amplification, more likely the further\n'
             '  apart the two sites are.\n'
             '- %d gHets (%.1f%% of usable pairs involve them) are out of step with most of their neighbours:\n'
             '  false het calls, copy-number changes, paralogous sequence.\n'
             '- One pooled epsilon (%.4f) mixes all of this. It is dominated by deep pairs and bad gHets, so it\n'
             '  is ~10x too high for the typical (shallow, clean) locus, where one REF fragment is then wrongly\n'
             '  forgiven. Once bad gHets are removed, even the deepest pairs stay below it (A, green).'
             % (1000 * nz['eps'], nz['ghets_flagged'],
                100 * sum(1 for t in usable if t[3]) / max(1, len(usable)), nz['eps_single']),
             fontsize=10, color=INK, va='top', linespacing=1.5)
    footer(fig, 'Usable pairs: >= %d fragments, both haplotypes seen, minor fraction <= %s. gHet QC: >= %d judged pairs, '
                '>= %d%% of them with >= 2 discordant fragments and > %d%% discordance.'
           % (cfg['epsilon_min_fragments'], cfg['epsilon_max_pair_discordance'], cfg['ghet_qc_min_pairs'],
              100 * cfg['ghet_qc_bad_share'], 100 * cfg['ghet_qc_pair_discordance']))
    pdf.savefig(fig)
    plt.close(fig)


def page_template_switch(pdf, nz):
    """Cartoon: how template switching between the two homologues makes a discordant (chimeric) fragment."""
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'What is template switching, and why does it look like noise?',
          'During PTA a newly copied strand can jump from one homologue to the other. The copy is a chimera: '
          'the first part comes from one haplotype, the rest from the other.')
    ax = canvas(fig, [0.03, 0.08, 0.94, 0.8], xlim=(0, 200), ylim=(0, 100))
    tw = 2.2

    def strand(x0, x1, y, fill, edge, h=tw):
        ax.add_patch(FancyBboxPatch((x0, y - h / 2), x1 - x0, h, boxstyle='round,pad=0,rounding_size=0.8',
                                    facecolor=fill, edgecolor=edge, lw=1.0, zorder=2))

    def head(x, y, text):
        ax.text(x, y, text, fontsize=11.5, weight='bold', color=INK, va='top')

    def note(x, y, text, size=9.5):
        ax.text(x, y, text, fontsize=size, color=INK2, va='top', linespacing=1.45)

    # step 1: the two homologues
    head(1, 99, '1. Two copies of every region')
    for y, fill, edge, g, c, lab in ((86, MUT_FILL, MUT_EDGE, 'G', 'T', 'haplotype carrying the mutation'),
                                     (75, OTH_FILL, OTH_EDGE, 'A', 'C', 'other haplotype')):
        strand(3, 55, y, fill, edge)
        base(ax, 16, y, g, g == 'G', h=4.6, w=2.8)
        base(ax, 42, y, c, c == 'T', h=4.6, w=2.8)
        ax.text(3, y - 4.2, lab, fontsize=8.5, color=INK2, va='top')
    ax.text(16, 92.5, 'gHet', ha='center', fontsize=8.5, color=INK2)
    ax.text(42, 92.5, 'candidate', ha='center', fontsize=8.5, color=INK2)
    note(3, 66, 'A true mutation (T) sits on one haplotype only.\nIts gHet allele (G) tells which one.')
    # step 2: the switch
    head(68, 99, '2. The new strand switches homologue')
    xg, xc = 82, 112
    for y, fill, edge, g, c in ((86, MUT_FILL, MUT_EDGE, 'G', 'T'), (68, OTH_FILL, OTH_EDGE, 'A', 'C')):
        strand(70, 130, y, fill, edge)
        base(ax, xg, y, g, g == 'G', h=4.6, w=2.8)
        base(ax, xc, y, c, c == 'T', h=4.6, w=2.8)
    ax.plot([70, 96], [81.3, 81.3], color=INK, lw=2.4, zorder=3, solid_capstyle='round')
    ax.annotate('', xy=(101, 73.2), xytext=(96, 81.3),
                arrowprops=dict(arrowstyle='-', color=INK, lw=2.4, ls=(0, (2, 1.5)),
                                connectionstyle='arc3,rad=-0.35'), zorder=3)
    ax.annotate('', xy=(127, 73.2), xytext=(101, 73.2),
                arrowprops=dict(arrowstyle='-|>', color=INK, lw=2.4, mutation_scale=16), zorder=3)
    base(ax, xg, 81.3, 'G', True, h=3.6, w=2.4)
    base(ax, xc, 73.2, 'C', False, h=3.6, w=2.4)
    ax.text(102.5, 79.5, 'switch', fontsize=9, color=INK, style='italic')
    ax.text(70, 77.8, 'new copy', fontsize=8.5, color=INK2, va='top')
    note(70, 62, 'The polymerase displaces the strand it has just made. Its loose end\ncan pair with the same '
                 'sequence on the other homologue and be\nextended there.')
    # step 3: the chimera is sequenced
    head(140, 99, '3. The copy is sequenced as a chimera')
    ax.add_patch(FancyBboxPatch((142, 84), 24, 4.4, boxstyle='round,pad=0,rounding_size=1.2', facecolor=MUT_FILL,
                                edgecolor=MUT_EDGE, lw=1.0, zorder=2))
    ax.add_patch(FancyBboxPatch((166, 84), 30, 4.4, boxstyle='round,pad=0,rounding_size=1.2', facecolor=OTH_FILL,
                                edgecolor=OTH_EDGE, lw=1.0, zorder=2))
    base(ax, 154, 86.2, 'G', True, h=4.6, w=2.8)
    base(ax, 182, 86.2, 'C', False, h=4.6, w=2.8)
    note(142, 80, 'Dioscuri reads this fragment as: gHet allele of the mutated\nhaplotype (G) with REF at the '
                  'candidate (C), so a REF\nfragment on the mutated haplotype.\n\n'
                  'The opposite switch (A then T) gives an ALT fragment on\nthe other haplotype.\n\n'
                  'Between two gHets, a switch joins one haplotype\'s allele at\nthe first gHet to the other '
                  'haplotype\'s allele at the second:\na "discordant" fragment. This is what the germline pairs\n'
                  'measure, and what the noise model fits.')
    ax.plot([2, 198], [50, 50], color=GRID, lw=1)
    # bottom left: distance
    head(1, 47, 'Why it rises with distance ...')
    for y0, gap, lab in ((36, 14, 'sites 100 bp apart'), (22, 34, 'sites 300 bp apart')):
        strand(4, 50, y0 + 2.6, MUT_FILL, MUT_EDGE, h=1.6)
        strand(4, 50, y0 - 2.6, OTH_FILL, OTH_EDGE, h=1.6)
        x1, x2 = 10, 10 + gap
        for x in (x1, x2):
            ax.plot([x, x], [y0 - 4, y0 + 4], color=INK, lw=1.4, zorder=3)
        ax.add_patch(Rectangle((x1, y0 - 1.5), gap, 3, facecolor='#e08214', alpha=0.25, edgecolor='none'))
        ax.text(52, y0, lab, fontsize=8.5, color=INK2, va='center')
    note(4, 15, 'Only a switch between the two sites (shaded) mixes\nthem up. The further apart, the more room '
                'for one.')
    # bottom middle: depth (copy tree)
    head(68, 47, '... and with depth')
    lv = [(86, [104]), (78, [92, 116]), (70, [86, 98, 110, 122]), (62, [83, 89, 95, 101, 107, 113, 119, 125])]
    chim = {(1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2), (3, 3)}
    ys = [40, 32, 24, 16]
    for li, (_, xs) in enumerate(lv):
        for xi, x in enumerate(xs):
            if li:
                px = lv[li - 1][1][xi // 2]
                ax.plot([px, x], [ys[li - 1] - 1.2, ys[li] + 1.2], color='#9e9e9e', lw=0.8, zorder=1)
            w = 4.6 if li < 3 else 4.2
            if (li, xi) in chim:
                ax.add_patch(Rectangle((x - w / 2, ys[li] - 1), w / 2, 2, facecolor=MUT_FILL, edgecolor=MUT_EDGE,
                                       lw=0.8, zorder=2))
                ax.add_patch(Rectangle((x, ys[li] - 1), w / 2, 2, facecolor=OTH_FILL, edgecolor=OTH_EDGE, lw=0.8,
                                       zorder=2))
            else:
                ax.add_patch(Rectangle((x - w / 2, ys[li] - 1), w, 2, facecolor=MUT_FILL, edgecolor=MUT_EDGE,
                                       lw=0.8, zorder=2))
    ax.text(94, 34.5, 'switch', fontsize=8, color=INK, style='italic', ha='right')
    note(131, 41, 'Every copy round is\nanother chance to switch;\na chimera made early is\ncopied again '
                  'and again.\nOver-amplified (deep)\nregions were copied the\nmost, so more of their\nfragments '
                  'can be chimeric.', size=9)
    note(70, 11, 'copy rounds (top to bottom)', size=8.5)
    # bottom right: what Dioscuri does
    ax.add_patch(FancyBboxPatch((160, 16), 38, 30, boxstyle='round,pad=0,rounding_size=1.5', facecolor='#f3f3f3',
                                edgecolor='#bdbdbd', lw=1.0))
    ax.text(162, 44, 'What Dioscuri does with it', fontsize=10.5, weight='bold', color=INK, va='top')
    note(162, 39.5, 'Noise model: most loci are clean\n(%.1f discordant fragments per\n1,000); some are noisy (%.0f per '
                    '100).\nThe share of noisy loci w rises\nwith depth and distance.\n\n'
                    'Not the same as a PTA artefact:\na copy error puts ALT on about\nhalf of one haplotype\'s copies '
                    '\n(the φ model).' % (1000 * nz['eps'], 100 * nz['q']), size=9)
    fig.text(0.03, 0.035, 'Simplified. In MDA/PTA, chimeras arise mainly when displaced new strands re-prime on '
                          'similar sequence (Lasken & Stockwell 2007, BMC Biotechnol). Most join nearby inverted or '
                          'distant sequence;\nsuch read pairs are removed by the read filters (proper pairs, MAPQ, '
                          'insert size). Only switches between the two homologues at the same locus look like '
                          'haplotype discordance.', fontsize=7.5, color=INK2, va='top', linespacing=1.4)
    pdf.savefig(fig)
    plt.close(fig)


def depth_distance_summary(pairs, cfg, nz):
    """Numbers for the depth-vs-distance note: depth of short and long links, stratified discordance, odds ratios."""
    a = np.array(dioscuri.noise_pairs(pairs, cfg, nz['flags']), float)
    n, k, d = a[:, 0], a[:, 1], a[:, 2]
    short, long_ = d < 100, d >= 300
    mid = (n >= 10) & (n < 20)
    r_s = k[mid & (d < 150)].sum() / n[mid & (d < 150)].sum()
    r_l = k[mid & long_].sum() / n[mid & long_].sum()
    b, c = nz['w_coef'][1], nz['w_coef'][2]
    return (n[short].mean(), n[long_].mean(), r_l / r_s, r_l, r_s,
            math.exp(b * math.log(nz['caps'][0] / 4)), nz['caps'][0], math.exp(c * nz['caps'][1] / 1000), nz['caps'][1])


def page_model(pdf, cell, pairs, cfg, nz):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'The noise model: clean loci, noisy loci, and how many of each',
          'Every locus is clean (discordant fragments at ε) or noisy (at q); the chance that a locus is noisy, w, '
          'grows with depth and distance. Fitted per cell on the gHet pairs (EM), then used for every candidate.')
    ax = fig.add_axes([0.06, 0.5, 0.26, 0.32])
    ns = list(range(2, 61))
    for d, colr in zip((100, 200, 300, 400), ('#c7e9c0', '#74c476', '#31a354', '#006d2c')):
        ax.plot(ns, [dioscuri.noise_w(nz, n, d) for n in ns], color=colr, lw=2.2, label='%d bp' % d)
    ax.axvline(nz['caps'][0], color=INK2, ls=':', lw=0.8)
    ax.set_ylim(0, 0.7)
    ax.set_xlabel('Fragments at the locus (depth)', fontsize=9.5)
    ax.set_ylabel('Share of noisy loci w', fontsize=9.5)
    ax.legend(fontsize=8.5, frameon=False, title='link distance', title_fontsize=8.5)
    style(ax)
    ax.set_title('A. Share of noisy loci', fontsize=11, weight='bold', loc='left', color=INK)
    for i, (by, xl) in enumerate((('depth', 'Fragments linking the pair (depth)'),
                                  ('distance', 'Distance between the gHets (bp)'))):
        ax = fig.add_axes([0.39 + i * 0.33, 0.5, 0.26, 0.32])
        cal = dioscuri.noise_calibration(pairs, cfg, nz, by, 50)
        xs = np.arange(len(cal))
        obs = [c[5] for c in cal]
        ax.errorbar(xs, obs, yerr=[[o - c[6] for o, c in zip(obs, cal)], [c[7] - o for o, c in zip(obs, cal)]],
                    fmt='o', color=INK, ms=5, capsize=2, label='observed (95% CI)')
        ax.plot(xs, [c[8] for c in cal], color=MODEL, lw=2.2, label='noise model')
        ax.axhline(nz['eps_single'], color=OLD, ls='--', lw=1, label='single epsilon')
        ax.set_xticks(xs)
        ax.set_xticklabels([c[0] for c in cal])
        ax.set_ylim(0, max(max(c[7] for c in cal), nz['eps_single']) * 1.15)
        ax.set_xlabel(xl, fontsize=9.5)
        ax.set_ylabel('Discordant fragments per fragment', fontsize=9.5)
        ax.legend(fontsize=8.5, frameon=False, loc='center right' if by == 'depth' else 'lower right')
        style(ax)
        ax.set_title('%s. Calibration by %s (pairs after gHet QC)' % ('BC'[i], by), fontsize=11, weight='bold',
                     loc='left', color=INK)
    fig.text(0.06, 0.39,
             'Fitted for %s\n\n'
             'ε (clean loci) = %.4f per fragment     q (noisy loci) = %.3f per fragment\n'
             'w = logistic(%.2f + %.2f ln(depth) + %.2f distance[kb]); depth and distance capped at %d fragments / %d bp '
             '(99th percentiles of the pairs)\n'
             'w at 8 fragments over 100 bp: %.3f;  at 20 over 150 bp: %.3f;  at 40 over 300 bp: %.3f\n'
             '%d gHets failed QC and are not used; %d usable pairs remain.\n'
             'Depth and distance both matter, but C hides part of the distance effect: long links have fewer fragments '
             '(mean %.1f at < 100 bp, %.1f at 300+ bp).\n'
             'At the same depth, discordance is about %.1fx higher at 300+ bp than at < 150 bp (pairs with 10-19 '
             'fragments: %.4f vs %.4f). Over the observed ranges\n'
             'the fitted odds of a noisy locus rise %.0fx with depth (4 to %d fragments) and %.0fx with distance '
             '(0 to %d bp).'
             % (cell, nz['eps'], nz['q'], nz['w_coef'][0], nz['w_coef'][1], nz['w_coef'][2], nz['caps'][0],
                nz['caps'][1], dioscuri.noise_w(nz, 8, 100), dioscuri.noise_w(nz, 20, 150), dioscuri.noise_w(nz, 40, 300),
                nz['ghets_flagged'], nz['pairs_after_qc'], *depth_distance_summary(pairs, cfg, nz)),
             fontsize=10, color=INK, va='top', linespacing=1.6)
    fig.text(0.06, 0.155,
             'In the score (dioscuri.ds_haplotype): the true-mutation model of the mutated haplotype becomes\n'
             '    P(ALT a, REF r | true) = (1 - w) (1 - ε)^a ε^r + w (1 - q)^a q^r,   w = w(depth of the link, distance '
             'to the gHet)\n'
             'The artefact model (ALT on a fraction φ = 0.5 of the haplotype\'s copies) is unchanged, so an artefact '
             'with REF on about half of its fragments\nstays contradicted; a true mutation with 1-2 REF fragments at a '
             'deep, noisy locus is no longer rejected, and one REF fragment at a shallow clean locus counts fully.',
             fontsize=10, color=INK, va='top', linespacing=1.6)
    footer(fig, 'Same EM and features as dioscuri.estimate_noise (2026-11-30). Bins with < 50 pairs not shown.')
    pdf.savefig(fig)
    plt.close(fig)


def page_curves(pdf, nz):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'What the model does to one candidate',
          'DS against ALT fragments on the mutated haplotype, with 0, 1 or 2 REF fragments there, at a shallow and a '
          'deep locus (other haplotype: 0 / 20 fragments), 150 bp from the gHet.')
    for i, (other, lab) in enumerate(((0, 'shallow locus'), (20, 'deep locus (+20 fragments of the other haplotype)'))):
        ax = fig.add_axes([0.06 + i * 0.48, 0.18, 0.4, 0.6])
        ns = list(range(1, 26))
        for r, colr in ((0, '#1b9e77'), (1, '#d95f02'), (2, '#7570b3')):
            ax.plot(ns, [imp.lws(ds_old(a, r, 0, other, nz['eps_single'])) for a in ns], color=colr, lw=1.3, ls=':')
            ax.plot(ns, [imp.lws(dioscuri.ds_haplotype(a, r, 0, other, nz['eps'], 0.5,
                                                     dioscuri.noise_w(nz, a + r + other, 150), nz['q'])) for a in ns],
                    color=colr, lw=2.4, label='%d REF on the mutated haplotype' % r)
        top = 1.7
        ax.axhspan(imp.lws(10), top, color='#d5ecd9', lw=0, zorder=0)
        ax.axhspan(0, imp.lws(1), color='#f6d5d1', lw=0, zorder=0)
        ax.set_ylim(0, top)
        ax.set_xlim(1, 25)
        imp.ws_ticks(ax, top)
        ax.set_xlabel('ALT fragments on the mutated haplotype', fontsize=10)
        ax.set_ylabel('DS', fontsize=10)
        style(ax)
        ax.set_title(lab, fontsize=12, weight='bold', loc='left', color=INK)
        if i == 0:
            ax.legend(fontsize=9, frameon=False, loc='upper left')
    fig.lines.append(plt.Line2D([0.06, 0.085], [0.86, 0.86], color=INK2, lw=2.4, transform=fig.transFigure))
    fig.text(0.09, 0.86, 'noise model (solid)', fontsize=9.5, color=INK, va='center')
    fig.lines.append(plt.Line2D([0.22, 0.245], [0.86, 0.86], color=INK2, lw=1.3, ls=':', transform=fig.transFigure))
    fig.text(0.25, 0.86, 'before: single epsilon %.4f, both orientations (dotted)' % nz['eps_single'], fontsize=9.5,
             color=INK, va='center')
    fig.text(0.06, 0.07,
             'One REF fragment now weighs as it should at a clean locus (ε ≈ %.3f; the old single epsilon %.3f forgave '
             'it). At the deep locus REF fragments are tolerated a little more than at\nthe shallow one (noisy loci '
             'are more common there), but still less than before: in this cell the single epsilon overstated the '
             'noise at every depth once bad gHets are removed.\nClean evidence: DS per fragment rises slightly '
             '(smaller ε). The dotted curves also show the old orientation artefact: 1-2 ALT with REF scored higher '
             'than more ALT.' % (nz['eps'], nz['eps_single']),
             fontsize=9.5, color=INK, linespacing=1.5)
    footer(fig, 'Green band: supported (DS >= 10), red band: contradicted (DS < 1), thresholds as configured now.')
    pdf.savefig(fig)
    plt.close(fig)


def page_impact(pdf, cell, rows, sig_args):
    sc = [r for r in rows if r['DS_as_run'] is not None]
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'Impact on the test cell',
          '%s: %d candidates scored in the run (Dioscuri 1.0.0, single epsilon); re-scored with gHet QC, the noise model '
          'and the orientation fix.' % (cell, len(sc)))
    # class change table
    ax = fig.add_axes([0.11, 0.6, 0.26, 0.22])
    ax.axis('off')
    cols = list(CLASSES) + ['unscored']
    tab = [[sum(1 for r in sc if ds_class(r['DS_as_run']) == a and ds_class(r['DS']) == b) for b in cols]
           for a in CLASSES]
    t = ax.table(cellText=[[str(v) for v in row] for row in tab], rowLabels=list(CLASSES),
                 colLabels=list(cols), loc='center', cellLoc='center')
    t.auto_set_font_size(False)
    t.set_fontsize(9)
    t.scale(1, 1.8)
    for (i, j), cell_ in t.get_celld().items():
        cell_.set_edgecolor('#cccccc')
        if i > 0 and j >= 0 and j == i - 1:
            cell_.set_facecolor('#eef5ee')
    ax.set_title('A. Classes before (rows) and now (columns)', fontsize=11, weight='bold', loc='left', color=INK)
    # decomposition of the changes
    ax = fig.add_axes([0.42, 0.53, 0.24, 0.29])
    steps = [('before (as run)', 'DS_as_run'), ('+ orientation fix', 'DS_orient'), ('+ gHet QC and\nnoise model', 'DS')]
    for j, (lab, key) in enumerate(steps):
        cnt = collections.Counter(ds_class(r[key]) for r in sc)
        bottom = 0
        for c in ('contradicted', 'intermediate', 'supported', 'unscored'):
            ax.bar(j, cnt[c], bottom=bottom, color=CLS_COL[c], width=0.6, edgecolor='white')
            if cnt[c] >= 15:
                ax.text(j, bottom + cnt[c] / 2, str(cnt[c]), ha='center', va='center', fontsize=8.5, color='white')
            bottom += cnt[c]
    ax.set_xticks(range(3))
    ax.set_xticklabels([s[0] for s in steps], fontsize=8.5)
    ax.set_ylabel('Candidates', fontsize=9.5)
    style(ax)
    ax.set_title('B. Step by step', fontsize=11, weight='bold', loc='left', color=INK)
    # DS vs depth before / now
    for i, (key, lab) in enumerate((('DS_as_run', 'before'), ('DS', 'now'))):
        ax = fig.add_axes([0.73, 0.53 + 0 * i, 0.24, 0.29]) if i == 0 else fig.add_axes([0.73, 0.12, 0.24, 0.29])
        sel = [r for r in sc if r[key] is not None]
        x = [r['fragments'] for r in sel]
        y = [imp.lws(r[key]) for r in sel]
        ax.axhspan(imp.lws(10), 1.8, color='#d5ecd9', lw=0, zorder=0)
        ax.axhspan(0, imp.lws(1), color='#f6d5d1', lw=0, zorder=0)
        ax.scatter(x, y, s=9, alpha=0.55, color=OLD if i == 0 else NEW, edgecolor='none')
        deep = [r for r in sel if r['fragments'] >= 20]
        n_sup = sum(1 for r in deep if r[key] >= 10)
        ax.text(0.98, 0.96, '>= 20 fragments: %d of %d supported' % (n_sup, len(deep)), transform=ax.transAxes,
                ha='right', va='top', fontsize=8.5, color=INK)
        ax.set_ylim(0, 1.8)
        imp.ws_ticks(ax, 1.8)
        ax.set_xlabel('Informative fragments', fontsize=9.5)
        ax.set_ylabel('DS', fontsize=9.5)
        style(ax, None)
        ax.set_title('%s. DS vs depth, %s' % ('CD'[i], lab), fontsize=11, weight='bold', loc='left', color=INK)
    # artefact share by class, before / now (signature fit)
    ax = fig.add_axes([0.05, 0.12, 0.6, 0.28])
    chans, sigs, cosmic, art = sig_args
    true_sigs = [cosmic[n] for n in SIGNATURE_CHECK_TRUE]
    idx = set(chans)
    x = 0
    ticks, tl = [], []
    for key, lab, colr in (('DS_as_run', 'before', OLD), ('DS', 'now', NEW)):
        for c in CLASSES:
            ctx = [r['context'] for r in sc if r['kind'] == 'SNV' and r['context'] in idx and ds_class(r[key]) == c]
            if len(ctx) >= 10:
                est, lo, hi = imp.artefact_share(ctx, chans, sigs[art], true_sigs)
                print('signature share %s %s: n=%d %.2f (%.2f-%.2f)' % (lab, c, len(ctx), est, lo, hi))
                ax.bar(x, est, color=colr, width=0.7)
                ax.plot([x, x], [lo, hi], color=INK, lw=1)
                ax.text(x, min(hi, 1.0) + 0.02, 'n=%d' % len(ctx), fontsize=8, color=INK2, ha='center')
            ticks.append(x)
            tl.append('%s\n%s' % (c, lab))
            x += 1
        x += 0.6
    ax.set_xticks(ticks)
    ax.set_xticklabels(tl, fontsize=8.5)
    ax.set_ylim(0, 1.15)
    ax.set_ylabel('Artefact share of the profile', fontsize=9.5)
    style(ax)
    ax.set_title('E. Artefact share of each class (SNVs; signature fit %s vs dataset signatures; bootstrap 90%%)' % art,
                 fontsize=11, weight='bold', loc='left', color=INK)
    deep = [r for r in sc if r['DS'] is not None and r['fragments'] >= 20]
    if deep:
        fr = sorted(r['counts'][1] / (r['counts'][0] + r['counts'][1]) for r in deep)
        exp_disc = sum((1 - r['noise_w']) * r_eps + r['noise_w'] * r_q for r, r_eps, r_q in
                       ((r, NOISE['eps'], NOISE['q']) for r in deep)) / len(deep)
        fig.text(0.05, 0.545,
                 'Why deep candidates stay contradicted (>= 20 fragments, n = %d):\nmedian REF share on the '
                 'mutated haplotype %.2f; %d%% have >= 20%% REF,\nwhile the germline noise expected there is %.1f%%. '
                 'They look like\nartefacts (REF on about half of the haplotype), not like noisy\ntrue mutations '
                 '(C, D).'
                 % (len(deep), fr[len(fr) // 2], round(100 * sum(f >= 0.2 for f in fr) / len(fr)), 100 * exp_disc),
                 fontsize=8.5, color=INK, va='top', linespacing=1.4)
    n_exact = sum(1 for r in sc if r.get('exact'))
    footer(fig, 'Re-scored from the run\'s txt: %d of %d scored candidates exactly (one haplotype block), the rest '
                'approximately; the local gHet QC needs the reads and is not applied. Re-run Dioscuri for the '
                'definitive numbers.' % (n_exact, len(sc)))
    pdf.savefig(fig)
    plt.close(fig)


def page_limits(pdf):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'What the noise model does not solve',
          'It calibrates the noise a true mutation shows; it does not change what an artefact looks like.')
    fig.text(0.06, 0.82,
             '1. Artefacts on most of their haplotype\'s copies. The artefact model still assumes the artefact sits on '
             'half of the copies (φ = 0.5). In PTA an early copy error\n    followed by loss of the sister copies can '
             'put it on nearly all of them; such an artefact looks like a true mutation, and at deep, noisy loci the\n'
             '    model now forgives a REF fragment or two more readily. Next step: learn the distribution of φ and the '
             'share of artefacts among the candidates\n    per cell (EM over the candidates), so that DS becomes a '
             'calibrated posterior and thresholds can be set on P(artefact).\n\n'
             '2. Priors. DS still assumes a candidate is as likely to be an artefact as a mutation. Signature fits '
             'suggest 80-98% of candidates are artefacts in this cell.\n\n'
             '3. Thresholds. Supported (DS >= 10) and contradicted (DS < 1) are unchanged. On this cell DS 10-20 still '
             'looked largely artefact-like (see\n    Walker_2.2.0_coverage_imbalance.pdf, page 5); revisit after 1-2, '
             'on more cells.\n\n'
             '4. Chimeras between distant loci (not the two homologues) are removed by the read filters (proper pairs, '
             'MAPQ, insert size), not by this model.',
             fontsize=11, color=INK, va='top', linespacing=1.6)
    footer(fig, 'See FUTURE_METHOD_AND_PAPER.md for the plan.')
    pdf.savefig(fig)
    plt.close(fig)


# ---------------------------------------------------------------------------------------------- QC preview
def qc_preview(out_dir, cell, run, pairs, cfg, eps_res, nz, rows, qc_old):
    """The new QC report drawn on the re-scored candidates (dioscuri.write_qc_pdf), burden recomputed."""
    wcfg = dict(cfg)
    wcfg.update({'output': os.path.join(out_dir, cell + '.dioscuri_preview'), 'cells': [cell],
                 'somatic': cell + '.somatic.vcf.gz (re-scored from run D)', 'germline': 'germline.vcf.gz',
                 'ghet_sample': 'PQD6GBDBMS1', 'mate_linkage': True, 'min_mapq': 20, 'min_bq': 20,
                 'max_insert': 1000, 'legacy_scoring': False, 'qc_ds_low': 1.0, 'qc_ds_high': 10.0,
                 'reference': 'yes', 'profile_min_fragments': 3, 'profile_min_variants': 20,
                 'artefact_fraction': 0.5, 'signatures_path': cfg['signatures_path'],
                 'signatures': dioscuri.load_signatures(cfg['signatures_path'], ['SBSblood']),
                 'burden_min_c': 5, 'burden_max_c': 30, 'burden_block_size': 100000,
                 'artefact_model': True, 'artefact_model_min_candidates': 50, 'max_fdr': 0.1, 'max_call_p': 0.5,
                 'purity': None, 'cnv': {}, 'cnv_table': None, 'signature_floor': None})
    sig_file = os.path.join(DEFAULT_BASE, 'signatures_PQD6.tsv')
    if os.path.exists(sig_file):
        allsig = dict(dioscuri.load_signatures(sig_file, []))
        wcfg['signature_check'] = {'artefact': ('PTA_schweigkofler', allsig['PTA_schweigkofler']),
                                   'true': [(n, allsig[n]) for n in SIGNATURE_CHECK_TRUE]}
    qrows = []
    for r in rows:
        r2 = dict(r)
        r2['ghets_in_window'] = r['ghets_in_window']
        if r2['context'] in ('NA', None):
            r2['context'] = None
        if r2['DS'] is None:
            r2['DS_fixed'] = r2['DS_single'] = None
        r2['block_counts'] = [tuple(r['counts']) + (r['noise_w'],)] if r.get('counts') else []
        qrows.append((r['chrom'], r['pos'], r2))
    eps_res = dict(eps_res)
    eps_res['artefact'] = dioscuri.estimate_artefact_model(wcfg, qrows, nz)
    dioscuri.apply_artefact_model(qrows, nz, eps_res['artefact'], wcfg)
    m = dioscuri.qc_metrics(wcfg, cell, qrows, eps_res)
    burden = {}
    bpath = os.path.join(run, cell + '.walker.burden.txt')
    if os.path.exists(bpath):
        power = collections.Counter()
        with open(bpath) as f:
            next(f)
            for line in f:
                c = line.split('\t')
                power[int(c[1])] = int(c[3])
        info = (int(qc_old['burden_blocks']), int(qc_old['burden_sampled_bp']), int(qc_old['burden_autosomal_bp']))
        b = dioscuri.estimate_burden(wcfg, cell, qrows, power, info, nz, pairs, eps_res['artefact'])
        burden[cell] = b
        m['burden_snvs'] = b['burden_pooled']
        m['burden_snvs_posterior'] = b['burden_posterior']
    dioscuri.write_qc_pdf(wcfg, {cell: m}, {cell: qrows}, {cell: pairs}, {cell: eps_res}, burden)
    dioscuri.write_qc_tsv(wcfg, {cell: m})
    return wcfg['output'] + '.walker.qc.pdf', burden.get(cell)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', default=os.path.join(DEFAULT_BASE, 'analysis', 'runs', 'D_default'))
    ap.add_argument('--cell', default='PQD6GTDBBAE9')
    ap.add_argument('--signatures', default=os.path.join(DEFAULT_BASE, 'extra_signatures.tsv'))
    ap.add_argument('--cosmic', default=os.path.join(DEFAULT_BASE, 'signatures_PQD6.tsv'))
    ap.add_argument('--artefact-signature', default='PTA_schweigkofler')
    ap.add_argument('--out', default=os.path.join(DOCS, 'method', 'Dioscuri_1.0.0_noise_model.pdf'))
    ap.add_argument('--preview-dir', default=os.path.join(DEFAULT_BASE, 'analysis'))
    a = ap.parse_args()
    cfg = {'epsilon': 'auto', 'epsilon_min': 1e-4, 'epsilon_max': 0.2, 'epsilon_min_fragments': 4,
           'epsilon_min_pairs': 100, 'epsilon_max_pair_discordance': 0.3, 'epsilon_fixed': 0.001,
           'noise_model': 'mixture', 'no_ghet_qc': False, 'ghet_qc_min_pairs': 3, 'ghet_qc_pair_discordance': 0.05,
           'ghet_qc_bad_share': 0.5, 'signatures_path': a.signatures}
    pairs = load_pairs(os.path.join(a.run, a.cell + '.walker.pairs.txt'))
    eps_res = dioscuri.estimate_epsilon(pairs, cfg)
    nz = dioscuri.estimate_noise(pairs, cfg, eps_res)
    eps_res['noise'] = nz
    NOISE.update(nz)
    rows = rescore(load_txt(os.path.join(a.run, a.cell + '.walker.txt')), nz)
    chk = [r for r in rows if r.get('exact') and r['ghets_qc_failed'] == 0 and r['DS'] is not None]
    bad = [r for r in chk if abs(r['DS_old_check'] - r['DS_as_run']) > 1e-3 * max(1, r['DS_as_run'])]
    print('reproduced the run\'s DS for %d of %d exact candidates' % (len(chk) - len(bad), len(chk)))
    chans, sigs = imp.load_signatures(a.signatures)
    chans2, cosmic = imp.load_signatures(a.cosmic)
    assert chans == chans2
    with PdfPages(a.out) as pdf:
        page_need(pdf, a.cell, pairs, cfg, eps_res, nz)
        page_template_switch(pdf, nz)
        page_model(pdf, a.cell, pairs, cfg, nz)
        page_curves(pdf, nz)
        page_impact(pdf, a.cell, rows, (chans, sigs, cosmic, a.artefact_signature))
        page_limits(pdf)
    print(a.out)
    qc_old = load_qc(os.path.join(a.run, a.cell + '.walker.qc.tsv'))
    path, b = qc_preview(a.preview_dir, a.cell, a.run, pairs, cfg, eps_res, nz, rows, qc_old)
    print(path)
    if b:
        print('burden: pooled %.0f (%.0f-%.0f), p=0.5 fit %.0f, free p %.3g (%s); posterior-weighted %.0f (%.0f-%.0f)'
              % (b['burden_pooled'], b['burden_pooled_low'], b['burden_pooled_high'], b['burden_fit05'],
                 b['burden_fit'], b['fit_warning'] or 'ok', b['burden_posterior'], b['burden_posterior_low'],
                 b['burden_posterior_high']))
    sc = [r for r in rows if r['DS_as_run'] is not None]
    print('classes before:', collections.Counter(ds_class(r['DS_as_run']) for r in sc))
    print('classes orientation fix:', collections.Counter(ds_class(r['DS_orient']) for r in sc))
    print('classes now:', collections.Counter(ds_class(r['DS']) for r in sc))


if __name__ == '__main__':
    main()
