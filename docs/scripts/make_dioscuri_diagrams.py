#!/usr/bin/env python3
"""
Explanatory diagrams of the Dioscuri score (and of the Walker 2.2.0 issue), as two PDFs.

    python3 docs/scripts/make_dioscuri_diagrams.py [out_dir]      (needs matplotlib; imports dioscuri.py for the scoring functions)

Writes (default: docs/method/ and docs/walker_2.2.0/; with out_dir both there):
  Dioscuri_1.0.0_how_it_works.pdf      p1 the steps from inputs to DS / classes; p2 true mutation vs PTA artefact at
                                     read level (which fragments count); p3 linkage, pooling per haplotype block and
                                     the DS scale
  Walker_2.2.0_concordance_issue.pdf p1 one artefact scored by 2.2.0 and Dioscuri (the other haplotype's clean REF reads
                                     counted as concordant support in 2.2.0); p2 the scores against the number of those reads

Every score printed in the figures is computed here with dioscuri.ds_haplotype (DS) and dioscuri.ws_legacy (2.2.0 WS),
not typed in. 2.2.0 weights: base quality 37 at both sites (74 per read), as in Dioscuri_1.0.0_DS_table.pdf.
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
matplotlib.rcParams['pdf.fonttype'] = 42          # text stays selectable
matplotlib.rcParams['font.family'] = 'DejaVu Sans'
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Rectangle  # noqa: E402

import dioscuri  # noqa: E402
plt.rcParams.update(dioscuri.PLOT_RC)                 # shared publication-style axes

EPS = 0.005                   # a typical per-cell background discordance
BQ_READ = 74                  # 2.2.0 weight of one read: base quality 37 at the gHet + 37 at the candidate
SUPPORTED, CONTRADICTED = 10.0, 1.0            # DS bands used in the cartoons (Dioscuri classes are per cell)
OLD_TRUE, OLD_FALSE = 1000.0, 1.0              # ptatoCutoff.R defaults used with 2.2.0 (true / false training sets)

INK, INK2, GRID = '#000000', '#000000', '#d9d9d9'      # all text black
MUT_FILL, MUT_EDGE = '#b6d5f8', '#257de0'      # mutated haplotype (blue)
OTH_FILL, OTH_EDGE = '#fcd9c4', '#f47230'      # other haplotype (orange)
CLS = {'contradicted': '#f4a6a6', 'intermediate': '#fde7a9', 'supported': '#b7e1b0'}
GHET_REF, GHET_ALT, CAND_REF, CAND_ALT = 'A', 'G', 'C', 'T'
X_G, X_C = 32, 68             # gHet and candidate positions in the cartoons (0-100)


def ws_new(m_alt, m_ref, o_alt=0, o_ref=0):
    """Dioscuri DS of one haplotype block: mutated haplotype (m_*) and the other (o_*)."""
    return dioscuri.ds_haplotype(o_alt, o_ref, m_alt, m_ref, EPS)


def ws_old(m_alt, m_ref, o_alt=0, o_ref=0):
    """2.2.0 WS for the same fragments (mutation on the gHet ALT allele): cis = (gHet ALT, ALT) + (gHet REF, REF)."""
    return dioscuri.ws_legacy((m_alt + o_ref) * BQ_READ, (m_ref + o_alt) * BQ_READ)


def cls_new(ws):
    return 'contradicted' if ws < CONTRADICTED else ('supported' if ws >= SUPPORTED else 'intermediate')


def fmt(ws):
    return '%.0f' % ws if ws >= 100 else ('%.1f' % ws if ws >= 1 else '%.2f' % ws)


# ------------------------------------------------------------------------------------------------ drawing helpers
def canvas(fig, rect, xlim=(0, 100), ylim=(0, 100)):
    ax = fig.add_axes(rect)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.axis('off')
    return ax


def title(fig, text, sub=None):
    fig.text(0.03, 0.955, text, fontsize=17, weight='bold', color=INK, va='top')
    if sub:
        fig.text(0.03, 0.912, sub, fontsize=10.5, color=INK2, va='top')


def footer(fig, text):
    fig.text(0.03, 0.02, text, fontsize=7.5, color=INK2)


def base(ax, x, y, letter, alt, h=4.2, w=3.6, faded=False):
    a = 0.4 if faded else 1.0
    ax.add_patch(Rectangle((x - w / 2, y - h / 2), w, h, facecolor=INK if alt else 'white',
                           edgecolor=INK, lw=0.8, alpha=a, zorder=4))
    ax.text(x, y, letter, ha='center', va='center', fontsize=8, weight='bold',
            color='white' if alt else INK, alpha=a, zorder=5)


def read(ax, x0, x1, y, fill, edge, faded=False, h=4.2):
    ax.add_patch(FancyBboxPatch((x0, y - h / 2), x1 - x0, h, boxstyle='round,pad=0,rounding_size=1.2',
                                facecolor=fill, edgecolor=edge, lw=1.0, alpha=0.45 if faded else 1.0, zorder=3))


def fragment(ax, y, ghet_alt, cand_alt, mate=False, faded=False, cand=True):
    """One fragment: a single read over gHet and candidate, or a mate pair (read 1 over the gHet, read 2 over the
    candidate). The haplotype follows from the gHet allele (ALT = the mutated haplotype in these examples)."""
    fill, edge = (MUT_FILL, MUT_EDGE) if ghet_alt else (OTH_FILL, OTH_EDGE)
    if mate:
        read(ax, X_G - 14, X_G + 9, y, fill, edge, faded)
        read(ax, X_C - 9, X_C + 14, y, fill, edge, faded)
        ax.plot([X_G + 9, X_C - 9], [y, y], color=edge, lw=1.0, ls=(0, (2, 2)), alpha=0.45 if faded else 1, zorder=2)
    else:
        read(ax, X_G - 12, X_C + 12, y, fill, edge, faded)
    base(ax, X_G, y, GHET_ALT if ghet_alt else GHET_REF, ghet_alt, faded=faded)
    if cand:
        base(ax, X_C, y, CAND_ALT if cand_alt else CAND_REF, cand_alt, faded=faded)


def position_guides(ax, y0, y1, label_y):
    for x, lab in ((X_G, 'gHet\n(het in the normal)'), (X_C, 'candidate')):
        ax.plot([x, x], [y0, y1], color=GRID, lw=0.8, ls=(0, (3, 3)), zorder=1)
        ax.text(x, label_y, lab, ha='center', va='bottom', fontsize=8.5, color=INK2)


def tag(ax, x, y, text, colour, fontsize=10, ha='left', width=None):
    ax.text(x, y, text, ha=ha, va='center', fontsize=fontsize, color=INK, zorder=6,
            bbox=dict(boxstyle='round,pad=0.45', facecolor=colour, edgecolor='none'))


def legend_bases(fig, x, y):
    ax = canvas(fig, [x, y, 0.42, 0.04], ylim=(0, 10))
    items = [(2, False, GHET_REF, 'gHet REF'), (17, True, GHET_ALT, 'gHet ALT'),
             (32, False, CAND_REF, 'candidate REF'), (51, True, CAND_ALT, 'candidate ALT')]
    for xx, alt, letter, lab in items:
        base(ax, xx, 5, letter, alt, h=6, w=3)
        ax.text(xx + 2.8, 5, lab, va='center', fontsize=8.5, color=INK2)
    ax.add_patch(Rectangle((71, 2.5), 5, 5, facecolor=MUT_FILL, edgecolor=MUT_EDGE))
    ax.text(77, 5, 'mutated haplotype', va='center', fontsize=8.5, color=INK2)
    ax2 = canvas(fig, [x + 0.42, y, 0.2, 0.04], ylim=(0, 10))
    ax2.add_patch(Rectangle((2, 2.5), 10, 5, facecolor=OTH_FILL, edgecolor=OTH_EDGE))
    ax2.text(15, 5, 'other haplotype', va='center', fontsize=8.5, color=INK2)


# ---------------------------------------------------------------------------------- Dioscuri page 1: the steps
def box(ax, x, y, w, h, head, body, fill='#f3f3f3', edge='#bdbdbd'):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=1.2',
                                facecolor=fill, edgecolor=edge, lw=1.0))
    ax.text(x + 1.2, y + h - 1.6, head, fontsize=9.5, weight='bold', color=INK, va='top')
    ax.text(x + 1.2, y + h - 5.4, body, fontsize=7.8, color=INK2, va='top', linespacing=1.35)


def arrow(ax, x0, y0, x1, y1):
    ax.annotate('', xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle='-|>', color='#8a8a8a', lw=1.2, shrinkA=0, shrinkB=0))


def page_steps(pdf):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'Dioscuri 1.0.0 - how a candidate is scored',
          'One PTA cell at a time. A true mutation sits on one haplotype in every copy; a PTA artefact arises on one '
          'template copy during amplification, so the same haplotype shows both ALT and REF.')
    ax = canvas(fig, [0.02, 0.05, 0.96, 0.84])

    # lane labels
    for y, h, lab in ((70, 26, 'once per cell'), (4, 62, 'per candidate')):
        ax.add_patch(Rectangle((0, y), 100, h, facecolor='#fafafa', edgecolor='none', zorder=0))
        ax.text(0.8, y + h - 1.5, lab, fontsize=9, color=INK2, va='top', style='italic')

    # inputs
    box(ax, 1, 33, 15, 30, 'Inputs',
        '- cell BAM\n- somatic candidates of the cell\n  (SMuRF; gnomAD-common\n  alleles skipped)\n'
        '- germline VCF: gHets =\n  het in the normal\n- SHAPEIT phased VCF\n  of the donor\n- reference FASTA')

    # once per cell
    box(ax, 21, 73, 22, 19, 'Noise model + gHet QC',
        'gHet pairs on the same fragments:\nclean loci at ε, noisy loci at q, share\nof noisy loci by depth and distance;\n'
        'gHets out of step with neighbours\nare not used')
    box(ax, 47, 73, 24, 19, 'Artefact model (after scoring)',
        'EM over all scored candidates:\nshare of artefacts, distribution of φ\n(0.1-0.8), purity (admixture c);\n'
        'optional copy-number table: regions\nleft out of the fit')
    box(ax, 75, 73, 24, 19, 'QC report and burden',
        'noise calibration, artefact model,\nclasses, 96-channel profiles and\nsignature check, warnings (e.g.\n'
        'admixture), LiRA-style burden')

    # per candidate
    steps = [
        (21, 'Fetch fragments', 'reads within 1 kb; read and mate\njoined by name = 1 fragment;\n'
                                 'primary, proper pair, MAPQ >= 20;\nbases BQ >= 20'),
        (38, 'Classify alleles', 'at the candidate: ALT / REF / other;\nat every gHet: gHet ALT / REF;\n'
                                  'mates disagree -> other'),
        (55, 'Haplotype blocks', 'gHets phased from the fragments\n(read-backed); blocks no fragment\n'
                                  'connects joined with SHAPEIT;\neach fragment counted once per block'),
        (72, 'Mutated haplotype', 'per block: the haplotype with\nmore ALT fragments;\n'
                                   'count ALT and REF on it;\nthe other haplotype is ignored'),
    ]
    for x, head, body in steps:
        box(ax, x, 40, 15.5, 23, head, body, fill='white')
    for x0, x1 in ((16, 21), (36.5, 38), (53.5, 55), (70.5, 72)):
        arrow(ax, x0, 51.5, x1, 51.5)
    arrow(ax, 8.5, 63, 8.5, 82)
    arrow(ax, 8.5, 82, 21, 82)
    arrow(ax, 43, 82, 47, 82)

    # score
    m_a, m_r = 4, 0
    box(ax, 72, 7, 27, 28, 'Score DS and P_artefact',
        'on the mutated haplotype of each block:\n'
        '  true      ALT with probability 1 - ε (noise model)\n'
        '  artefact  ALT on a fraction φ of the copies\n'
        'DS = -10 log10 P(artefact | data), φ = 0.5, equal\n'
        'priors; P_artefact: learned φ, prior and purity\n\n'
        'e.g. 4 ALT, 0 REF: DS %s;  2 ALT, 2 REF: DS %s\n'
        '(ε = %g)' % (fmt(ws_new(m_a, m_r)), fmt(ws_new(2, 2)), EPS), fill='white')
    arrow(ax, 79.75, 40, 79.75, 35)
    ax.plot([36, 36, 93.5, 93.5], [73, 67.5, 67.5, 40], color='#8a8a8a', lw=1.2)      # models -> DS
    arrow(ax, 93.5, 40, 93.5, 35)
    ax.text(37, 68.3, 'noise and artefact model of this cell', fontsize=8, color=INK2)

    # classes and outputs
    tag(ax, 22, 28, 'supported   largest set with expected FDR <= 0.1 (per cell)', CLS['supported'])
    tag(ax, 22, 21, 'intermediate', CLS['intermediate'])
    tag(ax, 22, 14, 'contradicted   DS < %g  (needs REF on the mutated haplotype)' % CONTRADICTED,
        CLS['contradicted'])
    ax.text(22, 7.5, 'no linked gHet / no ALT fragment linked: unscored (no DS)', fontsize=8.5, color=INK2,
            va='center')
    ax.text(22, 33.5, 'Classes, set per cell (VCF DSC)', fontsize=9.5, weight='bold', color=INK)
    box(ax, 1, 7, 18, 22, 'Outputs -> PTATO',
        '- VCF FORMAT DS, DSP, DSC,\n  DSN, DSB, DSF, DSD, DSR;\n  TXT per candidate\n- PTATO: supported / contradicted\n'
        '  calls set the linked-read half\n  of the PTAprob cutoff')
    footer(fig, 'Dioscuri 1.0.0 (successor of Walker 2.2.0). Defaults shown; see README and docs/CHANGES.md.')
    pdf.savefig(fig)
    plt.close(fig)


# ------------------------------------------------------------------- Dioscuri page 2: true vs artefact (reads)
def example_panel(fig, rect, heading, frags, template_alt, note):
    ax = canvas(fig, rect)
    ax.text(0, 98, heading, fontsize=13, weight='bold', color=INK, va='top')
    # template haplotypes before amplification
    ax.text(0, 88, 'cell genome', fontsize=8.5, color=INK2, va='center')
    for y, alt in ((84, True), (78, False)):
        fill, edge = (MUT_FILL, MUT_EDGE) if alt else (OTH_FILL, OTH_EDGE)
        read(ax, 8, 92, y, fill, edge, h=3.6)
        base(ax, X_G, y, GHET_ALT if alt else GHET_REF, alt, h=3.6, w=3.2)
        if alt and template_alt:
            base(ax, X_C, y, CAND_ALT, True, h=3.6, w=3.2)
        else:
            base(ax, X_C, y, CAND_REF, False, h=3.6, w=3.2)
    ax.text(94, 81, note, fontsize=8, color=INK2, va='center')
    position_guides(ax, 4, 72, 71)
    ax.text(0, 66, 'sequenced fragments', fontsize=8.5, color=INK2, va='center')
    y = 60
    counts = {'ma': 0, 'mr': 0, 'oa': 0, 'or': 0}
    for g_alt, c_alt, mate in frags:
        fragment(ax, y, g_alt, c_alt, mate=mate, faded=not g_alt)
        counts[('m' if g_alt else 'o') + ('a' if c_alt else 'r')] += 1
        y -= 6
    ws = ws_new(counts['ma'], counts['mr'], counts['oa'], counts['or'])
    # tallies
    ax.text(93, 54, 'mutated haplotype\n%d ALT, %d REF' % (counts['ma'], counts['mr']), fontsize=9.5, color=INK,
            va='center', weight='bold')
    ax.text(93, 24, 'other haplotype\n%d REF: REF under both\nmodels, carries no\nevidence (not counted)'
            % counts['or'], fontsize=8.5, color=INK2, va='center')
    tag(ax, 93, 40, 'DS = %s\n%s' % (fmt(ws), cls_new(ws)), CLS[cls_new(ws)], fontsize=11)
    return counts, ws


def page_reads(pdf):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'Dioscuri 1.0.0 - only the mutated haplotype is evidence',
          'Fragments are assigned to a haplotype by the gHet allele they carry. A true mutation: every fragment of the '
          'mutated haplotype shows ALT. A PTA artefact: some show ALT, some REF.')
    legend_bases(fig, 0.03, 0.855)
    true_frags = [(True, True, False), (True, True, True), (True, True, False), (True, True, True),
                  (False, False, False), (False, False, True), (False, False, False), (False, False, False),
                  (False, False, True)]
    art_frags = [(True, True, False), (True, False, True), (True, True, True), (True, False, False),
                 (False, False, False), (False, False, True), (False, False, False), (False, False, False),
                 (False, False, True)]
    example_panel(fig, [0.03, 0.07, 0.40, 0.76], 'True somatic mutation', true_frags, True,
                  'mutation on\nthe gHet-ALT\nhaplotype')
    example_panel(fig, [0.50, 0.07, 0.40, 0.76], 'PTA artefact', art_frags, False,
                  'no mutation;\nALT made on one\ncopy during PTA')
    fig.text(0.03, 0.065, 'Dashed: a mate pair (read 1 covers the gHet, read 2 the candidate) - one fragment. '
             'Faded: fragments of the other haplotype, which show REF whether the candidate is true or an artefact.',
             fontsize=9, color=INK2)
    footer(fig, 'DS computed with dioscuri.ds_haplotype, one haplotype block, ε = %g, artefact fraction '
                'φ = 0.5.' % EPS)
    pdf.savefig(fig)
    plt.close(fig)


# --------------------------------------------------------- Dioscuri page 3: linkage, pooling and the DS scale
def page_pooling(pdf):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'Dioscuri 1.0.0 - linkage, pooling per haplotype block, and the DS scale',
          'Mate pairs extend linkage from one read (~150 bp) to the insert (~300-500 bp). Fragments linked to '
          'different gHets of one block are pooled, each fragment counted once.')
    ax = canvas(fig, [0.03, 0.08, 0.5, 0.78])
    g1, g2, xc = 18, 82, 50
    for x, lab in ((g1, 'gHet 1'), (xc, 'candidate'), (g2, 'gHet 2')):
        ax.plot([x, x], [10, 86], color=GRID, lw=0.8, ls=(0, (3, 3)))
        ax.text(x, 87, lab, ha='center', fontsize=9, color=INK2)

    def frag(y, xs, alleles, segs):
        for a, b in segs:
            read(ax, a, b, y, MUT_FILL, MUT_EDGE)
        if len(segs) == 2:
            ax.plot([segs[0][1], segs[1][0]], [y, y], color=MUT_EDGE, lw=1, ls=(0, (2, 2)))
        for x, (letter, alt) in zip(xs, alleles):
            base(ax, x, y, letter, alt)

    ax.text(0, 80, 'linked to gHet 1', fontsize=9, color=INK, weight='bold')
    frag(74, [g1, xc], [(GHET_ALT, True), (CAND_ALT, True)], [(g1 - 10, xc + 10)])
    frag(68, [g1, xc], [(GHET_ALT, True), (CAND_ALT, True)], [(g1 - 12, g1 + 12), (xc - 10, xc + 12)])
    ax.text(0, 61, 'linked to gHet 2', fontsize=9, color=INK, weight='bold')
    frag(55, [xc, g2], [(CAND_ALT, True), (GHET_REF, False)], [(xc - 10, g2 + 10)])
    frag(49, [xc, g2], [(CAND_ALT, True), (GHET_REF, False)], [(xc - 12, xc + 12), (g2 - 12, g2 + 10)])
    ax.text(0, 42, 'linked to both (counted once)', fontsize=9, color=INK, weight='bold')
    frag(36, [g1, xc, g2], [(GHET_ALT, True), (CAND_ALT, True), (GHET_REF, False)],
         [(g1 - 8, xc + 6), (xc + 8, g2 + 8)])
    ax.text(0, 26, 'Read-backed phase: fragments over both gHets show gHet 1 ALT with gHet 2 REF, so they form one '
            'block\n(blocks that no fragment connects are joined with SHAPEIT\'s phase of the normal).',
            fontsize=8.5, color=INK2, va='top')
    one_g = ws_new(3, 0)
    pooled = ws_new(5, 0)
    ax.text(0, 13, 'per gHet: 3 ALT fragments each -> DS %s;  pooled block: 5 ALT fragments -> DS %s\n'
            '(2.2.0 averaged per-gHet scores and counted the shared fragment twice)' % (fmt(one_g), fmt(pooled)),
            fontsize=9.5, color=INK, va='top')

    # DS scale table
    tx = fig.add_axes([0.6, 0.16, 0.36, 0.63])
    n_max, k_max = 10, 3
    for n in range(1, n_max + 1):
        for k in range(0, k_max + 1):
            ws = ws_new(n, k)
            tx.add_patch(Rectangle((k, n_max - n), 1, 1, facecolor=CLS[cls_new(ws)], edgecolor='white', lw=2))
            tx.text(k + 0.5, n_max - n + 0.5, fmt(ws), ha='center', va='center', fontsize=9, color=INK)
    tx.set_xlim(0, k_max + 1)
    tx.set_ylim(0, n_max)
    tx.set_xticks([k + 0.5 for k in range(k_max + 1)], [str(k) for k in range(k_max + 1)])
    tx.set_yticks([n_max - n + 0.5 for n in range(1, n_max + 1)], [str(n) for n in range(1, n_max + 1)])
    tx.tick_params(length=0, labelsize=9, colors=INK2)
    for s in tx.spines.values():
        s.set_visible(False)
    tx.xaxis.set_label_position('top')
    tx.xaxis.tick_top()
    tx.set_xlabel('REF fragments on the mutated haplotype', fontsize=9.5, color=INK, labelpad=8)
    tx.set_ylabel('ALT fragments on the mutated haplotype', fontsize=9.5, color=INK)
    fig.text(0.6, 0.875, 'DS for one block (ε = %g)' % EPS, fontsize=12, weight='bold', color=INK)
    lx = 0.6
    for lab in ('contradicted', 'intermediate', 'supported'):
        fig.patches.append(Rectangle((lx, 0.105), 0.012, 0.018, facecolor=CLS[lab], transform=fig.transFigure,
                                     figure=fig))
        fig.text(lx + 0.016, 0.114, lab, fontsize=8.5, color=INK2, va='center')
        lx += 0.1
    fig.text(0.6, 0.08, 'Any number of other-haplotype fragments leaves these values unchanged.', fontsize=8.5,
             color=INK2)
    footer(fig, 'Full tables for three ε values: docs/method/Dioscuri_1.0.0_DS_table.pdf.')
    pdf.savefig(fig)
    plt.close(fig)


# ------------------------------------------------------------------------ 2.2.0 issue page 1: one artefact
def page_issue_reads(pdf):
    fig = plt.figure(figsize=(16.5, 10.2))
    m_a, m_r, o_r = 2, 1, 12
    old, new = ws_old(m_a, m_r, 0, o_r), ws_new(m_a, m_r, 0, o_r)
    title(fig, 'Walker 2.2.0 - clean reads of the other haplotype were counted as support',
          '2.2.0 called a read "cis" (concordant) when it showed gHet ALT + candidate ALT or gHet REF + candidate '
          'REF. The second kind comes from the haplotype that does not carry the variant.')
    legend_bases(fig, 0.03, 0.855)
    ax = canvas(fig, [0.03, 0.07, 0.5, 0.76])
    ax.text(0, 98, 'One PTA artefact, %d fragments' % (m_a + m_r + o_r), fontsize=13, weight='bold', color=INK,
            va='top')
    position_guides(ax, 2, 90, 89.5)
    y = 84
    frags = [(True, True)] * m_a + [(True, False)] * m_r + [(False, False)] * o_r
    for g_alt, c_alt in frags:
        fragment(ax, y, g_alt, c_alt)
        lab = ('cis' if g_alt == c_alt else 'trans')
        ax.text(X_C + 15, y, lab, fontsize=8.5, va='center', color=INK if g_alt else INK2)
        y -= 5.6
    ax.text(X_C + 23, 84 - 5.6, '} mutated\n   haplotype', fontsize=9, va='center', color=MUT_EDGE)
    ax.text(X_C + 23, 84 - 5.6 * 9, '} other\n   haplotype:\n   REF either way', fontsize=9,
            va='center', color=OTH_EDGE)

    # comparison
    bx = canvas(fig, [0.55, 0.07, 0.42, 0.76])
    bx.add_patch(FancyBboxPatch((0, 52), 100, 40, boxstyle='round,pad=0,rounding_size=2', facecolor='#f6f6f6',
                                edgecolor='none'))
    bx.text(3, 88, 'Walker 2.2.0', fontsize=13, weight='bold', color=INK, va='top')
    bx.text(3, 80, 'cis = %d (%d ALT on the mutated haplotype + %d clean REF reads\n'
                   '        of the other haplotype)\ntrans = %d' % (m_a + o_r, m_a, o_r, m_r),
            fontsize=10, color=INK, va='top', linespacing=1.5)
    bx.text(3, 63, 'reads weighted by base quality (%d per read);\nmodels P(trans) = 0.001 / 0.5 / 0.9' % BQ_READ,
            fontsize=8.5, color=INK2, va='top')
    tag(bx, 68, 72, 'WS = %s\n>= %g: in the "true"\ncalibration set' % (fmt(old), OLD_TRUE), CLS['supported'],
        fontsize=10.5)
    bx.add_patch(FancyBboxPatch((0, 6), 100, 40, boxstyle='round,pad=0,rounding_size=2', facecolor='#f6f6f6',
                                edgecolor='none'))
    bx.text(3, 42, 'Dioscuri 1.0.0', fontsize=13, weight='bold', color=INK, va='top')
    bx.text(3, 34, 'mutated haplotype: %d ALT, %d REF\nother haplotype: not counted' % (m_a, m_r), fontsize=10,
            color=INK, va='top', linespacing=1.5)
    bx.text(3, 20, 'one artefact copy explains 2 ALT + 1 REF far better\nthan a mutation present in every copy',
            fontsize=8.5, color=INK2, va='top')
    tag(bx, 68, 26, 'DS = %s\n%s' % (fmt(new), cls_new(new)), CLS[cls_new(new)], fontsize=10.5)
    footer(fig, '2.2.0: dioscuri.ws_legacy (the 2.2.0 bayes_gt / generate_score2 formulas), base quality 37 at both '
                'sites; Dioscuri: dioscuri.ds_haplotype (DS), ε = %g. 2.2.0 true/false sets: ptatoCutoff.R WS >= %g / WS < %g. '
                'Dioscuri: contradicted = DS < %g; DS >= %g is a fixed reference (its classes are set per cell).'
           % (EPS, OLD_TRUE, OLD_FALSE, CONTRADICTED, SUPPORTED))
    pdf.savefig(fig)
    plt.close(fig)


# ------------------------------------------------------------ 2.2.0 issue page 2: score vs other-haplotype depth
def page_issue_curve(pdf):
    fig = plt.figure(figsize=(16.5, 10.2))
    title(fig, 'Walker 2.2.0 - the score followed the depth of the haplotype without the variant',
          'Same evidence on the mutated haplotype; only the number of clean REF fragments on the other haplotype '
          'changes (more coverage, or PTA amplifying that haplotype more).')
    xs = list(range(0, 31))
    scen = [('true: 3 ALT, 0 REF on the mutated haplotype', 3, 0, MUT_EDGE, '-'),
            ('artefact: 2 ALT, 1 REF on the mutated haplotype', 2, 1, OTH_EDGE, '-')]
    panels = [('Walker 2.2.0', ws_old, OLD_TRUE, OLD_FALSE, '"true" set (WS >= %g)' % OLD_TRUE,
               '"false" set (WS < %g)' % OLD_FALSE),
              ('Dioscuri 1.0.0', ws_new, SUPPORTED, CONTRADICTED, 'DS >= %g (fixed reference)' % SUPPORTED,
               'contradicted (DS < %g)' % CONTRADICTED)]
    for i, (name, f, hi, lo, hi_lab, lo_lab) in enumerate(panels):
        ax = fig.add_axes([0.06 + i * 0.48, 0.22, 0.4, 0.58])
        ys_all = [[f(a, r, 0, n) for n in xs] for _, a, r, _, _ in scen]
        top = max(max(v) for v in ys_all) * 1.12
        ax.axhspan(hi, top, color=CLS['supported'], alpha=0.45, lw=0)
        ax.axhspan(0, lo, color=CLS['contradicted'], alpha=0.6, lw=0)
        ax.text(29.6, hi + top * 0.012, hi_lab, fontsize=8.5, color=INK2, va='bottom', ha='right')
        ax.text(29.6, lo + top * 0.012, lo_lab, fontsize=8.5, color=INK2, va='bottom', ha='right')
        for (lab, a, r, col, ls), ys in zip(scen, ys_all):
            ax.plot(xs, ys, color=col, lw=2, ls=ls)
            ax.plot(xs[::5], ys[::5], 'o', color=col, ms=6, mec='white', mew=1.5)
            yl = ys[-1]
            ax.annotate('%s\n%s %s at 30' % (lab.split(':')[0], 'WS' if '2.2.0' in name else 'DS', fmt(yl)), xy=(30, yl), xytext=(30.6, yl),
                        fontsize=8.5, color=INK, va='center')
        ax.set_xlim(0, 30)
        ax.set_ylim(0, top)
        ax.set_title(name, fontsize=13, weight='bold', color=INK, loc='left', pad=10)
        ax.set_xlabel('Clean REF fragments on the other haplotype', fontsize=10, color=INK)
        if i == 0:
            ax.set_ylabel('WS (2.2.0)' if '2.2.0' in name else 'DS', fontsize=10, color=INK)
        ax.grid(axis='y', color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        dioscuri.axis_style(ax)
        ax.tick_params(labelcolor=INK2, labelsize=9)
    # legend (two series)
    lx = 0.06
    for lab, _, _, col, _ in scen:
        fig.lines.append(plt.Line2D([lx, lx + 0.025], [0.865, 0.865], color=col, lw=2, transform=fig.transFigure))
        fig.text(lx + 0.03, 0.865, lab, fontsize=9.5, color=INK, va='center')
        lx += 0.3
    cross = next(n for n in xs if ws_old(2, 1, 0, n) >= OLD_TRUE)
    fig.text(0.06, 0.06,
             'In 2.2.0 the artefact moved from WS 0 to the "true" calibration set at %d clean fragments of the other '
             'haplotype, and the true mutation\'s score rose from %s to %s with no new evidence.\nThe precision/recall '
             'that sets the Walker half of each cell\'s cutoff was therefore computed on a "true" set enriched for '
             'deep or allelically imbalanced sites,\nincluding artefacts there. In Dioscuri both curves are flat.'
             % (cross, fmt(ws_old(3, 0, 0, 0)), fmt(ws_old(3, 0, 0, 30))),
             fontsize=9.5, color=INK, va='bottom', linespacing=1.5)
    footer(fig, 'Markers every 5 fragments. 2.2.0: base quality 37 at both sites (weights scale WS roughly linearly); '
                'Dioscuri: ε = %g. Separate y-axes because the two scores (WS, DS) are on different scales.' % EPS)
    pdf.savefig(fig)
    plt.close(fig)


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else None
    d1 = out or os.path.join(DOCS, 'method')
    d2 = out or os.path.join(DOCS, 'walker_2.2.0')
    for d in (d1, d2):
        os.makedirs(d, exist_ok=True)
    p1 = os.path.join(d1, 'Dioscuri_1.0.0_how_it_works.pdf')
    with PdfPages(p1) as pdf:
        page_steps(pdf)
        page_reads(pdf)
        page_pooling(pdf)
    p2 = os.path.join(d2, 'Walker_2.2.0_concordance_issue.pdf')
    with PdfPages(p2) as pdf:
        page_issue_reads(pdf)
        page_issue_curve(pdf)
    print(p1)
    print(p2)


if __name__ == '__main__':
    main()
