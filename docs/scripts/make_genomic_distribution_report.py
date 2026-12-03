#!/usr/bin/env python3
"""
Where in the genome Dioscuri can score candidates, and how DS / the classes behave there: per chromosome, along the
chromosome arms (telomere -> centromere, as a fraction of the arm) and in the ASAP / GIAB stratification regions.
PQD6 8-cell test (run D).

    python3 docs/scripts/make_genomic_distribution_report.py [--base DIR] [--runs NAME] [--strat DIR] [--cytoband F]

Reads the same run folders as make_8cell_report.py, the stratification BEDs (stratifications_manifest.tsv; tabix
indexed) and a UCSC cytoBand file (acen bands = centromeres). Blast candidates in their copy-number regions are left
out (the regions change the expected evidence, see the 8-cell report). Needs matplotlib, numpy, pysam.
"""
import argparse
import collections
import gzip
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))     # docs/scripts
DOCS = os.path.dirname(HERE)                          # docs
ROOT = os.path.dirname(DOCS)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ.setdefault('MPLCONFIGDIR', os.path.join(os.environ.get('TMPDIR', '/tmp'), 'dioscuri_mpl'))

import numpy as np  # noqa: E402
import pysam  # noqa: E402
import make_8cell_report as r8  # noqa: E402  (loading, page helpers, style; sets the matplotlib style)
from make_8cell_report import plt, PdfPages, INK, GRID, BCELL_C, BLAST_C, title, footer, panel, style, text_block  # noqa

ACRO = {'13', '14', '15', '21', '22'}
AUTOS = [str(i) for i in range(1, 23)]
CHROMS = AUTOS + ['X']
GC_GROUPS = [('GC < 30%', ('gc15', 'gc15to20', 'gc20to25', 'gc25to30')), ('GC 30-55%', ('gc30to55',)),
             ('GC 55-65%', ('gc55to60', 'gc60to65')), ('GC > 65%', ('gc65to70', 'gc70to75', 'gc75to80', 'gc80to85',
                                                                    'gc85'))]
STRAT_SHOW = [('GEM_lowmappability_150bp', 'Low mappability (150 bp)'), ('GIAB_segdups', 'Segmental duplications'),
              ('GIAB_AllTandemRepeatsandHomopolymers_slop5', 'Tandem repeats + homopolymers'),
              ('GIAB_satellites_slop5', 'Satellites'), ('GIAB_MHC', 'MHC'), ('ENCODE_blacklist', 'ENCODE blacklist')]
DEFAULT_STRAT = os.path.expanduser('~/PTATO/resources/stratifications_ASAP')
DEFAULT_CYTO = os.path.expanduser('~/PTATO/PTATO_v1/resources/hg38/svs/cytoBand_hg38.txt.gz')


def wilson(k, n, z=1.645):
    if n == 0:
        return float('nan'), float('nan'), float('nan')
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return p, c - h, c + h


def read_cytoband(path):
    length, cen = {}, {}
    with gzip.open(path, 'rt') as f:
        for line in f:
            c, s, e, _, stain = line.rstrip('\n').split('\t')[:5]
            c = c[3:] if c.startswith('chr') else c
            length[c] = max(length.get(c, 0), int(e))
            if stain == 'acen':
                lo, hi = cen.get(c, (10 ** 12, 0))
                cen[c] = (min(lo, int(s)), max(hi, int(e)))
    return length, cen


def arm_position(chrom, pos, length, cen):
    """('p' or 'q', fraction of the arm from the telomere: 0 = telomere, 1 = centromere) or None in the centromere."""
    lo, hi = cen[chrom]
    if pos < lo:
        return 'p', pos / lo
    if pos > hi:
        return 'q', (length[chrom] - pos) / (length[chrom] - hi)
    return None


def annotate(rows, strat_dir):
    tabs = {lab: pysam.TabixFile(os.path.join(strat_dir, lab + '.bed.gz'))
            for lab, _ in STRAT_SHOW + [('GIAB_GC_bins', '')]}
    for r in rows:
        r['strat'] = set()
        for lab, t in tabs.items():
            try:
                hits = list(t.fetch(r['chrom'], r['pos'] - 1, r['pos']))
            except ValueError:
                hits = []
            if lab == 'GIAB_GC_bins':
                r['gc'] = hits[0].split('\t')[3] if hits else None
            elif hits:
                r['strat'].add(lab)


def collect(d):
    """Candidate SNVs per cell type (B cells all; blasts outside their CNV regions), with the cell name."""
    out = {'B-cell': [], 'Blast': []}
    for c in d['cells']:
        ct = d['meta'][c]['Cell-type']
        for r in d['D'][c]:
            if ct == 'Blast' and r.get('region', 'normal') != 'normal':
                continue
            r['cell'] = c
            out[ct].append(r)
    return out


def summary(rows):
    sc = [r for r in rows if r['DS'] is not None]
    return {'n': len(rows), 'scored': wilson(len(sc), len(rows)),
            'contra': wilson(sum(r['class'] == 'contradicted' for r in sc), len(sc)),
            'supp': wilson(sum(r['class'] == 'supported' for r in sc), len(sc)),
            'ds': float(np.median([r['DS'] for r in sc])) if sc else float('nan'), 'n_scored': len(sc)}


# ------------------------------------------------------------------------------------------------------ pages
def page_chromosomes(pdf, groups, length):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Per chromosome: candidates, scoring and classes',
          'Candidate SNVs per Mb, the share Dioscuri can score (a linked gHet with an ALT fragment), and the classes of '
          'the scored ones; healthy B cells (4 cells) and blasts (4 cells, outside their copy-number regions). Bars: '
          'pooled cells; whiskers: 90% interval.')
    metrics = [('Candidates\nper Mb (per cell)', None), ('Share\nscored', 'scored'), ('Contradicted\n(of scored)', 'contra'),
               ('Supported\n(of scored)', 'supp')]
    for k, (lab, key) in enumerate(metrics):
        ax = fig.add_axes([0.08, 0.68 - k * 0.17, 0.87, 0.12])
        for j, (ct, col) in enumerate((('B-cell', BCELL_C), ('Blast', BLAST_C))):
            xs = np.arange(len(CHROMS)) + (j - 0.5) * 0.38
            vals, lo, hi = [], [], []
            for c in CHROMS:
                rows = [r for r in groups[ct] if r['chrom'] == c]
                if key is None:
                    v = len(rows) / 4 / (length[c] / 1e6)
                    vals.append(v), lo.append(v), hi.append(v)
                else:
                    s = summary(rows)[key]
                    vals.append(s[0]), lo.append(s[1]), hi.append(s[2])
            ax.bar(xs, vals, 0.36, color=col, alpha=0.85, label=ct + 's' if k == 0 else None)
            if key:
                ax.errorbar(xs, vals, yerr=[np.array(vals) - np.array(lo), np.array(hi) - np.array(vals)], fmt='none',
                            ecolor=INK, lw=0.8)
        ax.set_xticks(range(len(CHROMS)))
        ax.set_xticklabels(CHROMS if k == len(metrics) - 1 else [])
        ax.set_ylabel(lab, fontsize=8.5)
        ax.set_xlim(-0.6, len(CHROMS) - 0.4)
        if key:
            ax.set_ylim(0, 1)
        style(ax)
        if k == 0:
            ax.legend(frameon=False, fontsize=8.5, ncol=2, loc='upper right')
    fig.axes[-1].set_xlabel('Chromosome')
    footer(fig, 'Blast copy-number regions (chr5, 9p, 13, 17q from 30 Mb, 20q; cnv_PQD6_blasts.tsv) excluded for the '
                'blasts. Blasts on chr17 (the remaining 0-30 Mb) stay artefact-like: the LOH probably starts before the '
                '30 Mb read by eye from the plots.', 1)
    pdf.savefig(fig)
    plt.close(fig)


def page_arms(pdf, groups, length, cen, truth_rows):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Along the chromosome arms: telomere to centromere',
          'Position as a fraction of its arm (0 = telomere, 1 = centromere), both arms pooled, autosomes without the '
          'acrocentric chromosomes (13, 14, 15, 21, 22). 10 bins; whiskers: 90% interval; n = candidates per bin '
          '(pooled cells).')
    edges = np.linspace(0, 1, 11)
    mids = (edges[:-1] + edges[1:]) / 2
    arm_mb = collections.Counter()
    for c in AUTOS:
        if c in ACRO:
            continue
        arm_mb['p'] += cen[c][0] / 1e6
        arm_mb['q'] += (length[c] - cen[c][1]) / 1e6

    def binned(rows):
        b = [[] for _ in mids]
        for r in rows:
            if r['chrom'] in ACRO or r['chrom'] not in cen:
                continue
            ap = arm_position(r['chrom'], r['pos'], length, cen)
            if ap is None:
                continue
            b[min(int(ap[1] * 10), 9)].append(r)
        return b
    panels = [('A', 'Candidates per Mb (per cell)', None), ('B', 'Share scored', 'scored'),
              ('C', 'Contradicted (of scored)', 'contra'), ('D', 'Supported (of scored)', 'supp')]
    for k, (letter, lab, key) in enumerate(panels):
        ax = fig.add_axes([0.07 + (k % 2) * 0.47, 0.5 - (k // 2) * 0.33, 0.38, 0.24])
        for ct, col in (('B-cell', BCELL_C), ('Blast', BLAST_C)):
            b = binned(groups[ct])
            if key is None:
                tot_mb = arm_mb['p'] + arm_mb['q']
                v = [len(x) / 4 / (tot_mb / 10) for x in b]
                ax.plot(mids, v, '-o', color=col, ms=4, lw=1.8, label=ct + 's')
                if ct == 'Blast':
                    for m, x in zip(mids, b):
                        pass
            else:
                s = [summary(x)[key] for x in b]
                ax.plot(mids, [t[0] for t in s], '-o', color=col, ms=4, lw=1.8, label=ct + 's')
                ax.fill_between(mids, [t[1] for t in s], [t[2] for t in s], color=col, alpha=0.15, lw=0)
        if key == 'supp':
            tb = binned(truth_rows)
            s = [summary(x)['supp'] for x in tb]
            ax.plot(mids, [t[0] for t in s], '--', color=INK, lw=1.4, label='Blast truth set (shared)')
        ax.set_xlim(0, 1)
        if key:
            ax.set_ylim(0, 1)
        ax.set_xlabel('Position along the arm (0 = telomere, 1 = centromere)')
        ax.set_ylabel(lab)
        style(ax)
        panel(ax, letter, lab)
        if k in (0, 3):
            ax.legend(frameon=False, fontsize=8, loc='center right' if k == 3 else 'best')
    nb = binned(groups['B-cell'])
    nl = binned(groups['Blast'])
    fig.text(0.07, 0.085, 'n per bin, B cells: %s;  blasts: %s' % (' '.join(str(len(x)) for x in nb),
                                                                 ' '.join(str(len(x)) for x in nl)),
             fontsize=8, color=INK)
    footer(fig, 'Centromeres from the UCSC cytoBand acen bands (GRCh38). Candidate density is per Mb of the pooled arms '
                'in each bin; the last bin next to the centromere includes pericentromeric repeats.', 2)
    pdf.savefig(fig)
    plt.close(fig)


def strat_groups(rows):
    out = []
    for lab, name in STRAT_SHOW:
        out.append((name, [r for r in rows if lab in r['strat']]))
    out.append(('None of these', [r for r in rows if not r['strat']]))
    for name, bins in GC_GROUPS:
        out.append((name, [r for r in rows if r.get('gc') in bins]))
    return out


def page_strat(pdf, groups, truth_rows):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Stratification regions (ASAP / GIAB)',
          'Candidates inside each region (a candidate can be in several), against those in none of the repeat / '
          'mappability regions; GC content of the surrounding window (GIAB GC bins). Points: pooled cells; whiskers: '
          '90% interval; regions with < 10 scored candidates left out.')
    labels = [g[0] for g in strat_groups(groups['B-cell'])]
    keys = [('scored', 'Share scored'), ('contra', 'Contradicted (of scored)'), ('supp', 'Supported (of scored)')]
    for k, (key, lab) in enumerate(keys):
        ax = fig.add_axes([0.22 + k * 0.255, 0.2, 0.21, 0.58])
        for j, (ct, col, rows) in enumerate((('B cells', BCELL_C, groups['B-cell']), ('Blasts', BLAST_C, groups['Blast']),
                                             ('Blast truth set', INK, truth_rows))):
            if key == 'scored' and ct == 'Blast truth set':
                pass
            for i, (name, rs) in enumerate(strat_groups(rows)):
                s = summary(rs)
                if (s['n_scored'] < 10) if key != 'scored' else (s['n'] < 20 or s['n_scored'] < 3):
                    continue
                y = i + (j - 1) * 0.22
                v = s[key]
                ax.plot([v[1], v[2]], [y, y], color=col, lw=1.2)
                ax.plot(v[0], y, 'o' if j < 2 else 'D', color=col, ms=4.5 if j < 2 else 3.8, mec='white', mew=0.6,
                        label=ct if i == len(labels) - 1 or (i == 0 and False) else None)
        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels(labels if k == 0 else [])
        ax.axhline(len(STRAT_SHOW) + 0.5, color=GRID, lw=1)
        ax.set_ylim(len(labels) - 0.5, -0.6)
        ax.set_xlim(0, 1)
        ax.set_xlabel(lab)
        style(ax, grid='x')
    h = [plt.Line2D([], [], color=c, marker=m, ls='-', ms=5, lw=1.2) for c, m in ((BCELL_C, 'o'), (BLAST_C, 'o'),
                                                                                   (INK, 'D'))]
    fig.legend(h, ['Healthy B cells', 'Blasts', 'Blast truth set (shared)'], frameon=False, fontsize=8.5, ncol=3,
               loc='upper left', bbox_to_anchor=(0.22, 0.835))
    rows_all = groups['B-cell'] + groups['Blast']
    counts = ', '.join('%s %d' % (name, len(rs)) for name, rs in strat_groups(rows_all)[:len(STRAT_SHOW)])
    fig.text(0.04, 0.11, textwrap.fill('Candidates per region (all 8 cells): %s.' % counts, 165), fontsize=8, color=INK,
             va='top')
    footer(fig, 'Stratifications: ~/PTATO/resources/stratifications_ASAP (stratifications_manifest.tsv). The candidates '
                'come from SMuRF / old PTATO, whose filters already remove much of the hardest sequence.', 3)
    pdf.savefig(fig)
    plt.close(fig)


def page_reading(pdf, groups, truth_rows, length, cen):
    fig = plt.figure(figsize=(11.69, 8.27))
    title(fig, 'Reading and next steps')
    lines = ['# What the figures show (8 cells)']
    for ct in ('B-cell', 'Blast'):
        s = summary(groups[ct])
        lines.append('- %ss: %d candidate SNVs, %.0f%% scored; of the scored, %.0f%% contradicted, %.0f%% supported; '
                     'median DS %.1f.' % (ct, s['n'], 100 * s['scored'][0], 100 * s['contra'][0], 100 * s['supp'][0], s['ds']))
    for ct in ('B-cell', 'Blast'):
        sg = dict(strat_groups(groups[ct]))
        lm, none = summary(sg['Low mappability (150 bp)']), summary(sg['None of these'])
        tr = summary(sg['Tandem repeats + homopolymers'])
        lines.append('- %ss: contradicted %.0f%% in low-mappability candidates and %.0f%% in tandem repeats / homopolymers, '
                     'against %.0f%% outside all regions (scored n = %d, %d, %d).'
                     % (ct, 100 * lm['contra'][0], 100 * tr['contra'][0], 100 * none['contra'][0], lm['n_scored'],
                        tr['n_scored'], none['n_scored']))
    for name in ('Segmental duplications', 'GC > 65%'):
        b = summary(dict(strat_groups(groups['Blast']))[name])
        tr = summary(dict(strat_groups(truth_rows))[name])
        nb = summary(dict(strat_groups(groups['Blast']))['None of these'])
        trn = summary(dict(strat_groups(truth_rows))['None of these'])
        lines.append('- %s (blasts): contradicted %.0f%% vs %.0f%% outside all regions; the truth set is supported %.0f%% '
                     'vs %.0f%% (n = %d vs %d) - here even true mutations lose support.'
                     % (name, 100 * b['contra'][0], 100 * nb['contra'][0], 100 * tr['supp'][0], 100 * trn['supp'][0],
                        tr['n_scored'], trn['n_scored']))
    lines.append('- Along the arms there is no strong telomere-centromere trend in scoring or classes; candidate density '
                 'and the share scored dip slightly next to the centromere (pericentromeric repeats, fewer gHets).')
    c17 = summary([r for r in groups['Blast'] if r['chrom'] == '17'])
    lines.append('- chr17 in the blasts (0-30 Mb, outside the table region): %.0f%% contradicted, %.0f%% supported - '
                 'artefact-like, as in the copy-neutral LOH; the LOH probably starts before 30 Mb. Dioscuri itself can '
                 'point to such regions.' % (100 * c17['contra'][0], 100 * c17['supp'][0]))
    lines += [
        '',
        '# How to read it',
        '- Scoring depends on a heterozygous gHet within one fragment of the candidate, so the share scored follows gHet '
        'density (low in runs of homozygosity, on chrX, in deletions), not the quality of the call.',
        '- A higher contradicted share in a region means more artefact-like linked-read evidence there: PTA artefacts, '
        'or mapping errors that put reads of a paralogous copy on the haplotype (low mappability, segmental '
        'duplications). Dioscuri cannot tell these two apart; both are not true mutations of the cell.',
        '- The blast truth set (shared mutations) is the check on the other side: where it stays supported, Dioscuri does '
        'not penalise true mutations in that region.',
        '',
        '# More data?',
        '- Per chromosome and per arm bin the pooled 8 cells give a few hundred candidates (intervals of +- 5-10 points); '
        'the small regions (MHC, ENCODE blacklist, satellites) have too few for conclusions. The 12-cell set (two blast '
        'clades) roughly doubles the truth set; per-cell patterns need more cells per type.',
        '- Worth adding: gHet density per region (to separate "not scorable" from "artefact-prone"), and the same view '
        'for indels.',
    ]
    text_block(fig, 0.04, 0.89, lines, width=160, size=8.8, gap=0.006)
    footer(fig, 'Generated by docs/scripts/make_genomic_distribution_report.py from the PQD6 8-cell runs (run D).', 4)
    pdf.savefig(fig)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('--base', default=r8.DEFAULT_BASE)
    ap.add_argument('--runs', default='dioscuri_runs_20261201')
    ap.add_argument('--strat', default=DEFAULT_STRAT)
    ap.add_argument('--cytoband', default=DEFAULT_CYTO)
    ap.add_argument('--out', default=os.path.join(DOCS, 'method', 'Dioscuri_1.0.0_genomic_distribution.pdf'))
    a = ap.parse_args()
    d = r8.load(a.base, a.runs)
    length, cen = read_cytoband(a.cytoband)
    groups = collect(d)
    truth_rows = [r for r in groups['Blast'] if r.get('group') == 'shared']
    annotate(groups['B-cell'] + groups['Blast'], a.strat)
    with PdfPages(a.out) as pdf:
        page_chromosomes(pdf, groups, length)
        page_arms(pdf, groups, length, cen, truth_rows)
        page_strat(pdf, groups, truth_rows)
        page_reading(pdf, groups, truth_rows, length, cen)
    print(a.out)


if __name__ == '__main__':
    main()
