#!/usr/bin/env python3
"""
dioscuri_batch.py - one summary report for a batch of cells, from the per-cell Dioscuri QC tables.

    python3 dioscuri_batch.py -q cell1.dioscuri.qc.tsv cell2.dioscuri.qc.tsv ... -o <prefix> \
        [--metadata cells.csv --group-column Cell-type] [--name "batch name"]
    python3 dioscuri_batch.py --dir runs/ -o <prefix>          # every *.dioscuri.qc.tsv below runs/

Writes:
  <prefix>.dioscuri.batch.pdf          overview with flagged cells, metric panels per group, class and burden
                                       plots, one table row per cell
  <prefix>.dioscuri.batch.tsv          one row per cell: the key metrics and the flags
  <prefix>.dioscuri.batch.metrics.tsv  every metric of every cell (long format: sample, metric, value)

The per-cell reports (<cell>.dioscuri.qc.pdf) stay as they are; this report is for finding the cells to look at.
Flags use the same rules and constants as the per-cell QC warnings, plus robust outliers
(|value - median| > 3.5 x 1.4826 x MAD, >= 5 cells): technical metrics (epsilon, q, scored fraction, fragments)
within the group, or the whole batch if the group is smaller; biological metrics (artefact prior, supported SNVs,
burden) only within metadata groups of >= 5 cells, since they differ between cell types. Typical use: one PTATO run
(~10 cells); several runs together with --dir or several -q files.
Needs matplotlib; imports dioscuri.py (same folder) for its version, constants and plot style.
"""
import argparse
import csv
import glob
import math
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dioscuri  # noqa: E402

FLAG_TEXT = {
    'ADMIX': 'possible admixture: purity >= %g (true mutations show REF on their haplotype)' % dioscuri.ADMIXTURE_WARN,
    'NOISE': 'noise model not fitted as a mixture (fallback epsilon)',
    'PHASE': 'read-based phase agrees with the phased VCF in < 95% of gHet pairs',
    'GHETQC': 'many gHets failed QC (> 5% of usable pairs): germline genotypes / copy number',
    'MODEL': 'artefact model not fitted for SNVs (classes fall back to DS thresholds)',
    'NOSCORE': 'no SNV could be scored',
    'SUPART': 'supported and contradicted SNV profiles are similar (cosine > %g)' % dioscuri.SUPPORTED_ARTEFACT_COSINE,
    'OUTLIER': 'robust outlier (metric and direction given; biological metrics only within cell-type groups)',
}
# metrics checked for outliers: (key, label). Technical metrics are checked in every batch; biological ones (they
# differ between cell types, e.g. B cells vs blasts) only within a metadata group of >= MIN_GROUP cells.
TECHNICAL_OUTLIER_METRICS = [('epsilon', 'epsilon'), ('noise_q', 'q'), ('SNV_scored_fraction', 'scored fraction'),
                             ('all_fragments_median', 'fragments')]
BIOLOGICAL_OUTLIER_METRICS = [('artefact_model_SNV_prior', 'artefact prior'), ('SNV_supported', 'supported SNVs'),
                              ('burden_snvs', 'burden')]
OUTLIER_METRICS = TECHNICAL_OUTLIER_METRICS + BIOLOGICAL_OUTLIER_METRICS
MIN_GROUP = 5
LABEL_ALL_MAX = 20          # scatter plots: every point labelled up to this many cells
# metric panels: (key, axis label, log scale)
PANELS = [('epsilon', 'Clean-locus discordance (epsilon)', False),
          ('noise_q', 'Noisy-locus discordance (q)', False),
          ('ghet_phase_agreement', 'Phase agreement with phased VCF', False),
          ('SNV_scored_fraction', 'Scored fraction of SNV candidates', False),
          ('artefact_model_SNV_prior', 'Artefact prior (SNVs)', False),
          ('artefact_model_SNV_mean_phi', 'Mean artefact fraction (phi)', False),
          ('purity_admixture', 'Admixture (purity)', False),
          ('SNV_supported', 'Supported SNVs', False),
          ('contradicted_share', 'Contradicted share of scored SNVs', False),
          ('SNV_fdr_threshold', 'P(artefact) threshold (SNVs)', False),
          ('burden_snvs', 'Burden (autosomal SNVs, pooled)', False),
          ('all_fragments_median', 'Median fragments per scored candidate', False)]
GROUP_COLOURS = ['#0072B2', '#D55E00', '#009E73', '#CC79A7', '#E69F00', '#56B4E9', '#000000']
OTHER_COLOUR = '#9a9a9a'
ROWS_PER_PAGE = 34


def num(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return float('nan')
    return v


def read_qc(paths):
    """{sample: {metric: value (string)}} from one or more qc.tsv files (sample, metric, value). A sample found in
    more than one file (e.g. a re-run when combining runs) is taken from the last file, with a warning."""
    cells, source = {}, {}
    for p in paths:
        with open(p, encoding='utf-8') as f:
            header = f.readline().rstrip('\n').split('\t')
            if header[:3] != ['sample', 'metric', 'value']:
                sys.exit('dioscuri_batch: %s is not a Dioscuri qc.tsv' % p)
            for line in f:
                parts = line.rstrip('\n').split('\t')
                if len(parts) < 3:
                    continue
                if source.get(parts[0], p) != p:
                    sys.stderr.write('dioscuri_batch: %s is in %s and %s; using the latter\n'
                                     % (parts[0], source[parts[0]], p))
                    cells[parts[0]] = {}
                source[parts[0]] = p
                cells.setdefault(parts[0], {})[parts[1]] = parts[2]
    return cells


def read_metadata(path, column):
    """{sample: (group, batch)} from a CSV / TSV with a sample column (sample / Sample)."""
    if not path:
        return {}, None
    with open(path, encoding='utf-8-sig') as f:
        text = f.read()
    delim = '\t' if text.split('\n', 1)[0].count('\t') > text.split('\n', 1)[0].count(',') else ','
    rows = list(csv.DictReader(text.splitlines(), delimiter=delim))
    if not rows:
        return {}, None
    keys = rows[0].keys()
    scol = next((k for k in keys if k.lower() == 'sample'), None)
    if scol is None:
        sys.exit('dioscuri_batch: no sample column in %s' % path)
    if column and column not in keys:
        sys.exit('dioscuri_batch: no column %s in %s (columns: %s)' % (column, path, ', '.join(keys)))
    gcol = column or next((k for k in ('group', 'Group', 'Cell-type', 'cell_type', 'Timepoint') if k in keys), None)
    bcol = next((k for k in keys if k.lower() == 'batch'), None)
    return {r[scol]: (r.get(gcol, '') or 'NA' if gcol else 'all', r.get(bcol, '') if bcol else '') for r in rows}, gcol


def derive(m):
    """numeric metrics of one cell, with derived ones"""
    d = {k: num(v) for k, v in m.items()}
    sc = d.get('SNV_scored', float('nan'))
    d['contradicted_share'] = d.get('SNV_contradicted', float('nan')) / sc if sc and sc == sc else float('nan')
    return d


def robust_outliers(values, limit=3.5):
    """{index: z} for values beyond limit robust z (median / MAD); needs >= 5 finite values and MAD > 0"""
    fin = [(i, v) for i, v in enumerate(values) if v == v and not math.isinf(v)]
    if len(fin) < 5:
        return {}
    med = statistics.median(v for _, v in fin)
    mad = statistics.median(abs(v - med) for _, v in fin) * 1.4826
    if mad <= 0:
        return {}
    return {i: (v - med) / mad for i, v in fin if abs(v - med) / mad > limit}


def flags_for(m, d):
    out = []
    if d.get('purity_admixture', 0) >= dioscuri.ADMIXTURE_WARN:
        out.append('ADMIX')
    # the noise mixture was requested but not fitted (qc.tsv before 1.1.2: noise_model_requested missing, no flag)
    if not str(m.get('epsilon_status', 'mixture')).startswith('mixture') and m.get('noise_model_requested') == 'mixture':
        out.append('NOISE')
    if d.get('ghet_phase_pairs_compared', 0) > 0 and d.get('ghet_phase_agreement', 1) < 0.95:
        out.append('PHASE')
    if d.get('ghet_pairs_usable', 0) > 0 and d.get('ghets_qc_flagged', 0) > 0.05 * d['ghet_pairs_usable']:
        out.append('GHETQC')
    if m.get('artefact_model_enabled', 'yes') == 'yes' and m.get('artefact_model_SNV_status', 'fitted') != 'fitted':
        out.append('MODEL')         # not when the model was turned off (--no-artefact-model, --legacy-scoring, ...)
    if d.get('SNV_scored', 1) == 0:
        out.append('NOSCORE')
    if d.get('profile_cosine_supported_contradicted', 0) > dioscuri.SUPPORTED_ARTEFACT_COSINE:
        out.append('SUPART')
    return out


def build(cells, meta, grouped=None):
    """grouped: the metadata has a group column (default: any metadata); without groups the biological metrics
    (which differ between cell types) are not outlier-tested."""
    names = sorted(cells, key=lambda c: (meta.get(c, ('NA', ''))[0], c))
    data = {c: derive(cells[c]) for c in names}
    groups = {c: meta.get(c, ('all' if not meta else 'NA', ''))[0] for c in names}
    flags = {c: flags_for(cells[c], data[c]) for c in names}
    outl = {c: [] for c in names}
    gnames = sorted(set(groups.values()))
    grouped = bool(meta) if grouped is None else grouped
    for key, label in OUTLIER_METRICS:
        biological = (key, label) in BIOLOGICAL_OUTLIER_METRICS
        for g in gnames:
            members = [c for c in names if groups[c] == g]
            if biological and (not grouped or len(members) < MIN_GROUP):
                continue
            if len(members) < MIN_GROUP:
                members = names
            for i, z in robust_outliers([data[c].get(key, float('nan')) for c in members]).items():
                c = members[i]
                tag = '%s %s' % (label, 'high' if z > 0 else 'low')
                if tag not in outl[c]:
                    outl[c].append(tag)
    for c in names:
        if outl[c]:
            flags[c].append('OUTLIER')
    return names, data, groups, flags, outl


def colours(gnames):
    return {g: (GROUP_COLOURS[i] if i < len(GROUP_COLOURS) else OTHER_COLOUR) for i, g in enumerate(gnames)}


def short(c, names):
    """shortest unique suffix of at least 4 characters"""
    for k in range(4, len(c) + 1):
        if sum(1 for n in names if n.endswith(c[-k:])) == 1:
            return c[-k:]
    return c


def f(x, digits=2, pct=False):
    if x != x:
        return 'NA'
    if pct:
        return '%.0f%%' % (100 * x)
    if abs(x) >= 100 or x == int(x):
        return '%d' % round(x)
    return ('%%.%dg' % digits) % x if abs(x) < 0.01 else ('%%.%df' % digits) % x


def write_tsv(prefix, names, cells, data, groups, flags, outl, meta):
    cols = ['sample', 'group', 'batch', 'SNV_eligible', 'SNV_scored', 'SNV_scored_fraction', 'SNV_supported',
            'SNV_intermediate', 'SNV_contradicted', 'indel_scored', 'indel_supported', 'indel_contradicted',
            'artefact_model_SNV_status', 'artefact_model_SNV_prior', 'artefact_model_SNV_mean_phi', 'purity_admixture',
            'SNV_fdr_threshold', 'SNV_supported_expected_fdr', 'epsilon', 'noise_q', 'ghet_phase_agreement',
            'all_fragments_median', 'candidates_in_cnv_regions', 'burden_snvs', 'burden_snvs_low', 'burden_snvs_high',
            'burden_snvs_posterior', 'flags', 'outliers']
    with open(prefix + '.dioscuri.batch.tsv', 'w', encoding='utf-8') as out:
        out.write('\t'.join(cols) + '\n')
        for c in names:
            row = {'sample': c, 'group': groups[c], 'batch': meta.get(c, ('', ''))[1],
                   'flags': ','.join(flags[c]) or 'none', 'outliers': '; '.join(outl[c]) or 'none'}
            out.write('\t'.join(str(row.get(k, cells[c].get(k, 'NA'))) for k in cols) + '\n')
    with open(prefix + '.dioscuri.batch.metrics.tsv', 'w', encoding='utf-8') as out:
        out.write('sample\tmetric\tvalue\n')
        for c in names:
            for k, v in cells[c].items():
                out.write('%s\t%s\t%s\n' % (c, k, v))


def page_overview(pdf, plt, title, names, cells, data, groups, flags, outl, gcol):
    fig = plt.figure(figsize=(11.69, 8.27))
    fig.text(0.04, 0.955, 'Batch overview', fontsize=14, weight='bold', va='top')
    fig.text(0.96, 0.955, 'Dioscuri %s batch report - %s' % (dioscuri.__version__, title), fontsize=8.5, va='top',
             ha='right')
    gnames = sorted(set(groups.values()))
    versions = sorted({cells[c].get('dioscuri_version', '?') for c in names})
    fdrs = sorted({cells[c].get('max_fdr', '?') for c in names})
    cnv = sum(1 for c in names if cells[c].get('cnv_table', 'none') != 'none')
    lines = ['%d cells%s. Dioscuri %s; max FDR %s; copy-number table for %d cells.'
             % (len(names), (' in %d groups (%s)' % (len(gnames), gcol)) if gcol else '', ', '.join(versions),
                ', '.join(fdrs), cnv), '']
    if cnv < len(names):
        lines[-1:] = ['Cells without a copy-number table: fine if they carry no copy-number changes / LOH (e.g. B cells); '
                      'otherwise re-run them with one.', '']
    w = '%-16s %6s  %-16s %-16s %-17s %-17s %-18s'
    hdr = w % ('Group', 'Cells', 'Supported SNVs', 'Scored fraction', 'Artefact prior', 'Purity', 'Burden')
    lines += ['Medians per group (range):', hdr]

    def mr(vals, fmtf):
        v = [x for x in vals if x == x]
        if not v:
            return 'NA'
        return '%s (%s-%s)' % (fmtf(statistics.median(v)), fmtf(min(v)), fmtf(max(v)))
    for g in gnames:
        mem = [c for c in names if groups[c] == g]
        col = lambda k: [data[c].get(k, float('nan')) for c in mem]  # noqa: E731
        lines.append(w % (
            g[:16], len(mem), mr(col('SNV_supported'), lambda x: '%d' % round(x)),
            mr(col('SNV_scored_fraction'), lambda x: '%.0f%%' % (100 * x)),
            mr(col('artefact_model_SNV_prior'), lambda x: '%.2f' % x),
            mr(col('purity_admixture'), lambda x: '%.2f' % x),
            mr(col('burden_snvs'), lambda x: '%d' % round(x))))
    counts = {k: sum(1 for c in names if k in flags[c]) for k in FLAG_TEXT}
    lines += ['', 'Flags (cells):']
    for k, text in FLAG_TEXT.items():
        lines.append('  %-8s %4d  %s' % (k, counts[k], text))
    att = [c for c in names if flags[c]]
    lines += ['', 'Cells to look at (%d of %d; per-cell report: <cell>.dioscuri.qc.pdf):' % (len(att), len(names))]
    shown = 0
    for c in sorted(att, key=lambda c: (-len(flags[c]), c)):
        if shown >= 22:
            lines.append('  ... %d more: see the table pages / %s' % (len(att) - shown, 'the batch TSV'))
            break
        extra = ' (%s)' % '; '.join(outl[c]) if outl[c] else ''
        lines.append('  %-22s %-14s %s%s' % (c, groups[c][:14], ','.join(k for k in flags[c] if k != 'OUTLIER'),
                                            extra))
        shown += 1
    if not att:
        lines.append('  none')
    fig.text(0.04, 0.89, '\n'.join(lines), fontsize=8.2, family='monospace', va='top', linespacing=1.35)
    pdf.savefig(fig)
    plt.close(fig)


PANEL_FLAG = {'purity_admixture': 'ADMIX', 'ghet_phase_agreement': 'PHASE'}


def page_panels(pdf, plt, title, names, data, groups, flags, outl):
    gnames = sorted(set(groups.values()))
    col = colours(gnames)
    fig, axes = plt.subplots(3, 4, figsize=(11.69, 8.27))
    fig.subplots_adjust(left=0.07, right=0.98, top=0.88, bottom=0.1, hspace=0.55, wspace=0.38)
    fig.text(0.04, 0.955, 'Metrics per cell', fontsize=14, weight='bold', va='top')
    fig.text(0.96, 0.955, 'Dioscuri %s batch report - %s' % (dioscuri.__version__, title), fontsize=8.5, va='top',
             ha='right')
    fig.text(0.04, 0.915, 'One point per cell; open circles: flagged cells (any flag); labelled: cells flagged for '
             'this metric (outlier, or the rule on the dashed line), at most 5 per panel.', fontsize=8.5, va='top')
    olabel = dict(OUTLIER_METRICS)
    rng = __import__('random').Random(7)
    for ax, (key, label, logy) in zip(axes.flat, PANELS):
        dioscuri.axis_style(ax)
        marked = []
        for gi, g in enumerate(gnames):
            mem = [c for c in names if groups[c] == g]
            for c in mem:
                v = data[c].get(key, float('nan'))
                if v != v or (logy and v <= 0):
                    continue
                x = gi + rng.uniform(-0.28, 0.28) if len(mem) > 1 else gi
                ax.scatter([x], [v], s=14, facecolor='none' if flags[c] else col[g], edgecolor=col[g],
                           linewidth=0.9, zorder=3)
                this = (PANEL_FLAG.get(key) in flags[c] or
                        any(t.startswith(olabel.get(key, '\0') + ' ') for t in outl[c]))
                if this:
                    marked.append((x, v, c))
        med = statistics.median([v for _, v, _ in marked]) if marked else 0
        for x, v, c in sorted(marked, key=lambda t: -abs(t[1] - med))[:5]:
            ax.annotate(short(c, names), (x, v), xytext=(3, 2), textcoords='offset points', fontsize=6)
        ax.set_xticks(range(len(gnames)))
        ax.set_xticklabels([g[:10] for g in gnames], fontsize=7, rotation=30 if len(gnames) > 3 else 0, ha='right'
                           if len(gnames) > 3 else 'center')
        ax.set_xlim(-0.6, len(gnames) - 0.4)
        if logy:
            ax.set_yscale('log')
        ax.set_ylabel(label, fontsize=7.5)
        ax.tick_params(labelsize=7)
        if key == 'purity_admixture':
            ax.axhline(dioscuri.ADMIXTURE_WARN, color='#000000', lw=0.8, ls='--')
        if key == 'ghet_phase_agreement':
            ax.axhline(0.95, color='#000000', lw=0.8, ls='--')
    pdf.savefig(fig)
    plt.close(fig)


def page_scatter(pdf, plt, title, names, data, groups, flags):
    gnames = sorted(set(groups.values()))
    col = colours(gnames)
    fig, axes = plt.subplots(2, 2, figsize=(11.69, 8.27))
    fig.subplots_adjust(left=0.08, right=0.8, top=0.88, bottom=0.09, hspace=0.38, wspace=0.3)
    fig.text(0.04, 0.955, 'Classes and burden', fontsize=14, weight='bold', va='top')
    fig.text(0.96, 0.955, 'Dioscuri %s batch report - %s' % (dioscuri.__version__, title), fontsize=8.5, va='top',
             ha='right')
    specs = [('SNV_scored', 'SNV_supported', 'Scored SNVs', 'Supported SNVs'),
             ('burden_snvs', 'SNV_supported', 'Burden (autosomal SNVs, pooled)', 'Supported SNVs'),
             ('purity_admixture', 'artefact_model_SNV_prior', 'Admixture (purity)', 'Artefact prior (SNVs)'),
             ('SNV_eligible', 'contradicted_share', 'SNV candidates', 'Contradicted share of scored SNVs')]
    for ax, (kx, ky, lx, ly) in zip(axes.flat, specs):
        dioscuri.axis_style(ax)
        for g in gnames:
            mem = [c for c in names if groups[c] == g]
            xs = [data[c].get(kx, float('nan')) for c in mem]
            ys = [data[c].get(ky, float('nan')) for c in mem]
            fc = ['none' if flags[c] else col[g] for c in mem]
            ax.scatter(xs, ys, s=18, facecolor=fc, edgecolor=col[g], linewidth=1.0, label=g, zorder=3)
            if len(names) <= LABEL_ALL_MAX:
                for c, x, y in zip(mem, xs, ys):
                    if x == x and y == y:
                        ax.annotate(short(c, names), (x, y), xytext=(3, 2), textcoords='offset points', fontsize=6)
        ax.set_xlabel(lx, fontsize=8.5)
        ax.set_ylabel(ly, fontsize=8.5)
        ax.tick_params(labelsize=7.5)
        if kx == 'purity_admixture':
            ax.axvline(dioscuri.ADMIXTURE_WARN, color='#000000', lw=0.8, ls='--')
    handles, labels = axes.flat[0].get_legend_handles_labels()
    if len(gnames) > 1:
        fig.legend(handles, labels, loc='upper left', bbox_to_anchor=(0.82, 0.86), fontsize=8, frameon=False,
                   title='Group', title_fontsize=8.5)
    fig.text(0.82, 0.55, 'Open circles:\nflagged cells', fontsize=8, va='top')
    pdf.savefig(fig)
    plt.close(fig)


def page_tables(pdf, plt, title, names, data, groups, flags, cells):
    hdr = ['Cell', 'Group', 'SNV cand.', 'Scored', 'Supp.', 'Interm.', 'Contr.', 'Indel S/C', 'Prior', 'Purity',
           'Epsilon', 'q', 'Burden (95% CI)', 'Flags']
    xs = [0.04, 0.17, 0.27, 0.33, 0.385, 0.43, 0.48, 0.53, 0.6, 0.645, 0.695, 0.755, 0.795, 0.895]
    for start in range(0, len(names), ROWS_PER_PAGE):
        chunk = names[start:start + ROWS_PER_PAGE]
        fig = plt.figure(figsize=(11.69, 8.27))
        fig.text(0.04, 0.955, 'Cells (%d-%d of %d)' % (start + 1, start + len(chunk), len(names)), fontsize=14,
                 weight='bold', va='top')
        fig.text(0.96, 0.955, 'Dioscuri %s batch report - %s' % (dioscuri.__version__, title), fontsize=8.5,
                 va='top', ha='right')
        y = 0.9
        for x, h in zip(xs, hdr):
            fig.text(x, y, h, fontsize=7.5, weight='bold', va='top')
        y -= 0.024
        for c in chunk:
            d = data[c]
            vals = [c, groups[c][:14], f(d.get('SNV_eligible', float('nan'))),
                    f(d.get('SNV_scored_fraction', float('nan')), pct=True), f(d.get('SNV_supported', float('nan'))),
                    f(d.get('SNV_intermediate', float('nan'))), f(d.get('SNV_contradicted', float('nan'))),
                    '%s/%s' % (f(d.get('indel_supported', float('nan'))), f(d.get('indel_contradicted', float('nan')))),
                    f(d.get('artefact_model_SNV_prior', float('nan'))), f(d.get('purity_admixture', float('nan'))),
                    '%.4f' % d['epsilon'] if d.get('epsilon', float('nan')) == d.get('epsilon') else 'NA',
                    f(d.get('noise_q', float('nan'))),
                    '%s (%s-%s)' % (f(d.get('burden_snvs', float('nan'))), f(d.get('burden_snvs_low', float('nan'))),
                                    f(d.get('burden_snvs_high', float('nan')))),
                    ','.join(flags[c]) or '-']
            for x, v in zip(xs, vals):
                fig.text(x, y, v, fontsize=7, va='top', family='monospace' if x == xs[0] else None)
            y -= 0.024
        fig.text(0.04, 0.03, 'Supp. / Interm. / Contr.: SNV classes (supported at the cell\'s FDR, intermediate, '
                 'contradicted). Burden: pooled LiRA-style estimate. Flags: see the overview page.', fontsize=7.5)
        pdf.savefig(fig)
        plt.close(fig)


def main(argv=None):
    p = argparse.ArgumentParser(description='Dioscuri %s batch report from per-cell qc.tsv files' %
                                dioscuri.__version__)
    p.add_argument('-q', '--qc', nargs='*', default=[], help='per-cell <cell>.dioscuri.qc.tsv files')
    p.add_argument('--dir', action='append', default=[], help='folder searched recursively for *.dioscuri.qc.tsv')
    p.add_argument('-o', '--output', required=True, help='output prefix')
    p.add_argument('--metadata', help='CSV / TSV with a sample column (and optionally group / batch columns)')
    p.add_argument('--group-column', help='metadata column used as group (default: group, Cell-type or Timepoint)')
    p.add_argument('--name', help='batch name in the page headers (default: the output prefix)')
    p.add_argument('--no-pdf', action='store_true', help='write the TSVs only')
    a = p.parse_args(argv)
    paths = list(a.qc)
    for d in a.dir:
        paths += sorted(glob.glob(os.path.join(d, '**', '*.dioscuri.qc.tsv'), recursive=True))
    if not paths:
        p.error('no qc.tsv files (use -q or --dir)')
    cells = read_qc(paths)
    meta, gcol = read_metadata(a.metadata, a.group_column)
    missing = [c for c in cells if meta and c not in meta]
    if missing:
        sys.stderr.write('dioscuri_batch: not in the metadata (group NA): %s\n' % ', '.join(sorted(missing)))
    names, data, groups, flags, outl = build(cells, meta, grouped=gcol is not None)
    write_tsv(a.output, names, cells, data, groups, flags, outl, meta)
    if not a.no_pdf:
        import matplotlib
        matplotlib.use('Agg')
        matplotlib.rcParams.update(dioscuri.PLOT_RC)
        import matplotlib.pyplot as plt
        from matplotlib.backends.backend_pdf import PdfPages
        title = a.name or os.path.basename(a.output)
        with PdfPages(a.output + '.dioscuri.batch.pdf') as pdf:
            page_overview(pdf, plt, title, names, cells, data, groups, flags, outl, gcol)
            page_panels(pdf, plt, title, names, data, groups, flags, outl)
            page_scatter(pdf, plt, title, names, data, groups, flags)
            page_tables(pdf, plt, title, names, data, groups, flags, cells)
    n_flag = sum(1 for c in names if flags[c])
    sys.stderr.write('dioscuri_batch: %d cells, %d flagged -> %s.dioscuri.batch.{pdf,tsv,metrics.tsv}\n'
                     % (len(names), n_flag, a.output))
    return 0


if __name__ == '__main__':
    sys.exit(main())
