#!/usr/bin/env python3
"""
The Dioscuri VCF output explained: FORMAT fields DS, DSP, DSC, DSR, DSN, DSB, DSF, DSD, the TXT-only score columns and
the ##dioscuri header lines, with worked examples. One source (the tables below) -> docs/method/Dioscuri_1.1.0_VCF_fields.pdf
and docs/VCF_FIELDS.md. Update the tables when an output changes and re-run:

    python3 docs/scripts/make_vcf_fields_table.py          (needs matplotlib; imports dioscuri.py for the examples)

The one-line descriptions that dioscuri.py writes into the VCF header are checked against FIELDS: a field added to or
removed from dioscuri.py without updating this table stops the script.
"""
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))     # docs/scripts
DOCS = os.path.dirname(HERE)                          # docs
ROOT = os.path.dirname(DOCS)                          # the repo (dioscuri.py)
sys.path.insert(0, ROOT)
os.environ.setdefault('MPLCONFIGDIR', os.path.join(os.environ.get('TMPDIR', '/tmp'), 'dioscuri_mpl'))

import dioscuri  # noqa: E402

UPDATED = '2026-12-07'
TITLE = 'Dioscuri %s - VCF output fields' % dioscuri.__version__

# (field, Number/Type, what it is, how it is computed, how to read it, missing when, TXT column)
FIELDS = [
    ('DS', '1 / Float',
     'Dioscuri score: evidence that the candidate is a true mutation rather than a PTA artefact.',
     'Per haplotype block, two models with equal priors: true (ALT on the mutated haplotype at 1 - eps, REF at eps) '
     'and artefact (ALT on a fraction phi = 0.5 of that haplotype\'s copies). Only the mutated haplotype\'s fragments '
     'count; the other haplotype\'s cancel. eps from the cell\'s noise model; purity c included when > 0. '
     'DS = -10 log10 P(artefact | reads), averaged over the informative blocks.',
     'Phred scale: DS 10 = P(artefact) 0.1, DS 20 = 0.01, DS 30 = 0.001. DS < 1 (P(artefact) > 0.79): '
     'contradicted. No upper limit; grows with the ALT fragments on the mutated haplotype. Comparable between '
     'cells only roughly (the artefact rate differs per cell: use DSP / DSC).',
     'no haplotype block with an ALT fragment linked to a gHet (no linkage evidence)',
     'DS'),
    ('DSP', '1 / Float',
     'Posterior probability that the candidate is a PTA artefact, learned per cell; from the prior set by --artefact-prior (default context).',
     'The artefact model fitted by EM on the cell\'s own candidates: prior pi (artefact share), the distribution of '
     'the artefact fraction phi (grid 0.1-0.8) and the cell\'s purity c (admixture, 0-0.20). Candidates in '
     '--cnv-table regions are left out of the fit.',
     '0 to 1; the expected false-discovery rate of a set of calls is the mean of their DSP. Model values per cell '
     'in ##dioscuriArtefactModel. Artefacts on all copies of their haplotype (phi = 1) look like true mutations '
     'and are not detectable by any linked-read method.',
     'no DS; or no artefact model for the cell (too few candidates: Status in ##dioscuriArtefactModel)',
     'P_artefact'),
    ('DSC', '1 / String',
     'Class of the candidate in this cell: supported, intermediate or contradicted.',
     'contradicted: DS < 1 (--qc-ds-low). supported: DSP <= the cell\'s threshold, i.e. in the largest set of '
     'candidates whose mean DSP (expected FDR) is <= --max-fdr (0.1), and DSP <= --max-call-p (0.5); threshold set '
     'per variant type, outside --cnv-table regions. intermediate: the rest. Without an artefact model: supported = '
     'DS >= 10 (--qc-ds-high).',
     'The class to use downstream. supported = true-mutation calls at <= 10% expected FDR in this cell; '
     'contradicted = linked reads argue for an artefact; intermediate = not enough evidence either way. PTATO 2 '
     'PASS: supported -> PASS, contradicted -> not PASS, intermediate -> PTAprob (thresholds.ini [Dioscuri] '
     'max_fdr). Threshold and count: FdrThreshold, Supported in ##dioscuriArtefactModel.',
     'no DS',
     'class'),
    ('DSR', '1 / String',
     'Copy-number / LOH region of --cnv-table that contains the candidate in this cell.',
     'From the optional --cnv-table (sample, chrom, start, end, copy_number, loh). Label: CN<n> for copy number '
     'n != 2, LOH for loss of heterozygosity, joined by "_" (e.g. CN3_LOH); "altered" if neither column says more.',
     'Classes are less reliable here: the artefact model assumes two haplotypes in equal copy number (a gain changes '
     'the expected ALT fraction, LOH removes the gHets). The candidate still gets DS, DSP and DSC.',
     'no --cnv-table, the cell is not in it, or the candidate lies outside its regions',
     'cnv (comma for "_")'),
    ('DSN', '1 / Integer',
     'Number of informative gHets.',
     'Germline heterozygous SNPs (gHets; from --ghet-sample, the normal) linked by a fragment to the candidate, with '
     '>= 1 linked fragment carrying the somatic ALT, and not failed in the gHet QC (allelic imbalance in the normal or '
     'the cell).',
     'More gHets = more independent views of the haplotype. DSN 1 with a high DS rests on one SNP; check it in IGV '
     'if it matters.',
     'no DS',
     'ghets_informative'),
    ('DSB', '1 / Integer',
     'Number of informative haplotype blocks; DS is the mean over these blocks.',
     'gHets joined into a block when reads link them (or phasing from --phased-vcf joins them), so the fragments of '
     'one haplotype are pooled; a block counts when >= 1 linked fragment carries the somatic ALT.',
     'Usually 1. Several blocks: the candidate is linked to gHets that could not be joined; DS averages them.',
     'no DS',
     'haplotype_blocks'),
    ('DSF', '1 / Integer',
     'Number of informative fragments (read pairs).',
     'Read pairs that cover the candidate and a gHet (in the same read or through the mate, insert <= --max-insert), '
     'MAPQ and base quality >= 20, counted once even if they reach several gHets.',
     'The amount of linked-read evidence behind DS. Few fragments limit DS: with no REF fragment on the mutated '
     'haplotype, 1, 2 and 3 ALT fragments give DS 4.8, 7.0 and 9.5 (eps 0.001), so DS >= 10 needs at least 4.',
     'no DS',
     'fragments'),
    ('DSD', '1 / Float',
     'Discordant fraction: REF fragments on the mutated haplotype / all fragments on it.',
     'The mutated haplotype is the one carrying the ALT fragments; its REF fragments are the discordant ones '
     '(LiRA\'s "discordant reads").',
     'About 0 for a true mutation (only eps), about 0.5 for an artefact on half of the haplotype\'s copies, '
     '1 - phi in general. The raw number behind DS, before the noise model.',
     'no fragment on the mutated haplotype',
     'discordant_fraction'),
    ('DSPS', '1 / Float',
     'DSP with one artefact prior per cell (Dioscuri 1.0.0 behaviour).',
     'As DSP / DSC; one prior pi per cell.',
     'DSP / DSC are a copy of this one or of the other, as set by --artefact-prior.',
     'as DSP / DSC',
     'P_artefact_single'),
    ('DSCS', '1 / String',
     'DSC with one artefact prior per cell.',
     'As DSP / DSC; one prior pi per cell.',
     'DSP / DSC are a copy of this one or of the other, as set by --artefact-prior.',
     'as DSP / DSC',
     'class_single'),
    ('DSPX', '1 / Float',
     'DSP with context priors: C>T at CpG, other C>T, all other SNVs.',
     'As DSP / DSC, with pi per substitution class, each shrunk to the single prior (weight 20 candidates). Indels as the single prior.',
     'DSP / DSC are a copy of this one or of the other, as set by --artefact-prior.',
     'as DSP / DSC; or no --reference',
     'P_artefact_context'),
    ('DSCX', '1 / String',
     'DSC with context priors.',
     'As DSP / DSC, with pi per substitution class, each shrunk to the single prior (weight 20 candidates). Indels as the single prior.',
     'DSP / DSC are a copy of this one or of the other, as set by --artefact-prior.',
     'as DSP / DSC; or no --reference',
     'class_context'),
]

# TXT-only score columns (<prefix>.dioscuri.txt): (column, what it is)
TXT_SCORES = [
    ('DS_learned', 'DS with the learned phi distribution of the cell in place of phi = 0.5 (equal priors).'),
    ('DS_fixed_epsilon', 'DS with the fixed eps (--epsilon-fixed, 0.001) instead of the noise model: the effect of the '
                         'noise model.'),
    ('DS_single_epsilon', 'DS with one pooled eps for the cell (no depth / distance dependence).'),
    ('DS_ghet_mean', 'Mean of the per-gHet scores (the Walker 2.x way of combining gHets), for comparison.'),
    ('DS_min', 'Lowest per-gHet score.'),
    ('mut_hap_alt, mut_hap_ref, other_hap_alt, other_hap_ref', 'The fragment counts behind DS, per haplotype.'),
]

# header lines: (line, keys and meaning)
HEADER = [
    ('##dioscuriVersion', 'Dioscuri version that wrote the file.'),
    ('##dioscuriCommand', 'The full command line.'),
    ('##dioscuriEpsilon', 'Per cell: Epsilon (background discordance of clean loci), Model (mixture or single), '
                          'SinglePooledEpsilon, Status; with the mixture: NoisyLocusDiscordance (q), NoisyLocusShareCoef, '
                          'NoisyLocusShareCaps (the share w of noisy loci by depth and distance).'),
    ('##dioscuriArtefactModel', 'Per cell and variant type: Status, Candidates (used in the fit), Prior (pi), MeanPhi, '
                                'PhiGrid / PhiWeights (the learned phi distribution), Purity (c), MaxFDR, FdrThreshold '
                                '(the cell\'s DSP cut-off), Supported (number of supported candidates), PriorUsed; SNVs: SingleSupported, '
                                'ContextSupported, ContextPriors.'),
]


def check_against_dioscuri():
    """The FORMAT fields that dioscuri.py defines must be exactly the ones in FIELDS."""
    import inspect
    src = inspect.getsource(dioscuri.add_header_lines)
    defined = set()
    for line in src.splitlines():
        s = line.strip()
        if s.startswith("('DS"):
            defined.add(s.split("'")[1])
    mine = {f[0] for f in FIELDS}
    if defined != mine:
        sys.exit('make_vcf_fields_table: FIELDS (%s) differ from dioscuri.py (%s); update the table'
                 % (' '.join(sorted(mine)), ' '.join(sorted(defined))))


def examples():
    """Worked examples, scored with dioscuri.ds_haplotype (eps 0.001, phi 0.5, no noise mixture). Fragment counts on
    the mutated haplotype (ALT, REF) and on the other haplotype (REF)."""
    cases = [('true mutation', 6, 0, 5), ('true mutation, little data', 1, 0, 1), ('PTA artefact', 3, 3, 5)]
    out = []
    for name, ma, mr, orf in cases:
        ds = dioscuri.ds_haplotype(ma, mr, 0, orf, 0.001, 0.5)
        out.append((name, ma, mr, orf, ds, mr / (ma + mr), dioscuri.ds_class(ds, {'qc_ds_low': 1.0, 'qc_ds_high': 10.0})))
    return out


def fmt_ds(x):
    return '%.0f' % x if x >= 100 else ('%.1f' % x if x >= 1 else '%.2f' % x)


def markdown():
    out = ['# %s' % TITLE, '',
           'Generated by `docs/scripts/make_vcf_fields_table.py` (also writes `docs/method/Dioscuri_1.1.0_VCF_fields.pdf`). '
           'Updated %s.' % UPDATED, '',
           'FORMAT fields, per cell, written for every scored candidate of `<prefix>.dioscuri.vcf`. '
           'The same values are in `<prefix>.dioscuri.txt` (column given).', '',
           '| Field | Number / Type | What it is | How it is computed | How to read it | Missing when | TXT column |',
           '|---|---|---|---|---|---|---|']
    out += ['| `%s` | %s | %s | %s | %s | %s | `%s` |' % f for f in FIELDS]
    out += ['', '## Worked examples', '',
            'One haplotype block, eps = 0.001, phi = 0.5, no noise mixture; classes with the fallback thresholds '
            '(DS >= 10 / < 1). In a run, DSP and DSC also depend on the cell\'s learned artefact model.', '',
            '| Case | mutated haplotype ALT | mutated haplotype REF | other haplotype REF | DS | DSD | class (fallback) |',
            '|---|---|---|---|---|---|---|']
    out += ['| %s | %d | %d | %d | %s | %.2f | %s |' % (n, a, r, o, fmt_ds(ds), d, c)
            for n, a, r, o, ds, d, c in examples()]
    out += ['', '## Score columns in the TXT only', '', '| Column | What it is |', '|---|---|']
    out += ['| `%s` | %s |' % r for r in TXT_SCORES]
    out += ['', '## Header lines', '', '| Line | Contents |', '|---|---|']
    out += ['| `%s` | %s |' % r for r in HEADER]
    return '\n'.join(out) + '\n'


def pdf(path):
    import matplotlib
    matplotlib.use('Agg')
    matplotlib.rcParams['pdf.fonttype'] = 42
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    ink, ink2, line, accent = '#000000', '#000000', '#d9d9d9', '#1f5f99'
    cls_col = {'supported': '#2e8b57', 'intermediate': '#b07d00', 'contradicted': '#c0392b'}
    pages = []

    def new_page(first=False):
        fig = plt.figure(figsize=(11.69, 8.27))
        fig.text(0.04, 0.96, TITLE, fontsize=17 if first else 12, weight='bold', color=ink, va='top')
        fig.text(0.96, 0.02, 'Source: docs/scripts/make_vcf_fields_table.py (also docs/VCF_FIELDS.md). Updated %s. '
                             'Page %d' % (UPDATED, len(pages) + 1), fontsize=7.5, color=ink2, ha='right')
        pages.append(fig)
        return fig

    def wrap_chars(w, size):        # characters per line of a column w (fraction of the page width) at size pt
        return max(6, int(w * 842 / (size * 0.60)) - 2)

    def table(fig, top, title, header, rows, widths, mono=(0,), size=8, types=None):
        if title:
            fig.text(0.04, top, title, fontsize=12, weight='bold', color=ink, va='top')
            top -= 0.04
        xs, x = [], 0.04
        for w in widths:
            xs.append(x)
            x += w
        for xx, h in zip(xs, header):
            fig.text(xx, top, h, fontsize=8.5, weight='bold', color=ink2, va='top')
        y = top - 0.03
        for i, r in enumerate(rows):
            cells = [textwrap.fill(str(v), wrap_chars(w, size + (1.5 if j == 0 else 0)))
                     for j, (v, w) in enumerate(zip(r, widths))]
            n = max(c.count('\n') + 1 for c in cells)
            if types:
                n = max(n, 3)
            fig.lines.append(plt.Line2D([0.04, 0.96], [y + 0.009, y + 0.009], color=line, lw=0.6,
                                        transform=fig.transFigure))
            for j, (xx, c) in enumerate(zip(xs, cells)):
                fig.text(xx, y, c, fontsize=size + (1.5 if j == 0 else 0), va='top', linespacing=1.3,
                         color=accent if j == 0 else ink, weight='bold' if j == 0 else 'normal',
                         family='monospace' if j in mono else None)
            if types:
                fig.text(xs[0], y - 0.024, types[i], fontsize=7.5, color=ink2, va='top')
            y -= 0.0178 * n * size / 8 + 0.016
        return y

    def subtitle(fig, y, text):
        fig.text(0.04, y, textwrap.fill(text, 175), fontsize=8.5, color=ink2, va='top', linespacing=1.3)

    head = ['Field', 'What it is', 'How it is computed', 'How to read it', 'Missing when', 'TXT column']
    widths = [0.07, 0.15, 0.26, 0.23, 0.10, 0.12]
    rows = [(f[0], f[2], f[3], f[4], f[5], f[6]) for f in FIELDS]
    types = [f[1] for f in FIELDS]
    fig = new_page(first=True)
    subtitle(fig, 0.918, 'FORMAT fields per cell in <prefix>.dioscuri.vcf, written for every scored candidate; the same '
                         'values are in <prefix>.dioscuri.txt (column on the right). Defaults shown; options in the '
                         'README. Score: DS. Per-cell call: DSP, DSC. Context: DSR. Evidence behind DS: DSN, DSB, DSF, DSD.')
    table(fig, 0.86, None, head, rows[:4], widths, types=types[:4])
    fig = new_page()
    y = table(fig, 0.9, None, head, rows[4:8], widths, types=types[4:8])

    fig.text(0.04, y - 0.02, 'Worked examples', fontsize=12, weight='bold', color=ink, va='top')
    subtitle(fig, y - 0.06, 'One haplotype block, eps = 0.001, phi = 0.5, no noise mixture; scored with '
                            'dioscuri.ds_haplotype. Class with the fallback thresholds (DS >= 10 supported, < 1 '
                            'contradicted); in a run DSP and DSC also depend on the cell\'s learned artefact model.')
    hdr = ['Case', 'mutated hap. ALT', 'mutated hap. REF', 'other hap. REF', 'DS', 'DSD', 'class (fallback)']
    xs = [0.04, 0.27, 0.39, 0.51, 0.63, 0.71, 0.79]
    y -= 0.12
    for xx, h in zip(xs, hdr):
        fig.text(xx, y, h, fontsize=8.5, weight='bold', color=ink2, va='top')
    y -= 0.03
    for n, a, r, o, ds, d, c in examples():
        fig.lines.append(plt.Line2D([0.04, 0.96], [y + 0.009, y + 0.009], color=line, lw=0.6, transform=fig.transFigure))
        for xx, v in zip(xs, [n, a, r, o, fmt_ds(ds), '%.2f' % d]):
            fig.text(xx, y, str(v), fontsize=9, color=ink, va='top')
        fig.text(xs[6], y, c, fontsize=9, color=cls_col.get(c, ink), weight='bold', va='top')
        y -= 0.03
    subtitle(fig, y - 0.005, 'The other haplotype\'s REF fragments do not change DS (they are expected under both '
                             'models); in Walker 2.2.0 they counted as support.')

    fig = new_page()
    table(fig, 0.9, 'Both artefact priors', head, rows[8:], widths, types=types[8:])
    fig = new_page()
    y = table(fig, 0.9, 'Score columns in the TXT only', ['Column', 'What it is'], TXT_SCORES, [0.30, 0.62], size=8.5)
    table(fig, y - 0.04, 'Header lines', ['Line', 'Contents'], HEADER, [0.22, 0.70], size=8.5)

    with PdfPages(path) as pp:
        for f in pages:
            pp.savefig(f)
            plt.close(f)


def main():
    check_against_dioscuri()
    out_pdf = os.path.join(DOCS, 'method', 'Dioscuri_1.1.0_VCF_fields.pdf')
    os.makedirs(os.path.dirname(out_pdf), exist_ok=True)
    with open(os.path.join(DOCS, 'VCF_FIELDS.md'), 'w') as f:
        f.write(markdown())
    pdf(out_pdf)
    print('written: docs/VCF_FIELDS.md, docs/method/Dioscuri_1.1.0_VCF_fields.pdf')


if __name__ == '__main__':
    main()
