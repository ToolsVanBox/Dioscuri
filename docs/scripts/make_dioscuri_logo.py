#!/usr/bin/env python3
"""
Logos for Dioscuri. Chosen (2026-12-01): B2u-2, the Gemini twins (true star
chains, upright) inside two coverage tracks, one per haplotype. Wordmark: JetBrainsMono Nerd Font (docs/logo/fonts, OFL).

    python3 docs/scripts/make_dioscuri_logo.py [--out PDF]
"""
import argparse
import os
import textwrap

os.environ.setdefault('MPLCONFIGDIR', os.path.join(os.environ.get('TMPDIR', '/tmp'), 'walker_mpl'))
import matplotlib  # noqa: E402
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['font.family'] = 'DejaVu Sans'
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.patches import Circle, FancyBboxPatch, Arc, Rectangle  # noqa: E402
from matplotlib.font_manager import FontProperties  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))     # docs/scripts
DOCS = os.path.dirname(HERE)                          # docs
ROOT = os.path.dirname(DOCS)                          # the repo (dioscuri.py)
INK, INK2, PAPER, DARK = '#1f1f1f', '#6b6b6b', '#ffffff', '#16181d'
BLUE, ORANGE = '#1d4f91', '#b8430f'              # darkened haplotype colours (light backgrounds)
BLUE_D, ORANGE_D = '#3b82e0', '#f0702e'          # brighter versions for dark backgrounds
ACRONYM = 'DIscovery Of Somatic Changes Using Read-linked Inference'
FONT_DIR = os.path.join(DOCS, 'logo', 'fonts')
FP_WORD = FontProperties(fname=os.path.join(FONT_DIR, 'JetBrainsMonoNerdFont-ExtraBold.ttf'))
FP_SUB = FontProperties(fname=os.path.join(FONT_DIR, 'JetBrainsMonoNerdFont-Medium.ttf'))
FP_SUB_B = FontProperties(fname=os.path.join(FONT_DIR, 'JetBrainsMonoNerdFont-ExtraBold.ttf'))


def acronym_layers(text=ACRONYM):
    """(plain, highlighted): the same string twice, the acronym's letters blanked in one and kept in the other
    (the leading capitals of each word). Monospace, so the two layers align exactly."""
    keep = []
    for word in text.split(' '):
        k = 0
        while k < len(word) and word[k].isupper():
            k += 1
        keep += [True] * k + [False] * (len(word) - k) + [False]
    keep = keep[:len(text)]
    plain = ''.join(' ' if kp else c for c, kp in zip(text, keep))
    high = ''.join(c if kp else ' ' for c, kp in zip(text, keep))
    return plain, high


def _twins(ax, blue, orange, s, r=2.0):
    ax.add_patch(Circle((3.7, 3.0), r, facecolor=blue, edgecolor='none', zorder=2))
    ax.add_patch(Circle((6.3, 3.0), r - 0.14, facecolor='none', edgecolor=orange, lw=5.5 * s, zorder=3))


def _dot(ax, x, y, ink, paper, inside, s, rad=0.22):
    ax.add_patch(Circle((x, y), rad, facecolor=paper if inside else ink, edgecolor=ink, lw=1.6 * s, zorder=5))


def mark_a1(ax, ink=INK, paper=PAPER, blue=BLUE, orange=ORANGE, s=1.0):
    """Linked twins: identical circles, one solid, one open; one sparse line (a haplotype) runs through both."""
    _twins(ax, blue, orange, s)
    ax.plot([0.7, 9.3], [3.0, 3.0], color=ink, lw=2.2 * s, solid_capstyle='round', zorder=4)
    for x in (1.15, 2.9, 5.0, 7.6, 8.85):
        _dot(ax, x, 3.0, ink, paper, (x - 3.7) ** 2 < 4 and x < 5.0, s, 0.24)


def _a2_lines(ax, ink, paper, s):
    """Two haplotypes with the same sparse germline hets, placed clear of the circle edges (no dot on a stroke)."""
    for y in (3.62, 2.38):
        ax.plot([0.7, 9.3], [y, y], color=ink, lw=2.0 * s, solid_capstyle='round', zorder=4)
        for x in (1.15, 2.75, 7.25, 8.85):
            inside = (x - 3.7) ** 2 + (y - 3) ** 2 < 4
            _dot(ax, x, y, ink, paper, inside, s, 0.18)


def mark_a2(ax, ink=INK, paper=PAPER, blue=BLUE, orange=ORANGE, s=1.0):
    """Linked twins, two haplotypes: the same sparse marks on both lines; the somatic variant is one larger solid
    dot on the upper line only, in the overlap of the twins."""
    _twins(ax, blue, orange, s)
    _a2_lines(ax, ink, paper, s)
    ax.add_patch(Circle((5.0, 3.62), 0.32, facecolor=ink, edgecolor=paper, lw=1.6 * s, zorder=6))


def mark_a2b(ax, ink=INK, paper=PAPER, blue=BLUE, orange=ORANGE, s=1.0):
    """As A2, the variant as a short bar across the upper line (like a mark on a chromosome) instead of a dot."""
    _twins(ax, blue, orange, s)
    _a2_lines(ax, ink, paper, s)
    ax.add_patch(FancyBboxPatch((5.0 - 0.13, 3.62 - 0.5), 0.26, 1.0, boxstyle='round,pad=0,rounding_size=0.13',
                                facecolor=ink, edgecolor=paper, lw=1.4 * s, zorder=6))


# Gemini (J2000, approximate): RA hours, Dec degrees, magnitude
GEM = {'Castor': (7.577, 31.89, 1.6), 'Pollux': (7.755, 28.03, 1.1), 'Alhena': (6.629, 16.40, 1.9),
       'Mebsuta': (6.732, 25.13, 3.0), 'Tejat': (6.383, 22.51, 2.9), 'Propus': (6.248, 22.51, 3.3),
       'Wasat': (7.335, 21.98, 3.5), 'Mekbuda': (7.068, 20.57, 3.9), 'kappa': (7.740, 24.40, 3.6),
       'theta': (6.880, 33.96, 3.6), 'iota': (7.428, 27.80, 3.8), 'tau': (7.185, 30.25, 4.4),
       'upsilon': (7.598, 26.90, 4.1), 'lambda': (7.301, 16.54, 3.6), 'xi': (6.755, 12.90, 3.4)}
GEM_LINES = [('Castor', 'tau'), ('tau', 'theta'), ('tau', 'Mebsuta'), ('Mebsuta', 'Tejat'), ('Tejat', 'Propus'),
             ('tau', 'iota'), ('iota', 'upsilon'), ('upsilon', 'Pollux'), ('Pollux', 'kappa'),
             ('upsilon', 'Wasat'), ('Wasat', 'Mekbuda'), ('Mekbuda', 'Alhena'), ('Wasat', 'lambda'),
             ('lambda', 'xi')]
CASTOR_BODY = ['Castor', 'tau', 'Mebsuta', 'Tejat', 'Propus']
POLLUX_BODY = ['Pollux', 'upsilon', 'Wasat', 'Mekbuda', 'Alhena']


def gem_xy(names=None):
    """Sky positions (north up, east left) scaled into the 10 x 6 canvas, centred."""
    import math
    names = names or list(GEM)
    pts = {n: (-GEM[n][0] * 15 * math.cos(math.radians(24)), GEM[n][1]) for n in GEM}
    xs = [p[0] for p in pts.values()]
    ys = [p[1] for p in pts.values()]
    sc = 5.4 / (max(ys) - min(ys))
    cx, cy = (max(xs) + min(xs)) / 2, (max(ys) + min(ys)) / 2
    return {n: (5 + (pts[n][0] - cx) * sc, 3 + (pts[n][1] - cy) * sc) for n in names}


def mark_b1(ax, ink=INK, paper=PAPER, blue=BLUE, orange=ORANGE, s=1.0, faint='#9a9a9a'):
    """Gemini: the full figure; Castor (bluish-white star) solid blue, Pollux (orange giant) open orange."""
    xy = gem_xy()
    for a, b in GEM_LINES:
        ax.plot([xy[a][0], xy[b][0]], [xy[a][1], xy[b][1]], color=faint, lw=1.3 * s, zorder=1)
    for n, (x, y) in xy.items():
        if n in ('Castor', 'Pollux'):
            continue
        rad = 0.07 + 0.05 * (4.5 - GEM[n][2])
        ax.add_patch(Circle((x, y), rad, facecolor=ink, edgecolor='none', zorder=2))
    ax.add_patch(Circle(xy['Castor'], 0.42, facecolor=blue, edgecolor='none', zorder=3))
    ax.add_patch(Circle(xy['Pollux'], 0.42 - 0.07, facecolor=paper, edgecolor=orange, lw=3.6 * s, zorder=3))


def depth_profile(n=360, seed=7):
    """A smooth, deterministic pseudo-coverage profile in [0, 1] around the circle (sum of a few sines)."""
    import math
    import random
    rnd = random.Random(seed)
    waves = [(k, rnd.uniform(0, 2 * math.pi), rnd.uniform(0.4, 1.0) / k ** 0.7) for k in (2, 3, 5, 7, 11, 17)]
    vals = [sum(a * math.sin(k * 2 * math.pi * i / n + ph) for k, ph, a in waves) for i in range(n)]
    lo, hi = min(vals), max(vals)
    return [(v - lo) / (hi - lo) for v in vals]


def _twins_upright(ax, ink, paper, blue, orange, s, radius=2.3, spread=1.5):
    """The two star chains, rotated upright, spread apart a little (stylised) and centred in a circle of radius."""
    import math
    names = CASTOR_BODY + POLLUX_BODY + ['iota']
    raw = gem_xy(names)
    hx = (raw['Castor'][0] + raw['Pollux'][0]) / 2
    hy = (raw['Castor'][1] + raw['Pollux'][1]) / 2
    fx = (raw['Propus'][0] + raw['Alhena'][0]) / 2
    fy = (raw['Propus'][1] + raw['Alhena'][1]) / 2
    ang = -math.pi / 2 - math.atan2(fy - hy, fx - hx)
    ca, sa = math.cos(ang), math.sin(ang)
    raw = {n: (x * ca - y * sa, x * sa + y * ca) for n, (x, y) in raw.items()}
    mx = sum(x for x, _ in raw.values()) / len(raw)
    raw = {n: ((x - mx) * spread, y) for n, (x, y) in raw.items()}
    xs = [p[0] for p in raw.values()]
    ys = [p[1] for p in raw.values()]
    cx, cy = (max(xs) + min(xs)) / 2, (max(ys) + min(ys)) / 2
    rmax = max(math.hypot(x - cx, y - cy) for x, y in raw.values()) + 0.45
    sc = radius / rmax
    xy = {n: (5 + (x - cx) * sc, 3 + (y - cy) * sc) for n, (x, y) in raw.items()}
    for body, colr in ((CASTOR_BODY, blue), (POLLUX_BODY, orange)):
        ax.plot([xy[n][0] for n in body], [xy[n][1] for n in body], color=colr, lw=2.4 * s,
                solid_capstyle='round', solid_joinstyle='round', zorder=1)
        for n in body[1:]:
            ax.add_patch(Circle(xy[n], 0.14, facecolor=colr, edgecolor='none', zorder=2))
    for a, b in (('tau', 'iota'), ('iota', 'upsilon')):
        ax.plot([xy[a][0], xy[b][0]], [xy[a][1], xy[b][1]], color=ink, lw=1.5 * s, ls=(0, (2, 1.6)), zorder=1)
    ax.add_patch(Circle(xy['iota'], 0.09, facecolor=ink, edgecolor='none', zorder=2))
    ax.add_patch(Circle(xy['Castor'], 0.33, facecolor=blue, edgecolor='none', zorder=3))
    ax.add_patch(Circle(xy['Pollux'], 0.33 - 0.06, facecolor=paper, edgecolor=orange, lw=3.0 * s, zorder=3))


def mark_b2u_solid(ax, ink=INK, paper=PAPER, blue=BLUE, orange=ORANGE, s=1.0):
    """Upright twins in a thick ring."""
    ax.add_patch(Circle((5, 3), 2.72, facecolor='none', edgecolor=ink, lw=6.5 * s, zorder=0))
    _twins_upright(ax, ink, paper, blue, orange, s, radius=2.25)


GAP_DEG = 28          # no coverage drawn within this many degrees of the top and the bottom


def _half_profiles(n, seeds=(7, 13), power=1.8):
    """Two independent depth profiles (left = orange haplotype, right = blue haplotype), contrast stretched."""
    return [[v ** power for v in depth_profile(n=n, seed=sd)] for sd in seeds]


def _side(theta_deg):
    """'left' / 'right' of the vertical axis, or None in the top / bottom gaps (theta from the top, clockwise)."""
    t = theta_deg % 360
    if t < GAP_DEG or t > 360 - GAP_DEG or abs(t - 180) < GAP_DEG:
        return None
    return 'right' if t < 180 else 'left'


def mark_b2u_bars(ax, ink=INK, paper=PAPER, blue=BLUE, orange=ORANGE, s=1.0):
    """Upright twins inside two coverage tracks: radial bars, orange on the left (the orange haplotype), blue on the
    right; bar length = depth, strongly uneven; gaps at the top and the bottom and where nothing is covered."""
    import math
    n = 40
    prof = _half_profiles(n)
    r0 = 2.0
    for i in range(n):
        tdeg = 360 * (i + 0.5) / n
        side = _side(tdeg)
        if side is None:
            continue
        d = prof[0 if side == 'left' else 1][i]
        if d < 0.04:
            continue                       # no coverage: a gap
        th = math.pi / 2 - math.radians(tdeg)
        r1 = r0 + 0.08 + 0.88 * d
        ax.plot([5 + r0 * math.cos(th), 5 + r1 * math.cos(th)], [3 + r0 * math.sin(th), 3 + r1 * math.sin(th)],
                color=orange if side == 'left' else blue, lw=5.4 * s, solid_capstyle='butt', zorder=0)
    _twins_upright(ax, ink, paper, blue, orange, s, radius=1.72)


def mark_b2u_band(ax, ink=INK, paper=PAPER, blue=BLUE, orange=ORANGE, s=1.0):
    """As B2u-2 with a continuous band per haplotype: thickness = depth, gaps at top / bottom and where uncovered."""
    import math
    from matplotlib.patches import Polygon
    n = 360
    prof = _half_profiles(n)
    r0, thr = 2.05, 0.03
    for side, colr in (('left', orange), ('right', blue)):
        p = prof[0 if side == 'left' else 1]
        runs, cur = [], []
        for i in range(n):
            ok = _side(360 * i / n) == side and p[i] >= thr
            if ok:
                cur.append(i)
            elif cur:
                runs.append(cur)
                cur = []
        if cur:
            runs.append(cur)
        for run in runs:
            outer, inner = [], []
            for i in run:
                th = math.pi / 2 - math.radians(360 * i / n)
                t = 0.06 + 0.85 * p[i]
                outer.append((5 + (r0 + t) * math.cos(th), 3 + (r0 + t) * math.sin(th)))
                inner.append((5 + r0 * math.cos(th), 3 + r0 * math.sin(th)))
            ax.add_patch(Polygon(outer + inner[::-1], closed=True, facecolor=colr, edgecolor='none', zorder=0))
    _twins_upright(ax, ink, paper, blue, orange, s, radius=1.72)


MARKS = [('B2u-2', 'Gemini twins, haplotype coverage tracks', mark_b2u_bars,
          'Fewer, wider bars (40); larger gaps at the top and bottom (56 degrees each) and the twins slightly smaller, '
          'so the heads clear the bars. Orange track = orange haplotype, blue = blue; bar length = depth.'),
         ('B2u-3', 'Gemini twins, haplotype depth bands', mark_b2u_band,
          'Runner-up: the same coverage as continuous bands, same gaps and spacing.'),
         ('B2u-1', 'Gemini twins, thick ring (small-size icon)', mark_b2u_solid,
          'Stand-in for very small sizes (16-24 px), where the coverage bars blur.'),
         ('A2', 'Linked twins, two haplotypes (for reference)', mark_a2,
          'Unchanged from round 3.')]


def draw_on(ax, draw, **kw):
    """Draw a mark with stroke widths proportional to its size (reference: 3.3 inches wide)."""
    fig = ax.figure
    s = ax.get_position().width * fig.get_size_inches()[0] / 3.3
    draw(ax, s=max(s, 0.12), **kw)


def canvas(fig, rect, bg=None):
    ax = fig.add_axes(rect)
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6)
    ax.set_aspect('equal')
    ax.axis('off')
    if bg:
        ax.add_patch(Rectangle((-5, -5), 20, 16, facecolor=bg, edgecolor='none', zorder=0, clip_on=False))
    return ax


def lockup(fig, x, y, w, draw, dark=False, size=1.0):
    """Mark plus wordmark side by side (w = width of the mark as a fraction of the figure width)."""
    fw, fh = fig.get_size_inches()
    h = w * fw / fh * 0.6
    ax = canvas(fig, [x, y, w, h])
    kw = {'ink': '#f2f2f2', 'paper': DARK, 'blue': BLUE_D, 'orange': ORANGE_D} if dark else {}
    draw_on(ax, draw, **kw)
    col, col2, hi = ('#f2f2f2', '#d4d7dd', BLUE_D) if dark else (INK, '#3a3a3a', BLUE)
    fig.text(x + w * 1.05, y + h * 0.58, 'DIOSCURI', fontproperties=FP_WORD, fontsize=42 * size, color=col,
             va='center')
    plain, high = acronym_layers()
    for txt, fp, c in ((plain, FP_SUB, col2), (high, FP_SUB_B, hi)):
        fig.text(x + w * 1.065, y + h * 0.2, txt, fontproperties=fp, fontsize=11.5 * size, color=c, va='center')


def page_overview(pdf):
    fig = plt.figure(figsize=(16.5, 10.2))
    fig.text(0.04, 0.95, 'Dioscuri - logo drafts', fontsize=20, weight='bold', color=INK, va='top')
    fig.text(0.04, 0.905, 'Round 6: B2u-2 tweaked (fewer, wider bars; more space around the heads); wordmark in JetBrainsMono Nerd Font, acronym letters highlighted.', fontsize=11,
             color=INK2, va='top')
    for i, (code, name, draw, desc) in enumerate(MARKS):
        y = 0.7 - i * 0.215
        ax = canvas(fig, [0.04, y, 0.16, 0.16])
        draw_on(ax, draw)
        fig.text(0.23, y + 0.15, '%s  %s' % (code, name), fontsize=14, weight='bold', color=INK, va='top')
        fig.text(0.23, y + 0.11, textwrap.fill(desc, 70), fontsize=10, color=INK2, va='top', linespacing=1.4)
        lockup(fig, 0.64, y + 0.03, 0.09, draw, size=0.62)
    fig.text(0.04, 0.02, 'Drafts generated by docs/scripts/make_dioscuri_logo.py; vector PDF. Name and acronym provisional '
                         'until the switch to Dioscuri 1.0.0.', fontsize=8, color=INK2)
    pdf.savefig(fig)
    plt.close(fig)


def page_concept(pdf, code, name, draw, desc):
    fig = plt.figure(figsize=(16.5, 10.2))
    fig.text(0.04, 0.95, 'Concept %s - %s' % (code, name), fontsize=20, weight='bold', color=INK, va='top')
    fig.text(0.04, 0.905, desc, fontsize=11, color=INK2, va='top')
    lockup(fig, 0.06, 0.55, 0.22, draw)
    # small sizes (approx. 64 px, 32 px, 16 px at 96 dpi)
    fig.text(0.06, 0.45, 'Small sizes', fontsize=11, weight='bold', color=INK)
    for k, inch in enumerate((0.67, 0.33, 0.17)):
        w = inch / 16.5
        ax = canvas(fig, [0.06 + k * 0.07, 0.36, w, w * 16.5 / 10.2 * 0.6])
        draw_on(ax, draw)
    # dark background
    bg = fig.add_axes([0.42, 0.06, 0.54, 0.36])
    bg.set_xlim(0, 1)
    bg.set_ylim(0, 1)
    bg.axis('off')
    bg.add_patch(Rectangle((0, 0), 1, 1, facecolor=DARK, edgecolor='none'))
    lockup(fig, 0.45, 0.16, 0.14, draw, dark=True, size=0.75)
    # mark only, on light grey
    fig.text(0.06, 0.27, 'Mark only (app icon / favicon)', fontsize=11, weight='bold', color=INK)
    sq = fig.add_axes([0.06, 0.06, 0.12, 0.12 * 16.5 / 10.2])
    sq.set_xlim(0, 1)
    sq.set_ylim(0, 1)
    sq.axis('off')
    sq.add_patch(FancyBboxPatch((0.02, 0.02), 0.96, 0.96, boxstyle='round,pad=0,rounding_size=0.18',
                                facecolor='#f1f2f4', edgecolor='none'))
    ax = canvas(fig, [0.068, 0.1, 0.104, 0.104 * 16.5 / 10.2 * 0.6])
    draw_on(ax, draw)
    pdf.savefig(fig)
    plt.close(fig)


def export_final(out_dir):
    """The chosen logo (B2u-2): lockup and mark only, light and dark, as PDF / SVG / PNG in docs/logo/."""
    os.makedirs(out_dir, exist_ok=True)
    for dark in (False, True):
        fig = plt.figure(figsize=(9.0, 2.6))
        if dark:
            fig.patch.set_facecolor(DARK)
        lockup(fig, 0.02, 0.2, 0.22, mark_b2u_bars, dark=dark, size=1.0)
        name = 'dioscuri_logo' + ('_dark' if dark else '')
        for ext in ('pdf', 'svg', 'png'):
            fig.savefig(os.path.join(out_dir, '%s.%s' % (name, ext)), dpi=200, facecolor=fig.get_facecolor(),
                        bbox_inches='tight', pad_inches=0.12)
        plt.close(fig)
    fig = plt.figure(figsize=(3, 3))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(2, 8)
    ax.set_ylim(0, 6)
    ax.set_aspect('equal')
    ax.axis('off')
    draw_on(ax, mark_b2u_bars)
    for ext in ('pdf', 'svg', 'png'):
        fig.savefig(os.path.join(out_dir, 'dioscuri_mark.%s' % ext), dpi=200, transparent=True)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', default=os.path.join(DOCS, 'logo', 'drafts', 'Dioscuri_logo_drafts.pdf'))
    ap.add_argument('--final', action='store_true', help='also write the chosen logo (B2u-2) to docs/logo/')
    a = ap.parse_args()
    with PdfPages(a.out) as pdf:
        page_overview(pdf)
        for m in MARKS:
            page_concept(pdf, *m)
    print(a.out)
    if a.final:
        export_final(os.path.join(DOCS, 'logo'))
        print(os.path.join(DOCS, 'logo'))


if __name__ == '__main__':
    main()
