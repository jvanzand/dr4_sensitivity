"""Draw the cartoon flowchart of the sample cuts, from the source catalogs (NASA Exoplanet
Archive, 41 literature sources) to the census (2667 companions) and the plausibly
recoverable subsample (189 companions, 185 hosts) searched in the synthetic census run
(blind_search/docs/census_flowchart.png).

The counts are those of the census build of 2026-10-30 (sample/CENSUS.md, "Cut flow";
sample/lit_search/README.md). The census and recoverable counts, and the NEA input, are
checked against sample/census_table.csv and sample/raw/nea_pscomppars_rv.csv, so the
script stops if the census is rebuilt with different numbers; update COUNTS then.

Usage: python -I blind_search/docs/make_census_flowchart.py [--test]
(--test writes /tmp/census_flowchart_test.png)
"""

import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))   # repository root

BLUE, BLUE_E = '#dbe8f7', '#2b5a94'     # steps (as in pipeline_cartoon.png)
YEL = '#fbefcf'                        # the recoverable flag
GREY, GREY_E = '#eeeeee', '#9a9a9a'     # side notes
RED = '#b02a37'                        # removed counts
NEA_C, LIT_C = '#8fb8ea', '#f2a983'     # source colours (as in lit_sources.png)

COUNTS = dict(
    nea=2531, nea_hosts=1930,
    lit_rows=1484, lit_sources=41, feng=114, lit_after_feng=1370, lit_dedup=1295,
    lit_in_nea=745, lit_after_nea=550, lit_set_aside=136, lit_new=414,
    pool=2945, pool_hosts=2325,
    cuts=[('Has a usable published fit that uses RVs',
           'RV-only, RV+astrometry or transit+RV; not Feng+2022 or Gaia-only orbits', 2874, 2280),
          ('Mass ≤ 80 M$_\\mathrm{J}$',
           'M sin i, or the true mass where only that is given (hydrogen-burning limit)', 2826, 2235),
          ('Semi-major axis ≤ 5 AU', '', 2702, 2168),
          ('Stellar mass and distance known', '', 2667, 2136)],
    census=2667, census_hosts=2136, census_nea=2373, census_lit=294, census_bd=338,
    rec=189, rec_hosts=185, rec_nea=95, rec_lit=94, rec_bd=105,
)


def check():
    """Stop if the census on disk no longer matches COUNTS."""
    c = COUNTS
    t = pd.read_csv(os.path.join(ROOT, 'sample', 'census_table.csv'))
    nea = pd.read_csv(os.path.join(ROOT, 'sample', 'raw', 'nea_pscomppars_rv.csv'), usecols=['hostname'])
    r = t[t.recoverable]
    got = dict(nea=len(nea), nea_hosts=nea.hostname.nunique(), census=len(t),
               census_hosts=t.hostname.nunique(), census_nea=int((t.catalog == 'NEA').sum()),
               census_bd=int(((t.mass_mj >= 13) & (t.mass_mj <= 80)).sum()), rec=len(r),
               rec_hosts=r.hostname.nunique(), rec_nea=int((r.catalog == 'NEA').sum()))
    bad = {k: (c[k], v) for k, v in got.items() if c[k] != v}
    if bad:
        sys.exit(f'census changed (expected, found): {bad}; update COUNTS')


def box(ax, x, y, w, h, face, edge=BLUE_E, lw=2.0):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.02,rounding_size=0.15',
                                fc=face, ec=edge, lw=lw))


def arrow(ax, x0, y0, x1, y1, color='#222222'):
    ax.annotate('', (x1, y1), (x0, y0), arrowprops=dict(arrowstyle='-|>', lw=2.2, color=color,
                                                        mutation_scale=22, shrinkA=0, shrinkB=0))


def removed(ax, x, y, n, why):
    ax.text(x, y, f'−{n:,}', color=RED, fontsize=15, fontweight='bold', va='center', ha='left')
    if why:
        ax.text(x + 0.95, y, why, color='#444444', fontsize=11.5, va='center', ha='left')


def draw(out):
    c = COUNTS
    W, H = 15.0, 21.0
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis('off')
    fig.patch.set_facecolor('white')
    cx = 6.2                                   # centre line of the funnel

    ax.text(W/2, 20.45, 'From RV catalogs to the Gaia DR4 target sample', ha='center',
            fontsize=24, fontweight='bold')
    ax.text(W/2, 19.95, 'Companion counts after each step (host stars in grey); '
            'build of 2026-10-30 (sample/CENSUS.md)', ha='center', fontsize=13, style='italic',
            color='#444444')

    ## Sources
    y = 17.35
    box(ax, 0.5, y, 5.0, 2.05, BLUE, NEA_C, 3)
    ax.text(0.8, y + 1.7, 'NASA Exoplanet Archive', fontsize=16, fontweight='bold', va='center')
    ax.text(0.8, y + 1.15, 'every planet with RV data (rv_flag = 1);', fontsize=12, va='center')
    ax.text(0.8, y + 0.8, 'the archive stops at 30 M$_\\mathrm{J}$', fontsize=12, va='center')
    ax.text(0.8, y + 0.3, f'{c["nea"]:,}', fontsize=22, fontweight='bold', va='center', color=BLUE_E)
    ax.text(1.95, y + 0.3, f'companions   ({c["nea_hosts"]:,} hosts)', fontsize=12.5, va='center')

    lx, lw_ = 6.6, 7.9
    box(ax, lx, 14.2, lw_, 5.2, '#fdf0e8', LIT_C, 3)
    ax.text(lx + 0.3, 19.05, 'Literature: RV surveys, catalogs, compilations', fontsize=16,
            fontweight='bold', va='center')
    ax.text(lx + 0.3, 18.55, f'{c["lit_sources"]} sources (CORALIE, SOPHIE, CLS, APOGEE, MARVELS, '
            'SB9, exoplanet.eu, …);', fontsize=11.5, va='center')
    ax.text(lx + 0.3, 18.22, 'adds brown dwarfs above the archive\'s 30 M$_\\mathrm{J}$ limit',
            fontsize=11.5, va='center')
    steps = [(c['lit_rows'], 'transcribed orbits', None, ''),
             (c['lit_after_feng'], 'after dropping Feng+2022', c['feng'], 'fits considered suspect'),
             (c['lit_dedup'], 'after de-duplication', c['lit_after_feng'] - c['lit_dedup'],
              'repeats; white-dwarf etc. hosts'),
             (c['lit_after_nea'], 'not already in the archive', c['lit_in_nea'], 'same star, P within 10%'),
             (c['lit_new'], 'new companions', c['lit_set_aside'], 'unvetted planets < 13 M$_\\mathrm{J}$ set aside')]
    yy = 17.55
    for i, (n, lab, rm, why) in enumerate(steps):
        bold = i == len(steps) - 1
        ax.text(lx + 1.55, yy, f'{n:,}', fontsize=17 if bold else 14, fontweight='bold', ha='right',
                va='center', color='#8a3b12' if bold else '#222222')
        ax.text(lx + 1.75, yy, lab, fontsize=12.5, va='center', fontweight='bold' if bold else 'normal')
        if rm:
            ax.text(lx + 4.75, yy + 0.33, f'−{rm:,}', color=RED, fontsize=11.5, fontweight='bold',
                    va='center')
            ax.text(lx + 5.45, yy + 0.33, why, color='#555555', fontsize=9.5, va='center')
        if i < len(steps) - 1:
            ax.annotate('', (lx + 1.15, yy - 0.5), (lx + 1.15, yy - 0.17),
                        arrowprops=dict(arrowstyle='-|>', lw=1.4, color='#8a3b12'))
        yy -= 0.68

    ## Merge
    y_pool = 12.55
    arrow(ax, 3.0, y, 3.0, 13.9); ax.plot([3.0, cx - 0.4], [13.9, 13.9], color='#222', lw=2.2)
    arrow(ax, lx + 1.15, 14.2, lx + 1.15, 13.9); ax.plot([lx + 1.15, cx + 0.4], [13.9, 13.9], color='#222', lw=2.2)
    ax.plot([cx - 0.4, cx + 0.4], [13.9, 13.9], color='#222', lw=2.2)
    arrow(ax, cx, 13.9, cx, y_pool + 0.95)
    ax.text(cx - 3.0, 13.6, f'{c["nea"]:,} + {c["lit_new"]:,}', fontsize=12.5, ha='center', color='#444')

    ## Funnel of cuts: boxes narrow as companions are removed (cartoon, not to scale)
    rows = [('Merged pool', '', c['pool'], c['pool_hosts'])] + c['cuts']
    hbox, gap = 0.95, 0.42
    w0 = 8.4
    prev = None
    y = y_pool
    for i, (lab, sub, n, nh) in enumerate(rows):
        w = w0 - 0.45*i
        last = i == len(rows) - 1
        box(ax, cx - w/2, y, w, hbox, '#c9dcf3' if last else BLUE, lw=3 if last else 2)
        ax.text(cx - w/2 + 0.3, y + hbox/2 + (0.14 if sub else 0), lab, fontsize=14, va='center',
                fontweight='bold')
        if sub:
            ax.text(cx - w/2 + 0.3, y + hbox/2 - 0.24, sub, fontsize=9.8, va='center', color='#444')
        ax.text(cx + w/2 - 0.3, y + hbox/2 + 0.12, f'{n:,}', fontsize=19, fontweight='bold', ha='right',
                va='center', color=BLUE_E)
        ax.text(cx + w/2 - 0.3, y + hbox/2 - 0.27, f'{nh:,} hosts', fontsize=10.5, ha='right',
                va='center', color='#666')
        if prev is not None:
            removed(ax, cx + w0/2 + 0.25, y + hbox + gap/2, prev - n, '')
        if not last:
            arrow(ax, cx, y, cx, y - gap)
        prev = n
        y -= hbox + gap
    y_census = y + hbox + gap

    ## Census summary (side note)
    box(ax, 11.1, y_census - 0.1, 3.4, 2.35, GREY, GREY_E, 1.5)
    ax.text(12.8, y_census + 1.9, 'The census', fontsize=15, fontweight='bold', ha='center')
    for k, s in enumerate([f'{c["census_nea"]:,} archive + {c["census_lit"]} literature',
                           f'{c["census_bd"]} brown dwarfs (13–80 M$_\\mathrm{{J}}$)',
                           'upper limits only: no cut',
                           'on brightness or small signal']):
        ax.text(11.3, y_census + 1.4 - 0.36*k, s, fontsize=11.5, va='center')
    ax.annotate('', (11.1, y_census + 0.5), (cx + (w0 - 0.45*(len(rows) - 1))/2, y_census + 0.5),
                arrowprops=dict(arrowstyle='-', lw=1.2, color=GREY_E, ls='--'))

    ## Recoverable flag
    y_rec = y_census - 3.05
    arrow(ax, cx, y_census, cx, y_rec + 2.2)
    wr = 8.4
    box(ax, cx - wr/2, y_rec, wr, 2.2, YEL, BLUE_E, 3)
    ax.text(cx - wr/2 + 0.3, y_rec + 1.85, 'Flag: plausibly recoverable by DR4', fontsize=15,
            fontweight='bold', va='center')
    for k, s in enumerate(['forecast S/N = $\\alpha_\\mathrm{min}/\\sigma_\\mathrm{FOV}$ ≥ 1.5 '
                           '(Lammers & Winn 2025)',
                           'period ≤ 5.5 yr (the DR4 time span)',
                           'host star in Gaia DR3']):
        ax.text(cx - wr/2 + 0.45, y_rec + 1.38 - 0.4*k, '• ' + s, fontsize=12.5, va='center')
    ax.text(cx + wr/2 - 0.3, y_rec + 0.62, f'{c["rec"]}', fontsize=26, fontweight='bold', ha='right',
            va='center', color='#8a5a00')
    ax.text(cx + wr/2 - 0.3, y_rec + 0.2, f'{c["rec_hosts"]} hosts', fontsize=12, ha='right',
            va='center', color='#666')
    removed(ax, cx + w0/2 + 0.25, y_census - 0.42, c['census'] - c['rec'], 'not flagged (kept in the census)')

    box(ax, 11.1, y_rec - 0.05, 3.4, 2.3, GREY, GREY_E, 1.5)
    ax.text(12.8, y_rec + 1.85, 'The 189', fontsize=15, fontweight='bold', ha='center')
    for k, s in enumerate([f'{c["rec_nea"]} archive + {c["rec_lit"]} literature',
                           f'{c["rec_bd"]} brown dwarfs',
                           'median distance 49 pc',
                           '30 strong signals missed:',
                           '   hosts brighter than G = 6']):
        ax.text(11.3, y_rec + 1.42 - 0.33*k, s, fontsize=11.5, va='center')

    ## Uses
    y_use = y_rec - 2.0
    arrow(ax, cx, y_rec, cx, y_use + 1.25)
    for k, (title, line1, line2) in enumerate([
            ('Synthetic census run', f'{c["rec_hosts"]} hosts × 5 seeds', '= 925 datasets, blind search'),
            ('Real DR4 search', f'epoch astrometry for the', f'{c["rec_hosts"]} hosts (DataLink)')]):
        x0 = cx - 4.2 + 4.4*k
        box(ax, x0, y_use, 4.0, 1.25, BLUE)
        ax.text(x0 + 2.0, y_use + 0.93, title, fontsize=13.5, fontweight='bold', ha='center', va='center')
        ax.text(x0 + 2.0, y_use + 0.55, line1, fontsize=11.5, ha='center', va='center')
        ax.text(x0 + 2.0, y_use + 0.25, line2, fontsize=11.5, ha='center', va='center')
    ax.plot([cx - 2.2, cx + 2.2], [y_use + 1.45, y_use + 1.45], color='#222', lw=2.2)
    for xx in (cx - 2.2, cx + 2.2):
        arrow(ax, xx, y_use + 1.45, xx, y_use + 1.25)

    ax.text(W/2, y_use - 0.55, 'Box widths narrow for illustration only (not to scale). '
            'Code: blind_search/docs/make_census_flowchart.py', ha='center', fontsize=10.5,
            color='#666', style='italic')
    bottom = y_use - 0.9                      # crop the unused canvas below the last row
    ax.set_ylim(bottom, H)
    fig.set_size_inches(W, H - bottom)
    fig.savefig(out, dpi=130, facecolor='white')
    print(out)


if __name__ == '__main__':
    check()
    test = '--test' in sys.argv[1:]
    draw('/tmp/census_flowchart_test.png' if test else os.path.join(HERE, 'census_flowchart.png'))
