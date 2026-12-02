"""Draw the cartoon flowchart of the sample cuts, from the source catalogs (NASA Exoplanet
Archive, 41 literature sources) to the census (2667 companions), stage 1 (1989 systems) and
stage 2, the fit set (686 systems; sample/catalog.py), the one sample of both the real DR4
search and the synthetic run. A side column gives the S/N and period cuts that define
"plausibly recoverable" and how many such companions each stage keeps (189 -> 181); it labels
the sample and is not a cut (blind_search/docs/census_flowchart.png).

The counts are those of the census build of 2026-10-30 (sample/CENSUS.md, "Cut flow";
sample/lit_search/README.md). The census and recoverable counts, and the NEA input, are
checked against sample/census_table.csv, sample/stage1_catalog.csv and
sample/raw/nea_pscomppars_rv.csv, so the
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
    st1=2503, st1_sys=1989, fit=888, fit_sys=686, fit_res=22, rec_in_st1=181, rec_hosts_in_st1=177, rec_in_fit=181, rec_hosts_in_fit=177,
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
    cat = pd.read_csv(os.path.join(ROOT, 'sample', 'stage1_catalog.csv'), dtype={'system_id': str},
                      usecols=['pl_name', 'system_id', 'fit_set', 'resonance_member'])
    fit = cat[cat.fit_set]
    got.update(st1=len(cat), st1_sys=cat.system_id.nunique(), fit=len(fit), fit_sys=fit.system_id.nunique(),
               fit_res=int(fit.resonance_member.sum()), rec_in_fit=int(r.pl_name.isin(fit.pl_name).sum()),
               rec_hosts_in_fit=r[r.pl_name.isin(fit.pl_name)].hostname.nunique(),
               rec_in_st1=int(r.pl_name.isin(cat.pl_name).sum()),
               rec_hosts_in_st1=r[r.pl_name.isin(cat.pl_name)].hostname.nunique())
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
    cx = 5.6                                   # centre line of the funnel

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

    ## One chain of cuts, census -> stage 1 -> stage 2 (the fit set); boxes narrow as
    ## companions are removed (cartoon, not to scale). Each row: title, sub-lines, count.
    rows = ([dict(lab='Merged pool', sub=[], n=c['pool'], nh=c['pool_hosts'])]
            + [dict(lab=lab, sub=[sub] if sub else [], n=n, nh=nh) for lab, sub, n, nh in c['cuts']]
            + [dict(lab='Stage 1: snapshot catalog',
                    sub=['a companion with orbit and mass at ≥ 3σ (a missing error passes),',
                         'with all its census companions; S/N plays no part'],
                    n=c['st1'], nh=c['st1_sys']),
               dict(lab='Stage 2: the fit set',
                    sub=['some companion with forecast S/N ≥ 0.1 (far below the 1.5 threshold);',
                         f'resonances flagged, not dropped ({c["fit_res"]} companions)'],
                    n=c['fit'], nh=c['fit_sys'])])
    rows[4]['sub'] = [f'= the census: {c["census_nea"]:,} archive + {c["census_lit"]} literature; '
                      f'{c["census_bd"]} brown dwarfs']
    rows[4]['lab'] = 'Stellar mass and distance known'
    gap, w0, dw = 0.42, 8.6, 0.3
    prev, y = None, y_pool
    ymid = {}
    for i, r in enumerate(rows):
        hbox = 0.95 + 0.3*max(len(r['sub']) - 1, 0)
        if i == 0:
            y = y_pool + 0.95 - hbox
        w = w0 - dw*i
        key = {4: 'census', 5: 'st1', 6: 'fit'}.get(i)
        strong = key in ('census', 'fit')
        box(ax, cx - w/2, y, w, hbox, '#c9dcf3' if strong else BLUE, lw=3 if strong else 2)
        top = y + hbox - (0.33 if r['sub'] else hbox/2)
        ax.text(cx - w/2 + 0.3, top, r['lab'], fontsize=14, va='center', fontweight='bold')
        for k, t in enumerate(r['sub']):
            ax.text(cx - w/2 + 0.3, top - 0.36 - 0.29*k, t, fontsize=9.8, va='center', color='#444')
        ax.text(cx + w/2 - 0.3, y + hbox - 0.36, f'{r["n"]:,}', fontsize=19, fontweight='bold', ha='right',
                va='center', color=BLUE_E)
        ax.text(cx + w/2 - 0.3, y + hbox - 0.75, f'{r["nh"]:,} ' + ('systems' if i >= 5 else 'hosts'),
                fontsize=10.5, ha='right', va='center', color='#666')
        if prev is not None:
            removed(ax, cx + w0/2 + 0.2, y + hbox + gap/2, prev - r['n'], '')
        if key:
            ymid[key] = (y + hbox/2, cx + w/2)
        if i < len(rows) - 1:
            arrow(ax, cx, y, cx, y - gap)
        prev = r['n']
        y_last = y
        y -= gap + 0.95 + 0.3*max(len(rows[min(i + 1, len(rows) - 1)]['sub']) - 1, 0)

    ## Recoverable column: the S/N and period cuts that define "plausibly recoverable", and how
    ## many such companions each stage keeps (a label on the sample, not a cut)
    xr0, xr1 = 11.05, 14.55
    xc = (xr0 + xr1)/2
    yh = ymid['census'][0] + 1.05
    box(ax, xr0, yh, xr1 - xr0, 2.25, YEL, '#8a5a00', 2.5)
    ax.text(xc, yh + 1.93, 'Plausibly recoverable', fontsize=15, fontweight='bold', ha='center', va='center')
    ax.text(xc, yh + 1.6, '(a label on the sample, not a cut)', fontsize=10.5, style='italic',
            ha='center', va='center', color='#555')
    for k, t in enumerate(['forecast S/N = $\\alpha_\\mathrm{min}/\\sigma_\\mathrm{FOV}$ ≥ 1.5',
                           '   (Lammers & Winn 2025)', 'period ≤ 5.5 yr (DR4 span)', 'host star in Gaia DR3']):
        ax.text(xr0 + 0.2, yh + 1.2 - 0.3*k, t if t.startswith(' ') else '• ' + t, fontsize=11.3, va='center')
    pill = dict(census=(c['rec'], c['rec_hosts']), st1=(c['rec_in_st1'], c['rec_hosts_in_st1']),
                fit=(c['rec_in_fit'], c['rec_hosts_in_fit']))
    prev_y = yh
    for key in ('census', 'st1', 'fit'):
        ym, xe = ymid[key]
        ax.annotate('', (xr0, ym), (xe, ym), arrowprops=dict(arrowstyle='-', lw=1.2, color='#b08a3a', ls=':'))
        box(ax, xr0, ym - 0.38, xr1 - xr0, 0.76, YEL, '#8a5a00', 1.5)
        n, nh = pill[key]
        ax.text(xr0 + 0.25, ym, f'{n}', fontsize=19, fontweight='bold', color='#8a5a00', va='center')
        ax.text(xr0 + 1.05, ym, f'recoverable ({nh} hosts)', fontsize=11.5, va='center')
        arrow(ax, xc, prev_y, xc, ym + 0.38, color='#8a5a00')
        prev_y = ym - 0.38
    d = c['rec'] - c['rec_in_st1']
    ax.text(xc + 0.15, (ymid['census'][0] + ymid['st1'][0])/2, f'−{d}: imprecise orbit or mass',
            fontsize=10, color=RED, va='center')

    ## Uses: both searches run on the fit set
    y_use = y_last - 0.6 - 1.35
    split = y_last - 0.3
    ax.plot([cx, cx], [y_last, split], color='#222', lw=2.2)
    xa, xb, wu = 0.5, 7.75, 6.75
    ax.plot([xa + wu/2, xb + wu/2], [split, split], color='#222', lw=2.2)
    for x0, title, lines in [
            (xa, 'Real DR4 search', [f'blind search of the {c["fit_sys"]} fit-set systems,',
                                     'scored against the published orbits']),
            (xb, 'Synthetic DR4 run (same systems)', [f'{c["fit_sys"]} systems × 5 seeds = {5*c["fit_sys"]:,} datasets;',
                                                      'exact truth: separates search limits from data effects'])]:
        arrow(ax, x0 + wu/2, split, x0 + wu/2, y_use + 1.35)
        box(ax, x0, y_use, wu, 1.35, BLUE)
        ax.text(x0 + wu/2, y_use + 1.0, title, fontsize=13.5, fontweight='bold', ha='center', va='center')
        for k, t in enumerate(lines):
            ax.text(x0 + wu/2, y_use + 0.6 - 0.3*k, t, fontsize=11, ha='center', va='center')
    bottom = y_use - 0.3                      # crop the unused canvas below the last row
    ax.set_ylim(bottom, H)
    fig.set_size_inches(W, H - bottom)
    fig.savefig(out, dpi=130, facecolor='white')
    print(out)


if __name__ == '__main__':
    check()
    test = '--test' in sys.argv[1:]
    draw('/tmp/census_flowchart_test.png' if test else os.path.join(HERE, 'census_flowchart.png'))
