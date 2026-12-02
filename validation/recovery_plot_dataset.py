"""Per-dataset recovery plot of a synthetic blind-search run: period versus the projected
SNR of each target companion in each synthetic dataset, marked recovered or missed.

Projected SNR = alpha_true / sigma_FOV: alpha_true is the star's photocentre semi-major
axis in that dataset (`a_star_true_mas` in summary.json; the true mass at the drawn
inclination), sigma_FOV the census per-transit precision (`sample/census_table.csv`
`sigma_fov_uas`). Unlike `recovery_plot.py` (median forecast SNR over inclinations, one
marker per companion), each seed is its own point. Same target selection: role 'target',
resonance-flagged companions omitted.

A second figure collapses the seeds: one marker per companion at its median forecast S/N
(census.median_snr, the y axis of recovery_plot_dr4.py, so the two are comparable point
for point), coloured by the fraction of its seeds in which it was recovered.

Usage: python -I validation/recovery_plot_dataset.py RESULTS_DIR [--pmin 20]
  writes <RESULTS_DIR>/recovery_projected_snr.png and recovery_fraction_snr.png
"""
import glob
import json
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, ListedColormap

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'sample'))
import census  # noqa: E402
## Right panel (period ranges): black dashed vs grey bold, so its colours are not the left
## panel's recovered (blue) / missed (orange) (Judah, 2026-12-02)
SPAN_IN = ('k', 'o', '--', 1.5)          # colour, marker, line style, width: P <= DR4 span
SPAN_OUT = ('0.55', 's', '-', 3.2)       # P > DR4 span
SNR_CUT = 1.5          # Lammers & Winn (2025) threshold, as in recovery_plot.py
BIN_DEX = 0.25
FOUND = dict(color='#2a6fdb', marker='o')      # recovered: filled blue circle
MISSED = dict(color='#d9480f', marker='x')     # missed: orange cross


def load(res_dir):
    tab = pd.read_csv(os.path.join(ROOT, 'sample/census_table.csv'), usecols=['pl_name', 'sigma_fov_uas'])
    sig = tab.drop_duplicates('pl_name').set_index('pl_name').sigma_fov_uas
    cat = pd.read_csv(os.path.join(ROOT, 'sample/stage1_catalog.csv'), usecols=['pl_name', 'resonance_member'])
    resonant = set(cat.pl_name[cat.resonance_member])
    rows = []
    for p in sorted(glob.glob(os.path.join(res_dir, '*', 'summary.json'))):
        s = json.load(open(p))
        for c in s['companions']:
            if c.get('role', 'target') != 'target' or c['name'] in resonant:
                continue
            rows.append(dict(dataset=s['dataset'], name=c['name'], P=c['P_true'],
                             snr=1e3*c['a_star_true_mas']/sig[c['name']],
                             found=c['found'] is not None, span=s.get('span_d')))
    return pd.DataFrame(rows)


def wilson(k, n, z=1.0):
    p = k/n
    d = 1 + z**2/n
    c = (p + z**2/(2*n))/d
    h = z*np.sqrt(p*(1 - p)/n + z**2/(4*n**2))/d
    return c - h, c + h


def plot(t, out, pmin):
    span = np.nanmedian(t.span)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(17, 7), gridspec_kw=dict(width_ratios=[1.25, 1]))
    ax.axvspan(1e-1, pmin, color='0.9', zorder=0, label=f'not searched (P < {pmin:g} d)')
    ax.axvline(span, color='0.4', ls=':', lw=1.5, label=f'DR4 time span ({span:.0f} d)')
    ax.axhline(SNR_CUT, color='k', ls='--', lw=1.5, label=f'SNR = {SNR_CUT:g} (Lammers & Winn 2025)')
    m = t[~t.found]
    f = t[t.found]
    ax.scatter(f.P, f.snr, s=30, facecolor=FOUND['color'], edgecolor='white', linewidth=0.5,
               alpha=0.8, zorder=3, label=f'recovered ({len(f)})')
    ax.scatter(m.P, m.snr, s=40, color=MISSED['color'], marker='x', linewidth=1.5,
               zorder=4, label=f'missed ({len(m)})')
    ax.set(xscale='log', yscale='log', xlabel='period (d)',
           ylabel=r'projected SNR $=\alpha_\mathrm{true}/\sigma_\mathrm{FOV}$ (this dataset)')
    ax.set_xlim(0.5*t.P.min(), 2*t.P.max())
    ax.legend(loc='upper left', fontsize=10, framealpha=0.95, markerscale=1)
    ax.set_title('Every target companion in every synthetic dataset', fontsize=14)

    s = t[t.P >= pmin]
    lg = np.log10(s.snr)
    edges = np.arange(np.floor(lg.min()/BIN_DEX)*BIN_DEX, lg.max() + BIN_DEX, BIN_DEX)
    i = np.digitize(lg, edges) - 1
    for side, sel, (col, mk, ls, lw), lab in ((0, s.P <= span, SPAN_IN, 'P <= DR4 span'),
                                    (1, s.P > span, SPAN_OUT, 'P > DR4 span')):
        xs, ys, lo, hi, ns = [], [], [], [], []
        for b in np.unique(i[sel]):
            g = s[sel & (i == b)]
            k, n = g.found.sum(), len(g)
            l, h = wilson(k, n)
            xs.append(10**(edges[b] + BIN_DEX/2)); ys.append(k/n); lo.append(max(k/n - l, 0)); hi.append(max(h - k/n, 0)); ns.append(n)
        if xs:
            bx.errorbar(xs, ys, yerr=[lo, hi], color=col, marker=mk, ms=7, ls=ls, lw=lw, capsize=3,
                        label=f'{lab} ({sel.sum()} companion-datasets)')
            if side == 0:
                for x, y, n in zip(xs, ys, ns):
                    bx.annotate(str(n), (x, y), textcoords='offset points', xytext=(0, 8),
                                ha='center', fontsize=8, color='0.3')
    bx.axvline(SNR_CUT, color='k', ls=':', lw=1.2, label=f'S/N = {SNR_CUT:g}')
    bx.set(xscale='log', ylim=(-0.03, 1.05), xlabel=r'projected SNR $=\alpha_\mathrm{true}/\sigma_\mathrm{FOV}$',
           ylabel='fraction recovered')
    bx.set_title(f'Completeness, {pmin:g} d <= P ({BIN_DEX:g}-dex bins; 68% Wilson; n above points)', fontsize=12)
    bx.legend(loc='upper left', fontsize=10, markerscale=0.6)
    fig.suptitle(f'Synthetic run: {t.dataset.nunique()} datasets, {t.name.nunique()} target companions; '
                 'recovered = period within 25%', fontsize=14)
    fig.savefig(out, dpi=150, bbox_inches='tight')


def plot_fraction(t, out, pmin):
    """One marker per companion: x = period, y = median forecast S/N, colour = fraction
    of its seeds recovered (never recovered: orange cross, as 'missed' elsewhere)."""
    tab = pd.read_csv(os.path.join(ROOT, 'sample', 'census_table.csv'))
    med = pd.Series(census.median_snr(tab).to_numpy(), index=tab.pl_name)
    med = med[~med.index.duplicated()]
    g = t.groupby('name').agg(P=('P', 'median'), k=('found', 'sum'), n=('found', 'size'),
                              span=('span', 'median')).reset_index()
    g['snr'] = med.reindex(g.name).to_numpy()
    g['frac'] = g.k/g.n
    span = np.nanmedian(t.span)
    nseed = int(g.n.max())
    # light-to-dark blue, one step per k = 1..nseed (sequential: more recovered = darker)
    blues = ['#a9c7f2', '#7aa8ea', '#4c89e0', '#2a6fdb', '#1d4fa0', '#123266'][-nseed:]
    cmap = ListedColormap(blues)
    norm = BoundaryNorm(np.arange(0.5, nseed + 1), nseed)
    fig, ax = plt.subplots(figsize=(11, 7.5))
    ax.axvspan(1e-1, pmin, color='0.9', zorder=0, label=f'not searched (P < {pmin:g} d)')
    ax.axvline(span, color='0.4', ls=':', lw=1.5, label=f'DR4 time span ({span:.0f} d)')
    ax.axhline(SNR_CUT, color='k', ls='--', lw=1.5, label=f'S/N = {SNR_CUT:g} (Lammers & Winn 2025)')
    z = g[g.k == 0]
    ax.scatter(z.P, z.snr, s=40, color=MISSED['color'], marker='x', linewidth=1.5, zorder=3,
               label=f'recovered in no seed ({len(z)})')
    r = g[g.k > 0].sort_values('k')
    sc = ax.scatter(r.P, r.snr, c=r.k*nseed/r.n, cmap=cmap, norm=norm, s=60, edgecolor='white',
                    linewidth=0.6, zorder=4, label=f'recovered in >= 1 seed ({len(r)})')
    cb = fig.colorbar(sc, ax=ax, pad=0.02, ticks=range(1, nseed + 1))
    cb.ax.set_yticklabels([f'{k}/{nseed}' for k in range(1, nseed + 1)])
    cb.set_label('seeds in which recovered')
    ax.set(xscale='log', yscale='log', xlabel='period (d)',
           ylabel=r'median forecast S/N $=\alpha/\sigma_\mathrm{FOV}$ at $M=(2/\sqrt{3})\,M\sin i$')
    ax.set_xlim(0.5*g.P.min(), 2*g.P.max())
    leg = ax.legend(loc='upper left', fontsize=10, framealpha=0.95)
    leg.legend_handles[-1].set_color(blues[-2])
    ax.set_title(f'Synthetic run: {len(g)} target companions, {nseed} seeds each '
                 '(recovered = period within 25%)', fontsize=14)
    fig.savefig(out, dpi=150, bbox_inches='tight')
    return g


def main():
    args = sys.argv[1:]
    pmin = 20.0
    if '--pmin' in args:
        j = args.index('--pmin'); pmin = float(args[j + 1]); del args[j:j + 2]
    res = args[0]
    t = load(res)
    out = os.path.join(res, 'recovery_projected_snr.png')
    plot(t, out, pmin)
    s = t[t.P >= pmin]
    for lo, hi in ((0, 1), (1, 1.5), (1.5, 3), (3, 10), (10, np.inf)):
        g = s[(s.snr >= lo) & (s.snr < hi)]
        if len(g):
            print(f'SNR {lo:>4}-{hi:<4}: {g.found.mean():5.1%} of {len(g)}')
    print(out)
    out2 = os.path.join(res, 'recovery_fraction_snr.png')
    g = plot_fraction(t, out2, pmin)
    print('companions by seeds recovered (P >= pmin):', g[g.P >= pmin].k.value_counts().sort_index().to_dict())
    print(out2)


if __name__ == '__main__':
    main()
