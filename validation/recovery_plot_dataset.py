"""Per-dataset recovery plot of a synthetic blind-search run: period versus the projected
SNR of each target companion in each synthetic dataset, marked recovered or missed.

Projected SNR = alpha_true / sigma_FOV: alpha_true is the star's photocentre semi-major
axis in that dataset (`a_star_true_mas` in summary.json; the true mass at the drawn
inclination), sigma_FOV the census per-transit precision (`sample/census_table.csv`
`sigma_fov_uas`). Unlike `recovery_plot.py` (median forecast SNR over inclinations, one
marker per companion), each seed is its own point. Same target selection: role 'target',
resonance-flagged companions omitted.

Usage: python -I validation/recovery_plot_dataset.py RESULTS_DIR [--pmin 20]
  writes <RESULTS_DIR>/recovery_projected_snr.png
"""
import glob
import json
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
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
    fig.suptitle(f'Census synthetic run: {t.dataset.nunique()} datasets, {t.name.nunique()} target companions; '
                 'recovered = period within 25%', fontsize=14)
    fig.savefig(out, dpi=150, bbox_inches='tight')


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


if __name__ == '__main__':
    main()
