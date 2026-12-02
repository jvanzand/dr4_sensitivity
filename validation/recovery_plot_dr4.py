"""Recovery plot of a real DR4 blind-search run (validation/dr4_search.py): every scored
known companion, period versus median forecast S/N, marked recovered or missed, and the
fraction recovered per S/N bin. The real-data counterpart of recovery_plot_dataset.py
(synthetic: one point per seed at the drawn inclination); here each companion is one
point, and since its inclination is unknown the S/N is the median forecast over isotropic
inclinations (census.median_snr, as in recovery_plot.py).

Scored: role 'sample' (stage-1 catalog companions of the searched systems). Resonance-
flagged companions ('resonant') are drawn grey and not scored; companions that failed a
census cut ('context') are not drawn. Recovered = a detection with period within the
match tolerance (dr4_search.match). Detections matching no known companion are counted
in the title.

Usage: python -I validation/recovery_plot_dr4.py RESULTS_DIR [--pmin 20]
  writes <RESULTS_DIR>/recovery_dr4_snr.png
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
SNR_CUT = 1.5           # Lammers & Winn (2025) threshold, as in recovery_plot.py
BIN_DEX = 0.25
BLUE, ORANGE, GREY = '#2a6fdb', '#d9480f', '#8a8a8a'


def load(res_dir):
    rows, sys_rows = [], []
    for p in sorted(glob.glob(os.path.join(res_dir, '*', 'summary.json'))):
        s = json.load(open(p))
        sys_rows.append(dict(system=s['system'], n_found=len(s['found']), n_spurious=len(s['spurious']),
                             span=s['span_d']))
        for c in s['companions']:
            if c['role'] not in ('sample', 'resonant'):
                continue
            rows.append(dict(system=s['system'], name=c['name'], role=c['role'], P=c['P_ref'],
                             snr=c['snr_med'], found=c['found'] is not None, span=s['span_d']))
    return pd.DataFrame(rows), pd.DataFrame(sys_rows)


def wilson(k, n, z=1.0):
    p = k/n
    d = 1 + z**2/n
    c = (p + z**2/(2*n))/d
    h = z*np.sqrt(p*(1 - p)/n + z**2/(4*n**2))/d
    return c - h, c + h


def plot(t, sy, out, pmin):
    span = float(np.median(sy.span))
    sc = t[t.role == 'sample']
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(17, 7), gridspec_kw=dict(width_ratios=[1.25, 1]))
    ax.axvspan(1e-2, pmin, color='0.9', zorder=0, label=f'not searched (P < {pmin:g} d)')
    ax.axvline(span, color='0.4', ls=':', lw=1.5, label=f'DR4 time span ({span:.0f} d)')
    ax.axhline(SNR_CUT, color='k', ls='--', lw=1.5, label=f'S/N = {SNR_CUT:g} (Lammers & Winn 2025)')
    f, m, r = sc[sc.found], sc[~sc.found], t[t.role == 'resonant']
    ax.scatter(m.P, m.snr, s=40, color=ORANGE, marker='x', linewidth=1.5, zorder=3, label=f'missed ({len(m)})')
    ax.scatter(f.P, f.snr, s=55, facecolor=BLUE, edgecolor='white', linewidth=0.6, zorder=4,
               label=f'recovered ({len(f)})')
    if len(r):
        ax.scatter(r.P, r.snr, s=45, facecolor='none', edgecolor=GREY, linewidth=1.2, zorder=2,
                   label=f'resonance-flagged, not scored ({len(r)}; {int(r.found.sum())} matched)')
    for c in f[f.snr < 1].itertuples():          # recoveries below S/N 1 are worth a name
        ax.annotate(c.system, (c.P, c.snr), textcoords='offset points', xytext=(5, -10), fontsize=8, color=BLUE)
    ax.set(xscale='log', yscale='log', xlabel='published period (d)',
           ylabel=r'median forecast S/N $=\alpha/\sigma_\mathrm{FOV}$ at $M=(2/\sqrt{3})\,M\sin i$')
    ax.set_xlim(0.5*t.P.min(), 2*t.P.max())
    ax.legend(loc='upper left', fontsize=10, framealpha=0.95)
    ax.set_title('Known companions of the searched systems', fontsize=14)

    s = sc[sc.P >= pmin]
    lg = np.log10(s.snr)
    edges = np.arange(np.floor(lg.min()/BIN_DEX)*BIN_DEX, lg.max() + BIN_DEX, BIN_DEX)
    i = np.digitize(lg, edges) - 1
    for sel, (col, mk, ls, lw), lab in ((s.P <= span, SPAN_IN, 'P <= DR4 span'), (s.P > span, SPAN_OUT, 'P > DR4 span')):
        xs, ys, lo, hi, ns = [], [], [], [], []
        for b in np.unique(i[sel]):
            g = s[sel & (i == b)]
            k, n = int(g.found.sum()), len(g)
            l, h = wilson(k, n)
            xs.append(10**(edges[b] + BIN_DEX/2)); ys.append(k/n)
            lo.append(max(k/n - l, 0)); hi.append(max(h - k/n, 0)); ns.append(n)
        if xs:
            bx.errorbar(xs, ys, yerr=[lo, hi], color=col, marker=mk, ms=7, ls=ls, lw=lw, capsize=3,
                        label=f'{lab} ({int(sel.sum())} companions)')
            for x, y, n in zip(xs, ys, ns):
                bx.annotate(str(n), (x, y), textcoords='offset points', xytext=(0, 8), ha='center',
                            fontsize=8, color=col)
    bx.axvline(SNR_CUT, color='k', ls=':', lw=1.2, label=f'S/N = {SNR_CUT:g}')
    bx.set(xscale='log', ylim=(-0.03, 1.08), xlabel='median forecast S/N', ylabel='fraction recovered')
    bx.set_title(f'Completeness, P >= {pmin:g} d ({BIN_DEX:g}-dex bins; 68% Wilson; n above points)', fontsize=12)
    bx.legend(loc='upper left', fontsize=10, markerscale=0.6)
    n_sp = int(sy.n_spurious.sum())
    fig.suptitle(f'Real Gaia DR4 blind search: {len(sy)} systems, {len(sc)} scored companions; '
                 f'recovered = period within 25%; {n_sp} detections match no known companion '
                 f'({int((sy.n_spurious > 0).sum())} systems)', fontsize=13.5)
    fig.savefig(out, dpi=150, bbox_inches='tight')


def main():
    args = sys.argv[1:]
    pmin = 20.0
    if '--pmin' in args:
        j = args.index('--pmin'); pmin = float(args[j + 1]); del args[j:j + 2]
    res = args[0]
    t, sy = load(res)
    out = os.path.join(res, 'recovery_dr4_snr.png')
    plot(t, sy, out, pmin)
    s = t[(t.role == 'sample') & (t.P >= pmin)]
    for lo, hi in ((0, 0.5), (0.5, 1), (1, 1.5), (1.5, 3), (3, 10), (10, np.inf)):
        g = s[(s.snr >= lo) & (s.snr < hi)]
        if len(g):
            print(f'S/N {lo:>4}-{hi:<4}: {g.found.mean():5.1%} of {len(g)}')
    print(out)


if __name__ == '__main__':
    main()
