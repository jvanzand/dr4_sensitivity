"""Real vs synthetic recovery of the same systems: fraction of known companions recovered
versus median forecast S/N (census.median_snr, the y axis of recovery_plot.py), from a
real DR4 run (validation/dr4_search.py) and its synthetic twin (synthetic/benchmark.py
--set fitset: the same systems, 5 seeds, truths from the census orbits).

Both use the median forecast S/N of each companion, so the x axes agree; the synthetic
run's per-dataset S/N at the drawn inclination is in recovery_plot_dataset.py. Scored:
real role 'sample', synthetic role 'target', minus resonance-flagged companions, with
P >= pmin. Panels: P <= DR4 span and P > DR4 span. The difference between the curves
is what real data do beyond the search's own limits (calibration, noise, imperfect
published orbits).

Usage: python -I validation/compare_real_synthetic.py REAL_DIR SYNTH_DIR [--pmin 20] [--out PNG]
  default output <SYNTH_DIR>/real_vs_synthetic.png
"""
import glob
import json
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'sample'))
import census  # noqa: E402

SNR_CUT = 1.5
EDGES = np.arange(-1.5, 3.01, 0.25)        # log10 S/N bin edges
REAL = ('k', 'o', '-', 2.2)                # colour, marker, line style, width
SYNTH = ('0.55', 's', '--', 2.2)


def load(res_dir, real):
    tab = pd.read_csv(os.path.join(ROOT, 'sample', 'census_table.csv'))
    snr = pd.Series(census.median_snr(tab).to_numpy(), index=tab.pl_name)
    cat = pd.read_csv(os.path.join(ROOT, 'sample', 'stage1_catalog.csv'), usecols=['pl_name', 'resonance_member'])
    resonant = set(cat.pl_name[cat.resonance_member])
    rows = []
    for p in glob.glob(os.path.join(res_dir, '*', 'summary.json')):
        s = json.load(open(p))
        for c in s['companions']:
            if c.get('role') != ('sample' if real else 'target') or c['name'] in resonant:
                continue
            rows.append(dict(system=s['system'], name=c['name'], P=c['P_ref'] if real else c['P_true'],
                             snr=float(snr[c['name']]), found=c['found'] is not None, span=s['span_d']))
    return pd.DataFrame(rows)


def curve(d):
    i = np.digitize(np.log10(d.snr), EDGES) - 1
    out = []
    for b in np.unique(i):
        g = d[i == b]
        k, n = int(g.found.sum()), len(g)
        z = 1.0
        p = k/n
        den = 1 + z**2/n
        c = (p + z**2/(2*n))/den
        h = z*np.sqrt(p*(1 - p)/n + z**2/(4*n**2))/den
        out.append((10**(EDGES[b] + 0.125), p, max(p - (c - h), 0), max(c + h - p, 0), n))
    return np.array(out)


def main():
    args = sys.argv[1:]
    pmin, out = 20.0, None
    if '--pmin' in args:
        j = args.index('--pmin'); pmin = float(args[j + 1]); del args[j:j + 2]
    if '--out' in args:
        j = args.index('--out'); out = args[j + 1]; del args[j:j + 2]
    real_dir, syn_dir = args[:2]
    r, s = load(real_dir, True), load(syn_dir, False)
    span = float(np.median(r.span))
    out = out or os.path.join(syn_dir, 'real_vs_synthetic.png')
    fig, axes = plt.subplots(1, 2, figsize=(16, 6.5), sharey=True)
    for ax, (lab, sel) in zip(axes, [(f'P <= DR4 span ({span:.0f} d)', lambda d: (d.P >= pmin) & (d.P <= span)),
                                     (f'P > DR4 span', lambda d: d.P > span)]):
        for d, (col, mk, ls, lw), name in ((r, REAL, 'real DR4'), (s, SYNTH, 'synthetic, same systems')):
            g = d[sel(d)]
            if g.empty:
                continue
            c = curve(g)
            unit = 'companions' if name == 'real DR4' else 'companion-datasets'
            ax.errorbar(c[:, 0], c[:, 1], yerr=c[:, 2:4].T, color=col, marker=mk, ls=ls, lw=lw, ms=7, capsize=3,
                        label=f'{name}\n({len(g)} {unit}, {g.found.mean():.0%} recovered)')
        ax.axvline(SNR_CUT, color='k', ls=':', lw=1.2, label=f'S/N = {SNR_CUT:g}')
        ax.set(xscale='log', ylim=(-0.03, 1.05))
        ax.set_title(lab, fontsize=13)
        ax.legend(loc='upper left', bbox_to_anchor=(0.0, 0.93), fontsize=10, markerscale=0.6)
    axes[0].set_ylabel('fraction recovered')
    fig.supxlabel(r'median forecast S/N $=\alpha/\sigma_\mathrm{FOV}$ at $M=(2/\sqrt{3})\,M\sin i$', fontsize=14)
    fig.suptitle(f'Real vs synthetic DR4 recovery of the same {r.system.nunique()} systems '
                 f'(0.25-dex bins; 68% Wilson intervals; P >= {pmin:g} d; recovered = period within 25%)', fontsize=13)
    fig.savefig(out, dpi=150, bbox_inches='tight')
    for lo, hi in ((0, 1), (1, 1.5), (1.5, 3), (3, 10), (10, np.inf)):
        line = f'S/N {lo:>4}-{hi:<4}'
        for d, nm in ((r, 'real'), (s, 'synthetic')):
            g = d[(d.P >= pmin) & (d.P <= span) & (d.snr >= lo) & (d.snr < hi)]
            line += f'  {nm} {g.found.mean():5.1%} of {len(g):4d}' if len(g) else f'  {nm}    -'
        print(line)
    print(out)


if __name__ == '__main__':
    main()
