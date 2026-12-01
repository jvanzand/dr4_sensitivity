"""Recovery plot of a set of blind-search runs: census forecast SNR versus period of every
known target companion, one marker per companion, shaded by the fraction of its synthetic
datasets (seeds) in which the search recovered it (period within the match tolerance).

Inputs: the summary.json files of one results folder (validation/benchmark.py runs of the
frozen synthetic datasets, and searches of real DR4 data, whose summary.json has a 'data'
key). Forecast SNR = alpha_min / sigma_FOV from sample/census_table.csv (`snr`: alpha_min
from M sin i, sigma_FOV from gaiamock; one value per companion), matched by `pl_name`.
Only targets are drawn (role 'target'; 'sample' in real-data runs): trend and context
companions are not scored. Period: the injected period (synthetic) or the reference RV
fit's period (real; drawn as a star over the companion's marker).

Usage: python -I validation/recovery_plot.py [RESULTS_DIR] [--test]
  default RESULTS_DIR = validation/results/run_2026-11-30_pairs; writes
  <RESULTS_DIR>/recovery_forecast_snr.png (--test: 6 datasets, ..._test.png).
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'blind_search'))
import figtools  # noqa: E402

SNR_CUT = 1.5          # census "plausibly recoverable" cut (Lammers & Winn 2025), sample/census.py


def load(res_dir, limit=None):
    """One row per target companion per dataset."""
    snr = pd.read_csv(os.path.join(ROOT, 'sample/census_table.csv')).set_index('pl_name')['snr']
    rows = []
    for p in sorted(glob.glob(os.path.join(res_dir, '*', 'summary.json')))[:limit]:
        s = json.load(open(p))
        real = 'data' in s
        for c in s['companions']:
            if c.get('role', 'target') not in ('target', 'sample'):
                continue
            if c['name'] not in snr.index:
                raise KeyError(f"{c['name']} ({s['dataset']}) not in sample/census_table.csv")
            rows.append(dict(dataset=s['dataset'], system=s['system'], name=c['name'], real=real,
                             seed=0 if real else s['seed'], P=c['P_ref'] if real else c['P_true'],
                             snr=float(snr[c['name']]), found=c['found'] is not None))
    return pd.DataFrame(rows)


NICE = {'HD 39091 b': 'pi Men b', 'HD 114762 [CLS 1]': 'HD 114762 b'}
LABEL_DY = {'HD 39091 b': 0.8, 'HD 168443 c': 1.25, 'HD 167677 b': 1.15}      # label y factors where two labels would collide


def short(name):
    """Readable companion name: 'HD 89707 [sahlmann_2011 HD 89707 b]' -> 'HD 89707 b'."""
    if name in NICE:
        return NICE[name]
    if '[' in name:
        inner = name.split('[')[1].rstrip(']').split()
        return name.split('[')[0].strip() + ' ' + inner[-1]
    return name


def plot(t, out, spans, pmin=20.0):
    import matplotlib
    matplotlib.rc_file(os.path.join(ROOT, 'matplotlibrc'))
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(16, 11))
    syn, real = t[~t.real], t[t.real]
    from matplotlib.colors import BoundaryNorm
    comp = syn.groupby('name').agg(P=('P', 'first'), snr=('snr', 'first'), k=('found', 'sum'), n=('found', 'size'))
    nmax = int(comp.n.max())
    lo, hi = min(spans), max(spans)
    ax.axvspan(1e-3, pmin, color='0.88', zorder=0, label=f'not searched (P < {pmin:g} d)')
    ax.axvspan(2*hi, 1e7, color='0.78', zorder=0, label=f'not searched (P > 2 x DR4 span)')
    ax.axvspan(lo, hi, color='C2', alpha=0.25, zorder=0, label=f'DR4 time span ({lo:.0f}-{hi:.0f} d)')
    ax.axhline(SNR_CUT, color='k', ls='--', lw=2,
               label=f'census "plausibly recoverable" cut (SNR = {SNR_CUT:g}; Lammers & Winn 2025)')
    edges = (np.arange(nmax + 2) - 0.5)/nmax                     # one colour per number of seeds recovered
    norm = BoundaryNorm(edges, 256)
    sc = ax.scatter(comp.P, comp.snr, c=comp.k/comp.n, cmap='viridis', norm=norm, s=260, edgecolors='k',
                    linewidths=1.2, zorder=3)
    ax.scatter([], [], c='0.7', s=260, edgecolors='k', linewidths=1.2,
               label=f'synthetic DR4: one companion ({len(comp)}); colour = seeds recovered (colour bar)')
    cb = fig.colorbar(sc, ax=ax, pad=0.02, ticks=np.arange(nmax + 1)/nmax)
    cb.ax.set_yticklabels([f'{i}/{nmax}' for i in range(nmax + 1)])
    cb.set_label(f'fraction of the {nmax} synthetic datasets in which it was recovered')
    if len(real):
        g = real.found.to_numpy()
        ax.plot(real.P[g], real.snr[g], '*', color='C1', mec='k', ms=17, zorder=4,
                label=f'real pre-release DR4: recovered ({g.sum()} of {len(g)})')
        if (~g).any():
            ax.plot(real.P[~g], real.snr[~g], '*', mfc='w', mec='C1', mew=2, ms=17, zorder=4,
                    label='real pre-release DR4: not recovered')
    for name, c in comp.iterrows():                          # label the companions with SNR >= 1
        if c.snr >= 1.0:
            ax.annotate(f"{short(name)} ({int(c.k)}/{int(c.n)})", (c.P*10**0.07, c.snr*LABEL_DY.get(name, 1.0)),
                        fontsize=13, va='center', ha='left', zorder=5)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlim(t.P.min()/2, max(t.P.max(), 2*hi)*4)
    ax.set_xlabel('period (d)')
    ax.set_ylabel(r'census forecast SNR $=\alpha_\mathrm{min}/\sigma_\mathrm{FOV}$')
    ax.set_title(f"Blind DR4 astrometric search (scan-pair jitter prior): recovery of known companions\n"
                 f"{syn.dataset.nunique()} synthetic datasets ({syn.system.nunique()} systems x {nmax} seeds), "
                 f"{real.dataset.nunique()} real pre-release; recovered = period within 25%; "
                 f"(n/{nmax}) = seeds recovered", fontsize=17)
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.1), ncol=2, fontsize=13, markerscale=0.7)   # below the axes: no data there
    figtools.check_legends(fig)
    fig.savefig(out, dpi=150, bbox_inches='tight')
    plt.close(fig)
    return out


def spans_of(t):
    """DR4 time span (d) of each synthetic dataset, from its frozen CSV."""
    out = []
    for ds in t[~t.real].dataset.unique():
        e = pd.read_csv(os.path.join(ROOT, 'validation/benchmarks', f'{ds}.csv'), usecols=['epoch']).epoch
        out.append(float(e.max() - e.min()))
    return out


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    test = '--test' in sys.argv
    res = args[0] if args else os.path.join(ROOT, 'validation/results/run_2026-11-30_pairs')
    t = load(res, limit=6 if test else None)
    out = os.path.join(res, 'recovery_forecast_snr' + ('_test' if test else '') + '.png')
    print('wrote', plot(t, out, spans_of(t)))
    tab = t.groupby(['name', 'real']).agg(snr=('snr', 'first'), found=('found', 'sum'), n=('found', 'size'))
    print(tab[tab.snr >= 1].sort_values('snr', ascending=False).to_string())
