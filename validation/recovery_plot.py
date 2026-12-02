"""Recovery plot of a set of blind-search runs: median forecast SNR versus period of every
known target companion, one marker per companion, shaded by the fraction of its synthetic
datasets (seeds) in which the search recovered it (period within the match tolerance).

Inputs: the summary.json files of one results folder (synthetic/benchmark.py runs of the
frozen synthetic datasets, and searches of real DR4 data, whose summary.json has a 'data'
key). Median forecast SNR = alpha / sigma_FOV at the median true mass over isotropic
inclinations, (2/sqrt 3) M sin i (`census.median_snr`; true masses unchanged; Judah,
2026-12-01), from the sample/census_table.csv row matched by `pl_name`; sigma_FOV from
gaiamock. The same y axis serves synthetic and real DR4 data.
Only targets are drawn (role 'target'; 'sample' in real-data runs): trend and context
companions are not scored, and resonance-flagged companions (period ratio within 1% of
a low-order ratio; sample/catalog.py) are omitted (Judah, 2026-12-01). Period: the injected period (synthetic) or the reference RV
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
sys.path.insert(0, os.path.join(ROOT, 'sample'))
import census    # noqa: E402
import figtools  # noqa: E402

SNR_CUT = 1.5          # Lammers & Winn (2025) detection threshold (census cut, applied there to the M sin i SNR)


def load(res_dir, limit=None):
    """One row per target companion per dataset; resonance-flagged companions
    (sample/catalog.py `resonance_member`) are omitted (Judah, 2026-12-01)."""
    tab = pd.read_csv(os.path.join(ROOT, 'sample/census_table.csv'))
    snr = pd.Series(census.median_snr(tab).to_numpy(), index=tab.pl_name)
    cat = pd.read_csv(os.path.join(ROOT, 'sample/stage1_catalog.csv'), usecols=['pl_name', 'resonance_member'])
    resonant = set(cat.pl_name[cat.resonance_member])
    rows = []
    for p in sorted(glob.glob(os.path.join(res_dir, '*', 'summary.json')))[:limit]:
        s = json.load(open(p))
        real = 'data' in s
        for c in s['companions']:
            if c.get('role', 'target') not in ('target', 'sample'):
                continue
            if c['name'] in resonant:
                continue
            if c['name'] not in snr.index:
                raise KeyError(f"{c['name']} ({s['dataset']}) not in sample/census_table.csv")
            rows.append(dict(dataset=s['dataset'], system=s['system'], name=c['name'], real=real,
                             seed=0 if real else s['seed'], P=c['P_ref'] if real else c['P_true'],
                             snr=float(snr[c['name']]), found=c['found'] is not None,
                             span=s.get('span_d'), data=s.get('data')))
    return pd.DataFrame(rows)


NICE = {'HD 39091 b': 'pi Men b', 'HD 114762 [CLS 1]': 'HD 114762 b'}
LABEL_DY = {'HD 39091 b': 0.8, 'HD 168443 c': 1.25, 'HD 167677 b': 1.15, '70 Vir b': 0.85, 'HD 160691 b': 0.95, 'HD 147513 b': 0.8}      # label y factors where two labels would collide
LABEL_LEFT = {'HD 168443 b'}   # labels drawn left of the marker


def short(name):
    """Readable companion name: 'HD 89707 [sahlmann_2011 HD 89707 b]' -> 'HD 89707 b'."""
    if name in NICE:
        return NICE[name]
    if '[' in name:
        inner = name.split('[')[1].rstrip(']').split()
        return name.split('[')[0].strip() + ' ' + inner[-1]
    return name


MAX_LABELS = 40        # label companions (SNR >= 1) only when the set has at most this many companions
BIN_DEX = 0.5          # width (dex) of the forecast-SNR bins of the completeness panel; edges at multiples of it


def wilson(k, n, z=1.0):
    """Wilson score interval (z = 1: 68%) of a binomial fraction k/n."""
    p, d = k/n, 1 + z**2/n
    c = (p + z**2/(2*n))/d
    h = z*np.sqrt(p*(1 - p)/n + z**2/(4*n**2))/d
    return c - h, c + h


def completeness(ax, comp, pmin, kind='synthetic'):
    """Fraction of datasets recovered per forecast-SNR bin, one curve per period range;
    each companion's own fraction drawn faintly behind."""
    groups = [('P <= DR4 span', (comp.P >= pmin) & (comp.P <= comp.span), 'C0', 'o'),
              ('DR4 span < P <= 2 x DR4 span', (comp.P > comp.span) & (comp.P <= 2*comp.span), 'C3', 's')]
    lg = np.log10(comp.snr)
    edges = 10**np.arange(np.floor(lg.min()/BIN_DEX)*BIN_DEX, lg.max() + BIN_DEX + 1e-9, BIN_DEX)
    for lab, m, col, mk in groups:
        c = comp[m]
        if not len(c):
            continue
        ax.scatter(c.snr, c.k/c.n, color=col, marker=mk, s=60, alpha=0.25, zorder=2,
                   label=f'one companion, {lab} ({len(c)})')
        i = np.digitize(c.snr, edges) - 1
        rows = []
        for b in np.unique(i):
            k, n = c.k[i == b].sum(), c.n[i == b].sum()
            lo, hi = wilson(k, n)
            rows.append((np.sqrt(edges[b]*edges[b + 1]), k/n, max(k/n - lo, 0), max(hi - k/n, 0), b))   # clip rounding at 0 and n
        if rows:
            x, f, el, eh, b = map(np.array, zip(*rows))
            ax.errorbar(x, f, yerr=[el, eh], xerr=[x - edges[b], edges[b + 1] - x], fmt=mk, color=col,
                        ms=13, mec='k', lw=2.5, capsize=5, zorder=4,
                        label=f'all datasets in a half-dex SNR bin, {lab}\n(error bars: bin width; 68% Wilson interval)')
    ax.axvline(SNR_CUT, color='k', ls='--', lw=2, label=f'SNR = {SNR_CUT:g} (Lammers & Winn 2025 threshold)')
    ax.set_xscale('log')
    ax.set_ylim(-0.05, 1.05)
    ax.set_xlabel(r'median forecast SNR $=\alpha/\sigma_\mathrm{FOV}$ at $M = (2/\sqrt{3})\,M\sin i$')
    ax.set_ylabel(f'fraction of {kind} datasets recovered')
    ax.set_title(f'Completeness vs median forecast SNR (targets with {pmin:g} d <= P <= 2 x DR4 span)', fontsize=17)


def plot(t, out, spans, pmin=20.0):
    import matplotlib
    matplotlib.rc_file(os.path.join(ROOT, 'matplotlibrc'))
    import matplotlib.pyplot as plt
    fig, (ax, axc) = plt.subplots(1, 2, figsize=(30, 11), gridspec_kw=dict(width_ratios=[1.25, 1]))
    syn, real = t[~t.real], t[t.real]
    from matplotlib.colors import BoundaryNorm
    real_only = not len(syn)                 # real DR4 searches only (Day 1): each companion has one dataset
    kind = 'real DR4' if real_only else 'synthetic'
    if real_only:
        syn, real = real, real.iloc[:0]
    syn = syn.assign(span=syn.dataset.map(spans))
    comp = syn.groupby('name').agg(P=('P', 'first'), snr=('snr', 'first'), k=('found', 'sum'), n=('found', 'size'),
                                   span=('span', 'median'))
    nmax = int(comp.n.max())
    lo, hi = min(spans.values()), max(spans.values())
    ax.axvspan(1e-3, pmin, color='0.88', zorder=0, label=f'not searched (P < {pmin:g} d)')
    ax.axvspan(2*hi, 1e7, color='0.78', zorder=0, label=f'not searched (P > 2 x DR4 span)')
    ax.axvspan(lo, hi, color='C2', alpha=0.25, zorder=0, label=f'DR4 time span ({lo:.0f}-{hi:.0f} d)')
    ax.axhline(SNR_CUT, color='k', ls='--', lw=2,
               label=f'SNR = {SNR_CUT:g} (Lammers & Winn 2025 threshold; the census cut uses the M sin i SNR)')
    edges = (np.arange(nmax + 2) - 0.5)/nmax                     # one colour per number of seeds recovered
    norm = BoundaryNorm(edges, 256)
    sc = ax.scatter(comp.P, comp.snr, c=comp.k/comp.n, cmap='viridis', norm=norm, s=260, edgecolors='k',
                    linewidths=1.2, zorder=3)
    ax.scatter([], [], c='0.7', s=260, edgecolors='k', linewidths=1.2,
               label=f'{kind}: one companion ({len(comp)}); colour = fraction recovered (colour bar)')
    cb = fig.colorbar(sc, ax=ax, pad=0.02, ticks=np.arange(nmax + 1)/nmax)
    cb.ax.set_yticklabels([f'{i}/{nmax}' for i in range(nmax + 1)])
    cb.set_label(f'fraction of the {nmax} {kind} datasets in which it was recovered')
    if len(real):
        g = real.found.to_numpy()
        ax.plot(real.P[g], real.snr[g], '*', color='C1', mec='k', ms=17, zorder=4,
                label=f'real pre-release DR4: recovered ({g.sum()} of {len(g)})')
        if (~g).any():
            ax.plot(real.P[~g], real.snr[~g], '*', mfc='w', mec='C1', mew=2, ms=17, zorder=4,
                    label='real pre-release DR4: not recovered')
    for name, c in comp.iterrows():                          # label the companions with SNR >= 1 (small sets only)
        if c.snr >= 1.0 and len(comp) <= MAX_LABELS:
            left = name in LABEL_LEFT
            ax.annotate(f"{short(name)} ({int(c.k)}/{int(c.n)})",
                        (c.P*10**(-0.07 if left else 0.07), c.snr*LABEL_DY.get(name, 1.0)),
                        fontsize=13, va='center', ha='right' if left else 'left', zorder=5)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlim(t.P.min()/2, max(t.P.max(), 2*hi)*4)
    ax.set_xlabel('period (d)')
    ax.set_ylabel(r'median forecast SNR $=\alpha/\sigma_\mathrm{FOV}$ at $M = (2/\sqrt{3})\,M\sin i$')
    ax.set_title(f"Blind DR4 astrometric search (scan-pair jitter prior): recovery of known companions\n"
                 + (f"{syn.dataset.nunique()} real DR4 datasets; recovered = period within 25%; " if real_only else
                    f"{syn.dataset.nunique()} synthetic datasets ({syn.system.nunique()} systems x {nmax} seeds), "
                    f"{real.dataset.nunique()} real pre-release; recovered = period within 25%; "
                    f"(n/{nmax}) = seeds recovered; ")
                 + "resonance-flagged companions omitted", fontsize=17)
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.1), ncol=2, fontsize=13, markerscale=0.7)   # below the axes: no data there
    completeness(axc, comp, pmin, kind)
    axc.legend(loc='upper center', bbox_to_anchor=(0.5, -0.1), ncol=2, fontsize=13)
    figtools.check_legends(fig)
    fig.savefig(out, dpi=150, bbox_inches='tight')
    plt.close(fig)
    return out


def spans_of(t):
    """DR4 time span (d) of each dataset: {dataset: span}. summary.json 'span_d' where
    saved (real runs; synthetic runs since 2026-12-02, which also covers the census set
    in synthetic/benchmarks/census/); else the frozen CSV (synthetic) or epoch file ('data')."""
    out = {}
    for r in t.drop_duplicates('dataset').itertuples():
        if r.span is not None and r.span == r.span:
            out[r.dataset] = float(r.span)
            continue
        f = (os.path.join(ROOT, r.data) if not os.path.isabs(r.data) else r.data) if r.real else \
            os.path.join(ROOT, 'synthetic/benchmarks', f'{r.dataset}.csv')
        e = pd.read_csv(f, usecols=['epoch']).epoch
        out[r.dataset] = float(e.max() - e.min())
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
