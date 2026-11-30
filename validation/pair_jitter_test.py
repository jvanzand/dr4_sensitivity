"""Test A of the scan-pair jitter (2026-11-30): does the pair-only jitter
estimate recover an injected jitter without bias?

On the real DR4 pre-release epochs, scan angles, parallax factors and formal
transit errors of Gaia-4 and HD 114762 (data_conversion/), N model+noise
datasets are drawn per injected jitter s: the zero-planet model plus, at every
transit, Gaussian noise of standard deviation sqrt(err^2 + s^2) (one jitter
draw per transit). Each goes through `model.Stack.pair_jitter`: the scan-pair
differences d_q of 5-parameter residuals, and the s maximizing L_pairs alone,
with the interval where ln L_pairs is within 0.5 of its maximum. Reported per
star and s: mean, median, 16th/84th percentiles of s_hat, the fraction with
s_hat = 0, and how often the interval contains the injected s.

Results: validation/results/pair_jitter_testA/ (not in git).
Usage: python -I validation/pair_jitter_test.py [--test]   (--test: N = 20, /tmp)
"""

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, 'blind_search'))

import numpy as np  # noqa: E402

import data  # noqa: E402
import model  # noqa: E402

STARS = {'Gaia-4': 'data_conversion/GaiaDR4_data_Gaia4.csv',
         'HD 114762': 'data_conversion/GaiaDR4_data_HD114762.csv'}
S_INJ = (0.0, 0.05, 0.15)       # mas (0, 50, 150 uas; HANDOFF.md test A)
N = 2000                        # model+noise datasets per star and s


def run_star(path, n, seed):
    st = model.Stack([data.load_gaia_dr4(os.path.join(ROOT, path))])
    rng = np.random.default_rng(seed)
    out = dict(n_transits=int(st.n), Q=int(len(st.pairs)), median_err_mas=float(np.median(st.err)), runs={})
    for s in S_INJ:
        est = []
        for _ in range(n):
            c = model.Stack.__new__(model.Stack)
            c.__dict__.update(st.__dict__)
            c.y = rng.normal(0.0, np.sqrt(st.err**2 + s**2))
            est.append(c.pair_jitter()[0])
        sh = np.array([e['s'] for e in est])
        cov = np.mean([e['s_lo'] <= s <= e['s_hi'] for e in est])
        out['runs'][s] = dict(s_hat=sh.tolist(), mean=float(sh.mean()), median=float(np.median(sh)),
                              p16=float(np.percentile(sh, 16)), p84=float(np.percentile(sh, 84)),
                              frac_zero=float(np.mean(sh == 0)), coverage=float(cov),
                              median_width=float(np.median([e['s_hi'] - e['s_lo'] for e in est])))
    return out


def figure(res, path):
    import matplotlib
    matplotlib.rc_file(os.path.join(ROOT, 'matplotlibrc'))
    import matplotlib.pyplot as plt
    import figtools
    fig, axes = plt.subplots(len(res), len(S_INJ), figsize=(8*len(S_INJ), 6.5*len(res)), squeeze=False)
    for i, (star, r) in enumerate(res.items()):
        for j, s in enumerate(S_INJ):
            ax, x = axes[i, j], r['runs'][s]
            sh = 1e3*np.array(x['s_hat'])
            ax.hist(sh, bins=40, color='0.6', label=f'pair-only $\\hat s$ ({len(sh)} datasets)')
            ax.axvline(1e3*s, color='C3', lw=3, label=f'injected $s$ = {1e3*s:.0f} $\\mu$as')
            ax.axvline(1e3*x['median'], color='C0', ls='--', lw=3, label=f'median $\\hat s$ = {1e3*x["median"]:.0f} $\\mu$as')
            ax.set_xlabel('pair-only jitter estimate $\\hat s$ ($\\mu$as)')
            ax.set_ylabel('number of datasets')
            ax.set_title(f'{star} ({r["n_transits"]} transits, {r["Q"]} pairs): injected {1e3*s:.0f} $\\mu$as\n'
                         f'{100*x["frac_zero"]:.0f}% at 0; interval covers $s$ in {100*x["coverage"]:.0f}%')
            figtools.legend_clear(ax, fontsize=13)
    fig.suptitle('Test A: scan-pair jitter estimate on model+noise datasets (real DR4 epochs, no planet)\n'
                 'noise per transit $\\sqrt{\\sigma_k^2+s^2}$; $\\hat s$ maximizes $L_\\mathrm{pairs}$; '
                 'interval: $\\ln L_\\mathrm{pairs}$ within 0.5 of its maximum', fontsize=22)
    fig.tight_layout()
    figtools.check_legends(fig)
    fig.savefig(path)
    plt.close(fig)


def main(test=False):
    n = 20 if test else N
    out = '/tmp/pair_jitter_testA' if test else os.path.join(HERE, 'results', 'pair_jitter_testA')
    os.makedirs(out, exist_ok=True)
    res = {star: run_star(p, n, seed=k + 1) for k, (star, p) in enumerate(STARS.items())}
    for star, r in res.items():
        print(f"{star}: {r['n_transits']} transits, Q = {r['Q']} pairs, median transit error "
              f"{1e3*r['median_err_mas']:.0f} uas")
        for s, x in r['runs'].items():
            print(f"  s = {1e3*s:4.0f} uas: mean {1e3*x['mean']:5.1f}, median {1e3*x['median']:5.1f}, "
                  f"16-84% [{1e3*x['p16']:5.1f}, {1e3*x['p84']:5.1f}], at 0: {100*x['frac_zero']:4.1f}%, "
                  f"interval covers s: {100*x['coverage']:4.1f}%, median width {1e3*x['median_width']:.0f} uas")
    json.dump(res, open(os.path.join(out, 'pair_jitter_testA.json'), 'w'))
    figure(res, os.path.join(out, 'pair_jitter_testA.png'))
    print('wrote', out)


if __name__ == '__main__':
    main('--test' in sys.argv)
