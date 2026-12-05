"""Draft figure: planet-by-planet comparison of the orbital parameters of the fit-set
companions between three fit sets. One row per pair of sets (literature vs Gaia DR4,
literature vs this work, Gaia DR4 vs this work), one column per parameter (P, e, omega, i,
companion mass); each panel is a scatter of one set's value against the other's, with the
1:1 line.

  literature   stage-1 catalog values (sample/stage1_catalog.csv), every scored or
               resonance-flagged companion of the searched systems
  Gaia DR4     NSS orbits of the hosts (validation/results/nss_fitset.csv, from
               data_conversion/dr4_download/nss_fitset.py), astrometric solutions only
  this work    STAND-IN until the joint DR4 + RV fits exist: the maximum-likelihood
               blind-search orbits of the real DR4 run (validation/dr4_search.py), for
               companions detected as an orbit (validation/scoring.py)

Gaia orbits are paired with companions by the same rule as the search: period within
scoring.PERIOD_TOL of the published one and a_star within scoring.AMP_FACTOR of the expected
one; each orbit goes to its host's nearest-period companion, and a companion with several
orbits takes the first of main table before _supp, then SOLUTION_RANK, then nearest period.

The omega column shows the difference (y set minus x set) wrapped to [-90, 90) deg against the
x set's omega mod 180: astrometry alone fixes (omega, Omega) only up to a joint shift by pi
(blind_search/orbit.py). Masses: literature as published (M sin i for most, so
labelled M sin i; true mass where the catalog has one); Gaia and this work, the true mass from a_star, parallax,
period and the catalog stellar mass. Inclination has no literature set.

--no-cuts drops both agreement cuts (period and a_star): every search detection and every Gaia
astrometric orbit goes to its host's nearest-period published companion (see load_search).

Usage: python -I validation/param_comparison_plot.py [RESULTS_DIR] [--no-cuts]
  RESULTS_DIR defaults to validation/results/dr4_20261202_1912
  writes validation/figures/param_comparison.png (--no-cuts: param_comparison_nocuts.png)
"""
import glob
import json
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'validation'))
import scoring  # noqa: E402

RESULTS = os.path.join(ROOT, 'validation', 'results', 'dr4_20261202_1912')
NSS = os.path.join(ROOT, 'validation', 'results', 'nss_fitset.csv')
OUT = os.path.join(ROOT, 'validation', 'figures', 'param_comparison.png')
SOLUTION_RANK = ['AstroSpectroSB1', 'Orbital', 'OrbitalAlternative', 'OrbitalPoorlyConstrained',
                 'OrbitalAlternativeMultiple', 'OrbitalAlternativeAcceleration', 'OrbitalAlternativeJerk']
MJ_PER_MSUN = 1047.57
NAMES = dict(lit='literature', dr4='Gaia DR4', fit='this work (stand-in)')
SHORT = dict(lit='lit', dr4='DR4', fit='fit')


def mass_label(setname):
    """Literature masses are minimum masses for most companions (M sin i)."""
    return r'$M_\mathrm{p}\sin i$ [$M_\mathrm{J}$]' if setname == 'lit' else r'$M_\mathrm{p}$ [$M_\mathrm{J}$]'


PAIRS = [('lit', 'dr4', '#2a6fdb'), ('lit', 'fit', '#d9480f'), ('dr4', 'fit', '#6741d9')]   # (x, y, colour)


def companion_mass_mj(a_star_mas, plx_mas, P_d, mstar):
    """True companion mass from the star's orbit: a_s^3/P^2 = m^3/(M*+m)^2 (au, yr, Msun)."""
    k = (np.asarray(a_star_mas)/np.asarray(plx_mas))**3/(np.asarray(P_d)/365.25)**2
    m = np.cbrt(k*np.asarray(mstar)**2)
    for _ in range(100):
        m = np.cbrt(k*(mstar + m)**2)
    return m*MJ_PER_MSUN


def nearest(P, cands):
    """Index (into cands) of the nearest-period candidate, and |P/P_c - 1|."""
    d = np.abs(np.log(P/cands.P.to_numpy()))
    k = int(np.argmin(d))
    return cands.index[k], abs(P/cands.P.iloc[k] - 1)


def load_search(res_dir, cat, cuts=True):
    """Scored companions of every searched system (with the search orbit if paired), and the
    pairing candidates (every published companion of the system, census-cut ones included).
    cuts: an orbit only if scoring.py detects it (period within PERIOD_TOL, a_star within
    AMP_FACTOR). No cuts: every detection goes to its nearest-period (log P) candidate, and a
    companion with several keeps the nearest; detections paired with a cut companion are dropped."""
    sig = cat.set_index('pl_name').sigma_fov_uas.to_dict()
    rows, cand = [], []
    for p in sorted(glob.glob(os.path.join(res_dir, '*', 'summary.json'))):
        s = json.load(open(p))
        cs = pd.DataFrame([dict(system=s['system'], name=c['name'], role=c['role'], P=c['P_pub_d'])
                           for c in s['companions']])
        cand.append(cs)
        if cuts:
            found = {c['name']: c['found'] for c in s['companions']}
        else:
            best = {}
            for f in s['found']:
                k, dp = nearest(f['P_d'], cs)
                n = cs.name[k]
                if n not in best or dp < best[n][0]:
                    best[n] = (dp, f)
            found = {n: f for n, (dp, f) in best.items()}
        for r in scoring.score_system(s, sig):
            f = found.get(r['name']) if (r['status'] == 'orbit' or not cuts) else None
            rows.append(dict(system=s['system'], name=r['name'], a_exp_mas=r['a_exp_mas'],
                             **({f'fit_{k}': v for k, v in f.items()} if f else {})))
    return pd.DataFrame(rows), pd.concat(cand, ignore_index=True)


def match_gaia(comp, cand, nss, cuts=True):
    """One Gaia orbit (or none) per scored companion. Each orbit goes to its host's
    nearest-period candidate (cand: every published companion, census-cut ones included);
    cuts: also period within PERIOD_TOL and a_star within AMP_FACTOR of the expected one."""
    nss = nss[nss.inclination.notna() & nss.semi_major_axis.notna()].copy()
    nss['rank'] = (nss.table.str.endswith('Supp')*100
                   + nss.solution_type.map({t: i for i, t in enumerate(SOLUTION_RANK)}).fillna(99))
    a_exp = comp.set_index('name').a_exp_mas
    pairs = []
    for sysname, orbits in nss.groupby('system'):
        cs = cand[cand.system == sysname]
        if cs.empty:
            continue
        for _, o in orbits.iterrows():
            k, dp = nearest(o.period, cs)
            n = cs.name[k]
            if n not in a_exp:          # a census-cut companion: not plotted
                continue
            if not cuts or (dp < scoring.PERIOD_TOL and scoring.amp_ok(o.semi_major_axis, a_exp[n])):
                pairs.append(dict(name=n, dp=dp, **o.to_dict()))
    if not pairs:
        return pd.DataFrame(columns=['name'])
    return (pd.DataFrame(pairs).sort_values(['rank', 'dp']).drop_duplicates('name')
            .drop(columns=['system', 'dp', 'rank']).add_prefix('dr4_').rename(columns={'dr4_name': 'name'}))


def main(res_dir=RESULTS, cuts=True):
    cat = pd.read_csv(os.path.join(ROOT, 'sample', 'stage1_catalog.csv'))
    comp, cand = load_search(res_dir, cat, cuts)
    comp = comp.merge(cat[['pl_name', 'period_d', 'pl_orbeccen', 'omega_deg', 'mass_mj', 'mass_type',
                           'st_mass', 'parallax']].rename(columns={'pl_name': 'name', 'period_d': 'P'}),
                      on='name', how='left')
    comp = comp.merge(match_gaia(comp, cand, pd.read_csv(NSS), cuts), on='name', how='left')

    fit = comp.fit_P_d.notna()
    comp.loc[fit, 'fit_mass'] = companion_mass_mj(comp.fit_a_star_mas[fit], comp.parallax[fit],
                                                  comp.fit_P_d[fit], comp.st_mass[fit])
    g = comp.dr4_period.notna()
    comp.loc[g, 'dr4_mass'] = companion_mass_mj(comp.dr4_semi_major_axis[g], comp.dr4_parallax[g],
                                                comp.dr4_period[g], comp.st_mass[g])
    cols = {  # parameter -> {set: column}
        'P': dict(lit='P', dr4='dr4_period', fit='fit_P_d'),
        'e': dict(lit='pl_orbeccen', dr4='dr4_eccentricity', fit='fit_e'),
        'omega': dict(lit='omega_deg', dr4='dr4_arg_periastron', fit='fit_omega_deg'),
        'inc': dict(lit=None, dr4='dr4_inclination', fit='fit_inc_deg'),
        'mass': dict(lit='mass_mj', dr4='dr4_mass', fit='fit_mass'),
    }
    panels = [('P', r'$P$ [d]', (10, 3e4), True),
              ('e', r'$e$', (0, 1), False),
              ('omega', r'$\omega$ mod 180$^\circ$ [deg]', (0, 180), False),
              ('inc', r'$i$ [deg]', (0, 180), False),
              ('mass', r'$M_\mathrm{p}$ [$M_\mathrm{J}$]', (0.03, 1000), True)]

    fig, axes = plt.subplots(len(PAIRS), len(panels), figsize=(3.4*len(panels), 3.4*len(PAIRS)),
                             constrained_layout=True)
    for row, (sx, sy, color) in zip(axes, PAIRS):
        for ax, (key, label, lim, log) in zip(row, panels):
            cx, cy = cols[key][sx], cols[key][sy]
            if cx is None or cy is None:
                ax.text(0.5, 0.5, f'no {NAMES["lit"]} values', ha='center', va='center',
                        transform=ax.transAxes, color='0.4')
                ax.set_xticks([]), ax.set_yticks([])
                continue
            x, y = comp[cx].astype(float), comp[cy].astype(float)
            ok = x.notna() & y.notna()
            if key == 'omega':      # wrapped difference, period 180 deg, in [-90, 90)
                x, y = x % 180, (y - x + 90) % 180 - 90
                ax.axhline(0, color='0.6', lw=1, zorder=0)
                ax.set_ylim(-90, 90), ax.set_yticks([-90, -45, 0, 45, 90])
                ylabel = rf'$\omega_\mathrm{{{SHORT[sy]}}} - \omega_\mathrm{{{SHORT[sx]}}}$ (wrapped) [deg]'
            else:
                ax.plot(lim, lim, color='0.6', lw=1, zorder=0)
                ax.set_ylim(lim), ax.set_aspect('equal')
                ylabel = f'{mass_label(sy) if key == "mass" else label}, {NAMES[sy]}'
            ax.scatter(x[ok], y[ok], s=14, color=color, alpha=0.7, lw=0)
            if log:
                ax.set_xscale('log'), ax.set_yscale('log')
            ax.set_xlim(lim)
            ax.set_box_aspect(1)
            ax.set_xlabel(f'{mass_label(sx) if key == "mass" else label}, {NAMES[sx]}', fontsize=11)
            ax.set_ylabel(ylabel, fontsize=11)
            ax.text(0.04, 0.96, f'N = {ok.sum()}', transform=ax.transAxes, ha='left', va='top', fontsize=11)
    out = OUT if cuts else OUT.replace('.png', '_nocuts.png')
    fig.savefig(out, dpi=200)
    n_both = (g & fit).sum()
    print(f'{len(comp)} companions; literature e {comp.pl_orbeccen.notna().sum()}, '
          f'Gaia {g.sum()}, search {fit.sum()}, both {n_both}')
    print(comp[g].dr4_solution_type.value_counts().to_string())
    print(f'wrote {out}')


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if a != '--no-cuts']
    main(*args[:1], cuts='--no-cuts' not in sys.argv)
