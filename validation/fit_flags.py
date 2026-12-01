"""Failure-mode log of a set of reference RV fits (Judah, 2026-12-01).

Reads every saved reference fit (<system>_fit.pkl, validation/run_reference_fits.py)
in a folder and flags the common failure modes, so a large run can be checked
without looking at each fit. Each flag is one boolean column; its threshold is a
constant below (change it there; add new flags to FLAGS and to `flag_rows`).

Flags (level: d = per RV dataset, c = per companion, s = per system):
  jitter_upper   d  fitted jitter >= JIT_UPPER_FRAC x the upper bound (30 m/s)
  jitter_lower   d  fitted jitter <= the lower bound x 1.1 (0.1 m/s; the jitter has no effect)
  e_cap          c  e >= cap - E_MARGIN (cap 0.99 for literature companions, 0.95 for a
                    blindly fitted companion)
  P_off          c  |P_fit/P_lit - 1| > P_TOL (literature companions only)
  K_off          c  K_fit/K_lit outside [1/K_FACTOR, K_FACTOR] (literature companions only)
  undetected     c  Delta-BIC for dropping the companion < 20 (the RVs alone do not need it)
  resid_peak     s  Lomb-Scargle peak of the residuals (offsets removed, weights
                    1/(err^2 + jitter^2), periods RESID_PMIN_D to the RV span) with
                    false-alarm probability < RESID_FAP (Baluev): a possible unmodelled companion
  resid_rms      s  residual rms > RESID_RMS_FACTOR x the median formal error in any dataset
                    with >= 5 RVs (scatter the formal errors do not explain; also stellar jitter)
  trend          s  the fit has a polynomial trend
  blind_comp     s  a blindly fitted (long-period Keplerian) companion was adopted
  replaced       s  a known companion was replaced by a trend

Outputs (in OUT, default <fits folder>/flags/): fit_flags_systems.csv (one row per system),
fit_flags_companions.csv, fit_flags_datasets.csv, fit_flags_counts.txt (number of systems,
companions and datasets per flag, with the names).

Usage: python -I validation/fit_flags.py [FITS_DIR] [--test]
  default FITS_DIR = validation/results/reference_fits; --test: first 3 fits only, writes to
  the scratch folder <FITS_DIR>/flags_test/.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
for d in ('validation', 'fits_rv', 'blind_search'):
    sys.path.insert(0, os.path.join(ROOT, d))
import rv_model as cs              # noqa: E402
import run_reference_fits as rf    # noqa: E402

JIT_UPPER_FRAC = 0.9       # jitter >= 0.9 x 30 m/s = 27 m/s
E_MARGIN = 0.02
P_TOL = 0.10               # the old RV-recovery criterion (fits_rv/recovery.py, 2026-11-09)
K_FACTOR = 1.5
RESID_FAP = 1e-3           # the blind search's false-alarm probability per decision
RESID_PMIN_D = 1.5
RESID_RMS_FACTOR = 3.0
EXTRA_E_MAX = 0.95         # synthetic_dr4.EXTRA_E_MAX (not imported: that module loads the catalog)


def residuals(fit):
    """Residuals (m/s) with each dataset's weighted offset removed, and the total
    variance err^2 + jitter^2 of each RV."""
    rv, th = fit['rv'], fit['theta']
    _, _, res = cs.neg_lnL(th, rv, fit['npl'], fit['tord'], return_parts=True)
    jit = np.exp(th[-rv.nds:])
    return res, rv.err**2 + jit[rv.ds]**2, jit


def flag_rows(fit):
    from astropy.timeseries import LombScargle
    rv, th, sysname = fit['rv'], fit['theta'], fit['system']
    res, var, jit = residuals(fit)
    lo, hi = cs.JITTER_BOUNDS
    dsets = []
    for d, name in enumerate(rv.names):
        idx = rv.members[d]
        rms = float(np.sqrt(np.mean(res[idx]**2)))
        med = float(np.median(rv.err[idx]))
        dsets.append(dict(system=sysname, dataset=str(name), n_rv=len(idx), jitter_ms=float(jit[d]),
                          resid_rms_ms=rms, median_err_ms=med,
                          jitter_upper=bool(jit[d] >= JIT_UPPER_FRAC*hi), jitter_lower=bool(jit[d] <= 1.1*lo),
                          resid_rms=bool(len(idx) >= 5 and rms > RESID_RMS_FACTOR*med)))
    support = {s['index']: s['dBIC_drop'] for s in fit['support']}
    comps = []
    for j, L in enumerate(fit['lit'] + [{}]*fit['n_extra']):
        k = cs.PARAMS_PER_PLANET*j
        P, K, e = float(np.exp(th[k])), float(np.exp(th[k + 1])), float(th[k + 2]**2 + th[k + 3]**2)
        extra = j >= len(fit['lit'])
        name, _ = rf.describe(fit, j)
        P0, K0 = L.get('P0'), L.get('K0')
        cap = EXTRA_E_MAX if extra else cs.E_MAX
        dbic = support.get(j)
        comps.append(dict(system=sysname, companion=name,
                          role='blind' if extra else 'context' if L.get('context') else 'sample',
                          P_d=P, P_lit_d=P0, K_ms=K, K_lit_ms=K0, e=e, dBIC_drop=dbic,
                          e_cap=bool(e >= cap - E_MARGIN),
                          P_off=bool(P0 is not None and abs(P/P0 - 1) > P_TOL),
                          K_off=bool(K0 is not None and not 1/K_FACTOR <= K/K0 <= K_FACTOR),
                          undetected=bool(dbic is not None and dbic < cs.DELTA_BIC)))
    w = 1/var
    fap, pbest = 1.0, np.nan
    if rv.n >= 10 and rv.span > 2*RESID_PMIN_D:
        ls = LombScargle(rv.t, res, np.sqrt(var))
        f, pw = ls.autopower(minimum_frequency=1/rv.span, maximum_frequency=1/RESID_PMIN_D,
                             samples_per_peak=10)
        i = int(np.argmax(pw))
        fap, pbest = float(ls.false_alarm_probability(pw[i], method='baluev', minimum_frequency=1/rv.span,
                                                      maximum_frequency=1/RESID_PMIN_D)), float(1/f[i])
    system = dict(system=sysname, n_rv=int(rv.n), n_datasets=int(rv.nds), n_companions=len(comps),
                  wrms_ms=float(np.sqrt(np.sum(w*res**2)/np.sum(w))), resid_peak_P_d=pbest, resid_peak_fap=fap,
                  resid_peak=bool(fap < RESID_FAP),
                  resid_rms=any(r['resid_rms'] for r in dsets),
                  trend=bool(fit['tord'] > 0), blind_comp=bool(fit['n_extra'] > 0),
                  replaced=bool(any(r.get('adopted') for r in fit.get('replaced_by_trend', []))))
    for r in dsets:                                   # roll per-dataset and per-companion flags up to the system
        for f_ in ('jitter_upper', 'jitter_lower'):
            system[f_] = system.get(f_, False) or r[f_]
    for c in comps:
        for f_ in ('e_cap', 'P_off', 'K_off', 'undetected'):
            system[f_] = system.get(f_, False) or c[f_]
    return system, comps, dsets


FLAGS = [('jitter_upper', 'datasets'), ('jitter_lower', 'datasets'), ('resid_rms', 'datasets'),
         ('e_cap', 'companions'), ('P_off', 'companions'), ('K_off', 'companions'), ('undetected', 'companions'),
         ('resid_peak', 'systems'), ('trend', 'systems'), ('blind_comp', 'systems'), ('replaced', 'systems')]


def counts(S, C, D):
    """Text table: per flag, the number of systems (and of companions or datasets) flagged, with names."""
    lines = [f'{len(S)} systems, {len(C)} companions ({(C.role == "sample").sum()} in the project sample), '
             f'{len(D)} RV datasets', '']
    for f_, level in FLAGS:
        t = {'datasets': D, 'companions': C, 'systems': S}[level]
        hit = t[t[f_]]
        n_sys = hit.system.nunique()
        unit = '' if level == 'systems' else f', {len(hit)} {level}'
        names = (', '.join(hit.system) if level == 'systems' else
                 ', '.join(f"{r.system}:{r.companion if level == 'companions' else r.dataset}" for r in hit.itertuples()))
        lines.append(f'{f_:13s} {n_sys:4d} systems{unit}' + (f'  [{names}]' if names else ''))
    return '\n'.join(lines)


def run(fits_dir, out, limit=None):
    S, C, D = [], [], []
    for p in sorted(glob.glob(os.path.join(fits_dir, '*_fit.pkl')))[:limit]:
        name = os.path.basename(p)[:-len('_fit.pkl')]
        s, c, d = flag_rows(rf.load_fit(name, fits_dir))
        S.append(s), C.extend(c), D.extend(d)
    S, C, D = pd.DataFrame(S), pd.DataFrame(C), pd.DataFrame(D)
    os.makedirs(out, exist_ok=True)
    S.to_csv(os.path.join(out, 'fit_flags_systems.csv'), index=False)
    C.to_csv(os.path.join(out, 'fit_flags_companions.csv'), index=False)
    D.to_csv(os.path.join(out, 'fit_flags_datasets.csv'), index=False)
    txt = counts(S, C, D)
    open(os.path.join(out, 'fit_flags_counts.txt'), 'w').write(txt + '\n')
    return txt


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    test = '--test' in sys.argv
    fits = args[0] if args else rf.OUT_DIR
    out = os.path.join(fits, 'flags_test' if test else 'flags')
    print(run(fits, out, limit=3 if test else None))
    print('wrote', out)
