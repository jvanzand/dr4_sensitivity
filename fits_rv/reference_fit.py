"""Reference RV fit of a known system (moved here from validation/synthetic_dr4.py
on 2026-12-01; the synthetic-data code stays in synthetic/).

`reference_rv_fit(system)`: the system's literature companions fitted to its RVs
(rv_data/systems/) by maximum likelihood, using the likelihood of
fits_rv/rv_model.py, with a polynomial trend, per-dataset offsets (profiled) and
jitters. The trend order (none by default, linear or quadratic) is chosen step by
step (`select_trend`): tested before any companion is in the model, and
re-checked after each companion is added (a term that stops paying Delta-BIC >= 20
is dropped). A trend may be tested against one long-period Keplerian
(`long_period_keplerian`). The literature-prior fit seeds the final fit, which has
no priors. No uncertainties (Judah, 2026-11-21: they come from the Octofitter fits
later). Used by validation/run_reference_fits.py (which saves the fits),
validation/fit_flags.py and the synthetic benchmarks (synthetic/synthetic_dr4.py).

Test mode:  python -I fits_rv/reference_fit.py --test   (parameter transforms
            round-trip; with --system NAME, also fits that system's RVs)
"""

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
for _d in ('blind_search', 'fits_rv'):
    sys.path.insert(0, os.path.join(ROOT, _d))
import rv_model as cs   # noqa: E402
import data as bsdata   # noqa: E402

def load_rvs(path, system, nightly=True):
    """The system's RVs as the RV model's data (`rv_model.RVData`), read by the
    shared loader `data.read_rv_table` in blind_search/data.py (junk flags, the
    RVs listed in rv_data/excluded_rvs.csv, nightly binning unless `nightly`
    is False). Returns (RVData, number excluded)."""
    t, y, e, ds, n_ex = bsdata.read_rv_table(path, system, nightly)
    return cs.RVData(t, y, e, ds), n_ex


def rv_table(system):
    """Path of the system's RV table (rv_data/systems/<source_id>_<name>.csv)."""
    d = os.path.join(ROOT, 'rv_data', 'systems')
    key = system.replace('-', '')                       # TOI1736 matches ..._TOI-1736.csv
    hits = [f for f in os.listdir(d) if f.replace('-', '').endswith(f'_{key}.csv')]
    if len(hits) != 1:
        raise FileNotFoundError(f'{system}: {hits}')
    return os.path.join(d, hits[0])

# ---- 1. reference RV fit ---------------------------------------------------------------

def axis_steps(f, x, hold=()):
    """Per parameter, the step along which f rises by about 0.5 (one sigma),
    by central differences. A parameter along which f stays flat (rise < 0.05
    even at a step of 1e3), or one listed in `hold`, is listed in `flat`.
    Returns (steps, flat)."""
    n, f0 = len(x), f(x)
    h = np.full(n, 1e-3)
    flat = list(hold)
    for i in range(n):
        if i in flat:
            continue
        e = np.zeros(n)
        for _ in range(40):
            e[i] = h[i]
            d = 0.5*(f(x + e) + f(x - e)) - f0
            if d < 0.05 and h[i] < 1e3:
                h[i] *= 3
            elif d > 2:
                h[i] /= 3
            else:
                break
        if d < 0.05:
            flat.append(i)
    return h, flat


def polish_scaled(f, x, hold=(), rounds=3):
    """Minimize f in coordinates scaled by `axis_steps` (each parameter in
    units of its own one-sigma step), so that parameters whose scales differ
    by orders of magnitude (ln P of a short-period planet vs a jitter)
    converge together. Flat and `hold` parameters stay fixed."""
    from scipy.optimize import minimize
    for _ in range(rounds):
        h, flat = axis_steps(f, x, hold)
        free = np.array([i for i in range(len(x)) if i not in flat])
        x0 = x.copy()

        def g(z):
            y = x0.copy()
            y[free] += z*h[free]
            return f(y)
        r = minimize(g, np.zeros(len(free)), method='BFGS', options={'gtol': 1e-5, 'maxiter': 5000})
        x = x0.copy()
        x[free] += r.x*h[free]
    return x


def to_lambda(theta, npl):
    """Replace each companion's M0 by the mean longitude lambda0 = M0 + omega
    (well defined as e -> 0, where omega and M0 are degenerate)."""
    phi = np.array(theta, float)
    for j in range(npl):
        k = cs.PARAMS_PER_PLANET*j
        phi[k + 4] = theta[k + 4] + math.atan2(theta[k + 3], theta[k + 2])
    return phi


def from_lambda(phi, npl):
    theta = np.array(phi, float)
    for j in range(npl):
        k = cs.PARAMS_PER_PLANET*j
        theta[k + 4] = phi[k + 4] - math.atan2(phi[k + 3], phi[k + 2])
    return theta


def literature_sorted(source_id):
    """The system's literature companions (rv_model priors), largest K
    first: the order in which the reference fit adds them, and the order of
    the companions in its theta."""
    return sorted(cs.literature_priors(source_id), key=lambda L: -(L['K0'] or 0.0))


def select_trend(rv, lit):
    """Trend order of the reference fit, chosen step by step (Judah,
    2026-11-16): no trend by default; with no companions yet, a linear and
    then a quadratic term are each adopted if they lower BIC by >=
    cs.DELTA_BIC (20). The literature companions are then added one at a time
    (largest K first), and after each the trend is re-checked: its top term
    is dropped if it is worth < DELTA_BIC, and the order raised if that gains
    >= DELTA_BIC. Fits are rv_model.fit (literature priors on the
    companions, BIC from the data lnL). Returns (theta, order, steps)."""
    steps = []
    floors = lambda n: [cs.P_MIN_KNOWN_D]*n        # noqa: E731

    def settle(theta, lnL, n, tord):
        for _ in range(2*cs.MAX_TREND_ORDER + 2):
            cur = cs.bic(lnL, n, tord, rv)
            if tord > 0:
                th, ll = cs.fit(cs.set_trend_order(theta, n, tord, tord - 1), rv, n, tord - 1,
                                floors(n), lit[:n])
                d = cur - cs.bic(ll, n, tord - 1, rv)
                if d > -cs.DELTA_BIC:
                    steps.append(dict(n_companions=n, action=f'drop trend term {tord} -> {tord - 1}',
                                      worth_dBIC=float(-d)))
                    theta, lnL, tord = th, ll, tord - 1
                    continue
            if tord < cs.MAX_TREND_ORDER:
                th, ll = cs.fit(cs.seed_trend(theta, n, tord, tord + 1, rv), rv, n, tord + 1,
                                floors(n), lit[:n])
                if n:                                  # second start: companions refit with the trend
                    th2, ll2 = cs.rebuild_with_trend(rv, lit[:n], theta, tord, tord + 1)
                    if ll2 - cs.prior_penalty(th2, lit[:n]) > ll - cs.prior_penalty(th, lit[:n]):
                        th, ll = th2, ll2
                d = cur - cs.bic(ll, n, tord + 1, rv)
                if d >= cs.DELTA_BIC:
                    steps.append(dict(n_companions=n, action=f'raise trend order {tord} -> {tord + 1}',
                                      dBIC=float(d)))
                    theta, lnL, tord = th, ll, tord + 1
                    continue
                steps.append(dict(n_companions=n, action=f'keep trend order {tord}',
                                  dBIC_of_raising=float(d)))
            else:
                steps.append(dict(n_companions=n, action=f'keep trend order {tord}',
                                  top_term_worth_dBIC=float(-d)))
            break
        return theta, lnL, tord

    theta, lnL = cs.fit(cs.initial_theta(0, 0, rv), rv, 0, 0, [])
    theta, lnL, tord = settle(theta, lnL, 0, 0)
    for j in range(len(lit)):
        theta = cs.seed_literature_planet(theta, j, rv, lit, tord)
        theta, lnL = cs.polish_literature(theta, j + 1, tord, rv, lit[:j + 1])
        steps.append(dict(n_companions=j + 1, action=f"add {lit[j]['name']}"))
        theta, lnL, tord = settle(theta, lnL, j + 1, tord)
    return theta, tord, steps


TREND_REPLACES_LONG = False     # option (Judah, 2026-11-20): may a trend replace a known companion with P > RV span?


def replace_long_by_trend(rv, lit, theta, tord):
    """Judah, 2026-11-20 (option, `TREND_REPLACES_LONG`): a known companion
    whose literature period exceeds the RV span may be replaced by a polynomial
    trend. For each such companion (longest period first), the model without
    it is rebuilt by `select_trend` (trend order at least 1: the trend stands
    for the companion) and replaces the current one if its BIC (data lnL) is
    lower. The replaced companion then enters the truth only through the trend
    (drawn as a trend companion), not as a target. Returns (lit, theta, tord,
    steps, tests)."""
    floors = lambda n: [cs.P_MIN_KNOWN_D]*n        # noqa: E731
    tests, steps = [], None
    for L in sorted([L for L in lit if (L['P0'] or 0) > rv.span], key=lambda L: -L['P0']):
        n = len(lit)
        bic_full = float(cs.bic(-cs.neg_lnL(theta, rv, n, tord), n, tord, rv))
        lit_r = [M for M in lit if M is not L]
        th_r, t_r, st_r = select_trend(rv, lit_r)
        if t_r == 0:
            th_r, _ = cs.fit(cs.seed_trend(th_r, n - 1, 0, 1, rv), rv, n - 1, 1, floors(n - 1), lit_r)
            t_r = 1
        bic_r = float(cs.bic(-cs.neg_lnL(th_r, rv, n - 1, t_r), n - 1, t_r, rv))
        adopt = bic_r < bic_full
        tests.append(dict(name=L['name'], P_lit_d=float(L['P0']), span_d=float(rv.span),
                          bic_with_companion=bic_full, bic_trend=bic_r, trend_order=int(t_r),
                          adopted=bool(adopt)))
        print(f"{L['name']} (P {L['P0']:.0f} d > RV span {rv.span:.0f} d): trend of order {t_r} instead, "
              f"BIC {bic_r:.1f} vs {bic_full:.1f} with it: {'replaced' if adopt else 'kept'}")
        if adopt:
            lit, theta, tord, steps = lit_r, th_r, t_r, st_r
    return lit, theta, tord, steps, tests


def profile_jitters(f, th, k, nds, lo, hi, rounds=3):
    """Each dataset's ln jitter set to its maximum of -f with everything else
    held (bounded 1-D search in [lo, hi]), `rounds` times over all datasets.
    L-BFGS-B can leave a jitter at its upper bound far from its maximum (e.g.
    HD 168443 HIRES: 30 m/s with 6 m/s residuals; found 2026-11-16)."""
    from scipy.optimize import minimize_scalar
    th = th.copy()
    for _ in range(rounds):
        for d in range(nds):
            def g(v, d=d):
                x = th.copy()
                x[k + d] = v
                return f(x)
            r = minimize_scalar(g, bounds=(lo, hi), method='bounded', options={'xatol': 1e-4})
            if r.fun < f(th):
                th[k + d] = r.x
    return th


P_EXTRA_MAX_D = cs.P_MAX_YR*365.25    # long-period Keplerian: longest period tried (200 yr)
EXTRA_P_SEEDS = 8                       # its starting periods, log-spaced from the RV baseline
EXTRA_E_MAX = 0.95                      # its eccentricity cap (Judah: an eccentric companion is fine)


def long_period_keplerian(rv, lit, theta, tord):
    """Judah, 2026-11-17: is the RVs' polynomial trend better described by one
    long-period Keplerian? A blind companion (no prior; P from the RV baseline
    to P_EXTRA_MAX_D, e <= EXTRA_E_MAX) is fitted with the literature
    companions (under their priors) at each lower trend order 0 .. tord - 1;
    starts at EXTRA_P_SEEDS periods x 4 phases x 2 eccentricities, the best 4
    refit jointly (as cs.add_planet). Adopted if its BIC is lower than the
    trend model's: the trend already shows the signal is there, so this is a
    choice between two descriptions of it, not a detection. Returns a dict:
    adopt, theta, tord, and the BICs."""
    import copy
    from scipy.optimize import minimize
    n, k0 = len(lit), cs.PARAMS_PER_PLANET*len(lit)
    rvk = copy.copy(rv)
    rvk.pmax = P_EXTRA_MAX_D                      # cs.fit caps blind periods at data.pmax
    bic_trend = float(cs.bic(-cs.neg_lnL(theta, rv, n, tord), n, tord, rv))
    floors = [cs.P_MIN_KNOWN_D]*n + [rv.span]
    k_amp = float(np.ptp(cs.trend_model(theta[k0:k0 + tord], rv)))/2 or 1.0
    best = dict(adopt=False, bic=np.inf)
    e_cap, cs.E_BLIND_MAX = cs.E_BLIND_MAX, EXTRA_E_MAX      # cs.fit's cap on blind companions
    try:
        best = _extra_search(rv, rvk, lit, theta, tord, n, k0, floors, k_amp, best)
    finally:
        cs.E_BLIND_MAX = e_cap
    P = float(np.exp(best['theta'][k0]))
    return dict(adopt=best['bic'] < bic_trend, theta=best['theta'], tord=best['tord'],
                bic_keplerian=best['bic'], bic_trend=bic_trend, trend_order_tested=int(tord),
                P_d=P, K_ms=float(np.exp(best['theta'][k0 + 1])),
                e=float(best['theta'][k0 + 2]**2 + best['theta'][k0 + 3]**2))


def _extra_search(rv, rvk, lit, theta, tord, n, k0, floors, k_amp, best):
    from scipy.optimize import minimize
    for t2 in range(tord):
        base = cs.set_trend_order(theta, n, tord, t2)
        bnd = cs.bounds_for(n + 1, t2, rv.nds, floors, P_EXTRA_MAX_D)[k0:k0 + cs.PARAMS_PER_PLANET]
        seeds = []
        for P0 in np.geomspace(rv.span, P_EXTRA_MAX_D, EXTRA_P_SEEDS):
            for ph in np.arange(4)*np.pi/2:
                for s1, s2 in cs.ECC_STARTS[:2]:
                    new = np.array([math.log(P0), math.log(k_amp), s1, s2, ph])
                    full = np.concatenate([base[:k0], new, base[k0:]])

                    def f(x, full=full):
                        th = full.copy()
                        th[k0:k0 + cs.PARAMS_PER_PLANET] = x
                        return (cs.neg_lnL(th, rv, n + 1, t2)
                                + 1e5*max(x[2]**2 + x[3]**2 - EXTRA_E_MAX, 0.0)**2)
                    r = minimize(f, new, method='L-BFGS-B', bounds=bnd, options={'maxiter': 200})
                    th = full.copy()
                    th[k0:k0 + cs.PARAMS_PER_PLANET] = r.x
                    seeds.append((r.fun, th))
        seeds.sort(key=lambda x: x[0])
        for _, th in seeds[:cs.N_JOINT]:
            th, ll = cs.fit(th, rvk, n + 1, t2, floors, lit)
            b = float(cs.bic(ll, n + 1, t2, rv))
            if b < best['bic']:
                best = dict(theta=th, tord=t2, bic=b)
    return best


def planet_support(f, phi, n, n_lit, tord, rv, bnds):
    """Judah, 2026-11-17: Delta-BIC for removing each literature companion
    (refit without it, same objective `f` in theta; data BIC). Below cs.DELTA_BIC
    (20) the RVs do not detect it (reported; the companion stays in the
    model)."""
    from scipy.optimize import minimize
    theta = from_lambda(phi, n)
    lnl = -cs.neg_lnL(theta, rv, n, tord)
    out = []
    for j in range(n_lit):
        sl = np.s_[cs.PARAMS_PER_PLANET*j:cs.PARAMS_PER_PLANET*(j + 1)]
        th = np.delete(theta, sl)
        b = [x for i, x in enumerate(bnds) if not sl.start <= i < sl.stop]
        th = minimize(lambda x: f(x, n - 1, j), th, method='L-BFGS-B', bounds=b,
                      options={'maxiter': 2000, 'maxfun': 50000}).x
        d = float(cs.bic(-cs.neg_lnL(th, rv, n - 1, tord), n - 1, tord, rv) - cs.bic(lnl, n, tord, rv))
        out.append(dict(index=j, dBIC_drop=d, detected=bool(d >= cs.DELTA_BIC)))
    return out


def reference_rv_fit(system, trend_replaces_long=None):
    """Maximum-likelihood fit of the literature companions (+ a trend chosen by
    `select_trend`, or a long-period Keplerian) to the system's RVs. The
    literature priors only guide the steps before (`select_trend`); the final
    fit has none. No uncertainties: this fit sets the model and best-fit values;
    errors come later from the Octofitter fits (Judah, 2026-11-21; the
    inverse-Hessian estimate used before failed on numerical artifacts, e.g.
    HD 191939). Jitters stay within their bounds and are profiled to their
    maxima (`profile_jitters`); a jitter that has no effect (below 10% of its
    dataset's median error) or sits at the lower bound is held fixed during the
    polish (`held_fixed`). `support`: Delta-BIC for dropping each literature
    companion (detected if >= 20). Returns a dict with the data, the literature
    priors (names, order), theta, data lnL, cov (None), held_fixed, `kind`."""
    path = rv_table(system)
    sid = os.path.basename(path).split('_')[0]
    rv, n_ex = load_rvs(path, system)
    lit = literature_sorted(sid)
    th0, trend_order, trend_steps = select_trend(rv, lit)
    n_extra, extra, replaced = 0, None, []
    if TREND_REPLACES_LONG if trend_replaces_long is None else trend_replaces_long:
        lit, th0, trend_order, st, replaced = replace_long_by_trend(rv, lit, th0, trend_order)
        trend_steps = st or trend_steps
    # is the trend one long-period Keplerian? (Judah, 2026-11-17). Not asked when a known
    # companion was just replaced by the trend: that test already chose between the two.
    if trend_order >= 1 and not any(r['adopted'] for r in replaced):
        extra = long_period_keplerian(rv, lit, th0, trend_order)
        print(f"{system}: long-period Keplerian (P {extra['P_d']/365.25:.1f} yr, K {extra['K_ms']:.3g} m/s, "
              f"e {extra['e']:.2f}, trend order {extra['tord']}) BIC {extra['bic_keplerian']:.1f} vs trend "
              f"(order {trend_order}) {extra['bic_trend']:.1f}: {'adopted' if extra['adopt'] else 'not adopted'}")
        if extra['adopt']:
            th0, trend_order, n_extra = extra['theta'], extra['tord'], 1
        extra = {k: v for k, v in extra.items() if k != 'theta'}
    n = len(lit) + n_extra
    from scipy.optimize import minimize
    bnds = cs.bounds_for(n, trend_order, rv.nds, [cs.P_MIN_KNOWN_D]*len(lit) + [rv.span]*n_extra, rv.pmax,
                         [max(rv.pmax, 2*L['P0']) for L in lit] + [P_EXTRA_MAX_D]*n_extra)
    k = cs.PARAMS_PER_PLANET*n + trend_order
    lo, hi = np.log(cs.JITTER_BOUNDS)
    ks_extra = range(cs.PARAMS_PER_PLANET*len(lit), cs.PARAMS_PER_PLANET*n, cs.PARAMS_PER_PLANET)

    def data_nll(x):         # the long-period Keplerian keeps e <= EXTRA_E_MAX, as in its test
        wall = sum(1e5*max(x[k + 2]**2 + x[k + 3]**2 - EXTRA_E_MAX, 0.0)**2 for k in ks_extra)
        return cs.neg_lnL(x, rv, n, trend_order) + wall
    th = th0.copy()
    for _ in range(3):
        th = minimize(data_nll, th, method='L-BFGS-B', bounds=bnds,
                      options={'maxiter': 2000, 'maxfun': 50000}).x
    jit = np.exp(th[k:])
    # During the polish only jitters without effect or at the LOWER bound are
    # held; one at the upper bound may only reflect a poor starting model
    # (HD 168443 HIRES: 30 m/s from a start at -lnL 2003; 6 m/s at the
    # maximum), so it stays free, and the jitters are profiled between polishes.
    hold = [k + d for d in range(rv.nds)
            if jit[d] < 0.1*np.median(rv.err[rv.ds == d]) or th[k + d] <= lo + 0.01]

    def fl(p):
        x = from_lambda(p, n)
        x[k:] = np.clip(x[k:], lo, hi)                 # jitters stay within bounds
        return data_nll(x)
    phi = polish_scaled(fl, to_lambda(th, n), hold)
    for _ in range(2):
        x = from_lambda(phi, n)
        x[k:] = np.clip(x[k:], lo, hi)
        x = profile_jitters(data_nll, x, k, rv.nds, lo, hi)
        phi = polish_scaled(fl, to_lambda(x, n), hold)
    phi[k:] = np.clip(phi[k:], lo, hi)
    x = cs.cap_e(from_lambda(phi, n), n, n)                     # e < E_MAX (zero prior beyond)
    for k_ in ks_extra:                                         # and the extra one <= EXTRA_E_MAX
        e_ = x[k_ + 2]**2 + x[k_ + 3]**2
        if e_ > EXTRA_E_MAX:
            x[k_ + 2:k_ + 4] *= math.sqrt(EXTRA_E_MAX/e_)
    phi = to_lambda(x, n)
    support = planet_support(lambda x, m, j: cs.neg_lnL(x, rv, m, trend_order),
                             phi, n, len(lit), trend_order, rv, bnds)
    for sp, L in zip(support, lit):
        sp['name'] = L['name']
    weak = [sp['name'] for sp in support if not sp['detected']]
    if weak:
        print(f'{system}: not detected by the RVs (Delta-BIC < {cs.DELTA_BIC:g} for dropping): {weak}')
    theta = from_lambda(phi, n)
    return dict(system=system, source_id=sid, rv=rv, lit=lit, npl=n, tord=trend_order,
                theta=theta, phi=phi, lnL=-data_nll(theta), cov=None, held_fixed=sorted(hold),
                kind='maximum likelihood', trend_steps=trend_steps, n_rv_excluded=n_ex, n_extra=n_extra,
                extra_test=extra, support=support, replaced_by_trend=replaced)


def planet_rows(theta, cov, fit):
    """Per companion (literature order): P, K, e, omega (star), M0 at the RV
    tref, Tp, and 1-sigma errors from 4000 draws of the inverse-Hessian Gaussian
    (`cov`, in the mean-longitude parameters of `to_lambda`)."""
    rng = np.random.default_rng(0)
    draws = None
    if cov is not None:
        draws = np.array([from_lambda(p, fit['npl']) for p in
                          rng.multivariate_normal(to_lambda(theta, fit['npl']), cov, 4000)])
    out = []
    names = [L['name'] for L in fit['lit']] + [extra_name(fit)]*fit.get('n_extra', 0)
    for j, name in enumerate(names):
        k = cs.PARAMS_PER_PLANET*j

        def conv(p):
            lnP, lnK, s1, s2, M0 = p[..., k], p[..., k + 1], p[..., k + 2], p[..., k + 3], p[..., k + 4]
            P = np.exp(lnP)
            return dict(P=P, K=np.exp(lnK), e=np.minimum(s1**2 + s2**2, cs.E_MAX),
                        omega=np.mod(np.arctan2(s2, s1), 2*np.pi), M0=np.mod(M0, 2*np.pi),
                        Tp=fit['rv'].tref - np.mod(M0, 2*np.pi)*P/(2*np.pi))
        v = {kk: float(x) for kk, x in conv(theta).items()}
        if draws is not None:
            d = conv(draws)
            for kk in list(v):
                x = d[kk]
                if kk in ('omega', 'M0'):          # circular: spread about the value
                    x = np.angle(np.exp(1j*(x - v[kk])))
                    v[f'{kk}_err'] = float(np.std(x))
                else:
                    v[f'{kk}_err'] = float(np.std(x))
        v['name'] = name
        out.append(v)
    return out


def extra_name(fit):
    """Name of the long-period Keplerian that replaced the RV trend."""
    import re
    host = re.sub(r'^.*\[\S+ (.+)\]$', r'\1', fit['lit'][0]['name']).rsplit(' ', 1)[0]
    return f'{host} long-period companion (RV)'

def grid_for(t, rv):
    """An RVData on times `t` with the reference time and span of `rv`, to
    evaluate the RV model on a grid."""
    g = cs.RVData(t, np.zeros_like(t), np.ones_like(t), np.zeros(len(t)))
    g.tref, g.span = rv.tref, rv.span
    return g



def selftest(system=None):
    rng = np.random.default_rng(0)
    for npl in (1, 3):
        th = np.concatenate([[math.log(100.0*(j + 1)), math.log(20.0), 0.3, -0.2, 1.0 + j]
                             for j in range(npl)] + [rng.normal(size=2)])
        th2 = from_lambda(to_lambda(th, npl), npl)
        assert np.allclose(th2, th), (th, th2)
    msg = 'parameter transforms round-trip'
    if system:
        fit = reference_rv_fit(system)
        msg += f"; {system}: {fit['npl']} companions, trend order {fit['tord']}, lnL {fit['lnL']:.1f}"
    print('reference_fit.py test passed:', msg)


if __name__ == '__main__':
    if '--test' in sys.argv:
        selftest(sys.argv[sys.argv.index('--system') + 1] if '--system' in sys.argv else None)
