"""Shared definition of a detection (Judah, 2026-12-04), used for the real-companion and
injection maps alike.

A known or injected companion is detected
  as an orbit         if a detection lies within PERIOD_TOL (25%) of its period (the
                      nearest-period pairing of dr4_search.match / inject_dr4.assign) AND
                      the fitted photocentre semi-major axis a_star is within AMP_FACTOR
                      (10x) of the expected one. At matched period, a_star scales with
                      companion mass, so this is a mass-agreement cut; it removes chance
                      matches of unrelated detections (validation, 2026-12-04: all 35
                      injections recovered below S/N 0.67 had a_star 5-5600x too large).
                      Expected a_star: injections, the injected value; known companions,
                      snr_med * sigma_FOV (median over isotropic inclinations of
                      M = M sin i / 0.866), so 10x spans sin i down to ~0.09.
  as an acceleration  if not an orbit, the system's search kept a significant trend, and
                      the companion passes the acceleration consistency check
                      (validation/accel_check.py: its predicted acceleration over the DR4
                      transits, for allowed orientations, matches the measured one); if
                      several known companions pass (including unscored ones removed by
                      census cuts), the trend goes to the one with the largest p (the
                      fraction of allowed orientations that reproduce it); it counts as a
                      detection only if that winner is a scored companion missed as an orbit. Without check results
                      (accel=None) the old rule applies: P > the DR4 span, largest
                      expected acceleration (snr_med/P^2).
  missed              otherwise.
count_accel=False scores accelerations as missed ('det' column); the status is kept.
"""
import numpy as np

PERIOD_TOL = 0.25
AMP_FACTOR = 10.0


def amp_ok(a_fit, a_exp, factor=AMP_FACTOR):
    with np.errstate(invalid='ignore', divide='ignore'):
        r = a_fit/a_exp
    return bool(np.isfinite(r) and 1/factor < r < factor)


def score_system(s, sigma_fov_uas, count_accel=True, factor=AMP_FACTOR, accel=None):
    """One dr4_search summary.json -> a row per scored ('sample') or resonance-flagged
    companion. sigma_fov_uas: {companion name: per-transit precision (uas)}. accel:
    accel_check.load(RESULTS_DIR) ({name: check row}) or None."""
    rows = []
    for c in s['companions']:
        if c['role'] not in ('sample', 'resonant'):
            continue
        a_exp = c['snr_med']*sigma_fov_uas.get(c['name'], np.nan)/1e3
        f = c['found']
        orbit = f is not None and amp_ok(f['a_star_mas'], a_exp, factor)
        rows.append(dict(system=s['system'], name=c['name'], role=c['role'], P=c['P_ref'], snr=c['snr_med'],
                         mass_mj=c.get('mass_mj'), mass_type=c.get('mass_type'), span=s['span_d'],
                         trend=s['trend'], period_match=f is not None, a_exp_mas=a_exp,
                         a_fit_mas=f['a_star_mas'] if f else np.nan, status='orbit' if orbit else 'missed'))
    missed = [r for r in rows if r['role'] == 'sample' and r['status'] == 'missed']
    if s['trend'] and accel is not None:
        ok = {n: r['p'] for n, r in accel.items() if r['system'] == s['system'] and bool(r['consistent'])}
        win = max(ok, key=ok.get) if ok else None
        for r in missed:
            if r['name'] == win:
                r['status'] = 'accel'
    elif s['trend']:
        cand = [r for r in missed if r['P'] > r['span']]
        if cand:
            max(cand, key=lambda r: np.nan_to_num(r['snr'], nan=0)/r['P']**2)['status'] = 'accel'
    for r in rows:
        r['det'] = r['status'] == 'orbit' or (count_accel and r['status'] == 'accel')
    return rows


def score_injection(s, factor=AMP_FACTOR):
    """One inject_dr4 inj<k>.json -> detected as an orbit (period match + amplitude)."""
    m = s['match']
    return bool(s['recovered'] and m is not None and amp_ok(m['a_star_mas'], s['injection']['a_star_mas'], factor))
