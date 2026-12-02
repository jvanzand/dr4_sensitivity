"""Helpers shared by every blind-search run, synthetic or real (split out of
benchmark.py on 2026-12-01 so the real-DR4 code does not depend on the
synthetic-data code in synthetic/):

  search_config()  the [search] settings of configs/search.toml
  JITTER_PRIOR     toml value -> run_search's jitter_prior (toml has no null)
  code_version()   `git describe` of the repository, stored in every summary
  found_orbits()   each detected companion's orbit from the fitted Thiele-Innes
                   constants

Test mode:  python -I validation/common.py --test
"""

import os
import subprocess
import sys
import tomllib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, 'blind_search'))
import orbit  # noqa: E402

SEARCH_CONFIG = os.path.join(ROOT, 'configs', 'search.toml')
JITTER_PRIOR = {'none': None, 'pairs': 'pairs'}


def search_config():
    """The [search] settings (dict) of configs/search.toml."""
    return dict(tomllib.load(open(SEARCH_CONFIG, 'rb'))['search'])


def code_version():
    try:
        r = subprocess.run(['git', '-C', ROOT, 'describe', '--always', '--dirty'],
                           capture_output=True, text=True)
        return r.stdout.strip() or 'unknown'
    except OSError:
        return 'unknown'


def found_orbits(stack, known):
    """Each detected companion's (P, e, M0) and its orbit from the fitted
    Thiele-Innes constants: star's semi-major axis (mas), i, omega, Omega."""
    if not known:
        return []
    coef = stack.fit_free_jitter(stack.design(known))[0]
    out = []
    for i, (P, e, M0) in enumerate(known):
        k = stack.k_base + stack.k_comp_astro*i
        A, B, F, G = coef[k:k + 4]
        a, inc, w, Om = orbit.elements_from_ti(A, B, F, G)
        out.append(dict(P_d=float(P), e=float(e), M0_deg=float(np.degrees(M0) % 360), a_star_mas=float(a),
                        inc_deg=float(np.degrees(inc)), omega_deg=float(np.degrees(w) % 360),
                        Omega_deg=float(np.degrees(Om) % 360)))
    return out


if __name__ == '__main__':
    if '--test' in sys.argv:
        s = search_config()
        assert {'M', 'fap', 'pmin_d', 'max_companions', 'match_tol', 'jitter_prior'} <= set(s), s
        assert s['jitter_prior'] in JITTER_PRIOR
        print('common.py test passed:', s, code_version())
