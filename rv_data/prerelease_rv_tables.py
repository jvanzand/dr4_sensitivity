"""Project-format RV tables (rv_data/systems/<source_id>_<name>.csv) for the two
DR4 pre-release stars, from the RV files in data_conversion/ (Judah, 2026-11-30:
exceptions to the DACE + Jump rule, for the pre-release dry runs).

  Gaia-4     data_conversion/RAW_RV_Gaia4.txt: the machine-readable table of
             Stefansson et al. 2025 (AJ; HPF, NEID, FIES). Times BJD_TDB (stated
             in the file header) -> BJD_TCB.
  HD 114762  data_conversion/RAW_RV_HD114762.csv: source NOT recorded (in the repo
             since the initial commit, from Judah's demo). Telescopes 'j' (HIRES),
             'lick_fischer', 'nea_coude'. Exact duplicate rows are dropped. Time
             standard NOT stated: assumed BJD_TDB (time_flag 'assumed_tdb').

Usage: python -I rv_data/prerelease_rv_tables.py [--test]  (--test: no files written)
"""

import os
import sys

import pandas as pd
from astropy.time import Time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DC = os.path.join(ROOT, 'data_conversion')
OUT = os.path.join(HERE, 'systems')
SOURCE_ID = {'Gaia-4': 1457486023639239296, 'HD114762': 3937211745905473024}


def gaia4():
    t = pd.read_csv(os.path.join(DC, 'RAW_RV_Gaia4.txt'), skiprows=31,
                    names=['bjd', 'rv', 'err', 'tel'], sep=r'\s+')
    return pd.DataFrame(dict(
        bjd_tdb=t.bjd, rv_ms=t.rv, rv_err_ms=t.err, dataset=t.tel.str.lower(), instrument=t.tel,
        rv_source='paper', time_flag='tdb_stated', study='Stefansson et al. 2025',
        rv_source_detail='data_conversion/RAW_RV_Gaia4.txt'))


def hd114762():
    t = pd.read_csv(os.path.join(DC, 'RAW_RV_HD114762.csv'))
    n0 = len(t)
    t = t.drop_duplicates()
    print(f'HD114762: {n0} rows, {n0 - len(t)} exact duplicates dropped, {len(t)} kept')
    ds = t.tel.map({'j': 'hires_j'}).fillna(t.tel)
    return pd.DataFrame(dict(
        bjd_tdb=t.time, rv_ms=t.mnvel, rv_err_ms=t.errvel, dataset=ds, instrument=t.tel,
        rv_source='unknown', time_flag='assumed_tdb', study='unknown',
        rv_source_detail='data_conversion/RAW_RV_HD114762.csv'))


def build(name, df):
    df = df.copy()
    df['bjd_tcb'] = Time(df.bjd_tdb.values, format='jd', scale='tdb').tcb.jd
    df['isjunk'] = False
    df.insert(0, 'target', name)
    df.insert(0, 'system_id', SOURCE_ID[name])
    df = df.sort_values(['dataset', 'bjd_tcb']).reset_index(drop=True)
    assert df.rv_ms.notna().all() and (df.rv_err_ms > 0).all()
    return df


def main(test=False):
    for name, f in (('Gaia-4', gaia4), ('HD114762', hd114762)):
        df = build(name, f())
        print(name, len(df), 'RVs;', df.groupby('dataset').size().to_dict())
        if not test:
            p = os.path.join(OUT, f'{SOURCE_ID[name]}_{name}.csv')
            df.to_csv(p, index=False)
            print('wrote', p)


if __name__ == '__main__':
    main('--test' in sys.argv)
