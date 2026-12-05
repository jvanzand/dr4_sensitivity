"""DR4 input files for the real blind search of the fit-set systems (dr4_sensitivity
sample/stage1_catalog.csv, fit_set), from the epoch astrometry already downloaded by jxuan
(FlatHUB EpochAstrometryGoldenSample, read-only).

1. DR3 -> DR4 IDs of the fit-set hosts: gaiadr4.dr3_neighbourhood, probable matches, nearest
   first (logged-in TAP; credentials from GAIA_USER / GAIA_PASSWORD, never written);
   hosts without a probable match keep their DR3 ID (as for the recoverable hosts, where
   all_source_flags confirmed it). Receipts in targets/tap/fitset_*.
2. Coverage: jxuan's latest ready snapshot (snapshots/LATEST_READY.json,
   source_file_index.parquet). Only sources whose every Golden region is certified complete
   (golden_region_complete) are converted; partial ones are listed, not converted.
3. Conversion: each source's rows from the MD5-verified native Parquet files ->
   data_converter.convert_epoch_table (the archive-format CSV of
   data_conversion/GaiaDR4_data_<X>.csv), written to derived/<DR3 source_id>.csv: the
   search (validation/dr4_search.py) keys systems by their DR3 ID.
4. targets/fitset_flathub.csv: one row per fit-set system (IDs, coverage, rows written).

Nothing in jxuan's tree is written. Needs pyarrow: run with jxuan's venv
(/work/bowler/jxuan/gaiadr4/.venv/bin/python), as USE_DATA.md says.

Usage: python -I flathub_fitset.py /path/to/dr4_sensitivity /path/to/dr4_epoch_astrometry
"""
import hashlib
import io
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
import requests

BASE = "https://gea.esac.esa.int"
FLATHUB = Path("/nodes/siriusb/work/bowler/gaia_dr4/releases/dr4/flathub_globus")


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def tap_query(s, outdir, name, adql):
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / f"{name}.adql").write_text(adql + "\n")
    r = s.post(BASE + "/tap-server/tap/sync", timeout=600,
               data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=adql))
    if r.status_code != 200 or r.text.lstrip().startswith("<"):
        raise RuntimeError(f"{name}: HTTP {r.status_code}: {r.text[:300]}")
    (outdir / f"{name}.csv").write_bytes(r.content)
    df = pd.read_csv(io.BytesIO(r.content), dtype={"source_id": "int64", "dr3_source_id": "int64"})
    (outdir / f"{name}.json").write_text(json.dumps(dict(query=name, run_utc=now(), rows=len(df),
                                                         sha256=hashlib.sha256(r.content).hexdigest()), indent=1) + "\n")
    return df


def main(repo, root):
    repo, root = Path(repo), Path(root)
    sys.path.insert(0, str(repo / "data_conversion"))
    import data_converter as dc

    cat = pd.read_csv(repo / "sample" / "stage1_catalog.csv", dtype={"system_id": str}, low_memory=False)
    fit = sorted(cat.loc[cat.fit_set, "system_id"].unique())
    names = pd.read_csv(repo / "sample" / "system_names.csv", dtype=str)
    key = [c for c in names.columns if "id" in c.lower()][0]
    col = [c for c in names.columns if c != key][0]
    nm = dict(zip(names[key], names[col]))
    t = pd.DataFrame(dict(dr3_source_id=fit, name=[nm.get(x, x) for x in fit]))
    t = t[t.dr3_source_id.str.fullmatch(r"\d+")].copy()
    print(f"fit set: {len(fit)} systems, {len(t)} with a DR3 source_id")

    ## 1. DR3 -> DR4
    s = requests.Session()
    r = s.post(BASE + "/tap-server/login", timeout=120,
               data={"username": os.environ["GAIA_USER"], "password": os.environ["GAIA_PASSWORD"]})
    if r.status_code != 200:
        raise RuntimeError(f"TAP login failed: HTTP {r.status_code}")
    nb = tap_query(s, root / "targets" / "tap", "fitset_dr3_neighbourhood",
                   "SELECT source_id, dr3_source_id, angular_distance, magnitude_difference, probable_match "
                   f"FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({', '.join(t.dr3_source_id)})")
    prob = nb[nb.probable_match.astype(str).str.lower() == "true"].sort_values("angular_distance")
    first = prob.drop_duplicates("dr3_source_id").set_index("dr3_source_id")
    ## plain Python ints throughout: a pandas map with gaps turns 19-digit IDs into floats
    ## and corrupts them (seen 2026-12-02)
    to4 = {int(a): int(b) for a, b in zip(first.index, first.source_id)}
    nprob = prob.groupby("dr3_source_id").size().to_dict()
    d3 = [int(x) for x in t.dr3_source_id]
    t["dr4_source_id"] = pd.array([to4.get(x, x) for x in d3], dtype="int64")
    t["xm"] = ["probable match" if x in to4 else "none; DR3 ID kept" for x in d3]
    t["xm_n_probable"] = [int(nprob.get(x, 0)) for x in d3]
    t["dr4_id_differs"] = [to4.get(x, x) != x for x in d3]
    print(f"DR3->DR4: {(t.xm == 'probable match').sum()} probable matches, "
          f"{t.dr4_id_differs.sum()} IDs differ, {(t.xm_n_probable > 1).sum()} with several probable matches")

    ## 2. Coverage in jxuan's latest ready snapshot
    latest = json.load(open(FLATHUB / "snapshots" / "LATEST_READY.json"))
    snap = Path(latest["snapshot_directory_from_siriusa"])
    idx = pq.read_table(snap / "source_file_index.parquet",
                        filters=[("source_id", "in", t.dr4_source_id.tolist())]).to_pandas()
    files = json.load(open(snap / "files.json"))["files"]
    g = idx.groupby("source_id").agg(n_transits=("n_raw_transit_rows", "sum"),
                                     complete=("golden_region_complete", "all"),
                                     file_index=("file_index", lambda v: sorted(set(v))))
    t["in_flathub"] = t.dr4_source_id.isin(g.index)
    t["complete"] = t.dr4_source_id.map(g.complete).fillna(False).astype(bool)
    t["n_transits_flathub"] = t.dr4_source_id.map(g.n_transits).astype("Int64")
    t["snapshot"] = snap.name
    print(f"in jxuan's snapshot {snap.name}: {t.in_flathub.sum()} received, {t.complete.sum()} certified complete")

    ## 3. Convert the certified-complete sources
    out = root / "derived"
    out.mkdir(exist_ok=True)
    todo = t[t.complete]
    by_file = {}
    for r in todo.itertuples():
        for fi in g.file_index[r.dr4_source_id]:
            by_file.setdefault(fi, []).append(r.dr4_source_id)
    parts = {}
    for k, (fi, sids) in enumerate(sorted(by_file.items())):
        tab = pq.read_table(files[fi]["native_path"], filters=[("source_id", "in", sids)]).to_pandas()
        for sid, df in tab.groupby("source_id"):
            parts.setdefault(sid, []).append(df)
        if (k + 1) % 100 == 0:
            print(f"  read {k + 1}/{len(by_file)} files", flush=True)
    rows = {}
    for r in todo.itertuples():
        df = pd.concat(parts[r.dr4_source_id], ignore_index=True).drop_duplicates("transit_id")
        path = out / f"{r.dr3_source_id}.csv"
        dc.convert_epoch_table(df, r.dr4_source_id, str(path))
        rows[r.dr3_source_id] = (len(df), sum(1 for _ in open(path)) - 1)
    t["transits_read"] = t.dr3_source_id.map(lambda x: rows.get(x, (None, None))[0])
    t["ccd_rows_written"] = t.dr3_source_id.map(lambda x: rows.get(x, (None, None))[1])
    t["written"] = t.dr3_source_id.isin(rows)
    t.to_csv(root / "targets" / "fitset_flathub.csv", index=False)
    bad = t[t.written & (t.transits_read != t.n_transits_flathub)]
    print(f"wrote {len(rows)} files to {out}; transit count differs from the index for {len(bad)}")
    print(f"table: {root / 'targets' / 'fitset_flathub.csv'}")


if __name__ == "__main__":
    main(*sys.argv[1:3])
