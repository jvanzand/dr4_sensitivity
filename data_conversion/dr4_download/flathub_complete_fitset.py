"""Convert fit-set systems from jxuan's FlatHUB Golden-sample download WITHOUT waiting for a
published ready snapshot (Judah, 2026-12-03). Read-only on jxuan's files.

Completeness, computed here (the rule of jxuan's snapshot_ready.py):
  - verified files: jxuan's ledger (work/priority_epoch.sqlite, read-only), whose rows are
    files that passed the published-MD5 check;
  - a region is complete when every Parquet file the published manifest
    (_MD5SUM.txt) lists for it is verified;
  - in addition, every file read here is MD5-checked again against the manifest.
Each Golden region is a contiguous source_id range, so the files holding a source are found
from the source_id min/max in the Parquet footers.

Per fit-set system (targets/fitset_flathub.csv, from flathub_fitset.py) without a derived
file yet: status
  flathub_new     rows found, all their regions complete, MD5 ok -> derived/<DR3 id>.csv
  partial         rows found but a region is still incomplete
  absent          no rows in verified files (all regions complete: not in the Golden sample)
  pending         no rows, download not finished
  no_dr3_id       no DR3 source_id (cannot be matched)
Writes targets/fitset_coverage.csv (all 686 systems, with status 'derived' for those already
converted) and targets/datalink_todo.txt (DR3 id, DR4 id of partial/absent/pending systems).

Usage (jxuan's venv, which has pyarrow):
  /work/bowler/jxuan/gaiadr4/.venv/bin/python -I flathub_complete_fitset.py REPO ROOT
"""
import hashlib
import json
import sqlite3
import sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

PROJECT = Path("/work/bowler/jxuan/gaiadr4/projects/flathub_bulk_acquisition")
FLATHUB = Path("/nodes/siriusb/work/bowler/gaia_dr4/releases/dr4/flathub_globus")


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for c in iter(lambda: f.read(8 << 20), b""):
            h.update(c)
    return h.hexdigest()


def id_range(path):
    md = pq.ParquetFile(path).metadata
    i = md.schema.names.index("source_id")
    st = [md.row_group(k).column(i).statistics for k in range(md.num_row_groups)]
    return min(s.min for s in st), max(s.max for s in st)


def main(repo, root):
    repo, root = Path(repo), Path(root)
    sys.path.insert(0, str(repo / "data_conversion"))
    import data_converter as dc

    t = pd.read_csv(root / "targets" / "fitset_flathub.csv", dtype={"dr3_source_id": str, "dr4_source_id": str})
    cat = pd.read_csv(repo / "sample" / "stage1_catalog.csv", dtype={"system_id": str}, low_memory=False)
    fit = sorted(cat.loc[cat.fit_set, "system_id"].unique())
    derived = root / "derived"
    have = {p.stem for p in derived.glob("*.csv")}

    ## 1. Verified files and complete regions
    manifest = next(FLATHUB.glob("staging/pilot_*/raw/Golden_sample/EpochAstrometryGoldenSample/_MD5SUM.txt"))
    expected = {}
    for line in manifest.read_text().splitlines():
        h, rel = line.split(None, 1)
        if rel.endswith(".parquet"):
            expected[rel.lstrip("./")] = h
    region_of = lambda rel: next(p.split("=", 1)[1] for p in Path(rel).parts if p.startswith("region="))  # noqa: E731
    n_expected = Counter(region_of(r) for r in expected)
    with sqlite3.connect(f"file:{PROJECT / 'work/priority_epoch.sqlite'}?mode=ro", uri=True) as c:
        files = pd.DataFrame(c.execute("SELECT relative_path, native_path, md5, region FROM files").fetchall(),
                             columns=["rel", "path", "md5", "region"])
    files = files[files.rel.isin(expected) & (files.md5 == files.rel.map(expected))]
    n_found = Counter(files.region)
    complete = {r for r, n in n_expected.items() if n_found.get(r, 0) == n}
    done = len(files) == len(expected)
    print(f"[{now()}] manifest {len(expected)} files in {len(n_expected)} regions; verified {len(files)} files, "
          f"{len(complete)} complete regions; download {'finished' if done else 'not finished'}", flush=True)

    ## 2. source_id range of every verified file (footers only), cached
    cache = root / "targets" / "flathub_file_ranges.csv"
    old = pd.read_csv(cache, dtype={"lo": "int64", "hi": "int64"}) if cache.exists() else pd.DataFrame(columns=["rel", "lo", "hi"])
    new = files[~files.rel.isin(old.rel)]
    with ThreadPoolExecutor(16) as ex:
        rng = list(ex.map(id_range, new.path))
    ranges = pd.concat([old, pd.DataFrame(dict(rel=new.rel.to_numpy(), lo=[a for a, _ in rng], hi=[b for _, b in rng]))])
    ranges.to_csv(cache, index=False)
    ranges = ranges[ranges.rel.isin(files.rel)].merge(files, on="rel").sort_values("lo")

    ## 3. Locate the targets
    todo = t[~t.dr3_source_id.isin(have)]
    want = defaultdict(list)                                  # file -> DR4 ids
    for r in todo.itertuples():
        sid = int(r.dr4_source_id)
        for rel in ranges.rel[(ranges.lo <= sid) & (ranges.hi >= sid)]:
            want[rel].append(sid)
    parts, region_hit = defaultdict(list), defaultdict(set)
    info = ranges.set_index("rel")
    bad_md5 = []

    def read(rel):
        p = info.path[rel]
        ok = md5(p) == expected[rel]
        tab = pq.read_table(p, filters=[("source_id", "in", want[rel])]).to_pandas() if ok else None
        return rel, ok, tab

    with ThreadPoolExecutor(8) as ex:
        for k, (rel, ok, tab) in enumerate(ex.map(read, list(want))):
            if not ok:
                bad_md5.append(rel)
                continue
            for sid, df in tab.groupby("source_id"):
                parts[int(sid)].append(df)
                region_hit[int(sid)].add(info.region[rel])
            if (k + 1) % 50 == 0:
                print(f"  read {k + 1}/{len(want)} files", flush=True)
    print(f"[{now()}] read {len(want)} files; MD5 mismatches: {len(bad_md5)}", flush=True)

    ## 4. Convert the complete ones
    status = {}
    for r in todo.itertuples():
        sid = int(r.dr4_source_id)
        if sid in parts:
            if region_hit[sid] <= complete and not any(info.region[b] in region_hit[sid] for b in bad_md5):
                df = pd.concat(parts[sid], ignore_index=True).drop_duplicates("transit_id")
                dc.convert_epoch_table(df, sid, str(derived / f"{r.dr3_source_id}.csv"))
                status[r.dr3_source_id] = "flathub_new"
            else:
                status[r.dr3_source_id] = "partial"
        else:
            status[r.dr3_source_id] = "absent" if done else "pending"
    rows = []
    for x in fit:
        m = t[t.dr3_source_id == x]
        d4 = m.dr4_source_id.iloc[0] if len(m) else ""
        st = "no_dr3_id" if not len(m) else ("derived" if x in have else status.get(x))
        rows.append(dict(dr3_source_id=x, dr4_source_id=d4, name=m.name.iloc[0] if len(m) else x, status=st))
    cov = pd.DataFrame(rows)
    cov.to_csv(root / "targets" / "fitset_coverage.csv", index=False)
    dl = cov[cov.status.isin(["partial", "absent", "pending"])]
    (root / "targets" / "datalink_todo.txt").write_text("".join(f"{a} {b}\n" for a, b in zip(dl.dr3_source_id, dl.dr4_source_id)))
    print(f"[{now()}] coverage: {cov.status.value_counts().to_dict()}; DataLink to-do: {len(dl)}", flush=True)
    json.dump(dict(run_utc=now(), download_finished=done, verified_files=len(files), complete_regions=len(complete),
                   md5_mismatches=bad_md5, counts=cov.status.value_counts().to_dict()),
              open(root / "targets" / "fitset_coverage.json", "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:3])
