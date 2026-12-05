"""TAP steps for the DR4 epoch-astrometry download of the recoverable census hosts.

1. Host list: hosts of companions with recoverable == True in dr4_sensitivity/sample/census_table.csv.
2. DR3 -> DR4 IDs: gaiadr4.dr3_neighbourhood (probable_match rows).
3. Bright hosts: membership in gaiadr4.bright_source_astrometry (need EPOCH_ASTROMETRY_BRIGHT).
4. Availability: has_epoch_astrometry / has_epoch_rv from gaiadr4.all_source_flags.

Credentials come from the environment (GAIA_USER, GAIA_PASSWORD) and are never written anywhere.
Each query's ADQL, raw CSV result and a receipt (time, rows, sha256) are kept under targets/tap/.

Usage (from any directory):
    python -I tap_targets.py /path/to/dr4_sensitivity /path/to/dr4_epoch_astrometry
"""
import hashlib
import io
import json
import os
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests

BASE = "https://gea.esac.esa.int"
TAP = BASE + "/tap-server/tap"


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def sha256(b):
    return hashlib.sha256(b).hexdigest()


class Tap:
    def __init__(self):
        self.s = requests.Session()
        r = self.s.post(BASE + "/tap-server/login", timeout=60,
                        data={"username": os.environ["GAIA_USER"], "password": os.environ["GAIA_PASSWORD"]})
        if r.status_code != 200:
            raise RuntimeError(f"TAP login failed: HTTP {r.status_code}")

    def query(self, outdir, name, adql):
        outdir.mkdir(parents=True, exist_ok=True)
        (outdir / f"{name}.adql").write_text(adql + "\n")
        r = self.s.post(TAP + "/sync", timeout=300,
                        data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=adql))
        if r.status_code != 200 or r.text.lstrip().startswith("<"):
            raise RuntimeError(f"{name}: HTTP {r.status_code}: {r.text[:400]}")
        (outdir / f"{name}.csv").write_bytes(r.content)
        df = pd.read_csv(io.BytesIO(r.content))
        receipt = dict(query=name, run_utc=now(), rows=len(df), sha256=sha256(r.content),
                       adql_sha256=sha256(adql.encode()))
        (outdir / f"{name}.json").write_text(json.dumps(receipt, indent=2) + "\n")
        print(f"  {name}: {len(df)} rows")
        return df

    def close(self):
        try:
            self.s.post(BASE + "/tap-server/logout", timeout=30)
        except Exception:
            pass


def id_list(ids):
    return ", ".join(str(int(i)) for i in ids)


def main(repo, root):
    repo, root = Path(repo), Path(root)
    tdir, qdir = root / "targets", root / "targets" / "tap"

    # 1. Host list from the census
    census_path = repo / "sample" / "census_table.csv"
    census = pd.read_csv(census_path, dtype={"source_id": "string"})
    rec = census[census.recoverable == True]
    hosts = (rec.groupby("hostname", sort=True)
             .agg(dr3_source_id=("source_id", "first"), G=("G", "first"), dist_pc=("dist_pc", "first"),
                  n_recoverable=("pl_name", "size"), companions=("pl_name", lambda s: "; ".join(s)))
             .reset_index())
    assert hosts.dr3_source_id.notna().all(), "host without a Gaia source_id"
    hosts.to_csv(tdir / "recoverable_hosts.csv", index=False)
    print(f"step 1: {len(rec)} recoverable companions, {len(hosts)} hosts")

    tap = Tap()
    try:
        # 2. DR3 -> DR4 crossmatch
        nb = tap.query(qdir, "dr3_neighbourhood",
                       "SELECT source_id, dr3_source_id, angular_distance, magnitude_difference, "
                       "proper_motion_propagation, probable_match FROM gaiadr4.dr3_neighbourhood "
                       f"WHERE dr3_source_id IN ({id_list(hosts.dr3_source_id)})")
        # 3. Bright-source astrometry (small table: take all of it)
        bright = tap.query(qdir, "bright_source_astrometry",
                           "SELECT source_id FROM gaiadr4.bright_source_astrometry")

        nb["dr3_source_id"] = nb.dr3_source_id.astype("int64").astype(str)
        nb["source_id"] = nb.source_id.astype("int64").astype(str)
        prob = nb[nb.probable_match.astype(str).str.lower() == "true"].sort_values("angular_distance")
        n_prob = prob.groupby("dr3_source_id").size()
        best = prob.drop_duplicates("dr3_source_id")[["dr3_source_id", "source_id", "angular_distance",
                                                     "magnitude_difference"]]
        best = best.rename(columns={"source_id": "dr4_source_id", "angular_distance": "xm_angular_distance_mas",
                                    "magnitude_difference": "xm_magnitude_difference"})
        out = hosts.merge(best, on="dr3_source_id", how="left")
        out["xm_n_probable"] = out.dr3_source_id.map(n_prob).fillna(0).astype(int)
        out["xm_n_any"] = out.dr3_source_id.map(nb.groupby("dr3_source_id").size()).fillna(0).astype(int)
        out["dr4_id_differs"] = out.dr4_source_id.notna() & (out.dr4_source_id != out.dr3_source_id)

        bright_ids = set(bright.source_id.astype("int64").astype(str))
        out["bright_source"] = out.dr4_source_id.isin(bright_ids) | out.dr3_source_id.isin(bright_ids)

        # 4. Availability flags for the resolved DR4 IDs (plus the DR3 IDs of unresolved hosts, in case
        #    a source simply kept its ID without a neighbourhood entry)
        ids = sorted(set(out.dr4_source_id.dropna()) | set(out.loc[out.dr4_source_id.isna(), "dr3_source_id"]))
        flags = tap.query(qdir, "all_source_flags",
                          "SELECT source_id, has_epoch_astrometry, has_epoch_rv, has_epoch_photometry "
                          f"FROM gaiadr4.all_source_flags WHERE source_id IN ({id_list(ids)})")
    finally:
        tap.close()

    flags["source_id"] = flags.source_id.astype("int64").astype(str)
    fl = flags.set_index("source_id")
    lookup = out.dr4_source_id.fillna(out.dr3_source_id)
    out["flags_found"] = lookup.isin(fl.index)
    for c in ("has_epoch_astrometry", "has_epoch_rv", "has_epoch_photometry"):
        out[c] = lookup.map(fl[c].astype(str).str.lower().map({"true": True, "false": False}))
    # A host with no neighbourhood match but flags under its DR3 ID: adopt that ID, but flag it
    adopt = out.dr4_source_id.isna() & out.flags_found
    out.loc[adopt, "dr4_source_id"] = out.loc[adopt, "dr3_source_id"]
    out["dr4_id_source"] = "dr3_neighbourhood"
    out.loc[adopt, "dr4_id_source"] = "same as DR3 (no neighbourhood match; found in all_source_flags)"
    out.loc[out.dr4_source_id.isna(), "dr4_id_source"] = "UNRESOLVED"
    out["retrieval_type"] = out.bright_source.map({True: "EPOCH_ASTROMETRY_BRIGHT", False: "EPOCH_ASTROMETRY"})
    out.loc[out.dr4_source_id.isna(), "retrieval_type"] = ""

    out.to_csv(tdir / "dr4_targets.csv", index=False)

    try:
        commit = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True,
                                text=True).stdout.strip()
    except Exception:
        commit = None
    summary = dict(
        n_companions=int(len(rec)), n_hosts=int(len(hosts)),
        dr4_resolved=int(out.dr4_source_id.notna().sum()),
        dr4_id_differs_from_dr3=int(out.dr4_id_differs.sum()),
        multiple_probable_matches=int((out.xm_n_probable > 1).sum()),
        unresolved=int(out.dr4_source_id.isna().sum()),
        bright_source=int(out.bright_source.sum()),
        has_epoch_astrometry=int((out.has_epoch_astrometry == True).sum()),
        no_epoch_astrometry=int((out.has_epoch_astrometry == False).sum()),
        has_epoch_rv=int((out.has_epoch_rv == True).sum()),
    )
    manifest_path = root / "MANIFEST.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
    manifest["tap_targets"] = dict(
        run_utc=now(), script=str(Path(__file__).resolve()), archive=TAP,
        census=str(census_path), census_sha256=sha256(census_path.read_bytes()), repo_commit=commit,
        selection="census_table.csv rows with recoverable == True, grouped by hostname",
        outputs=["targets/recoverable_hosts.csv", "targets/dr4_targets.csv", "targets/tap/"],
        summary=summary)
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main(*sys.argv[1:3])
