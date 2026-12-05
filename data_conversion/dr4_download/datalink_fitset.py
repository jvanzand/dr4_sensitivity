"""DataLink download of DR4 epoch astrometry, one source per request, for the fit-set
systems still missing a derived file (targets/datalink_todo.txt: "DR3 id  DR4 id" per line,
from flathub_complete_fitset.py). Judah, 2026-12-03.

Per source: POST https://gea.esac.esa.int/data-server/data with RETRIEVAL_TYPE=EPOCH_ASTROMETRY,
DATA_STRUCTURE=DATAMODEL_GAIA, FORMAT=votable (the product data_converter.gaia_data_converter
reads; batched requests were reset by the server on 2026-12-02, single ones took ~63 s).
Logged in with GAIA_USER / GAIA_PASSWORD from the environment (never written anywhere).
The zip is kept as raw/datalink_fitset/<DR4 id>.zip with a receipt <DR4 id>.json, and the
source is converted to derived/<DR3 id>.csv. Sources with a derived file or a COMPLETED/NODATA
receipt are skipped, so a rerun resumes. --workers N requests in parallel (default 3).

Usage: python -I datalink_fitset.py ROOT REPO [--workers 3] [--limit N]
"""
import hashlib
import json
import os
import sys
import threading
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import requests

BASE = "https://gea.esac.esa.int"
DATA = BASE + "/data-server/data"
_local = threading.local()


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def log(msg):
    print(f"[{now()}] {msg}", flush=True)


def session():
    s = requests.Session()
    creds = {"username": os.environ["GAIA_USER"], "password": os.environ["GAIA_PASSWORD"]}
    r = s.post(BASE + "/tap-server/login", data=creds, timeout=120)
    if r.status_code not in (200, 302, 303):
        raise RuntimeError(f"login failed: HTTP {r.status_code}")
    try:
        s.post(BASE + "/data-server/login", data=creds, timeout=120, allow_redirects=False)
    except requests.RequestException:
        pass
    return s


def sess():
    if not hasattr(_local, "s"):
        _local.s = session()
    return _local.s


def one(root, dc, dr3, dr4, tries=6):
    out = root / "raw" / "datalink_fitset"
    zpath, rec = out / f"{dr4}.zip", out / f"{dr4}.json"
    csv = root / "derived" / f"{dr3}.csv"
    if csv.exists():
        return "have"
    if rec.exists() and json.loads(rec.read_text()).get("status") == "NODATA":
        return "nodata"
    params = dict(ID=str(dr4), RETRIEVAL_TYPE="EPOCH_ASTROMETRY", RELEASE="Gaia DR4", DATA_STRUCTURE="DATAMODEL_GAIA",
                  FORMAT="votable", VALID_DATA="false", USE_ZIP_ALWAYS="true")
    meta = dict(dr3_source_id=dr3, dr4_source_id=dr4, params=params, submitted=now())
    delay = 30
    for k in range(tries):
        t0 = time.monotonic()
        try:
            tmp = zpath.with_suffix(".part")
            with sess().post(DATA, data=params, stream=True, timeout=(60, 1800)) as r:
                if r.status_code != 200:
                    raise RuntimeError(f"HTTP {r.status_code}: {r.text[:200]}")
                with open(tmp, "wb") as f:
                    for c in r.iter_content(1 << 20):
                        f.write(c)
            with zipfile.ZipFile(tmp) as z:
                names = [n for n in z.namelist() if n.lower().endswith((".xml", ".vot", ".votable"))]
                tmp.replace(zpath)
                meta.update(elapsed_s=round(time.monotonic() - t0, 1), bytes=zpath.stat().st_size,
                            sha256=hashlib.sha256(zpath.read_bytes()).hexdigest(), files=names)
                if not names:
                    meta.update(status="NODATA", completed=now())
                    rec.write_text(json.dumps(meta, indent=1) + "\n")
                    log(f"{dr3}: no epoch astrometry returned")
                    return "nodata"
                ext = out / "files" / str(dr4)
                ext.mkdir(parents=True, exist_ok=True)
                z.extract(names[0], ext)
            dc.gaia_data_converter(int(dr4), outfile=str(csv), infile=str(ext / names[0]))
            meta.update(status="COMPLETED", completed=now(), ccd_rows=sum(1 for _ in open(csv)) - 1)
            rec.write_text(json.dumps(meta, indent=1) + "\n")
            log(f"{dr3}: {meta['ccd_rows']} CCD rows, {meta['elapsed_s']:.0f} s")
            return "ok"
        except Exception as e:
            log(f"{dr3}: attempt {k + 1}/{tries} failed ({str(e)[:160]}); retry in {delay} s")
            time.sleep(delay)
            delay = min(2*delay, 600)
            if k == 2:
                _local.s = session()
    meta.update(status="FAILED", failed=now())
    rec.write_text(json.dumps(meta, indent=1) + "\n")
    return "failed"


def main():
    args = sys.argv[1:]
    workers, limit = 3, None
    if "--workers" in args:
        j = args.index("--workers"); workers = int(args[j + 1]); del args[j:j + 2]
    if "--limit" in args:
        j = args.index("--limit"); limit = int(args[j + 1]); del args[j:j + 2]
    root, repo = Path(args[0]), Path(args[1])
    sys.path.insert(0, str(repo / "data_conversion"))
    import data_converter as dc
    (root / "raw" / "datalink_fitset" / "files").mkdir(parents=True, exist_ok=True)
    todo = [l.split() for l in (root / "targets" / "datalink_todo.txt").read_text().splitlines() if l.strip()]
    todo = todo[:limit] if limit else todo
    log(f"DataLink: {len(todo)} sources, {workers} at a time")
    with ThreadPoolExecutor(workers) as ex:
        res = list(ex.map(lambda x: one(root, dc, *x), todo))
    summary = {k: res.count(k) for k in set(res)}
    log(f"done: {summary}")
    (root / "raw" / "datalink_fitset" / "SUMMARY.json").write_text(json.dumps(dict(finished=now(), **summary), indent=1) + "\n")


if __name__ == "__main__":
    main()
