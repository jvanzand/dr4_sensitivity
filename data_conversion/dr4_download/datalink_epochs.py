"""DataLink download of DR4 epoch astrometry and epoch RVs for the recoverable census hosts.

Reads targets/dr4_targets.csv (tap_targets.py) and fetches, per retrieval type, batches of
DR4 source_ids from https://gea.esac.esa.int/data-server/data (logged in; credentials from
GAIA_USER / GAIA_PASSWORD, never written anywhere):
  EPOCH_ASTROMETRY             all hosts with has_epoch_astrometry (retrieval_type column)
  EPOCH_PARAMETERS_RVS_SINGLE  hosts with has_epoch_rv
Each batch is kept as raw/<TYPE>/batch_NNN.zip with a receipt batch_NNN.json (ids, time,
bytes, sha256, files) and unpacked into raw/<TYPE>/files/. A batch with a COMPLETED receipt
and the same ids is skipped, so rerunning resumes. Ends with a coverage check: every
requested id should have a file; missing ids are listed in raw/<TYPE>/missing.txt.

Usage: python -I datalink_epochs.py /path/to/dr4_epoch_astrometry [--batch 25] [--only TYPE]
"""
import hashlib
import json
import os
import re
import sys
import time
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests

BASE = "https://gea.esac.esa.int"
DATA = BASE + "/data-server/data"
RELEASE = "Gaia DR4"


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def sha_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def log(msg):
    print(f"[{now()}] {msg}", flush=True)


def session():
    s = requests.Session()
    creds = {"username": os.environ["GAIA_USER"], "password": os.environ["GAIA_PASSWORD"]}
    r = s.post(BASE + "/tap-server/login", data=creds, timeout=120)
    if r.status_code not in (200, 302, 303):
        raise RuntimeError(f"TAP login failed: HTTP {r.status_code}")
    try:
        r = s.post(BASE + "/data-server/login", data=creds, timeout=120, allow_redirects=False)
        log(f"logged in (TAP ok; data-server login HTTP {r.status_code})")
    except requests.RequestException as e:
        log(f"logged in (TAP ok; data-server login failed: {str(e)[:120]})")
    return s


def fetch(s, out, name, ids, rtype, tries=8):
    zpath, rec = out / f"{name}.zip", out / f"{name}.json"
    idstr = ",".join(str(int(i)) for i in ids)
    if zpath.exists() and rec.exists():
        m = json.loads(rec.read_text())
        if m.get("status") == "COMPLETED" and m.get("ids") == [int(i) for i in ids]:
            log(f"{rtype} {name}: done already ({m['files']} files)")
            return zpath
    meta = dict(retrieval_type=rtype, release=RELEASE, ids=[int(i) for i in ids], submitted=now(), status="RUNNING")
    params = dict(ID=idstr, RETRIEVAL_TYPE=rtype, RELEASE=RELEASE, DATA_STRUCTURE="INDIVIDUAL",
                  FORMAT="votable", VALID_DATA="false", USE_ZIP_ALWAYS="true")
    delay = 30
    for k in range(tries):
        t0 = time.monotonic()
        try:
            tmp = zpath.with_suffix(".zip.part")
            with s.post(DATA, data=params, stream=True, timeout=(60, 1800)) as r:
                if r.status_code != 200:
                    raise RuntimeError(f"HTTP {r.status_code}: {r.text[:300]}")
                with open(tmp, "wb") as f:
                    for c in r.iter_content(1 << 20):
                        f.write(c)
            with zipfile.ZipFile(tmp) as z:
                names = z.namelist()
            tmp.replace(zpath)
            meta.update(status="COMPLETED", completed=now(), elapsed_s=round(time.monotonic() - t0, 1),
                        files=len(names), bytes=zpath.stat().st_size, sha256=sha_file(zpath))
            rec.write_text(json.dumps(meta, indent=1) + "\n")
            log(f"{rtype} {name}: {len(ids)} ids -> {len(names)} files, {meta['bytes']/1e6:.1f} MB, {meta['elapsed_s']:.0f} s")
            return zpath
        except Exception as e:
            log(f"{rtype} {name}: attempt {k + 1}/{tries} failed ({str(e)[:200]}); retry in {delay} s")
            time.sleep(delay)
            delay = min(2*delay, 600)
            if k == 2:
                s.__dict__.update(session().__dict__)     # fresh login after repeated failures
    meta.update(status="FAILED", failed=now())
    rec.write_text(json.dumps(meta, indent=1) + "\n")
    raise RuntimeError(f"{rtype} {name}: gave up after {tries} attempts")


def main():
    args = sys.argv[1:]
    batch, only = 25, None
    if "--batch" in args:
        j = args.index("--batch"); batch = int(args[j + 1]); del args[j:j + 2]
    if "--only" in args:
        j = args.index("--only"); only = args[j + 1]; del args[j:j + 2]
    root = Path(args[0])
    t = pd.read_csv(root / "targets" / "dr4_targets.csv")
    jobs = {}
    for rtype, g in t[t.has_epoch_astrometry].groupby("retrieval_type"):
        jobs[rtype] = g.dr4_source_id.astype("int64").tolist()
    jobs["EPOCH_PARAMETERS_RVS_SINGLE"] = t[t.has_epoch_rv].dr4_source_id.astype("int64").tolist()
    if only:
        jobs = {only: jobs[only]}
    s = session()
    summary = {}
    for rtype, ids in jobs.items():
        out = root / "raw" / rtype
        files = out / "files"
        files.mkdir(parents=True, exist_ok=True)
        log(f"{rtype}: {len(ids)} ids in batches of {batch}")
        for b in range(0, len(ids), batch):
            z = fetch(s, out, f"batch_{b // batch:03d}", ids[b:b + batch], rtype)
            with zipfile.ZipFile(z) as zz:
                zz.extractall(files)
        got = {int(m.group(1)) for p in files.rglob("*") if (m := re.search(r"(\d{15,20})", p.name))}
        missing = sorted(set(ids) - got)
        (out / "missing.txt").write_text("".join(f"{i}\n" for i in missing))
        summary[rtype] = dict(requested=len(ids), with_file=len(set(ids) & got), missing=len(missing))
        log(f"{rtype}: {summary[rtype]}")
    (root / "raw" / "DOWNLOAD_SUMMARY.json").write_text(json.dumps(dict(finished=now(), **summary), indent=1) + "\n")


if __name__ == "__main__":
    main()
