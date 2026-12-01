#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Generate separate data archives from the verified original publication ZIP."""
import argparse, csv, gzip, hashlib, zipfile
from pathlib import Path
root = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser(description=__doc__)
p.add_argument("original_zip", type=Path)
p.add_argument("--output", type=Path, default=root / "release-assets")
a = p.parse_args()
md5=hashlib.md5()
with a.original_zip.open("rb") as f:
    for chunk in iter(lambda: f.read(1024*1024), b""): md5.update(chunk)
if md5.hexdigest() != "4da4b269ed3471aa3b08880fbcfb3dab":
    raise SystemExit("Original archive MD5 mismatch")
a.output.mkdir(parents=True, exist_ok=True)
manifest = root / "Documentation/original_manifest.csv"
packed = manifest.with_suffix(".csv.gz")
with (gzip.open(packed, "rt", newline="", encoding="utf-8") if packed.is_file() else manifest.open(newline="", encoding="utf-8")) as f:
    rows = [r for r in csv.DictReader(f) if r["action"] == "release-asset"]
with zipfile.ZipFile(a.original_zip) as source:
    for asset in sorted({r["release_asset"] for r in rows}):
        target = a.output / asset
        with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED, compresslevel=1) as dest:
            for r in rows:
                if r["release_asset"] != asset: continue
                data = source.read(r["original_path"])
                if hashlib.sha256(data).hexdigest() != r["sha256"]: raise RuntimeError(r["original_path"])
                dest.writestr(r["destination"], data)
            dest.writestr("LICENSE-CC-BY-4.0.md", (root / "LICENSE-CC-BY-4.0.md").read_bytes())
        print(target, target.stat().st_size, flush=True)
