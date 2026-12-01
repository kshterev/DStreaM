#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
from pathlib import Path
import argparse, shutil, subprocess, tempfile

root = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser(description="Run one published benchmark without overwriting reference files.")
p.add_argument("case", type=Path)
a = p.parse_args()
case = a.case.resolve()
if not (case / "InputData.txt").is_file():
    p.error("case must contain InputData.txt")
if "DStreaM_unstructured" in case.name:
    solver, binary = "DStreaM_Unstructured", "UT_release"
elif "_TVD" in case.name:
    solver, binary = "FVM", "TVD_release"
else:
    solver, binary = "DStreaM_Cartesian", "UT_release"
exe = root / "Codes" / solver / binary
if not exe.is_file():
    p.error(f"build first: make -C {exe.parent}")
runs = root / "runs"; runs.mkdir(exist_ok=True)
work = Path(tempfile.mkdtemp(prefix=case.name + "-", dir=runs))
shutil.copy2(case / "InputData.txt", work)
for mesh in case.glob("*.msh"):
    shutil.copy2(mesh, work)
if solver == "DStreaM_Unstructured" and not list(work.glob("*.msh")):
    p.error("no meshes found; extract the benchmark release asset first")
print(f"Running in {work}", flush=True)
with (work / "run.log").open("w") as log:
    subprocess.run([str(exe)], cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True)
print(f"Results and log: {work}")
