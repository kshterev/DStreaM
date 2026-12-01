#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Build separately, then run all four base cases per selected solver."""
import argparse, math, re, shutil, subprocess, tempfile
from pathlib import Path
root = Path(__file__).resolve().parents[1]
solvers = {'DStreaM_Cartesian': ('_DStreaM','UT_release',5), 'DStreaM_Unstructured': ('_DStreaM_unstructured','UT_release',5), 'FVM': ('_TVD','TVD_release',4)}
p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--solver', choices=solvers, required=True)
p.add_argument('--output', type=Path, default=root/'runs'/'verification')
a=p.parse_args(); suffix,binary,count=solvers[a.solver]; exe=root/'Codes'/a.solver/binary
cases=sorted(d for d in (root/'Benchmarks').glob('*/*') if d.is_dir() and d.name.endswith(suffix))
assert len(cases)==4, cases
for case in cases:
    a.output.mkdir(parents=True,exist_ok=True)
    work=Path(tempfile.mkdtemp(prefix=case.name+'-',dir=a.output))
    shutil.copy2(case/'InputData.txt',work)
    for mesh in case.glob('*.msh'): shutil.copy2(mesh,work)
    if a.solver=='DStreaM_Unstructured' and len(list(work.glob('*.msh')))!=count:
        raise RuntimeError(f'Missing base meshes: {case}')
    with (work/'run.log').open('w') as log:
        subprocess.run([str(exe)],cwd=work,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=180)
    fields=sorted(work.glob('fi.rC_*.txt'))
    if len(fields)!=count: raise RuntimeError(f'{case}: expected {count} fields, found {len(fields)}')
    for f in fields:
        vals=[float(v) for v in f.read_text().split()]
        if not vals or not all(math.isfinite(v) for v in vals): raise RuntimeError(f'Empty/nonfinite field: {f}')
    log=(work/'run.log').read_text()
    if 'WARNING: Invalid DStreaM denominator' in log: raise RuntimeError(f'Invalid denominator: {work}')
    print(f'{case.name}: {count} finite fields; logs at {work}',flush=True)
    for line in log.splitlines():
        if 'Iter =' in line: print(line)
print('PASS: base-case execution and finite-field checks (not a proof of convergence or accuracy).')
