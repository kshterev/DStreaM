#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2025 Kiril St. Shterev
# Reference: https://doi.org/10.3390/math14030389
"""
plot_convergence_from_logs.py

Parse CFD log files and produce log-log convergence plots (L1 and L2 vs h).

Supports (typical) line formats:

1) DStreaM structured (Cartesian), e.g.
   range=3, 6.04305e-02 1.57188e-01 6.48148e-01 ... hx = 0.0666667, ... time=...

2) DStreaM unstructured, e.g.
   rC_3.Nx_41.Ny_41 ... 9.29732e-03 2.23813e-02 1.30914e-01 ... hx = 0.025, ... time=...

3) TVD/Upwind, e.g.
   QUICK  1.15621e-02 2.84009e-02 2.05728e-01 ... hx = 0.025, ... time=...

Notes:
- If a line contains "..." (MATLAB-style truncation), parsing may fail.
  Use the original raw logs (recommended).
- If 'hx=' is missing, the script tries a fallback: the last float before 'Iter'.

Usage examples:
  python3 plot_convergence_from_logs.py \
      --ui "/path/to/UI/**/log_UI_Common_1e-8_run_*" \
      --ut "/path/to/UT/**/log_UT_Common_1e-8_run_*" \
      --tvd "/path/to/TVD/**/log_e-8_run_*" \
      --outdir plots --invert-x

"""
import argparse
import glob
import math
import os
import re
from collections import defaultdict
from statistics import median
from typing import Dict, List, Tuple

import matplotlib.pyplot as plt


# -------- regex helpers --------
RE_FLOAT = r"[0-9]*\.?[0-9]+(?:[eE][+\-]?\d+)?"

# DStreaM structured
RE_UI = re.compile(
    rf"""
    ^\s*range\s*=\s*(\d+)\s*,\s*
    ({RE_FLOAT})\s+({RE_FLOAT})\s+({RE_FLOAT})
    .*?
    (?:\bhx\s*=\s*({RE_FLOAT})|\bNx\s*=\s*(\d+))
    .*?
    \bIter\s*=\s*(\d+)
    """,
    re.IGNORECASE | re.VERBOSE,
)

# DStreaM unstructured
RE_UT = re.compile(
    rf"""
    ^\s*rC[_=]?(\d+)\.Nx_(\d+)\.Ny_(\d+)
    .*?
    ({RE_FLOAT})\s+({RE_FLOAT})\s+({RE_FLOAT})
    .*?
    (?:\bhx\s*=\s*({RE_FLOAT})|\bNx\s*=\s*(\d+))
    .*?
    \bIter\s*=\s*(\d+)
    """,
    re.IGNORECASE | re.VERBOSE,
)

# TVD/Upwind: first token is scheme
RE_TVD = re.compile(
    rf"""
    ^\s*([A-Za-z][A-Za-z0-9_\-]*)\s+
    ({RE_FLOAT})\s+({RE_FLOAT})\s+({RE_FLOAT})
    .*?
    (?:\bhx\s*=\s*({RE_FLOAT})|\bNx\s*=\s*(\d+))
    .*?
    \bIter\s*=\s*(\d+)
    """,
    re.IGNORECASE | re.VERBOSE,
)

# Fallback: last float before "Iter"
RE_FALLBACK_H = re.compile(rf"({RE_FLOAT})\s*,\s*Iter\s*=" , re.IGNORECASE)


def _h_from_tokens(hx_str: str, Nx_str: str) -> float:
    """
    Prefer hx if available. If not, approximate h ~ 1/(Nx-1).
    This Nx->h conversion assumes unit length; adjust if needed.
    """
    if hx_str:
        return float(hx_str)
    if Nx_str:
        Nx = int(Nx_str)
        if Nx > 1:
            return 1.0 / (Nx - 1)
    return float("nan")


def _fallback_h(line: str) -> float:
    m = RE_FALLBACK_H.search(line)
    if m:
        return float(m.group(1))
    return float("nan")


def _add_point(store: Dict[str, Dict[float, List[float]]], key: str, h: float, val: float):
    if not (h > 0.0 and math.isfinite(h) and math.isfinite(val)):
        return
    store.setdefault(key, {}).setdefault(h, []).append(val)


def _medianize(store: Dict[str, Dict[float, List[float]]]) -> Dict[str, Tuple[List[float], List[float]]]:
    """
    Convert {method: {h: [vals...]}} to {method: (hs_sorted, median_vals_sorted)}.
    """
    out = {}
    for method, hmap in store.items():
        hs = sorted(hmap.keys(), reverse=True)  # start coarse -> fine (h large -> small)
        out[method] = (hs, [median(hmap[h]) for h in hs])
    return out


def parse_files(patterns: List[str], parser_re: re.Pattern, kind: str) -> Tuple[dict, dict, dict]:
    """
    Returns three stores: L1, L2, Linf: {method: {h: [values...]}}
    """
    L1: Dict[str, Dict[float, List[float]]] = {}
    L2: Dict[str, Dict[float, List[float]]] = {}
    Linf: Dict[str, Dict[float, List[float]]] = {}

    files = []
    for pat in patterns:
        files.extend(glob.glob(pat, recursive=True))
    files = sorted(set(files))
    if not files:
        return L1, L2, Linf

    for fn in files:
        try:
            with open(fn, "r", errors="ignore") as f:
                for line in f:
                    if "..." in line:
                        # likely truncated; skip (or try minimal parsing)
                        continue
                    m = parser_re.search(line)
                    if not m:
                        continue

                    if kind == "ui":
                        R = int(m.group(1))
                        l1, l2, linf = float(m.group(2)), float(m.group(3)), float(m.group(4))
                        hx = m.group(5) or ""
                        Nx = m.group(6) or ""
                        h = _h_from_tokens(hx, Nx)
                        if not math.isfinite(h) or h <= 0:
                            h = _fallback_h(line)
                        method = f"DStreaM R{R}"
                    elif kind == "ut":
                        R = int(m.group(1))
                        l1, l2, linf = float(m.group(4)), float(m.group(5)), float(m.group(6))
                        hx = m.group(7) or ""
                        Nx = m.group(8) or ""
                        h = _h_from_tokens(hx, Nx)
                        if not math.isfinite(h) or h <= 0:
                            h = _fallback_h(line)
                        method = f"DStreaM R{R} (U)"
                    else:  # tvd
                        scheme = m.group(1)
                        l1, l2, linf = float(m.group(2)), float(m.group(3)), float(m.group(4))
                        hx = m.group(5) or ""
                        Nx = m.group(6) or ""
                        h = _h_from_tokens(hx, Nx)
                        if not math.isfinite(h) or h <= 0:
                            h = _fallback_h(line)
                        method = scheme

                    _add_point(L1, method, h, l1)
                    _add_point(L2, method, h, l2)
                    _add_point(Linf, method, h, linf)
        except OSError:
            continue

    return L1, L2, Linf


def fit_slope(hs: List[float], Es: List[float]) -> float:
    """
    Fit log(E) = a + p*log(h) using least squares. Returns p.
    """
    import numpy as np
    hs = np.array(hs, dtype=float)
    Es = np.array(Es, dtype=float)
    ok = (hs > 0) & (Es > 0) & np.isfinite(hs) & np.isfinite(Es)
    if ok.sum() < 2:
        return float("nan")
    p, a = np.polyfit(np.log(hs[ok]), np.log(Es[ok]), 1)
    return float(p)


def plot_metric(metric_name: str, data: Dict[str, Tuple[List[float], List[float]]], outpath: str, invert_x: bool):
    plt.figure(figsize=(8.0, 5.8), dpi=200)
    for method, (hs, Es) in sorted(data.items()):
        if len(hs) < 2:
            continue
        plt.loglog(hs, Es, marker="o", linewidth=1.6, label=f"{method} (p≈{fit_slope(hs, Es):.2f})")
    if invert_x:
        plt.gca().invert_xaxis()
    plt.grid(True, which="both")
    plt.xlabel("Mesh size h")
    plt.ylabel(metric_name)
    plt.title(f"Convergence: {metric_name} vs h")
    plt.legend(fontsize=8, ncol=2, frameon=True)
    plt.tight_layout()
    plt.savefig(outpath)
    plt.close()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ui", nargs="*", default=[], help="Glob(s) for DStreaM structured logs (recursive ** ok).")
    ap.add_argument("--ut", nargs="*", default=[], help="Glob(s) for DStreaM unstructured logs (recursive ** ok).")
    ap.add_argument("--tvd", nargs="*", default=[], help="Glob(s) for TVD/Upwind logs (recursive ** ok).")
    ap.add_argument("--outdir", default="plots", help="Output directory for figures.")
    ap.add_argument("--invert-x", action="store_true", help="Invert x-axis (coarse->fine left->right).")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    L1_all: Dict[str, Dict[float, List[float]]] = {}
    L2_all: Dict[str, Dict[float, List[float]]] = {}
    Linf_all: Dict[str, Dict[float, List[float]]] = {}

    # parse each group and merge
    for pats, rex, kind in [(args.ui, RE_UI, "ui"), (args.ut, RE_UT, "ut"), (args.tvd, RE_TVD, "tvd")]:
        if not pats:
            continue
        l1, l2, linf = parse_files(pats, rex, kind)
        for store_src, store_dst in [(l1, L1_all), (l2, L2_all), (linf, Linf_all)]:
            for k, v in store_src.items():
                store_dst.setdefault(k, {})
                for h, vals in v.items():
                    store_dst[k].setdefault(h, []).extend(vals)

    if not L2_all:
        print("No data parsed. If your logs contain '...' truncation, use the raw logs.")
        return

    L1_med = _medianize(L1_all)
    L2_med = _medianize(L2_all)

    plot_metric("L1 error", L1_med, os.path.join(args.outdir, "convergence_L1.png"), args.invert_x)
    plot_metric("L2 error", L2_med, os.path.join(args.outdir, "convergence_L2.png"), args.invert_x)

    print("Saved:")
    print("  ", os.path.join(args.outdir, "convergence_L1.png"))
    print("  ", os.path.join(args.outdir, "convergence_L2.png"))


if __name__ == "__main__":
    main()
