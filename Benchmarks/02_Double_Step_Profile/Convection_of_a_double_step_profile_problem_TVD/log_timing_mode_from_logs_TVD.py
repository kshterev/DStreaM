#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2025 Kiril St. Shterev
# Reference: https://doi.org/10.3390/math14030389
import argparse
import glob
import math
import re
from collections import Counter, defaultdict
from statistics import median

# Use it
# python3 log_timing_mode_from_logs_TVD.py "log_e-8_run_*" --round 7
# Or port to Latex
# python3 log_timing_mode_from_logs_TVD.py "log_e-8_run_*" --round 7 --latex


# Example line (yours):
# Upwind    ... Iter = 24, r_fi_max = ... time=0.000022662000s
RE_TIME = re.compile(
    r"time\s*=\s*([0-9]*\.?[0-9]+(?:[eE][+\-]?\d+)?)\s*s",
    re.IGNORECASE,
)

def sample_std(x):
    """MATLAB-like std(x) with N-1 in denominator (sample std)."""
    n = len(x)
    if n < 2:
        return 0.0
    m = sum(x) / n
    return math.sqrt(sum((xi - m) ** 2 for xi in x) / (n - 1))

def binned_mode(x, decimals):
    """
    Mode of rounded values. If multiple tie, return the smallest value.
    """
    xr = [round(v, decimals) for v in x]
    c = Counter(xr)
    max_count = max(c.values())
    mode_vals = [v for v, cnt in c.items() if cnt == max_count]
    return min(mode_vals), max_count

def parse_scheme_times(pattern):
    files = sorted(glob.glob(pattern))
    if not files:
        raise FileNotFoundError(f"No files matched pattern: {pattern}")

    times = defaultdict(list)

    for fn in files:
        with open(fn, "r", errors="ignore") as f:
            for line in f:
                if "time=" not in line:
                    continue
                if line.lstrip().startswith("area_"):  # skip your area_* lines
                    continue

                # scheme name assumed to be the first token
                parts = line.strip().split()
                if not parts:
                    continue
                scheme = parts[0]

                m = RE_TIME.search(line)
                if m:
                    times[scheme].append(float(m.group(1)))

    if not times:
        with open(files[0], "r", errors="ignore") as f:
            preview = "".join([next(f, "") for _ in range(5)])
        raise RuntimeError(
            "No (scheme,time) pairs were found.\n"
            f"First lines of {files[0]}:\n{preview}"
        )

    return times

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pattern", nargs="?", default="log_e-8_run_*",
                    help="Glob pattern (default: log_e-8_run_*)")
    ap.add_argument("--round", type=int, default=7,
                    help="Decimal places for binned mode (default: 7)")
    ap.add_argument("--latex", action="store_true",
                    help="Print LaTeX rows: Scheme & median \\\\ (3 sig digits)")
    args = ap.parse_args()

    times = parse_scheme_times(args.pattern)

    # Print MATLAB-like table header
    header = (
        f"{'Scheme':<10} {'nRuns':>7} {'mode_time_s':>13} {'mode_count':>11} "
        f"{'median_s':>13} {'mean_s':>13} {'std_s':>13} {'min_s':>13} {'max_s':>13}"
    )
    print(header)
    print("-" * len(header))

    rows = []
    for scheme in sorted(times.keys()):
        t = times[scheme]
        n = len(t)
        mean = sum(t) / n
        std = sample_std(t)
        med = median(t)
        mn = min(t)
        mx = max(t)
        mode_val, mode_cnt = binned_mode(t, args.round)

        rows.append((scheme, n, mode_val, mode_cnt, med, mean, std, mn, mx))

        print(f"{scheme:<10} {n:7d} {mode_val:13.7g} {mode_cnt:11d} "
              f"{med:13.9g} {mean:13.9g} {std:13.9g} {mn:13.9g} {mx:13.9g}")

    if args.latex:
        print("\nLaTeX rows (Scheme & median_s, 3 sig digits):")
        for scheme, n, mode_val, mode_cnt, med, mean, std, mn, mx in rows:
            print(f"{scheme} & {med:.3g} \\\\")

if __name__ == "__main__":
    main()
