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
# python3 log_timing_median_from_logs_u.py "log_UI_Common_1e-8_run_*" --round 3 --latex
# Or for your rC files:
# python3 log_timing_median_from_logs_u.py "log_UI_Common_1e-8_rC_*" --round 3 --latex

# Matches your lines:
# rC_1.Nx_31.Ny_31 ... time=0.002933315000s
RE_RC_TIME = re.compile(
    r"""^\s*
        rC[_=]?\s*(\d+)      # R
        \s*\.?               # optional dot after R (your case uses '.')
        .*?
        \btime\s*=\s*
        ([0-9]*\.?[0-9]+(?:[eE][+\-]?\d+)?)  # time
        \s*s?\s*$
    """,
    re.IGNORECASE | re.VERBOSE,
)

# Legacy fallback:
# range=1 ... time=0.00123
RE_RANGE_TIME = re.compile(
    r"""\brange\s*=\s*(\d+).*?\btime\s*=\s*([0-9]*\.?[0-9]+(?:[eE][+\-]?\d+)?)""",
    re.IGNORECASE,
)

def sample_std(x, mean_x):
    n = len(x)
    if n < 2:
        return 0.0
    s2 = sum((xi - mean_x) ** 2 for xi in x) / (n - 1)
    return math.sqrt(s2)

def binned_mode(x, decimals):
    """
    Mode of rounded values. If multiple modes tie, return the smallest value
    (matches MATLAB unique()+accumarray behavior with sorted uniques).
    """
    xr = [round(v, decimals) for v in x]
    c = Counter(xr)
    max_count = max(c.values())
    mode_vals = [v for v, cnt in c.items() if cnt == max_count]
    return min(mode_vals), max_count

def parse_logs(pattern):
    files = sorted(glob.glob(pattern))
    if not files:
        raise FileNotFoundError(f"No files matched pattern: {pattern}")

    times = defaultdict(list)

    for fn in files:
        with open(fn, "r", errors="ignore") as f:
            for line in f:
                m = RE_RC_TIME.search(line) or RE_RANGE_TIME.search(line)
                if m:
                    R = int(m.group(1))
                    t = float(m.group(2))
                    times[R].append(t)

    if not times:
        # Debug preview
        with open(files[0], "r", errors="ignore") as f:
            preview = "".join([next(f, "") for _ in range(5)])
        raise RuntimeError(
            "No (R,time) pairs were found in the matched files.\n"
            "Expected patterns like 'rC_1.Nx_... time=0.00123s' or 'range=1 ... time=0.00123'.\n"
            f"First lines of {files[0]}:\n{preview}"
        )

    return times

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pattern", nargs="?", default="log_UI_Common_1e-8_run_*",
                    help="Glob pattern for log files (default: log_UI_Common_1e-8_run_*)")
    ap.add_argument("--round", type=int, default=7,
                    help="Decimal places for binned mode (default: 7)")
    ap.add_argument("--latex", action="store_true",
                    help="Print LaTeX rows for R and median_s (paper-friendly)")
    args = ap.parse_args()

    times = parse_logs(args.pattern)

    # Print header similar to MATLAB
    header = (
        f"{'R':>3} {'nRuns':>7} {'mode_time_s':>13} {'mode_count':>11} "
        f"{'median_s':>13} {'mean_s':>13} {'std_s':>13} {'min_s':>13} {'max_s':>13}"
    )
    print(header)
    print("-" * len(header))

    rows = []
    for R in sorted(times.keys()):
        t = times[R]
        n = len(t)

        med = median(t)
        mean = sum(t) / n
        std = sample_std(t, mean)
        mn = min(t)
        mx = max(t)

        mode_val, mode_cnt = binned_mode(t, args.round)

        rows.append((R, n, mode_val, mode_cnt, med, mean, std, mn, mx))

        print(f"{R:3d} {n:7d} {mode_val:13.7g} {mode_cnt:11d} "
              f"{med:13.9g} {mean:13.9g} {std:13.9g} {mn:13.9g} {mx:13.9g}")

    if args.latex:
        print("\nLaTeX rows (R & median_s):")
        for R, n, mode_val, mode_cnt, med, mean, std, mn, mx in rows:
            # 3 significant digits is typical for your paper table
            print(f"{R} & {med:.3g} \\\\")

if __name__ == "__main__":
    main()
