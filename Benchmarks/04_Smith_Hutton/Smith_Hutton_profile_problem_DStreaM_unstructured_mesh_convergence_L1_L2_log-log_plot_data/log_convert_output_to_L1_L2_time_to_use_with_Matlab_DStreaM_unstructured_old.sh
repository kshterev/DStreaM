#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Copyright (c) 2025 Kiril St. Shterev
# Reference: https://doi.org/10.3390/math14030389
set -euo pipefail

# Convert a DStreaM-style log into per-rC files with 4 numeric columns:
#   (3 numbers after "elements <N>") + time (from time=...s)
#
# Usage:
#   ./log_convert_output_to_L1_L2_time_to_use_with_Matlab_DStreaM_unstructured.sh [logfile] [Rmax]
#
# Default matches your current workflow:
#   logfile = log_UT_Common_1e-8
#   Rmax    = 5
#
# Output files:
#   <logfile>_no_area_R1 ... <logfile>_no_area_R<Rmax>

logfile="${1:-log_UT_Common_1e-8}"
Rmax="${2:-5}"

for i in $(seq 1 "$Rmax"); do
  out="${logfile}_no_area_R${i}"

  if ! grep -q "rC_${i}" "$logfile"; then
    echo "No lines for rC_${i} in $logfile (skipping)" >&2
    continue
  fi

  grep -w "rC_${i}" "$logfile" | awk '
  {
    err1=err2=err3="";
    time="";

    # 3 columns immediately after: "elements <N>"
    for(i=1;i<=NF;i++){
      if($i=="elements"){
        err1=$(i+2); err2=$(i+3); err3=$(i+4);
        break;
      }
    }

    # time from: time=<value>s
    for(i=1;i<=NF;i++){
      if($i ~ /^time=/){
        time=$i;
        sub(/^time=/, "", time);
        sub(/s$/, "", time);
        break;
      }
    }

    if(err1!="" && err2!="" && err3!="" && time!=""){
      print err1, err2, err3, time;
    }
  }' > "$out"

  echo "Wrote $out" >&2
done
