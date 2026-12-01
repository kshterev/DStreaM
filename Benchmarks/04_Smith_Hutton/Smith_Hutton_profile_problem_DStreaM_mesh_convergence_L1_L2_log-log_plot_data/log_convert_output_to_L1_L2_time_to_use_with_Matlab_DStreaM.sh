#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Copyright (c) 2025 Kiril St. Shterev
# Reference: https://doi.org/10.3390/math14030389
set -euo pipefail

# Convert a DStreaM log into per-range files.
# Input example (one line):
#   range=1, <e1> <e2> <e3> ... hx = <h>, ... Iter = <N>, ... time=<t>s
# Output per range r:
#   <e1> <e2> <e3> <t> <h> <Iter>
#
# Usage:
#   ./log_convert_output_to_L1_L2_time_to_use_with_Matlab_DStreaM.sh [logfile] [Rmax]
#
# Defaults:
#   logfile = log_UT_Common_1e-8_no_area
#   Rmax    = 5

logfile="${1:-log_UT_Common_1e-8_no_area}"
Rmax="${2:-5}"

for r in $(seq 1 "$Rmax"); do
  out="${logfile}_R${r}"

  # Keep tmp files (useful for debugging/inspection)
  tmp_sel="${out}.tmp_selected"
  tmp_out="${out}.tmp_out"

  # Select lines for this range. Accept both 'range=1,' and 'range=1' tokens.
  if ! grep -E "(^|[[:space:]])range=${r}(,|[[:space:]]|$)" "$logfile" > "$tmp_sel"; then
    echo "No lines for range=${r} in ${logfile} (skipping)" >&2
    continue
  fi

  awk '
    function clean_num(s) { gsub(/,/, "", s); return s }
    {
      err1=err2=err3=""; time=""; hx=""; iter="";

      # Format A: "range=r," then three numbers
      if($1 ~ /^range=[0-9]+,?$/){
        err1=$2; err2=$3; err3=$4;
      }

      # Format B (older): "elements <N> <err1> <err2> <err3>"
      for(i=1;i<=NF;i++){
        if($i=="elements"){
          err1=$(i+2); err2=$(i+3); err3=$(i+4);
          break;
        }
      }

      # hx can appear as: "hx = 0.1," or "hx=0.1,".
      for(i=1;i<=NF;i++){
        if($i=="hx" && (i+2)<=NF){
          hx=$(i+2);
          break;
        }
        if($i ~ /^hx=/){
          hx=$i;
          sub(/^hx=/, "", hx);
          break;
        }
      }
      hx=clean_num(hx);

      # Iter can appear as: "Iter = 4," or "Iter=4,"
      for(i=1;i<=NF;i++){
        if($i=="Iter" && (i+2)<=NF){
          iter=$(i+2);
          gsub(/[^0-9]/, "", iter);
          break;
        }
        if($i ~ /^Iter=/){
          iter=$i;
          sub(/^Iter=/, "", iter);
          gsub(/[^0-9]/, "", iter);
          break;
        }
      }

      # time appears as: time=<value>s
      for(i=1;i<=NF;i++){
        if($i ~ /^time=/){
          time=$i;
          sub(/^time=/, "", time);
          sub(/s$/, "", time);
          time=clean_num(time);
          break;
        }
      }

      if(err1!="" && err2!="" && err3!="" && time!="" && iter!=""){
        if(hx!="") print err1, err2, err3, time, hx, iter;
        else       print err1, err2, err3, time, iter;
      }
    }
  ' "$tmp_sel" > "$tmp_out"

  cp "$tmp_out" "$out"
  echo "Wrote $out" >&2

  # If you want to keep the tmp files, comment out the next line.
  rm -f "$tmp_sel" "$tmp_out"

done
