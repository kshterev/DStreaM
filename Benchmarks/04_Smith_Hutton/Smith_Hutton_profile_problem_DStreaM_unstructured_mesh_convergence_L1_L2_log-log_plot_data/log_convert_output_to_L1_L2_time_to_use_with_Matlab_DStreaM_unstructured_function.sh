#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Copyright (c) 2025 Kiril St. Shterev
# Reference: https://doi.org/10.3390/math14030389
set -euo pipefail

# Usage: ./convert_file1_to_file2.sh [input] [output]
in_file="${1:-file1}"
out_file="${2:-file2}"

awk '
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
}
' "$in_file" > "$out_file"

