#!/bin/zsh
# One fresh matlab -batch per run (long MATLAB jobs started by Claude died
# silently in the past). Skips runs whose Results folder already has a
# .mat file. Usage: run_30_11_2026_SDOCT.sh [group-filter-regex]
L="${JBO_DATA:?set JBO_DATA}/SD-OCT-1310nm"
R="$L/Results/Testing_30-11-2026"
MATLAB=/Applications/MATLAB_R2026a.app/bin/matlab
LOG="$R/run_log_30_11_2026.txt"
FILTER="${1:-.}"
tail -n +2 "$R/RunList_30_11_2026.csv" | grep -E "$FILTER" | while IFS=, read name kind group fexc vpp src; do
  out="$R/$group/$name"
  if [ -f "$out/Results_MMB.mat" ] || [ -f "$out/Results_SBM.mat" ]; then echo "SKIP $name (done)" >> "$LOG"; continue; fi
  echo "START $name $(date '+%H:%M:%S')" >> "$LOG"
  "$MATLAB" -batch "ExpName='$name'; Kind='$kind'; Group='$group'; f_exc=$fexc; cd('$L/Scripts'); Process_Run_30_11_2026_SDOCT" >> "$R/matlab_${name}.log" 2>&1
  echo "END $name rc=$? $(date '+%H:%M:%S')" >> "$LOG"
done
echo "ALL FINISHED $(date '+%H:%M:%S')" >> "$LOG"
