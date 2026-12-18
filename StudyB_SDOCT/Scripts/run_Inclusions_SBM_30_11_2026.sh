#!/bin/zsh
# One fresh MATLAB per SBM inclusion run (17-12-2026); skips finished runs.
L="${JBO_DATA:?set JBO_DATA}/SD-OCT-1310nm"
OUT="$L/Results/Inclusions_30-11-2026_SBM"; LOG="$OUT/log.txt"
mkdir -p "$OUT"
for s in ${JBO_RAW_SDOCT:?set JBO_RAW_SDOCT}/I[NE]06en10_SBM_*_r[12].bin; do
  n=$(basename "$s" .bin)
  [[ -n "$1" && "$n" != ${~1} ]] && continue
  [[ -f "$OUT/$n/Results_SBM.mat" ]] && continue
  echo "=== $n $(date +%H:%M:%S)" >> "$LOG"
  /Applications/MATLAB_R2026a.app/bin/matlab -batch "ExpName='$n'; cd('$L/Scripts'); Process_Run_Inclusions_SBM_30_11_2026" >> "$LOG" 2>&1 || echo "FAILED $n" >> "$LOG"
done
echo "ALL DONE $(date +%H:%M:%S)" >> "$LOG"
