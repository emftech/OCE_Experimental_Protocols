#!/bin/zsh
# Needle-shadow cleaning pass (Clean_NeedleShadow_25_11_2026.m) for all
# processed 25-11-2026 runs: one fresh headless MATLAB per run, sequential.
# Skips runs already cleaned (cleaned en face video present + Originals/).
ROOT="${JBO_DATA:?set JBO_DATA}/Experiments with SS-OCT 1300 nm (Twin OCT)"
RES="$ROOT/2026-11-25_MB_Multimeridian_Experiments/Results"
MATLAB=/Applications/MATLAB_R2026a.app/bin/matlab
LOG="$RES/clean_pass_log.txt"
cd "$ROOT/2026-11-25_MB_Multimeridian_Experiments/Scripts" || exit 1
for d in "$RES"/Q*/PC_QH_*; do
  n="${d##*/}"
  if [ -f "$d/Originals/Results_MMB.mat" ] && [ -f "$d/Video_EnFace_noDF_vs_DF.mp4" ] && [ "$FORCE" != "1" ]; then continue; fi
  echo "=== $(date '+%H:%M:%S') $n" | tee -a "$LOG"
  "$MATLAB" -batch "MakeVideos=true; OnlyNames={'$n'}; Clean_NeedleShadow_25_11_2026" 2>&1 | grep -E "cleaned in|FAILED|rror| at " | tee -a "$LOG"
done
echo "=== $(date '+%H:%M:%S') CLEAN PASS FINISHED" | tee -a "$LOG"
