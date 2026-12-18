#!/bin/zsh
# Video pass for the 25-11-2026 acquisitions: one fresh headless MATLAB per
# acquisition (sequential, one MATLAB at a time), so a MATLAB that gets shut
# down only costs that one file. Skips acquisitions whose last video exists.
# Rebuilds the deck at the end.
ROOT="${JBO_DATA:?set JBO_DATA}/Experiments with SS-OCT 1300 nm (Twin OCT)"
RES="$ROOT/2026-11-25_MB_Multimeridian_Experiments/Results"
MATLAB=/Applications/MATLAB_R2026a.app/bin/matlab
LOG="$RES/video_pass_log.txt"
cd "$ROOT/2026-11-25_MB_Multimeridian_Experiments/Scripts" || exit 1
for pass in 1 2; do
  for d in "$RES"/*/PC_QH_*; do   # Results/<grade>/<experiment>
    n="${d##*/}"
    [ -f "$d/Video_EnFace_noDF_vs_DF_Full.mp4" ] && continue
    echo "=== $(date '+%H:%M:%S') $n (pass $pass)" | tee -a "$LOG"
    "$MATLAB" -batch "MakeVideos=true; OnlyNames={'$n'}; Process_Experiments_25_11_2026" 2>&1 | grep -E "done in|FAILED|rror" | tee -a "$LOG"
  done
done
echo "=== $(date '+%H:%M:%S') rebuilding the deck" | tee -a "$LOG"
"$MATLAB" -batch "Build_Deck_Experiments_25_11_2026" 2>&1 | tail -2 | tee -a "$LOG"
echo "=== $(date '+%H:%M:%S') VIDEO PASS FINISHED" | tee -a "$LOG"
