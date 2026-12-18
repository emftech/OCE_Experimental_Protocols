#!/bin/zsh
# One fresh MATLAB batch per file, one at a time. Log: Logs/Raster_Inclusions_30-11-2026.log
cd "${JBO_DATA:?set JBO_DATA}/SD-OCT-1310nm/Scripts"
LOG="../Logs/Raster_Inclusions_30-11-2026.log"; : > "$LOG"
for f in $(ls "../Data/Inclusions 30-11-2026" | grep -E "_(BM|MBras)_.*\.bin$" | sed 's/\.bin$//'); do
  /Applications/MATLAB_R2026a.app/bin/matlab -batch "ExpName='$f'; Process_Raster_Inclusions_30_11_2026" </dev/null 2>&1 | grep -vE "^\s*$" >> "$LOG"
  echo "---- $f exit $?" >> "$LOG"
done
echo "ALL RASTER DONE $(date '+%H:%M:%S')" >> "$LOG"
# second pass: raster BM with the per-A-line delay inside each sweep (timing variant for comparison)
for f in $(ls "../Data/Inclusions 30-11-2026" | grep -E "_BM_.*\.bin$" | sed 's/\.bin$//'); do
  RASTER_TIMEMODEL=aline /Applications/MATLAB_R2026a.app/bin/matlab -batch "ExpName='$f'; Process_Raster_Inclusions_30_11_2026" </dev/null 2>&1 | grep -vE "^\s*$" >> "$LOG"
  echo "---- $f aline exit $?" >> "$LOG"
done
echo "ALL ALINE DONE $(date '+%H:%M:%S')" >> "$LOG"
