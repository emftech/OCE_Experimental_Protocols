#!/bin/zsh
# Raster BM with the per-A-line delay inside each sweep (timing variant), one fresh MATLAB per file.
cd "${JBO_DATA:?set JBO_DATA}/SD-OCT-1310nm/Scripts"
LOG="../Logs/Raster_BM_AlineTiming_30-11-2026.log"; : > "$LOG"
for f in $(ls "../Data/Inclusions 30-11-2026" | grep -E "_BM_.*\.bin$" | sed 's/\.bin$//'); do
  RASTER_TIMEMODEL=aline /Applications/MATLAB_R2026a.app/bin/matlab -batch "ExpName='$f'; Process_Raster_Inclusions_30_11_2026" </dev/null 2>&1 | grep -vE "^\s*$" >> "$LOG"
  echo "---- $f exit $?" >> "$LOG"
done
/Applications/MATLAB_R2026a.app/bin/matlab -batch "Analyze_Raster_Inclusions_30_11_2026" </dev/null > ../Logs/Analyze_Raster_30-11-2026.log 2>&1
echo "ALL DONE $(date '+%H:%M:%S')" >> "$LOG"
