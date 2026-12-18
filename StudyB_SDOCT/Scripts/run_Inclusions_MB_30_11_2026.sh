#!/bin/zsh
# Multimeridian MB of the inclusion phantoms (30-11-2026), one fresh matlab -batch per file.
L="${JBO_DATA:?set JBO_DATA}/SD-OCT-1310nm"; R="$L/Results/Inclusions_30-11-2026_MB"; mkdir -p "$R"
for n in IN06en10_MB_1000Hz_16mer_200mV_r1 IN06en10_MB_1515Hz_16mer_300mV_r1 IE06en10_MB_1000Hz_24mer_200mV_5c_r1 IE06en10_MB_1515Hz_24mer_300mV_6c_r1 IN06en10_MB_1000Hz_16mer_200mV_r2 IN06en10_MB_1515Hz_16mer_300mV_r2 IE06en10_MB_1000Hz_24mer_200mV_5c_r2 IE06en10_MB_1515Hz_24mer_300mV_6c_r2; do
  f=1000; [[ $n == *1515Hz* ]] && f=1515.1515; [ -f "$R/$n/Results_MMB.mat" ] && continue
  echo "START $n $(date '+%H:%M:%S')" | tee -a "$R/log.txt"
  /Applications/MATLAB_R2026a.app/bin/matlab -batch "ExpName='$n'; f_exc=$f; cd('$L/Scripts'); Process_Run_Inclusions_MB_30_11_2026" > "$R/matlab_$n.log" 2>&1 < /dev/null
  echo "END $n rc=$? $(date '+%H:%M:%S')" | tee -a "$R/log.txt"
done; echo "ALL FINISHED" | tee -a "$R/log.txt"
