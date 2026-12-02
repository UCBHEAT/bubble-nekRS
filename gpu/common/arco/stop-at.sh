#!/bin/bash
# stop-at.sh <case dir> <job> <t>: cancel Slurm job <job> once <case dir> holds a complete
# checkpoint at simulated time <t> (header time within 1e-3, size equal to what its header implies)
# and the in-job watcher has rendered its frame, frames/frame_<round(10t)>.png, or 15 min after the
# checkpoint appeared if no frame comes. For a case whose run should end at <t> rather than at
# endTime (2026-12-01: Eo 4 Nk60 on arco, stopped at the t = 20 branch point so both nodes go to
# Eo 20). Runs on the login node; exits when the job ends by itself. Logs to
# <case dir>/.watch/stop-at-<job>.log.
#   nohup stop-at.sh $R/Bo4-aurora/Nk60 21000 20 > /dev/null 2>&1 &
set -u
D=$1 J=$2 T=$3
L=$D/.watch/stop-at-$J.log
k=$(awk -v t=$T 'BEGIN{printf "%05d", int(10 * t + 0.5)}')
log() { echo "$(date '+%m-%d %H:%M:%S') $*" >> $L; }
expected_size() {   # same rule as ../prepare-restart.sh
    head -c 132 "$1" | awk '
        $1 ~ /^#std/ && $11 == 1 {
            tag = $12; n = 0
            while (length(tag)) {
                c = substr(tag, 1, 1)
                if (c == "X" || c == "U") { n += 3; tag = substr(tag, 2) }
                else if (c == "P" || c == "T") { n += 1; tag = substr(tag, 2) }
                else if (c == "S" && substr(tag, 2, 2) ~ /^[0-9][0-9]$/) { n += substr(tag, 2, 2); tag = substr(tag, 4) }
                else exit
            }
            printf "%.0f\n", 136 + 4 * $6 + $6 * n * ($3 * $4 * $5 * $2 + 2 * $2)
        }'
}
mkdir -p $D/.watch
log "pid $$: waiting for a complete checkpoint at t=$T in $D and frame_$k.png, then scancel $J"
ck= seen=0
while squeue -h -j $J 2>/dev/null | grep -q .; do
    if [ -z "$ck" ]; then
        for f in $(ls -t $D/bubble0.f[0-9]* 2>/dev/null | head -4); do
            t=$(head -c 132 $f | awk '{print $8}')
            awk -v a="$t" -v b="$T" 'BEGIN{exit !(a != "" && a - b < 0.001 && b - a < 0.001)}' || continue
            [ "$(stat -c %s $f)" = "$(expected_size $f)" ] || continue
            ck=$f seen=$(date +%s)
            log "complete checkpoint $f (t=$t, $(stat -c %s $f) bytes)"
        done
    fi
    if [ -n "$ck" ]; then
        if [ -f $D/frames/frame_$k.png ] || [ $(( $(date +%s) - seen )) -gt 900 ]; then
            if [ -f $D/frames/frame_$k.png ]; then log "frame_$k.png is rendered"; else log "no frame_$k.png 15 min after the checkpoint"; fi
            if scancel $J; then log "scancel $J"; else log "scancel $J FAILED"; fi
            exit 0
        fi
    fi
    sleep 60
done
log "job $J ended by itself"
