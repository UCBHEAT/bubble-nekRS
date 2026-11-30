#!/bin/bash
# handover.sh <case dir> <old job> <test job> <max s/step> <gpus> <hours> <keep>
# Moves a running case onto more GPUs once a test job (../../pid-mesh-sensitivity/arco/
# test-2node.sbatch) has shown they pay. Waits for <test job> to end and reads its verdict,
# $R/test-2node/verdict-<test job> ("<transport> <s/step>" or "none"). If the s/step is at most
# <max s/step>:
#   1. submits <case dir> (relative to $R) on <gpus> GPUs over that transport (submit-arco.sh),
#      held until <old job> ends;
#   2. waits for the case's next complete checkpoint and its frame (or 15 min);
#   3. cancels <old job>, so the new job restarts from that checkpoint (prepare-restart.sh);
#   4. if the new job is still pending 2 h later, cancels it and resubmits the case on one node
#      (8 GPUs), so the case is not left without a job.
# Otherwise <old job> runs on. Runs on the login node; logs to <case dir>/.watch/handover-<old>.log.
#   nohup handover.sh Bo20-aurora/Nk60 21027 <test job> 0.65 16 120 "20 26" > /dev/null 2>&1 &
set -u
R=/ibmstor/scratch/libenj/answinter26
d=$1 old=$2 test=$3 max=$4 g=$5 h=$6 keep=$7
D=$R/$d
V=$R/test-2node/verdict-$test
L=$D/.watch/handover-$old.log
log() { echo "$(date '+%m-%d %H:%M:%S') $*" >> $L; }
alive() { squeue -h -j $1 2>/dev/null | grep -q .; }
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
newest_complete() {
    local f
    for f in $(ls -t $D/bubble0.f[0-9]* 2>/dev/null | head -4); do
        [ "$(stat -c %s $f)" = "$(expected_size $f)" ] && { echo $f; return; }
    done
}
hdr_t() { head -c 132 "$1" | awk '{print $8 + 0}'; }

mkdir -p $D/.watch
log "pid $$: waiting for test job $test (verdict $V), then $d -> $g GPUs if <= $max s/step"
while alive $test; do sleep 120; done
read cfg r < $V 2>/dev/null || { log "no verdict in $V: $old runs on"; exit 0; }
log "verdict: ${cfg:-?} ${r:-?} s/step"
if [ "${cfg:-none}" = none ] || [ -z "${r:-}" ] || ! awk -v a=$r -v b=$max 'BEGIN{exit !(a <= b)}'; then
    log "not worth it (threshold $max): $old runs on"; exit 0
fi
if alive $old; then dep=afterany:$old; else dep=; fi
out=$(cd $R && DEPEND=$dep ARCO_MPI=$cfg $R/tools/submit-arco.sh $d $g $h "$keep" 2>&1)
log "$out"
new=$(echo "$out" | awk '/^SUBMITTED/ {print $2}')
[ -n "$new" ] || { log "submission failed: $old runs on"; exit 1; }
c0=$(newest_complete)
log "newest complete checkpoint now: ${c0:-none}${c0:+ (t=$(hdr_t $c0))}"
seen=0 c1=
while alive $old; do
    c=$(newest_complete)
    if [ -z "$c1" ] && [ -n "$c" ] && [ "$c" != "$c0" ]; then
        c1=$c seen=$(date +%s) k=$(awk -v t=$(hdr_t $c) 'BEGIN{printf "%05d", int(10 * t + 0.5)}')
        log "new complete checkpoint $c1 (t=$(hdr_t $c1)), waiting for frame_$k.png"
    fi
    if [ -n "$c1" ] && { [ -f $D/frames/frame_$k.png ] || [ $(( $(date +%s) - seen )) -gt 900 ]; }; then
        if [ -f $D/frames/frame_$k.png ]; then log "frame_$k.png is rendered"; else log "no frame_$k.png after 15 min"; fi
        if scancel $old; then log "scancel $old: $new restarts from $c1"; else log "scancel $old FAILED"; fi
        break
    fi
    sleep 60
done
t0=$(date +%s)
while :; do
    st=$(squeue -h -j $new -o %T 2>/dev/null)
    case $st in
        RUNNING) log "$new is running on $(squeue -h -j $new -o %N)"; exit 0 ;;
        "") log "$new is no longer queued (ended or failed before RUNNING was seen; see $D/slurm-$new.out)"; exit 1 ;;
    esac
    if [ $(( $(date +%s) - t0 )) -gt 7200 ]; then
        scancel $new && log "$new still $st 2 h after the hand-over: cancelled"
        out=$(cd $R && $R/tools/submit-arco.sh $d 8 $h "$keep" 2>&1)
        log "one node instead: $out"
        exit 0
    fi
    sleep 120
done
