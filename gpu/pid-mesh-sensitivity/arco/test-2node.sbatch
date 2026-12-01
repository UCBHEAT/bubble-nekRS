#!/bin/bash
# test-2node.sbatch -- does a case gain from spanning two arco nodes? (2026-12-01, Eo 20 Nk60)
# Every arco run so far used one node; one earlier multi-node attempt failed ("No route to host",
# OpenMPI on the Ethernet port). This runs the case on 2 nodes x 4 GPUs, i.e. the same 8 GPUs as
# its one-node job but with half its ranks on each node, once per inter-node transport (ARCO_MPI
# tcp and verbs, see set_mpi in gpu/common/arco/eo-arco-lib.sh):
#   1. tools/mpitest: rank placement, GPUs seen, cross-node ping-pong and allreduce (3 min cap);
#   2. nekRS from the case's newest complete checkpoint, in a scratch copy of the case
#      ($R/test-2node/run-<job>/<name>: case files and the study's common/ copied, mesh and
#      checkpoint hard-linked, checkpoints off), stopped after step $STEPS; s/step =
#      elapsedStepSum difference over steps 401-$STEPS.
# The verdict ($R/test-2node/verdict-<job>: "<transport> <s/step>", the faster one, or "none")
# is what handover.sh reads. With the one-node rate r1 (Eo 20 Nk60: 0.553 s/step over the same
# steps), 2 x 8 GPUs should take about r1 / 2 + (r - r1).
#   sbatch --dependency=afterany:<job holding the GPUs> --export=ALL,SRC=$R/Bo20-aurora/Nk60 test-2node.sbatch
#SBATCH --wckey=neup
#SBATCH -p general
#SBATCH -J test-2node
#SBATCH -N 2
#SBATCH --gpus-per-node=4
#SBATCH --cpus-per-gpu=8
#SBATCH -t 02:00:00
#SBATCH -o /ibmstor/scratch/libenj/answinter26/test-2node/slurm-%j.out
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ben_li@berkeley.edu
source /ibmstor/scratch/libenj/answinter26/tools/eo-arco-lib.sh
STEPS=${STEPS:-1200}
SRC=${SRC:-$R/Bo20-aurora/Nk60}
name=$(basename $(dirname $SRC) | sed 's/-.*//')-$(basename $SRC)
T=$R/test-2node/run-$jobid/$name   # one folder per test job: nothing of an earlier test is touched
V=$R/test-2node/verdict-$jobid
ppn=$SLURM_GPUS_ON_NODE
n=$(( ppn * nodes ))
log "job $jobid on $SLURM_JOB_NODELIST: $n ranks ($ppn per node) of $SRC in $T"
expected_size() {   # same rule as gpu/common/prepare-restart.sh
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

# The scratch copy. The checkpoint is hard-linked, not symlinked: the case's own frame watcher may
# delete the original name while the test reads it. bubble.udf includes ../common/pid.hpp, so the
# study's common/ goes beside the copy (job 21129 failed to build without it).
mkdir -p $T && cd $T || exit 1
cp -r $(dirname $SRC)/common $(dirname $T)/ || { log "no $(dirname $SRC)/common"; echo none > $V; exit 1; }
for f in bubble.par bubble.udf bubble.oudf bubble.usr case.hpp customhooks.hpp util.hpp bubble.nek5000; do
    [ -f $SRC/$f ] && cp $SRC/$f .
done
cp $SRC/data*.csv .
ln -f $SRC/bubble.re2 bubble.re2
ck=
for f in $(ls -t $SRC/bubble0.f[0-9]* 2>/dev/null) $(readlink -f $SRC/restart.fld); do
    [ "$(stat -c %s $f)" = "$(expected_size $f)" ] && { ck=$f; break; }
done
[ -n "$ck" ] || { log "no complete checkpoint in $SRC"; echo none > $V; exit 1; }
rm -f restart.fld && ln $ck restart.fld
sed -i 's/^checkpointInterval *=.*/checkpointInterval = 1000/' bubble.par
grep -q '^startFrom *= *restart.fld' bubble.par || { log "bubble.par does not start from restart.fld"; echo none > $V; exit 1; }
log "restart from $ck (t=$(head -c 132 restart.fld | awk '{print $8}')), data.csv t=$(last_t .)"

rate() {   # rate <log>: mean s/step over steps 401..$STEPS
    awk -v s2=$STEPS '/^step=[0-9]+ +elapsedStep=/ {
        split($1, a, "="); s = a[2] + 0
        for (i = 2; i < NF; i++) if ($i == "elapsedStepSum=") sum[s] = $(i + 1) + 0
    } END { if ((s2 in sum) && (400 in sum)) printf "%.4f\n", (sum[s2] - sum[400]) / (s2 - 400) }' $1
}

# run_until <log> <timeout s>: nekRS until step $STEPS is logged, the timeout, or 10 min of log silence
run_until() {
    local lg=$1 lim=$2 pid t0 why=exit
    "${mpi[@]}" -n $n $bin --setup bubble --backend CUDA > $lg 2>&1 &
    pid=$!
    t0=$(date +%s)
    while kill -0 $pid 2>/dev/null; do
        sleep 20
        if grep -a -q -E "^step=$STEPS +elapsedStep=" $lg; then why="step $STEPS"; break; fi
        if [ $(( $(date +%s) - t0 )) -gt $lim ]; then why="timeout ${lim}s"; break; fi
        if [ $(( $(date +%s) - $(stat -c %Y $lg) )) -gt 600 ]; then why="log silent 600 s"; break; fi
    done
    kill -TERM $pid 2>/dev/null; sleep 30; kill -KILL $pid 2>/dev/null; wait $pid 2>/dev/null
    log "nekRS stopped: $why"
}

best= bestr=
built=0
for cfg in tcp verbs; do
    ARCO_MPI=$cfg
    set_mpi $nodes $ppn || continue
    log "=== ARCO_MPI=$cfg: ${mpi[*]}"
    timeout 180 "${mpi[@]}" -n $n $R/tools/mpitest > mpitest-$cfg-$jobid.log 2>&1
    s=$?
    cat mpitest-$cfg-$jobid.log
    if [ $s -ne 0 ] || ! grep -q 'MPITEST OK' mpitest-$cfg-$jobid.log; then log "mpitest failed for $cfg (exit $s)"; continue; fi
    if [ $built -eq 0 ]; then
        build bubble $n > build-$jobid.log 2>&1 || { log "build failed (build-$jobid.log)"; continue; }
        built=1
        log "built"
    fi
    run_until logfile-$cfg-$jobid 2700
    r=$(rate logfile-$cfg-$jobid)
    log "ARCO_MPI=$cfg: ${r:-no rate} s/step over steps 401-$STEPS (init: $(grep -a 'initialization took' logfile-$cfg-$jobid | head -1))"
    if [ -n "$r" ] && { [ -z "$bestr" ] || awk -v a=$r -v b=$bestr 'BEGIN{exit !(a < b)}'; }; then best=$cfg bestr=$r; fi
done
echo "${best:-none} ${bestr}" > $V
log "verdict: $(cat $V)"
