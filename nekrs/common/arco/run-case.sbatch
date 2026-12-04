#!/bin/bash
# run-case.sbatch -- one case on one or more arco nodes, submitted by submit-arco.sh, which sets the
# resources (-N, --gpus or --gpus-per-node, --cpus-per-gpu, -t) and passes CASE (the case folder),
# KEEP (checkpoint times the frame watcher must not delete; "all" keeps every one), LIMIT_GB,
# WALL_S and ARCO_MPI (the inter-node transport, see set_mpi in eo-arco-lib.sh) in the environment.
# The run stops with a checkpoint 10 min before the time limit (BUBBLE_STOP_AT, see bubble.udf);
# resubmit with submit-arco.sh to continue from it.
#SBATCH --wckey=neup
#SBATCH -p general
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ben_li@berkeley.edu
export BUBBLE_STOP_AT=$(( $(date +%s) + WALL_S - 600 ))
export MAX_RETRY=${MAX_RETRY:-4} STALL_S=${STALL_S:-1800} MIN_LEFT_S=${MIN_LEFT_S:-3600}
source /ibmstor/scratch/libenj/answinter26/tools/eo-arco-lib.sh
n=$(( SLURM_GPUS_ON_NODE * nodes ))
log "job $jobid on $SLURM_JOB_NODELIST: $CASE, $nodes node(s) x $SLURM_GPUS_ON_NODE GPUs, CPUs here $cpus${ARCO_MPI:+, ARCO_MPI=$ARCO_MPI}"
nvidia-smi --query-gpu=index,name,memory.used,memory.total --format=csv,noheader
# Several nodes: check the launch across them first (tools/mpitest, 3 min cap). If it fails, this
# job resubmits the case on one node (held until this job ends) and exits, so the case is never
# left without a job (2026-12-01: job 21456 failed to start on 2 nodes and the case sat idle).
if [ $nodes -gt 1 ]; then
    mkdir -p $CASE/.watch
    if timeout 180 "${mpi[@]}" -n $n $R/tools/mpitest > $CASE/.watch/mpitest-$jobid.log 2>&1 \
        && grep -q 'MPITEST OK' $CASE/.watch/mpitest-$jobid.log; then
        log "mpitest across $nodes nodes OK"
    else
        log "mpitest across $nodes nodes FAILED (see $CASE/.watch/mpitest-$jobid.log): resubmitting on one node"
        (cd $R && DEPEND=afterany:$jobid $R/tools/submit-arco.sh ${CASE#$R/} $SLURM_GPUS_ON_NODE $(( WALL_S / 3600 )) "$KEEP")
        exit 3
    fi
fi
prepare $CASE || { log "prepare $CASE failed"; exit 1; }
log "$CASE: $(grep -E '^startFrom' $CASE/bubble.par) -> $(readlink $CASE/restart.fld)  data.csv t=$(last_t $CASE)"
if [ "$KEEP" = all ]; then
    KEEP=$(python3 -c 'print(" ".join("%.1f" % (k / 10) for k in range(0, 261)))')
fi
start_watcher $CASE "$KEEP" ${LIMIT_GB:-100000}
run_case $CASE $n
s=$?
log "$CASE exit $s, data.csv t=$(last_t $CASE)"
stop_watchers
log "done"
exit $s
