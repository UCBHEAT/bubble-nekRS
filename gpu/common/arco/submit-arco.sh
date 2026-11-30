#!/bin/bash
# submit-arco.sh <case dir> <gpus> <hours> [keep]   e.g. submit-arco.sh Bo4-aurora/Nk60 8 48 all
# Submits (or resubmits) one case with run-case.sbatch: <gpus> H200s and 8 CPUs per GPU. Up to 8
# GPUs is one node (8 GPUs = all 64 CPUs; the frame watcher renders on the last 16); 16 is two
# whole nodes, the ranks spread 8 per node over the transport ARCO_MPI names (tcp, the default,
# or verbs; see set_mpi in eo-arco-lib.sh). <case dir> is relative to $R. [keep]: checkpoint times
# the frame watcher keeps after rendering ("all", the default, keeps every one: scratch has room;
# or e.g. "20 26").
# DEPEND=afterany:<job> holds the job until <job> ends (a hand-over: the case may then have a live
# job, which is otherwise refused).
# arco limits (2026-11): 16 GPUs per user in all, 7 days per job; account external, wckey neup.
# Refuses a case whose .running names a job that is still queued or running, unless DEPEND is set.
set -euo pipefail
R=/ibmstor/scratch/libenj/answinter26
d=$1 g=$2 h=$3 keep=${4:-all}
D=$R/$d
[ -f $D/bubble.par ] || { echo "no $D/bubble.par"; exit 1; }
if [ -z "${DEPEND:-}" ] && [ -s $D/.running ] && squeue -h -j "$(cat $D/.running)" 2>/dev/null | grep -q .; then
    echo "REFUSE: $d already has live job $(cat $D/.running)"; exit 1
fi
if [ $g -le 8 ]; then
    res=(-N 1 --gpus=$g)
elif [ $((g % 8)) -eq 0 ]; then
    res=(-N $((g / 8)) --gpus-per-node=8)
else
    echo "REFUSE: $g GPUs is neither one node (<= 8) nor whole nodes"; exit 1
fi
name=$(echo $d | sed 's/-aurora//; s/-polaris//; s#/#-#')
j=$(sbatch --parsable -J $name "${res[@]}" --cpus-per-gpu=8 -t $h:00:00 -o $D/slurm-%j.out \
    ${DEPEND:+--dependency=$DEPEND} \
    --export=ALL,CASE=$D,KEEP="$keep",WALL_S=$((h * 3600)),ARCO_MPI=${ARCO_MPI:-tcp} $R/tools/run-case.sbatch)
echo $j > $D/.running
echo "SUBMITTED $j $d gpus=$g (${res[*]}) hours=$h keep=$keep ARCO_MPI=${ARCO_MPI:-tcp}${DEPEND:+ after $DEPEND}"
