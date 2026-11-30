#!/bin/bash
# submit-arco.sh <case dir> <gpus> <hours> [keep]   e.g. submit-arco.sh Bo4-aurora/Nk60 8 48 all
# Submits (or resubmits) one case on one arco node with run-case.sbatch: <gpus> H200s and 8 CPUs
# per GPU (all 64 of a node for 8 GPUs; the frame watcher renders on the last 16). <case dir> is
# relative to $R. [keep]: checkpoint times the frame watcher keeps after rendering ("all", the
# default, keeps every one: scratch has room; or e.g. "20 26").
# arco limits (2026-11): 16 GPUs per user in all, 7 days per job; account external, wckey neup.
# Refuses a case whose .running names a job that is still queued or running.
set -euo pipefail
R=/ibmstor/scratch/libenj/answinter26
d=$1 g=$2 h=$3 keep=${4:-all}
D=$R/$d
[ -f $D/bubble.par ] || { echo "no $D/bubble.par"; exit 1; }
if [ -s $D/.running ] && squeue -h -j "$(cat $D/.running)" 2>/dev/null | grep -q .; then
    echo "REFUSE: $d already has live job $(cat $D/.running)"; exit 1
fi
name=$(echo $d | sed 's/-aurora//; s/-polaris//; s#/#-#')
j=$(sbatch --parsable -J $name --gpus=$g --cpus-per-gpu=8 -t $h:00:00 -o $D/slurm-%j.out \
    --export=ALL,CASE=$D,KEEP="$keep",WALL_S=$((h * 3600)) $R/tools/run-case.sbatch)
echo $j > $D/.running
echo "SUBMITTED $j $d gpus=$g hours=$h keep=$keep"
