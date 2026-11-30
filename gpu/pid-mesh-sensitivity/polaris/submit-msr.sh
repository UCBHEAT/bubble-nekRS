#!/bin/bash
# Submit (or, after a preemption, resubmit) one campaign case on Polaris, charged to
# MoltenSaltReactors, with its data on MoltenSaltReactors eagle storage (2026-11-30).
#   submit-msr.sh <case dir under $MP> <nodes> <hh:mm> <queue>
#   e.g. submit-msr.sh Bo4-aurora/Nk60 10 72:00 preemptable
# Uses the campaign's Polaris launcher (bubble-nekRS/gpu/common/submit-bundle.sh): GPU check,
# BUBBLE_STOP_AT checkpoint 5 min before the walltime, and PREPARE_RESTART=1, so a job that was
# preempted or ran out of time continues from its newest complete checkpoint. Nothing is pruned:
# every 0.1 checkpoint is kept for the frames (MoltenSaltReactors eagle has ~10 TB free).
# Run it under `sg MoltenSaltReactors` from a session older than the membership.
set -euo pipefail
MP=/lus/eagle/projects/MoltenSaltReactors/benl/answinter26
C=/lus/eagle/projects/nek-vf/benl/answinter26/bubble-nekRS/gpu/common
d=$1 n=$2 wall=$3 q=$4
[ -f $MP/$d/bubble.par ] || { echo "no $MP/$d/bubble.par"; exit 1; }
if [ -s $MP/$d/.running ] && qstat "$(cat $MP/$d/.running)" > /dev/null 2>&1; then
    echo "REFUSE: $d already has live job $(cat $MP/$d/.running)"; exit 1
fi
module use /soft/modulefiles > /dev/null 2>&1 || true
module load cudatoolkit-standalone/13.0.1 > /dev/null 2>&1 || true
export PROJ_ID=MoltenSaltReactors QUEUE=$q NEKRS_HOME=$HOME/.local/nekrs-ls-a48ee9fc5 PREPARE_RESTART=1
export LOCK_FILE=$MP/$d/.running
unset DEPEND CANCEL_ON_START PRUNE_KEEP || true
s=$MP/submit/$(echo $d | tr / -)
mkdir -p $s && cd $s
j=$($C/submit-bundle.sh $wall $MP/$d:$n | tail -1)
echo ${j%%.*} > $MP/$d/.running
echo "SUBMITTED ${j%%.*} $d nodes=$n walltime=$wall queue=$q"
