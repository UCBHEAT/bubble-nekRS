#!/usr/bin/env bash
# Aurora (PBS) counterpart of ../polaris/submit-bundle.sh and ../frontier/submit-bundle.sh:
# submit several run directories as one PBS job on top of aurora/eo-bundle-lib.sh,
# each case on its own slice of nodes with an optional per-case frame watcher and
# stall watchdog, e.g. from the directory holding the runs:
#   PROJ_ID=nek-vf <nekrs/common>/aurora/submit-bundle.sh 30:00 Bo20-aurora/Nk60:12 Bo4-aurora/Nk60:3
#
# Each spec is <dir>:<nodes>[:<keep times>[:<limit GB>]], where <keep times> (e.g.
# "20 26", or "all" for every 0.1 checkpoint) and <limit GB> override WATCH_KEEP
# and WATCH_LIMIT_GB for that case.
#
#   QUEUE=<q>           PBS queue (default: capacity)
#   FILESYSTEMS=<fs>    PBS filesystems resource (default: home:flare)
#   NEKRS_HOME=<dir>    nekRS install (default: eo-bundle-lib.sh's)
#   PREPARE_RESTART=1   skip cases at endTime and call prepare() on each case
#                       (a case whose prepare() fails is left out so the others run)
#   DEPEND=<jobid>      start only after job <jobid> ends (afterok:<jobid>, or pass
#                       after...:<jobid> directly)
#   STOP_MARGIN=<s>     BUBBLE_STOP_AT margin before walltime in seconds (default 300)
#   STALL_S=<s>         watchdog silence limit in seconds (default 2400)
#   MAX_RETRY=<n>       watchdog restart attempts per job (default 2)
#   MIN_LEFT_S=<s>      minimum walltime left to start a retry (default 5400)
#   WATCH=<0|1>         run the in-job render-then-prune watcher per case (default 1)
#   WATCH_KEEP=<list>   checkpoint times to keep after rendering (default "")
#   WATCH_LIMIT_GB=<g>  per-case checkpoint cap in GB (default 120)
#   DRYRUN=1            write bundle.pbs without building .gpucheck or calling qsub
#
# The job sets tolerate_node_failures=all: by default PBS ends the whole job when one of its nodes
# fails ("node requested job die": 9180126 and 9235012). eo-bundle-lib.sh then restarts the run that
# lost the node without it, and the other runs go on.
set -euo pipefail

: ${PROJ_ID:?PROJ_ID must be set}
: ${QUEUE:=capacity}
: ${FILESYSTEMS:=home:flare}
: ${NEKRS_HOME:=}
: ${NEKRS_JITC_NTHREADS:=8}
: ${PREPARE_RESTART:=0}
: ${DEPEND:=}
: ${STOP_MARGIN:=300}
: ${STALL_S:=2400}
: ${MAX_RETRY:=2}
: ${MIN_LEFT_S:=5400}
: ${WATCH:=1}
: ${WATCH_KEEP:=}
: ${WATCH_LIMIT_GB:=120}
: ${DRYRUN:=0}

if [ $# -lt 2 ]; then
    echo "Usage: PROJ_ID=<project> [QUEUE=capacity] $0 <hh:mm> <dir>:<nodes>[:<keep>[:<limit_gb>]] ..."
    exit 1
fi

time=$1
shift
IFS=: read -r hh mm <<< "$time"
walltime_s=$((10#$hh*3600 + 10#$mm*60))

scripts=$(cd "$(dirname "$0")/.." && pwd)
dirs=()
nodes=()
keeps=()
limits=()
total_nodes=0
for spec in "$@"; do
    IFS=: read -r raw_dir n case_keep case_lim <<< "$spec"
    [ -n "$raw_dir" ] && [ -n "$n" ] || { echo "Invalid spec: $spec"; exit 1; }
    dir=$(cd "$raw_dir" && pwd)
    pars=("$dir"/*.par)
    if [ ${#pars[@]} -ne 1 ] || [ ! -f "${pars[0]}" ]; then
        echo "$dir must hold exactly one .par file"
        exit 1
    fi
    casename=$(basename "${pars[0]}" .par)
    for f in "$casename.udf" "$casename.re2"; do
        if [ ! -f "$dir/$f" ]; then
            echo "Cannot find $dir/$f"
            exit 1
        fi
    done
    dirs+=("$dir")
    nodes+=("$n")
    keeps+=("${case_keep:-$WATCH_KEEP}")
    limits+=("${case_lim:-$WATCH_LIMIT_GB}")
    total_nodes=$((total_nodes + n))

    # Same PVC tile wrapper as gpu/3D/requeue.sh (6 GPUs x 2 tiles = 12 ranks/node).
    if [ ! -x "$dir/.lhelper" ]; then
        cat > "$dir/.lhelper.new" <<'EOF'
#!/bin/bash
gpu_id=$(((PALS_LOCAL_RANKID / 2) % 6))
tile_id=$((PALS_LOCAL_RANKID % 2))
export ZE_AFFINITY_MASK=$gpu_id.$tile_id
"$@"
EOF
        chmod 755 "$dir/.lhelper.new"
        mv -f "$dir/.lhelper.new" "$dir/.lhelper"
    fi
done

SFILE=bundle.pbs
cat > "$SFILE" <<EOF
#!/bin/bash
#PBS -A $PROJ_ID
#PBS -N nekRS_bundle
#PBS -q $QUEUE
#PBS -l walltime=${time}:00
#PBS -l filesystems=$FILESYSTEMS
#PBS -l select=$total_nodes
#PBS -l place=scatter
#PBS -k doe
#PBS -j oe
#PBS -W tolerate_node_failures=all

export BUBBLE_STOP_AT=\$((\$(date +%s) + $walltime_s - $STOP_MARGIN))
export STALL_S=$STALL_S MAX_RETRY=$MAX_RETRY MIN_LEFT_S=$MIN_LEFT_S
${NEKRS_HOME:+export NEKRS_HOME=$(printf '%q' "$NEKRS_HOME")}
export SCRIPTS_DIR=$(printf '%q' "$scripts")
export WATCH_DIR=$(printf '%q' "$scripts/watch")
export GPUCHECK_DIR=\$PBS_O_WORKDIR
cd "\$PBS_O_WORKDIR"
source $(printf '%q' "$scripts/aurora/eo-bundle-lib.sh")
jitc_nthreads=$NEKRS_JITC_NTHREADS
prepare_restart=$PREPARE_RESTART
watch=$WATCH
EOF
{
    printf 'dirs=('; printf '%q ' "${dirs[@]}"; echo ')'
    printf 'nodes=('; printf '%q ' "${nodes[@]}"; echo ')'
    printf 'keeps=('; printf '%q ' "${keeps[@]}"; echo ')'
    printf 'limits=('; printf '%q ' "${limits[@]}"; echo ')'
} >> "$SFILE"
cat >> "$SFILE" <<'EOF'

log "job $PBS_JOBID"
good_hosts

run_dirs=() run_nodes=() run_keeps=() run_limits=()
for k in "${!dirs[@]}"; do
    d=${dirs[k]}
    if [ $prepare_restart = 1 ]; then
        if reached_end "$d"; then
            log "$d reached endTime, skipping"
            continue
        fi
        if ! prepare "$d"; then
            log "prepare $d failed, leaving out"
            continue
        fi
    fi
    run_dirs+=("$d")
    run_nodes+=("${nodes[k]}")
    run_keeps+=("${keeps[k]}")
    run_limits+=("${limits[k]}")
done
if [ ${#run_dirs[@]} -eq 0 ]; then
    log "nothing left to run"
    exit 0
fi

req=0
for n in "${run_nodes[@]}"; do req=$((req + n)); done
missing=$((req - ${#hosts[@]}))
if [ $missing -gt 0 ]; then
    big=0
    for k in "${!run_nodes[@]}"; do
        if [ ${run_nodes[k]} -gt ${run_nodes[big]} ]; then big=$k; fi
    done
    if [ ${run_nodes[big]} -le $missing ]; then
        log "$missing bad nodes, too few left to run"
        exit 1
    fi
    run_nodes[big]=$((run_nodes[big] - missing))
    log "left out $missing bad nodes, ${run_dirs[big]} runs on ${run_nodes[big]} nodes"
fi

expand_keep() {
    local val=$1 d=$2 end
    if [ "$val" = all ]; then
        end=$(awk -F= '/^endTime/ {print $2+0}' "$d/$(case_name "$d").par")
        seq -s ' ' 0.0 0.1 "$(awk -v e="${end:-30}" 'BEGIN{printf "%.2f", e + 0.05}')"
    else
        printf '%s' "$val"
    fi
}

first=0 pids=()
for k in "${!run_dirs[@]}"; do
    d=${run_dirs[k]} n=${run_nodes[k]}
    if [ $watch = 1 ]; then
        start_watcher "$d" "$(expand_keep "${run_keeps[k]}" "$d")" "${run_limits[k]}"
    fi
    run_case "$d" $first "$n" &
    pids+=($!)
    first=$((first + n))
done

failed=0
for k in "${!pids[@]}"; do
    d=${run_dirs[k]}
    wait "${pids[k]}" || failed=1
    s=$(cat "$d/.status-$jobid" 2>/dev/null || echo 1)
    [ "$s" = 0 ] || { log "$d failed (exit status $s, t=$(last_t "$d"))"; failed=1; }
done
stop_watchers
log "done"
exit $failed
EOF
chmod +x "$SFILE"

if [ "$DRYRUN" = 1 ]; then
    echo "DRYRUN: wrote $SFILE"
    exit 0
fi

icpx -fsycl -O2 -o .gpucheck.new "$scripts/gpucheck-sycl.cpp"
mv -f .gpucheck.new .gpucheck
if [ -n "$DEPEND" ]; then
    case "$DEPEND" in
        after*) qsub -q "$QUEUE" -W "depend=$DEPEND" "$SFILE" ;;
        *) qsub -q "$QUEUE" -W "depend=afterok:$DEPEND" "$SFILE" ;;
    esac
else
    qsub -q "$QUEUE" "$SFILE"
fi
