# eo-bundle-lib.sh -- shared pieces of the Aurora single-bubble job scripts. Source it from a PBS
# script (or use ../submit-bundle-aurora.sh to generate one); it defines the environment, then the
# functions good_hosts, prepare, start_watcher, run_case and stop_watchers. Deployed at
# $A/tools/eo-bundle-lib.sh on Aurora or used from nekrs/common/aurora/ in a repo checkout.
#
# Derived from submit/bundle.pbs (job 9123291, the last bundle that launched correctly), with three
# changes:
#   * no unconditional prune-checkpoints.sh: checkpoints are deleted only by the frame watcher
#     (../watch/ckpt_watch.py), after their frame is rendered, so every 0.1 time unit gets a frame;
#   * one frame watcher PER CASE, so each case has its own WATCH_KEEP list and size limit;
#   * a stall watchdog: 9123291's Bo4 Nk60 solver died silently at t = 12.896 and the job sat on
#     15 nodes for 9 h. If a case's log stops changing for STALL_S, the run is killed, restarted from
#     its newest complete checkpoint (../prepare-restart.sh) and continued, up to MAX_RETRY times.
A=${AURORA_ROOT:-/lus/flare/projects/nek-vf/benl/answinter26}
_eo_lib_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
if [ -x "$_eo_lib_dir/../prepare-restart.sh" ]; then
    scripts=${SCRIPTS_DIR:-$(cd "$_eo_lib_dir/.." && pwd)}
    watch_dir=${WATCH_DIR:-$scripts/watch}
else
    scripts=${SCRIPTS_DIR:-$A/bubble-nekRS/nekrs/common}
    watch_dir=${WATCH_DIR:-$A/watch}
fi
gpucheck_dir=${GPUCHECK_DIR:-$A/submit}
module load cmake
module list 2>&1
ulimit -s unlimited
ulimit -c 0                     # cores from 100s of ranks fill the home quota

export MPIR_CVAR_PROGRESS_TIMEOUT=0
export FI_CXI_RDZV_THRESHOLD=16384
export FI_CXI_RDZV_EAGER_SIZE=2048
export FI_CXI_DEFAULT_CQ_SIZE=131072
export FI_CXI_DEFAULT_TX_SIZE=1024
export FI_CXI_OFLOW_BUF_SIZE=12582912
export FI_CXI_OFLOW_BUF_COUNT=3
export FI_CXI_REQ_BUF_MIN_POSTED=6
export FI_CXI_REQ_BUF_SIZE=12582912
export FI_MR_CACHE_MAX_SIZE=-1
export FI_MR_CACHE_MAX_COUNT=524288
export FI_CXI_REQ_BUF_MAX_CACHED=0
export FI_CXI_RX_MATCH_MODE=hybrid
export NEKRS_HOME=${NEKRS_HOME:-/home/benl/.local/nekrs-ls-a48ee9fc5}
export NEKRS_GPU_MPI=0
export MPICH_GPU_SUPPORT_ENABLED=0
export OCCA_DPCPP_COMPILER_FLAGS="-O3 -fsycl -fsycl-targets=intel_gpu_pvc -ftarget-register-alloc-mode=pvc:auto -fma"

ranks_per_node=12
cpu_bind_list=0-7,104-111:8-15,112-119:16-23,120-127:24-31,128-135:32-39,136-143:40-47,144-151:52-59,156-163:60-67,164-171:68-75,172-179:76-83,180-187:84-91,188-195:92-99,196-203
jitc_nthreads=8
bin=$NEKRS_HOME/bin/nekrs
jobid=${PBS_JOBID%%.*}
STALL_S=${STALL_S:-2400}        # log silent this long => the run is hung (a 13.5 GB write takes ~130 s)
MAX_RETRY=${MAX_RETRY:-2}
MIN_LEFT_S=${MIN_LEFT_S:-5400}  # do not (re)start a run with less walltime than this left
watch_pids=() watch_stops=()

log() { echo "$(date '+%m-%d %H:%M:%S') $*"; }

# good_hosts: hosts=(nodes whose 6 GPUs pass a SYCL kernel), from $gpucheck_dir/.gpucheck.
good_hosts() {
    local all h
    mapfile -t all < <(awk '!seen[$0]++' "$PBS_NODEFILE")
    # timeout: a node whose Level Zero set-up hangs (rather than erroring) would otherwise hold the
    # whole job here for its walltime without a single step.
    (cd "$gpucheck_dir" && timeout 300 mpiexec --no-vni -n ${#all[@]} -ppn 1 ./.gpucheck 6 > "gpucheck-$jobid" 2>&1 || true)
    hosts=()
    for h in "${all[@]}"; do
        grep -q "^${h%%.*} OK" "$gpucheck_dir/gpucheck-$jobid" && hosts+=("$h")
    done
    log "${#hosts[@]} of ${#all[@]} nodes passed the GPU check"
}

case_name() {
    local pars=("$1"/*.par)
    if [ ${#pars[@]} -eq 1 ] && [ -f "${pars[0]}" ]; then
        basename "${pars[0]}" .par
    else
        echo bubble
    fi
}

walltime_left() { echo $(( BUBBLE_STOP_AT + 300 - $(date +%s) )); }

last_t() { tail -1 "$1/data.csv" 2>/dev/null | cut -d, -f1; }

reached_end() {   # reached_end <dir>: data.csv's last t >= endTime - 1e-3
    local par="$1/$(case_name "$1").par" end t
    [ -f "$par" ] || return 1
    end=$(awk -F= '/^endTime/ {print $2+0}' "$par")
    t=$(last_t "$1")
    [ -n "$t" ] && awk -v a="$t" -v b="$end" 'BEGIN {exit !(a >= b - 1e-3)}'
}

# start_watcher <dir> <keep times> <limit GB>: render-then-prune for one case (../watch/ckpt_watch.py).
start_watcher() {
    local d=$1 keep=$2 lim=$3 stop=$1/.watch-stop-$jobid
    # <case>/.no-watch: no in-job watcher for this case. Every checkpoint is then kept (nothing
    # prunes them) and the frames are rendered afterwards with ../render-ckpts.sh.
    if [ -e "$d/.no-watch" ]; then log "watcher for $d skipped ($d/.no-watch)"; return 0; fi
    mkdir -p "$d/.watch"
    rm -f "$stop"
    WATCH_KEEP="$keep" WATCH_LIMIT_GB=$lim WATCH_MAX_PARALLEL=${WATCH_MAX_PARALLEL:-2} \
        ANIMATE_PY=${ANIMATE_PY:-$watch_dir/animate.py} \
        "$watch_dir/run_watch.sh" "$stop" "$d" > "$d/.watch/watch-$jobid.log" 2>&1 &
    watch_pids+=($!) watch_stops+=("$stop")
    log "watcher for $d started (pid $!, keep '$keep', limit $lim GB)"
}

stop_watchers() {   # let each watcher render what is left (WATCH_FINAL_S) and wrap up
    local s p i
    for s in "${watch_stops[@]}"; do touch "$s"; done
    for p in "${watch_pids[@]}"; do
        for i in $(seq 1 150); do kill -0 $p 2>/dev/null || break; sleep 10; done
        kill $p 2>/dev/null && log "watcher $p still busy after 1500 s, stopped"
    done
}

# build <case> <ranks>: precompile on the case's first node, retrying once (OCCA's parser is not
# thread safe; kernels a failed try built are cached).
build() {
    local casename=$1 ntasks=$2 attempt status=1
    for attempt in 1 2; do
        log "precompilation"
        NEKRS_JITC_NTHREADS=$jitc_nthreads mpiexec --no-vni --hostfile build-nodes-$jobid \
            -n $ranks_per_node -ppn $ranks_per_node --cpu-bind=list:$cpu_bind_list \
            ./.lhelper $bin --setup $casename --backend dpcpp --device-id 0 --build-only $ntasks
        status=$?
        [ $status -ne 0 ] || break
        rm -f core
    done
    return $status
}

# run_watched <case> <ranks>: the run, killed if its log stops changing for STALL_S (returns 124).
run_watched() {
    local casename=$1 ntasks=$2 pid now age
    mpiexec --no-vni --hostfile nodes-$jobid \
        -n $ntasks -ppn $ranks_per_node --cpu-bind=list:$cpu_bind_list \
        ./.lhelper $bin --setup $casename --backend dpcpp --device-id 0 &
    pid=$!
    while kill -0 $pid 2>/dev/null; do
        sleep 60
        now=$(date +%s)
        age=$(( now - $(stat -c %Y logfile-$jobid) ))
        if [ $age -gt $STALL_S ]; then
            log "STALL: log silent for $age s, killing the run (mpiexec pid $pid)"
            kill -TERM $pid 2>/dev/null; sleep 60; kill -KILL $pid 2>/dev/null
            wait $pid 2>/dev/null
            return 124
        fi
    done
    wait $pid
}

# run_case <dir> <first node index> <number of nodes>: build, run, and on a stall restart from the
# newest complete checkpoint. Everything goes to <dir>/logfile-<job> (the monitor reads it).
run_case() {
    local dir=$1 first=$2 n=$3 casename
    casename=$(case_name "$dir")
    local ntasks=$((n * ranks_per_node)) status=1 try size nscalar ldimt
    cd $dir || { log "run_case: cannot cd to $dir"; return 1; }
    echo $jobid > .running
    for try in $(seq 0 $MAX_RETRY); do
        # Hostfiles are (re)written for every attempt: prepare-restart.sh moves the root's
        # nodes-* into part<N>/ with the stalled series (9134627's Bo20 retry died of that).
        printf "%s\n" "${hosts[@]:first:n}" > nodes-$jobid
        head -1 nodes-$jobid > build-nodes-$jobid
        {
            log "attempt $try on $n nodes ($ntasks ranks): $(tr '\n' ' ' < nodes-$jobid)"
            log "startFrom: $(grep -E '^startFrom' $casename.par) -> $(readlink restart.fld)  dt: $(grep -E '^dt' $casename.par)  data.csv t=$(last_t .)"
            build $casename $ntasks
            status=$?
            # An interpolated restart (startFrom = <file>+int) needs ldimt one larger than the
            # number of scalars (see submit-bundle-frontier.sh).
            size=.cache/nek5000/SIZE
            if [ $status -eq 0 ] && grep -q '^startFrom *=.*+int' $casename.par && [ -f $size ]; then
                nscalar=$(awk -F= '/^scalars *=/ {print split($2, a, ",")}' $casename.par)
                ldimt=$(sed -n 's/.*parameter (ldimt=\([0-9]*\)).*/\1/p' $size)
                if [ -n "$nscalar" ] && [ -n "$ldimt" ] && [ "$ldimt" -le "$nscalar" ]; then
                    sed -i "s/parameter (ldimt=$ldimt)/parameter (ldimt=$((nscalar + 1)))/" $size
                    log "ldimt $ldimt -> $((nscalar + 1)) for the interpolated restart"
                    build $casename $ntasks
                    status=$?
                fi
            fi
            if [ $status -eq 0 ]; then
                log "actual run"
                run_watched $casename $ntasks
                status=$?
            fi
            log "exit status $status"
        } >> logfile-$jobid 2>&1
        [ $status -eq 124 ] || break                       # only a hang is worth retrying
        reached_end . && break
        [ $(walltime_left) -gt $MIN_LEFT_S ] || break
        mkdir -p stalled-$jobid-$try && mv logfile-$jobid stalled-$jobid-$try/
        $scripts/prepare-restart.sh $dir > stalled-$jobid-$try/prepare-restart.log 2>&1 || break
    done
    echo $status > .status-$jobid
    rm -f build-nodes-$jobid
    [ "$(cat .running 2>/dev/null)" = "$jobid" ] && rm -f .running
    return $status
}

# prepare <dir>: clear stale ownership markers and arm the restart from the newest checkpoint
# (prepare-restart.sh: root series -> part<N>/, restart.fld, data*.csv trimmed to the restart time).
# A restart the watchdog's prepare-restart.sh already armed (restart.fld = the newest part's last
# checkpoint, root series empty) is left alone; prepare-restart.sh is only run when there is a new
# series to move or restart.fld is stale. Checkpoint globs take exactly five digits, so a
# <file>.incomplete that prepare-restart.sh moved aside is not mistaken for one.
prepare() {
    local d=$1 casename lp last
    casename=$(case_name "$d")
    rm -f $d/.running $d/.claimed-elsewhere
    if compgen -G "$d/${casename}0.f[0-9][0-9][0-9][0-9][0-9]" > /dev/null; then
        $scripts/prepare-restart.sh $d || return 1
    elif compgen -G "$d/part*/${casename}0.f[0-9][0-9][0-9][0-9][0-9]" > /dev/null; then
        lp=$(cd $d && ls -d part[0-9]* | sort -V | tail -1)
        last=$(cd $d && ls $lp/${casename}0.f[0-9][0-9][0-9][0-9][0-9] 2>/dev/null | sort | tail -1)
        if [ -n "$last" ] && [ "$(readlink $d/restart.fld)" = "$last" ] && grep -q '^startFrom *= *restart.fld' $d/$casename.par; then
            log "$d: restart already armed at $last"
        else
            $scripts/prepare-restart.sh $d || return 1
        fi
    fi
}
