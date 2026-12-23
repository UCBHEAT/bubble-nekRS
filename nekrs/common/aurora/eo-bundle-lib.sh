# eo-bundle-lib.sh -- shared pieces of the Aurora single-bubble job scripts. Source it from a PBS
# script (or use submit-bundle.sh to generate one); it defines the environment, then the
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

# Environment of ALCF's nekRS launcher for Aurora, nrsqsub (github.com/Nek5000/nekRS_HPCsupport,
# Aurora/nrsqsub, 18bf390e). Our earlier extra FI_CXI_*/FI_MR_CACHE_* settings, mpiexec --no-vni,
# MPIR_CVAR_PROGRESS_TIMEOUT=0 and a CPU bind list that included core 0 are gone; the run stalls of
# 2026-11/12 were mid-step MPI hangs (MPI_Allreduce, oogs) under that environment.
export TZ='/usr/share/zoneinfo/US/Central'
export FI_CXI_RX_MATCH_MODE=hybrid          # required by parRSB
export UR_L0_USE_COPY_ENGINE=0              # nrsqsub: workaround for a Level Zero runtime bug
export NEKRS_CACHE_BCAST=${NEKRS_CACHE_BCAST:-1}   # JIT cache broadcast to node-local /tmp
export NEKRS_LOCAL_TMP_DIR=/tmp/
export ROMIO_HINTS=.romio_hint              # relative to the case directory (written by run_case)
export MPICH_MPIIO_STATS=1
export NEKRS_HOME=${NEKRS_HOME:-/home/benl/.local/nekrs-ls-3980f43e0}
export NEKRS_GPU_MPI=0
export MPICH_GPU_SUPPORT_ENABLED=0
export OCCA_DPCPP_COMPILER_FLAGS="-O3 -fsycl -fsycl-targets=intel_gpu_pvc -ftarget-register-alloc-mode=pvc:auto -fma"

ranks_per_node=12
cpu_bind_list=1-8:9-16:17-24:25-32:33-40:41-48:53-60:61-68:69-76:77-84:85-92:93-100   # nrsqsub
jitc_nthreads=8
bin=$NEKRS_HOME/bin/nekrs
jobid=${PBS_JOBID%%.*}
STALL_S=${STALL_S:-2400}        # log silent this long => the run is hung (a 13.5 GB write takes ~130 s)
MAX_RETRY=${MAX_RETRY:-2}
MIN_LEFT_S=${MIN_LEFT_S:-5400}  # do not (re)start a run with less walltime than this left
watch_pids=() watch_stops=()

log() { echo "$(date '+%m-%d %H:%M:%S') $*"; }

# lost_nodes <logfile>: the nodes the launcher (PALS) says it lost contact with, one per line. It ends
# what it launched then, although nothing is wrong with that itself. Its three messages so far:
#   ping RPC timeout from <lost> after 120s                      (9235011, 2026-12-23)
#   ping failed on <other>: No reply from <lost> after 97s       (9180126, 2026-12-11)
#   start failed on <lost>: No reply from shepherd after 108s    (9234968, 2026-12-19)
lost_nodes() {
    local node='x[0-9]+c[0-9]+s[0-9]+b[0-9]+n[0-9]+'
    tail -c 200000 "$1" 2>/dev/null | LC_ALL=C sed -nE \
        -e "s/^.*RPC timeout from ($node).*/\1/p" \
        -e "s/^.*No reply from ($node).*/\1/p" \
        -e "s/^.*failed on ($node)[^:]*: No reply from shepherd.*/\1/p" | sort -u
}

# without <lost nodes> <host>...: the hosts that are not among the lost nodes, one per line.
without() {
    local lost=$1 h
    shift
    for h in "$@"; do grep -qx "${h%%.*}" <<< "$lost" || echo "$h"; done
}

# good_hosts: hosts=(nodes whose 6 GPUs pass a SYCL kernel), from $gpucheck_dir/.gpucheck. If the
# launcher cannot reach one node, none of them reports, which would end the job here: repeat the check
# without that node.
good_hosts() {
    local all left h lost try
    mapfile -t all < <(awk '!seen[$0]++' "$PBS_NODEFILE")
    left=("${all[@]}")
    for try in 1 2 3 4; do
        printf '%s\n' "${left[@]}" > "$gpucheck_dir/gpucheck-nodes-$jobid"
        # timeout: a node whose Level Zero set-up hangs (rather than erroring) would otherwise hold
        # the whole job here for its walltime without a single step.
        (cd "$gpucheck_dir" && timeout 300 mpiexec --hostfile "gpucheck-nodes-$jobid" -n ${#left[@]} -ppn 1 \
            ./.gpucheck 6 > "gpucheck-$jobid" 2>&1 || true)
        lost=$(lost_nodes "$gpucheck_dir/gpucheck-$jobid")
        [ -n "$lost" ] || break
        log "GPU check: launcher lost $(tr '\n' ' ' <<< "$lost")"
        mapfile -t left < <(without "$lost" "${left[@]}")
        [ ${#left[@]} -gt 0 ] || break
    done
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
        NEKRS_JITC_NTHREADS=$jitc_nthreads mpiexec --hostfile build-nodes-$jobid \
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
    mpiexec --hostfile nodes-$jobid \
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

# run_case <dir> <first node index> <number of nodes>: build, run, and on a stall, a CFL blow-up or a
# lost node restart from the newest complete checkpoint (after a lost node, without that node).
# Everything goes to <dir>/logfile-<job> (the monitor reads it).
run_case() {
    local dir=$1 first=$2 n=$3 casename
    casename=$(case_name "$dir")
    local ntasks=$((n * ranks_per_node)) status=1 try size nscalar ldimt
    local blowup target last_target same=0 lost
    local mine=("${hosts[@]:first:n}") keep
    cd $dir || { log "run_case: cannot cd to $dir"; return 1; }
    echo $jobid > .running
    # nrsqsub's MPI-IO hints (ROMIO_HINTS above). Its striping (16 x 2 MB) applies to files MPI-IO
    # creates, so a case folder striped wider with lfs setstripe keeps its own layout instead.
    local sc ss
    sc=$(lfs getstripe -d -c . 2>/dev/null | awk 'NF {print $1; exit}')
    ss=$(lfs getstripe -d -S . 2>/dev/null | awk 'NF {print $1; exit}')
    if ! [[ "$sc" =~ ^-?[0-9]+$ && "$ss" =~ ^[0-9]+$ ]] || [ "$sc" -ge 0 -a "$sc" -le 16 ]; then
        sc=16 ss=2097152
    fi
    printf '%s\n' 'romio_cb_write enable' 'romio_cb_read enable' 'cb_buffer_size 16777216' \
        'cb_config_list *:8' "striping_unit $ss" "striping_factor $sc" > .romio_hint
    last_target=$(readlink -f restart.fld 2>/dev/null || true)
    for try in $(seq 0 $MAX_RETRY); do
        blowup=0
        # Hostfiles are (re)written for every attempt: prepare-restart.sh moves the root's
        # nodes-* into part<N>/ with the stalled series (9134627's Bo20 retry died of that).
        printf "%s\n" "${mine[@]}" > nodes-$jobid
        head -1 nodes-$jobid > build-nodes-$jobid
        {
            log "attempt $try on $n nodes ($ntasks ranks): $(tr '\n' ' ' < nodes-$jobid)"
            log "startFrom: $(grep -E '^startFrom' $casename.par) -> $(readlink restart.fld)  dt: $(grep -E '^dt' $casename.par)  data.csv t=$(last_t .)"
            build $casename $ntasks
            status=$?
            # An interpolated restart (startFrom = <file>+int) needs ldimt one larger than the
            # number of scalars (see ../frontier/submit-bundle.sh).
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
                # MPICH's own hang detector (default MPIR_CVAR_PROGRESS_TIMEOUT) aborts the run
                # with "Progress TIMEOUT": treat it like a watchdog stall, so it is retried.
                if [ $status -ne 0 ] && [ $status -ne 124 ] && grep -q 'Progress TIMEOUT' logfile-$jobid; then
                    log "MPI progress timeout, treated as a stall"
                    status=124
                fi
                # A CFL blow-up (nekRS's "Unreasonable FLUID CFL" abort) is retried like a stall:
                # of the five that ended the 2026-12-17 runs, at or after a tail collapse, three
                # (Eo 4 Nk90 and Nk135, Eo 9 Nk135) did not come back on an unchanged restart from
                # the last checkpoint. The other two (Eo 9 Nk90 and Nk202) did: see same below.
                if [ $status -ne 0 ] && [ $status -ne 124 ] && tail -c 4000000 logfile-$jobid | grep -a -q 'Unreasonable FLUID CFL'; then
                    log "CFL blow-up, restarting from the newest complete checkpoint"
                    status=124
                    blowup=1
                fi
            fi
            # A node the launcher lost ends the build or the run: go on without it.
            if [ $status -ne 0 ] && [ $status -ne 124 ]; then
                lost=$(lost_nodes logfile-$jobid)
                if [ -n "$lost" ]; then
                    mapfile -t keep < <(without "$lost" "${mine[@]}")
                    log "launcher lost $(tr '\n' ' ' <<< "$lost"), ${#keep[@]} of $n nodes left"
                    if [ ${#keep[@]} -gt 0 ]; then
                        mine=("${keep[@]}")
                        n=${#mine[@]}
                        ntasks=$((n * ranks_per_node))
                        status=124
                        sleep ${LOST_WAIT_S:-60}     # let the launcher end the other ranks
                    fi
                fi
            fi
            log "exit status $status"
        } >> logfile-$jobid 2>&1
        [ $status -eq 124 ] || break                       # a hang, blow-up or lost node (see above)
        reached_end . && break
        [ $(walltime_left) -gt $MIN_LEFT_S ] || break
        mkdir -p stalled-$jobid-$try && mv logfile-$jobid stalled-$jobid-$try/
        $scripts/prepare-restart.sh $dir > stalled-$jobid-$try/prepare-restart.log 2>&1 || break
        # A second blow-up from the same checkpoint would only repeat: stop there.
        target=$(readlink -f restart.fld 2>/dev/null || true)
        if [ $blowup = 1 ] && [ "$target" = "$last_target" ]; then
            same=$((same + 1))
            if [ $same -ge 2 ]; then
                log "$dir: blew up twice from $target, not retrying"
                break
            fi
        else
            same=0
        fi
        last_target=$target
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
