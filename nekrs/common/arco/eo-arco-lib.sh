# eo-arco-lib.sh -- the Aurora job library (../aurora/eo-bundle-lib.sh) for arco (INL: Slurm, nodes
# of 8 H200 GPUs, one or two per case, OpenMPI). Source it from run-case.sbatch; it defines the
# environment, then prepare, start_watcher, stop_watchers and run_case, which behave as on Aurora:
#   * prepare <dir>: clear stale markers and arm the restart from the newest complete checkpoint
#     (prepare-restart.sh), leaving an already armed restart alone;
#   * start_watcher <dir> <keep times> <limit GB>: the in-job frame watcher (watch/ckpt_watch.py),
#     with ParaView from $OPT (see pv_env below) and a static ffmpeg;
#   * run_case <dir> <ranks>: build, run under the stall watchdog, and on a hang restart from the
#     newest complete checkpoint, up to MAX_RETRY times.
# Deployed at $R/tools/eo-arco-lib.sh on arco, with prepare-restart.sh alongside it (or run from
# a repo checkout with ../ and ../watch/; see README.md here).
#
# On one node the MPI launch is the one every arco run before 2026-12 used (job 19875 and
# earlier): shared-memory transport only, no binding. Several cases on one node contend for its 64
# CPUs (Bo0.25 per-case cost went up 4x with three on a node), so a case takes whole nodes: 8 GPUs
# and all 64 CPUs each. A case may span nodes (set_mpi below).
R=/ibmstor/scratch/libenj/answinter26
OPT=/ibmstor/scratch/libenj/opt
_eo_arco_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
if [ -x "$_eo_arco_dir/../prepare-restart.sh" ]; then
    scripts=$(cd "$_eo_arco_dir/.." && pwd)
    watch_dir=$scripts/watch
else
    scripts=$R/tools
    watch_dir=$R/watch
fi
module load cuda/13.4.2-iczm gcc/14.3.1 cmake/4.4.3 openmpi/5.0.10_gcc14.3.1
ulimit -s unlimited
ulimit -c 0
export NEKRS_HOME=/ibmstor/scratch/libenj/nekrs-ls-a48ee9fc5
export PATH=$NEKRS_HOME/bin:$PATH
bin=$NEKRS_HOME/bin/nekrs
jobid=$SLURM_JOB_ID
jitc_nthreads=8
STALL_S=${STALL_S:-2400}
MAX_RETRY=${MAX_RETRY:-2}
MIN_LEFT_S=${MIN_LEFT_S:-5400}
watch_pids=() watch_stops=()

log() { echo "$(date '+%m-%d %H:%M:%S') $*"; }

# set_mpi <nodes> <ranks per node>: the mpiexec command line, in $mpi.
# One node: shared memory only (btl self,vader), as every earlier arco run.
# Several nodes: the compute nodes reach each other only over InfiniBand (4x NDR per node, mlx5_0-3,
# IP over IB as ibs1/ibs2/ibs5/ibs7 on 10.48.40.0/21). Their Ethernet port (eno1np0, 172.16.1.x)
# does not route between nodes, which is why a default multi-node launch failed in 2026-11 with
# "No route to host". So the launcher's own traffic (PRRTE) goes over one IB interface, ARCO_IF
# (default ibs2), ranks are placed <ranks per node> per node, and ARCO_MPI picks the transport
# between ranks:
#   tcp    ob1: shared memory within a node, TCP over ARCO_IF between nodes (the default);
#   verbs  cm + libfabric verbs;ofi_rxm, native InfiniBand for every message (hangs in nekRS:
#          test job 21442).
# Why ibs2: the four interfaces share one subnet, and the kernel sends everything for it out of the
# lowest-metric route, ibs2 on the nodes checked (c08, c16). Bound to another interface, a connection
# arrives on that rail but its replies leave on ibs2, which works for some node pairs and not others:
# with ibs1, c05+c09 and c08+c18 worked, c08+c16, c06+c08 and c06+c16 did not (job 21456 failed to
# start its second node's daemon); with ibs2, c08+c16 works (diagnostic job 21464).
# nekRS stages its MPI traffic through host memory here (NEKRS_GPU_MPI = 0 in nekrs.conf), so
# neither needs a GPU-aware transport. tools/mpitest checks a launch in a minute.
set_mpi() {
    local nodes=$1 ppn=$2
    if [ "$nodes" -le 1 ]; then
        mpi=(mpiexec --use-hwthread-cpus --oversubscribe --bind-to none --mca pml ob1 --mca btl self,vader --mca mtl ^ofi -x OMP_NUM_THREADS=1)
        return 0
    fi
    local ifc=${ARCO_IF:-ibs2}
    mpi=(mpiexec --use-hwthread-cpus --bind-to none --map-by ppr:$ppn:node:OVERSUBSCRIBE --prtemca oob_tcp_if_include $ifc -x OMP_NUM_THREADS=1)
    case ${ARCO_MPI:-tcp} in
        tcp) mpi+=(--mca pml ob1 --mca btl self,vader,tcp --mca mtl ^ofi --mca btl_tcp_if_include $ifc) ;;
        verbs) mpi+=(--mca pml cm --mca mtl ofi --mca mtl_ofi_provider_include "verbs;ofi_rxm" -x "FI_PROVIDER=verbs;ofi_rxm") ;;
        *) log "set_mpi: unknown ARCO_MPI '$ARCO_MPI'"; return 1 ;;
    esac
}
nodes=${SLURM_JOB_NUM_NODES:-1}
set_mpi $nodes ${SLURM_GPUS_ON_NODE:-8}
walltime_left() { echo $(( BUBBLE_STOP_AT + 600 - $(date +%s) )); }
last_t() { tail -1 "$1/data.csv" 2>/dev/null | cut -d, -f1; }
reached_end() {
    local end t
    end=$(awk -F= '/^endTime/ {print $2+0}' "$1/bubble.par")
    t=$(last_t "$1")
    [ -n "$t" ] && awk -v a="$t" -v b="$end" 'BEGIN {exit !(a >= b - 1e-3)}'
}

# ParaView on arco (2026-11-30): two versions inherited from Aurora, where 5.13.2 is used for
# statistics (its renderer segfaults on compute nodes) and 6.0.0 with OSMesa renders frames (6.0.0
# hangs on GPUs through EGL). On arco both builds are paraview.org OSMesa-capable binaries; 5.13.3
# was kept for post/merge and 6.0.1 for OSMesa frames until single-version rendering is tested
# there. Neither runs on arco as shipped: both link the X11/GLX client libraries, which arco lacks.
# $OPT/xlibs holds them, unpacked from the Rocky 10 RPMs (dnf download libX11 libXcursor libXfixes
# libXrender libxcb libXau libXext libXxf86vm libXdamage libxshmfence libdrm libXi libXt libSM
# libICE libXtst; rpm2cpio | cpio), and 6.0's own lib/mesa supplies libGL. No frame is ever drawn
# through X: pvbatch runs with --force-offscreen-rendering and 6.0 with the OSMesa backend.
PPV=$OPT/ParaView-5.13.3-osmesa-MPI-Linux-Python3.10-x86_64
FPV=$OPT/ParaView-6.0.1-MPI-Linux-Python3.12-x86_64
pv_ld=$OPT/xlibs/usr/lib64:$FPV/lib/mesa

# The watcher renders on the last 16 CPUs of the job's allocation, 8 threads per render.
cpus=$(taskset -cp $$ | sed 's/.*: //')
watch_cores=$(python3 -c "
import sys
ids = []
for part in sys.argv[1].split(','):
    a, _, b = part.partition('-')
    ids += range(int(a), int(b or a) + 1)
print(','.join(map(str, ids[-16:])))" "$cpus")

start_watcher() {
    local d=$1 keep=$2 lim=$3 stop=$1/.watch-stop-$jobid
    mkdir -p "$d/.watch"
    rm -f "$stop"
    LD_LIBRARY_PATH=$pv_ld:${LD_LIBRARY_PATH:-} \
        WATCH_KEEP="$keep" WATCH_LIMIT_GB=$lim WATCH_MAX_PARALLEL=${WATCH_MAX_PARALLEL:-2} \
        WATCH_POST_PV=$PPV WATCH_FRAME_PV=$FPV \
        WATCH_CORES=$watch_cores WATCH_THREADS=8 WATCH_HOME_FS=/nonexistent FFMPEG_DIR=$OPT/ffmpeg \
        ANIMATE_PY=${ANIMATE_PY:-$watch_dir/animate.py} \
        "$watch_dir/run_watch.sh" "$stop" "$d" > "$d/.watch/watch-$jobid.log" 2>&1 &
    watch_pids+=($!) watch_stops+=("$stop")
    log "watcher for $d started (pid $!, keep $(echo $keep | wc -w) times from '${keep%% *}', limit $lim GB, cores $watch_cores)"
}

stop_watchers() {
    local s p i
    for s in "${watch_stops[@]}"; do touch "$s"; done
    for p in "${watch_pids[@]}"; do
        for i in $(seq 1 150); do kill -0 $p 2>/dev/null || break; sleep 10; done
        kill $p 2>/dev/null && log "watcher $p still busy after 1500 s, stopped"
    done
}

# build <case> <ranks>: precompile for <ranks>, retried once. Each attempt is capped at BUILD_S
# (default 30 min): on two nodes a failed build's MPI_Abort can leave mpiexec hanging instead of
# exiting (test job 21129, 2026-12-01, sat out its 2 h limit that way).
build() {
    local casename=$1 n=$2 attempt status=1
    for attempt in 1 2; do
        log "precompilation"
        NEKRS_JITC_NTHREADS=$jitc_nthreads timeout ${BUILD_S:-1800} "${mpi[@]}" -n $n $bin --setup $casename --backend CUDA --build-only $n
        status=$?
        [ $status -ne 0 ] || break
    done
    return $status
}

run_watched() {   # run_watched <case> <ranks>: the run, killed if its log stops changing for STALL_S
    local casename=$1 n=$2 pid now age
    "${mpi[@]}" -n $n $bin --setup $casename --backend CUDA &
    pid=$!
    while kill -0 $pid 2>/dev/null; do
        sleep 60
        now=$(date +%s)
        age=$(( now - $(stat -c %Y logfile-arco-$jobid) ))
        if [ $age -gt $STALL_S ]; then
            log "STALL: log silent for $age s, killing the run (mpiexec pid $pid)"
            kill -TERM $pid 2>/dev/null; sleep 60; kill -KILL $pid 2>/dev/null
            wait $pid 2>/dev/null
            return 124
        fi
    done
    wait $pid
}

# run_case <dir> <ranks>: build, run, and on a stall restart from the newest complete checkpoint.
# Everything goes to <dir>/logfile-arco-<job> (the campaign monitor reads logfile-*).
run_case() {
    local dir=$1 n=$2 casename=bubble status=1 try size nscalar ldimt
    cd $dir || { log "run_case: cannot cd to $dir"; return 1; }
    echo $jobid > .running
    for try in $(seq 0 $MAX_RETRY); do
        {
            log "attempt $try on $(hostname -s), $n ranks"
            log "startFrom: $(grep -E '^startFrom' $casename.par) -> $(readlink restart.fld)  dt: $(grep -E '^dt' $casename.par)  data.csv t=$(last_t .)"
            build $casename $n
            status=$?
            # An interpolated restart (startFrom = <file>+int) needs ldimt one larger than the number
            # of scalars (see ../frontier/submit-bundle.sh).
            size=.cache/nek5000/SIZE
            if [ $status -eq 0 ] && grep -q '^startFrom *=.*+int' $casename.par && [ -f $size ]; then
                nscalar=$(awk -F= '/^scalars *=/ {print split($2, a, ",")}' $casename.par)
                ldimt=$(sed -n 's/.*parameter (ldimt=\([0-9]*\)).*/\1/p' $size)
                if [ -n "$nscalar" ] && [ -n "$ldimt" ] && [ "$ldimt" -le "$nscalar" ]; then
                    sed -i "s/parameter (ldimt=$ldimt)/parameter (ldimt=$((nscalar + 1)))/" $size
                    log "ldimt $ldimt -> $((nscalar + 1)) for the interpolated restart"
                    build $casename $n
                    status=$?
                fi
            fi
            if [ $status -eq 0 ]; then
                log "actual run"
                run_watched $casename $n
                status=$?
            fi
            log "exit status $status"
        } >> logfile-arco-$jobid 2>&1
        [ $status -eq 124 ] || break
        reached_end . && break
        [ $(walltime_left) -gt $MIN_LEFT_S ] || break
        mkdir -p stalled-$jobid-$try && mv logfile-arco-$jobid stalled-$jobid-$try/
        $scripts/prepare-restart.sh $dir > stalled-$jobid-$try/prepare-restart.log 2>&1 || break
    done
    echo $status > .status-$jobid
    [ "$(cat .running 2>/dev/null)" = "$jobid" ] && rm -f .running
    return $status
}

# prepare <dir>: as on Aurora (eo-bundle-lib.sh): arm the restart from the newest complete
# checkpoint, leaving an armed restart alone.
prepare() {
    local d=$1 lp last
    rm -f $d/.running $d/.claimed-elsewhere
    if compgen -G "$d/bubble0.f[0-9][0-9][0-9][0-9][0-9]" > /dev/null; then
        $scripts/prepare-restart.sh $d || return 1
    elif compgen -G "$d/part*/bubble0.f[0-9][0-9][0-9][0-9][0-9]" > /dev/null; then
        lp=$(cd $d && ls -d part[0-9]* | sort -V | tail -1)
        last=$(cd $d && ls $lp/bubble0.f[0-9][0-9][0-9][0-9][0-9] 2>/dev/null | sort | tail -1)
        if [ -n "$last" ] && [ "$(readlink $d/restart.fld)" = "$last" ] && grep -q '^startFrom *= *restart.fld' $d/bubble.par; then
            log "$d: restart already armed at $last"
        else
            $scripts/prepare-restart.sh $d || return 1
        fi
    fi
}
