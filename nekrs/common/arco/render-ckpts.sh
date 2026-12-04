#!/bin/bash
# render-ckpts.sh <case dir> [max]: frames for a case's checkpoints that have none, on arco, with
# ../render-ckpts.sh and the arco ParaView set-up of eo-arco-lib.sh (5.13 statistics, 6.0 OSMesa
# frames, X client libraries from $OPT/xlibs). Runs on the login node (an Nk60 frame takes ~70 s
# and ~20 GB) or in a 1-GPU job (arco takes no job without a GPU).
set -u
R=/ibmstor/scratch/libenj/answinter26
OPT=/ibmstor/scratch/libenj/opt
HERE=$(dirname "$(readlink -f "$0")")
COMMON=${COMMON_DIR:-}
if [ -z "$COMMON" ]; then
    if [ -f "$HERE/../render-ckpts.sh" ]; then
        COMMON=$(cd "$HERE/.." && pwd)
    elif [ -f "$R/bubble-nekRS/nekrs/common/render-ckpts.sh" ]; then
        COMMON=$R/bubble-nekRS/nekrs/common
    fi
fi
target=${COMMON:-$R/tools}/render-ckpts.sh
if [ ! -f "$target" ] || [ "$(readlink -f "$target" 2>/dev/null)" = "$(readlink -f "$0")" ]; then
    echo "render-ckpts.sh: set COMMON_DIR to nekrs/common/ (or clone at \$R/bubble-nekRS)" >&2
    exit 1
fi
FPV=$OPT/ParaView-6.0.1-MPI-Linux-Python3.12-x86_64
export LD_LIBRARY_PATH=$OPT/xlibs/usr/lib64:$FPV/lib/mesa:${LD_LIBRARY_PATH:-}
export WATCH_DIR=${WATCH_DIR:-$([ -d "$R/watch" ] && echo "$R/watch" || echo "$COMMON/watch")}
export PPV=$OPT/ParaView-5.13.3-osmesa-MPI-Linux-Python3.10-x86_64 FPV
exec nice -n 10 bash "$target" "$@"
