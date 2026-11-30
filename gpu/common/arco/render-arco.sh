#!/bin/bash
# render-arco.sh <case dir> [max]: frames for a case's checkpoints that have none, on arco, with
# ../aurora/render-ckpts.sh and the arco ParaView set-up of eo-arco-lib.sh (5.13 statistics, 6.0
# OSMesa frames, X client libraries from $OPT/xlibs). Runs on the login node (an Nk60 frame takes
# ~70 s and ~20 GB) or in a 1-GPU job (arco takes no job without a GPU).
set -u
R=/ibmstor/scratch/libenj/answinter26
OPT=/ibmstor/scratch/libenj/opt
FPV=$OPT/ParaView-6.0.1-MPI-Linux-Python3.12-x86_64
export LD_LIBRARY_PATH=$OPT/xlibs/usr/lib64:$FPV/lib/mesa:${LD_LIBRARY_PATH:-}
export RENDER_TOOLS=$R/tools PPV=$OPT/ParaView-5.13.3-osmesa-MPI-Linux-Python3.10-x86_64 FPV
exec nice -n 10 bash $R/tools/render-ckpts.sh "$@"
