# arco job tooling

The Aurora job library (`../aurora/`) adapted for arco (INL HPC: Slurm, 20 nodes of 8 H200 GPUs
(144 GB) and 64 CPUs, OpenMPI). Same functions and rules as on Aurora: restart from the newest
complete checkpoint (size from its header), stall watchdog, shared in-job frame watcher
(`../watch/`), and `../render-ckpts.sh` for anything left without a frame.

| File | Does |
|---|---|
| `eo-arco-lib.sh` | environment (modules, nekRS-LS a48ee9fc5), ParaView set-up, `prepare`, `start_watcher`, `run_case` with the watchdog |
| `run-case.sbatch` | one case on one or two nodes: prepare, watcher, run, wrap up |
| `submit-arco.sh` | `submit-arco.sh <case> <gpus> <hours> [keep]`: (re)submits a case, refuses one with a live job |
| `render-ckpts.sh` | wraps `../render-ckpts.sh` with the arco ParaView set-up, on the login node or in a 1-GPU job |
| `stop-at.sh` | `stop-at.sh <case> <job> <t>`: cancels a job once the case has a complete checkpoint at t and its frame (login node) |
| `mpitest.c` | a one-minute check of a (multi-node) launch: placement, GPUs, cross-node ping-pong, allreduce |

## Deployment

On arco (`R=/ibmstor/scratch/libenj/<campaign-name>`), keep a checkout at `$R/bubble-nekRS` (providing
`nekrs/common/` and `nekrs/common/watch/`, used directly by `render-ckpts.sh`), or deploy flat copies into
`$R/tools/` and `$R/watch/`:

* `$R/tools/`: `eo-arco-lib.sh`, `run-case.sbatch`, `submit-arco.sh`, `render-ckpts.sh`,
  `stop-at.sh`, and `mpitest` (compiled with `mpicc` from `mpitest.c`), plus `prepare-restart.sh`,
  `branch-start.sh`, and `add-coords.py` from `nekrs/common/`.
* `$R/watch/`: `ckpt_watch.py`, `run_watch.sh`, `frame_one.py`, and `animate.py` from
  `nekrs/common/watch/`.
* `/ibmstor/scratch/libenj/opt/`:
  * `ParaView-5.13.3-osmesa-MPI-Linux-Python3.10-x86_64` — statistics (`pvbatch post`, `pvpython merge`)
  * `ParaView-6.0.1-MPI-Linux-Python3.12-x86_64` — frames (`--opengl-window-backend OSMesa`)
  * `xlibs/usr/lib64` — X11 client libraries (see below)
  * `ffmpeg -> ffmpeg-7.0.2-amd64-static` — johnvansickle.com static build (`bin/` holds links)
  * `pyenv` — uv venv with numpy, for `add-coords.py` (arco's system python3 has none)

**ParaView on arco.** Both builds are the paraview.org binaries (`curl` works from the login node).
The 5.13/6.0 split was inherited from Aurora (where 5.13.2 segfaults rendering on compute nodes
and 6.0.0 hangs on GPUs through EGL); both builds on arco include OSMesa, and 5.13.3 for `post` /
6.0.1 for `frames` is kept until single-version rendering is tested there. Neither starts as shipped:
they link `libX11`, `libXcursor`, `libXfixes`, `libXrender` (and Mesa's `libGL` needs `libXext` and
more), which arco does not install. They come from the Rocky 10 RPMs, unpacked without root:

```bash
cd /ibmstor/scratch/libenj/opt/xlibs/rpms
dnf download --destdir . libX11 libX11-common libXcursor libXfixes libXrender libxcb libXau \
    libXext libXxf86vm libXdamage libxshmfence libdrm libXi libXt libSM libICE libXtst
cd .. && for r in rpms/*.rpm; do rpm2cpio $r | cpio -idm; done
```

and `LD_LIBRARY_PATH=$OPT/xlibs/usr/lib64:$OPT/ParaView-6.0.1-MPI-Linux-Python3.12-x86_64/lib/mesa`
(6.0.1's bundled Mesa supplies `libGL`). Nothing is drawn through X: every pvbatch runs with
`--force-offscreen-rendering`, and 6.0.1 renders through OSMesa (`LIBGL_ALWAYS_SOFTWARE=1`); its
EGL path is absent on the login node (it warns and falls back). An Nk60 frame (statistics, merge,
frame) takes ~70 s and ~20 GB on the login node.

## Rules specific to arco

* **Every job must request a GPU**, `--wckey=neup` (account `external`). A user may hold
  **16 GPUs** in all, whatever the job count; 7 days per job.
* **One case per node** (or two nodes per case). Cases sharing a node contend for its 64 CPUs
  (three Eo 0.25 cases on one node ran 4x slower each), so `submit-arco.sh` asks for 8 CPUs per GPU:
  all 64 for 8 GPUs. `eo-arco-lib.sh` reads Slurm's cgroup-assigned CPU list on the first node via
  `taskset -cp $$` and pins the watcher's rendering (`WATCH_CORES`) to the last 16 of those
  assigned CPU IDs, so it never steps outside Slurm's allocation even on `< 8` GPU jobs (nekRS
  itself runs 8 MPI ranks with `OMP_NUM_THREADS=1` and `--bind-to none`, leaving ~56 cores idle).
* **MPI.** On one node the launch is the one every arco run before 2026-12 used: OpenMPI, shared
  memory only (`--mca pml ob1 --mca btl self,vader --mca mtl ^ofi`), no binding. The default OFI MTL
  deadlocks at 4+ ranks. A case can span whole nodes (`submit-arco.sh <case> 16 ...`). The compute
  nodes reach each other only over InfiniBand: 4x NDR per node (mlx5_0-3), with IP over IB on
  ibs1/ibs2/ibs5/ibs7 (10.48.40.0/21). Their Ethernet port (eno1np0, 172.16.1.x) does not route
  between nodes, which is why an earlier default multi-node launch failed with "No route to host".
  `set_mpi` therefore keeps the launcher on one IB interface, `ARCO_IF` (default ibs2), and places 8
  ranks per node, with `ARCO_MPI` choosing the transport between ranks: `tcp` (ob1, TCP over
  `ARCO_IF`; the default) or `verbs` (cm + libfabric `verbs;ofi_rxm`). It must be ibs2: the four
  interfaces share one subnet and the kernel sends everything for it out of the lowest-metric route,
  ibs2, so a connection bound to another interface gets its replies on another rail. With ibs1 some
  node pairs worked and others could not start the second node's daemon (job 21456); with ibs2 the
  failing pair works. `run-case.sbatch` runs `mpitest` across the nodes before a multi-node run and,
  if it fails, resubmits the case on one node. nekRS over verbs hung (test job 21442), and on the
  login node the verbs MTL timed out connecting even at 2 ranks: use tcp. nekRS stages MPI through
  host memory here (`NEKRS_GPU_MPI = 0` in nekrs.conf). Eo 20 Nk60 ran 0.622 s/step on 2 x 4 GPUs
  against 0.553 on one node of 8 (job 21442).
* **Scratch has room** (`/ibmstor/scratch`, ~900 TB free), so `submit-arco.sh` keeps every 0.1
  checkpoint by default (`keep = all`): frames are rendered in the job, nothing is pruned.
* The login node is reached only through the WSL control master, never by a fresh login (SecurID;
  repeated BatchMode attempts got the campaign's hosts IP-banned at INL in 2026-11).
* Measured on 8 H200s: Eo 0.25 Nk60 (154,652 elements, 53M GLL points) at 0.178 s/step, Eo 4
  Nk60 (212,064 elements, 73M points, job 21000) at 0.24 s/step and Eo 20 Nk60 (596,848 elements,
  205M points, job 21027) at 0.55 s/step. On 16 H200s over two nodes (tcp, ibs2) Eo 20 Nk60 runs at
  0.398 s/step (job 21466, steps 401-1200), 1.39x one node, and initialises in 428 s instead of 930.
