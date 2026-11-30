# arco job tooling

The Aurora job library (`../aurora/`) for arco (INL HPC: Slurm, 20 nodes of 8 H200 GPUs (144 GB)
and 64 CPUs, OpenMPI). Same functions and rules as on Aurora: restart from the newest complete
checkpoint (size from its header), stall watchdog, in-job frame watcher (`../aurora/watch/`),
`render-ckpts.sh` for anything left without a frame.

| File | Does |
|---|---|
| `eo-arco-lib.sh` | environment (modules, nekRS-LS a48ee9fc5), ParaView set-up, `prepare`, `start_watcher`, `run_case` with the watchdog |
| `run-case.sbatch` | one case on one node: prepare, watcher, run, wrap up |
| `submit-arco.sh` | `submit-arco.sh <case> <gpus> <hours> [keep]`: (re)submits a case, refuses one with a live job |
| `render-arco.sh` | `../aurora/render-ckpts.sh` with the arco ParaView set-up, on the login node or in a 1-GPU job |

## Deployment

```
R=/ibmstor/scratch/libenj/answinter26
$R/tools/   eo-arco-lib.sh run-case.sbatch submit-arco.sh render-arco.sh      <- this directory
            prepare-restart.sh (../)  render-ckpts.sh clean_csv.py (../aurora/)
            branch-start.sh add-coords.py (scripts/)
$R/watch/   ckpt_watch.py run_watch.sh frame_one.py animate_ms.py              <- ../aurora/watch/
/ibmstor/scratch/libenj/opt/
    ParaView-5.13.3-osmesa-MPI-Linux-Python3.10-x86_64   statistics (pvbatch post, pvpython merge)
    ParaView-6.0.1-MPI-Linux-Python3.12-x86_64           frames (--opengl-window-backend OSMesa)
    xlibs/usr/lib64     X11 client libraries (see below)
    ffmpeg -> ffmpeg-7.0.2-amd64-static (johnvansickle.com static build; bin/ holds links)
    pyenv               uv venv with numpy, for add-coords.py (arco's python3 has none)
```

**ParaView on arco.** Both builds are the paraview.org binaries (`curl` works from the login node).
Neither starts as shipped: they link `libX11`, `libXcursor`, `libXfixes`, `libXrender` (and Mesa's
`libGL` needs `libXext` and more), which arco does not install. They come from the Rocky 10 RPMs,
unpacked without root:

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
* **One case per node.** Cases sharing a node contend for its 64 CPUs (three Eo 0.25 cases on one
  node ran 4x slower each), so `submit-arco.sh` asks for 8 CPUs per GPU: all 64 for 8 GPUs. The
  watcher renders on the last 16 of them.
* **Single-node MPI.** The launch is the one every arco run has used: OpenMPI, shared-memory
  transport only (`--mca pml ob1 --mca btl self,vader --mca mtl ^ofi`), no binding. A case never
  spans nodes; two-node runs are untested.
* **Scratch has room** (`/ibmstor/scratch`, ~900 TB free), so `submit-arco.sh` keeps every 0.1
  checkpoint by default (`keep = all`): frames are rendered in the job, nothing is pruned.
* The login node is reached only through the WSL control master, never by a fresh login (SecurID;
  repeated BatchMode attempts got the campaign's hosts IP-banned at INL in 2026-11).
* Measured on 8 H200s: Eo 0.25 Nk60 (154,652 elements, 53M GLL points) at 0.178 s/step and Eo 4
  Nk60 (212,064 elements, 73M points, job 21000) at 0.24 s/step, i.e. ~37M points per GPU-second.
