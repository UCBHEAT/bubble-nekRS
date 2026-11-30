# Aurora job tooling

Job library, in-job frame watcher and frame renderers for nekRS-LS single-bubble runs on Aurora
(ALCF, PBS, 6 PVC GPUs and 12 ranks per node). Written for the Eo campaign of
`gpu/pid-mesh-sensitivity` (job scripts in `gpu/pid-mesh-sensitivity/aurora/`), but nothing in it is
specific to one case beyond the paths at the top of each file.

| File | Runs | Does |
|---|---|---|
| `eo-bundle-lib.sh` | sourced by a PBS script | environment, GPU check, per-case watchers, `run_case` with the stall watchdog |
| `watch/ckpt_watch.py` | in the job, one per case | renders every checkpoint, then deletes it (render-then-prune) |
| `watch/run_watch.sh` | in the job | starts `ckpt_watch.py` with ffmpeg on the path and core dumps off |
| `watch/frame_one.py` | pvbatch, per checkpoint | statistics and/or frame of one staged checkpoint with `animate_ms.py` |
| `watch/animate_ms.py` | pvbatch / pvpython | statistics (`post`), `merge`, `frames`: `gpu/mesh-sensitivity/animate.py` adapted |
| `render-ckpts.sh` | Aurora login node | frames for a case's checkpoints that have none, after the run |
| `local-render.sh` | laptop (WSL) | the same for an archive copy, memory-capped |
| `clean_csv.py` | both renderers | one row per time, cut at the frame's time |

## Deployment

On Aurora everything lives under `A=/lus/flare/projects/nek-vf/benl/answinter26`:

```
$A/tools/eo-bundle-lib.sh   render-ckpts.sh   clean_csv.py      <- this directory
$A/watch/ckpt_watch.py   run_watch.sh   frame_one.py   animate_ms.py   <- watch/
$A/submit/.gpucheck                       <- icpx -fsycl -O2 -o .gpucheck ../gpucheck-sycl.cpp
$A/bubble-nekRS/gpu/common/prepare-restart.sh   <- a checkout of this repo
$A/tools/venv                             <- python for the watcher's helpers
```

Since 2026-11-30 the case folders themselves live in MoltenSaltReactors storage,
`/lus/flare/projects/MoltenSaltReactors/benl/answinter26`, and `$A/Bo*-aurora` are symlinks to them
(nek-vf's 2 TB was full). A login session opened before a group membership was granted lacks that
group: run anything that touches those paths under `sg MoltenSaltReactors -c '...'`. Jobs get the
group at start.

ParaView comes from `/soft/visualization/paraview`: 5.13.2 for the statistics (it crashes rendering
on the compute nodes) and 6.0.0 with OSMesa for the frames (through EGL it hangs on the GPUs).
`NEKRS_HOME` in `eo-bundle-lib.sh` points at the nekRS-LS install the runs were built with.

## A job

```bash
export BUBBLE_STOP_AT=$(($(date +%s) + <walltime s> - 300))
export MAX_RETRY=8 STALL_S=1200            # optional; defaults 2 and 2400
source $A/tools/eo-bundle-lib.sh
good_hosts                                 # hosts=(nodes whose 6 GPUs pass gpucheck)
prepare $CASE                              # clear stale markers, arm the restart
start_watcher $CASE "20 26" 120            # KEEP times, size limit in GB
run_case $CASE 0 ${#hosts[@]} &            # first node index, node count
wait
stop_watchers                              # render what is left, merge, animation.mp4
```

Several cases share a job by giving each `run_case` its own slice of `hosts` and its own watcher.
`run_case` writes everything to `<case>/logfile-<job>` and its exit status to `<case>/.status-<job>`.

## Rules

* **A checkpoint is complete when its size is the one its header implies** (header and endian tag,
  element ids, then for every field component the values and a per-element min/max; checked against
  163 real files). A write that hung or died leaves a short file however long it then sits still, so
  the watcher never renders or counts it, and `prepare-restart.sh` moves it aside as
  `<file>.incomplete` and restarts from the newest complete one.
* **Checkpoints are deleted only by the watcher, and only after their frame exists.** Kept: the run's
  first checkpoint (the mesh coordinates every frame needs), the newest complete one (the restart
  point) and the `WATCH_KEEP` times. In earlier jobs' `part<N>/` (also ones a watchdog restart
  creates mid-job) a checkpoint goes only if its frame exists; the part's coordinates file stays
  while anything in the part does. For small checkpoints pass every 0.1 time as `WATCH_KEEP` to keep
  them all (`bo4nk27-r20.pbs`).
* **A failed render keeps its checkpoint.** After `WATCH_FAIL_ALARM` (3) failures in a row the
  watcher writes `<case>/.watch/RENDER_FAILING`, which the campaign monitor reports; render the
  kept checkpoints later with `render-ckpts.sh`.
* While the run is going, if rendering falls behind (more than `WATCH_MAX_BACKLOG` unrendered, or the
  watched case's checkpoints over `WATCH_LIMIT_GB`), the oldest unrendered checkpoints are skipped:
  their frames are lost, the run is not. Once the job's stop file appears nothing more is skipped:
  the watcher renders for up to `WATCH_FINAL_S` and leaves the rest in place for `render-ckpts.sh`.
* Every frame charts only the history up to its own time (the CSVs are cut at the checkpoint's time
  in the in-job stage too), and the time axes start where the run's `data.csv` starts (0 from rest,
  20 for a fine mesh branched from its Nk60 parent).
* Frames are `frames/frame_<round(10 t)>.png`, statistics `post/post_<same>.csv`, merged into
  `post.csv`; a full t = 0.1-26.0 series is 260 frames.
* **Stall watchdog.** A log silent for `STALL_S` means a hung run (three silent mid-step hangs so far,
  4-11 h apart, cause unknown). `run_case` kills it, moves the log to `stalled-<job>-<try>/`, runs
  `prepare-restart.sh` (the stalled series goes to `part<N>/`, `restart.fld` to its newest complete
  checkpoint, `data*.csv` trimmed to the restart time) and starts again, up to `MAX_RETRY` times
  while more than `MIN_LEFT_S` of walltime is left. Only a hang is retried, not a crash.
* The longest legitimate log silence is a checkpoint write: about 130 s for a 13.5 GB Eo 20 Nk60
  file, so `STALL_S = 1200` leaves a wide margin. A branch mesh's interpolated start can be silent
  much longer, so the branch jobs use `STALL_S = 3600`.
* **Stripe the case folders before a run.** flare's default layout keeps a file's first 128 GB on a
  single OST, which is why that 13.5 GB write took ~130 s; an Nk202 checkpoint is ~140 GB (Eo 4) to
  ~416 GB (Eo 20). `lfs setstripe -c <count> -S 16M <case>` sets the layout new files (and new
  `part<N>/` folders) inherit; the campaign's folders use 8 (Nk60, Nk90 pair) to 128 (Eo 20 Nk202).

## Branch meshes

A fine mesh (Nk90, Nk135, Nk202) starts from its Nk60 parent's state at t = 20, interpolated:

```bash
gpu/pid-mesh-sensitivity/aurora/fix-branch-par.py <study> <branch>...   # par and udf from the parent
scripts/branch-start.sh build <parent case> <out>        # t = 20 checkpoint + coordinates -> start.fld
scripts/branch-start.sh install <out> <branch case>...   # hard-links start.fld, writes data.csv
```

A branch's par must be its parent's except for `startFrom = start.fld+int+u+p+s`, `clsFromTls = 20`,
`dt` and `interfaceWidthValue` (`fix-branch-par.py` rebuilds it that way; the Eo 4/20 branch folders
staged on 11-24 had lost the parents' `pressureExtOrder = 1`). `branch-start.sh build` takes the
parent's complete checkpoint at t = 20 from the root or any `part<N>/`, adds the coordinates of the
first file of the same series (`scripts/add-coords.py`) and writes the parent's t = 20 `data.csv`
row; it rebuilds the Eo 0.25 Nk90 start file byte-identically from the Polaris Nk60 files. The run
itself is a prod job such as `gpu/pid-mesh-sensitivity/aurora/eo4-branches.pbs`: nodes in proportion
to GLL points, a case without `start.fld` left out, resubmitted until every case reaches t = 26. Try
a mesh that has never run in `debug-scaling` first (`test-nk202.pbs`).

## After a run

```bash
$A/tools/render-ckpts.sh $A/Bo4-aurora/Nk27          # login node, no queue slot
MEM=10G ./local-render.sh /mnt/d/eo-study-results/aurora/Bo4-Nk27   # laptop, Nk <= 40
```

Both pair each checkpoint with the coordinates file of its own series (element order differs between
jobs) and check the rendered time against the checkpoint header before keeping a frame.
