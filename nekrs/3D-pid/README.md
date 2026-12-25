# pid-mesh-sensitivity

Sc = 1 mesh sensitivity study of the Sherwood number, like
`gpu/mesh-sensitivity`, but with the bubble held in place by the PID
controller of `gpu/pid-centering-3D` and fresh liquid flowing in, on graded
gmsh meshes. It uses the same five refinement levels, 2.25x, 1.5x, 1x,
0.667x and 0.444x the Kolmogorov scale, where the level of a mesh is set by
its finest elements (around the bubble).

In `gpu/mesh-sensitivity` the bubble rose through a fully periodic 4x8x4 box
and kept meeting its own species-depleted wake, while a soft source
restored c in the liquid. It then drifted sideways at a time set by
numerical noise, left its depletion trail and Sh rose, so the meshes could
only be compared in windows where all of them were in the same phase. Here
the bubble never meets depleted liquid: the depleted wake leaves through the
outflow, and the liquid enters saturated.

What comes from where:
- Physics, species model and bubble centering from `gpu/pid-centering-3D`
  (see its README and `gpu/pid-centering`'s): a spherical bubble (D = 1)
  held at the origin by a PID controller that accelerates the reference
  frame (`../common/pid.hpp`), in a 6x15x6 domain that is periodic in x and
  z, with the liquid entering at the top at the frame velocity and leaving
  at the bottom. c is a passive scalar with the liquid diffusivity 1/Pe
  everywhere, c = 1 at the inflow and a hard sink (c = 0 where psi < 0.5)
  in the gas; no soft source. mdot comes from the species budget, and
  `MTC = mdot/(area * c_inflow)`, `Sh = MTC Pe`.
- Nondimensional numbers, numerics and job handling from
  `gpu/mesh-sensitivity`: Re = 231.4, Sc = 1 (Pe = 231.4), Fr = 1.633,
  We = 2.667, muratio = 148.1 and the physical density ratio 1/0.0002709 =
  3691; N = 7; the same dt for the same finest element size; TLSR and CLSR
  every 0.01 and 0.001 time units; data.csv every 0.1; the BUBBLE_STOP_AT
  clean stop and the job scripts in `../common`.
- Meshes from `../pid-centering-3D/generate_mesh.py` (the Cartesian core):
  a uniform cube of fine elements around the bubble, a wake column below it,
  and elements that grow by at most 1.5x per element towards the boundaries.

## Meshes

The Kolmogorov scale is lambda_K = 0.0671 mm (lambda_K/d = 0.021536). As in
`gpu/mesh-sensitivity`, the resolution is the mean unique GLL spacing
dx = h/N at N = 7, here of the finest elements, which are cubes of the same
size h = 4/Nk as the uniform elements of the gpu/mesh-sensitivity run of the
same name (Nk x 2Nk x Nk elements). Every size target of the PID case's
default mesh (made for h = 0.2: wake 1.25-2.5 h, far field 6.25 h) is scaled
by h/0.2, so the whole mesh is refined together:

| Run    | h (finest) | dx/lambda_K | fine cube | elements (x y z) | GLL points (E N^3) | uniform mesh of the same h | largest edge | Hmax/Hmin |
|--------|------------|-------------|-----------|------------------|--------------------|----------------------------|--------------|-----------|
| 2.25x  | 4/12       | 2.21        | 7^3, half-width 1.17   | 13x23x13 = 3887   | 1.33M | 3456 (1.19M)   | 1.46 | 2.60 |
| 1.5x   | 4/18       | 1.47        | 9^3, half-width 1.0    | 17x31x17 = 8959   | 3.07M | 11664 (4.0M)   | 1.29 | 3.42 |
| 1x     | 4/27       | 0.98        | 13^3, half-width 0.963 | 23x45x23 = 23805  | 8.17M | 39366 (13.5M)  | 0.77 | 3.87 |
| 0.667x | 4/40       | 0.663       | 17^3, half-width 0.85  | 29x62x29 = 52142  | 17.9M | 128000 (43.9M) | 0.61 | 5.19 |
| 0.444x | 4/60       | 0.442       | 25^3, half-width 0.833 | 41x92x41 = 154652 | 53.0M | 432000 (148M)  | 0.41 | 5.42 |
| 0.296x | 4/90       | 0.295       | 37^3, half-width 0.822 | 57x136x57 = 441864 | 151.6M | 1458000 (500M) | 0.27 | 6.11 |

0.296x was added for the Sc = 4 study (see Running on Frontier).

![The z = 0 plane of the five meshes, and the 1x mesh around the bubble](doc/mesh.png)

The z = 0 plane of the five meshes and, on the right, the 1x mesh around the
bubble at t = 30 with its GLL points (`figures.py`).

The fine cube has the generator's cell count (the smallest even number of
cells that covers the interface zone r <= 0.76) plus one, so the bubble centre
lies inside an element. With an even count the centre is an element vertex
and all three axes through it are element edges; there the gas core carries
strong spurious currents at the physical density ratio (u_max up to 7 on the
1.5x mesh at t = 0.5, against 1.4 with the odd count), which then corrupt the
level set along the edges and seed spurious gas in the liquid, and the 2.25x
bubble breaks up at t = 1.7. (In gpu/mesh-sensitivity the bubble rose through
the mesh, so it only passed such points; here the PID holds it in place.)

The interface width is eps = 1.5 h/N, with h the size of the finest elements,
the uniform cube around the bubble (`[LVLSET] interfaceWidthMesh = min`,
`interfaceWidthFactor = 1.5`), as on the uniform meshes. `max`, the lvlSet
default, and `mean` would take in the coarser elements of the wake and far
field: `mean` is 1.6-1.8 h on these meshes.

## Numerics

As in `gpu/mesh-sensitivity`, except:
- `customProperties` calls `scalar->mueSVV()`, so the scalar SVV in
  `[SCALAR *]` is active (gpu/mesh-sensitivity's scalars ran without it; see
  `../pid-centering/README.md`).
- `[TLSR]`/`[CLSR] maximumSteps = 200/80`. lvlSet takes the pseudo-time step
  from the smallest element and the distance to cover from the largest, so
  on a uniform mesh its default runs 25 (N + 1) = 200 TLSR and 10 (N + 1) = 80
  CLSR pseudo-steps. On these meshes (Hmax/Hmin 2.9-5.4) that would be
  580-1000 and 230-430, 3-5x the cost, only to redistance the far field.
  The caps keep the uniform-mesh counts, so near the bubble the reinit is
  the same as in gpu/mesh-sensitivity.
- The buoyancy reference density is the liquid's (open domain), not the
  domain average.
- **nekRS-LS version and settings.** The case needs nekRS-LS `nekLS_dev`
  3980f43e0 (December 2026) or later: `lvlSet::setup` takes the density and
  viscosity ratios, which also sets the reference density of the pressure
  splitting to the gas density (`FLUID PRESSURE RHO SPLITTING MIN RHO`)
  rather than to the restart field's smallest one. As in the maintainer's
  `heliumRiseSalt` example (nandu90/nrsLS_Examples), the first 30 steps after
  a (re)start solve the unsplit pressure equation, and the density and
  viscosity come from `lvlSet::updateProperties`. Runs before 2026-12-22 used
  a48ee9fc5.
- **psi clamped in the density and viscosity** (by `lvlSet::updateProperties`).
  nekRS solves the scalars, then evaluates the properties, then solves the
  flow, and `lvlSet::solve` clamps psi to [0, 1] only after that. The CLS
  solve leaves psi slightly outside [0, 1] at sharp spots; without the clamp,
  as in this case's own property kernel before 2026-12-22, psi = -1.4e-4
  halves the gas density and -2.7e-4 makes it 0.

Besides the odd fine cube (see Meshes), three changes to the PID case were
needed at the physical density ratio (it had only run at rho ratio 40):
- **Fixed outflow.** The outflow imposes the frame velocity, like the
  inflow, so both fluxes balance exactly and the pressure has no Dirichlet
  boundary. The pressure outflow of `gpu/pid-centering-3D` (zeroNeumann
  velocity, p = 0 with Dong's backflow term) blew up at an outflow node at
  t = 0.073 on the 1x and 0.667x meshes alike, the velocity there growing
  ~500x per step, with either pressure extrapolation order of the rho
  splitting. The wake is still 10 D long before it meets the outflow.
- **No noise in the liquid (psi snap).** After every level set step psi is
  set to 1 wherever 1 - psi < 1e-6 ([CASEDATA] psiSnap). CLSR takes its
  normals from the TLS, which TLSR makes a distance function only within
  ~5 finest elements of the interface (200 pseudo-steps at CFL 0.4, the
  same reach as the default on gpu/mesh-sensitivity's uniform meshes).
  Farther out the normals are arbitrary, and CLSR amplifies the ~1e-7
  deficits the CLS solve leaves in the liquid wherever they diverge, until
  spurious gas pockets form at element edges and vertices and their
  buoyancy blows the run up. Without the snap this happened 1-2 D from the
  bubble on the 0.667x and 0.444x meshes (0.667x: deficit 5e-7 at t = 0.1,
  5e-3 at t = 0.9, blow-up at t = 1.26), and, before the far-field reset
  below, anywhere in the coarse far field (t = 0.35 on 1x, 0.78 on 2.25x;
  with the default reinit caps, which redistance farther, already from
  t = 0.035 near the inflow, where the zero-Neumann TLSR condition bends the
  distance function). The uniform periodic meshes of gpu/mesh-sensitivity
  are fine everywhere and have no boundaries. The real interface tail only
  falls below 1e-6 about 14 eps (3 finest elements) from the interface, so
  the snap removes noise and the outermost tail, which CLSR partly restores
  at every call: data.csv records the volume removed (`snap_removed`,
  ~1.6e-5 per 0.1 time units on 0.667x, i.e. ~1% of the bubble by t = 30,
  in proportion to eps).
- **Pure far-field liquid.** psi is also reset to 1 farther than 2 D from
  the PID setpoint after every level set step, which catches anything
  larger that gets there (the bubble stays within ~0.04 D of the setpoint
  and its interface band within ~1 D). data.csv records the largest deficit
  found there before the reset (`far_deficit_max`, ~1e-7) and the gas volume
  removed (`far_removed`). `[CASEDATA] farRadius` (default 2) sets the
  distance; a smaller one also removes detached gas satellites sooner. On
  Eo 9's Nk90 mesh a wake satellite of equivalent radius 0.09 blew up 1.2 D
  from the setpoint (its gas velocity ran away from ~9). Nk60's identical
  satellite lasted until the reset at 2 D, and Nk60's bubble stays within
  0.95 D of the setpoint (t = 20-26).

  A satellite is reset whole, with its smeared interface, as soon as its
  surface (psi = 0.5) comes within 10 interface widths of farRadius
  (`removeFarPieces`; the log has a `far-field clean:` line for each). Cut
  there step by step while it crossed, a satellite of 0.16 D blew up at the
  cut on Eo 4's Nk135 mesh (t = 24.8865). If the gas connected to the point
  that comes too close is more than 10% of all gas, it is the bubble, and
  only what is beyond farRadius is reset.

`[CASEDATA]` switches for tests: `traceVelocity` and `traceFarField` print
where the largest velocity or the far-field deficit is while they exceed the
given value; `psiSnap = 0`, `farFieldClean`, `rhoSplittingFilter` and
`pressureExtOrder` turn the corresponding features off or on; `farRadius` moves
the far-field reset; `rhoSplitting = false` solves the variable-coefficient
pressure equation on every step instead of splitting it; and
`rhoSplittingFilterModes` sets how many modes the splitting filter cuts
(nekRS's default 2).

| Run    | dt      | TLSR/CLSR every | checkpoints |
|--------|---------|-----------------|-------------|
| 2.25x  | 1e-4    | 100/10 steps    | 0.5         |
| 1.5x   | 1e-4    | 100/10 steps    | 0.5         |
| 1x     | 1e-4    | 100/10 steps    | 0.5         |
| 0.667x | 5e-5    | 200/20 steps    | 1           |
| 0.444x | 2.5e-5  | 400/40 steps    | 1           |
| 0.296x | 1.25e-5 | 800/80 steps    | 1           |

## Running on Polaris

The meshes need a python with gmsh and numpy, and gmsh2nek:

```
python3 -m venv --system-site-packages ~/<campaign-name>/tools/gmsh-venv   # conda python
~/<campaign-name>/tools/gmsh-venv/bin/pip install --pre -i https://gmsh.info/python-packages-dev-nox "gmsh==4.15.0.dev1+nox"
cd ~/Nek5000/tools && bin_nek_tools=~/<campaign-name>/tools ./maketools gmsh2nek
```

(The PyPI `gmsh` wheel needs libGLU, which the Polaris login nodes lack; the
`nox` build of gmsh 4.15, the version `../pid-centering-3D` was tested
with, does not.) Then

```
PYTHON=~/<campaign-name>/tools/gmsh-venv/bin/python GMSH2NEK=~/<campaign-name>/tools/gmsh2nek \
    ./setup-runs.sh ~/<campaign-name>/Sc1-pid
```

makes the five run directories (name:Nk:dt:checkpointInterval specs select
others; SC sets the Schmidt number and END_TIME the end time), each with its
mesh (`bubble.re2`, `mesh.log`, `bubble.plan.json`), and `common/pid.hpp`
next to them for the udf. Meshing takes 5-40 s per run on a login node.

Runs are submitted and restarted with the job scripts in `../common` (see
`../mesh-sensitivity/README.md`), e.g.

```
cd ~/<campaign-name>/Sc1-pid
PROJ_ID=nek-vf QUEUE=prod PREPARE_RESTART=1 <common>/polaris/submit-bundle.sh 03:00 \
    0.444x:12 0.667x:4 1x:2 1.5x:1 2.25x:1
```

A restart takes the PID integral and frame velocity from the data.csv row at
the restart time, which the clean stop always writes.

## Running on Frontier

The Sc = 4 study ran on Frontier, with a sixth mesh, 0.296x (Nk = 90: 37^3
fine cells of half-width 0.822, 441,864 elements, 151.6M GLL points,
eps = 0.0095238, dt = 1.25e-5), because the species boundary layer is
thinner than at Sc = 1 by about Sc^-1/2. It used nekRS-LS a48ee9fc5, the
commit of the Sc = 1 runs on Polaris, built with PrgEnv-gnu and
gcc-native/13.2 as in nekRS_HPCsupport/Frontier/install.md, with
`-DENABLE_HYPRE_GPU=off`. (That does not change the pressure solve: nekRS
runs the BoomerAMG coarse solve on the CPU whenever the multigrid coarse grid
is not SEMFEM, on Polaris too.) The PyPI gmsh wheel works on the Frontier
login nodes:

```
module load cray-python/3.11.7
python3 -m venv ~/<campaign-name>/tools/venv
~/<campaign-name>/tools/venv/bin/pip install "gmsh==4.15.*" numpy
SC=4 PYTHON=~/<campaign-name>/tools/venv/bin/python GMSH2NEK=~/Nek5000/bin/gmsh2nek \
    ./setup-runs.sh ~/<campaign-name>/Sc4-pid-prod 2.25x:12:1e-4:0.5 1.5x:18:1e-4:0.5 \
    1x:27:1e-4:0.5 0.667x:40:5e-5:1 0.444x:60:2.5e-5:1 0.296x:90:1.25e-5:1
```

The five shared meshes come out with the element counts above; 0.296x takes
1.5 min.

Jobs are submitted with `../common/frontier/submit-bundle.sh`, the Slurm
counterpart of polaris/submit-bundle.sh (same BUBBLE_STOP_AT clean stop,
PREPARE_RESTART and DEPEND chaining, and prepare-restart.sh; a case runs in
one job at a time, so jobs in different partitions can be queued for the
same run and whichever starts first runs it). Frontier
limits batch jobs below 92 nodes to 2 h, so long runs fit best in the
`extended` partition (at most 64 nodes and 24 h, one running job per user;
a second extended job waits for the first and accrues priority meanwhile)
and the rest in chains of 2 h batch jobs, e.g.:

```
cd ~/<campaign-name>/Sc4-pid-prod
PROJ_ID=nfu106 PARTITION=extended PREPARE_RESTART=1 <common>/frontier/submit-bundle.sh 24:00 0.296x:56 0.444x:8
A=$(PROJ_ID=nfu106 PREPARE_RESTART=1 <common>/frontier/submit-bundle.sh 02:00 0.667x:4 1x:2 1.5x:1 2.25x:1)
B=$(PROJ_ID=nfu106 PREPARE_RESTART=1 DEPEND=$A <common>/frontier/submit-bundle.sh 02:00 0.667x:4 1x:2 1.5x:1 2.25x:1)
```

`../common/bundle-status.sh <study dir> <jobid>...` shows the jobs' states
and each case's step, time, CFL, recent s/step and Sh (with `--wait <s>` it
first blocks until a job starts or ends or a log shows an error), and
`../common/step-costs.sh <log>` splits a run's mean s/step into ordinary,
CLSR and TLSR steps.

The `debug` QOS (2 h, one job per user) is for tests only: OLCF does not
allow production work or job chaining there. The bringup (all six meshes,
t = 0 to 1.3-7.9) ran in debug in its own directory, and production started
again from t = 0. GPU-aware MPI (`NEKRS_GPU_MPI=1`, which the Polaris script
uses) aborts the multi-node runs at startup on Frontier ("Memory access fault
by GPU"), so frontier/submit-bundle.sh keeps nrsqsub's default of 0.

Seconds per step on Frontier nodes (8 GCDs each), over the bringup's steps 500
to the end (t up to 1.3-7.9; `ordinary` is a step without reinitialization),
and in production (the coarse runs' second job, t = 4-14; 0.444x and 0.296x
over the 12 h job from t = 13 and 9; 0.296x ran at 0.047 on 64 nodes):

| Run    | Nodes | GLL points/GCD | ordinary | CLSR step | TLSR step | mean (bringup) | mean (production) |
|--------|-------|----------------|----------|-----------|-----------|----------------|-------------------|
| 2.25x  | 1     | 0.17M          | 0.024    | 0.27      | 1.08      | 0.057          | 0.064             |
| 1.5x   | 1     | 0.38M          | 0.032    | 0.36      | 1.47      | 0.076          | 0.091             |
| 1x     | 2     | 0.51M          | 0.042    | 0.43      | 1.80      | 0.095          | 0.113             |
| 0.667x | 4     | 0.56M          | 0.044    | 0.41      | 1.82      | 0.069          | 0.080             |
| 0.444x | 8     | 0.83M          | 0.056    | 0.47      | 2.14      | 0.070          | 0.079             |
| 0.296x | 56    | 0.34M          | 0.037    | 0.30      | 1.35      | 0.041          | 0.048             |

An ordinary step costs about 0.016 s plus 48 ns per GLL point per GCD, so
the small runs are latency-bound and gain little from more nodes. On the
same node counts the coarse runs are 15-30% slower than on Polaris (Sc = 1
production: 0.048, 0.074, 0.096 and 0.070 s per step from 2.25x to 0.667x).

`submit-animate-frontier.sh` is the Slurm counterpart of submit-animate.sh
(post.csv and animation.mp4, see Output), with ParaView 5.13.1 (OSMesa) from
the Frontier software stack. Its Python has no numpy, so PV_SITE names a
directory with one (`pip install --target ~/<campaign-name>/tools/pv-site
'numpy<2'` with cray-python/3.11.7), and Frontier has no ffmpeg, so FFMPEG
names a static build:

```
cd ~/<campaign-name>/Sc4-pid-prod
PROJ_ID=nfu106 FFMPEG=~/<campaign-name>/tools/ffmpeg PV_SITE=~/<campaign-name>/tools/pv-site \
    <dir>/submit-animate-frontier.sh 01:00 \
    "2.25x:2:Sc = 4, 2.25x Kolmogorov (3887 elements)" ... \
    "0.296x:4:Sc = 4, 0.296x Kolmogorov (441864 elements)"
```

Each run gets a CPU node, whose cores and memory its chunks share. The
script selects VTK's STDThread backend, because that ParaView defaults to
Sequential, which is about 10 times slower (a 0.444x frame of
`../common/animate.py` took 7 min serially, 30 s on 56 cores). pvbatch runs
without MPI, each chunk as a task of one srun step, since animate.py reads
whole checkpoints. With `ANIMATE_SPECIES=c<Sc>` (either submit script) the
animations show a further species of the runs instead of c: its field on
the slice and its MTC and Sh (data-c<Sc>.csv) in the charts, whose time axes
start where the run started, at START for a run set up FROM another.

The ParaView 5.13 Nek5000 reader sizes its arrays with 32-bit integers and
aborts (std::bad_array_new_length) above 1,398,101 elements at N = 7, so it
cannot read 0.132x (2,696,987 elements) or 0.088x whole (0.198x, 1,370,911,
just fits). `subset-checkpoints.py <run dir> <out dir>` writes such a run's
checkpoints with only the elements animate.py draws, those the z = 0 slice
crosses and those around the gas, and computes the two whole-domain
quantities of post.csv, the liquid mean velocity and the largest liquid
speed, from the full files into `<out dir>/full-domain.csv`, which
`animate.py merge` puts into post.csv. `<out dir>`, next to the run, then
animates like a run directory. The script reads every checkpoint whole, so
it runs on a compute node (0.132x's are 66 GB). On the Bo = 4 pilot's Nk27,
which ParaView reads whole, the post.csv of its cut matched the whole mesh's
to all 6 digits but for 1e-7 in the centroid and gas means.

## Output

data.csv has one row every 0.1 time units and at each job's last step:
- `mdot`, `MTC`, `Sh`: interface transfer from the species budget over the
  row's interval (see `../pid-centering/README.md`);
- `mdot_sink`, `Sh_sink`: the same from what the hard sink zeroed, which is
  how gpu/mesh-sensitivity measured mdot; with BDF2 it reads low;
- `total_area`, `c_bulk`, `c_min`, `c_max`, `gas_volume`;
- `far_deficit_max`, `far_removed`, `snap_removed`: the far-field reset and
  the psi snap (see Numerics), and `u_max`, the largest velocity;
- `bubble_dx/dy/dz`: gas centroid offset from the setpoint;
- `rise_u/v/w`: lab-frame velocity of the bubble (the centroid of all gas,
  without its jump when a satellite is reset) over the interval;
- `u_gas_*`, `u_liq_*`: gas and liquid mean velocities in the frame;
- `F_pid_*`, `pid_int_*`, `frame_u/v/w`: controller state.

`sherwood.py --tmin 10 --tmax 30 <runs>` averages Sh (with the standard error
of 1 time unit batch means), Sh_sink, the rise velocity, the lateral speed
and the rise Reynolds number over a window, and reports when Sh settled
(every later 1 time unit batch mean within 0.5% of the window mean) and the
gas volume lost. `path.py <runs>` integrates the lab-frame lateral velocity
into the bubble's sideways path, the counterpart of gpu/mesh-sensitivity's
drift.py: when it exceeds 0.01, 0.05 and 0.25 D, and the growth rate of the
lateral speed. `sc_exponent.py --species c<Sc> <runs>` gives the apparent
exponent n in Sh ~ Sc^n from the ratio of a run's c and further species,
which see the same flow. `wake.py <checkpoint> [<first checkpoint of its
job>]` reads a checkpoint directly (no ParaView) and prints the bubble's
aspect ratio and the liquid velocity on the axis behind it, which shows
whether a standing eddy has formed. `figures.py` draws the two figures above
(doc/), and
`submit-animate.sh` with `animate.py` (gpu/mesh-sensitivity's, adapted)
makes each run's animation.mp4 and post.csv, the bubble's volume, centroid,
velocities, interface area and extents at every checkpoint, on a Polaris GPU
node (set FFMPEG to an ffmpeg binary with libx264; Polaris has none), or on
Frontier's CPU nodes with `submit-animate-frontier.sh`.

Every `isoInterval` (`[CASEDATA]`, default 0.05; <= 0 turns it off) the run
also writes the z = 0 slice and the psi = 0.5 bubble surface with all fields
on them, `isoSlice_fld_00_<k>.vtu` and `isoBubble_fld_00_<k>.vtu`, and
`animate_iso.py` renders them. A dump is numbered by its time,
k = round(t/isoInterval) (00400 is t = 20 at 0.05), so a restart continues
the series; a dump off that grid (a run stopped at BUBBLE_STOP_AT) never takes
an on-grid number. Runs from before December 2026 numbered their dumps 0, 1,
2, ... from each job's start, and a restart wrote over them:
`renumber_iso.py <run>` renames such a run's dumps by time before it is
restarted. To turn checkpoints into dumps after the fact (a checkpoint too big
to render, or a run that had no isosurface output), list them one per line in
a file and run the case with `[CASEDATA] isoFrom = <file>`, `stopAt = numSteps`,
`numSteps = 0` and `checkpointInterval = -1`: it reads each checkpoint's
velocity, pressure and scalars in turn and dumps them under their times'
numbers, without taking a step. nekRS lowercases every value in the par,
`startFrom` included, so a path with capitals (`MoltenSaltReactors`,
`Bo4-aurora`) is not found there: link the run folder under a lowercase name
(`ln -s <run> prod`) and give `startFrom = prod/part2/bubble0.f00007+u+p+s`.
The list is read as written, but using the same `prod/...` paths is simplest.

## Sc = 1 results (Polaris, October 2026)

### Runs

All five runs went from t = 0 to 30 in eight bundled jobs of 20-24 nodes on
the small queue (October 1-4, 2026), 450 node-hours in all, 80% of them for
0.444x. Measured seconds per step, and what a run to t = 30 takes at that
size:

| Run    | nodes | s/step | steps     | hours | node-hours |
|--------|-------|--------|-----------|-------|------------|
| 2.25x  | 1     | 0.048  | 300,000   | 4.0   | 4          |
| 1.5x   | 1     | 0.074  | 300,000   | 6.2   | 6          |
| 1x     | 2     | 0.096  | 300,000   | 8.0   | 16         |
| 0.667x | 4     | 0.070  | 600,000   | 11.6  | 46         |
| 0.444x | 16    | 0.0625 | 1,200,000 | 20.8  | 333        |

0.444x ran its last four jobs on 20 nodes at 0.061 s per step, only 2.5%
faster: 16 nodes is the economical size (4.2-4.3 time units per 3 hour job
on either). After the animations (`submit-animate.sh`), the checkpoints were
deleted except two self-contained ones per run, at t = 10 and 30
(`bubble_t10.fld`, `bubble_t30.fld`, which can also seed runs on other
meshes with `startFrom = <file>+int`). answinter26/Sc1-pid/<run>/ keeps the
inputs, the mesh, data.csv, post.csv, animation.mp4, logs/ (the jobs' logs,
gzipped) and those two checkpoints, 10 GB in all.

### Sherwood number

Sh (± the standard error of 1 time unit batch means) and Sh_sink, with
`sherwood.py`; settled is when Sh reached its plateau (every later batch
mean within 0.5% of the t = 10-30 mean, - if it still drifts at t = 30):

| Run    | t = 5-10     | t = 10-20    | t = 20-30    | t = 10-30    | Sh_sink, t = 10-30 | settled |
|--------|--------------|--------------|--------------|--------------|--------------------|---------|
| 2.25x  | 10.15 ± 0.09 | 9.65 ± 0.07  | 9.57 ± 0.03  | 9.61 ± 0.04  | 6.63               | -       |
| 1.5x   | 14.26 ± 0.01 | 14.36 ± 0.03 | 14.68 ± 0.01 | 14.52 ± 0.04 | 10.28              | -       |
| 1x     | 15.91 ± 0.01 | 15.92 ± 0.01 | 15.97 ± 0.01 | 15.94 ± 0.01 | 11.17              | 5       |
| 0.667x | 16.88 ± 0.04 | 16.94 ± 0.00 | 16.98 ± 0.01 | 16.96 ± 0.01 | 11.59              | 7       |
| 0.444x | 17.15 ± 0.02 | 17.20 ± 0.00 | 17.20 ± 0.00 | 17.20 ± 0.00 | 11.61              | 6       |

Sh dips to 11-12 at t = 1, while the bubble accelerates from rest, and is
steady from t = 5-7 on every resolved mesh. Afterwards it only creeps up with
the gas loss (below): from t = 10-15 to 25-30 by 2.7% on 1.5x, 0.5% on 1x and
0.3% on 0.667x and 0.1% on 0.444x. Unlike in gpu/mesh-sensitivity,
nothing changes later on: the bubble rises straight on every mesh (lateral
speed at most 1.1e-4, `path.py`).

Over t = 10-30, the three finest meshes converge at an observed order of 3.7,
with GCI = 1.4% (p = 2, F_s = 1.25) between 0.667x and 0.444x, and Richardson
extrapolation (p = 2) gives Sh = 17.39. With 1.5x, the observed order of the
coarser triplet is 0.8, but it depends on the window (1.0 over t = 10-15),
because the 1.5x Sh drifts with its gas loss. The figures and the GCI table
are made by 2026-12-single-bubble-dns/data/mesh_sensitivity_sc1_pid.py in
UCBHEAT/papers.

At the Reynolds number of the simulated rise (Re = 263, from the 0.444x rise
speed and d_eq), the potential flow (Boussinesq) value is Sh = 18.3 and Feng
and Michaelides (2001) give 19.0, so the extrapolated Sh is 5% and 9% below
them; the rigid-sphere Frossling correlation gives 11.0.

**Comparison with gpu/mesh-sensitivity.** Before its bubbles drifted
(t = 5-10), gpu/mesh-sensitivity's Sh, which came from the hard-sink count,
was 10.01, 11.02, 11.41 and 11.47 on 1.5x to 0.444x; Sh_sink here is 10.06,
11.14, 11.54 and 11.58 over the same window, 0.5-1.1% higher. The budget Sh is
1.41 (1.5x) to 1.48 (0.444x) times Sh_sink, approaching 1/g0 = 1.5, the BDF2
undercount of the sink count (see `../pid-centering/README.md`). So the two
setups agree where they can be compared, and gpu/mesh-sensitivity's Sh (and
the figure and GCI table of mesh_sensitivity_sc1.py) read low by that factor.

### Rise, shape and wake

Averages over t = 10-30, with d_eq from the gas volume and Re = 231.4 x rise
speed x d_eq; u_max is the largest velocity in the domain after t = 1, and
the aspect ratio (equatorial radius over half height, where psi = 0.5,
`wake.py`) is at t = 30:

| Run    | rise velocity | d_eq  | Re  | area  | u_max / rise | aspect ratio |
|--------|---------------|-------|-----|-------|--------------|--------------|
| 2.25x  | 0.842         | 1.033 | 201 | 3.171 | 4.33         | 1.20         |
| 1.5x   | 1.019         | 1.013 | 239 | 3.274 | 2.81         | 1.65         |
| 1x     | 1.066         | 1.004 | 248 | 3.325 | 2.19         | 1.74         |
| 0.667x | 1.123         | 1.001 | 260 | 3.397 | 1.78         | 1.93         |
| 0.444x | 1.139         | 0.999 | 263 | 3.389 | 1.71         | 1.88         |

The rise velocity settles more slowly than Sh: on 0.444x it is 1.121 at t = 8,
1.131 at 10, 1.139 at 14 and 1.141 from t = 18 on. d_eq > 1 on the coarse
meshes because the gas volume, the integral of 1 - psi, exceeds the sharp
volume by (4/3) pi^3 R eps^2 for the CLS profile (0.105, 20%, on 2.25x at
t = 0, and 0.8% on 0.444x).

No standing eddy forms behind the bubble on the resolved meshes: on 1.5x to
0.444x the liquid on the axis below it moves away from it everywhere (on
2.25x, whose interface is 0.2 D thick, the gas circulation carries liquid
up to 0.27 D below the rear). The liquid right behind the rear moves more
slowly the finer the mesh, though: at less than 0.1 times the inflow speed
up to 0.13, 0.28 and 0.38 D below the rear on 1x, 0.667x and 0.444x, so the
converged flow may be close to separating.

![c on the z = 0 plane of the 0.444x run at t = 30](doc/wake.png)

c on the z = 0 plane of the 0.444x run at t = 30 (`figures.py`): the thin
boundary layer over the front of the bubble, and the depleted liquid that
leaves its rear in a wake that still has c = 0.42 on the axis 2.5 D behind
it and recovers slowly towards the outflow.

### Gas volume

| Run    | gas volume change, t = 0.1-30 | removed by the psi snap | by the far-field reset |
|--------|-------------------------------|-------------------------|------------------------|
| 2.25x  | -12.3%                        | 9.4%                    | 1.8e-5                 |
| 1.5x   | -6.5%                         | 4.3%                    | 1.3e-5                 |
| 1x     | -3.6%                         | 2.0%                    | 1.2e-5                 |
| 0.667x | -2.3%                         | 1.0%                    | 2.2e-5                 |
| 0.444x | -1.5%                         | 0.5%                    | 1.6e-5                 |

(the far-field column in volume, the others in percent of the gas volume at
t = 0.1). The snap's share halves with each refinement, about as h^2; the
rest, 2.9% on 2.25x down to 0.9% on 0.444x, is the conservative level set's
own drift, and the far-field reset removes nothing that matters.

### Run length

A run to t = 15, averaged over t = 10-15, would have given the same result
for half the cost: Sh over t = 10-15 is within 0.3% of the t = 10-30 mean on
1x and finer (0.03% on 0.444x), and the convergence study barely moves (GCI
1.51% instead of 1.38% between 0.667x and 0.444x, observed order 3.6 instead
of 3.7, extrapolated Sh 17.40 instead of 17.39). The rise velocity over
t = 10-15 is 0.35% lower than over t = 10-30 on 0.444x. Later studies (higher
Sc) can likely stop at t = 15: c is passive, so the flow and its start-up do
not depend on Sc, and the concentration boundary layer is renewed by the
flow past the bubble, on the time it takes to pass it, not by diffusion;
`settled` from `sherwood.py`, and `wake.py` for the nearly stagnant liquid
behind the bubble, tell whether that still holds.

## Sc = 4 results (Frontier, October 2026)

### Runs

All six runs reached t = 30 (answinter26/Sc4-pid-prod on Orion). The four
coarser runs took two 2 h batch jobs and part of a 24 h extended job on
October 1. 0.444x and 0.296x started in that extended job, until an Orion
outage on the night of October 1-2 killed both (0.296x with a bus error,
while its code was mapped from Lustre; frontier/submit-bundle.sh now runs
nekRS from the nodes' NVMe). They restarted from their last checkpoints
before the outage (t = 13 and 9) in a 12 h extended job and 2 h batch jobs
and finished on October 4. The study used about 2,740 node-hours of fus167:
about 300 in the extended job the outage left idle, and 106 in the bringup
and tests. The run directories keep every job's checkpoints (`part<N>/`,
330 GB in all), linked in time order by `finish-runs.sh`, as the Sc = 1 runs
did before their animations.

### Sherwood number

Sh (± the standard error of 1 time unit batch means) and Sh_sink, with
`sherwood.py`; settled as for Sc = 1:

| Run    | t = 5-10     | t = 10-15    | t = 10-30     | Sh_sink, t = 10-30 | settled |
|--------|--------------|--------------|---------------|--------------------|---------|
| 2.25x  | 20.87 ± 0.16 | 19.48 ± 0.22 | 18.85 ± 0.15  | 12.44              | -       |
| 1.5x   | 28.11 ± 0.07 | 28.24 ± 0.10 | 29.01 ± 0.15  | 20.97              | -       |
| 1x     | 32.07 ± 0.05 | 31.89 ± 0.04 | 32.07 ± 0.03  | 22.47              | 19      |
| 0.667x | 33.46 ± 0.15 | 33.69 ± 0.02 | 33.77 ± 0.02  | 23.08              | 24      |
| 0.444x | 33.12 ± 0.07 | 33.26 ± 0.02 | 33.25 ± 0.01  | 22.46              | 6       |
| 0.296x | 33.10 ± 0.04 | 33.15 ± 0.01 | 33.15 ± 0.003 | 22.25              | 6       |

Sh rises steeply up to 0.667x, which overshoots the finest value by 1.8%, and
converges from above. Over t = 10-30, without the unresolved 2.25x mesh as
for Sc = 1, the GCI (p = 2, F_s = 1.25) is 0.30% between 0.444x and 0.296x,
with observed orders of 1.4, 3.0 and 4.0 for the three triplets. The figures
and the GCI table are made by 2026-12-single-bubble-dns/data/mesh_sensitivity_sc4_pid.py
in UCBHEAT/papers. Sh is steady from t = 6 on the two finest meshes, while on
1x and 0.667x it creeps up with the gas loss as at Sc = 1. The t = 10-15
averages are within 0.01% of the t = 10-30 means on 0.444x and 0.296x (0.2%
on 0.667x, 0.6% on 1x), so the Sc = 1 finding that a run to t = 15 would do
holds at Sc = 4 too. No bubble drifts sideways (lateral speed below 4e-5,
`path.py`). At the Reynolds number of the simulated rise (Re = 265, from the
0.296x rise speed and d_eq), Feng and Michaelides (2001) give 36.0 and the
potential flow value is 36.7, 8% and 10% above the converged Sh; Frossling
gives 16.3.

### Against Sc = 1

c is passive, so each run's bubble moves as in the Sc = 1 run on the same
mesh: the rise Reynolds number (202, 239, 248, 260, 263 and, on 0.296x, 265)
and the gas loss (-12.3, -6.5, -3.6, -2.3, -1.5 and -0.9%, of which the psi
snap removed 9.4, 4.3, 2.0, 1.0, 0.5 and 0.3%) agree with Sc = 1: the rise
speeds differ by at most 0.2% (on 2.25x and 1.5x, where the round-off of
another machine and partition grows the most). The ratio of the two studies' Sh on each
mesh therefore isolates the Sc dependence (over t = 10-30, printed by
mesh_sensitivity_sc4_pid.py):

| Run    | Sh, Sc = 1 | Sh, Sc = 4 | ratio | exponent n in Sh ~ Sc^n |
|--------|------------|------------|-------|-------------------------|
| 1.5x   | 14.52      | 29.00      | 1.998 | 0.499                   |
| 1x     | 15.94      | 32.07      | 2.012 | 0.504                   |
| 0.667x | 16.96      | 33.77      | 1.991 | 0.497                   |
| 0.444x | 17.20      | 33.25      | 1.933 | 0.476                   |

Sh ~ Sc^0.5, as for a thin concentration boundary layer on a mobile interface
(potential flow). On 0.444x the exponent is lower because there Sc = 1 is
still converging upwards (Richardson extrapolation: 17.39) while Sc = 4 has
converged from above (33.15 on 0.296x): with those two, n = 0.465.

### Shape and wake

`wake.py` at t = 30 gives the Sc = 1 aspect ratios on the shared meshes
(1.20, 1.65, 1.74, 1.93 and 1.88) and 1.85 on 0.296x: like Sh, the shape
peaks at 0.667x and converges from above. On 0.296x the flow separates
behind the bubble. Liquid on the axis moves up towards it, at up to 0.006
times the inflow speed, up to 0.125 D below its rear: a small standing eddy,
where on 0.444x the liquid still moved away at 0.005-0.008 times the inflow
speed. The eddy's liquid renews by diffusion, so at Sc = 20 it may slow the
settling of Sh on the finest mesh. Each run directory also has post.csv and
animation.mp4 (`submit-animate-frontier.sh`, labelled "Sc = 4, ...").

### Concentration field and reproducibility

The concentration over- and undershoots shrink with refinement (c in
[-0.10, 1.11] on 2.25x, in [-0.03, 1.00] on 0.296x). The far-field deficit
stays bounded (at most 5e-6, on 0.296x), and the far-field reset removes
less than 4e-5 of the bubble.

Runs on the same number of nodes reproduce bit for bit (production against
the bringup, over the bringup's t = 0 to 1.3-7.9). On a different number of
nodes, i.e. another partition of the mesh, Sh, the rise velocity, the gas
volume and u_max differ by at most 2e-5 (0.296x, 56 against 46 nodes) and
7e-4 (0.444x, 8 against 10 nodes).

## Sc = 20 (Frontier, October 2026)

The same six meshes at Sc = 20 (Pe = 4628), where the concentration boundary
layer is thinner than at Sc = 4 by about 5^1/2 = 2.2, run to t = 15: on the
finest meshes of the Sc = 1 and 4 studies, Sh averaged over t = 10-15 is
within 0.03% of its t = 10-30 mean (see Run length). The runs come from

```
SC=20 END_TIME=15 PYTHON=~/<campaign-name>/tools/venv/bin/python GMSH2NEK=~/Nek5000/bin/gmsh2nek \
    ./setup-runs.sh ~/<campaign-name>/Sc20-pid-prod 2.25x:12:1e-4:0.5 1.5x:18:1e-4:0.5 \
    1x:27:1e-4:0.5 0.667x:40:5e-5:1 0.444x:60:2.5e-5:1 0.296x:90:1.25e-5:1
```

(the meshes are byte for byte those of Sc = 4) and run as Sc = 4 did:
0.296x and 0.444x in a 24 h extended job on 56 and 8 nodes, with chains of
2 h batch jobs on the same node counts queued for them, and the four coarser
runs in a chain of 2 h batch jobs on 8 nodes. As Sh had not converged on
0.296x, a seventh mesh followed, 0.198x (Nk = 135: 53^3 fine cells of
half-width 0.785, 83x199x83 = 1,370,911 elements, 470M GLL points,
eps = 0.0063492, dt = 6.25e-6; the mesh takes 6 min and 11.5 GB):

```
SC=20 SPECIES="100 1150" END_TIME=15 MAX_ELEMENTS=2000000 MAX_MEMORY_GB=48 PYTHON=... GMSH2NEK=... \
    ./setup-runs.sh ~/<campaign-name>/Sc20-pid-prod 0.198x:135:6.25e-6:1
```

It carries the Sc = 100 and 1150 species of the Sc = 100 study from t = 0
(see there; its Sc = 20 species c is unaffected by them to round-off).

### Runs

All six runs reached t = 15 (answinter26/Sc20-pid-prod on Orion), between
October 5 and 8, mostly waiting in Frontier's queue. After the first 2 h jobs,
a backlog from projects ahead of fus167 (association priority 502 against
500, worth about 3 days of queue age) held each later job for 10-32 h, until
the 24 h extended job ran 0.444x and 0.296x from t = 6.3 and 5.3 to the end in
10.5 h. Their batch chains were held while it was due, since a batch job
running one of them when it started would have made it skip that run. One
precompilation segfaulted in OCCA, which cost 0.667x one 2 h job (a race
between the kernel-compile threads; frontier/submit-bundle.sh now retries a
failed precompilation). The study used 1,094 node-hours of fus167. The run
directories keep every job's checkpoints (`part<N>/`), linked in time order
by `finish-runs.sh`.

0.198x ran October 13-15 in three 24 h extended jobs on 64 nodes (t = 0 to
6.57, 6.57 to 13.13 and 13.13 to 15, each next one starting within minutes
or hours of the last), at 0.081 s per step with its two further species
(the model of Running on Frontier predicts 0.072 without them, and they add
12%), 3,503 node-hours in all. Its directory keeps all 17 checkpoints,
383 GB.

### Sherwood number

Sh (± the standard error of 1 time unit batch means) and Sh_sink, with
`sherwood.py`; settled as for Sc = 1:

| Run    | t = 5-10      | t = 10-15     | Sh_sink, t = 10-15 | settled |
|--------|---------------|---------------|--------------------|---------|
| 2.25x  | 73.36 ± 0.95  | 63.64 ± 1.39  | 40.97              | -       |
| 1.5x   | 89.52 ± 0.44  | 90.10 ± 0.62  | 65.22              | -       |
| 1x     | 101.35 ± 0.27 | 100.42 ± 0.22 | 70.35              | -       |
| 0.667x | 98.14 ± 0.98  | 99.82 ± 0.13  | 68.24              | 9       |
| 0.444x | 85.59 ± 0.51  | 86.80 ± 0.08  | 58.65              | 9       |
| 0.296x | 77.76 ± 0.19  | 78.21 ± 0.03  | 52.51              | 7       |
| 0.198x | 74.82 ± 0.09  | 75.01 ± 0.03  | 50.20              | 6       |

Sh rises up to 1x and 0.667x (100.4 and 99.8) and then falls, by 13% on
0.444x, 10% on 0.296x and 4.1% on 0.198x. The concentration boundary layer,
about Pe^-1/2 = 0.015 D thick, spans 3.5 GLL spacings on 0.198x, 2.3 on
0.296x and less than one on 1x and coarser, where the scheme overestimates
the transfer. The three finest meshes converge at an observed order of 2.4,
close to the assumed p = 2 (the coarser triplets give 7.1, 7.4 and 1.0,
outside the asymptotic range): the GCI between 0.296x and 0.198x is 4.3%
(p = 2, F_s = 1.25; 3.2% with the observed order), down from 11% between
0.444x and 0.296x, and Richardson extrapolation gives Sh = 72.5 (p = 2) or
73.1 (p = 2.4). The figures and the GCI table are made by
2026-12-single-bubble-dns/data/mesh_sensitivity_sc20_pid.py in UCBHEAT/papers. On the
finest meshes Sh is steady from t = 6-9: its t = 5-10 and 10-15 averages
differ by 0.3% on 0.198x, 0.6% on 0.296x and 1.4-1.7% on 0.444x and 0.667x.
At the Reynolds number of the simulated rise (Re = 264, from the 0.198x rise
speed and d_eq over t = 10-15, as on 0.296x), the 0.198x value is 3.5%
below Feng and Michaelides (2001, 77.7) and 8.5% below potential flow
(82.0).

### Against Sc = 4 and Sc = 1

c is passive, so each run's bubble moves as in the Sc = 4 run on the same
mesh: over t = 10-15 their mean rise speeds agree within 0.04% and their gas
volumes within 1.2e-5. The ratio of the studies' Sh on each mesh (t = 10-15,
printed by mesh_sensitivity_sc20_pid.py) gives the apparent exponent n of
Sh ~ Sc^n:

| Run    | Sh, Sc = 4 | Sh, Sc = 20 | n, Sc = 4-20 | n, Sc = 1-20 |
|--------|------------|-------------|--------------|--------------|
| 1.5x   | 28.24      | 90.09       | 0.721        | 0.615        |
| 1x     | 31.89      | 100.43      | 0.713        | 0.615        |
| 0.667x | 33.69      | 99.84       | 0.675        | 0.592        |
| 0.444x | 33.26      | 86.80       | 0.596        | 0.540        |
| 0.296x | 33.15      | 78.21       | 0.533        | -            |

Between Sc = 1 and 4 the exponent is 0.48-0.50 on every mesh; between 4 and
20 it falls with refinement towards it, from 0.72 on 1.5x to 0.53 on 0.296x,
so the excess on the coarser meshes is numerical. Against the converged
Sc = 4 value (33.15 on 0.296x), Sh = 75.01 on 0.198x gives n = 0.507, and
the extrapolated Sc = 20 values n = 0.486-0.492: Sh ~ Sc^0.5 from Sc = 1 to
20.

### Concentration field

c over t = 10-15 lies in [-0.18, 1.15] on 2.25x, [-0.04, 1.30] on 1x (the
largest overshoot), [-0.06, 1.08] on 0.296x and [-0.03, 1.02] on 0.198x.
The far-field deficit stays below 4e-6, and no bubble drifts sideways
(`path.py`: lateral path below 0.001 D). Each run directory also has post.csv and animation.mp4
(`submit-animate-frontier.sh`, labelled "Sc = 20, ..."), whose charts span
Sh up to 120 and MTC up to 0.03 and end at t = 15. The study directory's
montage/animation-Sc20-meshes.mp4 sets the seven runs' slices side by side,
one frame per time unit (crops of each run's frames, by montage_sc20.py
there).

## Sc = 100, with Sc = 20 and 1150 (Frontier, October 2026)

At Sc = 100 (Pe = 23,140) the concentration boundary layer, about
Pe^-1/2 = 0.0066 D thick, is thinner than at Sc = 20 by 5^1/2 = 2.24, almost
exactly two refinement levels (1.5^2 = 2.25). So each mesh resolves it at
Sc = 100 as the mesh two levels coarser does at Sc = 20:

| Sc = 100 mesh | GLL spacings across Pe^-1/2 | Sc = 20 mesh with the same | Sh there at Sc = 20 |
|---------------|-----------------------------|----------------------------|---------------------|
| 0.296x        | 1.03                        | 0.667x                     | 99.82               |
| 0.198x        | 1.55                        | 0.444x                     | 86.80               |
| 0.132x        | 2.32                        | 0.296x                     | 78.21               |
| 0.088x        | 3.50                        | 0.198x                     | 75.01               |

The study skips 0.296x and coarser, where the Sc = 20 meshes of the same
resolution overestimate Sh by 28% and more, and uses 0.198x (Nk = 135),
0.132x (Nk = 202) and 0.088x (Nk = 304). Run from rest to t = 15 with the
whole mesh refined, as before, these would take about 100k node-hours
(0.132x: 4.2M elements at dt = 3.125e-6; 0.088x: 13.9M at 1.5625e-6).
Instead:
- c is passive, so further species ride on the same flow at little cost
  (`SPECIES`, scalars named c<Sc>, output in `data-c<Sc>.csv`, read by
  `sherwood.py --species c<Sc>`; 12% more per step for two). The 0.198x run
  of the Sc = 20 study carries Sc = 100 and Sc = 1150 (FLiBe's) from t = 0,
  so its three species develop exactly as in the earlier studies: over
  t = 10-15 it gives Sh = 213.13 ± 0.31 at Sc = 100 and 1899 ± 5 at
  Sc = 1150 (settled from t = 11; apparent exponents 0.65 and 0.80 against
  its Sc = 20 Sh, both unconverged).
- 0.132x and 0.088x start at t = 10 from that run (`FROM`, `START`),
  interpolated onto their meshes with all three species continuing, and run
  about 3 time units.
- They refine only the fine cube around the bubble and size the rest of the
  mesh as 0.198x (`Nk_outer` = 135): 2,696,987 and 5,905,466 elements
  (0.088x takes 54 min and 51 GB to mesh, `MESH_ONLY`).

Sc = 20 thereby also gets 0.132x and 0.088x. Sc = 1150 (boundary layer
0.0019 D, 1.0 GLL spacing on 0.088x, like Sc = 20 on 0.667x) cannot converge
on these meshes; its trend shows how far the study's compute is from it.

```
SC=20 SPECIES="100 1150" END_TIME=13 FROM=~/<campaign-name>/Sc20-pid-prod/0.198x START=10 \
    MAX_ELEMENTS=7000000 MAX_MEMORY_GB=96 PYTHON=... GMSH2NEK=... \
    ./setup-runs.sh ~/<campaign-name>/Sc100-pid-prod 0.132x:202:3.125e-6:1:135 0.088x:304:1.5625e-6:1:135
```

Estimated cost (the step-cost model of Running on Frontier, +12% for the two
species): 0.198x about 3,500 node-hours (54 h on 64 nodes, to t = 15), and
for 3 time units on 64 nodes 0.132x 33 h, 2,100 node-hours, and 0.088x
121 h, 7,800 node-hours.

### Results

Sh over t = 10.5-11, the stretch all three runs share once the finer ones
have settled. The values come from `mesh_sensitivity_sc100_pid.py` in the
papers repository, which makes the paper's figures and GCI table from these
runs' CSVs; `sherwood.py --tmin 10.5 --tmax 11` agrees within 0.01%.

| Species   | 0.198x | 0.132x | 0.088x | observed order | GCI, 0.132x-0.088x | Richardson, p = 2 (observed p) |
|-----------|--------|--------|--------|----------------|--------------------|--------------------------------|
| Sc = 20   | 74.89  | 74.02  | 73.74  | 2.78           | 0.38%              | 73.52 (73.61)                  |
| Sc = 100  | 212.14 | 188.77 | 174.47 | 1.25           | 8.1%               | 163.2 (153.0)                  |
| Sc = 1150 | 1884   | 1466   | 1124   | 0.54           | 30%                | 855 (-)                        |

- Sc = 20 converges. Richardson extrapolation gives 73.5-73.6, 2.0% below
  0.198x's t = 10-15 mean (75.01, GCI 4.26% in the Sc = 20 study). That is a
  little above the Sc = 20 study's extrapolation from the uniformly refined
  meshes (72.5-73.1).
- Sc = 100 converges slowly. It falls by 11.0% from 0.198x to 0.132x and by
  7.6% from 0.132x to 0.088x (GCI 15% with the observed order).
  - Sc = 20 fell by 9.9% and 4.1% on the meshes that resolve its boundary
    layer as these resolve Sc = 100's (0.444x, 0.296x, 0.198x). For example,
    0.088x has 3.5 GLL spacings across Pe^-1/2 at Sc = 100, as 0.198x has at
    Sc = 20.
  - So at the same resolution Sc = 100 is further from converged: 0.088x is
    7-14% above its extrapolated values, while 0.198x is 2% above Sc = 20's.
- Sc = 1150 does not converge: its boundary layer spans one GLL spacing on
  0.088x. Sh falls by 22% and then 23%, and on 0.088x it is still about twice
  the correlations' (Feng and Michaelides 2001: 575 at Re = 264).
- The apparent exponents (`sc_exponent.py`) fall with refinement:
  - Between Sc = 20 and 100 they are 0.65, 0.58 and 0.54 on 0.198x, 0.132x
    and 0.088x. Between the extrapolated values n is 0.50 with p = 2 (0.45
    with the observed orders); a clean bubble at high Pe has 1/2.
  - Between Sc = 20 and 1150 they are 0.80, 0.74 and 0.67.
- At Re = 264 (0.088x's rise speed, 1.139), Feng and Michaelides 2001 gives
  Sh = 171.0 at Sc = 100 and potential flow 183.2. 0.088x is 2.0% above Feng
  and Michaelides; the extrapolated 153-163 is 5-11% below it.

Both finer runs had settled by t = 10.5:
- 0.132x's means over t = 10.5-11 are within 0.05% of its t = 11-13 ones for
  all three species.
- 0.088x's samples from t = 10.6 to 11 are within 0.3% of its window means.

### 0.132x

| Species  | 0.198x, t = 10-15 (from t = 0) | 0.198x, t = 11-13 | 0.132x, t = 11-13 | change |
|----------|--------------------------------|-------------------|-------------------|--------|
| Sc = 20  | 75.01 ± 0.03                   | 75.02             | 73.99 ± 0.01      | -1.4%  |
| Sc = 100 | 213.13 ± 0.31                  | 213.22            | 188.72 ± 0.06     | -11.5% |
| Sc = 1150| 1899 ± 5                       | 1901              | 1466 ± 2          | -22.9% |

0.132x (October 15-16, five 6 h batch jobs on 92 nodes, 0.0996 s per step,
2,489 node-hours) settled within half a time unit of its start from 0.198x:
every half-unit mean of Sh from t = 10.5 to 13 is within 0.1% of the t = 11-13
mean for all three species, and its rise speed is within 0.07% of 0.198x's.
For Sc = 20 the change from 0.198x to 0.132x continues the convergence of the
uniformly refined meshes (-9.9% and -4.1% before it): the observed order of
the triplet 0.296x, 0.198x, 0.132x is 2.8, the GCI between 0.198x and 0.132x
1.4% (p = 2; 0.85% with the observed order) and Richardson extrapolation
73.2-73.5 (0.132x refines only the fine cube, and its window is t = 11-13,
over which 0.198x's mean is within 0.02% of its t = 10-15 one). Sc = 100 falls
by 11.5%, as much as Sc = 20 did between the meshes with the same boundary
layer resolution (0.444x to 0.296x, -9.9%), and Sc = 1150 is far from
converged. The apparent exponents on 0.132x are 0.58 (Sc = 20 to 100) and
0.74 (20 to 1150).

0.132x's post.csv and animation.mp4 (labelled "Sc = 20, 0.132x ...", one
frame per checkpoint) come from its checkpoints cut down by
`subset-checkpoints.py` (see Running on Frontier). Its bubble's aspect
ratio, 1.832, 1.836 and 1.839 at t = 11, 12 and 13, is 0.1-0.2% below
0.198x's (1.834, 1.840, 1.843), and its interface area 0.03% above.

### 0.088x

At 64 nodes 0.088x runs about half a time unit per day. Only the extended
partition allows 64 nodes for that long (batch allows 2 h), so it ran there
in two jobs, the first stopped by `BUBBLE_STOP_AT` before its time limit:

| Job     | Dates         | t            | Steps   | Hours | s per step | Node-hours |
|---------|---------------|--------------|---------|-------|------------|------------|
| 5696841 | October 19-20 | 10-10.5417   | 346,701 | 23.95 | 0.244      | 1,533      |
| 5780896 | October 30-31 | 10.5417-11   | 293,299 | 18.55 | 0.224      | 1,187      |

That is 2,720 node-hours for one time unit, against the estimate of 2,600
above. The second job waited 2.4 days in the queue: extended runs one job per
user, and jobs of projects with a priority boost went first.

The first job hit a spurious current in the gas:
- The largest speed in the domain is otherwise 1.87. From t = 10.23 it rose to
  3.6, 4.9 and 5.4 at t = 10.3, 10.4 and 10.5.
- The checkpoint's per-element bounds place it, at t = 10.5417, in two
  elements inside the bubble (psi <= 0.002).
- The step cost rose in two stages, from 0.22 to 0.25 s and then 0.278 s. The
  pressure iterations rose from 2 to 3 and then 3.7, and the CFL number spiked
  to 0.013 from its 0.005.
- By t = 10.5417 the largest speed had fallen back to 3.0.

The restart re-excited it:
- The second job began at 0.38 s per step, with 7 pressure iterations and a
  CFL number of 0.009 (up to 0.016).
- Over 7,500 steps (0.012 time units) these decayed to 0.22 s, 2 iterations
  and 0.005.
- From t = 10.6 on the largest speed was 1.87 again.

Sh shows none of it: Sc = 20's samples from t = 10.2 to 11 stay within 0.1%
of their mean (73.70-73.83). The run keeps the default `pressureExtOrder`
(2): unlike the Bo = 4 pilot's (below), this gas core settled by itself.
`[CASEDATA] traceVelocity = 8`, which prints where |u| exceeds 8 and was set
for the second job, never fired.

Nor does the bubble: over t = 10.5-11 its rise speed is within 0.06% of
0.132x's (0.002% at t = 11), its gas volume within 0.005% and its interface
area 0.02-0.04% above (data.csv).

`wake.py` on the t = 11 checkpoints (job 5806484, 12 min on one node) shows
the same bubble and wake:
- The aspect ratio is 1.824 on 0.088x and 1.830 on 0.132x (whose post.csv
  gives 1.832), 0.3% lower. 0.088x's front sits 0.0018 D higher, about one of
  its GLL spacings; the rear and the equatorial radius differ by 0.0006 D or
  less. At t = 10.5417 it was 1.822: the bubble still flattens slowly, as
  0.132x's does from t = 11 to 13.
- On the axis below the bubble the liquid's velocity is within 0.002 u_in of
  0.132x's at the nine depths both print, from 0.075 to 2.475 D (u_in, the
  inflow speed, is 1.140 on both). On both meshes its speed is below
  0.05 u_in to 0.275 D below the rear and below 0.1 u_in to 0.425 D.
- Just behind the rear the liquid is nearly at rest. 0.075 D below it, it
  moves up towards the bubble at 0.0016 u_in on 0.088x and 0.0022 u_in on
  0.132x: a standing eddy only just forming. On 0.088x at t = 10.5417 it
  moved away at 0.0021 u_in instead. Sh settled regardless (Results).

### Starting from a developed flow

Tests on the Sc = 20 meshes (answinter26/restart-tests, debug QOS) chose
how the finer runs start, against the continuous Sc = 20 runs:
- A species started afresh at t = 10 reads high for several time units, while
  the slowly renewed liquid behind the bubble adjusts. With c = psi, as at
  t = 0 ([CASEDATA] speciesStart), Sh on 0.444x was 2.7, 1.7 and 1.2% high
  over the half units from t = 10.5 (and still 2.3% at t = 11-11.5 on 0.296x
  started from 0.444x). Started from another species with its deficit
  scaled by (Sc_from/Sc)^1/2 ([CASEDATA] speciesStartSc; Sc = 20 from the
  Sc = 4 run, the same factor of 5 as 20 to 100), it was 2.4, 1.2, 0.8 and
  0.6% high. A species continued from its own run matched it within 0.01%.
- A species continued across an interpolation onto a finer mesh (0.444x
  onto 0.296x) matched the continuous run's Sh within 0.6% from the first
  quarter time unit on (within 0.3% after it). The flow takes longer: the
  rise velocity starts 0.66% low and swings to +0.34% and -0.20% over the
  first 1.5 time units, and the bubble keeps the coarser mesh's gas volume
  (+0.24%, its interface profile is wider).
- An interpolated start also brings the coarser mesh's psi profile, wider
  than the new mesh's interface width eps, while lvlSet builds the delta
  function with the new eps. On Nk40 and Nk60 started from Nk27 (the Bo = 4,
  Sc = 4 pilot below), the interface area read 16% high and the gas core
  blew up within 100 steps, with the surface tension spread into the gas.
  `[CASEDATA] clsFromTls = <start time>`, which setup-runs.sh now sets for
  an interpolated start, rebuilds psi from the TLS at the new width, as at
  t = 0, and both runs then went on stably. Their gas volume reads 2.4 and
  3.6% lower after the rebuild without any gas lost: the integral of 1 - psi
  exceeds the sharp volume by pi^2 eps^2/3 times the integral of the mean
  curvature over the interface ((4/3) pi^3 R eps^2 for a sphere), which for
  spheroids of the bubble's aspect ratios, 2.3-2.8, predicts drops of
  0.0125-0.0131 and 0.0183-0.0192 against the 0.0126 and 0.0190 observed.
  Likewise the interface area exceeds the sharp area by (4/3) pi^3 eps^2,
  for any closed interface (Gauss-Bonnet); both match every Sc = 4 run's
  first sample (t = 0.1) within 0.06%. Sh divides by this area, so it reads
  low by that excess, at Eo = 1 2.9% on 1.5x, 1.3% on 1x, 0.6% on 0.667x and
  0.25% on 0.444x: a part of its rise with refinement.
- nekRS interpolates a restart with Nek5000's gfldr, which reads passive
  scalars only into the ldimt - 1 slots after a temperature slot, and nekRS
  sizes its Nek5000 interface with ldimt = the number of scalars: the last
  scalar of these files (no temperature) came out as 0. submit-bundle-
  frontier.sh therefore raises ldimt by one in the case's
  .cache/nek5000/SIZE for a run whose startFrom has +int (nekRS keeps a SIZE
  with a larger ldimt).
- With two further species, the run's own species c matched a run without
  them within 1.4e-5 in Sh over 1.8 time units (round-off).

## Bo = 4 pilot: a 6.23 mm bubble (Frontier, October 2026)

The bubble of the studies above, one capillary length (3.12 mm, Eo = 1),
rises with an almost constant shape. To see whether a larger bubble
oscillates, a pilot ran a bubble of two capillary lengths (6.23 mm, Eo = 4:
Re = 654.6, We = 10.67, Fr = 1.633 with the same velocity scale; Sc = 1)
from rest to t = 15 on a mesh named Nk27 (28,750 elements):
- Its finest elements are the 1x mesh's, h = 4/27 D, so relative to the
  bubble's size it is as fine as 1x. It is not 1x of this bubble's
  Kolmogorov scale, which `cpu/common/calc_dimensionless_numbers.py` puts at
  0.0615 mm, 0.0099 D (0.0215 D at Eo = 1): there dx = h/7 is 2.1 lambda_K.
  The Bo = 4 meshes are therefore named by Nk (h = 4/Nk D) rather than by a
  Kolmogorov multiple.
- Its fine cube and wake column are wider than the Eo = 1 meshes'
  (`R_IFACE` = `R_WAKE` = 1.0 D instead of 0.75; fine cube 15^3 cells,
  half-width 1.11, against 1x's 13^3 and 0.963), hence the extra elements
  (1x has 23,805). The flatter bubble's rim reaches 0.66-0.73 D from its
  centre (spheroids of the pilot's aspect ratios, 2.3-3.2, below), close to
  the 0.75 D the Eo = 1 meshes refine; the Eo = 1 bubble's is at 0.61 D.

```
RE=654.6 WE=10.67 R_IFACE=1.0 R_WAKE=1.0 END_TIME=15 PYTHON=... GMSH2NEK=... \
    ./setup-runs.sh ~/<campaign-name>/Bo4-pid-pilot Nk27:27:1e-4:0.5
```

It ran in two debug jobs on 16 nodes (0.07 s per step), plus two failed
restarts: 55 node-hours in all.

**Stability.** Restarted from t = 9.524, the run blew up at t = 9.88 (dt =
1e-4) and again at t = 9.90 (dt = 5e-5): |u| at a face of the central
element, in the gas core, grew from ~3 to 10, then about doubled every two
steps, alternating from step to step, until the CFL check stopped the run.
That points at the explicitly extrapolated pressure of the rho splitting
(rho0 = the gas density, second-order extrapolation by default). With
first-order extrapolation (`[CASEDATA] pressureExtOrder = 1`) from the same
checkpoint, at dt = 1e-4, the run went on to t = 15 with |u| at most 4.1.
Over t = 9.5-9.8, before the blow-up, its Sh, rise speed and interface area
were within 0.5%, 0.5% and 0.05% of the second-order run's at dt = 5e-5. A
Bo = 4 run should use first-order extrapolation from the start. Its largest
velocities, 2-4 throughout (3-6 times the rise speed), are in the gas core
and on the gas side of the interface band, while the liquid stays below
0.95.

**Results**, t = 5-15, against the Eo = 1 bubble on the mesh with the same
h/D (Sc = 1 study, 1x), each in its own units (D and 1.633 (g D)^1/2, i.e.
10.9 and 15.4 ms per time unit):

| t = 5-15                    | Eo = 1, 3.12 mm   | Eo = 4, 6.23 mm  |
|-----------------------------|-------------------|------------------|
| Re (rise speed, d_eq)       | 247               | 448              |
| Sh                          | 15.90             | 19.63 ± 0.45     |
| Sh, rms of the 0.1 samples  | 0.04              | 1.86             |
| Interface area (sphere: pi) | 3.345             | 3.807            |
| Area, rms                   | 0.17%             | 3.2%             |
| Aspect ratio (range)*       | 1.76 (1.70-1.78)  | 2.80 (2.32-3.15) |
| Rise speed, rms             | 1.2% (slow drift) | 5.3%             |
| Lateral speed, largest      | 8e-5              | 0.019            |

\* From `post.csv` (every 0.5); for Eo = 1 that of the Sc = 4 run on 1x,
whose bubble moves as the Sc = 1 run's.

- The Eo = 4 bubble oscillates in shape: its area swings from -6% to +5%
  about a mean 21% above a sphere's, with maxima 2.6-3.3 time units apart
  (mean 2.9, i.e. 45 ms; the l = 2 period of a spherical bubble of this
  size, after Lamb, is 2.1). It rises slower when flatter (correlation of
  rise speed and area -0.77).
- Its path becomes unstable: the lab-frame lateral speed grows from noise
  at 1.3-1.5 per time unit from t = 5 and from t = 10 fluctuates about 1% of
  the rise speed (at most 2.7%). The lateral offset stays below 0.01 D up to
  t = 15, so no zigzag has developed yet. The PID controller would not
  prevent one: it moves the frame with the bubble, and `path.py` reads the
  bubble's lab-frame velocity.
- At this resolution the Eo = 1 Sh is about 8% below its Richardson
  extrapolation (17.39), and the Eo = 4 boundary layer is thinner (Pe = 448
  against 247), so 19.6 is a coarse-mesh value. A Bo = 4 study would need the
  finer meshes and, for the path, longer runs.

The run directory has post.csv and animation.mp4, labelled "Bo = 4, Sc = 1,
1x Kolmogorov (28750 elements)": 1x there is the 1x mesh's h/D, 2.1 times
this bubble's Kolmogorov scale.

### Sc = 4: the Schmidt number exponent

To see how Sh scales with Sc for this bubble, the pilot's flow at t = 15 ran
on with c (Sc = 1) continuing and a second species at Sc = 4, c4, started
afresh from c with its deficit halved (`speciesStart`). It ran on the pilot's
mesh (Nk27) and on two finer ones, Nk40 and Nk60, which start from it
interpolated with psi rebuilt (`clsFromTls`, see Starting from a developed
flow). All three have the pilot's wider fine cube and wake column and are
refined together, as the Eo = 1 meshes are:

| Mesh | h (finest) | Eo = 1 mesh with this h | elements (that mesh's) | fine cube             | dx / this bubble's lambda_K | GLL spacings across the c4 layer | dt     |
|------|------------|-------------------------|------------------------|-----------------------|-----------------------------|----------------------------------|--------|
| Nk27 | 4/27       | 1x                      | 28,750 (23,805)        | 15^3, half-width 1.11 | 2.14                        | 1.1                              | 1e-4   |
| Nk40 | 4/40       | 0.667x                  | 80,850 (52,142)        | 23^3, half-width 1.15 | 1.45                        | 1.7                              | 5e-5   |
| Nk60 | 4/60       | 0.444x                  | 212,064 (154,652)      | 33^3, half-width 1.10 | 0.96                        | 2.5                              | 2.5e-5 |

The c4 boundary layer is about Pe^-1/2 = 0.024 D thick (Pe = Re Sc = 1760,
below). The runs were set up by

```
SC=1 SPECIES="4" RE=654.6 WE=10.67 R_IFACE=1.0 R_WAKE=1.0 END_TIME=25 \
    FROM=~/<campaign-name>/Bo4-pid-pilot/Nk27 START=15 PYTHON=... GMSH2NEK=... \
    ./setup-runs.sh ~/<campaign-name>/Bo4-sc4-pilot Nk27:27:1e-4:0.5 \
    Nk40:40:5e-5:0.5 Nk60:60:2.5e-5:0.5
```

with `pressureExtOrder = 1` and `traceVelocity = 8` added to each
[CASEDATA]. One 2 h debug job ran the three side by side on 16, 32 and 64
nodes (0.074, 0.057 and 0.049 s per step), Nk27 from t = 16, where a first
try without clsFromTls had left it: about 230 node-hours of cfd205 in all,
as nfu106 no longer takes jobs. Nk40 reached t = 20.8 and Nk60 t = 18.4.
Nk27 blew up at t = 21.66 (below), so its data end at t = 21.5.

c and c4 see the same flow, so the ratio of their Sh cancels most of the
shape oscillation, which moves each by about 10%. `sc_exponent.py` gives n in
Sh ~ Sc^n from the window means, ± the standard error of its 1 time unit
batch values:

| Run  | t         | Sh, Sc = 1   | Sh, Sc = 4   | n             | c4 (c) above 1 | area | Re  |
|------|-----------|--------------|--------------|---------------|----------------|------|-----|
| Nk27 | 16.5-21.5 | 21.32 ± 0.44 | 54.43 ± 2.08 | 0.676 ± 0.015 | 23% (6.5%)     | 3.71 | 436 |
| Nk40 | 16.5-20.5 | 21.47 ± 0.20 | 50.42 ± 0.26 | 0.616 ± 0.003 | 16% (1.1%)     | 4.09 | 443 |
| Nk60 | 17-18.4   | 21.52        | 47.00        | 0.564*        | 8% (0%)        | 4.21 | 436 |

The overshoot column is the mean c_max - 1 of c4 (of c in brackets); area
and Re (rise speed, d_eq) come from `sherwood.py`. \* Still rising: 0.551,
0.556 and 0.565 over the half units from t = 16.5, and 0.574 over t =
18.2-18.4.

- c4's Sh reads about 300 over the first step and twice its later value
  over the first 0.1 time units. It then falls below that value over
  t = 15.5-16 and recovers. n settles from about t = 16.5 on Nk27 and
  t = 17.5 on Nk40, where it read 0.570, 0.586, 0.605 and 0.607 over the
  half units from t = 15.5, then 0.61-0.63. On Nk60 n was still rising at
  t = 18.4, and its bubble, flatter than Nk27's, was still adjusting from
  the interpolated start (area 3.85 at t = 15, 4.25 at t = 17.5-18).
- n falls with refinement because Sh(c4) does (54.4, 50.4 and 47.0), while
  Sh(c) changes by less than 1%. The c4 boundary layer, about Pe^-1/2 =
  0.024 D thick (Pe = Re Sc = 1760), spans 1.1, 1.7 and 2.5 GLL spacings on
  the three meshes, and on Nk27 the interface band (eps = 0.032) is wider
  than the layer. The Eo = 1 bubble's Sc = 20 boundary layer spans about as
  many on 0.667x, 0.444x and 0.296x (1.0, 1.6 and 2.3). There the apparent
  exponent between Sc = 4 and 20 was 0.675, 0.596 and 0.533, and 0.507 on
  0.198x (3.5) against the converged Sc = 4 value, while Sc = 1 to 4 gave
  0.48-0.50 on every mesh (see Against Sc = 4 and Sc = 1). The excess here
  is most likely numerical too. These meshes bound n from above at about
  0.57-0.58 (Nk60, not yet settled), and Sh ~ Sc^0.5, as for Eo = 1, is the
  likely limit. A mesh with the c4 layer across 3.5 GLL spacings (Nk85-90,
  about 0.3x) could confirm it.
- The lateral speed grows on every mesh, and the two finer meshes agree: at
  t = 18.4 it is 0.085 on Nk40 and 0.083 on Nk60, both bubbles having moved
  0.15 D sideways since t = 15 in the same direction. On Nk40 it reached
  0.17 by t = 20.5 (0.44 D sideways), growing more slowly after t = 19
  (e-folding time about 2 before, 4 after). On Nk27 it grew faster, to 0.22
  at t = 18.4 and 0.38 at t = 20.2, up to 70% of the rise speed: an oblique
  path, 1.2 D sideways by t = 21.5.
- Nk27's gas core then blew up. From t = 21.66, |u| exceeded 8 at psi =
  0.004, 0.29 D from the centre, and grew smoothly, 1.3-1.8 times per 0.1
  time units (not alternating as at t = 9.9). The area went from 3.54 to 5.6
  by t = 22.1. Nk27's gas core had run as fast as Nk40's (mean u_max 4.4
  and 4.6; Nk60 2.7). Its later rows are in Nk27/failed-5779014/ (its
  t = 22 checkpoint has been deleted).

Each run directory has post.csv and animation.mp4 (`ANIMATE_SPECIES=c4`,
labelled "Bo = 4, Sc = 4, 1x (28750 elements)", "0.667x" and "0.444x": the
Eo = 1 mesh with the same h/D): c4 on the slice and its MTC and Sh, from
t = 15. On Nk27 the wake has left the z = 0 slice by t = 21.5, as the path
turns oblique.

### Nk90 (November 2026)

Nk90 (h = 4/90, as Eo = 1's 0.296x; 632,949 elements (that mesh's 441,864),
fine cube 47^3, half-width 1.04; dx = 0.64 lambda_K; the c4 layer across 3.8
GLL spacings; dt = 1.25e-5) started from the same t = 15 start file as Nk40
and Nk60 and ran to t = 18:

```
SC=1 SPECIES="4" RE=654.6 WE=10.67 R_IFACE=1.0 R_WAKE=1.0 END_TIME=18 MAX_MEMORY_GB=24 \
    PYTHON=... GMSH2NEK=... ./setup-runs.sh ~/<campaign-name>/Bo4-sc4-pilot Nk90:90:1.25e-5:0.5
```

then by hand, as the pilot's directory is now only on the nfu106 mirror:
start.fld linked to ../start-Bo4-pid-pilot-Nk27-t15.fld, `startFrom =
start.fld+int+u+p+s`, `clsFromTls = 15`, `speciesStart = 15`,
`speciesStartSc = 1`, the pilot's t = 15 row of data.csv, and
`pressureExtOrder = 1` and `traceVelocity = 8`. It ran on 32 nodes at 0.078
s per step (1.4 times the step-cost model) in three 2 h batch jobs, 167
node-hours, and |u| never exceeded 8.

Over the window all four meshes share, t = 16.5-18 (the test matrix's),
with each mesh's GCI against the one before it, 1.25 |Sh_coarse -
Sh_fine|/Sh_fine/(1.5^2 - 1) as for Eo = 1 (with r = 1.5 that is the relative
change):

| Run  | Sh, Sc = 1 | Sh, Sc = 4 | n     | GCI, Sc = 1 | GCI, Sc = 4 | c4 above 1 | area | Re  |
|------|------------|------------|-------|-------------|-------------|------------|------|-----|
| Nk27 | 20.93      | 53.25      | 0.674 |             |             | 25%        | 3.77 | 453 |
| Nk40 | 21.86      | 51.19      | 0.614 | 4.2%        | 4.0%        | 15%        | 4.13 | 436 |
| Nk60 | 21.88      | 47.38      | 0.557 | 0.1%        | 8.0%        | 8%         | 4.15 | 445 |
| Nk90 | 22.42      | 47.00      | 0.534 | 2.4%        | 0.8%        | 2%         | 4.07 | 461 |

- At Sc = 4, Nk90 is within 0.8% of Nk60, so Eo = 4 meets the Sc = 4 GCI <
  5% criterion. n falls on to 0.534, towards the Eo = 1 value (0.487 for the
  power law fitted to Eo = 1's Richardson extrapolations).
- Sc = 1 moved by +2.5% instead. Over this window Nk90's rise Reynolds
  number is 3.6% above Nk60's (461 against 445), which at Sh ~ Re^1/2
  accounts for most of it: the window is half a period of the shape oscillation (about 3
  time units), and the runs' oscillations have drifted apart since t = 15,
  so window means differ by a few percent with the phase as well as with
  the resolution.
- c4's overshoot keeps falling with refinement, and c no longer overshoots;
  at t = 18 no element of Nk90 has c or c4 above 1.1 or below -0.1.

## Bo = 20 study: a 13.9 mm bubble (Frontier, November 2026)

A bubble of 20^1/2 = 4.47 capillary lengths (13.94 mm, Eo = 20: Re = 2189,
We = 53.33, Fr = 1.633 with the same velocity scale), carrying Sc = 1 (c) and
Sc = 4 (c4), refined until Sh at Sc = 4 has GCI < 5%. Its Kolmogorov length
is 0.0557 mm (0.0040 D), so Nk60, Nk90 and Nk135 are 2.4, 1.6 and 1.1 times
it. If it rises at Re ~ 950, near the Davies-Taylor speed of a large bubble
(0.71 (g D)^1/2, 0.43 times the velocity scale), its Sc = 4 boundary layer
is about Pe^-1/2 = 0.016 D thick: 1.7, 2.6 and 3.8 GLL spacings on the three
meshes (at Eo = 1, Sc = 4 and 20 reached GCI < 5% once the finest mesh had
3.2).

The plan was Nk60 from rest to t = 20, then Nk90 and Nk135 from its t = 12
checkpoint. Nk60 blew up at t = 12.34, so Nk90 started from its t = 10
checkpoint instead and ran to t = 11, and the two are compared over t =
10.5-11 (method (a) of the test matrix). Nk135 has not run.

```
SC=1 SPECIES="4" RE=2189 WE=53.33 R_IFACE=1.25 R_WAKE=1.25 END_TIME=20 PYTHON=... GMSH2NEK=... \
    ./setup-runs.sh ~/<campaign-name>/Bo20-pid-prod Nk60:60:2.5e-5:0.5
SC=1 SPECIES="4" RE=2189 WE=53.33 R_IFACE=1.25 R_WAKE=1.25 END_TIME=11 \
    FROM=~/<campaign-name>/Bo20-pid-prod/Nk60 START=10 MAX_MEMORY_GB=24 PYTHON=... GMSH2NEK=... \
    ./setup-runs.sh ~/<campaign-name>/Bo20-pid-prod Nk90:90:1.25e-5:0.5
```

with `pressureExtOrder = 1` and `traceVelocity = 8` added to [CASEDATA], as
for Bo = 4. Nk60 has 278,091 elements (fine cube 39^3, half-width 1.30; its
mesh took 12 min on a login node) and Nk90 871,563 (59^3, half-width 1.31).
Nk135 would have 2,685,978, or 2,026,473 with only the fine cube refined and
the rest as Nk90.

### Nk60 from rest

Nk60 ran on 16 nodes at 0.079 s per step, 1.5 times the step-cost model of
Running on Frontier, far below the 2-3 times estimated beforehand: one
10.9 h extended job, 174 node-hours, to t = 12.34.

- The bubble never settles. Its area swings between 1.4 and 2.0 times that
  of the volume-equivalent sphere (t >= 2), its rim sheds small gas
  fragments from t ~ 4, and it drifts sideways at up to 0.23 (t = 10.6),
  against a rise speed of about 0.39. The main gas piece reaches 1.0-1.1 D
  from the centre (t = 10.5-11), inside the fine cube.
- At t = 12.34 a fragment shed by the rim reached the coarse elements
  outside the fine cube, and the run blew up. Its checkpoints are in
  Nk60/part1 (f00000-f00023, t = 0.5-12), and data.csv ends at t = 12.
- Resetting gas to liquid outside a box just beyond the fine cube
  (half-width 1.4) did not save it: in a debug test from the t = 12
  checkpoint (Bo20-pid-tests/Nk60), a fragment straddling the box's face was
  cut and the velocity blew up within 76 steps. That change was not kept.
- c and c4 overshoot from t ~ 3, when the bubble starts to deform: c4's
  c_max averages 1.49 and its c_min -0.43 over t = 10.5-11. The overshoots
  lie only in elements holding gas or the interface band (psi < 0.99) at
  the rim and in the fragments, never in the liquid (per-element bounds of
  the t = 11 checkpoints, Nk60 and Nk90).

### Nk90 from Nk60 at t = 10

Nk90 started from Nk60's t = 10 checkpoint, interpolated, with psi rebuilt
at its width (`clsFromTls = 10`) and both species continued, and ran to
t = 11 on 32 nodes at 0.105 s per step (1.5 times the model): 2.3 h of one
extended job, 75 node-hours. Its bubble follows Nk60's: over t = 10.5-11
they rise at the same speed and have the same mean interface area within
0.8%. Over t = 10.5-11:

| Run  | Sh, Sc = 1 | Sh, Sc = 4 | n     | c4 (c) above 1 | area | Re  |
|------|------------|------------|-------|----------------|------|-----|
| Nk60 | 36.08      | 93.39      | 0.686 | 49% (14%)      | 4.70 | 972 |
| Nk90 | 35.04      | 80.77      | 0.603 | 57% (30%)      | 4.66 | 977 |

- GCI (as for Bo = 4): 3.0% at Sc = 1 and 15.6% at Sc = 4, so Eo = 20 has
  not met the Sc = 4 criterion. With the flow the same on both meshes, the
  Sc = 4 change is the resolution of its boundary layer (1.7 and 2.6 GLL
  spacings).
- Nk90's c4 recovered from the interpolated start by about t = 10.7: its
  Sh was 0.74-0.78 times Nk60's over t = 10.1-10.5 and 0.86-0.88 times from
  t = 10.7 on. Over t = 10.7-11 alone the two still differ by 12.5%.
- |u| exceeded 8 on 29% of Nk90's steps, always in the gas (psi < 0.5; at
  most 10.3). The samples' u_max averages 7.6 over t = 10.5-11, against 5.8
  on Nk60.
- At t = 11 Nk90 has 13 gas pieces (Nk60 3), and one 8-element fragment
  has already left the fine cube, as Nk60's did before it blew up.
- Richardson extrapolation of the two meshes with order 2 assumed, an
  indication only, gives Sh = 34.2 at Sc = 1 and 70.7 at Sc = 4, n = 0.52.

Nk135 from Nk60's t = 10 checkpoint to t = 11, as Nk90 (dt = 6.25e-6,
scaled from Nk90's measured cost with the step-cost model), would take about
300 node-hours on 32 nodes with only the fine cube refined (9.5 h), or 390
with the whole mesh (12 h).
