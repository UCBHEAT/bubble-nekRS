#!/usr/bin/env python3
"""In-job checkpoint watcher: render every completed checkpoint into an animation
frame and a bubble-statistics row with animate.py (pvbatch), then delete the
previous one, so each run keeps only

  * its first checkpoint (<case>0.f00000: the mesh coordinates the frames need),
  * its newest complete checkpoint (the restart point),
  * checkpoints at the WATCH_KEEP times (e.g. t = 20, the branch point).

A checkpoint is complete when its size is the one its header implies (a write
that hung or died leaves it short however long it then sits still). It is
deleted only once its frame exists (or the guards below skipped it) and a newer
complete one exists; a checkpoint whose render FAILED is kept, and after
WATCH_FAIL_ALARM failures in a row <run>/.watch/RENDER_FAILING is written for the
campaign monitor. Guards keep the disk bounded if rendering falls behind:
more than WATCH_MAX_BACKLOG unrendered complete checkpoints in a run, or the
watched runs holding more than WATCH_LIMIT_GB, and the oldest unrendered ones
are skipped (their frames are lost, the run is not). A checkpoint bigger than
WATCH_RENDER_MAX_GB (default 40) is never rendered in the job, only pruned like
a skipped one: pvbatch needs several times its size in memory, on a node that
also runs the case (an Eo 9 Nk202 checkpoint is ~240 GB). Such runs get their
frames from the isoSurface output instead (3D-pid/animate_iso.py). For them,
WATCH_KEEP_FIRST=0 prunes the first checkpoint like the others once a newer one is
complete: its coordinates only serve renders in the job, so set it only with
WATCH_RENDER_MAX_GB=0 (nothing rendered here); the first file of a big run is its
largest (an Eo 9 Nk202 first file is 241 GB).

  ckpt_watch.py <stop file> <run dir> [<run dir> ...]

Runs until <stop file> exists (the job script creates it when the cases end),
then renders what is left (up to WATCH_FINAL_S), prunes, merges post.csv and
encodes <run>/animation.mp4 at one time unit per second of video (frame_rate():
1/checkpointInterval from the run's .par; WATCH_FPS overrides); checkpoints
still unrendered then are left in place for render-ckpts.sh. Frames:
<run>/frames/frame_<round(10 t)>.png; statistics: <run>/post/post_<same>.csv
(animate.py merge joins them).
"""
import glob
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time

POLL = int(os.environ.get('WATCH_POLL', '15'))
STABLE_S = int(os.environ.get('WATCH_STABLE_S', '60'))
MAX_BACKLOG = int(os.environ.get('WATCH_MAX_BACKLOG', '3'))
LIMIT_GB = float(os.environ.get('WATCH_LIMIT_GB', '110'))
KEEP = [float(x) for x in os.environ.get('WATCH_KEEP', '').split()]
SPECIES = os.environ.get('ANIMATE_SPECIES', 'c20')
# Statistics with POST_PV (5.13.2 works on Aurora compute nodes), frames with
# FRAME_PV and FRAME_ARGS (5.13.2's renderer segfaults; 6.0.0 hangs on the
# nodes' GPUs through EGL unless pointed at a software backend).
POST_PV = os.environ.get('WATCH_POST_PV', '/soft/visualization/paraview/v5.13.2')
FRAME_PV = os.environ.get('WATCH_FRAME_PV', '/soft/visualization/paraview/v6.0.0')
FRAME_ARGS = os.environ.get('WATCH_FRAME_ARGS', '--opengl-window-backend OSMesa')
FRAME_ENV = os.environ.get('WATCH_FRAME_ENV', 'LIBGL_ALWAYS_SOFTWARE=1')
# Home-wide guard on the real quota (Aurora /home is a 2-way FLR mirror, so a
# file costs twice its size, and another job's watcher shares the quota): above
# WATCH_HOME_GUARD_GB of the user's /home quota, skip all pending renders so only
# the first, newest and KEEP checkpoints stay.
HOME_GUARD_GB = float(os.environ.get('WATCH_HOME_GUARD_GB', '140'))
HOME_FS = os.environ.get('WATCH_HOME_FS', '/home')
_quota_cache = [0.0, None]


def home_used_gb():
    """The user's used quota on HOME_FS in GB (cached 120 s), or None."""
    now = time.time()
    if now - _quota_cache[0] < 120:
        return _quota_cache[1]
    try:
        out = subprocess.run(['lfs', 'quota', '-q', '-u', os.environ.get('USER', ''), HOME_FS],
                             stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                             universal_newlines=True, timeout=60).stdout
        used = float(out.split()[1].rstrip('*'))/1048576
    except Exception:
        used = None
    _quota_cache[:] = [now, used]
    return used
PV = POST_PV
ANIMATE = os.environ.get('ANIMATE_PY', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'animate.py'))
FRAME_ONE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'frame_one.py')
CORES = os.environ.get('WATCH_CORES', '48-51,100-103,152-155,204-207')
THREADS = os.environ.get('WATCH_THREADS', '4')
MAX_PAR = int(os.environ.get('WATCH_MAX_PARALLEL', '3'))
RENDER_TIMEOUT = int(os.environ.get('WATCH_RENDER_TIMEOUT', '2400'))
FINAL_S = int(os.environ.get('WATCH_FINAL_S', '900'))
FAIL_ALARM = int(os.environ.get('WATCH_FAIL_ALARM', '3'))
FPS = os.environ.get('WATCH_FPS', '')   # empty: from the run's .par (frame_rate())
RENDER_MAX_GB = float(os.environ.get('WATCH_RENDER_MAX_GB', '40'))
KEEP_FIRST = os.environ.get('WATCH_KEEP_FIRST', '1') != '0'


def log(*a):
    print(time.strftime('%m-%d %H:%M:%S'), *a, flush=True)


def ckpt_time(path):
    with open(path, 'rb') as f:
        return float(f.read(132).split()[7])


def par_value(par, key):
    """The value of <key> in a nekRS .par file (case-insensitive, first match in
    any section), or None."""
    try:
        with open(par) as fh:
            for line in fh:
                k, sep, v = line.split('#', 1)[0].partition('=')
                if sep and k.strip().lower() == key.lower():
                    return v.strip()
    except OSError:
        pass
    return None


def frame_rate(par):
    """animation.mp4's frames per second: WATCH_FPS if set, else 1/checkpointInterval
    from <par> (times dt when checkpointControl counts steps), one frame per
    checkpoint playing one time unit per second; 10 if the .par does not say."""
    if FPS:
        return FPS
    try:
        interval = float(par_value(par, 'checkpointInterval') or par_value(par, 'writeInterval'))
        control = par_value(par, 'checkpointControl') or par_value(par, 'writeControl') or ''
        if control.lower().startswith('step'):
            interval *= float(par_value(par, 'dt'))
        if interval > 0:
            return '{:.4g}'.format(1/interval)
    except (TypeError, ValueError):
        pass
    return '10'


def expected_size(path):
    """The size a complete single-file nekRS field file has, from its 132-byte header,
    or None if the header cannot say (unreadable, multi-file, unknown field tag):
    header and endian tag, the element ids, then for every field component the
    values and a per-element min/max. Checked against every archived checkpoint
    and the live Aurora ones (163 files, Nk12-Nk60, with and without X)."""
    try:
        with open(path, 'rb') as f:
            h = f.read(132).split()
        wdsz, nx, ny, nz, nel, nfiles = (int(h[1]), int(h[2]), int(h[3]), int(h[4]),
                                         int(h[5]), int(h[10]))
        tag = h[11].decode()
    except (OSError, ValueError, IndexError, UnicodeDecodeError):
        return None
    if nfiles != 1 or not h[0].startswith(b'#std'):
        return None
    ncomp, i = 0, 0
    while i < len(tag):
        if tag[i] in 'XU':
            ncomp, i = ncomp + 3, i + 1
        elif tag[i] in 'PT':
            ncomp, i = ncomp + 1, i + 1
        elif tag[i] == 'S' and tag[i + 1:i + 3].isdigit():
            ncomp, i = ncomp + int(tag[i + 1:i + 3]), i + 3
        else:
            return None
    return 136 + 4 * nel + nel * ncomp * (nx * ny * nz * wdsz + 2 * wdsz)


def cut_rows(text, tmax=float('inf')):
    """A CSV's text as the frame charts need it: no partly written last line,
    one row per time (the last written, i.e. the segment that continued after a
    restart), sorted, and no row after tmax."""
    if not text.endswith('\n'):
        text = text[:text.rfind('\n') + 1]
    lines = text.splitlines(True)
    if not lines:
        return ''
    rows = {}
    for line in lines[1:]:
        try:
            t = float(line.split(',', 1)[0])
        except ValueError:
            continue
        if t <= tmax + 1e-3:   # rows can lag the header time by a step (5.00005 vs 5.0)
            rows[round(t, 4)] = line
    return lines[0] + ''.join(rows[k] for k in sorted(rows))


def label_of(run):
    m = re.search(r'Bo([0-9.]+)', os.path.basename(os.path.dirname(run)))
    eo = m.group(1) if m else '?'
    return 'Eo = {}, {}'.format(eo, os.path.basename(run))


class Run:
    def __init__(self, path):
        self.path = os.path.abspath(path)
        pars = glob.glob(os.path.join(self.path, '*.par'))
        self.case = os.path.basename(pars[0])[:-4]
        self.wdir = os.path.join(self.path, '.watch')
        os.makedirs(self.wdir, exist_ok=True)
        os.makedirs(os.path.join(self.path, 'frames'), exist_ok=True)
        os.makedirs(os.path.join(self.path, 'post'), exist_ok=True)
        self.state_file = os.path.join(self.wdir, 'state.json')
        try:
            self.state = json.load(open(self.state_file))
        except (OSError, ValueError):
            self.state = {}
        self.sizes = {}          # key -> size at the last poll
        self.proc = None         # (Popen, key, file, t, stage index, started)
        self.label = label_of(self.path)
        self.stage = os.path.join(os.path.dirname(self.path), '.anim-' + os.path.basename(self.path))
        self.fail_streak = 0
        self.alarm = os.path.join(self.wdir, 'RENDER_FAILING')
        self.clean_parts()
        self.parts_seen = self.parts()

    def save(self):
        tmp = self.state_file + '.tmp'
        json.dump(self.state, open(tmp, 'w'))
        os.replace(tmp, self.state_file)

    def parts(self):
        return sorted(glob.glob(os.path.join(self.path, 'part*')))

    def framed(self, f):
        try:
            n = int(round(10 * ckpt_time(f)))
        except (OSError, ValueError, IndexError):
            return False
        return os.path.exists(os.path.join(self.path, 'frames', 'frame_{:05d}.png'.format(n)))

    def files(self):
        fs = sorted(glob.glob(os.path.join(self.path, self.case + '0.f[0-9][0-9][0-9][0-9][0-9]')))
        return [f for f in fs if not os.path.islink(f)]

    @staticmethod
    def key(f):
        st = os.stat(f)
        return '{}:{}'.format(os.path.basename(f), int(st.st_mtime))

    def keep_time(self, f):
        try:
            t = ckpt_time(f)
        except (OSError, ValueError, IndexError):
            return False
        return any(abs(t - k) < 1e-3 for k in KEEP)

    def clean_parts(self):
        """Earlier jobs' checkpoints (part<N>/, prepare-restart.sh): drop the ones whose frame
        exists. Kept: the restart target, the KEEP times, EVERY checkpoint without a frame
        (render-then-prune: never assume an earlier job rendered it), and the coordinates file
        of any part that still holds a kept checkpoint (a checkpoint cannot be shown without it)."""
        target = os.path.realpath(os.path.join(self.path, 'restart.fld'))
        for part in sorted(glob.glob(os.path.join(self.path, 'part*'))):
            keep, drop, coords = [], [], []
            for f in sorted(glob.glob(os.path.join(part, self.case + '0.f[0-9]*'))):
                if os.path.islink(f):
                    continue
                try:
                    with open(f, 'rb') as fh:
                        h = fh.read(132).split()
                    t, isx = float(h[7]), h[11][:1] == b'X'
                except (OSError, ValueError, IndexError):
                    keep.append(f)
                    continue
                framed = os.path.exists(os.path.join(self.path, 'frames', 'frame_{:05d}.png'.format(int(round(10*t)))))
                if os.path.realpath(f) == target or self.keep_time(f) or not framed:
                    keep.append(f)
                    if not framed:
                        log(self.label, 'keeping earlier job checkpoint without a frame', f)
                elif isx:
                    coords.append(f)
                else:
                    drop.append(f)
            for f in drop + ([] if keep else coords):
                log(self.label, 'removing earlier job checkpoint (frame exists)', f)
                os.remove(f)

    def complete(self, files, final=False):
        """The complete checkpoints. With a readable header: exactly the size the
        header implies, so a write that hung or died is never complete and the last
        good checkpoint before it is never pruned for it. Otherwise the old rule: a
        newer file exists, the size has held still for STABLE_S, or the job is over."""
        out = []
        now = time.time()
        for i, f in enumerate(files):
            try:
                st = os.stat(f)
            except OSError:
                continue
            k = self.key(f)
            exp = expected_size(f)
            if exp is not None:
                if st.st_size == exp:
                    out.append(f)
            elif final or i < len(files) - 1:
                out.append(f)
            elif self.sizes.get(k) == st.st_size and now - st.st_mtime >= STABLE_S:
                out.append(f)
            self.sizes[k] = st.st_size
        return out

    def snapshot_csv(self, name, tmax):
        """Copy of a data file cut at the frame's own time (cut_rows), so a frame
        rendered late still charts only the history up to it."""
        with open(os.path.join(self.path, name)) as f:
            text = f.read()
        with open(os.path.join(self.stage, name), 'w') as f:
            f.write(cut_rows(text, tmax))

    def start_render(self, f, files):
        t = ckpt_time(f)
        first = files[0]
        shutil.rmtree(self.stage, ignore_errors=True)
        os.makedirs(self.stage)
        shutil.copy(os.path.join(self.path, self.case + '.par'), self.stage)
        for name in [os.path.basename(p) for p in glob.glob(os.path.join(self.path, 'data*.csv'))]:
            self.snapshot_csv(name, t)
        # frames() charts the rise velocity from <stage>/post.csv and fails without it: seed the
        # stage with this run's earlier statistics rows, and merge them with the new row (below)
        # after the post step, so each frame carries the history up to its own time.
        os.makedirs(os.path.join(self.stage, 'post'))
        # Only rows from before this checkpoint (its own row comes from the post step).
        for p in glob.glob(os.path.join(self.path, 'post', 'post_*.csv')):
            with open(p) as fh:
                text = fh.read()
            if cut_rows(text, t - 0.01).count('\n') > 1:
                shutil.copy(p, os.path.join(self.stage, 'post', 'post_r' + os.path.basename(p)[5:]))
        if os.path.exists(os.path.join(self.path, 'post.csv')):   # rows of earlier jobs
            with open(os.path.join(self.path, 'post.csv')) as fh:
                text = cut_rows(fh.read(), t - 0.01)
            with open(os.path.join(self.stage, 'post', 'post_prev.csv'), 'w') as fh:
                fh.write(text)
        os.symlink(first, os.path.join(self.stage, self.case + '0.f00000'))
        idx = 0
        if f != first:
            os.symlink(f, os.path.join(self.stage, self.case + '0.f00001'))
            idx = 1
        env = dict(os.environ, ANIMATE_SPECIES=SPECIES, VTK_SMP_BACKEND_IN_USE='STDThread',
                   VTK_SMP_MAX_THREADS=THREADS, OMP_NUM_THREADS=THREADS, LP_NUM_THREADS=THREADS)
        env.pop('DISPLAY', None)
        base_ld = os.environ.get('LD_LIBRARY_PATH', '')
        q = shlex.quote
        common = '{} {} {} {}'.format(q(FRAME_ONE), q(ANIMATE), q(self.stage), idx)
        post = 'LD_LIBRARY_PATH={}:{} taskset -c {} {} --force-offscreen-rendering {} {} post'.format(
            q(os.path.join(POST_PV, 'lib')), q(base_ld), CORES, q(os.path.join(POST_PV, 'bin', 'pvbatch')),
            common, q(self.label))
        frame = '{} LD_LIBRARY_PATH={}:{} taskset -c {} {} {} --force-offscreen-rendering {} {} frames'.format(
            FRAME_ENV, q(os.path.join(FRAME_PV, 'lib')), q(base_ld), CORES,
            q(os.path.join(FRAME_PV, 'bin', 'pvbatch')), FRAME_ARGS, common, q(self.label))
        merge = 'LD_LIBRARY_PATH={}:{} {} {} merge {}'.format(
            q(os.path.join(POST_PV, 'lib')), q(base_ld), q(os.path.join(POST_PV, 'bin', 'pvpython')),
            q(ANIMATE), q(self.stage))
        cmd = ['bash', '-c', 'ulimit -c 0; {}; {}; {}'.format(post, merge, frame)]
        out = open(os.path.join(self.wdir, 'render.log'), 'a')
        out.write('\n=== {} {} t={:.4f}\n'.format(time.strftime('%m-%d %H:%M:%S'), os.path.basename(f), t))
        out.flush()
        p = subprocess.Popen(cmd, stdout=out, stderr=subprocess.STDOUT, env=env, cwd=self.stage)
        self.proc = (p, self.key(f), f, t, idx, time.time())

    def finish_render(self, force=False):
        p, k, f, t, idx, t0 = self.proc
        rc = p.poll()
        if rc is None:
            if not force and time.time() - t0 < RENDER_TIMEOUT:
                return False
            p.kill()
            p.wait()
            rc = 'timeout'
        n = int(round(10*t))
        png = os.path.join(self.stage, 'frames', 'frame_{:05d}.png'.format(idx))
        row = os.path.join(self.stage, 'post', 'post_{:05d}.csv'.format(idx))
        ok = rc == 0 and os.path.exists(png)
        if ok:
            shutil.move(png, os.path.join(self.path, 'frames', 'frame_{:05d}.png'.format(n)))
        if os.path.exists(row):
            shutil.move(row, os.path.join(self.path, 'post', 'post_{:05d}.csv'.format(n)))
        self.state[k] = 'done' if ok else 'failed'
        self.save()
        if ok:
            self.fail_streak = 0
            if os.path.exists(self.alarm):
                os.remove(self.alarm)
        else:
            self.fail_streak += 1
            if self.fail_streak >= FAIL_ALARM:
                with open(self.alarm, 'w') as fh:
                    fh.write('{} {} renders failed in a row, last {} t={:.4f} ({}); failed checkpoints are '
                             'kept: see .watch/render.log, then render-ckpts.sh\n'.format(
                                 time.strftime('%m-%d %H:%M:%S'), self.fail_streak, os.path.basename(f), t, rc))
        log(self.label, os.path.basename(f), 't={:.4f}'.format(t),
            'rendered in {:.0f} s'.format(time.time() - t0) if ok else 'RENDER FAILED ({})'.format(rc))
        self.proc = None
        return True

    def bytes(self):
        # A file can vanish between the glob and the stat (e.g. the MPI-IO lock test's
        # <case>0.fNNNNN.locktest.N on NFS); it then counts as 0.
        def size(f):
            try:
                return 0 if os.path.islink(f) else os.path.getsize(f)
            except OSError:
                return 0
        return sum(size(f) for f in glob.glob(os.path.join(self.path, '**', self.case + '0.f*'), recursive=True))

    def step(self, can_start, over_limit, final=False, wrap=False):
        """One poll. wrap=True is the job's last call: prune, but never skip (the
        checkpoints still unrendered stay for render-ckpts.sh)."""
        if self.proc and not self.finish_render():
            busy = True
        else:
            busy = False
        parts = self.parts()
        if parts != self.parts_seen:   # a watchdog restart moved a series to part<N>
            self.clean_parts()
            self.parts_seen = parts
        files = self.files()
        if not files:
            return busy
        done = self.complete(files, final)
        pending = [f for f in done if self.key(f) not in self.state]
        if self.proc:
            pending = [f for f in pending if f != self.proc[2]]
        # Too big to render in the job, at any stage: prune it like a skipped one.
        for f in [f for f in pending if os.path.getsize(f) > RENDER_MAX_GB*1e9]:
            pending.remove(f)
            self.state[self.key(f)] = 'skipped'
            log(self.label, os.path.basename(f), 'SKIPPED ({:.0f} GB > WATCH_RENDER_MAX_GB {:g})'.format(
                os.path.getsize(f)/1e9, RENDER_MAX_GB))
        # Guards: skip the oldest unrendered checkpoints (never the first file). Not
        # once the job is over: nothing new is written, and what is left stays for
        # render-ckpts.sh.
        while not (final or wrap) and len(pending) > (1 if over_limit else MAX_BACKLOG):
            f = pending.pop(0) if pending[0] != files[0] else pending.pop(1)
            self.state[self.key(f)] = 'skipped'
            log(self.label, os.path.basename(f), 'SKIPPED (backlog {}{})'.format(
                len(pending) + 1, ', over the size limit' if over_limit else ''))
        self.save()
        if pending and not self.proc and can_start():
            f = files[0] if files[0] in pending else pending[0]
            try:
                self.start_render(f, files)
                busy = True
            except Exception as e:  # e.g. the file vanished
                self.state[self.key(f)] = 'failed'
                log(self.label, os.path.basename(f), 'render not started:', e)
        # Prune: everything whose frame exists, or that a guard skipped, but the
        # first (unless WATCH_KEEP_FIRST=0), the newest complete and the KEEP
        # times. A FAILED render keeps its checkpoint (a renderer broken for every
        # file must not turn this back into an unconditional pruner).
        newest = done[-1] if done else None
        for f in (files[1:] if KEEP_FIRST else files):
            if f == newest or (self.proc and f == self.proc[2]) or self.keep_time(f):
                continue
            st = self.state.get(self.key(f))
            if (st == 'done' and self.framed(f)) or st == 'skipped':
                os.remove(f)
                log(self.label, 'deleted', os.path.basename(f))
        if wrap and pending:
            log(self.label, '{} complete checkpoint(s) left unrendered for render-ckpts.sh: {}'.format(
                len(pending), ' '.join(os.path.basename(f) for f in pending)))
        return busy or bool(pending)

    def wrap_up(self):
        if glob.glob(os.path.join(self.path, 'post', 'post_*.csv')):
            subprocess.run([os.path.join(PV, 'bin', 'pvpython'), ANIMATE, 'merge', self.path],
                           env=dict(os.environ, LD_LIBRARY_PATH=os.path.join(PV, 'lib') + ':' +
                                    os.environ.get('LD_LIBRARY_PATH', '')),
                           stdout=open(os.path.join(self.wdir, 'merge.log'), 'w'), stderr=subprocess.STDOUT)
        frames = sorted(glob.glob(os.path.join(self.path, 'frames', 'frame_*.png')))
        ffmpeg = shutil.which('ffmpeg')
        if frames and ffmpeg:
            fps = frame_rate(os.path.join(self.path, self.case + '.par'))
            r = subprocess.run([ffmpeg, '-y', '-loglevel', 'error', '-framerate', fps, '-pattern_type', 'glob',
                                '-i', os.path.join(self.path, 'frames', 'frame_*.png'), '-c:v', 'libx264',
                                '-pix_fmt', 'yuv420p', '-vf', 'scale=trunc(iw/2)*2:trunc(ih/2)*2',
                                os.path.join(self.path, 'animation.mp4')])
            log(self.label, 'animation.mp4 from {} frames at {} fps'.format(len(frames), fps),
                'ok' if r.returncode == 0 else 'FAILED')
        shutil.rmtree(self.stage, ignore_errors=True)


def main():
    stop = sys.argv[1]
    runs = [Run(p) for p in sys.argv[2:]]
    log('watching', ', '.join(r.path for r in runs), 'keep', KEEP, 'species', SPECIES)

    def can_start():
        return sum(1 for r in runs if r.proc) < MAX_PAR

    deadline = None
    while True:
        total = sum(r.bytes() for r in runs)/1e9
        over = total > LIMIT_GB
        if over:
            log('checkpoints hold {:.1f} GB > {} GB: skipping renders'.format(total, LIMIT_GB))
        quota = home_used_gb() if any(r.path.startswith(HOME_FS + '/') for r in runs) else None
        if quota is not None and quota > HOME_GUARD_GB:
            log('{} quota at {:.1f} GB > {} GB: skipping renders'.format(HOME_FS, quota, HOME_GUARD_GB))
            over = True
        final = os.path.exists(stop)
        if final and deadline is None:
            deadline = time.time() + FINAL_S
            log('stop file seen: rendering what is left for up to', FINAL_S, 's')
        busy = []
        for r in runs:
            try:
                busy.append(r.step(can_start, over, final))
            except Exception as e:  # never let one run's hiccup stop the pruning of all
                log(r.label, 'watcher error (continuing):', repr(e))
                busy.append(True)
        if final and (not any(busy) or time.time() > deadline):
            for r in runs:
                try:
                    if r.proc:
                        r.finish_render(force=True)
                    r.step(lambda: False, False, final, wrap=True)   # prune; leave the rest
                    r.wrap_up()
                except Exception as e:
                    log(r.label, 'wrap-up error:', repr(e))
            log('done')
            return
        time.sleep(POLL)


def cut_csv_file(src, dst, tmax=float('inf')):
    with open(src) as fh:
        text = cut_rows(fh.read(), tmax)
    with open(dst, 'w') as fh:
        fh.write(text)


if __name__ == '__main__':
    if len(sys.argv) >= 4 and sys.argv[1] == '--cut-csv':
        tmax = float(sys.argv[4]) if len(sys.argv) > 4 else float('inf')
        cut_csv_file(sys.argv[2], sys.argv[3], tmax)
    else:
        main()
