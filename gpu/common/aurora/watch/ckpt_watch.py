#!/usr/bin/env python3
"""In-job checkpoint watcher for runs whose checkpoints live in a small quota
(Aurora /home): render every completed checkpoint into an animation frame and a
bubble-statistics row with animate.py (pvbatch), then delete the previous one,
so each run keeps only

  * its first checkpoint (<case>0.f00000: the mesh coordinates the frames need),
  * its newest complete checkpoint (the restart point),
  * checkpoints at the WATCH_KEEP times (e.g. t = 20, the branch point).

A checkpoint is deleted only once it has been rendered (or skipped) and a newer
complete one exists. Guards keep the disk bounded if rendering falls behind:
more than WATCH_MAX_BACKLOG unrendered complete checkpoints in a run, or the
watched runs holding more than WATCH_LIMIT_GB, and the oldest unrendered ones
are skipped (their frames are lost, the run is not).

  ckpt_watch.py <stop file> <run dir> [<run dir> ...]

Runs until <stop file> exists (the job script creates it when the cases end),
then renders what is left (up to WATCH_FINAL_S), prunes, merges post.csv and
encodes <run>/animation.mp4. Frames: <run>/frames/frame_<round(10 t)>.png;
statistics: <run>/post/post_<same>.csv (animate.py merge joins them).
"""
import csv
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
TRIM_FIRST_GB = float(os.environ.get('WATCH_TRIM_FIRST_GB', '6'))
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
ADD_COORDS = os.environ.get('ADD_COORDS_PY') or os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.environ.get('ANIMATE_PY', '')))), 'scripts', 'add-coords.py')
PYBIN = os.environ.get('WATCH_PYTHON', '/lus/flare/projects/nek-vf/benl/answinter26/tools/venv/bin/python')
PV = POST_PV
ANIMATE = os.environ['ANIMATE_PY']
FRAME_ONE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'frame_one.py')
CORES = os.environ.get('WATCH_CORES', '48-51,100-103,152-155,204-207')
THREADS = os.environ.get('WATCH_THREADS', '4')
MAX_PAR = int(os.environ.get('WATCH_MAX_PARALLEL', '3'))
RENDER_TIMEOUT = int(os.environ.get('WATCH_RENDER_TIMEOUT', '2400'))
FINAL_S = int(os.environ.get('WATCH_FINAL_S', '900'))
FPS = os.environ.get('WATCH_FPS', '20')


def log(*a):
    print(time.strftime('%m-%d %H:%M:%S'), *a, flush=True)


def ckpt_time(path):
    with open(path, 'rb') as f:
        return float(f.read(132).split()[7])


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
        self.clean_parts()

    def save(self):
        tmp = self.state_file + '.tmp'
        json.dump(self.state, open(tmp, 'w'))
        os.replace(tmp, self.state_file)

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

    def complete(self, files):
        """The complete checkpoints: a newer one exists, or the size has held
        still across polls for STABLE_S."""
        out = []
        now = time.time()
        for i, f in enumerate(files):
            try:
                st = os.stat(f)
            except OSError:
                continue
            k = self.key(f)
            if i < len(files) - 1:
                out.append(f)
            elif self.sizes.get(k) == st.st_size and now - st.st_mtime >= STABLE_S:
                out.append(f)
            self.sizes[k] = st.st_size
        return out

    def snapshot_csv(self, name):
        """Copy of a data file without a partly written last line."""
        src = os.path.join(self.path, name)
        with open(src) as f:
            text = f.read()
        if not text.endswith('\n'):
            text = text[:text.rfind('\n') + 1]
        with open(os.path.join(self.stage, name), 'w') as f:
            f.write(text)

    def start_render(self, f, files):
        t = ckpt_time(f)
        first = files[0]
        shutil.rmtree(self.stage, ignore_errors=True)
        os.makedirs(self.stage)
        shutil.copy(os.path.join(self.path, self.case + '.par'), self.stage)
        for name in [os.path.basename(p) for p in glob.glob(os.path.join(self.path, 'data*.csv'))]:
            self.snapshot_csv(name)
        # frames() charts the rise velocity from <stage>/post.csv and fails without it: seed the
        # stage with this run's earlier statistics rows, and merge them with the new row (below)
        # after the post step, so each frame carries the history up to its own time.
        os.makedirs(os.path.join(self.stage, 'post'))
        for p in glob.glob(os.path.join(self.path, 'post', 'post_*.csv')):
            shutil.copy(p, os.path.join(self.stage, 'post', 'post_r' + os.path.basename(p)[5:]))
        if os.path.exists(os.path.join(self.path, 'post.csv')):   # rows of earlier jobs
            shutil.copy(os.path.join(self.path, 'post.csv'), os.path.join(self.stage, 'post', 'post_prev.csv'))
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
        log(self.label, os.path.basename(f), 't={:.4f}'.format(t),
            'rendered in {:.0f} s'.format(time.time() - t0) if ok else 'RENDER FAILED ({})'.format(rc))
        self.proc = None
        return True

    def bytes(self):
        return sum(os.path.getsize(f) for f in glob.glob(os.path.join(self.path, '**', self.case + '0.f*'),
                                                         recursive=True) if not os.path.islink(f))

    def trim_first(self):
        """Not implemented: add-coords.py only ADDS coordinates (it asserts the
        source has none), so it cannot produce a coordinates-only first
        checkpoint, and a run's f00000 costs ~13.5 GB for Eo = 20 Nk60. Left off:
        the watcher stays within WATCH_LIMIT_GB without it."""
        return

    def step(self, can_start, over_limit, final=False):
        if self.proc and not self.finish_render():
            busy = True
        else:
            busy = False
        files = self.files()
        if not files:
            return busy
        done = self.complete(files) if not final else [f for f in files if os.path.exists(f)]
        pending = [f for f in done if self.key(f) not in self.state]
        if self.proc:
            pending = [f for f in pending if f != self.proc[2]]
        # Guards: skip the oldest unrendered checkpoints (never the first file).
        while len(pending) > (1 if over_limit else MAX_BACKLOG):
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
        # Prune: everything rendered/skipped but the first, the newest complete
        # and the KEEP times.
        newest = done[-1] if done else None
        for f in files[1:]:
            if f == newest or (self.proc and f == self.proc[2]):
                continue
            if self.state.get(self.key(f)) in ('done', 'failed', 'skipped') and not self.keep_time(f):
                os.remove(f)
                log(self.label, 'deleted', os.path.basename(f))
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
            r = subprocess.run([ffmpeg, '-y', '-loglevel', 'error', '-framerate', FPS, '-pattern_type', 'glob',
                                '-i', os.path.join(self.path, 'frames', 'frame_*.png'), '-c:v', 'libx264',
                                '-pix_fmt', 'yuv420p', '-vf', 'scale=trunc(iw/2)*2:trunc(ih/2)*2',
                                os.path.join(self.path, 'animation.mp4')])
            log(self.label, 'animation.mp4 from {} frames'.format(len(frames)), 'ok' if r.returncode == 0 else 'FAILED')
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
                    r.step(lambda: False, True, final)   # mark the rest skipped and prune
                    r.wrap_up()
                except Exception as e:
                    log(r.label, 'wrap-up error:', repr(e))
            log('done')
            return
        time.sleep(POLL)


if __name__ == '__main__':
    main()
