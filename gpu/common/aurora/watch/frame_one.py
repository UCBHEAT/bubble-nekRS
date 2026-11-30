"""pvbatch frame_one.py <animate.py> <stage dir> <index> <label> [both|post|frames]

Bubble statistics (post) and/or the animation frame (frames) of checkpoint
<index> of a staging directory (ckpt_watch.py: the run's first checkpoint, for
the coordinates, and the one to render), with the run study's animate.py, so
the frames look like the rest of the study's animations. On Aurora the two run
in separate pvbatch processes: ParaView 5.13.2 computes the statistics but
crashes rendering, 6.0.0 renders (OSMesa/EGL backend chosen by the watcher).
"""
import importlib.util
import sys

animate_py, stage, idx, label = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
mode = sys.argv[5] if len(sys.argv) > 5 else 'both'
spec = importlib.util.spec_from_file_location('animate', animate_py)
animate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(animate)
if mode in ('both', 'post'):
    try:
        animate.post(stage, idx, idx + 1)
    except Exception as e:  # statistics are a bonus when rendering too
        print('post failed:', e, flush=True)
        if mode == 'post':
            raise
if mode in ('both', 'frames'):
    animate.frames(stage, idx, idx + 1, label)
