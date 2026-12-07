#!/bin/bash
# render-ckpts.sh <case dir> [max]: render frames/frame_<round(10t)>.png for every checkpoint of a
# case that has none yet, on a login node (pvbatch works there; no queue slot). Same chain as the
# in-job watcher (watch/ckpt_watch.py): for each checkpoint a two-file stage <study>/.rend-<mesh>/
# holding the coordinates file OF THE SAME SERIES (the case root, or one part<N>/, i.e. one job:
# element order differs between jobs) and the checkpoint, then
#   post (ParaView 5.13.2) -> merge with the case's earlier rows -> frame (6.0.0, OSMesa).
# The renderer's reported t is checked against the checkpoint header before the frame is kept.
# A checkpoint whose series has no coordinates file left is reported and skipped.
# Runs from nekrs/common/ (next to watch/) or deployed at $A/tools/ with watch/ beside it.
# Elsewhere (arco) the paths come from the environment: WATCH_DIR (or RENDER_TOOLS), PPV and FPV
# (ParaView for post and frames) and FRAME_ARGS.
set -u
D=$(readlink -f "$1"); MAX=${2:-100000}
HERE=$(dirname "$(readlink -f "$0")")
if [ -n "${WATCH_DIR:-}" ]; then
    W=$WATCH_DIR
elif [ -n "${RENDER_TOOLS:-}" ]; then
    W=$RENDER_TOOLS/../watch
    [ -d "$W" ] || W=$RENDER_TOOLS/watch
elif [ -d "$HERE/watch" ]; then
    W=$HERE/watch
elif [ -d "$HERE/../watch" ]; then
    W=$HERE/../watch
else
    W=/lus/flare/projects/nek-vf/benl/answinter26/watch
fi
ANIM=${ANIMATE_PY:-$W/animate.py} ONE=$W/frame_one.py CUT=$W/ckpt_watch.py
PPV=${PPV:-/soft/visualization/paraview/v5.13.2} FPV=${FPV:-/soft/visualization/paraview/v6.0.0}
FRAME_ARGS=${FRAME_ARGS---opengl-window-backend OSMesa}
# The frame label, as the in-job watcher makes it: "Eo = <from Bo<Eo>-...>, <mesh folder>".
eo=$(basename "$(dirname "$D")" | sed -n 's/^Bo\([0-9.]*\).*/\1/p')
LABEL=${LABEL:-Eo = ${eo:-?}, $(basename "$D")}
S=$(dirname "$D")/.rend-$(basename "$D")
L=$D/.watch/render-ckpts.log
mkdir -p "$D/frames" "$D/post" "$D/.watch"
ulimit -c 0
export LIBGL_ALWAYS_SOFTWARE=1 VTK_SMP_BACKEND_IN_USE=STDThread VTK_SMP_MAX_THREADS=8 OMP_NUM_THREADS=8
hdr() { head -c 132 "$1" | awk -v k=$2 '{print $k}'; }
n=0
for dir in "$D" "$D"/part*; do
    [ -d "$dir" ] || continue
    files=$(ls "$dir"/bubble0.f[0-9]* 2>/dev/null | while read -r f; do [ -L "$f" ] || echo "$f"; done)
    [ -n "$files" ] || continue
    coord=""
    for f in $files; do case $(hdr "$f" 12) in X*) coord=$f; break;; esac; done
    for f in $files; do
        t=$(hdr "$f" 8)
        k=$(awk -v t="$t" 'BEGIN{printf "%05d", int(10*t + 0.5)}')
        [ -f "$D/frames/frame_$k.png" ] && continue
        if [ -z "$coord" ]; then echo "$f (t=$t): no coordinates file in $dir, skipped"; continue; fi
        [ $n -lt $MAX ] || break 2
        n=$((n + 1))
        rm -rf "$S"; mkdir -p "$S/post"
        cp "$D/bubble.par" "$S/"
        # Charts carry the history up to this frame's time only (as in-job frames do): data rows
        # up to t, statistics rows of EARLIER frames (the post step adds this frame's own row).
        for c in "$D"/data*.csv; do
            [ -f "$c" ] || continue
            case $c in *-smoke.csv) continue;; esac
            python3 "$CUT" --cut-csv "$c" "$S/$(basename "$c")" "$t"
        done
        for p in "$D"/post/post_*.csv; do
            [ -f "$p" ] || continue
            awk -F, -v t="$t" 'NR == 2 {exit !($1 < t - 0.001)}' "$p" && cp "$p" "$S/post/post_r$(basename "$p" | cut -c6-)"
        done
        [ -f "$D/post.csv" ] && python3 "$CUT" --cut-csv "$D/post.csv" "$S/post/post_prev.csv" "$(awk -v t="$t" 'BEGIN{print t - 0.01}')"
        ln -s "$coord" "$S/bubble0.f00000"
        idx=0
        if [ "$f" != "$coord" ]; then
            ln -s "$f" "$S/bubble0.f00001"
            idx=$(awk -v a="$t" -v b="$(hdr "$coord" 8)" 'BEGIN{print (a < b) ? 0 : 1}')
        fi
        {
            echo "=== $(date '+%m-%d %H:%M:%S') $f t=$t -> frame_$k.png"
            (cd "$S" && LD_LIBRARY_PATH=$PPV/lib:${LD_LIBRARY_PATH:-} timeout 1800 $PPV/bin/pvbatch --force-offscreen-rendering "$ONE" "$ANIM" "$S" $idx "$LABEL" post)
            (cd "$S" && LD_LIBRARY_PATH=$PPV/lib:${LD_LIBRARY_PATH:-} timeout 600 $PPV/bin/pvpython "$ANIM" merge "$S")
            (cd "$S" && LD_LIBRARY_PATH=$FPV/lib:${LD_LIBRARY_PATH:-} timeout 1800 $FPV/bin/pvbatch $FRAME_ARGS --force-offscreen-rendering "$ONE" "$ANIM" "$S" $idx "$LABEL" frames)
        } >> "$L" 2>&1
        got=$(grep -a "^frame $(basename "$S") $idx " "$L" | tail -1 | sed 's/.*t=//')
        png=$S/frames/frame_$(printf %05d $idx).png
        if [ -f "$png" ] && awk -v a="$got" -v b="$t" 'BEGIN{exit !(a != "" && a-b < 0.01 && b-a < 0.01)}'; then
            mv "$png" "$D/frames/frame_$k.png"
            [ -f "$S/post/post_$(printf %05d $idx).csv" ] && mv "$S/post/post_$(printf %05d $idx).csv" "$D/post/post_$k.csv"
            echo "$f t=$t -> frame_$k.png ok"
        else
            echo "$f t=$t -> FAILED (renderer t='$got'; see $L)"
        fi
    done
done
rm -rf "$S"
echo "frames in $D: $(ls "$D"/frames/frame_*.png 2>/dev/null | wc -l)"
