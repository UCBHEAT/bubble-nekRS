#!/bin/bash
# local-render.sh <archive case dir> [max] : render frames/frame_<round(10t)>.png on this laptop for
# every checkpoint in <archive case dir>/checkpoints that has no frame yet (D:\eo-study-results).
# Same chain as the in-job watcher and render-ckpts.sh: a two-file stage (the series'
# coordinates file + the checkpoint), post -> merge -> frame with watch/animate.py, renderer t checked
# against the header. The archive's checkpoints/ is flat, so each checkpoint is paired with a
# coordinates (X...) file that has the SAME element-id map (byte-identical id block); one without
# any such file is reported and skipped.
# Every pvbatch runs under systemd-run MemoryMax (an OOM kill anywhere stops all of WSL).
# ParaView 5.13.2 in ~/.local is GLX-only: DISPLAY=:0 (WSLg).
set -u
C=$(readlink -f "$1"); MAX=${2:-100000}
HERE=$(dirname "$(readlink -f "$0")")
W=${WATCH_DIR:-$HERE/watch}
[ -d "$W" ] || W=$HERE
ANIM=${ANIMATE_PY:-$W/animate.py} ONE=$W/frame_one.py CUT=$W/ckpt_watch.py
PV=$HOME/.local/paraview-5.13.2/bin
MEM=${MEM:-8G}
cl=$(basename "$(dirname "$C")"); case=$(basename "$C")          # arco, Bo1-Nk27
study=${case%-Nk*}-$cl; mesh=Nk${case##*-Nk}                        # Bo1-arco, Nk27
SR=${STAGE_ROOT:-$HOME/.cache/eo-render}
S=$SR/$study/.rend-$mesh
L=$C/render-local.log
export DISPLAY=${DISPLAY:-:0}
mkdir -p "$C/frames" "$C/post"
capped() { systemd-run --user --scope -q -p MemoryMax=$MEM -p MemorySwapMax=0 "$@"; }
hdr() { head -c 132 "$1" | tr -d '\0' | awk -v k=$2 '{print $k}'; }
idmap() {   # md5 of a checkpoint's element-id block (follows the 132-byte header + 4-byte marker)
    local nel=$(hdr "$1" 6)
    tail -c +137 "$1" | head -c $((4 * nel)) | md5sum | cut -c1-16
}
declare -A coordof   # element-id map -> a coordinates (X...) file with that element order
mapfile -t files < <(for f in "$C"/checkpoints/bubble0.f[0-9]*; do
    [ -f "$f" ] || continue
    echo "$(hdr "$f" 8) $(hdr "$f" 12) $(idmap "$f") $f"
done | sort -g)
for line in "${files[@]}"; do
    read -r t fl id f <<< "$line"
    case $fl in X*) coordof[$id]=$f;; esac
done
n=0
for line in "${files[@]}"; do
    read -r t fl id f <<< "$line"
    # Any coordinates file with the same element order serves (each job writes its own order, so
    # the match is exact rather than inferred from file numbers).
    coord=${coordof[$id]:-}
    k=$(awk -v t="$t" 'BEGIN{printf "%05d", int(10*t + 0.5)}')
    [ -f "$C/frames/frame_$k.png" ] && continue
    if [ -z "$coord" ]; then echo "$(basename "$f") t=$t: no coordinates file with its element order, skipped"; continue; fi
    [ $n -lt $MAX ] || break
    n=$((n + 1))
    rm -rf "$S"; mkdir -p "$S/post"
    cp "$C/bubble.par" "$S/"
    # Charts carry the history up to this frame's time only (as in-job frames do): data rows up
    # to t, statistics rows of EARLIER frames (the post step adds this frame's own row).
    for c in "$C"/data*.csv; do
        [ -f "$c" ] || continue
        case $c in *-smoke.csv) continue;; esac
        python3 "$CUT" --cut-csv "$c" "$S/$(basename "$c")" "$t"
    done
    for p in "$C"/post/post_*.csv; do
        [ -f "$p" ] || continue
        awk -F, -v t="$t" 'NR == 2 {exit !($1 < t - 0.001)}' "$p" && cp "$p" "$S/post/post_r$(basename "$p" | cut -c6-)"
    done
    [ -f "$C/post.csv" ] && python3 "$CUT" --cut-csv "$C/post.csv" "$S/post/post_prev.csv" "$(awk -v t="$t" 'BEGIN{print t - 0.01}')"
    ln -s "$coord" "$S/bubble0.f00000"
    idx=0
    if [ "$f" != "$coord" ]; then
        ln -s "$f" "$S/bubble0.f00001"
        # the renderer indexes the TIME-sorted series: an earlier checkpoint comes before its coordinates file
        idx=$(awk -v a="$t" -v b="$(hdr "$coord" 8)" 'BEGIN{print (a < b) ? 0 : 1}')
    fi
    {
        echo "=== $(date '+%m-%d %H:%M:%S') $f t=$t -> frame_$k.png"
        (cd "$S" && capped /usr/bin/time -v timeout 1800 $PV/pvbatch "$ONE" "$ANIM" "$S" $idx x post)
        (cd "$S" && capped timeout 600 $PV/pvpython "$ANIM" merge "$S")
        (cd "$S" && capped /usr/bin/time -v timeout 1800 $PV/pvbatch "$ONE" "$ANIM" "$S" $idx x frames)
    } >> "$L" 2>&1
    got=$(grep -a "^frame $(basename "$S") $idx " "$L" | tail -1 | sed 's/.*t=//')
    png=$S/frames/frame_$(printf %05d $idx).png
    if [ -f "$png" ] && awk -v a="$got" -v b="$t" 'BEGIN{exit !(a != "" && a-b < 0.01 && b-a < 0.01)}'; then
        cp "$png" "$C/frames/frame_$k.png"
        [ -f "$S/post/post_$(printf %05d $idx).csv" ] && cp "$S/post/post_$(printf %05d $idx).csv" "$C/post/post_$k.csv"
        echo "$(basename "$f") t=$t -> frame_$k.png ok (peak RSS $(grep -a 'Maximum resident' "$L" | tail -2 | awk '{printf "%.1f ", $NF/1e6}')GB)"
    else
        echo "$(basename "$f") t=$t -> FAILED (renderer t='$got'; see $L)"
    fi
done
rm -rf "$S"
echo "frames in $C: $(ls "$C"/frames/frame_*.png 2>/dev/null | wc -l)"
