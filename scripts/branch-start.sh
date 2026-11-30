#!/bin/bash
# branch-start.sh -- the interpolation start of a branch mesh (Nk90/Nk135/Nk202) from its Nk60
# parent's state at t = 20 (2026-11-30). Works on Aurora and Polaris (needs python3 with numpy).
#
#   branch-start.sh build <parent case dir> <out dir> [t]
#       Finds the parent checkpoint at t (default 20, within 1e-3; root or part<N>/), checks it is
#       complete (size from its header), adds the mesh coordinates from the first file of the same
#       series (bubble-nekRS/scripts/add-coords.py) and writes <out dir>/start.fld, plus
#       <out dir>/data-row.csv (data.csv's header and the parent's row at t) and start.md5.
#   branch-start.sh install <out dir> <branch case dir>...
#       Hard-links (or copies) start.fld into each branch, writes its data.csv from data-row.csv,
#       and checks the branch's par starts from start.fld+int. Refuses a branch that has run.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
ADD=${ADD_COORDS:-$here/add-coords.py}
PY=${PYTHON:-python3}

expected_size() {   # same rule as gpu/common/prepare-restart.sh
    head -c 132 "$1" | awk '
        $1 ~ /^#std/ && $11 == 1 {
            tag = $12; n = 0
            while (length(tag)) {
                c = substr(tag, 1, 1)
                if (c == "X" || c == "U") { n += 3; tag = substr(tag, 2) }
                else if (c == "P" || c == "T") { n += 1; tag = substr(tag, 2) }
                else if (c == "S" && substr(tag, 2, 2) ~ /^[0-9][0-9]$/) { n += substr(tag, 2, 2); tag = substr(tag, 4) }
                else exit
            }
            printf "%.0f\n", 136 + 4 * $6 + $6 * n * ($3 * $4 * $5 * $2 + 2 * $2)
        }'
}
hdr() { head -c 132 "$1" | awk -v k=$2 '{print $k}'; }

case ${1:-} in
build)
    P=$2 OUT=$3 T=${4:-20}
    mkdir -p "$OUT"
    pick=
    for f in "$P"/bubble0.f[0-9][0-9][0-9][0-9][0-9] "$P"/part*/bubble0.f[0-9][0-9][0-9][0-9][0-9]; do
        [ -f "$f" ] || continue
        if awk -v a="$(hdr "$f" 8)" -v b="$T" 'BEGIN {d = a - b; exit !(d < 1e-3 && d > -1e-3)}'; then pick=$f; fi
    done
    [ -n "$pick" ] || { echo "no checkpoint at t = $T in $P"; exit 1; }
    [ "$(stat -L -c %s "$pick")" = "$(expected_size "$pick")" ] || { echo "$pick is incomplete"; exit 1; }
    echo "parent checkpoint: $pick (t = $(hdr "$pick" 8), tag $(hdr "$pick" 12))"
    if [ "$(hdr "$pick" 12 | cut -c1)" = X ]; then
        cp "$pick" "$OUT/start.fld"
    else
        first=$(ls "$(dirname "$pick")"/bubble0.f[0-9][0-9][0-9][0-9][0-9] | sort | head -1)
        [ "$(hdr "$first" 12 | cut -c1)" = X ] || { echo "$first (first of the series) has no coordinates"; exit 1; }
        echo "coordinates from: $first"
        "$PY" "$ADD" "$pick" "$first" "$OUT/start.fld.part"
        mv "$OUT/start.fld.part" "$OUT/start.fld"
    fi
    [ "$(stat -L -c %s "$OUT/start.fld")" = "$(expected_size "$OUT/start.fld")" ] || { echo "start.fld has the wrong size"; exit 1; }
    head -1 "$P/data.csv" > "$OUT/data-row.csv"
    awk -F, -v t="$T" 'NR > 1 && $1 > t - 1e-3 && $1 < t + 1e-3' "$P/data.csv" | head -1 >> "$OUT/data-row.csv"
    [ "$(wc -l < "$OUT/data-row.csv")" = 2 ] || { echo "no data.csv row at t = $T"; exit 1; }
    (cd "$OUT" && md5sum start.fld > start.md5)
    echo "wrote $OUT/start.fld ($(stat -L -c %s "$OUT/start.fld") B, tag $(hdr "$OUT/start.fld" 12), md5 $(cut -c1-32 "$OUT/start.md5")) and data-row.csv"
    ;;
install)
    OUT=$2; shift 2
    (cd "$OUT" && md5sum -c --quiet start.md5) || { echo "start.fld does not match start.md5"; exit 1; }
    for b in "$@"; do
        grep -q '^startFrom *= *start.fld+int' "$b/bubble.par" || { echo "$b: par does not start from start.fld+int"; exit 1; }
        if compgen -G "$b/bubble0.f[0-9]*" > /dev/null || compgen -G "$b/part*" > /dev/null || compgen -G "$b/logfile-*" > /dev/null; then
            echo "$b has run already, left alone"; continue
        fi
        rm -f "$b/start.fld"
        ln "$OUT/start.fld" "$b/start.fld" 2>/dev/null || cp "$OUT/start.fld" "$b/start.fld"
        cp "$OUT/data-row.csv" "$b/data.csv"
        echo "$b: start.fld and data.csv installed"
    done
    ;;
*)
    sed -n 2,12p "$0"; exit 1 ;;
esac
