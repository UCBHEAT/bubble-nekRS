#!/usr/bin/env bash
# Prepare run directories to continue from their last checkpoint after a job
# ended before endTime, e.g. ./prepare-restart.sh 1x 1.5x
# The case name is that of the run directory's .par file.
#
# nekRS restarts checkpoint numbering at 0, so the finished part's field
# files and logs move to part<N>/ first. data.csv (and data-*.csv, e.g. the
# further species of nekrs/3D-pid) keeps accumulating in place;
# rows written after the restart checkpoint are dropped so the restarted run
# doesn't duplicate them.
#
# The restart file is the newest COMPLETE checkpoint: one whose size is the one
# its header implies. A job killed or hung while writing leaves a short last
# file; it is moved aside as <file>.incomplete and the one before it is used.
set -euo pipefail

# expected_size <file>: the size a complete single-file nekRS field file has, from
# its 132-byte header (header and endian tag, the element ids, then for every field
# component the values and a per-element min/max), or nothing when the header cannot
# say. The same rule as nekrs/common/watch/ckpt_watch.py's expected_size().
expected_size() {
    { head -c 132 "$1" 2>/dev/null | awk '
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
        }'; } || true
}

# pick_last <file>...: set $last to the newest complete file of a series (in order),
# moving every newer incomplete one aside. Without header information, the old
# rule: the newest file is short if it differs in size from the one before it.
pick_last() {
    local arr=("$@") n=$# i f sz exp
    last=
    for ((i = n - 1; i >= 0; i--)); do
        f=${arr[i]}
        sz=$(stat -c %s "$f")
        exp=$(expected_size "$f")
        if [ -n "$exp" ]; then
            if [ "$sz" = "$exp" ]; then last=$f; return 0; fi
        elif [ $i -lt $((n - 1)) ] || [ $n -le 2 ] || [ "$sz" = "$(stat -c %s "${arr[i - 1]}")" ]; then
            last=$f; return 0
        fi
        echo "$dir: $f is incomplete ($sz bytes${exp:+, its header implies $exp}), moving it to $f.incomplete"
        mv "$f" "$f.incomplete"
    done
    return 1
}

for dir in "$@"; do
    (
    cd "$dir"
    pars=(*.par)
    if [ ${#pars[@]} -ne 1 ] || [ ! -f "${pars[0]}" ]; then
        echo "$dir: must hold exactly one .par file"
        exit 1
    fi
    casename=${pars[0]%.par}
    # Exactly five digits: <file>.incomplete is not a checkpoint.
    files=($(ls ${casename}0.f[0-9][0-9][0-9][0-9][0-9] 2>/dev/null || true))
    last=
    if [ ${#files[@]} -gt 0 ]; then
        pick_last "${files[@]}" || true
    fi
    if [ -z "$last" ]; then
        # A case already restarted before keeps its checkpoints in part<N>/ (that is where this
        # script moved them last time), so the case root can legitimately hold none (or only a
        # short file from a job that died writing). Without this branch the script exits 1, and
        # under `set -e` in submit-bundle that aborts the whole job -- which is what Bo20 Nk60
        # (only checkpoint: part1/bubble0.f00026) would have done to Aurora job 9123291 on
        # 2026-11-24.
        #
        # The newest part<N>/ is the live series: adopt its last complete checkpoint as
        # restart.fld without moving anything, which is what nekRS needs.
        lastpart=$(ls -d part[0-9]* 2>/dev/null | sort -V | tail -1 || true)
        if [ -n "$lastpart" ] && compgen -G "$lastpart/${casename}0.f[0-9][0-9][0-9][0-9][0-9]" > /dev/null; then
            files=($(ls "$lastpart"/${casename}0.f[0-9][0-9][0-9][0-9][0-9] 2>/dev/null | sort))
            pick_last "${files[@]}" || { echo "$dir: no complete checkpoint in $lastpart"; exit 1; }
            t_restart=$(head -c 132 "$last" | awk '{print $8}')
            ln -sfn "$last" restart.fld
            sed -i 's/^#\?startFrom *=.*/startFrom = restart.fld/' $casename.par
            for f in data.csv data-*.csv; do
                [ -e "$f" ] || continue
                # Same rule as below: keep the restart time's own row, which the restarted run
                # does not write again. Its time can sit a hair above the checkpoint's header
                # time (Bo20 Nk60: row 4.500025, header 0.4500024999993E+01), so "< t" dropped it.
                awk -F, -v t="$t_restart" 'NR == 1 || $1 <= t + 6e-5' "$f" > "$f.tmp" && mv "$f.tmp" "$f"
            done
            echo "$dir: restarting from $last (t = $t_restart) already in $lastpart"
            exit 0
        fi
        # A branch that starts by interpolating a parent's state (startFrom = start.fld+int...)
        # and hung before writing its first checkpoint has nothing of its own to restart from,
        # but start.fld is still a valid start: keep the par line, drop the rows the dead run
        # appended to data*.csv, and let the caller retry. Without this, run_case's retry loop
        # ended both Eo 4 Nk135 and Nk202 for good after one hang (Aurora 9153336, 2026-12-06).
        if grep -q '^startFrom *= *start\.fld+int' $casename.par && [ -s start.fld ]; then
            t_restart=$(head -c 132 start.fld | awk '{print $8}')
            for f in data.csv data-*.csv; do
                [ -e "$f" ] || continue
                awk -F, -v t="$t_restart" 'NR == 1 || $1 <= t + 6e-5' "$f" > "$f.tmp" && mv "$f.tmp" "$f"
            done
            echo "$dir: no checkpoints yet, restarting from start.fld (t = $t_restart) again"
            exit 0
        fi
        echo "$dir: no checkpoints to restart from"
        exit 1
    fi
    t_restart=$(head -c 132 "$last" | awk '{print $8}')

    part=1
    while [ -e part$part ]; do part=$((part + 1)); done
    mkdir part$part
    mv ${casename}0.f[0-9]* part$part/      # the .incomplete files go with their series
    mv logfile-* nodes-* nekRS_*.e* part$part/ 2>/dev/null || true
    if [ -e $casename.nek5000 ]; then mv $casename.nek5000 part$part/; fi

    ln -sfn part$part/$last restart.fld
    sed -i 's/^#\?startFrom *=.*/startFrom = restart.fld/' $casename.par

    for f in data.csv data-*.csv; do
        [ -e "$f" ] || continue
        # Times are rounded to 4 decimals.
        awk -F, -v t="$t_restart" 'NR == 1 || $1 <= t + 6e-5' "$f" > "$f.tmp"
        mv "$f.tmp" "$f"
    done
    echo "$dir: restarting from part$part/$last (t = $t_restart)"
    )
done
