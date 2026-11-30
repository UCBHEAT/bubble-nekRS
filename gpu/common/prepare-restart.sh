#!/usr/bin/env bash
# Prepare run directories to continue from their last checkpoint after a job
# ended before endTime, e.g. ./prepare-restart.sh 1x 1.5x
# The case name is that of the run directory's .par file.
#
# nekRS restarts checkpoint numbering at 0, so the finished part's field
# files and logs move to part<N>/ first. data.csv (and data-*.csv, e.g. the
# further species of gpu/pid-mesh-sensitivity) keeps accumulating in place;
# rows written after the restart checkpoint are dropped so the restarted run
# doesn't duplicate them.
set -euo pipefail

for dir in "$@"; do
    (
    cd "$dir"
    pars=(*.par)
    if [ ${#pars[@]} -ne 1 ] || [ ! -f "${pars[0]}" ]; then
        echo "$dir: must hold exactly one .par file"
        exit 1
    fi
    casename=${pars[0]%.par}
    files=($(ls ${casename}0.f[0-9]* 2>/dev/null || true))
    if [ ${#files[@]} -eq 0 ]; then
        # A case already restarted before keeps its checkpoints in part<N>/ (that is where this
        # script moved them last time), so the case root can legitimately hold none. Without this
        # branch the script exits 1, and under `set -e` in submit-bundle that aborts the whole job
        # -- which is what Bo20 Nk60 (only checkpoint: part1/bubble0.f00026) would have done to
        # Aurora job 9123291 on 2026-11-24.
        #
        # The newest part<N>/ is the live series. Move its files back to the case root (rename to
        # the next free part), or simply adopt the newest part's last checkpoint as restart.fld
        # without moving anything, which is what nekRS needs.
        lastpart=$(ls -d part[0-9]* 2>/dev/null | sort -V | tail -1 || true)
        if [ -n "$lastpart" ] && compgen -G "$lastpart/${casename}0.f[0-9]*" > /dev/null; then
            files=($(ls "$lastpart"/${casename}0.f[0-9]* 2>/dev/null | sort))
            last=${files[-1]}
            if [ ${#files[@]} -gt 2 ] && \
               [ $(stat -c %s "$last") -ne $(stat -c %s "${files[-2]}") ]; then
                echo "$dir: $last is incomplete, moving it to $last.incomplete"
                mv "$last" "$last.incomplete"
                last=${files[-2]}
            fi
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
        echo "$dir: no checkpoints to restart from"
        exit 1
    fi

    # A job killed while writing leaves a short last file; don't restart from it.
    last=${files[-1]}
    if [ ${#files[@]} -gt 2 ] && \
       [ $(stat -c %s "$last") -ne $(stat -c %s "${files[-2]}") ]; then
        echo "$dir: $last is incomplete, moving it to $last.incomplete"
        mv "$last" "$last.incomplete"
        last=${files[-2]}
    fi
    t_restart=$(head -c 132 "$last" | awk '{print $8}')

    part=1
    while [ -e part$part ]; do part=$((part + 1)); done
    mkdir part$part
    mv ${casename}0.f[0-9]* part$part/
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
