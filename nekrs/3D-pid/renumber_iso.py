#!/usr/bin/env python3
"""Renumber a run's isoSurface dumps by time, as bubble.udf now numbers them.

Until 2026-12 bubble.udf numbered its dumps 0, 1, 2, ... from each run's start, so a
restarted run wrote over the earlier runs' dumps from iso*_fld_00_00000.vtu on. It now
numbers a dump round(t/isoInterval). This renames a run's older dumps the same way
(isoSlice_fld_00_00000.vtu at t = 20, isoInterval 0.05 -> isoSlice_fld_00_00400.vtu) so
a restart continues the series. Each slice/bubble pair moves together; a dump off the
isoInterval grid (the last step of a run stopped mid-interval) moves to <run>/iso-offgrid/.

  renumber_iso.py <run dir> [--interval 0.05] [--dry-run]

The interval defaults to the run's [CASEDATA] isoInterval (0.05 if unset).
"""
import argparse
import glob
import os
import re
import sys

STEMS = ("isoSlice", "isoBubble")


def vtu_time(path):
    with open(path, "rb") as f:
        head = f.read(4096).decode("latin-1")
    m = re.search(r'Name="TimeValue"[^>]*>\s*([0-9eE.+\-]+)', head)
    if not m:
        raise RuntimeError("{}: no TimeValue".format(path))
    return float(m.group(1))


def par_interval(run):
    pars = glob.glob(os.path.join(run, "*.par"))
    if len(pars) == 1:
        for line in open(pars[0]):
            m = re.match(r"\s*isoInterval\s*=\s*([0-9eE.+\-]+)", line, re.I)
            if m:
                return float(m.group(1))
    return 0.05


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("run")
    ap.add_argument("--interval", type=float)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    dt = a.interval or par_interval(a.run)

    tags = sorted(os.path.basename(p)[len("isoSlice_fld_00_"):-len(".vtu")]
                  for p in glob.glob(os.path.join(a.run, "isoSlice_fld_00_[0-9][0-9][0-9][0-9][0-9].vtu")))
    moves, offgrid, targets = [], [], {}
    for tag in tags:
        src = {s: os.path.join(a.run, "{}_fld_00_{}.vtu".format(s, tag)) for s in STEMS}
        if not os.path.exists(src["isoBubble"]):
            sys.exit("{}: no isoBubble file for dump {}".format(a.run, tag))
        t = vtu_time(src["isoSlice"])
        if abs(vtu_time(src["isoBubble"]) - t) > 1e-9:
            sys.exit("{}: slice and bubble times differ for dump {}".format(a.run, tag))
        k = int(round(t / dt))
        if abs(t / dt - k) >= 0.02:
            offgrid.append((tag, t, src))
            continue
        if k in targets:
            sys.exit("{}: dumps {} and {} both number {:05d} (t = {})".format(a.run, targets[k], tag, k, t))
        targets[k] = tag
        if int(tag) != k:
            moves.append((tag, k, t, src))

    # Every target must be free, or be the source of another move (renamed first, see below).
    sources = {int(tag) for tag, _, _, _ in moves}
    for tag, k, t, _ in moves:
        if k not in sources and any(os.path.exists(os.path.join(a.run, "{}_fld_00_{:05d}.vtu".format(s, k)))
                                    for s in STEMS):
            sys.exit("{}: dump {} (t = {}) would replace an existing {:05d}".format(a.run, tag, t, k))

    print("{}: {} dumps, {} to renumber, {} off the {} grid".format(a.run, len(tags), len(moves), len(offgrid), dt))
    for tag, k, t, _ in moves[:3] + moves[-3:] if len(moves) > 6 else moves:
        print("  {} -> {:05d}  t = {}".format(tag, k, t))
    for tag, t, _ in offgrid:
        print("  {} off the grid (t = {}) -> iso-offgrid/".format(tag, t))
    if a.dry_run:
        return

    # Two passes through temporary names, so renumbering never overwrites a dump still to move.
    for tag, k, _, src in moves:
        for s in STEMS:
            os.rename(src[s], src[s] + ".renumber")
    for tag, k, _, src in moves:
        for s in STEMS:
            os.rename(src[s] + ".renumber", os.path.join(a.run, "{}_fld_00_{:05d}.vtu".format(s, k)))
    if offgrid:
        os.makedirs(os.path.join(a.run, "iso-offgrid"), exist_ok=True)
        for tag, t, src in offgrid:
            for s in STEMS:
                os.rename(src[s], os.path.join(a.run, "iso-offgrid", os.path.basename(src[s])))


if __name__ == "__main__":
    main()
