#!/usr/bin/env python3
"""clean_csv.py <in.csv> <out.csv> [tmax]: a data*.csv (or post.csv) as the frame charts need it --
one row per time (the LAST written, i.e. the segment that continued after a restart), sorted by
time, without a partly written last line, and, given tmax, without rows after tmax (a frame
rendered after the run must chart only the history up to its own time, as the in-job frames do).
The archived/live CSV itself is never modified."""
import sys
src, dst = sys.argv[1], sys.argv[2]
tmax = float(sys.argv[3]) if len(sys.argv) > 3 else float('inf')
text = open(src).read()
if not text.endswith('\n'):
    text = text[:text.rfind('\n') + 1]
lines = text.splitlines()
rows = {}
for line in lines[1:]:
    try:
        t = float(line.split(',')[0])
    except ValueError:
        continue
    if t <= tmax + 1e-3:   # rows can lag the checkpoint header time by a step (e.g. 5.00005 vs 5.0)
        rows[round(t, 4)] = line
with open(dst, 'w') as fh:
    fh.write(lines[0] + '\n')
    for t in sorted(rows):
        fh.write(rows[t] + '\n')
