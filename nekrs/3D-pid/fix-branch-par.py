#!/usr/bin/env python3
"""Rebuild each Eo 4 / Eo 20 branch case's bubble.par from its Nk60 parent's (2026-11-30).

The branch folders staged on 11-24 had drifted from their parents: no pressureExtOrder = 1
(every Eo 4 and Eo 20 mesh runs with it; the Eo 4 pilot blew up with order 2) and no traceVelocity,
startFrom commented out, clsFromTls unset, and the Eo 4 ones a udf variant. A branch must differ from
its parent only where the mesh requires it, like the working Eo 0.25/1 Nk90 ports:
  * startFrom = start.fld+int+u+p+s   (the parent's t = 20 state with coordinates, interpolated)
  * clsFromTls = 20                    (rebuild psi from the TLS at this mesh's interface width)
  * dt and the interfaceWidthValue line (and its comment) keep the branch's own values (a parent
    with interfaceWidthMesh = min has no such line: its width follows the mesh).
Everything else, and bubble.udf, is copied from the parent. The old files are kept as *.pre-fix.
  fix-branch-par.py <study dir> <branch>...      e.g. fix-branch-par.py Bo4-aurora Nk90 Nk135 Nk202
"""
import os
import re
import shutil
import sys

study, branches = sys.argv[1], sys.argv[2:]
parent = os.path.join(study, 'Nk60')
plines = open(os.path.join(parent, 'bubble.par')).read().splitlines()
for b in branches:
    d = os.path.join(study, b)
    blines = open(os.path.join(d, 'bubble.par')).read().splitlines()
    own = {}
    for i, l in enumerate(blines):
        if re.match(r'^dt *=', l):
            own['dt'] = l
        if re.match(r'^interfaceWidthValue *=', l):
            own['iw'] = l
            own['iwc'] = blines[i - 1]
    if any(re.match(r'^interfaceWidthValue *=', l) for l in plines):
        assert set(own) == {'dt', 'iw', 'iwc'} and own['iwc'].startswith('# mesh). This value is for the'), (b, own)
    else:
        assert 'dt' in own, (b, own)
    out = []
    for i, l in enumerate(plines):
        if re.match(r'^#? *startFrom *=', l):
            l = 'startFrom = start.fld+int+u+p+s'
        elif re.match(r'^dt *=', l):
            l = own['dt']
        elif re.match(r'^interfaceWidthValue *=', l):
            l = own['iw']
        elif i + 1 < len(plines) and re.match(r'^interfaceWidthValue *=', plines[i + 1]):
            l = own['iwc']
        elif re.match(r'^#? *clsFromTls *=', l):
            l = 'clsFromTls = 20'
        out.append(l)
    for f in ('bubble.par', 'bubble.udf'):
        if not os.path.exists(os.path.join(d, f + '.pre-fix')):
            shutil.copy2(os.path.join(d, f), os.path.join(d, f + '.pre-fix'))
    open(os.path.join(d, 'bubble.par'), 'w').write('\n'.join(out) + '\n')
    shutil.copy2(os.path.join(parent, 'bubble.udf'), os.path.join(d, 'bubble.udf'))
    print('{}: bubble.par rebuilt from {} ({} lines), bubble.udf copied'.format(d, parent, len(out)))
