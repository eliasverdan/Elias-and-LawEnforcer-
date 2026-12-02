# Referee of Test M-J run 2 (Q12): the partial curve logs of run 1 (killed by a restart) against the logs of run 2.
# Reads the twelve map-curve logs of each run; compares every point printed in both. Standard library only.
import os, re

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.normpath(os.path.join(HERE, '..', '..', '..', 'results'))
FIT = re.compile(r'\s+log10 k = ([\d.]+)\s+n\* = ([\d.]+)\s+M_h = ([\d.]+)\s+M_t = ([\d.]+).*consistent (\w+)')
NOFIT = re.compile(r'\s+log10 k = ([\d.]+)\s+NO FIT \((.*?)\)\s+\[(.*?)\]')


def read(cell, run):
    out = {}
    with open(os.path.join(RES, 'msj_curve_%s_run%d_output.txt' % (cell, run)), encoding='utf-8', errors='replace') as f:
        for ln in f:
            m = FIT.match(ln)
            if m:
                out[m.group(1)] = ('fit', m.group(2), m.group(3), m.group(4), m.group(5))
                continue
            m = NOFIT.match(ln)
            if m:
                # the reason text and the status word; the wall time printed after the comma is left out
                out[m.group(1)] = ('no fit', m.group(2), m.group(3).split(',')[0])
    return out


tot = dif = 0
for c in ['Z1', 'Z2', 'Z3', 'Z4', 'Z5', 'Z6', 'F1', 'F2', 'F3', 'F4', 'F5', 'F6']:
    a, b = read(c, 1), read(c, 2)
    common = sorted(k for k in a if k in b)
    d = [k for k in common if a[k] != b[k]]
    tot += len(common)
    dif += len(d)
    print('%s: run 1 printed %2d points, run 2 %2d ; common %2d ; different %s' % (c, len(a), len(b), len(common), d))
print('total common points %d ; different %d (n*, M_h, M_t as printed, the consistency flag, or the no-fit text)'
      % (tot, dif))
