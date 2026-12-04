"""Test TS-N2: the protocol's grid (s.4). One worker process per list of m_R values; one JSON line per grid point.
Usage: python tsn2_grid.py <tag> <mR,mR,...>     ->  tsn2_grid_<tag>_run1.jsonl  and  tsn2_grid_<tag>_run1_log.txt
Order inside each m_R (the task's priority): pattern S with y_nu in {0, h_t}; pattern D with y_nu in {0, h_t};
then y_nu = 0.01 for S and D. The f = 0 point is the same for S and D: it is computed once (pattern 'S') and
written a second time with pattern 'D' and the flag copy_of_S.
"""
import hashlib
import json
import os
import sys
import time

import numpy as np

from tsn2_engine import Engine
import tsn2_flow as fl

HERE = os.path.dirname(os.path.abspath(__file__))
LAMN = [0.003, 0.01, 0.03, 0.1, 0.3, 0.6]
FS = [0.0, 0.2, 0.4, 0.5, 0.6, 0.8]


def main():
    tag = sys.argv[1]; mRs = [float(x) for x in sys.argv[2].split(',')]
    run = sys.argv[3] if len(sys.argv) > 3 else 'run1'
    out = open(os.path.join(HERE, 'tsn2_grid_%s_%s.jsonl' % (tag, run)), 'a')
    log = open(os.path.join(HERE, 'tsn2_grid_%s_%s_log.txt' % (tag, run)), 'a')
    def say(*a):
        print(*a, file=log, flush=True)
    say('protocol sha256 at run time:',
        hashlib.sha256(open(os.path.join(HERE, '..', 'TSN2_PROTOCOL.txt'), 'rb').read()).hexdigest())
    say('python', sys.version.split()[0], 'numpy', np.__version__, 'worker', tag, 'm_R', mRs)
    E = Engine()
    t0 = time.time(); npt = 0
    for mR in mRs:
        Lguess = {}
        for phase in ((('S',), ('0', 'ht')), (('D',), ('0', 'ht')), (('S', 'D'), ('0.01',))):
            for pattern in phase[0]:
                for ynu_mode in phase[1]:
                    for lamN in LAMN:
                        for f in FS:
                            if f == 0.0 and pattern == 'D':
                                continue
                            t1 = time.time()
                            L0 = Lguess.get((lamN, ynu_mode, pattern), Lguess.get((lamN, ynu_mode), Lguess.get(lamN)))
                            try:
                                rec = fl.solve_point(E, mR, lamN, pattern, f, ynu_mode, L0=L0)
                            except Exception as ex:                          # recorded, never hidden
                                rec = dict(mR=mR, lamN=lamN, pattern=pattern, f=f, ynu_mode=ynu_mode,
                                           status='EXCEPTION %r' % (ex,))
                            if 'L' in rec:
                                Lguess[(lamN, ynu_mode, pattern)] = rec['L']; Lguess[(lamN, ynu_mode)] = rec['L']
                                Lguess[lamN] = rec['L']
                            rec['seconds'] = time.time() - t1
                            ct, cl, why = fl.controlled(rec)
                            rec['controlled_tree'] = ct; rec['controlled_loop'] = cl; rec['why_not'] = why
                            out.write(json.dumps(rec, default=float) + '\n'); out.flush()
                            if f == 0.0:
                                r2 = dict(rec); r2['pattern'] = 'D'; r2['copy_of_S'] = True
                                out.write(json.dumps(r2, default=float) + '\n'); out.flush()
                            npt += 1
                            ff = rec.get('first_flat', {})
                            vac = rec.get('vac', {})
                            say('%4d mR %.3e lamN %.3f %s f %.1f ynu %-4s | %s | L %s lnLb/mu* %s B %s neutral %s ctrl %s/%s '
                                'm2u %s m2d %s | %.1f s' %
                                (npt, mR, lamN, pattern, f, ynu_mode, rec.get('status'),
                                 '%.3f' % rec['L'] if 'L' in rec else '-',
                                 '%.3f' % rec['lnLb_mustar'] if 'lnLb_mustar' in rec else '-',
                                 '%.3e' % vac['B'] if 'B' in vac else '-', ff.get('neutral'), ct, cl,
                                 '%.5f' % np.mean(vac['tree']['m2_u']) if 'tree' in vac else '-',
                                 '%.5f' % np.mean(vac['tree']['m2_d']) if 'tree' in vac else '-', rec['seconds']))
    say('done: %d points in %.1f s' % (npt, time.time() - t0))


if __name__ == '__main__':
    main()
