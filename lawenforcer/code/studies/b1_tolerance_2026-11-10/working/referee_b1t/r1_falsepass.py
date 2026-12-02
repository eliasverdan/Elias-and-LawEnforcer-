"""Referee check 1(a): false passes of B1T's fast outcome test.
For chosen (set, direction, factor) the start is at eps = factor x eps* (eps* = B1T's recorded last passing value).
Larger search than b1t_lib.neg_search: at each of the fractions FR of x_D5 the sign search starts from the 11 special
directions, the 16 lowest library directions, the 16 lowest of all certificate vectors saved by B1T (376, all sets),
and 24 Gaussian directions (67 starts against B1T's 16 to 28); plus a scan of library + certificates on 240 values of
x in [0, 0.999 x_D5] (a direction that goes negative and comes back, or between the two test points).
Usage: python r1_falsepass.py <part>   (part 0 or 1: which half of the list)  -> r1_falsepass_p<part>.jsonl"""
import sys, json, time, math
sys.dont_write_bytecode = True
import numpy as np
from ref_lib import Ref, load_rows, SETS, LB, STOP, RH
sys.stdout.reconfigure(encoding='utf-8')
part = int(sys.argv[1])
R = Ref(); b = R.b; u = R.u
ROWS = {s: load_rows(s) for s in SETS}

W_TIGHT = ['-e17', '-e1', '-e2', 'r8', '+e4', 'r15']
W_MED = ['r4', '-e7', '+e15', '-e3', 'r21', '+e11', 'r9', '+e18', '+e9', 'r1', '-e8', 'r22']
W_LOOSE = ['+e1', '-e9', '-e20', '-e12', 'r18', '+e19', '-e14', '+e14', 'r16', 'r13']
OTHER = [('L1e4', '+e9'), ('L1e4', '-e17'), ('L1e4', 'r15'), ('L1e4', 'r4'), ('L30', '-e17'), ('L30', '+e9'), ('L30', 'r4'),
         ('L0.1', '-e17'), ('L0.1', 'r8'), ('L0.1', 'r4'), ('L3', '-e17'), ('L3', 'r1'), ('L0.3', '-e17'), ('V', '-e17'), ('V', 'r4')]
pts = []
pts += [('W', d, 1.0) for d in W_TIGHT] + [(s, d, 1.0) for s, d in OTHER[:8]] + [('W', d, 1.0) for d in W_MED]
pts += [(s, d, 1.0) for s, d in OTHER[8:]] + [('W', d, 1.0) for d in W_LOOSE]
pts += [('W', d, 0.9) for d in W_TIGHT] + [(s, d, 0.9) for s, d in OTHER[:8]] + [('W', d, 0.9) for d in W_MED[:6]] + [('W', d, 0.9) for d in W_LOOSE[:4]]
pts += [('W', d, 0.5) for d in W_TIGHT[:4] + W_MED[:2]]
pts = [p for i, p in enumerate(pts) if i % 2 == part]

fp = RH / f'r1_falsepass_p{part}.jsonl'
done = set()
if fp.exists():
    done = {tuple(json.loads(l)['key']) for l in open(fp, encoding='utf-8') if l.strip()}
fout = open(fp, 'a', encoding='utf-8'); rng = np.random.default_rng(4242 + part)
FR = (0.999, 0.9, 0.95)
nfp = 0
for (s, d, fac) in pts:
    if (s, d, fac) in done:
        continue
    t0 = time.time(); lamN, fm, pat = SETS[s]; r = ROWS[s][d]; eps = r['eps_star'] * fac; e = R.dirs[d]
    c0 = b.start(lamN, e, eps); rec = dict(key=(s, d, fac), eps=eps, eps_star=r['eps_star'], b1t_first_fail=r['first_fail']['out'])
    v0 = u.LibI @ c0
    if v0.min() <= 0:
        rec.update(out='UNBOUNDED-START')
    else:
        sol, L = R.flow(c0, fm, pat); xD = R.xD5(sol)
        if xD is None:
            rec.update(out='NO-D5-ZERO', xend=float(sol.t[-1]))
        else:
            rec.update(xD5=float(xD), mustar=LB * math.exp(-xD))
            ls = R.lib_scan(sol, 0.999 * xD)
            rec['lib_scan_min'] = ls[0]; rec['lib_scan_x_over_xD'] = ls[1] / xD
            found = None
            if ls[0] < -1e-9:
                x = (u.LibX if ls[3] == 'lib' else R.cX)[ls[2]]
                found = (ls[1] / xD, ls[0], x, 'scan')
            nst = 0
            if found is None:
                for fr in FR:
                    val, x, n = R.big_search(sol.sol(fr * xD), rng, nlib=16, nrand=24, ncert=16); nst += n
                    if val < STOP:
                        found = (fr, val, x, 'search'); break
            rec['starts'] = nst
            if found is None:
                rec.update(out='D5-FIRST')
            else:
                fr, val, x, how = found
                vp, xp = R.polish(sol.sol(fr * xD), x); lab, sig, _ = u.label(xp)
                rec.update(out='NOT-D5', frac=fr, value=val, how=how, polished=vp, label=lab, sig=sig, x=[float(z) for z in xp])
    rec['sec'] = round(time.time() - t0, 1)
    is_fp = rec['out'] != 'D5-FIRST'
    nfp += is_fp
    fout.write(json.dumps(rec) + '\n'); fout.flush()
    print(f"{s} {d} x{fac}: eps {eps:.4e} -> {rec['out']} {rec.get('label', '')} {rec.get('sig', '')} frac {rec.get('frac')} val {rec.get('value')} "
          f"scanmin {rec.get('lib_scan_min')} mu* {rec.get('mustar')} sec {rec['sec']} {'*** FALSE PASS ***' if is_fp else ''}", flush=True)
print(f'part {part} done; false passes {nfp} of {len(pts)}')
