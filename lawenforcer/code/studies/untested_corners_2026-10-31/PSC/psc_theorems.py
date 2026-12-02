"""psc_theorems.py -- numerical checks of the two identities used in part 5 (Test PSC).

(T1) Majorana kinetic lock.  For every cutoff with int_0^inf (1+u)|f| < inf and every M > 0,
        int_0^M f(u) du = (2/pi) int_0^M sqrt(s/(M-s)) pi_H(4s) ds,   pi_H(q) = int_0^1 f(xi(1-xi) q) dxi.
     Proof (REPORT 3.5): pi_H(4s) = (1/2s) int_0^s f(v)(1-v/s)^{-1/2} dv; exchange the integrals; the inner integral
     (1/pi) int_v^M (M-s)^{-1/2}(s-v)^{-1/2} ds = 1.  Hence a local rank-one preference (int_0^M f < 0, the
     (M-eps, eps) direction) forces pi_H < 0 somewhere on (0, 4M).
(T2) Partner corollary.  At a stationary D5 the 56 partner kernels are (8/16pi^2)[Phi(q/4) - <Phi>], with
     Phi(s) = 4 s pi_H(4s) and <Phi> the arcsine average of Phi over [0, M] = 2 int_0^M f (T1).  Phi(0) = 0, so unless
     f = 0 on [0, M], Phi dips strictly below its average: the partner kernel is negative somewhere on (0, 4M]; with
     int_0^M f < 0 it is positive at q = 0, so it has a Euclidean zero in (0, 4M).
Random admissible cutoffs (seed 31130): signed sums of three exponentials (real and complex tau), and e^{-u} minus
C^2 bumps, at M in {1e-6, 3e-4, 1e-2, 0.3}.
Run: python psc_theorems.py  (writes psc_theorems_output.txt, psc_theorems.json)
"""
import sys
import os
import json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from psc_common import *  # noqa

LOG = []


def log(s=''):
    print(s, flush=True)
    LOG.append(s)


rng = np.random.default_rng(31130)
th, wth = np.polynomial.legendre.leggauss(600)
th = 0.25 * np.pi * (th + 1)
wth = 0.25 * np.pi * wth
rows = []
for M in (1e-6, 3e-4, 1e-2, 0.3):
    cuts = []
    for _ in range(60):
        c = rng.normal(size=3)
        tau = np.exp(rng.uniform(np.log(0.1), np.log(100 / M), 3))
        cuts.append(('exp3', Cutoff([('exp', float(c[i]), float(tau[i])) for i in range(3)])))
    for _ in range(20):
        om = rng.uniform(0.5, 15) / M
        cuts.append(('cos', Cutoff([('exp', 1.0, complex(1.0, -om))])))
    for _ in range(20):
        u0 = rng.uniform(0.1, 2.0) * M
        w = rng.uniform(0.05, 0.9) * u0
        a = np.exp(rng.uniform(0, np.log(200)))
        cuts.append(('bump', Cutoff([('exp', 1.0, 1.0), ('bump', -a, u0, w)])))
    for kind, cut in cuts:
        lhs = float(cut.fint(0.0, M))
        # theta = arcsin sqrt(s/M); split at the bump's breakpoints (pi_H(4s) has kinks where s crosses them)
        tb = [0.0, 0.5 * np.pi]
        for cp in cut.comps:
            if cp[0] == 'bump':
                for sb in (cp[2] - cp[3], cp[2], cp[2] + cp[3]):
                    if 0 < sb < M:
                        tb.append(np.arcsin(np.sqrt(sb / M)))
        tb = np.unique(tb)
        x0, w0 = np.polynomial.legendre.leggauss(200)
        thn = np.concatenate([0.5 * (b - a) * x0 + 0.5 * (a + b) for a, b in zip(tb[:-1], tb[1:])])
        wtn = np.concatenate([0.5 * (b - a) * w0 for a, b in zip(tb[:-1], tb[1:])])
        s = M * np.sin(thn) ** 2
        rhs = float((2 / np.pi) * np.sum(wtn * 2 * M * np.sin(thn) ** 2 * pi_H(cut, 4 * s)))
        scale = M * max(np.max(np.abs(cut.f(np.linspace(0, M, 400)))), 1e-300)
        qq = np.linspace(4 * M / 3000, 4 * M, 3000)
        Phi = qq * pi_H(cut, qq)                      # = 4 s pi_H(4s) at s = q/4
        part = Phi - 2 * lhs                          # partner kernel / (8/16pi^2)
        part0 = -2 * lhs
        ch = np.where(np.sign(np.concatenate([[part0], part]))[:-1] * np.sign(np.concatenate([[part0], part]))[1:] < 0)[0]
        rows.append(dict(M=M, kind=kind, lhs=lhs, rhs=rhs, rel=abs(lhs - rhs) / scale, part_min=float(part.min() / scale),
                         local_li=bool(lhs < 0), zero=bool(ch.size > 0),
                         zero_q=float(qq[ch[0]]) if ch.size else None, piH_min=float(pi_H(cut, qq).min())))
for M in (1e-6, 3e-4, 1e-2, 0.3):
    rr = [r for r in rows if r['M'] == M]
    li = [r for r in rr if r['local_li']]
    log(f'M = {M:g}: {len(rr)} cutoffs; (T1) max |lhs - rhs| / (M max|f|) = {max(r["rel"] for r in rr):.1e}; '
        f'(T2) partner kernel negative somewhere on (0,4M] in {sum(1 for r in rr if r["part_min"] < 0)}/{len(rr)}; '
        f'local Li (int_0^M f < 0) in {len(li)}: all with pi_H < 0 on (0,4M]: {all(r["piH_min"] < 0 for r in li)}, '
        f'all with a partner zero in (0,4M): {all(r["zero"] for r in li)}')
ok = all(r['rel'] < 1e-8 for r in rows) and all(r['part_min'] < 0 for r in rows) and \
    all(r['zero'] and r['piH_min'] < 0 for r in rows if r['local_li'])
log(f'[{"PASS" if ok else "FAIL"}] T1 identity to < 1e-8 for all {len(rows)} cutoffs; T2 corollary holds in every case')
with open(os.path.join(HERE, 'psc_theorems_output.txt'), 'w') as fh:
    fh.write('\n'.join(LOG) + '\n')
with open(os.path.join(HERE, 'psc_theorems.json'), 'w') as fh:
    json.dump(dict(ok=ok, rows=rows), fh, indent=0, default=float)
