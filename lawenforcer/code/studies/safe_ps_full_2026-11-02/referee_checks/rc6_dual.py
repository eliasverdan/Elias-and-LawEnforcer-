"""rc6_dual.py -- referee check 6 (brief item 4): exact dual certificates for the 61 certified contents.

The registered certification test ('primal and dual objectives within 1e-9') holds for ANY basic solution of these
LPs: every right-hand side is 0 except sum(alpha) = 1, so the basis dual objective equals the basis primal objective
whether or not the basis is optimal. It does not certify optimality, and certification needs an upper bound on z*.

Weak duality gives one: with multipliers m <= 0 on the <= rows, m_eq on sum(alpha) = 1 and reduced costs
r = c - A_ub^T m - A_eq^T m_eq >= 0 on alpha, w (and r_z = 0), every feasible point has z <= -m_eq. Here the HiGHS
multipliers are rationalised, renormalised so that r_z = 0 exactly, m_eq is chosen as large as the alpha reduced costs
allow, and r_w >= 0 is checked in exact rational arithmetic on exact LP data (Fractions). The result is an exact upper
bound z_cert >= z*, independent of the solver's optimality claim.
Run:  python -u rc6_dual.py > rc6_dual_out.txt
"""
import itertools
from fractions import Fraction as Fr

import numpy as np
from scipy.optimize import linprog

import rc2_lp as R2

FACT = R2.FACT
DG = R2.DG


def exact_lp(c):
    wv = [(i, p) for i in range(len(c.mults)) for p in c.pairs[i]]
    nw = len(wv)

    def tvec(i, r):
        return [Fr(1) if (j == i and r in p) else Fr(0) for (j, p) in wv]
    tv = {(i, r): tvec(i, r) for i in range(len(c.mults)) for r in c.keys}
    rows = []
    for i, m in enumerate(c.mults):
        if not c.pairs[i]:
            continue
        Rs = sorted({x for p in c.pairs[i] for x in p})
        D = sum(c.d[r] * c.N[r] for r in Rs)
        phi = {r: (Fr(1) if (r, r) in c.pairs[i] else Fr(1, 2)) for r in Rs}
        delta = Fr(0) if i in c.links[i] else Fr(1)
        K = {}
        for f in FACT:
            vals = sorted(((c.cas[r][f], phi[r]) for r in Rs), reverse=True)
            rem, tot = Fr(1), Fr(0)
            for v, cap in vals:
                x = min(cap, rem)
                tot += x * v
                rem -= x
            K[f] = tot
        coefT = Fr(1, R2.SCAL[m][4]) + delta / D
        w = [coefT * sum(tv[(i, r)][q] for r in c.keys) for q in range(nw)]
        for j in c.links[i]:
            for r in Rs:
                w = [w[q] - phi[r] / c.d[r] * tv[(j, r)][q] for q in range(nw)]
        rows.append([-6 * K[f] for f in FACT] + w + [Fr(0)])
    nsig = len(rows)
    for a in c.NAF:
        S = [sum(c.cas[r][a] * sum(tv[(i, r)][q] for i in range(len(c.mults))) for r in c.keys) / DG[a]
             for q in range(nw)]
        rows.append([-c.b1[(a, b)] for b in FACT] + [-x for x in S] + [Fr(1)])
    return rows, nsig, nw


def certify(c):
    rows, nsig, nw = exact_lp(c)
    A = np.array([[float(x) for x in r] for r in rows])
    nv = 3 + nw + 1
    cvec = np.zeros(nv)
    cvec[-1] = -1
    Aeq = np.zeros((1, nv))
    Aeq[0, :3] = 1
    res = linprog(cvec, A_ub=A, b_ub=np.zeros(len(rows)), A_eq=Aeq, b_eq=[1.0],
                  bounds=[(0, None)] * (3 + nw) + [(None, None)], method='highs')
    z = -res.fun
    m = [min(Fr(0), Fr(float(v)).limit_denominator(10 ** 9)) for v in res.ineqlin.marginals]
    s = -sum(m[nsig:])                       # r_z = -1 - sum_NAF m = 0  =>  rescale so that sum_NAF m = -1
    m = [x / s for x in m]
    # If rounding leaves tiny negative reduced costs on w, make every sigma multiplier slightly more negative:
    # in the certified contents each sigma row has non-negative entries on the w's (no cross links), so this raises
    # every r_w and costs only O(eps) in the bound.
    for eps in (Fr(0), Fr(1, 10 ** 13), Fr(1, 10 ** 11), Fr(1, 10 ** 9)):
        mm = [m[i] - (eps if i < nsig else 0) for i in range(len(m))]
        ATm = [sum(mm[i] * rows[i][q] for i in range(len(rows))) for q in range(nv)]
        # reduced costs r_q = c_q - (A^T m)_q - m_eq [alpha only]; c_q = 0 except z
        rz = Fr(-1) - ATm[-1]
        meq = min(-ATm[q] for q in range(3))     # largest m_eq with r_alpha >= 0
        rw = [-ATm[q] for q in range(3, 3 + nw)]
        ok = rz == 0 and all(x >= 0 for x in rw) and all(x <= 0 for x in mm)
        if ok:
            break
    return z, -meq, ok, min(rw) if rw else None, eps


def main():
    cert = []
    for sp in R2.specs():
        c = R2.Content(sp[0], sp[1])
        st, z, al, a0 = R2.lp(c)
        if st == 0 and z < -1e-6 and a0 == 2:
            cert.append(c)
    print(f'{len(cert)} certified contents (referee LP)')
    worst = None
    allok = True
    for c in cert:
        z, zc, ok, minrw, eps = certify(c)
        allok &= ok
        gap = float(zc) - z
        worst = gap if worst is None else max(worst, gap)
        print(f'  {c.label:24s} z* (HiGHS) {z:12.6f}  exact dual bound z_cert {float(zc):12.6f}  '
              f'dual feasible exactly: {ok}  min r_w {float(minrw):.2e}  z_cert < 0: {zc < 0}  repair eps {eps}')
        if c.label == 'B0':
            print(f'      B0 exact certificate value: {zc}  (-3557/42 = {Fr(-3557, 42)})')
    print(f'all 61 certificates exact and negative: {allok and all(certify(c)[1] < 0 for c in cert)}; '
          f'largest z_cert - z* = {worst:.2e}')


if __name__ == '__main__':
    main()
