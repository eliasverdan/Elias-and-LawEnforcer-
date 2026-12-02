"""Referee: does the extra G-negative direction give an LMS eigenvalue with Re mu <= 0, and how robust is "one"?

On E0 + W with Q(W, .) = 0 (alpha_ref_2_Q.py) the slice form is (Q|E0, G_red).  For each case:
   dG = neg(G_red) - dim S_phi,   dQ = neg(Q|E0) - dim S_a,   bad = number of eigenvalues of G_red^{-1} Q with Re mu <= 0,
   and the most negative real eigenvalue.
L1  ISO family (equal spaces), n = 6, 12, 20, 30: the bad eigenvalue as n grows
L2  unequal spaces for the lapse and for phi (degrees na, nphi)
L3  S enlarged by functions concentrated at the bolt (the case with excess 2 in alpha_ref_3 P4), untied and tied
"""
import sys
import numpy as np
import scipy.linalg as sl
import alpha_ref_lib as L

(_, Ksym), (L1f, Kf) = L.second_order_density()
RICH = dict(M=60, logs=[(1, 10), (2, 10), (3, 8), (4, 6)], pows=[(0.5, 6), (0.25, 4), (-0.25, 4), (-0.4, 3)])
ALS = (-0.60, -0.90, -0.99, -1.01, -1.05, -1.20, -4 / 3, -1.50, -1.80, -1.90, -1.97)


def build(geo, Sa, Sp):
    vecs, theta = [], []
    for (S0, S1, S2, sR, Sh) in Sa:
        vecs.append(geo.field(a=S0)); theta.append(Sh)
    for (S0, S1, S2, sR, Sh) in Sp:
        vecs.append(geo.field(b=S0, c=S0, bp=S1, cp=S1, cpp=S2, bR=0.0, cpR=sR, ch=Sh)); theta.append(-Sh)
    v, bh = geo.york()
    ny = np.sqrt(geo.gram01([v], [v])[0][0, 0])
    vecs.append({k: val / ny for k, val in v.items()}); theta.append(-bh / ny)
    return vecs, np.array(theta)


def case(geo, W, Sa, Sp, label, tied=False):
    E0, th = build(geo, Sa, Sp)
    Qee = geo.Qform(E0, E0, Kf)
    Qee = (Qee + Qee.T) / 2
    red = L.Reducer(geo, E0, W)
    Nt = None
    if tied:
        u, sv, vt = np.linalg.svd(th[None, :])
        Nt = vt[1:].T
        Qee = Nt.T @ Qee @ Nt
    nq = L.inertia(Qee)[0]
    out = []
    for al in ALS:
        Gr, _ = red.red(al / 2)
        Gr = (Gr + Gr.T) / 2
        if tied:
            Gr = Nt.T @ Gr @ Nt
        ng = L.inertia(Gr)[0]
        mu = sl.eig(Qee, Gr, right=False)
        bad = int(np.sum(mu.real <= 0))
        re = mu[np.abs(mu.imag) < 1e-8 * (1 + np.abs(mu.real))].real
        neg = re[re <= 0]
        out.append('%.3f: dG %+d dQ %+d bad %d%s' % (al, ng - len(Sp), nq - len(Sa), bad, (' mu=%.3g' % neg.min()) if len(neg) else ''))
    print('  %s [%s] dim S_a %d, dim S_phi %d: %s' % (label, 'tied' if tied else 'cone angle free', len(Sa), len(Sp), '   '.join(out)))
    sys.stdout.flush()


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'all'
    geoms = [(0, 1.0, 1.2), (1, 1.0, 4.0), (0, 1.0, 2.0)]
    for g in geoms:
        geo = L.Geo(*g, nq=1200, power=10)
        W = L.orthonormalise(geo, geo.gauges(**RICH))
        stab = 'stable' if g != (0, 1.0, 2.0) else 'unstable'
        print('=== %s (%s), gauge rank %d' % (L.tag(g), stab, len(W)))
        if mode in ('all', 'L1'):
            for n in (6, 12, 20, 30):
                S = geo.orthS(geo.S(n))
                case(geo, W, S, S, 'L1 n=%d' % n)
            S = geo.orthS(geo.S(12))
            case(geo, W, S, S, 'L1 n=12', tied=True)
        if mode in ('all', 'L2'):
            for (na, nph) in ((6, 9), (9, 6), (12, 6), (6, 12)):
                case(geo, W, geo.orthS(geo.S(na)), geo.orthS(geo.S(nph)), 'L2 na=%d nphi=%d' % (na, nph))
        if mode in ('all', 'L3'):
            for n, extra in ((6, (1 / 10, 1 / 30, 1 / 100, 1 / 300)), (6, (1 / 100, 1 / 1000)), (12, (1 / 30, 1 / 300, 1 / 3000))):
                S = geo.orthS(geo.S(n, extra))
                case(geo, W, S, S, 'L3 n=%d + %d exponentials' % (n, len(extra)))
                case(geo, W, S, S, 'L3 n=%d + %d exponentials' % (n, len(extra)), tied=True)
