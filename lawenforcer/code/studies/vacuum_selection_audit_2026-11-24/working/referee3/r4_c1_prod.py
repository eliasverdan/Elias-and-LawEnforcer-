"""r4_c1_prod.py -- referee 3: (i) T6 cat-family checks; (ii) conjecture C1 on complex-type representations NOT in the census;
(iii) product-group thresholds of section 4 by direct numerics."""
import sys, time
import numpy as np
from ref_lib import *

rng = np.random.default_rng(99)
which = sys.argv[1:] or ['t6', 'c1', 'prod']


def extremal_pair(T, seed=7):
    r = np.random.default_rng(seed)
    c = r.normal(size=len(T))
    h = np.einsum('a,aij->ij', c, T)
    w, U = np.linalg.eigh(h)
    return U[:, -1], U[:, 0], w


def qcount(T, CA):
    v = hw_vector(T)
    Q = hessian_Q(T, v, CA)
    e = np.linalg.eigvalsh(Q)
    npos = int(np.sum(e > 1e-7)); nneg = int(np.sum(e < -1e-7))
    return npos, len(e) - npos - nneg - 1, nneg, e[-1]


if 't6' in which:
    print('--- T6: F on the family a v_lambda + b v_{-lambda} for self-conjugate V')
    f5 = su_fund(5); f4 = su_fund(4); V10 = so_vec(10)
    t10 = sub(tensor(f5, f5), C2=36 / 5, dim=10); t6 = sub(tensor(f4, f4), C2=5, dim=6)
    g7 = g2_seven()
    V7 = so_vec(7)
    cases = [('SU5 24  (b: 2 lambda = theta+theta)', sub(tensor(f5, dual(f5)), C2=10, dim=24)),
             ('SU5 75  (a)', top(t10, dual(t10), 75)),
             ('SU4 20p (a)', top(t6, t6, 20)),
             ('SO10 10 (b)', V10), ('SO10 54 (a)', top(V10, V10, 54)), ('SO10 45 (b)', sub(tensor(V10, V10), C2=16, dim=45)),
             ('G2 7    (b)', g7), ('G2 27   (a)', top(g7, g7, 27)),
             ('SO7 8 spinor (b: 2 lambda = (e1+e2)+e3; NOT in the report list)', None),
             ('SU2 j=1/2 (c: 2 lambda a root)', su2_spin(0.5))]
    # so(7) spinor from the so(8) Clifford algebra: restrict so(8) spinor 8_s generators to i<j<=7
    S8 = so_spinor(8)
    idx = [k for k, (i, j) in enumerate([(i, j) for i in range(8) for j in range(i + 1, 8)]) if j < 7]
    S7 = S8[idx]
    assert same_structure(V7, S7)
    for name, T in cases:
        if T is None:
            T = S7
        vp, vm, w = extremal_pair(T)
        assert abs(w[-1] + w[0]) < 1e-9
        Fh = F(vp, T)
        vals = [F(np.cos(a) * vp + np.sin(a) * np.exp(1j * ph) * vm, T) / Fh for a in (0.3, np.pi / 4) for ph in (0.0, 0.9)]
        print(f'   {name:68s} F/F(hw) at (a=0.3; pi/4) x (phase 0; 0.9): {np.round(vals, 6)}')

if 'c1' in which:
    print('--- C1 on complex-type representations not in the census: Q spectrum at hw and multistart')
    f3 = su_fund(3); f4 = su_fund(4); f6 = su_fund(6)
    s3 = {1: f3}
    for m in range(2, 7):
        s3[m] = top(s3[m - 1], f3)
    d3 = dual(f3)
    def su3rep(p, q):
        T = s3[p]
        for _ in range(q):
            T = top(T, d3)
        return T
    t10_4 = top(f4, f4, 10); t20_4 = top(t10_4, f4, 20)
    L2_6 = sub(tensor(f6, f6), C2=28 / 3, dim=15)
    L3_6 = sub(tensor(L2_6, f6), C2=21 / 2, dim=20)
    f7 = su_fund(7)
    L2_7 = sub(tensor(f7, f7), C2=80 / 7, dim=21)
    cases = [('SU3 (5,1) 48', lambda: su3rep(5, 1), 6), ('SU3 (5,2) 81', lambda: su3rep(5, 2), 6), ('SU3 (4,3) 90', lambda: su3rep(4, 3), 6),
             ('SU3 (6,1) 63', lambda: su3rep(6, 1), 6), ('SU3 (5,3) 120', lambda: su3rep(5, 3), 6),
             ('SU4 (3,0,1) 70', lambda: top(t20_4, dual(f4), 70), 8),
             ('SU4 (1,0,2)=36bar ctl', lambda: dual(top(t10_4, dual(f4), 36)), 8),
             ('SU6 (0,1,0,0,1) 84', lambda: top(L2_6, dual(f6), 84), 12),
             ('SU6 (0,0,1,0,1) 105', lambda: top(L3_6, dual(f6), 105), 12),
             ('SU6 (1,0,1,0,0)... (1,1,0,0,0) 70 ctl', lambda: top(L2_6, f6, 70), 12),
             ('SU7 (0,1,0,0,0,1) 140', lambda: top(L2_7, dual(f7), 140), 14)]
    for name, mk, CA in cases:
        t0 = time.time()
        T = mk()
        d = T.shape[1]
        v = hw_vector(T)
        Fh = F(v, T)
        npos, nz, nneg, emax = qcount(T, CA)
        ns = 40 if d <= 100 else 16
        fb, Hb, vals = multistart(T, nstart=ns, seed=8)
        verdict = 'consistent with C1'
        if npos == 0 and fb > Fh * (1 + 1e-7):
            verdict = '*** COUNTEREXAMPLE TO C1 ***'
        if npos > 0 and fb <= Fh * (1 + 1e-7):
            verdict = '*** Q>0 but no better vector found (search failure) ***'
        print(f'   {name:38s} dim {d:4d} F(hw)={Fh:.6f}  Q: {npos} positive, {nz} zero, {nneg} negative (max {emax:+.4f})  '
              f'multistart best/F(hw)={fb / Fh:.8f} ({np.sum(vals > Fh * (1 - 1e-7))}/{len(vals)} at >= F(hw))  {verdict}  [{time.time() - t0:.0f}s]', flush=True)

if 'prod' in which:
    print('--- product groups: direct numerics, couplings on generators normalised with (theta,theta) = 2')
    f4 = su_fund(4); f2 = su_fund(2); f3 = su_fund(3); f5 = su_fund(5)

    def prod_gens(TA, TB, gB2):
        dA, dB = TA.shape[1], TB.shape[1]
        return np.array([np.kron(a, np.eye(dB)) for a in TA] + [np.sqrt(gB2) * np.kron(np.eye(dA), b) for b in TB])

    def best_ratio(T, v, n=30):
        Fh = F(v, T)
        fb, Hb, vals = multistart(T, nstart=n, seed=12)
        return Fh, fb, fb / Fh, Hb

    # 4.2 Pati-Salam (4,1,2)
    print('   4.2 Pati-Salam (4,1,2): rank-1 direction vs best;  claim: rank-1 maximal iff t = g_R^2/g_4^2 <= 1; k_top - k_other = 3(1-t)')
    for t in (0.05, 0.5, 0.906, 1.0, 1.1, 2.0, 3.0, 30.0):
        T = prod_gens(f4, f2, t)
        v = np.zeros(8, complex); v[0] = 1                      # e_1 (x) e_1: rank one
        r2 = np.zeros(8, complex); r2[0] = r2[3] = 1 / np.sqrt(2)  # e1(x)e1 + e2(x)e2: rank two
        Fh, fb, ratio, Hb = best_ratio(T, v)
        nu, w = unbroken(Hb, T)
        print(f'      t={t:6.3f}: F(rank1)={Fh:.6f}  F(rank2)={F(r2, T):.6f}  [F1-F2 = {Fh - F(r2, T):+.6f}; (3/2)(1-t) = {1.5 * (1 - t):+.6f}]  best/F(rank1)={ratio:.6f}  unbroken at best: {nu}')
    # 4.3 left-right triplet with U(1)
    print('   4.3 SU(2)_R x U(1) triplet: claim hw maximal iff t >= 1/2;  F(hw) = (2+t)^2+2, F(real) = 8+t^2')
    for t in (0.1, 0.4, 0.5, 0.6, 2.0):
        T3 = su2_spin(1)
        T = np.array(list(T3) + [np.sqrt(t) * np.eye(3, dtype=complex)])
        v = np.zeros(3, complex); v[0] = 1
        Fh, fb, ratio, Hb = best_ratio(T, v)
        print(f'      t={t:4.2f}: F(hw)={Fh:.6f} [(2+t)^2+2={(2 + t) ** 2 + 2:.6f}]  best={fb:.6f} [8+t^2={8 + t * t:.6f}]  best/F(hw)={ratio:.6f}')
    # 4.4 flipped SU(5) (10, q)
    print('   4.4 flipped SU(5) x U(1), (10,q): claim hw (rank-2 two-form) maximal iff t >= 11/20')
    t10 = sub(tensor(f5, f5), C2=36 / 5, dim=10)
    for t in (0.0, 0.05, 0.5, 0.55, 0.6, 1.0):
        T = np.array(list(t10) + [np.sqrt(t) * np.eye(10, dtype=complex)])
        v = hw_vector(t10)
        Fh, fb, ratio, Hb = best_ratio(T, v)
        print(f'      t={t:4.2f}: F(hw)={Fh:.6f}  best={fb:.6f}  best/F(hw)={ratio:.6f}   [k_top-k_other = 12t - 33/5 = {12 * t - 6.6:+.3f}]')
    # 4.5 trinification (3,3bar)
    print('   4.5 trinification (3,3bar), t = g_R^2/g_L^2: claim rank-1 always')
    for t in (0.1, 0.5, 0.8, 1.0, 2.0, 10.0):
        T = prod_gens(f3, dual(f3), t)
        v = np.zeros(9, complex); v[0] = 1
        Fh, fb, ratio, Hb = best_ratio(T, v)
        print(f'      t={t:5.2f}: F(rank1)={Fh:.6f}  best/F(rank1)={ratio:.6f}   [(5t^2-8t+5)/3 = {(5 * t * t - 8 * t + 5) / 3:.4f}]')
    # 4.1 control (10,1,3)
    print('   4.1 Pati-Salam (10,1,3): claim hw unique for 0<t<6, loses for t>6')
    t10_4 = top(f4, f4, 10)
    for t in (0.906, 5.9, 6.1, 7.0):
        T = prod_gens(t10_4, su2_spin(1), t)
        v10 = hw_vector(t10_4)
        v = np.kron(v10, np.array([1, 0, 0], complex))
        Fh, fb, ratio, Hb = best_ratio(T, v, n=20)
        print(f'      t={t:5.3f}: F(hw)={Fh:.6f}  best/F(hw)={ratio:.6f}')
    # conventional normalisation cross-check for (4,1,2): usual generators tr = 1/2, couplings g4, gR
    print('   convention check (4,1,2) with usual generators (tr T_a T_b = 1/2), couplings g4, gR:')
    for g4, gR in ((1.0, 0.9), (1.0, 1.0), (1.0, 1.1)):
        T = np.array([g4 * np.kron(a, np.eye(2)) / np.sqrt(2) for a in f4] + [gR * np.kron(np.eye(4), b) / np.sqrt(2) for b in f2])
        v = np.zeros(8, complex); v[0] = 1
        r2 = np.zeros(8, complex); r2[0] = r2[3] = 1 / np.sqrt(2)
        fb, Hb, vals = multistart(T, nstart=20, seed=3)
        print(f'      g4={g4}, gR={gR}: F(rank1)={F(v, T):.6f}  F(rank2)={F(r2, T):.6f}  best={fb:.6f}')
