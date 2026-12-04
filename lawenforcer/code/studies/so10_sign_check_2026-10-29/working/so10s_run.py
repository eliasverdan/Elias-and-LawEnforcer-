"""so10s_run.py -- Test SO10S (protocol: spectral_route_2026-09/RESULTS_2026-10-29_testSO10S_carrier_sign.md).

  python so10s_run.py run   run of record: S1-S10 (S10(ii) not implemented), controls, decision; log in out/
  python so10s_run.py dev   development: S1-S3 and the construction controls only (C1, C2, C4 parts, K2, K3 J-vectors,
                            K4); no eta_eff coefficient, witness, threshold sign or X-test is evaluated; log in dev/
"""
import sys, time, itertools, json
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
import so10s_common as CM
from so10s_common import (say, check, startup, ri, inner, outer, outer_conj, q2, powers, bil, moments, J_of, K_of,
                          LAG_SYM2, LAG_PH, CV_SYM2, CV_PH, SUB5, IDX5, D, GENS, GIDX, actv, actM, cas2c, star,
                          in126, basis126, REPS0, c6, c4su2, D5FORM, form_from_vectors, e, GAM, gprod, SIXTEEN, B,
                          vbil, basis_spinor, EIGHT_R, W1, W2, slot_signs, CHECKS)
import so10s_chars as CH

RNG = np.random.default_rng(20261029)
DL = sp.Symbol('delta', real=True)
RS = ['54', '1050', '4125', '2772']
RPS = ['1', '45', '210', '770', '5940', '8910']
REPIDX = np.array([IDX5[K] for K in REPS0])
RESULTS = {}


# ================================================================================================ exact field Q(sqrt2)(i)
def sgn_q2(a, b):
    """sign of a + b sqrt2 (Fractions)."""
    if b == 0:
        return (a > 0) - (a < 0)
    if a == 0:
        return (b > 0) - (b < 0)
    if a > 0 and b > 0:
        return 1
    if a < 0 and b < 0:
        return -1
    if a > 0:
        return 1 if a * a > 2 * b * b else -1
    return 1 if 2 * b * b > a * a else -1


class Q2I:
    """(a + b sqrt2) + i (c + d sqrt2) with Fraction coefficients."""
    __slots__ = ('a', 'b', 'c', 'd')

    def __init__(s, a=0, b=0, c=0, d=0):
        s.a, s.b, s.c, s.d = Fr(a), Fr(b), Fr(c), Fr(d)

    @staticmethod
    def cv(o):
        return o if isinstance(o, Q2I) else Q2I(o)

    def __add__(s, o):
        o = Q2I.cv(o)
        return Q2I(s.a + o.a, s.b + o.b, s.c + o.c, s.d + o.d)

    __radd__ = __add__

    def __sub__(s, o):
        o = Q2I.cv(o)
        return Q2I(s.a - o.a, s.b - o.b, s.c - o.c, s.d - o.d)

    def __rsub__(s, o):
        return Q2I.cv(o) - s

    def __neg__(s):
        return Q2I(-s.a, -s.b, -s.c, -s.d)

    def __mul__(s, o):
        o = Q2I.cv(o)

        def m(p, q, u, v):
            return p * u + 2 * q * v, p * v + q * u
        xx = m(s.a, s.b, o.a, o.b)
        yy = m(s.c, s.d, o.c, o.d)
        xy = m(s.a, s.b, o.c, o.d)
        yx = m(s.c, s.d, o.a, o.b)
        return Q2I(xx[0] - yy[0], xx[1] - yy[1], xy[0] + yx[0], xy[1] + yx[1])

    __rmul__ = __mul__

    def conj(s):
        return Q2I(s.a, s.b, -s.c, -s.d)

    def is_zero(s):
        return s.a == 0 and s.b == 0 and s.c == 0 and s.d == 0

    def inv(s):
        n = s * s.conj()
        p, q = n.a, n.b
        den = p * p - 2 * q * q
        return s.conj() * Q2I(p / den, -q / den)

    def __truediv__(s, o):
        return s * Q2I.cv(o).inv()

    def to_complex(s):
        r2 = 2 ** 0.5
        return complex(float(s.a) + float(s.b) * r2, float(s.c) + float(s.d) * r2)

    def __repr__(s):
        return f'({s.a}+{s.b}r2)+i({s.c}+{s.d}r2)'


def qz(z):
    """complex number with Fraction-able parts -> Q2I."""
    if isinstance(z, Q2I):
        return z
    if isinstance(z, tuple):
        return Q2I(z[0], 0, z[1], 0)
    return Q2I(Fr(z.real) if not isinstance(z, (int, Fr)) else z, 0, Fr(z.imag) if not isinstance(z, (int, Fr)) else 0, 0)


def mat_mul(A, Bm):
    n, k, m = len(A), len(Bm), len(Bm[0])
    return [[sum((A[i][t] * Bm[t][j] for t in range(k)), Q2I()) for j in range(m)] for i in range(n)]


def mat_H(A):
    return [[A[i][j].conj() for i in range(len(A))] for j in range(len(A[0]))]


def nullspace(M, ncols):
    """basis of {x : M x = 0} over Q2I (M a list of rows)."""
    rows = [list(r) for r in M]
    piv_cols = []
    r = 0
    for c in range(ncols):
        p = None
        for i in range(r, len(rows)):
            if not rows[i][c].is_zero():
                p = i
                break
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        inv = rows[r][c].inv()
        rows[r] = [x * inv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and not rows[i][c].is_zero():
                f = rows[i][c]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[r])]
        piv_cols.append(c)
        r += 1
        if r == len(rows):
            break
    free = [c for c in range(ncols) if c not in piv_cols]
    basis = []
    for fc in free:
        v = [Q2I() for _ in range(ncols)]
        v[fc] = Q2I(1)
        for i, pc in enumerate(piv_cols):
            v[pc] = -rows[i][fc]
        basis.append(v)
    return basis


def is_pd(M):
    """exact LDL^H positive-definiteness test of a Hermitian Q2I matrix."""
    n = len(M)
    L = [[None] * n for _ in range(n)]
    d = [None] * n
    for k in range(n):
        s = M[k][k]
        for j in range(k):
            s = s - L[k][j] * L[k][j].conj() * d[j]
        assert s.c == 0 and s.d == 0, 'non-real pivot'
        if sgn_q2(s.a, s.b) <= 0:
            return False
        d[k] = s
        for i in range(k + 1, n):
            t = M[i][k]
            for j in range(k):
                t = t - L[i][j] * L[k][j].conj() * d[j]
            L[i][k] = t / d[k]
    return True


def to_np(M):
    return np.array([[x.to_complex() for x in row] for row in M])


# ================================================================================================ helpers
def pair(z):
    return ri(z)


def bco(z):
    """coordinates of a 126 element (Lambda^5 complex vector) in the basis b_I (I containing 0)."""
    return z[REPIDX]


def rand126(k=2, scale=1):
    bs = basis126()
    c = RNG.integers(-k, k + 1, size=126) + 1j * RNG.integers(-k, k + 1, size=126)
    z = sum(ci * b for ci, b in zip(c, bs))
    return z * scale


def frc(x):
    return Fr(int(x.real)) if abs(x.imag) == 0 else None


# PS projectors on the 126 (numerators of integer operators, with their denominators)
SR = None


def c6c(z):
    return c6(z)


def c4R(z):
    return c4su2(z, SR)


def c4L(z):
    return c4su2(z, -SR)


def P_S_num(z):           # P_S = (C6 + 9)(C6 + 8)/12
    a = c6c(z)
    return c6c(a) + 17 * a + 72 * z, 12


def P_D_num(z):           # P_Delta = -(C6 + 5)(C6 + 8) C_R / 2, C_R = (4C_R)/4 -> -(C6+5)(C6+8)(4C_R)/32
    w = c4R(z)
    a = c6c(w)
    return -(c6c(a) + 13 * a + 40 * w), 32


def P_L_num(z):           # (C6 + 5)(C6 + 8)(8 + 4C_R)/32
    w = 8 * z + c4R(z)
    a = c6c(w)
    return c6c(a) + 13 * a + 40 * w, 32


def P_15_num(z):          # -(C6 + 5)(C6 + 9)/3
    a = c6c(z)
    return -(c6c(a) + 14 * a + 45 * z), 3


def fr_vec(num, den):
    return num, den


def apply_frac(num, den):
    """return the exact vector num/den as (complex numerator, denominator) reduced only formally."""
    return num, den


def q2c(z):
    """exact Q2 of a complex128 integer vector."""
    return q2(pair(z))


# ================================================================================================ S1 and controls
def s1_construction():
    global SR
    say('\n=== S1 construction ===')
    z = rand126()
    check('S1a star^2 = -1 on Lambda^5', np.array_equal(star(star(z)), -z))
    v = RNG.integers(-3, 4, size=D) + 1j * RNG.integers(-3, 4, size=D)
    check('S1b every generator commutes with star', all(np.array_equal(actv(k, star(v)), star(actv(k, v)))
                                                       for k in range(len(GENS))))
    check('S1c D5 is a star eigenvector; the 126 is its eigenspace', CM.LAM is not None, f'eigenvalue {CM.LAM}')
    bs = basis126()
    check('S1d the 126 basis b_I lies in the star eigenspace', all(in126(b) for b in bs))
    ok = all(np.array_equal(GAM[a] @ GAM[b] + GAM[b] @ GAM[a], (2 if a == b else 0) * np.eye(32))
             for a in range(10) for b in range(10))
    check('S1e Cl(10): {G_a, G_b} = 2 delta_ab', ok)
    check('S1f charge conjugation chosen (C Gamma_I symmetric on the 16)', CM.CCAND is not None, f'C = Gamma{CM.CCAND}')
    sym1 = all(np.array_equal((CM.CG1[a])[np.ix_(SIXTEEN, SIXTEEN)], (CM.CG1[a])[np.ix_(SIXTEEN, SIXTEEN)].T)
               for a in range(10))
    asym3 = all(np.array_equal((CM.CMAT @ gprod(I))[np.ix_(SIXTEEN, SIXTEEN)],
                               -(CM.CMAT @ gprod(I))[np.ix_(SIXTEEN, SIXTEEN)].T) for I in itertools.combinations(range(10), 3))
    check('S1g C Gamma_a symmetric and C Gamma_abc antisymmetric on the 16 (16 x 16 = 10s + 120a + 126s)', sym1 and asym3)

    def rspin():
        p = np.zeros(32, complex)
        p[SIXTEEN] = RNG.integers(-2, 3, size=16) + 1j * RNG.integers(-2, 3, size=16)
        return p
    psi, chi = rspin(), rspin()
    Bpc = B(psi, chi)
    okB, okv = True, True
    vp = vbil(psi)
    for k, (a, b) in enumerate(GENS):
        G2 = GAM[a] @ GAM[b]                         # 2 x spin generator
        lhs = B(G2 @ psi, chi) + B(psi, G2 @ chi)
        okB &= np.array_equal(lhs, 2 * actv(k, Bpc))
        lv = 2 * vbil_bil(G2 @ psi, psi)
        Lv = np.zeros(10, complex)
        Lv[a] = vp[b]
        Lv[b] = -vp[a]
        okv &= np.array_equal(lv, 2 * Lv)
    check('S1h B and v are so(10)-equivariant (spin generator Gamma_a Gamma_b / 2 <-> L_ab), all 45 generators',
          okB and okv)
    check('S1i B(16, 16) lies in the 126', in126(B(psi, psi)) and in126(Bpc))
    w1 = basis_spinor(W1)
    D5B = B(w1, w1)
    ratio = D5B[np.nonzero(D5FORM)[0][0]] / D5FORM[np.nonzero(D5FORM)[0][0]]
    check('S1j D5 := B(w1, w1) is proportional to (e0+ie1)^...^(e8+ie9)', np.allclose(D5B, ratio * D5FORM),
          f'factor {ratio}')
    s_plus = np.array_equal(c4su2(D5B, 1), -8 * D5B)
    s_minus = np.array_equal(c4su2(D5B, -1), -8 * D5B)
    SR = 1 if s_plus else (-1 if s_minus else None)
    check('S1k D5 is an su(2) triplet for exactly one factor (SU(2)_R)', (s_plus != s_minus) and SR is not None,
          f'SU(2)_R = su(2)_{"+" if SR == 1 else "-"}')
    chk8 = all(slot_signs(n)[3] == slot_signs(n)[4] and np.prod(slot_signs(n)[:3]) == 1 for (_, _, n) in EIGHT_R)
    check('S1l 8_R: s3 = s4 and even colour parity, inside the 16', chk8 and all(n in SIXTEEN for (_, _, n) in EIGHT_R))
    return D5B


def vbil_bil(psi, chi):
    return np.einsum('a,Iab,b->I', psi, CM.CG1, chi)


def c1_ps(D5B):
    say('\n=== C1 the PS decomposition of the 126 ===')
    bs = basis126()
    tr = {}
    for name, f in (('(6,1,1)', P_S_num), ('Delta', P_D_num), ('L', P_L_num), ('(15,2,2)', P_15_num)):
        s = Fr(0)
        for K, b in zip(REPS0, bs):
            num, den = f(b)
            s += Fr(int(num[IDX5[K]].real), den)
        tr[name] = s
    say('   traces of the PS projectors on the 126:', {k: str(v) for k, v in tr.items()})
    z = rand126()
    nS, nD, nL, n15 = P_S_num(z)[0], P_D_num(z)[0], P_L_num(z)[0], P_15_num(z)[0]
    total = 8 * nS + 3 * nD + 3 * nL + 32 * n15
    ok_sum = np.array_equal(total, 96 * z)
    eig = {}
    for name, vv in (('(6,1,1)', nS), ('Delta', nD), ('L', nL), ('(15,2,2)', n15)):
        e6 = np.allclose(c6(vv), {'(6,1,1)': -5, 'Delta': -9, 'L': -9, '(15,2,2)': -8}[name] * vv)
        eR = np.allclose(c4R(vv), {'(6,1,1)': 0, 'Delta': -8, 'L': 0, '(15,2,2)': -3}[name] * vv)
        eL = np.allclose(c4L(vv), {'(6,1,1)': 0, 'Delta': 0, 'L': -8, '(15,2,2)': -3}[name] * vv)
        eig[name] = e6 and eR and eL
    # chirality: eigenvalues of Y = L01 + L23 + L45 on the two decuplet blocks
    Ymat = np.array([bco(actv(GIDX[(0, 1)], b) + actv(GIDX[(2, 3)], b) + actv(GIDX[(4, 5)], b)) for b in bs]).T
    chir = {}
    for name, f in (('Delta', P_D_num), ('L', P_L_num)):
        cols = np.array([bco(f(b)[0]) for b in bs]).T
        U, sv, _ = np.linalg.svd(cols)
        Q = U[:, :int((sv > 1e-9 * sv[0]).sum())]
        ev = np.sort(np.round(np.linalg.eigvals(Q.conj().T @ Ymat @ Q).imag, 6))
        vals, cnt = np.unique(ev, return_counts=True)
        chir[name] = dict(zip(vals.tolist(), cnt.tolist()))
    say('   Y = L01 + L23 + L45 eigenvalues (imaginary parts, multiplicities):', chir)
    ok_chir = chir['Delta'].get(3.0) == 3 and chir['L'].get(-3.0) == 3 and 3.0 not in chir['L'] and -3.0 not in chir['Delta']
    pd5, dden = P_D_num(D5B)
    check('C1 PS decomposition: (6,1,1) 6, decuplet with SU(2)_R triplet 30, decuplet with SU(2)_L triplet 30, (15,2,2) 60; '
          'projectors sum to 1; Casimir eigenvalues as stated; opposite SU(4) chirality of the two decuplets; D5 in the '
          'SU(2)_R decuplet',
          tr == {'(6,1,1)': 6, 'Delta': 30, 'L': 30, '(15,2,2)': 60} and ok_sum and all(eig.values()) and ok_chir
          and np.array_equal(pd5, dden * D5B),
          '(literature: 126 = (6,1,1) + (10,3,1) + (10bar,1,3) + (15,2,2), up to the 4 <-> 4bar naming)')


def k4_pure_spinor():
    say('\n=== K4 the pure-spinor identity (literature) ===')
    ok = True
    for _ in range(6):
        p = np.zeros(32, complex)
        p[SIXTEEN] = RNG.integers(-3, 4, size=16) + 1j * RNG.integers(-3, 4, size=16)
        v = vbil(p)
        ok &= (np.sum(v * v) == 0)
    prod_ok = True
    for _ in range(4):
        c = RNG.integers(-3, 4, size=4) + 1j * RNG.integers(-3, 4, size=4)
        r = RNG.integers(-3, 4, size=2) + 1j * RNG.integers(-3, 4, size=2)
        p = np.zeros(32, complex)
        for ci, cl in enumerate(CM.COL_LABELS):
            for rj, rl in enumerate(CM.R_LABELS):
                p[CM.w_index(cl, rl)] = c[ci] * r[rj]
        prod_ok &= not np.any(vbil(p))
    ent = basis_spinor(W1) + basis_spinor(W2)
    check('K4 sum_a v_a(psi)^2 = 0 for every psi in 16 (exact); on 8_R, v = 0 for products and v != 0 for entangled h',
          ok and prod_ok and np.any(vbil(ent)))


def k2_end16():
    say('\n=== K2 the record\'s known limit: ITER_05 F1 End(16) shares ===')
    G2 = [GAM[a] @ GAM[b] for a, b in itertools.combinations(range(10), 2)]
    G4 = [gprod(I) for I in itertools.combinations(range(10), 4)]
    ok = True
    rows = []
    for x, y in ((1, 0), (1, 1), (2, 1), (3, 1), (3, 2)):
        psi = x * basis_spinor(W1) + y * basis_spinor(W2)
        n2 = int(round(np.vdot(psi, psi).real))
        s45 = sum(abs(np.vdot(psi, g @ psi)) ** 2 for g in G2)
        s210 = sum(abs(np.vdot(psi, g @ psi)) ** 2 for g in G4)
        s45, s210 = Fr(int(round(s45))), Fr(int(round(s210)))
        delta = Fr(x * x * y * y, (x * x + y * y) ** 2)
        p1, p45, p210 = Fr(1, 16), s45 / (16 * n2 * n2), s210 / (16 * n2 * n2)
        ok &= (p45 == Fr(5, 16) - delta) and (p210 == Fr(10, 16) + delta) and (p1 + p45 + p210 == 1)
        rows.append((x, y, str(delta), str(p45), str(p210)))
    say('   (x, y, delta, |P45 X|^2, |P210 X|^2):', rows)
    check('K2 |P1 X|^2 = 1/16, |P45 X|^2 = 5/16 - delta, |P210 X|^2 = 10/16 + delta (exact)', ok)


def s2_counts():
    say('\n=== S2 counts (characters) and explicit ranks ===')
    out = CH.run_counts(say)
    RESULTS['counts'] = {k: (v if isinstance(v, int) else str(v)) for k, v in out.items() if k != 'weights126'}
    dims = lambda dec: sorted((d, c) for (_, c, d) in dec)
    ok_dec = (dims(out['dec_sym2_126']) == [(54, 1), (1050, 1), (2772, 1), (4125, 1)]
              and dims(out['dec_126x126b']) == [(1, 1), (45, 1), (210, 1), (770, 1), (5940, 1), (8910, 1)])
    check('C2a Sym2(126) = 54 + 1050 + 2772 + 4125 and 126 x 126bar = 1 + 45 + 210 + 770 + 5940 + 8910 (characters)',
          ok_dec and out['126_is_irrep'])
    check('C2b invariant counts: (2,2) 4, holomorphic quartic 1, (3,1) 0, cubic 0 (literature BDM 2012: '
          'lambda0, lambda2, lambda4, lambda4\' real, eta2 complex)',
          out['n22'] == 4 and out['n40'] == 1 and out['n31'] == 0 and out['n30'] == 0 and out['n21'] == 0)
    check('C2c Phi couplings (Phi in 1 + 54): cubic 1 Hermitian + 1 holomorphic; quartic 3 Hermitian + 2 holomorphic; '
          'the 54 is absent from 126 x 126bar',
          out['phi_cubic_herm'] == 1 and out['phi_cubic_hol'] == 1 and out['phi_quart_herm'] == 3
          and out['phi_quart_hol'] == 2 and out['mult54_ph'] == 0 and out['mult54_pp'] == 1)
    s4 = dims(out['dec_sym4_16'])
    say('   Sym4(16) contains the 4125:', any(d == 4125 for d, _ in s4), '; the singlet:', any(d == 1 for d, _ in s4))
    # weights of the 126 from the construction
    bs = basis126()
    Hs = [np.array([bco(actv(GIDX[(2 * k, 2 * k + 1)], b)) for b in bs]).T for k in range(5)]
    tvec = [1, 7, 49, 343, 2401]
    Mt = sum(t * Hm for t, Hm in zip(tvec, Hs))
    ev = np.linalg.eigvals(Mt).imag
    decoded = []
    for x in ev:
        best = None
        for mu in itertools.product((-1, 0, 1), repeat=5):
            if abs(sum(t * m for t, m in zip(tvec, mu)) - x) < 1e-6:
                best = mu
        decoded.append(best)
    from collections import Counter
    cw = Counter(tuple(2 * m for m in mu) for mu in decoded if mu is not None)
    check('C2d the weights of the constructed 126 equal the character of the 126 (multiset)',
          None not in decoded and dict(cw) == out['weights126'])
    # explicit ranks and the Fierz matrix
    Jrows, Krows, ok_sum, ok_pos = [], [], True, True
    for _ in range(12):
        sig = pair(rand126(k=1))
        J, Q = J_of(sig)
        K, _ = K_of(sig)
        Jrows.append([J[R] for R in RS])
        Krows.append([K[R] for R in RPS])
        ok_sum &= (sum(J.values()) == Q * Q) and (sum(K.values()) == Q * Q)
        ok_pos &= all(v >= 0 for v in J.values()) and all(v >= 0 for v in K.values())
    Jm, Km = sp.Matrix(Jrows), sp.Matrix(Krows)
    rkJ, rkK, rkJK = Jm.rank(), Km.rank(), Jm.row_join(Km).rank()
    check('C2e explicit ranks at 12 random points: {J_R} 4, {K_R\'} 4, union 4', (rkJ, rkK, rkJK) == (4, 4, 4),
          f'({rkJ}, {rkK}, {rkJK})')
    check('C4a sum_R J_R = Q2^2, sum_R\' K_R\' = Q2^2, all J_R, K_R\' >= 0 (12 points)', ok_sum and ok_pos)
    Fm = (Jm.T * Jm).inv() * Jm.T * Km
    check('C4b the Fierz matrix K = J F is exact at all 12 points', Jm * Fm == Km)
    say('   Fierz matrix F (rows J_54, J_1050, J_4125, J_2772; columns K_1, K_45, K_210, K_770, K_5940, K_8910):')
    for i, R in enumerate(RS):
        say(f'      J_{R:5s}: ' + ', '.join(str(Fm[i, j]) for j in range(6)))
    RESULTS['fierz'] = [[str(Fm[i, j]) for j in range(6)] for i in range(4)]
    # holomorphic candidates (contractions as matrix products; exact: integer entries far below 2^53)
    cand = []
    for _ in range(6):
        T = antisym(rand126(k=1))
        X4 = hol_pair(T, T)
        Y1 = T.reshape(10 ** 4, 10).T @ T.reshape(10 ** 4, 10)
        Y2 = T.reshape(10 ** 3, 10 ** 2).T @ T.reshape(10 ** 3, 10 ** 2)
        Y3 = T.reshape(10 ** 2, 10 ** 3).T @ T.reshape(10 ** 2, 10 ** 3)
        vals = [np.sum(X4 * X4), np.sum(Y3 * Y3), np.sum(Y2 * Y2), np.sum(Y1 * Y1)]
        cand.append([sp.Integer(int(round(v.real))) + sp.I * sp.Integer(int(round(v.imag))) for v in vals])
    Cm = sp.Matrix(cand)
    rkh = Cm.rank()
    nz = any(x != 0 for x in Cm)
    check('C2f the four holomorphic self-contractions of (Sigma Sigma) have rank 1 (one holomorphic quartic, I4)',
          rkh == 1 and nz, f'rank {rkh}')
    return Fm


def hol_pair(T1, T2):
    """(Sigma1 Sigma2)_ab = sum_{c<d<e<f} T1_acdef T2_bcdef (holomorphic, no conjugation)."""
    return (T1.reshape(10, 10 ** 4) @ T2.reshape(10, 10 ** 4).T) / 24


def her_M(ph, T1, T2):
    """M_bd = sum_a ph_a sum_{m<n<o} conj(T1_abmno) T2_admno."""
    out = np.zeros((10, 10), complex)
    for a in range(10):
        if ph[a] != 0:
            out += ph[a] * (T1[a].reshape(10, 1000).conj() @ T2[a].reshape(10, 1000).T)
    return out / 6


def sym(X):
    return (X + X.T) / 2


def antisym(z):
    T = np.zeros((10,) * 5, complex)
    for i, I in enumerate(SUB5):
        if z[i] == 0:
            continue
        for p in itertools.permutations(range(5)):
            idx = tuple(I[q] for q in p)
            T[idx] = CM.psign(list(p)) * z[i]
    return T


def k3_vectors():
    say('\n=== K3 the record\'s compact J-vectors (ITER_03) ===')
    dz = [e(0) + 1j * e(1), e(2) + 1j * e(3), e(4) + 1j * e(5)]
    dec = form_from_vectors(dz + [e(6), e(7)]) + form_from_vectors(dz + [e(8), e(9)])
    plane = form_from_vectors([e(1), e(2), e(3), e(4), e(5)])
    vvol = form_from_vectors([e(0), e(6), e(7), e(8), e(9)])
    sext = [w for w in (plane + 1j * vvol, plane - 1j * vvol, plane + vvol, plane - vvol) if in126(w)]
    rows, ok = [], True
    exp = {'D5': [0, 0, 0, 1], 'S-invertible decuplet': [0, 0, Fr(1, 3), Fr(2, 3)],
           'real sextet': [Fr(1, 14), 0, Fr(25, 42), Fr(1, 3)]}
    for name, w in (('D5', D5FORM), ('S-invertible decuplet', dec), ('real sextet', sext[0] if sext else None)):
        if w is None or not in126(w):
            ok = False
            say(f'   {name}: not in the 126')
            continue
        J, Q = J_of(pair(w))
        jv = [J[R] / (Q * Q) for R in RS]
        rows.append((name, [str(x) for x in jv]))
        ok &= jv == [Fr(x) for x in exp[name]]
    say('   J_R/Q2^2 (54, 1050, 4125, 2772):', rows)
    check('K3 J-vectors: D5 (0,0,0,1); S-invertible decuplet (0,0,1/3,2/3); real sextet (1/14,0,25/42,1/3)', ok)


def s3_arena(D5B):
    say('\n=== S3 the arena and c_S ===')
    ws = [basis_spinor(n) for (_, _, n) in EIGHT_R]
    pairs = [(i, j) for i in range(8) for j in range(i, 8)]
    Bij = {(i, j): B(ws[i], ws[j]) for (i, j) in pairs}
    okLP = all(not np.any(P_L_num(v)[0]) and not np.any(P_15_num(v)[0]) for v in Bij.values())
    rk = np.linalg.matrix_rank(np.array([bco(v) for v in Bij.values()]))
    Sparts = [P_S_num(v)[0] for v in Bij.values()]
    Dparts = [P_D_num(v)[0] for v in Bij.values()]
    rkS = np.linalg.matrix_rank(np.array([bco(v) for v in Sparts]))
    rkD = np.linalg.matrix_rank(np.array([bco(v) for v in Dparts]))
    check('S3a B(Sym2(8_R)) is the arena: rank 36, Delta-part rank 30, S-part rank 6, no (10bar,3,1) or (15,2,2) part',
          okLP and rk == 36 and rkS == 6 and rkD == 30, f'ranks {rk}, {rkD}, {rkS}')
    # c_S from H = w_a w_b^T + w_b w_a^T, a = (c1, r1), b = (c2, r2)
    ia = [k for k, (c, r, n) in enumerate(EIGHT_R) if n == W1][0]
    ib = [k for k, (c, r, n) in enumerate(EIGHT_R) if n == W2][0]
    H = np.zeros((8, 8), complex)
    H[ia, ib] = H[ib, ia] = 1
    HS, HD = split_H(H)
    nS, nD = Fr(int(round(np.sum(abs(HS) ** 2) * 4)), 4), Fr(int(round(np.sum(abs(HD) ** 2) * 4)), 4)
    BH = BofH(H, ws)
    BS = BofH(HS, ws)
    BD = BofH(HD, ws)
    numS, dS = P_S_num(BH)
    okBS = np.allclose(BS * dS, numS)
    cS = (Fr(q2c(BS * 2), 4) / nS) / (Fr(q2c(BD * 2), 4) / nD)
    check('S3b B(H_S) = P_S B(H) (B is PS-equivariant)', okBS)
    say(f'   ||H_S||^2 = {nS}, ||H_Delta||^2 = {nD}; Q2(B(H_S)) = {Fr(q2c(BS * 2), 4)}, Q2(B(H_Delta)) = '
        f'{Fr(q2c(BD * 2), 4)}; c_S = {cS}')
    # the record's ||S||^2 = delta on the orbit, |h| = 1, at x = y
    h = np.zeros(8, complex)
    h[ia], h[ib] = 1, 1
    Hh = np.outer(h, h)
    S_, D_ = split_H(Hh)
    check('S3c the record\'s normalisation: ||S(h h^T)||^2 / t = delta = 1/4 at x = y',
          abs(np.sum(abs(S_) ** 2) / np.sum(abs(Hh) ** 2) - 0.25) < 1e-15)
    RESULTS['c_S'] = str(cS)
    return ws, Bij, cS


def split_H(H):
    """the (6,1,1) part S_{Ia,Jb} = (H_{Ia,Jb} - H_{Ib,Ja})/2 and Delta = H - S, in the 8_R product basis."""
    lab = [(c, r) for (c, r, n) in EIGHT_R]
    pos = {l: k for k, l in enumerate(lab)}
    S = np.zeros_like(H)
    for i, (c, r) in enumerate(lab):
        for j, (c2, r2) in enumerate(lab):
            S[i, j] = (H[i, j] - H[pos[(c, r2)], pos[(c2, r)]]) / 2
    return S, H - S


def BofH(H, ws):
    out = np.zeros(D, complex)
    for i in range(8):
        for j in range(8):
            if H[i, j] != 0:
                out = out + H[i, j] * B(ws[i], ws[j])
    return out


# ================================================================================================ S4 the orbit functions
PTS = [(1, 0), (1, 1), (2, 1), (3, 1), (3, 2), (5, 2)]


def orbit_vectors(x, y, Bij11, Bij12, Bij22):
    """12 A and 12 S' as complex128 integer Lambda^5 vectors."""
    St, dS = P_S_num(Bij12)
    assert dS == 12
    Dt = 12 * Bij12 - St
    A12 = 12 * x * x * Bij11 + 2 * x * y * Dt + 12 * y * y * Bij22
    S12 = 2 * x * y * St
    return A12, S12


def fit3(vals):
    """fit f(x, y) = al s^4 + be s^2 p + ga p^2 from PTS[0:3], check at the rest; vals are Fractions."""
    rows = []
    for (x, y) in PTS:
        s, p = x * x + y * y, x * x * y * y
        rows.append((s ** 4, s * s * p, p * p))
    Mx = sp.Matrix([list(r) for r in rows[:3]])
    sol = Mx.LUsolve(sp.Matrix([sp.Rational(v.numerator, v.denominator) for v in vals[:3]]))
    ok = all(sum(sol[k] * rows[i][k] for k in range(3)) == sp.Rational(vals[i].numerator, vals[i].denominator)
             for i in range(len(PTS)))
    return sol, ok


def fit2(vals):
    """fit f = al s^2 + be p."""
    rows = [((x * x + y * y) ** 2, x * x * y * y) for (x, y) in PTS]
    Mx = sp.Matrix([list(r) for r in rows[:2]])
    sol = Mx.LUsolve(sp.Matrix([sp.Rational(v.numerator, v.denominator) for v in vals[:2]]))
    ok = all(sum(sol[k] * rows[i][k] for k in range(2)) == sp.Rational(vals[i].numerator, vals[i].denominator)
             for i in range(len(PTS)))
    return sol, ok


def s4_orbit(ws, Bij, cS, Fm):
    say('\n=== S4 the orbit functions (exact, all zeta at once) ===')
    i1 = [k for k, (c, r, n) in enumerate(EIGHT_R) if n == W1][0]
    i2 = [k for k, (c, r, n) in enumerate(EIGHT_R) if n == W2][0]
    key = lambda i, j: (min(i, j), max(i, j))
    B11, B12, B22 = Bij[key(i1, i1)], Bij[key(i1, i2)], Bij[key(i2, i2)]
    check('S4a B11 and B22 lie in the Delta block (no sextet part)', not np.any(P_S_num(B11)[0])
          and not np.any(P_S_num(B22)[0]))
    data = {R: {(k, l): [] for k in range(3) for l in range(3)} for R in RS}
    QA, QS = [], []
    hol_ok, hol_sing_ok = True, True
    t0 = time.time()
    for (x, y) in PTS:
        A12, S12 = orbit_vectors(x, y, B11, B12, B22)
        a, s = pair(A12), pair(S12)
        Vs = [outer(a, a), CM.addc((1, outer(a, s)), (1, outer(s, a))), outer(s, s)]
        masks = [(V[0] != 0) | (V[1] != 0) for V in Vs]
        pws = [powers(V, 3) for V in Vs]
        for k in range(3):
            for l in range(3):
                bv = bil(Vs[k], pws[l], LAG_SYM2, masks[k])
                for R in RS:
                    data[R][(k, l)].append(bv[R])
        QA.append(Fr(q2(a)))
        QS.append(Fr(q2(s)))
        # holomorphic: (Sigma Sigma)_ab pieces, their PS-singlet part and I4
        TA, TS = antisym(A12), antisym(S12)
        XAA, XAS, XSS = hol_pair(TA, TA), hol_pair(TA, TS), hol_pair(TS, TS)
        for X in (XAA, XAS, XSS):
            hol_sing_ok &= abs(np.trace(X[:6, :6])) == 0 and abs(np.trace(X)) == 0
        # exact Python-int sums for the I4 coefficients
        def osum(P, Q):
            tot_r, tot_i = 0, 0
            for z1, z2 in zip(P.ravel(), Q.ravel()):
                r1, i1_ = int(round(z1.real)), int(round(z1.imag))
                r2, i2_ = int(round(z2.real)), int(round(z2.imag))
                tot_r += r1 * r2 - i1_ * i2_
                tot_i += r1 * i2_ + i1_ * r2
            return tot_r, tot_i
        coeffs = [osum(XAA, XAA), osum(XAA, XAS), osum(XAS, XAS), osum(XAA, XSS), osum(XAS, XSS), osum(XSS, XSS)]
        hol_ok &= all(c == (0, 0) for c in coeffs)
    say(f'   orbit Casimir work done ({time.time() - t0:.0f} s)')
    check('S4b on the orbit the holomorphic PS-singlet source (trace of (Sigma Sigma) over V+) vanishes, every zeta piece',
          hol_sing_ok)
    check('S4c on the orbit the holomorphic quartic I4 vanishes identically (every zeta coefficient)', hol_ok)
    # fits
    fits = {R: {} for R in RS}
    ok_fit = True
    for R in RS:
        for kl in data[R]:
            re = [v[0] for v in data[R][kl]]
            im = [v[1] for v in data[R][kl]]
            sre, o1 = fit3(re)
            sim, o2 = fit3(im)
            ok_fit &= o1 and o2
            fits[R][kl] = (sre, sim)
    fA, oA = fit2(QA)
    fS, oS = fit2(QS)
    check('S4d every coefficient M^R_kl(x, y) is a s^4 + b s^2 p + c p^2 (PS invariance; exact at 6 points); '
          'Q2 parts a s^2 + b p', ok_fit and oA and oS)
    # symbolic functions of delta (s = 1, p = delta) and zeta
    dl = DL
    lam = {R: sp.Symbol(f'lam_{R}') for R in RS}

    def Mfun(R, kl):
        sre, sim = fits[R][kl]
        return (sre[0] + sre[1] * dl + sre[2] * dl ** 2) + sp.I * (sim[0] + sim[1] * dl + sim[2] * dl ** 2)

    def Jfun(R, z):
        zc = sp.conjugate(z)
        return sp.expand(sum(zc ** k * z ** l * Mfun(R, (k, l)) for k in range(3) for l in range(3)))
    QA_f = fA[0] + fA[1] * dl
    QS_f = fS[1] * dl
    # check that QS has no s^2 term and is the sextet (fit2 s^2 coefficient)
    check('S4e the sextet part of Q2 vanishes at delta = 0', fS[0] == 0)
    cS_sym = sp.Rational(cS.numerator, cS.denominator)
    zetas = {'1': sp.Integer(1), 'can': 1 / sp.sqrt(cS_sym), 'Yuk': 1 / cS_sym}
    res = {'QA': QA_f, 'QS': QS_f}
    okq = all(sp.simplify((QA_f + zv ** 2 * QS_f) / QA_f.subs(dl, 0) - (1 + (zv ** 2 * cS_sym - 1) * dl)) == 0
              for zv in zetas.values())
    check('S4h Q2 on the orbit at fixed t: Q2(delta)/Q2(0) = 1 + (zeta^2 c_S - 1) delta, for every zeta', okq)
    for zn, zv in zetas.items():
        Q2f = sp.simplify(QA_f + zv ** 2 * QS_f)
        J = {R: sp.simplify(Jfun(R, zv)) for R in RS}
        okreal = all(sp.simplify(sp.im(J[R])) == 0 for R in RS)
        Jsum = sp.simplify(sum(J.values()) - Q2f ** 2)
        F = sum(lam[R] * J[R] for R in RS) / Q2f ** 2
        etaQ = sp.simplify(sp.diff(F, dl).subs(dl, 0))
        etat = sp.simplify((sp.diff(sum(lam[R] * J[R] for R in RS), dl).subs(dl, 0)) / Q2f.subs(dl, 0) ** 2)
        sec = sp.simplify(sp.diff(F, dl, 2).subs(dl, 0) / 2)
        dFE = sp.simplify(F.subs(dl, sp.Rational(1, 4)) - F.subs(dl, 0))
        jfun = {R: sp.factor(sp.simplify(J[R] / Q2f ** 2)) for R in RS}
        cQ = {R: sp.simplify(sp.diff(etaQ, lam[R])) for R in RS}
        ct = {R: sp.simplify(sp.diff(etat, lam[R])) for R in RS}
        c2 = {R: sp.simplify(sp.diff(sec, lam[R])) for R in RS}
        cE = {R: sp.simplify(sp.diff(dFE, lam[R])) for R in RS}
        res[zn] = dict(zeta=zv, Q2=Q2f, j=jfun, etaQ=cQ, etat=ct, sec=c2, dFE=cE, real=okreal, sum=Jsum)
        say(f'\n   zeta = {zn} ({zv}):  Q2(delta) / Q2(0) = {sp.simplify(Q2f / Q2f.subs(dl, 0))}')
        for R in RS:
            say(f'      j_{R}(delta) = {jfun[R]}')
        say('      eta_eff (convention Q) = ' + ' + '.join(f'({cQ[R]}) lam_{R}' for R in RS))
        say('      eta_eff (convention t) = ' + ' + '.join(f'({ct[R]}) lam_{R}' for R in RS))
        say('      delta^2 coefficient    = ' + ' + '.join(f'({c2[R]}) lam_{R}' for R in RS))
        say('      F(E) - F(D5)           = ' + ' + '.join(f'({cE[R]}) lam_{R}' for R in RS))
        check(f'S4f zeta = {zn}: J_R real, sum_R J_R = Q2^2, and eta_eff coefficients sum to 0 (K1 uniform limit)',
              okreal and Jsum == 0 and sp.simplify(sum(cQ.values())) == 0)
        # the ph-channel (single channel) values
        etaK = {}
        for j, Rp in enumerate(RPS):
            etaK[Rp] = sp.simplify(sum(Fm[i, j] * cQ[R] for i, R in enumerate(RS)))
        res[zn]['etaK'] = etaK
        say('      eta_eff of each ph channel K_R\' alone: ' + ', '.join(f'{Rp}: {etaK[Rp]}' for Rp in RPS))
    # phase scan at |zeta| = zeta_can
    say('\n   phase of zeta at |zeta| = zeta_can (convention Q coefficients of lam_54, lam_1050, lam_4125, lam_2772):')
    zc = zetas['can']
    phase_rows = []
    for nm, u in (('0', 1), ('pi/2', sp.I), ('pi', -1), ('3pi/2', -sp.I)):
        zv = zc * u
        Q2f = sp.simplify(QA_f + sp.Abs(zv) ** 2 * QS_f)
        J = {R: sp.simplify(Jfun(R, zv)) for R in RS}
        F = sum(lam[R] * J[R] for R in RS) / Q2f ** 2
        etaQ = sp.simplify(sp.diff(F, dl).subs(dl, 0))
        cQ = [sp.simplify(sp.diff(etaQ, lam[R])) for R in RS]
        phase_rows.append((nm, cQ))
        say(f'      arg zeta = {nm}: ' + ', '.join(str(c) for c in cQ))
    res['phase'] = phase_rows
    # PS invariance at a non-Schmidt rank-one h (zeta = 1)
    hvec = RNG.integers(-2, 3, size=8) + 1j * RNG.integers(-2, 3, size=8)
    psi = sum(hv * ws[k] for k, hv in enumerate(hvec))
    sig = B(psi, psi)
    Jh, Qh = J_of(pair(sig))
    hm = np.zeros((4, 2), complex)
    for k, (c, r, n) in enumerate(EIGHT_R):
        hm[CM.COL_LABELS.index(c), CM.R_LABELS.index(r)] = hvec[k]
    s_val = Fr(int(round(np.sum(abs(hvec) ** 2))))
    G = hm.conj().T @ hm
    p_val = Fr(int(round((G[0, 0] * G[1, 1] - G[0, 1] * G[1, 0]).real)))
    okps = True
    for R in RS:
        tot = 0
        for k in range(3):
            for l in range(3):
                sre, sim = fits[R][(k, l)]
                tot += (sre[0] * s_val ** 4 + sre[1] * s_val ** 2 * p_val + sre[2] * p_val ** 2)
        okps &= sp.simplify(sp.Rational(Jh[R].numerator, Jh[R].denominator) * 12 ** 4 - tot) == 0
    check('S4g PS invariance: J_R at a random non-Schmidt rank-one h equals the fit at (s, p) = (|h|^2, det h^+h)', okps)
    RESULTS['S4'] = {zn: {k: ({R: str(v) for R, v in res[zn][k].items()} if isinstance(res[zn][k], dict) else str(res[zn][k]))
                          for k in ('etaQ', 'etat', 'sec', 'dFE', 'etaK')} for zn in zetas}
    return res, zetas, (B11, B12, B22)


# ================================================================================================ S5 the Hessian at D5
def s5_hessian(D5B, ws, Bij, res, zetas):
    say('\n=== S5 the Hessian at D5 (exact) ===')
    bs = basis126()
    d5 = pair(D5B)
    bp = [pair(b) for b in bs]
    t0 = time.time()
    # sparse structure of L_J
    Ls = []
    for J in range(126):
        L = CM.addc((1, outer(d5, bp[J])), (1, outer(bp[J], d5)))
        mask = (L[0] != 0) | (L[1] != 0)
        idx = np.nonzero(mask)
        Ls.append((idx, L[0][idx], L[1][idx]))
    Mr = [np.zeros((126, 126), dtype=object) for _ in range(4)]
    Mi = [np.zeros((126, 126), dtype=object) for _ in range(4)]
    for K in range(126):
        LK = CM.addc((1, outer(d5, bp[K])), (1, outer(bp[K], d5)))
        pw = powers(LK, 3)
        for m in range(4):
            Pr, Pi = pw[m]
            assert int(np.abs(Pr).max()) < 2 ** 40 and int(np.abs(Pi).max()) < 2 ** 40
            for J in range(126):
                idx, lr, li = Ls[J]
                xr, xi = Pr[idx], Pi[idx]
                Mr[m][J, K] = int(np.dot(lr, xr) + np.dot(li, xi))
                Mi[m][J, K] = int(np.dot(lr, xi) - np.dot(li, xr))
    say(f'   moment matrices built ({time.time() - t0:.0f} s)')
    Hc = {}
    for R in ['54', '1050', '4125']:
        Hr = sum((Mr[m] * LAG_SYM2[R][m] for m in range(4)), np.zeros((126, 126), dtype=object))
        Hi = sum((Mi[m] * LAG_SYM2[R][m] for m in range(4)), np.zeros((126, 126), dtype=object))
        Hc[R] = (Hr, Hi)
    kers, psd = {}, True
    for R in ['54', '1050', '4125']:
        Hf = np.array(Hc[R][0], dtype=float) + 1j * np.array(Hc[R][1], dtype=float)
        ev = np.linalg.eigvalsh((Hf + Hf.conj().T) / 2)
        tol = 1e-9 * np.abs(ev).max()
        kers[R] = int((np.abs(ev) <= tol).sum())
        psd &= ev.min() > -tol
    say('   full-126 kernel dimensions (complex):', kers)
    check('K3b full-126 Hessian kernels 111 (54), 61 (1050), 16 (4125), as in ITER_03\'s compact control; all PSD',
          kers == {'54': 111, '1050': 61, '4125': 16} and psd)

    def hform(R, u, v):
        """exact u^+ H_R v for b-coordinate vectors u, v given as lists of complex Fractions (re, im)."""
        Hr, Hi = Hc[R]
        re, im = Fr(0), Fr(0)
        for J in range(126):
            ur, ui = u[J]
            if ur == 0 and ui == 0:
                continue
            for K in range(126):
                vr, vi = v[K]
                if vr == 0 and vi == 0:
                    continue
                hr, hi = Hr[J, K], Hi[J, K]
                # conj(u) H v
                ar, ai = ur * hr + ui * hi, ur * hi - ui * hr
                re += ar * vr - ai * vi
                im += ar * vi + ai * vr
        return re, im

    def bvec(z, den=1):
        c = bco(z)
        return [(Fr(int(round(x.real)), den), Fr(int(round(x.imag)), den)) for x in c]
    # gauge and radial directions: B(w1, w_j) with c = c1 or r = r1
    i1 = [k for k, (c, r, n) in enumerate(EIGHT_R) if n == W1][0]
    c1, r1 = EIGHT_R[i1][0], EIGHT_R[i1][1]
    gauge = [k for k, (c, r, n) in enumerate(EIGHT_R) if c == c1 or r == r1]
    ent = [k for k, (c, r, n) in enumerate(EIGHT_R) if c != c1 and r != r1]
    okg = True
    for k in gauge:
        t = bvec(B(ws[i1], ws[k]))
        for R in ['54', '1050', '4125']:
            okg &= hform(R, t, t) == (0, 0)
    check('S5a every h_R vanishes on the PS-orbit tangent (5 complex gauge and radial directions)', okg and len(gauge) == 5)
    abc = {}
    for k in ent:
        z = B(ws[i1], ws[k])
        nS, dS = P_S_num(z)
        nD, dD = P_D_num(z)
        u, s = bvec(nD, dD), bvec(nS, dS)
        abc[k] = {R: (hform(R, u, u), hform(R, u, s), hform(R, s, s)) for R in ['54', '1050', '4125']}
    same = all(abc[k] == abc[ent[0]] for k in ent)
    check('S5b the three entangling directions give the same Hessian entries (PS symmetry)', same)
    k0 = [k for k in ent if EIGHT_R[k][2] == W2][0]
    say('   entangling direction, Hessian entries (a_R = h(u,u), b_R = h(u,s), c_R = h(s,s)):')
    for R in ['54', '1050', '4125']:
        a_, b_, c_ = abc[k0][R]
        say(f'      R = {R}: a = {a_[0]}, b = {b_[0]} + i {b_[1]}, c = {c_[0]}')
    Qd = Fr(q2(d5))
    lam = {R: sp.Symbol(f'lam_{R}') for R in RS}
    okeq = True
    for zn, zv in zetas.items():
        hR = {}
        for R in ['54', '1050', '4125']:
            a_, b_, c_ = abc[k0][R]
            br = sp.Rational(b_[0].numerator, b_[0].denominator) + sp.I * sp.Rational(b_[1].numerator, b_[1].denominator)
            hR[R] = sp.simplify(sp.Rational(a_[0].numerator, a_[0].denominator)
                                + 2 * sp.re(zv * br) + zv ** 2 * sp.Rational(c_[0].numerator, c_[0].denominator))
        etaH = sum(4 * (lam[R] - lam['2772']) * hR[R] for R in ['54', '1050', '4125']) / sp.Rational(Qd.numerator, Qd.denominator) ** 2
        cH = {R: sp.simplify(sp.diff(etaH, lam[R])) for R in RS}
        eq = all(sp.simplify(cH[R] - res[zn]['etaQ'][R]) == 0 for R in RS)
        okeq &= eq
        say(f'   zeta = {zn}: eta_eff from the Hessian = ' + ' + '.join(f'({cH[R]}) lam_{R}' for R in RS))
    check('C4c eta_eff from the Hessian equals eta_eff from the orbit fit, for every zeta', okeq)
    return Hc, abc, Qd, gauge, ent, bvec, hform


# ================================================================================================ S6 the 54 at matching
def phi_weights(a, b):
    return [a] * 6 + [-b] * 4


def src_singlet(z, a, b):
    """the H3 singlet sources dH3/ds_k at Phi0 = diag(a 1_6, -b 1_4), k = 1 (E6), 2 (E4), as exact integers
    (z a complex128 integer Lambda^5 vector): sum_I |z_I|^2 * 2 * (sum_I phi)(sum_I E) - 2 sum_I phi E."""
    ph = phi_weights(a, b)
    out = [0, 0]
    for i, I in enumerate(SUB5):
        w = z[i]
        if w == 0:
            continue
        m = int(round(abs(w) ** 2))
        sphi = sum(ph[t] for t in I)
        for k, E in enumerate(([1] * 6 + [0] * 4, [0] * 6 + [1] * 4)):
            sE = sum(E[t] for t in I)
            sPE = sum(ph[t] * E[t] for t in I)
            out[k] += m * (2 * sphi * sE - 2 * sPE)
    return out


def h3_vev(z, a, b):
    ph = phi_weights(a, b)
    tot = 0
    for i, I in enumerate(SUB5):
        w = z[i]
        if w == 0:
            continue
        m = int(round(abs(w) ** 2))
        sphi = sum(ph[t] for t in I)
        tot += m * (sphi * sphi - sum(ph[t] ** 2 for t in I))
    return tot


def s6_threshold(ws, Bij, cS, B3, zetas):
    say('\n=== S6 the 54 at the matching scale ===')
    B11, B12, B22 = B3
    # (a) block weights of the singlet sources, linear in (a, b)
    blocks = {'Delta': P_D_num, 'S': P_S_num, 'L': P_L_num, '15': P_15_num}
    wts, ok_const = {}, True
    for nm, f in blocks.items():
        vals = []
        for _ in range(2):
            num, den = f(rand126(k=1))
            v = num
            Q = q2c(v)
            ws_ab = []
            for (a, b) in ((1, 0), (0, 1)):
                s1, s2 = src_singlet(v, a, b)
                ws_ab.append((Fr(s1, Q), Fr(s2, Q)))
            vals.append(ws_ab)
        ok_const &= vals[0] == vals[1]
        wts[nm] = vals[0]
    # cross terms between blocks vanish
    vD, vS = P_D_num(rand126(k=1))[0], P_S_num(rand126(k=1))[0]
    cross_ok = all(np.array(src_singlet(vD + vS, a, b)) .tolist() == (np.array(src_singlet(vD, a, b))
                   + np.array(src_singlet(vS, a, b))).tolist() for (a, b) in ((1, 0), (0, 1), (2, 3)))
    say('   singlet-source weights per block, (dH3/ds1, dH3/ds2)/Q2 at (a,b) = (1,0) and (0,1):')
    for nm in blocks:
        say(f'      {nm:6s}: ' + ', '.join(f'({str(x)}, {str(y)})' for (x, y) in wts[nm]))
    check('S6a the singlet sources are block-diagonal with one weight per PS block (constant within blocks; no cross terms)',
          ok_const and cross_ok)
    # cross-check with the general contraction: d/ds H3(Phi0 + s E6) = 2 sum_bd (E6)_bd Re M_bd + (Phi0 <-> E6 term)
    z = P_D_num(rand126(k=1))[0] + P_S_num(rand126(k=1))[0]
    T = antisym(z)
    ph = np.array(phi_weights(1, 1), dtype=float)
    E6v = np.array([1.0] * 6 + [0.0] * 4)
    M1 = her_M(ph, T, T)            # sum_a phi0_a N_ab,ad
    M2 = her_M(E6v, T, T)           # sum_a E6_a N_ab,ad
    J6 = np.sum(np.diag(E6v) * M1.real) + np.sum(np.diag(ph) * M2.real)
    check('S6a\' the diagonal source formula agrees with the general contraction H3 = Phi_ac Phi_bd N_ab,cd',
          abs(J6 - src_singlet(z, 1, 1)[0]) < 1e-6 * max(1, abs(J6)))
    # (b) the quadratic splitting from g4 H3(Phi0): block weights quadratic in (a, b)
    quad = {}
    for nm, f in blocks.items():
        v = f(rand126(k=1))[0]
        Q = q2c(v)
        quad[nm] = [Fr(h3_vev(v, a, b), Q) for (a, b) in ((1, 0), (0, 1), (1, 1))]
    a_, b_ = sp.symbols('a b', positive=True)
    qf = {nm: sp.expand(sp.Rational(q[0].numerator, q[0].denominator) * a_ ** 2
                        + sp.Rational(q[1].numerator, q[1].denominator) * b_ ** 2
                        + (sp.Rational((q[2] - q[0] - q[1]).numerator, (q[2] - q[0] - q[1]).denominator)) * a_ * b_)
          for nm, q in quad.items()}
    split = sp.factor(qf['S'] - qf['Delta'])
    say('   H3(Phi0) per block (/Q2):', {k: str(v) for k, v in qf.items()})
    say(f'   quadratic splitting m^2_S - m^2_Delta = g4 x ({split})')
    RESULTS['quad_split'] = str(split)
    # (c) orders on the orbit of the (20',1,1) and (1,3,3) sources
    i1 = [k for k, (c, r, n) in enumerate(EIGHT_R) if n == W1][0]
    i2 = [k for k, (c, r, n) in enumerate(EIGHT_R) if n == W2][0]
    ok20, ok133 = True, True
    ref = {}
    for (x, y) in PTS:
        A12, S12 = orbit_vectors(x, y, B11, B12, B22)
        TA, TS = antisym(A12), antisym(S12)
        pieces = {}
        for nm, (P1, P2) in {'AA': (TA, TA), 'AS': (TA, TS), 'SS': (TS, TS)}.items():
            pieces['hol' + nm] = sym(hol_pair(P1, P2))
        for nm, (P1, P2) in {'AA': (TA, TA), 'AS': (TA, TS), 'SA': (TS, TA), 'SS': (TS, TS)}.items():
            pieces['her' + nm] = sym(her_M(ph, P1, P2))     # only the symmetric part sources a symmetric phi
        for nm, X in pieces.items():
            blk6 = X[:6, :6] - np.trace(X[:6, :6]) / 6 * np.eye(6)
            blk4 = X[6:, 6:] - np.trace(X[6:, 6:]) / 4 * np.eye(4)
            ok133 &= np.allclose(blk4, 0, atol=1e-9)
            if x * y == 0:
                ok20 &= np.allclose(blk6, 0, atol=1e-9)
            else:
                r = blk6 / (x * x * y * y)
                if nm not in ref:
                    ref[nm] = r
                else:
                    ok20 &= np.allclose(r, ref[nm], atol=1e-9)
    check('S6c on the orbit every (20\',1,1) source piece is x^2 y^2 times a constant (so its exchange is O(delta^2)), '
          'and every (1,3,3) source piece vanishes', ok20 and ok133)
    return wts, split


def singlet_K(Vphi_extra=None):
    """the singlet Hessian of V_Phi in (s1, s2) at a = b = 1 (V_ref, k1 = 1, k2 = 1/2), plus an optional extra
    (nu, alpha1, alpha2) term (nu/36) l^2, l = alpha2 (tr Phi^2 - 10) + alpha1 (tr Phi - 2)."""
    s1, s2 = sp.symbols('s1 s2')
    x, y = 1 + s1, -1 + s2
    tr1 = 6 * x + 4 * y
    tr2 = 6 * x ** 2 + 4 * y ** 2
    trq = 6 * (x ** 2 - 1) ** 2 + 4 * (y ** 2 - 1) ** 2
    V = sp.Rational(1, 4) * (tr2 - 10) ** 2 + sp.Rational(1, 8) * trq
    if Vphi_extra is not None:
        nu, al1, al2 = Vphi_extra
        V += sp.Rational(nu, 36) * (al2 * (tr2 - 10) + al1 * (tr1 - 2)) ** 2
    grad = [sp.diff(V, s).subs({s1: 0, s2: 0}) for s in (s1, s2)]
    K = sp.Matrix([[sp.diff(V, u, v).subs({s1: 0, s2: 0}) for v in (s1, s2)] for u in (s1, s2)])
    return K, grad


def nonsinglet_mass(Vphi_extra=None):
    """second derivative of V_Phi along the unit (Frobenius) (20',1,1) direction diag(1,-1,0,0,0,0)/sqrt2."""
    t = sp.symbols('t')
    ev = [1 + t / sp.sqrt(2), 1 - t / sp.sqrt(2), 1, 1, 1, 1, -1, -1, -1, -1]
    tr1 = sum(ev)
    tr2 = sum(v ** 2 for v in ev)
    trq = sum((v ** 2 - 1) ** 2 for v in ev)
    V = sp.Rational(1, 4) * (tr2 - 10) ** 2 + sp.Rational(1, 8) * trq
    if Vphi_extra is not None:
        nu, al1, al2 = Vphi_extra
        V += sp.Rational(nu, 36) * (al2 * (tr2 - 10) + al1 * (tr1 - 2)) ** 2
    return sp.simplify(sp.diff(V, t, 2).subs(t, 0))


def thr_eta(wts, cS, zv, K, g1=0, g2=0, g3=0, g4=0, QA=None, QS=None):
    """the singlet-exchange tilt Delta eta_thr (convention Q) at a = b = 1. The sextet fraction sigma(delta) is taken
    from S4's exact Q2 parts when given (QA, QS), else from c_S."""
    dl = DL
    a, b = 1, 1
    trP = 6 * a - 4 * b
    U = [g1 * 6 + 2 * g2 * trP * 6 + 2 * g3 * 6 * a, g1 * 4 + 2 * g2 * trP * 4 + 2 * g3 * (-4 * b)]
    # wts[nm] = [(w1, w2) at (a,b) = (1,0), (w1, w2) at (0,1)] -> weight at (a,b) = a*first + b*second
    wD = [wts['Delta'][0][k] * a + wts['Delta'][1][k] * b for k in range(2)]
    wS = [wts['S'][0][k] * a + wts['S'][1][k] * b for k in range(2)]
    cSs = sp.Rational(cS.numerator, cS.denominator)
    if QA is not None:
        sig = zv ** 2 * QS / (QA + zv ** 2 * QS)
    else:
        sig = zv ** 2 * cSs * dl / (1 - dl + zv ** 2 * cSs * dl)
    Jv = sp.Matrix([U[k] + g4 * (sp.Rational(wD[k].numerator, wD[k].denominator) * (1 - sig)
                                 + sp.Rational(wS[k].numerator, wS[k].denominator) * sig) for k in range(2)])
    Fthr = -sp.Rational(1, 2) * (Jv.T * K.inv() * Jv)[0, 0]
    return sp.simplify(sp.diff(Fthr, dl).subs(dl, 0)), Fthr


# ================================================================================================ S7-S10 and the decision
def sgn_expr(x):
    x = sp.simplify(sp.sympify(x))
    if x == 0:
        return 0
    return 1 if bool(x > 0) else -1


def fr_of(x):
    x = sp.Rational(x)
    return Fr(int(x.p), int(x.q))


def zeta_q2i(zv):
    """zeta as an exact Q2I element: rational, or a rational multiple of sqrt2."""
    if zv.is_Rational:
        return Q2I(fr_of(zv))
    c = sp.nsimplify(sp.simplify(zv / sp.sqrt(2)))
    assert c.is_Rational, f'zeta {zv} not in Q(sqrt2)'
    return Q2I(0, fr_of(c))


def eta_of(coeffs, lamvals):
    return sp.simplify(sum(coeffs[R] * lamvals[R] for R in RS))


SQ10_UP = Fr(16, 5)                                   # sqrt(10) < 16/5


def eft_bound(g1, g2, g3, g4, m2min):
    """exact lower bound of (matched quartic)/Q2^2 for lambda_R = 1: 1 - beta^2/(2 m2min)."""
    trP = 2                                           # tr Phi0 at a = b = 1
    beta = 8 * abs(g4) * SQ10_UP + 2 * abs(g3) * SQ10_UP + SQ10_UP * abs(g1) + 2 * SQ10_UP * abs(g2) * trP
    return 1 - beta * beta / (2 * m2min)


def full_bound_ok(g2, g3, g4, extra_quartic=0):
    """(10|g2| + |g3| + 4|g4|)^2 < 4 (k1/4 + k2/40) with k1 = 1, k2 = 1/2 (any extra non-negative quartic helps)."""
    c = 10 * abs(g2) + abs(g3) + 4 * abs(g4)
    return c * c < 4 * (Fr(1, 4) + Fr(1, 80))


def singlet_mmin(K):
    """rational lower bound det/tr of the smallest canonical singlet mass^2 (Frobenius metric diag(6, 4))."""
    Kc = sp.Matrix([[K[0, 0] / 6, K[0, 1] / sp.sqrt(24)], [K[1, 0] / sp.sqrt(24), K[1, 1] / 4]])
    det = sp.simplify(Kc.det())
    tr = sp.simplify(Kc.trace())
    lb = sp.nsimplify(det / tr)
    return Fr(int(sp.fraction(lb)[0]), int(sp.fraction(lb)[1])), [sp.N(v) for v in Kc.eigenvals()]


def s7_s9(res, zetas, wts, cS, split):
    say('\n=== S7 witnesses, S9 X3 and X3\', and the secondary quantity ===')
    out = {}
    # W+- (the 126 alone)
    W = {'W+': {'54': Fr(11, 10), '1050': Fr(11, 10), '4125': Fr(11, 10), '2772': Fr(1)},
         'W-': {'54': Fr(9, 10), '1050': Fr(9, 10), '4125': Fr(9, 10), '2772': Fr(1)}}
    for wn, lv in W.items():
        lvs = {R: sp.Rational(v.numerator, v.denominator) for R, v in lv.items()}
        bounded = min(lv.values()) > 0
        for zn in zetas:
            eq = eta_of(res[zn]['etaQ'], lvs)
            et = eta_of(res[zn]['etat'], lvs)
            dE = eta_of(res[zn]['dFE'], lvs)
            out[(wn, zn)] = (sgn_expr(eq), eq, et, dE)
            say(f'   {wn} zeta={zn}: eta_eff (Q) = {eq} (sign {sgn_expr(eq):+d}); eta_eff (t) = {et}; '
                f'F(E) - F(D5) = {dE}; bounded (V4 >= {min(lv.values())} Q2^2)')
        check(f'S7 {wn}: bounded below exactly (J_R >= 0, min lambda = {min(lv.values())} > 0)', bounded)
    # the 54 sector
    K, grad = singlet_K()
    m20 = nonsinglet_mass()
    mmin_s, eigs = singlet_mmin(K)
    check('S7 V_ref: Phi0 stationary, singlet Hessian K = [[78,-48],[-48,36]] positive definite, non-singlet mass^2 = 1 '
          '(canonical singlet masses 1 and 21)', all(g == 0 for g in grad) and K == sp.Matrix([[78, -48], [-48, 36]])
          and K.is_positive_definite and m20 == 1, f'canonical singlet eigenvalues {eigs}')
    m2min = min(Fr(1), mmin_s)
    T = {'T+': Fr(1, 10), 'T-': Fr(-1, 10)}
    g4 = Fr(1, 100)
    for tn, g3 in T.items():
        okb = full_bound_ok(0, g3, g4) and eft_bound(0, 0, g3, g4, m2min) > 0
        check(f'S7 {tn} (g3 = {g3}, g4 = {g4}): full quartic and matched quartic positive (exact bounds)', okb,
              f'matched quartic >= {eft_bound(0, 0, g3, g4, m2min)} Q2^2')
        for zn, zv in zetas.items():
            d, _ = thr_eta(wts, cS, zv, K, g3=sp.Rational(g3.numerator, g3.denominator), g4=sp.Rational(1, 100),
                           QA=res['QA'], QS=res['QS'])
            d2, _ = thr_eta(wts, cS, zv, K, g3=sp.Rational(g3.numerator, g3.denominator), g4=sp.Rational(1, 100))
            check(f'C4d {tn} zeta={zn}: the threshold tilt is the same with sigma from S4\'s Q2 parts and from c_S',
                  sp.simplify(d - d2) == 0)
            out[(tn, zn)] = (sgn_expr(d), d)
            say(f'   {tn} zeta={zn}: Delta eta_thr = {d} (sign {sgn_expr(d):+d})')
    # X3': g4 only, over the V_Phi family
    fam = [None] + [(nu, a1, a2) for (a1, a2) in ((-1, 1), (1, 1), (1, -1), (2, -1), (-1, 2), (0, 1), (1, 0))
                    for nu in (1, 10, 40, 100)]
    x3p = {zn: set() for zn in zetas}
    rows = []
    allcert = True
    for ex in fam:
        Kf, gf = singlet_K(ex)
        mf = nonsinglet_mass(ex)
        okv = all(g == 0 for g in gf) and Kf.is_positive_definite and mf > 0
        mm, _ = singlet_mmin(Kf)
        okb = full_bound_ok(0, 0, g4) and eft_bound(0, 0, 0, g4, min(Fr(1), mm)) > 0
        allcert &= okv and okb
        sg = {}
        for zn, zv in zetas.items():
            d, _ = thr_eta(wts, cS, zv, Kf, g4=sp.Rational(1, 100), QA=res['QA'], QS=res['QS'])
            sg[zn] = sgn_expr(d)
            x3p[zn].add(sg[zn])
        rows.append((ex, [list(Kf.row(0)), list(Kf.row(1))], sg))
    for ex, Kr, sg in rows:
        say(f'   X3\' V_Phi extra {ex}: K = {Kr}, sign of Delta eta_thr {sg}')
    check('S9 every X3\' family member is certified (Phi0 stationary, K > 0, non-singlet mass > 0, bounds)', allcert)
    out['x3p'] = x3p
    # secondary quantity: m^2_S - m^2_Delta = g4 * split(a, b)
    a_, b_ = sp.symbols('a b', positive=True)
    spl = split.subs({a_: 1, b_: 1}) if split.free_symbols else split
    for qn, g in (('Q+', Fr(1, 100)), ('Q-', Fr(-1, 100))):
        okb = full_bound_ok(0, 0, g) and eft_bound(0, 0, 0, g, m2min) > 0
        val = sp.Rational(g.numerator, g.denominator) * spl
        out[qn] = (sgn_expr(val), val)
        check(f'S7 {qn} (g4 = {g}): certified; m^2_S - m^2_Delta = {val} (sign {sgn_expr(val):+d})', okb)
    return out


def arena_basis(ws):
    """36 arena basis vectors (exact, b-coordinates as Fraction pairs) and their labels."""
    lab = [(c, r) for (c, r, n) in EIGHT_R]
    widx = {l: k for k, l in enumerate(lab)}
    r1, r2 = CM.R_LABELS
    cols, names, kinds = [], [], []

    def frvec(num, den):
        c = bco(num)
        return [(Fr(int(round(x.real)), den), Fr(int(round(x.imag)), den)) for x in c]
    C = CM.COL_LABELS
    for i in range(4):
        for j in range(i, 4):
            for r in (r1, r2):
                z = B(ws[widx[(C[i], r)]], ws[widx[(C[j], r)]])
                cols.append(frvec(z, 1)); names.append(('D', i, j, r)); kinds.append('D')
    for i in range(4):
        for j in range(i, 4):
            z = B(ws[widx[(C[i], r1)]], ws[widx[(C[j], r2)]])
            n_, d_ = P_D_num(z)
            cols.append(frvec(n_, d_)); names.append(('Dx', i, j)); kinds.append('D')
    for i in range(4):
        for j in range(i + 1, 4):
            z = B(ws[widx[(C[i], r1)]], ws[widx[(C[j], r2)]])
            n_, d_ = P_S_num(z)
            cols.append(frvec(n_, d_)); names.append(('S', i, j)); kinds.append('S')
    return cols, names, kinds


def objmat(cols):
    Ar = np.array([[c[J][0] for c in cols] for J in range(126)], dtype=object)
    Ai = np.array([[c[J][1] for c in cols] for J in range(126)], dtype=object)
    return Ar, Ai


def to_q2i(Mr, Mi):
    return [[Q2I(Mr[i, j], 0, Mi[i, j], 0) for j in range(Mr.shape[1])] for i in range(Mr.shape[0])]


def s8_x2(Hc, Qd, ws, res, zetas, cS):
    say('\n=== S8 X2, the local Li sign at D5 (exact) ===')
    t0 = time.time()
    cols, names, kinds = arena_basis(ws)
    Ar, Ai = objmat(cols)
    GAr = 2 * (Ar.T.dot(Ar) + Ai.T.dot(Ai))
    GAi = 2 * (Ar.T.dot(Ai) - Ai.T.dot(Ar))
    GA = to_q2i(GAr, GAi)
    check('S8a the 36 arena basis vectors are independent (exact positive-definite Gram matrix)', is_pd(GA))
    HA = {}
    for R in ['54', '1050', '4125']:
        Hr, Hi = Hc[R]
        Pr = Hr.dot(Ar) - Hi.dot(Ai)
        Pi = Hr.dot(Ai) + Hi.dot(Ar)
        HA[R] = to_q2i(Ar.T.dot(Pr) + Ai.T.dot(Pi), Ar.T.dot(Pi) - Ai.T.dot(Pr))
    say(f'   arena Hessians built ({time.time() - t0:.0f} s)')
    # the sextet-norm form (for the threshold extension)
    PiS = [[GA[i][j] if (kinds[i] == 'S' and kinds[j] == 'S') else Q2I() for j in range(36)] for i in range(36)]
    lab = [(c, r) for (c, r, n) in EIGHT_R]
    i1 = [k for k, (c, r, n) in enumerate(EIGHT_R) if n == W1][0]
    Qd_s = Q2I(Qd)
    out = {}
    for zn, zv in zetas.items():
        zq = zeta_q2i(zv)
        rows = []
        for k in range(8):
            z = B(ws[i1], ws[k])
            nD, dD = P_D_num(z)
            nS, dS = P_S_num(z)
            tD = [(Fr(int(round(x.real)), dD), Fr(int(round(x.imag)), dD)) for x in bco(nD)]
            tS = [(Fr(int(round(x.real)), dS), Fr(int(round(x.imag)), dS)) for x in bco(nS)]
            row = []
            for a in range(36):
                sD = Q2I()
                sS = Q2I()
                for J in range(126):
                    if tD[J] != (0, 0):
                        sD = sD + Q2I(tD[J][0], 0, -tD[J][1], 0) * Q2I(Ar[J, a], 0, Ai[J, a], 0)
                    if tS[J] != (0, 0):
                        sS = sS + Q2I(tS[J][0], 0, -tS[J][1], 0) * Q2I(Ar[J, a], 0, Ai[J, a], 0)
                row.append((sD + zq.conj() * sS) * 2)
            rows.append(row)
        Ybas = nullspace(rows, 36)
        Y = [[Ybas[c][r] for c in range(len(Ybas))] for r in range(36)]       # 36 x 28
        YH = mat_H(Y)
        MR = {R: mat_mul(YH, mat_mul(HA[R], Y)) for R in HA}
        stacked = MR['54'] + MR['1050'] + MR['4125']
        K0 = nullspace(stacked, len(Ybas))
        if K0:
            Gp = mat_mul(YH, mat_mul(GA, Y))
            cons = [[sum((K0[t][i].conj() * Gp[i][j] for i in range(len(Ybas))), Q2I()) for j in range(len(Ybas))]
                    for t in range(len(K0))]
            Zb = nullspace(cons, len(Ybas))
            Z = [[Zb[c][r] for c in range(len(Zb))] for r in range(len(Ybas))]
            ZH = mat_H(Z)
            MRc = {R: mat_mul(ZH, mat_mul(MR[R], Z)) for R in MR}
            Pc = mat_mul(ZH, mat_mul(mat_mul(YH, mat_mul(PiS, Y)), Z))
        else:
            MRc = MR
            Pc = mat_mul(YH, mat_mul(PiS, Y))
        dimC, dimK0 = len(Ybas), len(K0)
        say(f'   zeta = {zn}: dim C = {dimC}, dim K0 = {dimK0}, dim C\' = {len(MRc["54"])}')
        cQ = res[zn]['etaQ']
        cf = {R: sp.simplify(cQ[R]) for R in ['54', '1050', '4125']}
        Mf = {R: to_np(MRc[R]) for R in MRc}
        Pf = to_np(Pc)
        sig1 = sp.simplify(zv ** 2 * sp.Rational(cS.numerator, cS.denominator))

        def eta_D(Dl, tau=0):
            """eta (convention Q) for Delta_R = lam_R - lam_2772 (the coefficients sum to zero), plus the threshold
            term tau sigma'(0), sigma'(0) = zeta^2 c_S."""
            return sp.simplify(sum(cf[R] * sp.Rational(Dl[R].numerator, Dl[R].denominator) for R in cf)
                               + sp.Rational(Fr(tau).numerator, Fr(tau).denominator) * sig1)

        def pd_float(Dl, tau=0):
            M = sum(float(Dl[R]) * Mf[R] for R in Mf) + float(tau) * float(Qd) * Pf
            M = (M + M.conj().T) / 2
            ev = np.linalg.eigvalsh(M)
            return ev.min() > 1e-12 * max(1.0, np.abs(ev).max())

        def pd_exact(Dl, tau=0):
            M = [[sum((MRc[R][i][j] * Q2I(Dl[R]) for R in MRc), Q2I()) + Pc[i][j] * Q2I(Fr(tau) * Qd)
                  for j in range(len(Pc))] for i in range(len(Pc))]
            return is_pd(M)
        # D5 side
        Dd = {'54': Fr(1), '1050': Fr(1), '4125': Fr(1)}
        d5side = sgn_expr(eta_D(Dd)) > 0 and pd_exact(Dd)
        # ANTI search, first grid
        anti = None
        grid = [0, 1, 3, 10, 30, 100, 1000]
        for a54 in grid:
            for a41 in grid:
                Dl = {'54': Fr(a54), '1050': Fr(-1), '4125': Fr(a41)}
                if sgn_expr(eta_D(Dl)) < 0 and pd_float(Dl) and pd_exact(Dl):
                    anti = Dl
                    break
            if anti:
                break
        if anti is None:
            vals = [Fr(0), Fr(1, 10), Fr(-1, 10), Fr(1, 3), Fr(-1, 3), Fr(1), Fr(-1), Fr(3), Fr(-3), Fr(10), Fr(-10),
                    Fr(100), Fr(-100), Fr(1000), Fr(-1000)]
            for a54 in vals:
                for a10 in vals:
                    for a41 in vals:
                        Dl = {'54': a54, '1050': a10, '4125': a41}
                        if (a54, a10, a41) == (0, 0, 0) or sgn_expr(eta_D(Dl)) >= 0:
                            continue
                        if pd_float(Dl) and pd_exact(Dl):
                            anti = Dl
                            break
                    if anti:
                        break
                if anti:
                    break
        info = {'dimC': dimC, 'dimK0': dimK0, 'd5side': d5side, 'anti': anti}
        if anti is None:
            # obstruction analysis and the threshold extension
            S2 = [[MRc['54'][i][j] + MRc['4125'][i][j] for j in range(len(Pc))] for i in range(len(Pc))]
            Kp = nullspace(S2, len(Pc))
            h10 = [sum((Kp[t][i].conj() * MRc['1050'][i][j] * Kp[t][j] for i in range(len(Pc)) for j in range(len(Pc))),
                       Q2I()) for t in range(len(Kp))]
            info['Kprime'] = len(Kp)
            info['h1050_on_Kprime'] = [x.to_complex() for x in h10]
            for tau in (Fr(1, 10), Fr(-1, 10), Fr(1), Fr(-1), Fr(10), Fr(-10)):
                for a54 in grid:
                    for a41 in grid:
                        Dl = {'54': Fr(a54), '1050': Fr(-1), '4125': Fr(a41)}
                        # the threshold term adds tau to the sextet curvature and tau x (sextet fraction) to eta
                        if sgn_expr(eta_D(Dl, tau)) < 0 and pd_float(Dl, tau) and pd_exact(Dl, tau):
                            info.setdefault('anti_with_tau', (Dl, tau))
                            break
                    if 'anti_with_tau' in info:
                        break
                if 'anti_with_tau' in info:
                    break
        # joint positivity at the D5 witness on (entangling directions + C')
        out[zn] = info
        say(f'   zeta = {zn}: D5 side Delta = (1,1,1) certified: {d5side}; ANTI witness under X2: {anti}'
            + ('' if anti else f"; K' dim {info.get('Kprime')}, h_1050 on K' {info.get('h1050_on_Kprime')}, "
                                f"with the threshold term: {info.get('anti_with_tau')}"))
    say(f'   ({time.time() - t0:.0f} s)')
    return out


def s10_u8(ws, cS, zetas):
    say('\n=== S10(i) U(8) content of the restricted quartics ===')
    out = {}
    pts = []
    for _ in range(8):
        H = np.zeros((8, 8), complex)
        for i in range(8):
            for j in range(i, 8):
                v = complex(RNG.integers(-1, 2), RNG.integers(-1, 2))
                H[i, j] = H[j, i] = v
        BH = BofH(H, ws)
        nS, dS = P_S_num(BH)
        nD, dD = P_D_num(BH)
        # 12 * (Delta part), 12 * (S part): Delta = BH - S
        S12 = nS
        D12 = 12 * BH - nS
        a, s = pair(D12), pair(S12)
        Vs = [outer(a, a), CM.addc((1, outer(a, s)), (1, outer(s, a))), outer(s, s)]
        pws = [powers(V, 3) for V in Vs]
        Mkl = {R: {} for R in RS}
        for k in range(3):
            for l in range(3):
                bv = bil(Vs[k], pws[l], LAG_SYM2)
                for R in RS:
                    Mkl[R][(k, l)] = bv[R]
        t = Fr(int(round(np.sum(abs(H) ** 2))))
        G = H @ H.conj().T
        q = Fr(int(round(np.trace(G @ G).real)))
        pts.append((Mkl, t, q))
    for zn, zv in zetas.items():
        zq = zeta_q2i(zv)
        rows = []
        for Mkl, t, q in pts:
            row = []
            for R in RS:
                tot = Q2I()
                for k in range(3):
                    for l in range(3):
                        re, im = Mkl[R][(k, l)]
                        zk = Q2I(1)
                        for _ in range(k):
                            zk = zk * zq.conj()
                        for _ in range(l):
                            zk = zk * zq
                        tot = tot + zk * Q2I(re, 0, im, 0)
                row.append(tot * Q2I(Fr(1, 12 ** 4)))
            row += [Q2I(t * t), Q2I(q)]
            rows.append(row)
        rk = 6 - len(nullspace(rows, 6))
        rk4 = 4 - len(nullspace([r[:4] for r in rows], 4))
        out[zn] = (rk4, rk)
        say(f'   zeta = {zn}: rank of the restricted J_R = {rk4}; with t^2 and q added = {rk} '
            f'({"both in the span" if rk == rk4 else ("one of them in the span" if rk == rk4 + 1 else "neither in the span")})')
        # which one: test t^2 alone
        rkt = 5 - len(nullspace([r[:4] + [r[4]] for r in rows], 5))
        rkq = 5 - len(nullspace([r[:4] + [r[5]] for r in rows], 5))
        say(f'      t^2 in the span: {rkt == rk4}; q in the span: {rkq == rk4}')
        out[zn] = dict(rankJ=rk4, rank_all=rk, t2_in=(rkt == rk4), q_in=(rkq == rk4))
    return out


def decide(res, zetas, wit, x2, cS):
    say('\n=== Decision under the frozen rules ===')
    grades = {}
    for zn in zetas:
        cQ = res[zn]['etaQ']
        degenerate = all(sp.simplify(cQ[R]) == 0 for R in RS)
        sW = {wit[('W+', zn)][0], wit[('W-', zn)][0]}
        sT = {wit[('T+', zn)][0], wit[('T-', zn)][0]}
        sx3p = wit['x3p'][zn]
        x2both = x2[zn]['d5side'] and (x2[zn]['anti'] is not None or 'anti_with_tau' in x2[zn])
        if degenerate:
            g = 'DEGENERATE'
        elif sW == {1, -1} or (sW | sT) >= {1, -1}:
            if not x2both:
                g = 'CONDITIONAL (X2)'
            elif not sT >= {1, -1}:
                g = 'CONDITIONAL (X3)'
            elif not sx3p >= {1, -1}:
                g = "CONDITIONAL (X3')"
            else:
                g = 'FREE'
        else:
            allsigns = sW | sT
            g = 'FIXED-D5' if allsigns == {1} else ('FIXED-ANTI' if allsigns == {-1} else 'UNDECIDED')
        grades[zn] = g
        say(f'   zeta = {zn}: A has both signs: W {sorted(sW)}; X2 both signs: {x2both}; X3 signs {sorted(sT)}; '
            f"X3' signs {sorted(sx3p)}  ->  {g}")
    overall = list(grades.values())[0] if len(set(grades.values())) == 1 else 'CONDITIONAL (identification)'
    sec = {wit['Q+'][0], wit['Q-'][0]}
    sec_g = 'FREE' if sec == {1, -1} else ('FIXED-D5' if sec == {1} else 'FIXED-ANTI')
    say(f'   OVERALL GRADE (eta_eff, convention Q): {overall}')
    say(f'   secondary quantity (m^2_S - m^2_Delta at matching): signs {sorted(sec)} -> {sec_g}')
    RESULTS['grades'] = grades
    RESULTS['overall'] = overall
    RESULTS['secondary'] = sec_g
    return overall


def run_rest(D5B, ws, Bij, cS, Fm, T0, n):
    res, zetas, B3 = s4_orbit(ws, Bij, cS, Fm)
    Hc, abc, Qd, gauge, ent, bvec, hform = s5_hessian(D5B, ws, Bij, res, zetas)
    wts, split = s6_threshold(ws, Bij, cS, B3, zetas)
    # S6(d)/(e): the threshold formula against direct evaluation on the orbit (zeta = 1 and zeta = Yuk, rational)
    K, _ = singlet_K()
    B11, B12, B22 = B3
    oke = True
    for zn in ('1', 'Yuk'):
        zv = zetas[zn]
        if not zv.is_Integer:
            continue
        zr = int(zv)
        for (x, y) in PTS:
            A12, S12 = orbit_vectors(x, y, B11, B12, B22)
            sig12 = A12 + zr * S12                     # 12 Sigma_zeta; Q2 and the sources scale alike
            src = src_singlet(sig12, 1, 1)
            QA, QS = q2c(A12), q2c(S12)
            oke &= q2c(sig12) == QA + zr * zr * QS
            for k in range(2):
                wD = wts['Delta'][0][k] + wts['Delta'][1][k]
                wS = wts['S'][0][k] + wts['S'][1][k]
                oke &= Fr(src[k]) == wD * QA + wS * zr * zr * QS
    check('S6e the singlet sources evaluated on the orbit equal the block form (zeta = 1 and zeta_Yuk, 6 points)', oke)
    wit = s7_s9(res, zetas, wts, cS, split)
    x2 = s8_x2(Hc, Qd, ws, res, zetas, cS)
    u8 = s10_u8(ws, cS, zetas)
    RESULTS['u8'] = {k: v for k, v in u8.items()}
    overall = decide(res, zetas, wit, x2, cS)
    say(f'\n{sum(c for _, c in CHECKS)}/{len(CHECKS)} checks passed; failures: {[nm for nm, c in CHECKS if not c]}')
    say(f'run time {time.time() - T0:.0f} s')
    with open(CM.OUT / f'so10s_run_run{n}.json', 'w', encoding='utf-8') as f:
        json.dump(RESULTS, f, indent=1, default=str)


# ================================================================================================ main
def main():
    mode = 'dev' if (len(sys.argv) > 1 and sys.argv[1] == 'dev') else 'run'
    n = startup(mode)
    T0 = time.time()
    D5B = s1_construction()
    c1_ps(D5B)
    k4_pure_spinor()
    k2_end16()
    Fm = s2_counts()
    k3_vectors()
    ws, Bij, cS = s3_arena(D5B)
    if mode == 'dev':
        say(f'\n(dev mode: stopped before S4; {sum(c for _, c in CHECKS)}/{len(CHECKS)} checks passed; '
            f'{time.time() - T0:.0f} s)')
        return
    run_rest(D5B, ws, Bij, cS, Fm, T0, n)


if __name__ == '__main__':
    main()
