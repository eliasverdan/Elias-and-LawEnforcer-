"""so10s_postref.py -- POST HOC, written after the referee report (working/referee.txt, 29 Oct). Not pre-registered.
Independent checks behind the accepted items:
  (a) S1  G := sum_AB (Re<L_A S, L_B S>)^2 equals 1750 K_1 + 160 K_210 + 40 K_770 exactly (random points), and the
          orbit slope of G at zeta = 1 and zeta = 2 (direct, exact).
  (b) M1  one Phi joining two bilinears: T = X X with X_ab = <S, L_ab S> (the 45 current). On the orbit (zeta = 1) the
          54 part tr(S0~ T), S0~ = diag(1_6, -1_4) - 1/5, has a non-zero first-order slope; and tr(S0~ T) is outside
          span{J_R} on the arena (exact rank).
  (c) M3  the combined tilt tau = eta/F(0) + 2 sigma'(0) (m2_S - m2_D)/mu^2 for T+-, Q+-.
  (d) M4  the secondary pair lam = (2,2,2,1), g4 = +-1/100: exact certificates; X2 margin on C (float) against the
          bound 16 eps on the threshold Hessian (Banach: |L(p,p,x,x)| <= sup|V_thr|/Q2^2 <= eps).
  (e) m7  finite-rotation invariance of J_R and K_R' through the induced action on Lambda^5 (5x5 minors), exact.
  (f) m1  convention-t witness pairs.
Log: working/posthoc/so10s_postref_output.txt.
"""
import sys, pathlib, time, itertools
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
import so10s_common as CM
from so10s_common import (say, ri, inner, outer, outer_conj, powers, LAG_SYM2, CV_SYM2, J_of, K_of, basis126, GENS,
                          GIDX, actv, SUB5, IDX5, D, EIGHT_R, W1, W2, B, basis_spinor, prefix_hash, ROOT, PROTOCOL,
                          PREFIX_SHA, Tee, HERE, q2, REPS0)
import so10s_run as RUN

out_dir = HERE / 'posthoc'
out_dir.mkdir(exist_ok=True)
sys.stdout = Tee(out_dir / 'so10s_postref_output.txt')
T0 = time.time()
say(f'Test SO10S -- POST HOC (post-referee) checks -- {time.strftime("%Y-%m-%d %H:%M:%S %z")}')
h = prefix_hash(ROOT / PROTOCOL)
say('frozen_prefix_sha256 =', h, '(PASS)' if h == PREFIX_SHA else '(ABORT)')
if h != PREFIX_SHA:
    sys.exit(2)
for nm in ('so10s_postref.py', 'so10s_run.py', 'so10s_common.py'):
    say(f'sha256 {nm} =', CM.sha_file(HERE / nm))
RUN.SR = 1                                   # SU(2)_R = su(2)_+ (run 1, S1k)
rng = np.random.default_rng(31102026)
bs = basis126()
OK = []


def chk(name, cond, detail=''):
    OK.append(bool(cond))
    say(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f'  {detail}' if detail else ''))


def rand126(k=1):
    c = rng.integers(-k, k + 1, size=126) + 1j * rng.integers(-k, k + 1, size=126)
    return sum(ci * b for ci, b in zip(c, bs))


def gauge_G(z):
    """G = sum_AB (Re <L_A z, L_B z>)^2, exact (z complex128 integer)."""
    Lz = [actv(k, z) for k in range(len(GENS))]
    M = np.array([[int(round(np.vdot(a, b).real)) for b in Lz] for a in Lz], dtype=object)
    return int((M * M).sum())


# ------------------------------------------------------------------------------------------------ (a) S1
say('\n(a) S1: the one-loop gauge structure G')
okG = True
for _ in range(4):
    z = rand126()
    K, Q = K_of(ri(z))
    G = gauge_G(z)
    okG &= Fr(G) == 1750 * K['1'] + 160 * K['210'] + 40 * K['770']
chk('G = 1750 K_1 + 160 K_210 + 40 K_770 exactly at 4 random points (generators normalised tr_vec(L_A L_B) = -2 delta)', okG)
ws = [basis_spinor(n) for (_, _, n) in EIGHT_R]
B11, B12, B22 = B(ws[0], ws[0]), B(ws[0], basis_spinor(W2)), B(basis_spinor(W2), basis_spinor(W2))
assert EIGHT_R[0][2] == W1
for zr in (1, 2):
    vals, qs = [], []
    for (x, y) in RUN.PTS:
        A12, S12 = RUN.orbit_vectors(x, y, B11, B12, B22)
        sig = A12 + zr * S12
        vals.append(Fr(gauge_G(sig)))
        qs.append(Fr(q2(ri(sig))))
    fG, okf = RUN.fit3(vals)
    fQ, okq = RUN.fit2(qs)
    dl = sp.Symbol('d')
    g = fG[0] + fG[1] * dl + fG[2] * dl ** 2
    qf = fQ[0] + fQ[1] * dl
    F = g / qf ** 2
    slope = sp.simplify(sp.diff(F, dl).subs(dl, 0))
    rel = sp.simplify(slope / F.subs(dl, 0))
    chk(f'zeta = {zr}: G on the orbit fits a s^4 + b s^2 p + c p^2; eta(G) = dF_G/d delta = {slope} '
        f'(relative {rel}); running down adds -c G, so Delta eta = {sp.simplify(-slope)} c', okf and okq)

# ------------------------------------------------------------------------------------------------ (b) M1
say('\n(b) M1: one Phi joining two bilinears (dimension 5): T = X X, X = the 45 current')
S0t = np.diag([Fr(4, 5)] * 6 + [Fr(-6, 5)] * 4)


def current(z):
    X = np.zeros((10, 10), dtype=object)
    for (a, b) in GENS:
        k = GIDX[(a, b)]
        v = np.vdot(z, actv(k, z))                  # purely imaginary
        X[a, b] = int(round(v.imag))
        X[b, a] = -X[a, b]
    return X                                        # X = Im <z, L z>; the current is i X


def t_parts(z):
    X = current(z)
    T = X.dot(X)                                    # (iX)(iX) = -X X; sign irrelevant for the slope ratio
    trT = sum(T[i, i] for i in range(10))
    trS = sum(S0t[i, i] * T[i, i] for i in range(10))
    return Fr(trT), Fr(trS)


vT, vS, qs = [], [], []
for (x, y) in RUN.PTS:
    A12, S12 = RUN.orbit_vectors(x, y, B11, B12, B22)
    sig = A12 + S12                                 # zeta = 1
    a_, b_ = t_parts(sig)
    vT.append(a_)
    vS.append(b_)
    qs.append(Fr(q2(ri(sig))))
fT, o1 = RUN.fit3(vT)
fS, o2 = RUN.fit3(vS)
fQ, o3 = RUN.fit2(qs)
dl = sp.Symbol('d')
qf = fQ[0] + fQ[1] * dl
sT = sp.simplify(sp.diff((fT[0] + fT[1] * dl + fT[2] * dl ** 2) / qf ** 2, dl).subs(dl, 0))
sS = sp.simplify(sp.diff((fS[0] + fS[1] * dl + fS[2] * dl ** 2) / qf ** 2, dl).subs(dl, 0))
chk(f'zeta = 1: the 54 part tr(S0~ X X)/Q2^2 has first-order slope {sS} (tr(X X)/Q2^2: {sT}; ratio {sp.simplify(sS / sT)}); '
    'non-zero, so a dimension-5 Phi Sigma^2 Sigmabar^2 operator moves eta_eff at O(M54/Lambda)', o1 and o2 and o3 and sS != 0)
# outside span{J_R} on the arena: rank of [J_54, J_1050, J_4125, J_2772, tr(S0~ XX)] at random arena points
rows = []
Bij = {}
for i in range(8):
    for j in range(i, 8):
        Bij[(i, j)] = B(ws[i], ws[j])
for _ in range(7):
    cvec = rng.integers(-1, 2, size=36) + 1j * rng.integers(-1, 2, size=36)
    z = sum(c * v for c, v in zip(cvec, Bij.values()))
    J, Q = J_of(ri(z))
    _, trS = t_parts(z)
    rows.append([J[R] for R in ('54', '1050', '4125', '2772')] + [trS])
rk = sp.Matrix(rows).rank()
chk(f'on the arena (zeta = 1 image of Sym2(8_R)) tr(S0~ X X) is outside span{{J_R}}: rank of the 5 functions = {rk}', rk == 5)

# ------------------------------------------------------------------------------------------------ (c) M3: tau
say('\n(c) M3: the combined tilt tau (units a = b = 1; mu^2 = |m^2_Delta| of the carrier at matching)')
wts = {'Delta': [(Fr(12), Fr(12)), (Fr(-12), Fr(-4))], 'S': [(Fr(20), Fr(4)), (Fr(-4), Fr(-12))]}   # run 1, S6a
cS = Fr(1, 2)
K = sp.Matrix([[78, -48], [-48, 36]])
mu2 = sp.Symbol('mu2', positive=True)
zetas = {'1': sp.Integer(1), 'can': sp.sqrt(2), 'Yuk': sp.Integer(2)}
for name, g3, g4 in (('T+', Fr(1, 10), Fr(1, 100)), ('T-', Fr(-1, 10), Fr(1, 100)), ('Q+', Fr(0), Fr(1, 100)),
                     ('Q-', Fr(0), Fr(-1, 100))):
    g3s, g4s = sp.Rational(g3.numerator, g3.denominator), sp.Rational(g4.numerator, g4.denominator)
    parts = []
    for zn, zv in zetas.items():
        d, Fthr = RUN.thr_eta(wts, cS, zv, K, g3=g3s, g4=g4s)
        F0 = 1 + sp.simplify(Fthr.subs(RUN.DL, 0))      # lambda uniform = 1: F_126(0) = 1
        split = 4 * g4s * 4                               # 4 g4 (a + b)^2 at a = b = 1
        sig1 = zv ** 2 * sp.Rational(1, 2)
        tau = sp.simplify(d / F0) + sp.simplify(2 * sig1 * split) / mu2
        A_ = sp.simplify(d / F0)
        B_ = sp.simplify(2 * sig1 * split)
        cross = sp.simplify(-B_ / A_) if A_ != 0 else None
        parts.append(f'zeta {zn}: tau = {A_} + ({B_})/mu^2' + (f'  [sign change at mu^2 = {cross}]'
                                                               if cross is not None and cross > 0 else ''))
    say(f'   {name} (g3 = {g3}, g4 = {g4}): ' + '; '.join(parts))
chk('tau computed for T+-, Q+- (reported, not graded; its sign follows g4 unless mu^2 is of order the 54 scale)', True)

# ------------------------------------------------------------------------------------------------ (d) M4
say('\n(d) M4: the secondary-quantity pair under X2: lam = (2,2,2,1), g4 = +-1/100, V_ref')
beta = 8 * Fr(1, 100) * Fr(16, 5)
m2min = Fr(21, 22)
eft = 1 - beta * beta / (2 * m2min)
full = (4 * Fr(1, 100)) ** 2 < 4 * (Fr(1, 4) + Fr(1, 80))
chk(f'A1: matched quartic >= {eft} Q2^2 = {float(eft):.4f} Q2^2 (lambda_min = 1, beta <= {beta}, m2_min >= 21/22); '
    f'full quartic bound holds: {full}; A2 as for V_ref; m2_S - m2_D = +-4/25', eft > 0 and full)
# X2 margin (float): generalized min eigenvalue of sum_R Delta_R h_R on C, unit-normalised D5
t1 = time.time()
D5B = B(ws[0], ws[0])
d5 = ri(D5B)
bp = [ri(b) for b in bs]
Mm = [np.zeros((126, 126), complex) for _ in range(4)]
Ls = []
for J in range(126):
    L = CM.addc((1, outer(d5, bp[J])), (1, outer(bp[J], d5)))
    idx = np.nonzero((L[0] != 0) | (L[1] != 0))
    Ls.append((idx, L[0][idx].astype(float), L[1][idx].astype(float)))
for Kk in range(126):
    LK = CM.addc((1, outer(d5, bp[Kk])), (1, outer(bp[Kk], d5)))
    pw = powers(LK, 3)
    for m in range(4):
        Pr, Pi = pw[m][0].astype(float), pw[m][1].astype(float)
        for J in range(126):
            idx, lr, li = Ls[J]
            Mm[m][J, Kk] = (lr @ Pr[idx] + li @ Pi[idx]) + 1j * (lr @ Pi[idx] - li @ Pr[idx])
Hf = {R: sum(float(LAG_SYM2[R][m]) * Mm[m] for m in range(4)) for R in ('54', '1050', '4125')}
say(f'   Hessians (float) built ({time.time() - t1:.0f} s)')
cols, names, kinds = RUN.arena_basis(ws)
A = np.array([[complex(float(c[J][0]), float(c[J][1])) for c in cols] for J in range(126)])
Gb = 2 * np.eye(126)
Q2D5 = q2(d5)
eps_bound = Fr(1, 2) * beta * beta / m2min
for zn, zv in (('1', 1.0), ('can', 2 ** 0.5), ('Yuk', 2.0)):
    Tm = []
    for k in range(8):
        z = B(ws[0], ws[k])
        nD, dD = RUN.P_D_num(z)
        nS, dS = RUN.P_S_num(z)
        Tm.append(RUN.bco(nD) / dD + zv * RUN.bco(nS) / dS)
    Tm = np.array(Tm).T                                   # 126 x 8
    cons = Tm.conj().T @ Gb @ A                           # 8 x 36
    _, sv, vh = np.linalg.svd(cons)
    Y = vh[np.sum(sv > 1e-9 * sv[0]):].conj().T           # 36 x 28
    MH = sum(Y.conj().T @ A.conj().T @ Hf[R] @ A @ Y for R in Hf)
    MG = Y.conj().T @ A.conj().T @ Gb @ A @ Y
    Lc = np.linalg.cholesky((MG + MG.conj().T) / 2)
    Li = np.linalg.inv(Lc)
    ev = np.linalg.eigvalsh(Li @ ((MH + MH.conj().T) / 2) @ Li.conj().T)
    mu_min = ev.min() / Q2D5                              # h_R with unit D5 and unit x
    say(f'   zeta = {zn}: dim C = {Y.shape[1]}; min over unit x in C of sum_R h_R(x) (unit D5) = {mu_min:.4f}; '
        f'second derivative 2 x that = {2 * mu_min:.4f} > 16 eps = {16 * float(eps_bound):.4f}: {2 * mu_min > 16 * float(eps_bound)}')
    OK.append(2 * mu_min > 16 * float(eps_bound))
chk('X2 at Delta = (1,1,1) survives the threshold Hessian of g4 = +-1/100 at every zeta (float margin against the '
    'exact bound 16 eps)', all(OK[-3:]))

# ------------------------------------------------------------------------------------------------ (e) m7
say('\n(e) m7: finite-rotation invariance through the induced action on Lambda^5 (minors), exact')


def bareiss_det(M):
    M = [list(r) for r in M]
    n = len(M)
    sign, prev = 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if M[i][k] != 0), None)
            if sw is None:
                return 0
            M[k], M[sw] = M[sw], M[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


g5 = np.eye(10, dtype=object) * 5                         # 5 g, g = R(0,6) R(5,9), cos 3/5, sin 4/5
for (p, q) in ((0, 6), (5, 9)):
    R = np.eye(10, dtype=object) * 5
    R[p, p], R[q, q], R[p, q], R[q, p] = 3, 3, -4, 4
    g5 = g5.dot(R) // 5
picks = rng.choice(126, size=3, replace=False)
z = bs[picks[0]] + (1 + 1j) * bs[picks[1]] - bs[picks[2]]      # sparse, so 5^5 g z stays inside the int64 guard
zi = [complex(int(round(x.real)), int(round(x.imag))) for x in z]
gz = np.zeros(D, complex)
for I in SUB5:
    acc = 0
    for J in SUB5:
        if zi[IDX5[J]] == 0:
            continue
        dI = bareiss_det([[g5[i, j] for j in J] for i in I])
        if dI:
            acc += dI * zi[IDX5[J]]
    gz[IDX5[I]] = acc                                     # = 5^5 (Lambda^5 g) z
Jz, Qz = J_of(ri(z))
Jg, Qg = J_of(ri(gz))
Kz, _ = K_of(ri(z))
Kg, _ = K_of(ri(gz))
s20 = 5 ** 20
okrot = (Qg == 5 ** 10 * Qz) and all(Jg[R] == s20 * Jz[R] for R in Jz) and all(Kg[R] == s20 * Kz[R] for R in Kz)
chk('J_R and K_R\' are invariant under a finite rotation in the (0,6) and (5,9) planes (cos 3/5), induced on Lambda^5 '
    'by 5x5 minors (no generator code used)', okrot and CM.in126(gz))

# ------------------------------------------------------------------------------------------------ (f) m1
say('\n(f) m1: convention-t witness pairs (eta_t, exact)')
et = {'1': lambda l: l[1] - 2 * l[3],
      'can': lambda l: (sp.Rational(2, 3) + 4 * sp.sqrt(2) / 9) * (l[1] - l[3]) + (sp.Rational(4, 3) - 8 * sp.sqrt(2) / 9) * (l[2] - l[3]),
      'Yuk': lambda l: sp.Rational(16, 9) * l[1] + sp.Rational(4, 9) * l[2] - sp.Rational(2, 9) * l[3]}
pairs = {'1': ((3, 3, 3, 1), (sp.Rational(9, 10),) * 3 + (1,)), 'can': ((sp.Rational(11, 10),) * 3 + (1,), (sp.Rational(9, 10),) * 3 + (1,)),
         'Yuk': ((sp.Rational(11, 10),) * 3 + (1,), (1, 1, 1, 20))}
okt = True
for zn, (lp, lm) in pairs.items():
    a_, b_ = sp.simplify(et[zn](lp)), sp.simplify(et[zn](lm))
    okt &= bool(a_ > 0) and bool(b_ < 0) and min(lp) > 0 and min(lm) > 0
    say(f'   zeta {zn}: lambda = {lp} -> eta_t = {a_};  lambda = {lm} -> eta_t = {b_}  (both bounded: min lambda > 0)')
chk('convention t also has bounded witnesses of both signs at every zeta', okt)
say(f'\n{sum(OK)}/{len(OK)} post-referee checks passed; {time.time() - T0:.0f} s')
