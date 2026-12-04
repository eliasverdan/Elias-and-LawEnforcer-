"""rc2_orbit_eta.py -- referee check 2 (independent code; imports only ref_core):
  (a) the arena map B on Sym^2(8_R), c_S;
  (b) the 126 quartics J_R on the rank-one orbit, eta_eff (conventions Q and t) for zeta = 1, sqrt2, 2, and the
      closed form for every complex zeta from the Hessian at D5;
  (c) I4 on the orbit and on spinor squares; J_4125 and J_54 on squares of arbitrary 16 spinors;
  (d) the K_R' channels, the Fierz matrix, single-channel eta;
  (e) the gauge-loop structure G = tr M_V^2-type quartic (sum_AB (Re<L_A S, L_B S>)^2) on the orbit.
Output: rc2_orbit_eta_output.txt."""
import sys, pathlib, itertools, time
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_core as R

OUT = open(HERE / 'rc2_orbit_eta_output.txt', 'w', encoding='utf-8')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.write(s + '\n')


RES = []


def check(name, ok, detail=''):
    RES.append((name, bool(ok)))
    say(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f'  ({detail})' if detail else ''))


T0 = time.time()
rng = np.random.default_rng(4242)
RS = ['54', '1050', '4125', '2772']
RPS = ['1', '45', '210', '770', '5940', '8910']

# ------------------------------------------------------------------------------------------------ (a) arena and B
C, _ = R.solve_C(1)
CG = [C @ R.gprod(I) for I in R.MEM]                 # C Gamma_I, I sorted


def Bc(psi, chi):
    return np.array([psi @ M @ chi for M in CG])


def to_pair(z):
    re, im = np.rint(z.real), np.rint(z.imag)
    assert np.allclose(re, z.real) and np.allclose(im, z.imag)
    return re.astype(np.int64), im.astype(np.int64)


SIXTEEN = [n for n in range(32) if bin(n).count('1') % 2 == 0]       # even occupation: contains |00000>
COLS = [0, 3, 5, 6]                                                  # even occupation of modes 0,1,2
RCOL = [0, 24]                                                       # even occupation of modes 3,4
EIGHT = [(c, r) for c in COLS for r in RCOL]                         # 8_R = 4 (x) 2 in the Fock basis
IDX8 = {cr: k for k, cr in enumerate(EIGHT)}


def spinor(n):
    v = np.zeros(32, complex)
    v[n] = 1
    return v


W8 = [spinor(c + r) for (c, r) in EIGHT]
w1 = IDX8[(0, 0)]
w2 = IDX8[(6, 24)]                                                   # c2 = |011>, r2 = |11>: Schmidt partner
Bij = {}
for i in range(8):
    for j in range(i, 8):
        Bij[(i, j)] = to_pair(Bc(W8[i], W8[j]))
ok126 = all(R.in126(b) for b in Bij.values())
okL = all(not np.any(R.PL2(b)[0]) and not np.any(R.PL2(b)[1]) and not np.any(R.P15x2(b)[0])
          and not np.any(R.P15x2(b)[1]) for b in Bij.values())
rk = np.linalg.matrix_rank(np.array([b[0] + 1j * b[1] for b in Bij.values()]))
check('B(Sym^2 8_R) lies in the 126, has no L or (15,2,2) part, and has rank 36 (the arena)', ok126 and okL and rk == 36,
      f'rank {rk}')
d5 = Bij[(w1, w1)]
check('B(w1, w1) = D5 exactly', np.array_equal(d5[0], R.D5[0]) and np.array_equal(d5[1], R.D5[1]))
# equivariance: my L'_ab (e_a -> e_b) <-> spin generator (1/2) G_b G_a
psi = np.zeros(32, complex); chi = np.zeros(32, complex)
psi[SIXTEEN] = rng.integers(-2, 3, 16) + 1j * rng.integers(-2, 3, 16)
chi[SIXTEEN] = rng.integers(-2, 3, 16) + 1j * rng.integers(-2, 3, 16)
b0 = to_pair(Bc(psi, chi))
okeq = True
for g, (a, b) in enumerate(R.GENS):
    Sg = 0.5 * R.GAM[b] @ R.GAM[a]
    lhs = Bc(Sg @ psi, chi) + Bc(psi, Sg @ chi)
    rhs = R.act(g, b0[0]) + 1j * R.act(g, b0[1])
    okeq &= np.allclose(lhs, rhs)
check('B is so(10)-equivariant (all 45 generators, spin generator (1/2) G_b G_a for L\'_ab)', okeq)


def split(H):
    """record's S_{Ia,Jb} = (H_{Ia,Jb} - H_{Ib,Ja})/2, Delta = H - S, in the 8_R basis (c, r)."""
    S = np.zeros_like(H)
    for i, (c, r) in enumerate(EIGHT):
        for j, (c2, r2) in enumerate(EIGHT):
            S[i, j] = (H[i, j] - H[IDX8[(c, r2)], IDX8[(c2, r)]]) / 2
    return S, H - S


def BofH(H):
    out = np.zeros(R.D, complex)
    for i in range(8):
        for j in range(8):
            if H[i, j] != 0:
                out += H[i, j] * Bc(W8[i], W8[j])
    return out


H = np.zeros((8, 8), complex)
H[w1, w2] = H[w2, w1] = 1
HS, HD = split(H)
BS, BD = to_pair(2 * BofH(HS)), to_pair(2 * BofH(HD))
okS = (np.array_equal(R.PS2(to_pair(BofH(H)))[0], BS[0]) and np.array_equal(R.PS2(to_pair(BofH(H)))[1], BS[1]))
cS = (Fr(R.Q2(BS), 4) / Fr(int(round(np.sum(abs(HS) ** 2) * 4)), 4)) / (Fr(R.Q2(BD), 4) / Fr(int(round(np.sum(abs(HD) ** 2) * 4)), 4))
check('B(H_S) = P_S B(H) (the record\'s S is the 126\'s (6,1,1) block)', okS)
check('c_S = 1/2', cS == Fr(1, 2), f'c_S = {cS}')
say(f'   ({time.time() - T0:.0f} s)')

# ------------------------------------------------------------------------------------------------ (b) the orbit
B11, B22 = Bij[(w1, w1)], Bij[(min(w2, w2), w2)]
B12 = Bij[(min(w1, w2), max(w1, w2))]
check('B11, B22 lie in the Delta block', all(np.array_equal(R.PD2(b)[0], 2 * b[0]) and np.array_equal(R.PD2(b)[1], 2 * b[1])
                                              for b in (B11, B22)))
PD12, PS12 = R.PD2(B12), R.PS2(B12)                 # 2 P_D B12, 2 P_S B12


def orbit_pieces(x, y):
    """2A and 2S' for h = x w1 + y w2 (A = Delta part, S' = S part of B(h h^T))."""
    A2 = (2 * x * x * B11[0] + 2 * x * y * PD12[0] + 2 * y * y * B22[0],
          2 * x * x * B11[1] + 2 * x * y * PD12[1] + 2 * y * y * B22[1])
    S2 = (2 * x * y * PS12[0], 2 * x * y * PS12[1])
    return A2, S2


PTS = [(1, 0), (1, 1), (1, 2), (2, 3), (1, 3), (4, 1)]
data = {Rr: {(k, l): [] for k in range(3) for l in range(3)} for Rr in RS}
QA, QS = [], []
for (x, y) in PTS:
    A2, S2 = orbit_pieces(x, y)
    Vs = [R.outer(A2, A2), R.cadd((1, R.outer(A2, S2)), (1, R.outer(S2, A2))), R.outer(S2, S2)]
    pws = [R.Tpowers(V, 3) for V in Vs]
    for k in range(3):
        for l in range(3):
            b = R.proj_bilinears(Vs[k], pws[l], R.LAG_SYM2)
            for Rr in RS:
                data[Rr][(k, l)].append(b[Rr])
    QA.append(Fr(R.Q2(A2)))
    QS.append(Fr(R.Q2(S2)))
say(f'   orbit Casimir data ({time.time() - T0:.0f} s)')


def fit(vals, deg):
    rows = []
    for (x, y) in PTS:
        s, p = x * x + y * y, x * x * y * y
        rows.append([s ** 4, s * s * p, p * p] if deg == 4 else [s * s, p])
    n = len(rows[0])
    M = sp.Matrix(rows[:n])
    sol = M.LUsolve(sp.Matrix([sp.Rational(v.numerator, v.denominator) for v in vals[:n]]))
    ok = all(sum(sol[k] * rows[i][k] for k in range(n)) == sp.Rational(vals[i].numerator, vals[i].denominator)
             for i in range(len(PTS)))
    return sol, ok


dl = sp.Symbol('delta', real=True)          # real: the J_R reality test needs it (first version lacked it)
z, zb = sp.symbols('zeta zetabar')
ok_fit = True
Mf = {}
for Rr in RS:
    for kl, vals in data[Rr].items():
        sre, o1 = fit([v[0] for v in vals], 4)
        sim, o2 = fit([v[1] for v in vals], 4)
        ok_fit &= o1 and o2
        Mf[(Rr, kl)] = (sre[0] + sre[1] * dl + sre[2] * dl ** 2) + sp.I * (sim[0] + sim[1] * dl + sim[2] * dl ** 2)
fA, oA = fit(QA, 2)
fS, oS = fit(QS, 2)
check('PS invariance: every orbit coefficient is a s^4 + b s^2 p + c p^2 (6 points, 3 used for the fit)', ok_fit and oA and oS)
QAf, QSf = fA[0] + fA[1] * dl, fS[0] + fS[1] * dl
check('sextet part of Q2 is proportional to delta', fS[0] == 0)


def Jsym(Rr, zz, zzb):
    return sp.expand(sum(zzb ** k * zz ** l * Mf[(Rr, (k, l))] for k in range(3) for l in range(3)))


lam = {Rr: sp.Symbol(f'l{Rr}') for Rr in RS}
RESULT = {}
for zn, zv in (('1', sp.Integer(1)), ('sqrt2', sp.sqrt(2)), ('2', sp.Integer(2))):
    Q2f = sp.expand(QAf + zv ** 2 * QSf)
    J = {Rr: sp.simplify(Jsym(Rr, zv, zv)) for Rr in RS}
    real_ok = all(sp.simplify(sp.im(J[Rr])) == 0 for Rr in RS)
    sum_ok = sp.simplify(sum(J.values()) - Q2f ** 2) == 0
    F = sum(lam[Rr] * J[Rr] for Rr in RS) / Q2f ** 2
    etaQ = sp.expand(sp.simplify(sp.diff(F, dl).subs(dl, 0)))
    etat = sp.expand(sp.simplify(sp.diff(sum(lam[Rr] * J[Rr] for Rr in RS), dl).subs(dl, 0) / Q2f.subs(dl, 0) ** 2))
    dFE = sp.expand(sp.simplify(F.subs(dl, sp.Rational(1, 4)) - F.subs(dl, 0)))
    jj = {Rr: sp.factor(sp.simplify(J[Rr] / Q2f ** 2)) for Rr in RS}
    say(f'\n   zeta = {zn}: Q2(delta)/Q2(0) = {sp.simplify(Q2f / Q2f.subs(dl, 0))}; J_R real {real_ok}; sum_R J_R = Q2^2 {sum_ok}')
    for Rr in RS:
        say(f'      j_{Rr} = {jj[Rr]}')
    cq = {Rr: sp.nsimplify(sp.simplify(etaQ.coeff(lam[Rr]))) for Rr in RS}
    ct = {Rr: sp.nsimplify(sp.simplify(etat.coeff(lam[Rr]))) for Rr in RS}
    ce = {Rr: sp.nsimplify(sp.simplify(dFE.coeff(lam[Rr]))) for Rr in RS}
    say('      eta_eff (Q) coefficients:', {Rr: str(cq[Rr]) for Rr in RS})
    say('      eta_eff (t) coefficients:', {Rr: str(ct[Rr]) for Rr in RS})
    say('      F(E) - F(D5) coefficients:', {Rr: str(ce[Rr]) for Rr in RS})
    RESULT[zn] = dict(cq=cq, ct=ct, ce=ce, J=J, Q2=Q2f)
    check(f'zeta = {zn}: J_R real, sum = Q2^2, eta coefficients sum to zero', real_ok and sum_ok
          and sp.simplify(sum(cq.values())) == 0)
claimed = {'1': {'54': 0, '1050': 1, '4125': 0, '2772': -1},
           '2': {'54': 0, '1050': sp.Rational(16, 9), '4125': sp.Rational(4, 9), '2772': sp.Rational(-20, 9)},
           'sqrt2': {'54': 0, '1050': sp.Rational(2, 3) + 4 * sp.sqrt(2) / 9, '4125': sp.Rational(4, 3) - 8 * sp.sqrt(2) / 9,
                     '2772': -2 + 4 * sp.sqrt(2) / 9}}
check('eta_eff (convention Q) equals the RESULTS values at zeta = 1, sqrt2, 2',
      all(sp.simplify(RESULT[zn]['cq'][Rr] - claimed[zn][Rr]) == 0 for zn in claimed for Rr in RS))
check('convention t: lam_1050 - 2 lam_2772 at zeta = 1 and (16/9, 4/9, -2/9) at zeta = 2, as reported',
      [RESULT['1']['ct'][Rr] for Rr in RS] == [0, 1, 0, -2]
      and [RESULT['2']['ct'][Rr] for Rr in RS] == [0, sp.Rational(16, 9), sp.Rational(4, 9), sp.Rational(-2, 9)])
j1 = {Rr: sp.simplify(RESULT['1']['J'][Rr] / RESULT['1']['Q2'] ** 2) for Rr in RS}
check('zeta = 1: j_54 = (7/20) d^2/(1-d/2)^2, j_1050 = d/(1-d/2), j_4125 = 0, Q2 ratio 1 - d/2',
      sp.simplify(j1['54'] - sp.Rational(7, 20) * dl ** 2 / (1 - dl / 2) ** 2) == 0
      and sp.simplify(j1['1050'] - dl / (1 - dl / 2)) == 0 and j1['4125'] == 0
      and sp.simplify(RESULT['1']['Q2'] / RESULT['1']['Q2'].subs(dl, 0) - (1 - dl / 2)) == 0)
check('F(E) - F(D5) at zeta = 1 = (1/35)(l54 - l2772) + (2/7)(l1050 - l2772)',
      [RESULT['1']['ce'][Rr] for Rr in RS] == [sp.Rational(1, 35), sp.Rational(2, 7), 0, sp.Rational(-11, 35)])
say(f'   ({time.time() - T0:.0f} s)')

# ------------------------------------------------------------------------------------------------ Hessian, general zeta
d5V = d5
ent = [IDX8[(c, 24)] for c in (3, 5, 6)]                             # c != c1 and r = r2
hess = {}
for k in ent:
    Bk = Bij[(min(w1, k), max(w1, k))]
    u2, s2 = R.PD2(Bk), R.PS2(Bk)                                    # 2u, 2s
    Lu = R.cadd((1, R.outer(d5V, u2)), (1, R.outer(u2, d5V)))
    Ls = R.cadd((1, R.outer(d5V, s2)), (1, R.outer(s2, d5V)))
    pu, ps = R.Tpowers(Lu, 3), R.Tpowers(Ls, 3)
    buu = R.proj_bilinears(Lu, pu, R.LAG_SYM2)
    bss = R.proj_bilinears(Ls, ps, R.LAG_SYM2)
    bus = R.proj_bilinears(Lu, ps, R.LAG_SYM2)                     # <L_u, P_R L_s>
    hess[k] = {Rr: (buu[Rr][0] / 4, bus[Rr][0] / 4, bus[Rr][1] / 4, bss[Rr][0] / 4) for Rr in RS}
same = all(hess[k] == hess[ent[0]] for k in ent)
check('the three entangling directions give identical Hessian entries', same)
Qd = R.Q2(d5V)
say('   Hessian at D5 on u + zeta s (a = h(u,u), b = h(u,s), c = h(s,s)):', {Rr: tuple(str(x) for x in hess[ent[0]][Rr]) for Rr in RS},
    f'Q2(D5) = {Qd}')
zr, zi = sp.symbols('zr zi', real=True)
zc = zr + sp.I * zi
etaH = {}
for Rr in ['54', '1050', '4125']:
    a_, br, bi, c_ = [sp.Rational(x.numerator, x.denominator) for x in hess[ent[0]][Rr]]
    h = a_ + 2 * sp.re(zc * (br + sp.I * bi)) + (zr ** 2 + zi ** 2) * c_
    etaH[Rr] = sp.factor(sp.expand(4 * h / Qd ** 2))
say('   closed form, every complex zeta: eta_eff = w54 (l54 - l2772) + w1050 (l1050 - l2772) + w4125 (l4125 - l2772), with',
    {Rr: str(v) for Rr, v in etaH.items()})
w1050_claim = ((2 + zr) ** 2 + zi ** 2) / 9
w4125_claim = 4 * ((1 - zr) ** 2 + zi ** 2) / 9
check('closed form: w54 = 0, w1050 = |2 + zeta|^2 / 9, w4125 = 4 |1 - zeta|^2 / 9 (so w1050 = 0 at zeta = -2, w4125 = 0 at zeta = 1)',
      etaH['54'] == 0 and sp.simplify(etaH['1050'] - w1050_claim) == 0 and sp.simplify(etaH['4125'] - w4125_claim) == 0)
check('Hessian closed form reproduces the orbit eta_eff at zeta = 1, sqrt2, 2',
      all(sp.simplify(etaH[Rr].subs({zr: zv, zi: 0}) - RESULT[zn]['cq'][Rr]) == 0
          for zn, zv in (('1', 1), ('sqrt2', sp.sqrt(2)), ('2', 2)) for Rr in ['54', '1050', '4125']))
say(f'   ({time.time() - T0:.0f} s)')

# ------------------------------------------------------------------------------------------------ (c) I4, spinor squares
def antisym5(z):
    T = np.zeros((10,) * 5, dtype=object)
    for k, I in enumerate(R.MEM):
        val = complex(z[0][k], z[1][k])
        if val == 0:
            continue
        for p in itertools.permutations(range(5)):
            T[tuple(I[q] for q in p)] = R.parity(list(p)) * (int(z[0][k]) + 1j * int(z[1][k]))
    return T


FOURS = list(itertools.combinations(range(10), 4))


def hol_pair(z):
    """(Sigma Sigma)_ab = sum_{c<d<e<f} Sigma_acdef Sigma_bcdef, exact Gaussian integers (Python complex of ints)."""
    zc_ = [complex(int(z[0][k]), int(z[1][k])) for k in range(R.D)]
    comp = {}
    for k, I in enumerate(R.MEM):
        comp[R.MASKS[k]] = zc_[k]
    X = [[0] * 10 for _ in range(10)]
    for F4 in FOURS:
        fm = sum(1 << i for i in F4)
        for a in range(10):
            if a in F4:
                continue
            va = comp[fm | (1 << a)] * R.parity([a] + list(F4))
            if va == 0:
                continue
            for b in range(10):
                if b in F4:
                    continue
                vb = comp[fm | (1 << b)] * R.parity([b] + list(F4))
                X[a][b] += va * vb
    return X


def I4(z):
    X = hol_pair(z)
    tot = sum(X[a][b] * X[a][b] for a in range(10) for b in range(10))
    return complex(tot)


okI4 = True
for trial in range(3):
    zeta_t = complex(rng.integers(-3, 4), rng.integers(-3, 4))
    hv = rng.integers(-2, 3, size=8) + 1j * rng.integers(-2, 3, size=8)
    Hh = np.outer(hv, hv)
    HSh, HDh = split(Hh)
    sig = to_pair(2 * BofH(HDh) + 2 * zeta_t * BofH(HSh))
    okI4 &= I4(sig) == 0
    trS = np.trace(np.array(hol_pair(sig), dtype=complex)[:6, :6])
    okI4 &= trS == 0
check('I4 = 0 and the holomorphic PS-singlet source tr_6 (Sigma Sigma) = 0 on iota_zeta(h h^T), random h in 8_R and '
      'random Gaussian zeta (exact)', okI4)
z126 = R.rand126(rng)
check('control: I4 != 0 at a random 126 point', I4(z126) != 0, f'I4 = {I4(z126)}')
CG1 = [C @ R.GAM[a] for a in range(10)]
okJ, ratios = True, []
for trial in range(3):
    p = np.zeros(32, complex)
    p[SIXTEEN] = rng.integers(-2, 3, 16) + 1j * rng.integers(-2, 3, 16)
    sig = to_pair(Bc(p, p))
    J, Q = R.J_all(sig)
    vvec = np.array([p @ M @ p for M in CG1])
    vv = int(round(np.sum(abs(vvec) ** 2)))
    okJ &= J['4125'] == 0 and R.in126(sig)
    okJ &= abs(np.sum(vvec * vvec)) < 1e-9                         # pure-spinor identity v.v = 0
    ratios.append(J['54'] / Fr(vv * vv) if vv else None)
check('for random psi in the whole 16: J_4125(B(psi, psi)) = 0 exactly and v.v = 0', okJ)
check('J_54(B(psi, psi)) = const x |v(psi)|^4 (one constant for all psi)', len(set(ratios)) == 1 and None not in ratios,
      f'constant {ratios[0]}')
say(f'   ({time.time() - T0:.0f} s)')

# ------------------------------------------------------------------------------------------------ (d) K channels, Fierz
sig0 = R.rand126(rng)
check('T = sum g (x) g has spectrum {15, 7, 1, -5} on Sigma (x) Sigma and {25, 17, 13, 7, 3, -3} on Sigma (x) conj(Sigma) '
      '(minimal polynomial annihilates, exact)', R.minpoly_check(R.outer(sig0, sig0), R.T_SYM2)
      and R.minpoly_check(R.outer_cj(sig0, sig0), R.T_PH))
Jrows, Krows = [], []
okpos = True
for _ in range(12):
    sig = R.rand126(rng)
    J, Q = R.J_all(sig)
    K, _ = R.K_all(sig)
    okpos &= all(v >= 0 for v in J.values()) and all(v >= 0 for v in K.values())
    okpos &= sum(J.values()) == Q * Q and sum(K.values()) == Q * Q
    Jrows.append([sp.Rational(J[r].numerator, J[r].denominator) for r in RS])
    Krows.append([sp.Rational(K[r].numerator, K[r].denominator) for r in RPS])
Jm, Km = sp.Matrix(Jrows), sp.Matrix(Krows)
check('J_R, K_R\' >= 0 and both sum to Q2^2 at 12 random points; ranks', okpos and Jm.rank() == 4 and Km.rank() == 4
      and Jm.row_join(Km).rank() == 4, f'{Jm.rank()}, {Km.rank()}, {Jm.row_join(Km).rank()}')
Fm = (Jm.T * Jm).inv() * Jm.T * Km
check('Fierz K = J F exact', Jm * Fm == Km)
F_claim = sp.Matrix([[sp.Rational(1, 126), sp.Rational(-3, 14), sp.Rational(1, 3), sp.Rational(22, 9), sp.Rational(-44, 7), sp.Rational(33, 7)],
                     [sp.Rational(1, 126), sp.Rational(-1, 10), sp.Rational(1, 6), sp.Rational(-22, 45), 0, sp.Rational(99, 70)],
                     [sp.Rational(1, 126), sp.Rational(-1, 70), sp.Rational(-2, 15), sp.Rational(1, 9), sp.Rational(18, 35), sp.Rational(18, 35)],
                     [sp.Rational(1, 126), sp.Rational(1, 14), sp.Rational(1, 6), sp.Rational(1, 9), sp.Rational(3, 7), sp.Rational(3, 14)]])
check('Fierz matrix equals the authors\' (independent basis, generators and projectors)', Fm == F_claim)
for zn in ('1', 'sqrt2', '2'):
    eK = {RPS[j]: sp.nsimplify(sp.simplify(sum(Fm[i, j] * RESULT[zn]['cq'][RS[i]] for i in range(4)))) for j in range(6)}
    say(f'   single-channel eta_eff of K_R\' alone at zeta = {zn}:', {k: str(v) for k, v in eK.items()})
    RESULT[zn]['etaK'] = eK

# ------------------------------------------------------------------------------------------------ (e) gauge-loop structure G
def Gquart(sig):
    Vr = np.array([R.act(g, sig[0]) for g in range(45)], dtype=object)
    Vi = np.array([R.act(g, sig[1]) for g in range(45)], dtype=object)
    M = Vr.dot(Vr.T) + Vi.dot(Vi.T)                                 # Re <L_a S, L_b S>, exact Python ints
    trM = int(sum(M[a, a] for a in range(45)))
    return int((M * M).sum()), trM


# G on random points: is it in span{K_1, K_210, K_770}? and its full K-span representation
Grows, K3rows = [], []
for i in range(8):
    sig = R.rand126(rng)
    G, trM = Gquart(sig)
    K, Q = R.K_all(sig)
    assert trM == 25 * Q
    Grows.append(sp.Integer(G))
    K3rows.append([sp.Rational(K[r].numerator, K[r].denominator) for r in ('1', '210', '770')])
K3 = sp.Matrix(K3rows)
alpha = (K3.T * K3).inv() * K3.T * sp.Matrix(Grows)
check('G = sum_AB (Re<L_A S, L_B S>)^2 lies in span{K_1, K_210, K_770} exactly (8 points), all coefficients >= 0',
      K3 * alpha == sp.Matrix(Grows) and all(a >= 0 for a in alpha), f'alpha_1, alpha_210, alpha_770 = {list(alpha)}')
# G on the orbit, every zeta through the pieces
Gdata = {(k, l): [] for k in range(3) for l in range(3)}
# G is quadratic in M_AB = Re<L_A S, L_B S>; S = A + zeta S'. Do it numerically-exact for zeta in {1, 2} and fit,
# and for zeta = sqrt2 through the polynomial in zeta (degree 4, real zeta): evaluate zeta = 0, +-1, +-2, 3 -> fit.
def G_on_orbit(zeta_int, x, y):
    A2, S2 = orbit_pieces(x, y)
    sig = (A2[0] + zeta_int * S2[0], A2[1] + zeta_int * S2[1])
    G, _ = Gquart(sig)
    return Fr(G), Fr(R.Q2(sig))


zs = [0, 1, -1, 2, -2, 3]
Gz = {}
for zi_ in zs:
    vals, qs = [], []
    for (x, y) in PTS:
        g_, q_ = G_on_orbit(zi_, x, y)
        vals.append(g_)
        qs.append(q_)
    sol, okf = fit(vals, 4)
    assert okf
    Gz[zi_] = sol[0] + sol[1] * dl + sol[2] * dl ** 2
zz = sp.Symbol('zz')
coef = sp.interpolate([(zi_, Gz[zi_]) for zi_ in zs[:5]], zz)
check('G on the orbit is a degree-4 polynomial in real zeta (fit on 5 values, checked on the 6th)',
      sp.simplify(coef.subs(zz, 3) - Gz[3]) == 0)
etaG = {}
for zn, zv in (('1', 1), ('sqrt2', sp.sqrt(2)), ('2', 2), ('0', 0)):
    Gf = sp.expand(coef.subs(zz, zv))
    Q2f = sp.expand(QAf + zv ** 2 * QSf)
    etaG[zn] = sp.nsimplify(sp.simplify(sp.diff(Gf / Q2f ** 2, dl).subs(dl, 0) / (Gf / Q2f ** 2).subs(dl, 0)))
say('   gauge-loop quartic G: (dG/G)/d delta at D5 along the orbit (relative eta of G):', {k: str(v) for k, v in etaG.items()})
check('eta(G) < 0 at zeta = 1, sqrt2 and 2: G/Q2^2 is maximal at D5 along the orbit', all(etaG[zn] < 0 for zn in ('1', 'sqrt2', '2')))
pred = {zn: sp.simplify(alpha[1] * RESULT[zn]['etaK']['210'] + alpha[2] * RESULT[zn]['etaK']['770']) for zn in ('1', 'sqrt2', '2')}
say('   eta(G) from the channel form alpha_210 eta(K_210) + alpha_770 eta(K_770) (absolute):', {k: str(v) for k, v in pred.items()})
say(f'\n{sum(ok for _, ok in RES)}/{len(RES)} referee checks passed; failures: {[n for n, ok in RES if not ok]}')
say(f'run time {time.time() - T0:.0f} s')
OUT.close()
