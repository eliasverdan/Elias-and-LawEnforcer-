"""rc3_54_signphi.py -- referee check 3 (independent code; imports only ref_core, ref_arena):
  (a) Phi . Sigmabar Sigma: the symmetric part of (Sigmabar Sigma)_ab is proportional to delta_ab (54 not in 126 x 126bar);
  (b) H3 = Phi_ac Phi_bd N_ab,cd: SO(10) invariance, block values at Phi0 = diag(a 1_6, -b 1_4), the singlet sources,
      the quadratic splitting;
  (c) sign Phi insertions projected on the 126: one index (derivation), two indices, five indices (the coordinator's
      relay of the scoping referee's S3);
  (d) a dimension-5 polynomial operator with ONE Phi, tr(J Phi J) with J the 45 current: is it trivial on the arena,
      and does it enter eta_eff at first order in delta?  (bears on NOTE §4's O(M54^2/Lambda^2));
  (e) Delta eta_thr recomputed by direct evaluation of the sources on orbit points, symbolic in g1..g4, for V_ref.
Output: rc3_54_signphi_output.txt."""
import sys, pathlib, itertools, time
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_core as R
import ref_arena as A

OUT = open(HERE / 'rc3_54_signphi_output.txt', 'w', encoding='utf-8')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.write(s + '\n')


RES = []


def check(name, ok, detail=''):
    RES.append((name, bool(ok)))
    say(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f'  ({detail})' if detail else ''))


T0 = time.time()
rng = np.random.default_rng(9090)
PAIRS = [(a, b) for a in range(10) for b in range(10) if a != b]
PIDX = {p: k for k, p in enumerate(PAIRS)}
THREES = list(itertools.combinations(range(10), 3))
FOURS = list(itertools.combinations(range(10), 4))


def comp(sig, idx):
    """antisymmetric component Sigma_{i1..i5} (Python complex of ints) for an index list with distinct entries."""
    m = sum(1 << i for i in idx)
    k = R.POS[m]
    return R.parity(list(idx)) * complex(int(sig[0][k]), int(sig[1][k]))


def sigma_pairs(sig):
    """s[(a,b), M] = Sigma_{a b M} (100 x 120, object complex)."""
    s = np.zeros((len(PAIRS), len(THREES)), dtype=object)
    for p, (a, b) in enumerate(PAIRS):
        for t, M in enumerate(THREES):
            if a in M or b in M:
                s[p, t] = 0
            else:
                s[p, t] = comp(sig, [a, b] + list(M))
    return s


def Nmat(sig):
    s = sigma_pairs(sig)
    sc = np.vectorize(lambda z: z.conjugate() if isinstance(z, complex) else z, otypes=[object])(s)
    return sc.dot(s.T)                                              # N[(ab),(cd)] = sum_M conj(S_abM) S_cdM


def H3(Nm, Phi, Psi=None):
    """H3(Phi, Psi) = (1/2) sum (Phi_ac Psi_bd + Psi_ac Phi_bd) N_ab,cd (Psi = Phi by default); exact for rational Phi."""
    if Psi is None:
        Psi = Phi
    tot = 0
    for (a, b), p in PIDX.items():
        for (c, d), q in PIDX.items():
            w = Phi[a][c] * Psi[b][d] + Psi[a][c] * Phi[b][d]
            if w:
                tot += w * Nm[p, q]
    return tot / 2


def herm_pair(sig):
    """(Sigmabar Sigma)_ab = sum_{F4} conj(Sigma_{a F4}) Sigma_{b F4} (10 x 10)."""
    tau = np.zeros((10, len(FOURS)), dtype=object)
    for a in range(10):
        for f, F4 in enumerate(FOURS):
            tau[a, f] = 0 if a in F4 else comp(sig, [a] + list(F4))
    tc = np.vectorize(lambda z: z.conjugate() if isinstance(z, complex) else z, otypes=[object])(tau)
    return tc.dot(tau.T)


def diag(vals):
    return [[vals[i] if i == j else 0 for j in range(10)] for i in range(10)]


# ------------------------------------------------------------------------------------------------ (a)
ok = True
for _ in range(3):
    sig = R.rand126(rng)
    X = herm_pair(sig)
    Q = R.Q2(sig)
    for a in range(10):
        for b in range(10):
            sym = (X[a, b] + X[b, a]) / 2
            target = (Fr(Q * 4, 10) if a == b else 0)                # (Sigmabar Sigma)_aa summed = 4 Q2? check below
            ok &= (complex(sym).imag == 0)
            _ = target
    trX = sum(X[a, a] for a in range(10))
    offsym = max(abs(complex(X[a, b] + X[b, a])) for a in range(10) for b in range(10) if a != b)
    diagv = set(complex(X[a, a]).real for a in range(10))
    ok &= offsym == 0 and len(diagv) == 1
check('the symmetric part of (Sigmabar Sigma)_ab is a multiple of delta_ab (54 absent from 126 x 126bar): a Phi coupling '
      'to Sigmabar Sigma exists only through tr Phi; a single-index sign Phi insertion on Sigma is universal', ok,
      f'diagonal value / Q2 = {Fr(int(list(diagv)[0]), Q)}')

# ------------------------------------------------------------------------------------------------ (b) H3 blocks
def rand_block(f):
    z = R.rand126(rng)
    return f(z)


blocks = {'S': R.PS2, 'Delta': R.PD2, 'L': R.PL2, '15': R.P15x2}
Nb, Qb = {}, {}
for nm, f in blocks.items():
    v = rand_block(f)
    Nb[nm] = Nmat(v)
    Qb[nm] = R.Q2(v)
a_, b_ = sp.symbols('a b', positive=True)
vals = {}
for nm in blocks:
    pts = {}
    for (aa, bb) in ((1, 0), (0, 1), (1, 1), (2, 3)):
        Phi0 = diag([aa] * 6 + [-bb] * 4)
        pts[(aa, bb)] = Fr(int(round(complex(H3(Nb[nm], Phi0)).real)), Qb[nm])
    c_aa, c_bb = pts[(1, 0)], pts[(0, 1)]
    c_ab = pts[(1, 1)] - c_aa - c_bb
    rat = lambda f: sp.Rational(f.numerator, f.denominator)
    expr = rat(c_aa) * a_ ** 2 + rat(c_ab) * a_ * b_ + rat(c_bb) * b_ ** 2
    okq = rat(pts[(2, 3)]) == expr.subs({a_: 2, b_: 3})
    vals[nm] = (expr, okq)
    say(f'   H3(Phi0)/Q2 on block {nm}: {expr}  (quadratic form checked at a third point: {okq})')
claimed = {'Delta': 6 * a_ ** 2 - 12 * a_ * b_ + 2 * b_ ** 2, 'S': 10 * a_ ** 2 - 4 * a_ * b_ + 6 * b_ ** 2,
           'L': 6 * a_ ** 2 - 12 * a_ * b_ + 2 * b_ ** 2, '15': 7 * a_ ** 2 - 10 * a_ * b_ + 3 * b_ ** 2}
check('H3(Phi0) block values equal the RESULTS (Delta = L by D-parity); splitting m2_S - m2_Delta = 4 g4 (a + b)^2',
      all(sp.expand(vals[nm][0] - claimed[nm]) == 0 and vals[nm][1] for nm in claimed)
      and sp.factor(vals['S'][0] - vals['Delta'][0]) == 4 * (a_ + b_) ** 2)
# singlet sources dH3/ds1 (E6), dH3/ds2 (E4) at Phi0 = 2 H3(Phi0, E)
E6, E4 = diag([1] * 6 + [0] * 4), diag([0] * 6 + [1] * 4)
srcs = {}
for nm in ('Delta', 'S', '15'):
    row = []
    for (aa, bb) in ((1, 0), (0, 1)):
        Phi0 = diag([aa] * 6 + [-bb] * 4)
        row.append(tuple(Fr(int(round(complex(2 * H3(Nb[nm], Phi0, E)).real)), Qb[nm]) for E in (E6, E4)))
    srcs[nm] = row
say('   singlet sources (dH3/ds1, dH3/ds2)/Q2 at (a,b) = (1,0) and (0,1):', {k: [tuple(str(x) for x in r) for r in v] for k, v in srcs.items()})
check('singlet sources: Delta (12a - 12b, 12a - 4b), S (20a - 4b, 4a - 12b), 15 (14a - 10b, 10a - 6b), as reported',
      srcs['Delta'] == [(12, 12), (-12, -4)] and srcs['S'] == [(20, 4), (-4, -12)] and srcs['15'] == [(14, 10), (-10, -6)])
# SO(10) invariance of H3 (float, finite rotation)
from scipy.linalg import expm
Lv = np.zeros((10, 10))
th = rng.normal(size=45)
for g, (a, b) in enumerate(R.GENS):
    Lv[b, a] += th[g]                                               # my L_ab: e_a -> e_b
    Lv[a, b] -= th[g]
O = expm(0.3 * Lv)
sig = R.rand126(rng)
sigc = sig[0] + 1j * sig[1]
L5 = np.zeros((R.D, R.D))
for J, IJ in enumerate(R.MEM):
    for K, IK in enumerate(R.MEM):
        L5[J, K] = np.linalg.det(O[np.ix_(IJ, IK)])
sig_rot = L5 @ sigc
Phir = rng.normal(size=(10, 10)); Phir = Phir + Phir.T


def H3_float(sv, Phi):
    s = np.zeros((len(PAIRS), len(THREES)), complex)
    for p, (a, b) in enumerate(PAIRS):
        for t, M in enumerate(THREES):
            if a in M or b in M:
                continue
            idx = [a, b] + list(M)
            s[p, t] = R.parity(idx) * sv[R.POS[sum(1 << i for i in idx)]]
    Nf = s.conj() @ s.T
    tot = 0
    for (a, b), p in PIDX.items():
        for (c, d), q in PIDX.items():
            tot += Phi[a, c] * Phi[b, d] * Nf[p, q]
    return tot


h0 = H3_float(sigc, Phir)
h1 = H3_float(sig_rot, O @ Phir @ O.T)
check('H3 is SO(10)-invariant (finite rotation, float)', abs(h0 - h1) < 1e-8 * abs(h0), f'{h0.real:.6f} vs {h1.real:.6f}')
say(f'   ({time.time() - T0:.0f} s)')

# ------------------------------------------------------------------------------------------------ (c) sign Phi insertions
s6 = [1] * 6 + [-1] * 4
ins = {'one index (derivation)': lambda I: sum(s6[i] for i in I),
       'two indices (sum_{i<j} s_i s_j)': lambda I: sum(s6[i] * s6[j] for i, j in itertools.combinations(I, 2)),
       'five indices (Lambda^5 S)': lambda I: int(np.prod([s6[i] for i in I]))}
for nm, fn in ins.items():
    diagvals = np.array([fn(I) for I in R.MEM], dtype=np.int64)
    res = {}
    for bn, f in blocks.items():
        v = rand_block(f)
        Xv = (diagvals * v[0], diagvals * v[1])
        Pv = R.proj126x2(Xv)                                        # 2 P_126 X v
        num = R.cinner(v, Pv)[0]                                    # <v, 2 P X v> = 2 <v, X v>, v in the 126
        res[bn] = Fr(num, 2 * R.Q2(v))
        # X acts as a scalar on the block: 2 P X v = 2 res v exactly
        scal_ok = all(np.array_equal(Pv[c] * res[bn].denominator, 2 * res[bn].numerator * v[c]) for c in (0, 1))
        assert scal_ok, (nm, bn)
    say(f'   {nm}: on the 126 = {{{", ".join(f"{k}: {v}" for k, v in res.items())}}}')
    if nm.startswith('two'):
        check('two-index sign Phi insertion: +6 (6,1,1), 0 (15,2,2), -2 on both decuplets (the scoping referee\'s S3)',
              res == {'S': 6, 'Delta': -2, 'L': -2, '15': 0})
        check('it is H3(sign Phi0) / 2: the two-index insertion is the renormalisable g4 (770) structure',
              all(2 * sp.Rational(res[k].numerator, res[k].denominator) == claimed[k].subs({a_: 1, b_: 1}) for k in ('S', 'Delta', '15')))
    if nm.startswith('one'):
        check('one-index (derivation) insertion acts as the identity on the 126', set(res.values()) == {1})
    if nm.startswith('five'):
        check('five-index insertion is the theta-grading: +1 on (6,1,1) and the decuplets, -1 on (15,2,2)',
              res == {'S': 1, 'Delta': 1, 'L': 1, '15': -1})
say(f'   ({time.time() - T0:.0f} s)')

# ------------------------------------------------------------------------------------------------ (d) one Phi in a quartic
def currents(sig):
    Jc = {}
    for g, (a, b) in enumerate(R.GENS):
        Lsig = (R.act(g, sig[0]), R.act(g, sig[1]))
        Jc[(a, b)] = R.cinner(sig, Lsig)                            # <Sigma, L_ab Sigma>, purely imaginary
    return Jc


def Qone(sig):
    """5 tr(J S0~ J) with S0~ = sign Phi0 - 1/5 (the PS-singlet direction of the 54), J_ab = <Sigma, L_ab Sigma>:
    sum_{a<b} (5 s_a + 5 s_b - 2) |J_ab|^2. (First version used S0 itself; its slope is exactly 0 because the 54 part and
    the SO(10)-invariant part -(1/5) tr J^2 cancel: rc3b. The 54 part is what one Phi adds beyond SO(10) invariants.)"""
    Jc = currents(sig)
    assert all(v[0] == 0 for v in Jc.values())
    return sum((5 * s6[a] + 5 * s6[b] - 2) * Jc[(a, b)][1] ** 2 for (a, b) in Jc)


def K45(sig):
    Jc = currents(sig)
    return sum(v[1] ** 2 for v in Jc.values())


# (i) on arena points: mixed (6,2,2) currents vanish; rank test against the SO(10) J_R
rows, rows_c = [], []
okmix = True
for _ in range(9):
    hv = rng.integers(-2, 3, size=8) + 1j * rng.integers(-2, 3, size=8)
    Hm = np.zeros((8, 8), complex)
    for i in range(8):
        for j in range(i, 8):
            Hm[i, j] = Hm[j, i] = complex(rng.integers(-1, 2), rng.integers(-1, 2))
    z = np.zeros(R.D, complex)
    for i in range(8):
        for j in range(8):
            if Hm[i, j] != 0:
                bb = A.Bpair(i, j)
                z += Hm[i, j] * (bb[0] + 1j * bb[1])
    sig = A.to_pair(z)                                              # zeta = 1 arena point (general, not rank one)
    Jc = currents(sig)
    okmix &= all(Jc[(a, b)] == (0, 0) for (a, b) in Jc if a < 6 <= b)
    J, Q = R.J_all(sig)
    rows.append([sp.Rational(J[r].numerator, J[r].denominator) for r in ('54', '1050', '4125', '2772')] + [sp.Integer(Qone(sig))])
    rows_c.append([sp.Rational(J[r].numerator, J[r].denominator) for r in ('54', '1050', '4125', '2772')] + [sp.Integer(K45(sig))])
M1, Mc = sp.Matrix(rows), sp.Matrix(rows_c)
check('on the arena the mixed (6,2,2) currents vanish', okmix)
check('control: the SO(10)-invariant sum_ab |J_ab|^2 (the 45 channel) lies in span{J_R} on the arena', Mc.rank() == 4,
      f'rank {Mc.rank()}')
check('tr(J S0~ J) (one Phi joining two 45 currents) restricted to the arena is NOT in span{J_R}: not trivial on the arena',
      M1.rank() == 5, f'rank {M1.rank()}')
# (ii) its first-order slope on the rank-one orbit
PTS = [(1, 0), (1, 1), (1, 2), (2, 3), (1, 3), (4, 1)]
dl = sp.Symbol('delta', real=True)


def fit4(vals):
    rws = [[(x * x + y * y) ** 4, (x * x + y * y) ** 2 * x * x * y * y, (x * y) ** 4] for (x, y) in PTS]
    sol = sp.Matrix(rws[:3]).LUsolve(sp.Matrix([sp.Rational(v.numerator, v.denominator) for v in vals[:3]]))
    okf = all(sum(sol[k] * rws[i][k] for k in range(3)) == sp.Rational(vals[i].numerator, vals[i].denominator) for i in range(len(PTS)))
    return sol[0] + sol[1] * dl + sol[2] * dl ** 2, okf


def fit2(vals):
    rws = [[(x * x + y * y) ** 2, x * x * y * y] for (x, y) in PTS]
    sol = sp.Matrix(rws[:2]).LUsolve(sp.Matrix([sp.Rational(v.numerator, v.denominator) for v in vals[:2]]))
    okf = all(sum(sol[k] * rws[i][k] for k in range(2)) == sp.Rational(vals[i].numerator, vals[i].denominator) for i in range(len(PTS)))
    return sol[0] + sol[1] * dl, okf


zz = sp.Symbol('zz')
Qz, Q2z = {}, {}
okfit = True
for zi in (0, 1, -1, 2, -2, 3):
    qv, q2v = [], []
    for (x, y) in PTS:
        sg = A.orbit_point(x, y, zi)
        qv.append(Fr(Qone(sg)))
        q2v.append(Fr(R.Q2(sg)))
    f1, o1 = fit4(qv)
    f2, o2 = fit2(q2v)
    okfit &= o1 and o2
    Qz[zi], Q2z[zi] = f1, f2
polyQ = sp.interpolate([(zi, Qz[zi]) for zi in (0, 1, -1, 2, -2)], zz)
polyQ2 = sp.interpolate([(zi, Q2z[zi]) for zi in (0, 1, -1, 2, -2)], zz)
okfit &= sp.simplify(polyQ.subs(zz, 3) - Qz[3]) == 0
check('tr(J S0~ J) on the orbit: PS-invariant fit in (s, p) and polynomial in zeta', okfit)
slopes = {}
for zn, zv in (('1', 1), ('sqrt2', sp.sqrt(2)), ('2', 2)):
    F1 = sp.expand(polyQ.subs(zz, zv)) / sp.expand(polyQ2.subs(zz, zv)) ** 2
    slopes[zn] = sp.nsimplify(sp.simplify(sp.diff(F1, dl).subs(dl, 0)))
    say(f'   zeta = {zn}: 5 tr(J S0~ J)/Q2^2 at D5 = {sp.nsimplify(sp.simplify(F1.subs(dl, 0)))}, first-order slope d/d delta = {slopes[zn]}')
check('the 54 part of the one-Phi (dimension-5) operator tr(J Phi J) enters eta_eff at FIRST order in delta at every zeta '
      '(so polynomial couplings break the SO(10) relations on eta at O(M54/Lambda), not O(M54^2/Lambda^2))',
      all(slopes[z] != 0 for z in slopes))
say(f'   ({time.time() - T0:.0f} s)')

# ------------------------------------------------------------------------------------------------ (e) Delta eta_thr
g1, g2, g3, g4 = sp.symbols('g1 g2 g3 g4')
s1, s2 = sp.symbols('s1 s2')
xx, yy = 1 + s1, -1 + s2
Vref = sp.Rational(1, 4) * (6 * xx ** 2 + 4 * yy ** 2 - 10) ** 2 + sp.Rational(1, 8) * (6 * (xx ** 2 - 1) ** 2 + 4 * (yy ** 2 - 1) ** 2)
Kref = sp.Matrix([[sp.diff(Vref, u, v).subs({s1: 0, s2: 0}) for v in (s1, s2)] for u in (s1, s2)])
grad = [sp.diff(Vref, u).subs({s1: 0, s2: 0}) for u in (s1, s2)]
check('V_ref (a = b = 1, k1 = 1, k2 = 1/2): stationary, singlet Hessian [[78, -48], [-48, 36]]',
      grad == [0, 0] and Kref == sp.Matrix([[78, -48], [-48, 36]]))
Phi0 = diag([1] * 6 + [-1] * 4)
trP = 2
res_thr = {}
for zn, zi in (('1', 1), ('2', 2)):
    Jfun = {0: [], 1: []}
    q2s = []
    for (x, y) in PTS[:4]:
        sg = A.orbit_point(x, y, zi)
        Nm = Nmat(sg)
        Q = R.Q2(sg)
        q2s.append(Fr(Q))
        hE6 = Fr(int(round(complex(2 * H3(Nm, Phi0, E6)).real)))
        hE4 = Fr(int(round(complex(2 * H3(Nm, Phi0, E4)).real)))
        Jfun[0].append((Q, hE6))
        Jfun[1].append((Q, hE4))
    # J_k / Q2 = U_k + g4 * hE/Q2 ; hE/Q2 as a function of delta: fit hE = alpha s^2 + beta p, Q2 likewise
    rws = [[(x * x + y * y) ** 2, x * x * y * y] for (x, y) in PTS[:4]]
    Ms = sp.Matrix(rws[:2])
    def lin(vals):
        sol = Ms.LUsolve(sp.Matrix([sp.Rational(v.numerator, v.denominator) for v in vals[:2]]))
        ok_ = all(sum(sol[k] * rws[i][k] for k in range(2)) == sp.Rational(vals[i].numerator, vals[i].denominator) for i in range(len(rws)))
        assert ok_
        return sol[0] + sol[1] * dl
    Qf = lin(q2s)
    hf = [lin([t[1] for t in Jfun[k]]) for k in (0, 1)]
    U = [6 * g1 + 2 * g2 * trP * 6 + 2 * g3 * 6, 4 * g1 + 2 * g2 * trP * 4 + 2 * g3 * (-4)]
    Jv = sp.Matrix([U[k] + g4 * hf[k] / Qf for k in (0, 1)])           # J/Q2
    Fthr = -sp.Rational(1, 2) * (Jv.T * Kref.inv() * Jv)[0, 0]
    dth = sp.factor(sp.simplify(sp.diff(Fthr, dl).subs(dl, 0)))
    res_thr[zn] = dth
    say(f'   zeta = {zn}: Delta eta_thr = {dth}')
claim = lambda zv: sp.Rational(16, 21) * zv ** 2 * g4 * (4 * g1 + 16 * g2 - 2 * g3 + 5 * g4)
check('Delta eta_thr = (16 zeta^2/21) g4 (4 g1 + 16 g2 - 2 g3 + 5 g4) at zeta = 1 and 2 (direct source evaluation on the orbit)',
      all(sp.expand(res_thr[zn] - claim(zv)) == 0 for zn, zv in (('1', 1), ('2', 2))))
check('T+ and T- (g3 = +-1/10, g4 = 1/100, g1 = g2 = 0): -1/875 and +1/525 at zeta = 1',
      res_thr['1'].subs({g1: 0, g2: 0, g3: sp.Rational(1, 10), g4: sp.Rational(1, 100)}) == sp.Rational(-1, 875)
      and res_thr['1'].subs({g1: 0, g2: 0, g3: sp.Rational(-1, 10), g4: sp.Rational(1, 100)}) == sp.Rational(1, 525))
say(f'\n{sum(ok for _, ok in RES)}/{len(RES)} referee checks passed; failures: {[n for n, ok in RES if not ok]}')
say(f'run time {time.time() - T0:.0f} s')
OUT.close()
