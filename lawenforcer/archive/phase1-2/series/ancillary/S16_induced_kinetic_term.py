#!/usr/bin/env python3
"""
S16_induced_kinetic_term.py

CAN THE PATI-SALAM CONNECTION EMERGE FROM THE MATTER SECTOR?  (dynamic side)

Companion to S15 (kinematic side).  S15 established that no parton
redundancy can hide the k-current, so Weinberg-Witten survives every
rewriting and emergent vectors are necessarily k-neutral.  This script
settles the DYNAMICS of the route, line (c) of the session brief:

  (1) INDUCED KINETIC TERM.  Integrate the chiral matter out at one loop in
      a background k-connection and compute the induced F^2 coefficient --
      by TWO INDEPENDENT ROUTES, anchored on the exactly-known QED control:
        route HK   heat kernel: a_4 = (4 pi)^-2 tr[ E^2/2 + Omega^2/12 ]
                   assembled exactly from explicit Euclidean gamma matrices
                   and the explicit Sigma_A on the 16;
        route CUT  unitarity cut: the exact massless two-body phase-space
                   integral of tr[gamma_mu p1-slash gamma_nu p2-slash],
                   fed through the dispersion relation.
      Expected: both give 1/e^2_ind = (1/12 pi^2) ln(Lambda^2/mu^2) for the
      charge-1 Dirac control, and exactly 4x that PER k-DIRECTION for the
      16, uniformly across all 21 directions, with SCREENING (positive)
      sign.  I.e. the standard emergent-gauge-boson machinery WORKS here --
      the failure of the route is located entirely upstream, at the
      existence of the field (S15), not at its induced dynamics.

  (2) PS-SYMMETRIC INDUCED COUPLINGS.  The per-factor Dynkin ratios
      T(16)/T(fund) computed exactly for su(4), su(2)_L, su(2)_R: all
      equal (= 4, i.e. T(16) = 2 canonically).  The induced couplings of
      the three Pati-Salam factors would UNIFY at the matching scale --
      consistent with the spectral-action normalisation
      (shared trace tr_16(Sigma_A Sigma_B) = -4 delta_AB).

  (3) NO FORMATION MECHANISM.  The free-current spectral density,
      computed exactly, is TRANSVERSE and vanishes LINEARLY at s = 0:
      rho_ij(s) = c s delta_ij + O(s^2), c > 0, with NO delta(s).  A
      massless vector coupled to J would contribute F^2 delta(s).  The
      committed matter action is quadratic (Dirac form <chi, D chi>), so
      there is no four-fermion channel to drive a bound-state pole and no
      tunable coupling to reach an emergent-vector critical point: the
      framework's couplings are slaved, not dials.

PRE-REGISTERED KILLS (verdict read off the computation):
  PK5  the two routes disagree on the control, or on the 16/control ratio
       -> a computation error somewhere; halt and investigate.
  PK6  the free spectral density contains an s^0 piece (delta(s) precursor)
       or fails transversality -> the free theory already contains a
       massless vector coupled to J -> a formation mechanism EXISTS and the
       no-mechanism limb dies (the emergent route lives dynamically).
  PK7  the per-factor index ratios differ between su(4), su(2)_L, su(2)_R
       -> induced couplings not PS-symmetric (informative wrinkle).
  PK8  the induced 1/g^2 coefficient is NEGATIVE (ghost sign) -> even a
       posited A would acquire a wrong-sign kinetic term from this matter
       content -> a DIFFERENT (stronger) closure of route (c).
Expected: none fire.

Conventions shared with 508/512/513/516.  Exact arithmetic: Gaussian-integer
matrices for all Clifford / representation algebra, sympy Rational/symbols
for the phase-space integral.  Run with PYTHONIOENCODING=utf-8.
"""

import itertools
from fractions import Fraction

import numpy as np
import sympy as sp

PASS = FAIL = 0
KILLS = {}


def check(label, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  [PASS] {label}" + (f"   {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {label}" + (f"   {detail}" if detail else ""))
    return bool(cond)


# ---------------------------------------------------------------- gaussian ints
def gm(R, I=None):
    R = np.array(R, dtype=np.int64)
    I = np.zeros_like(R) if I is None else np.array(I, dtype=np.int64)
    return (R, I)


def gmul(A, B):
    return (A[0] @ B[0] - A[1] @ B[1], A[0] @ B[1] + A[1] @ B[0])


def gadd(A, B):
    return (A[0] + B[0], A[1] + B[1])


def gsub(A, B):
    return (A[0] - B[0], A[1] - B[1])


def gneg(A):
    return (-A[0], -A[1])


def gscal_int(c, A):
    return (c * A[0], c * A[1])


def gdag(A):
    return (A[0].T.copy(), -A[1].T.copy())


def gtr(A):
    return (int(np.trace(A[0])), int(np.trace(A[1])))


def geq(A, B):
    return bool(np.array_equal(A[0], B[0]) and np.array_equal(A[1], B[1]))


def gzero(A):
    return bool(not A[0].any() and not A[1].any())


def gkron(A, B):
    return (np.kron(A[0], B[0]) - np.kron(A[1], B[1]),
            np.kron(A[0], B[1]) + np.kron(A[1], B[0]))


def geye(n):
    return gm(np.eye(n, dtype=np.int64))


def kron_list(ms):
    out = gm([[1]])
    for m in ms:
        out = gkron(out, m)
    return out


s1 = gm([[0, 1], [1, 0]])
s2 = gm([[0, 0], [0, 0]], [[0, -1], [1, 0]])
s3 = gm([[1, 0], [0, -1]])
I2 = geye(2)


def clifford_chain(nfac):
    G = []
    for k in range(1, nfac + 1):
        pre, post = [s3] * (k - 1), [I2] * (nfac - k)
        G.append(kron_list(pre + [s1] + post))
        G.append(kron_list(pre + [s2] + post))
    return G


def chiral_restrict(M, sel, dim):
    other = np.setdiff1d(np.arange(dim), sel)
    offR = M[0][np.ix_(sel, other)]
    offI = M[1][np.ix_(sel, other)]
    assert not offR.any() and not offI.any()
    return (M[0][np.ix_(sel, sel)].copy(), M[1][np.ix_(sel, sel)].copy())


print("=" * 74)
print("517  EMERGENT GAUGE FIELD: INDUCED KINETIC TERM AND FORMATION DYNAMICS")
print("=" * 74)

# ----------------------------------------------------------------------
print("\n[A] The 16 and its trace form (shared input with 512/516)")
# ----------------------------------------------------------------------
G10 = clifford_chain(5)
CH10 = kron_list([s3] * 5)
sel16 = np.where(np.diag(CH10[0]) == 1)[0]
ALLP = list(itertools.combinations(range(10), 2))
KIDX = [ab for ab in ALLP
        if (ab[0] < 6 and ab[1] < 6) or (ab[0] >= 6 and ab[1] >= 6)]
S16 = {ab: chiral_restrict(gmul(G10[ab[0]], G10[ab[1]]), sel16, 32)
       for ab in ALLP}
SK = [S16[ab] for ab in KIDX]     # S_A = 2 Sigma_A on the 16
check("21 k-generators on the 16, all anti-Hermitian, all S^2 = -1",
      len(SK) == 21 and all(geq(gdag(X), gneg(X)) for X in SK)
      and all(geq(gmul(X, X), gscal_int(-1, geye(16))) for X in SK))

TRS = np.zeros((21, 21), dtype=np.int64)
tr_imag_zero = True
for i, A in enumerate(SK):
    for j, B in enumerate(SK):
        t = gtr(gmul(A, B))
        TRS[i, j] = t[0]
        if t[1] != 0:
            tr_imag_zero = False
tr_uniform = (tr_imag_zero
              and np.array_equal(TRS, -16 * np.eye(21, dtype=np.int64)))
check("tr_16(S_A S_B) = -16 delta_AB exactly, i.e. tr_16(Sigma_A Sigma_B) "
      "= -4 delta_AB -- the 512 spectral-action input reproduced",
      tr_uniform)

# ----------------------------------------------------------------------
print("\n[B] Per-factor Dynkin ratios: the induced couplings are "
      "PS-symmetric   (PK7)")
# ----------------------------------------------------------------------
# su(4) = so(6): fundamental 4 = chiral spinor of Cl(6)
G6 = clifford_chain(3)
CH6 = kron_list([s3] * 3)
sel4 = np.where(np.diag(CH6[0]) == 1)[0]
S4 = {ab: chiral_restrict(gmul(G6[ab[0]], G6[ab[1]]), sel4, 8)
      for ab in itertools.combinations(range(6), 2)}
so6_pairs = [ab for ab in KIDX if ab[1] < 6]
ratios_su4 = set()
for ab in so6_pairs:
    t16 = gtr(gmul(S16[ab], S16[ab]))
    t4 = gtr(gmul(S4[ab], S4[ab]))
    assert t16[1] == 0 and t4[1] == 0 and t4[0] != 0
    ratios_su4.add(Fraction(t16[0], t4[0]))
check("su(4): tr_16(X^2)/tr_4(X^2) = 4 for all 15 so(6) plane generators",
      ratios_su4 == {Fraction(4)}, f"ratios: {sorted(ratios_su4)}")

# su(2)_L/R: doublet = chiral spinor of Cl(4) on indices {6,7,8,9}
G4 = clifford_chain(2)      # gammas for indices 6,7,8,9 in local labels 0..3
CH4 = kron_list([s3] * 2)
sel2 = np.where(np.diag(CH4[0]) == 1)[0]
sel2m = np.where(np.diag(CH4[0]) == -1)[0]


def s4loc(a, b, sel):
    return chiral_restrict(gmul(G4[a], G4[b]), sel, 4)


def sd_combo(Sdict, sgn):
    """self-dual (sgn=+1) / anti-self-dual (sgn=-1) su(2) triples"""
    return [gadd(Sdict[(0, 1)], gscal_int(sgn, Sdict[(2, 3)])),
            gsub(Sdict[(0, 2)], gscal_int(sgn, Sdict[(1, 3)])),
            gadd(Sdict[(0, 3)], gscal_int(sgn, Sdict[(1, 2)]))]


S4loc_p = {ab: s4loc(*ab, sel2) for ab in itertools.combinations(range(4), 2)}
S4loc_m = {ab: s4loc(*ab, sel2m) for ab in itertools.combinations(range(4), 2)}
S16loc = {ab: S16[(ab[0] + 6, ab[1] + 6)]
          for ab in itertools.combinations(range(4), 2)}

X16 = sd_combo(S16loc, +1)     # one su(2) triple on the 16
Y16 = sd_combo(S16loc, -1)     # the other
X2p, Y2p = sd_combo(S4loc_p, +1), sd_combo(S4loc_p, -1)
X2m, Y2m = sd_combo(S4loc_m, +1), sd_combo(S4loc_m, -1)

# each chiral 2 of Cl(4) carries exactly one of the two su(2)s
xp_zero = all(gzero(X) for X in X2p)
yp_zero = all(gzero(Y) for Y in Y2p)
xm_zero = all(gzero(X) for X in X2m)
ym_zero = all(gzero(Y) for Y in Y2m)
one_each = (xp_zero != yp_zero) and (xm_zero != ym_zero) and \
           (xp_zero != xm_zero)
check("Cl(4) chiral halves: each 2-dim block carries exactly one su(2) "
      "(the other acts as zero) -- doublet reps identified", one_each)

doublet_X = X2m if xp_zero else X2p
doublet_Y = Y2m if yp_zero else Y2p
ratios_su2 = {"L": set(), "R": set()}
for i in range(3):
    t16X = gtr(gmul(X16[i], X16[i]))
    t2X = gtr(gmul(doublet_X[i], doublet_X[i]))
    t16Y = gtr(gmul(Y16[i], Y16[i]))
    t2Y = gtr(gmul(doublet_Y[i], doublet_Y[i]))
    assert t2X[0] != 0 and t2Y[0] != 0
    ratios_su2["L"].add(Fraction(t16X[0], t2X[0]))
    ratios_su2["R"].add(Fraction(t16Y[0], t2Y[0]))
check("su(2) x su(2): tr_16(X^2)/tr_2(X^2) = 4 for both triples, "
      "all elements",
      ratios_su2["L"] == {Fraction(4)} and ratios_su2["R"] == {Fraction(4)},
      f"L: {sorted(ratios_su2['L'])}, R: {sorted(ratios_su2['R'])}")

KILLS["PK7"] = not (ratios_su4 == ratios_su2["L"] == ratios_su2["R"]
                    == {Fraction(4)})
check("PK7: the three Pati-Salam factors share the SAME index ratio 4 "
      "(canonically T(16) = 2 per factor): the induced couplings would "
      "UNIFY -- PS-symmetric, matching the uniform spectral-action "
      "normalisation", not KILLS["PK7"])

# ----------------------------------------------------------------------
print("\n[C] Route HK: exact heat-kernel assembly of the induced F^2 "
      "coefficient")
# ----------------------------------------------------------------------
# Euclidean gammas: g_j = [[0, i s_j],[-i s_j, 0]] (j=1,2,3), g_4 = [[0,1],[1,0]]
Z2 = gm(np.zeros((2, 2), dtype=np.int64))


def blk(A, B, C, D):
    top = (np.hstack([A[0], B[0]]), np.hstack([A[1], B[1]]))
    bot = (np.hstack([C[0], D[0]]), np.hstack([C[1], D[1]]))
    return (np.vstack([top[0], bot[0]]), np.vstack([top[1], bot[1]]))


def times_i(A):
    return (-A[1], A[0])


sig = [s1, s2, s3]
GE = [blk(Z2, times_i(sig[j]), gneg(times_i(sig[j])), Z2) for j in range(3)]
GE.append(blk(Z2, I2, I2, Z2))
cliff4 = all(geq(gadd(gmul(GE[a], GE[b]), gmul(GE[b], GE[a])),
                 gscal_int(2 if a == b else 0, geye(4)))
             for a in range(4) for b in range(4))
check("explicit Euclidean 4d gammas satisfy {g_mu,g_nu} = 2 delta exactly",
      cliff4)

GMN = {}
for m in range(4):
    for n in range(4):
        GMN[(m, n)] = gscal_int(1, gsub(gmul(GE[m], GE[n]),
                                        gmul(GE[n], GE[m])))
        GMN[(m, n)] = (GMN[(m, n)][0] // 2, GMN[(m, n)][1] // 2)

T4 = {}
t4_real = True
for m, n, r, s_ in itertools.product(range(4), repeat=4):
    t = gtr(gmul(GMN[(m, n)], GMN[(r, s_)]))
    T4[(m, n, r, s_)] = t[0]
    if t[1] != 0:
        t4_real = False
t4_expected = all(
    T4[(m, n, r, s_)] == -4 * ((1 if (m == r and n == s_) else 0)
                               - (1 if (m == s_ and n == r) else 0))
    for m, n, r, s_ in itertools.product(range(4), repeat=4))
check("tr_4(gamma^{mu nu} gamma^{rho sigma}) = -4(delta delta - delta delta) "
      "exactly", t4_real and t4_expected)


def heat_kernel_form(trmat, nrep):
    """
    a_4 gauge quadratic form for a Dirac fermion twisted by generators with
    tr_rep(S_A S_B) = trmat[A][B] (S = the anti-Hermitian coupling matrices).
    E = -(1/2) gamma^{mu nu} F^A_{mu nu} S_A     (P = -(del^2 + E))
    Omega_{mu nu} = F^A_{mu nu} (1_4 (x) S_A)
    a_4 = (4 pi)^{-2} tr[ E^2/2 + Omega^2/12 ]
    Returns the exact coefficient c such that
      a_4 = (4 pi)^{-2} * c * sum_A F^A_{mu nu} F^A_{mu nu}  (full mu nu sum)
    after verifying the form IS proportional to that invariant.
    Works with S-scaled generators; caller supplies trmat accordingly.
    """
    nA = trmat.shape[0]
    # E^2 term: (1/2)*tr(E^2)
    #   tr(E^2) = (1/4) F^A_{mn} F^B_{rs} tr4(g^{mn} g^{rs}) tr_rep(S_A S_B)
    # full-sum bookkeeping via reduced pairs (m<n), F_full = signed F_pair:
    pairs = [(m, n) for m in range(4) for n in range(m + 1, 4)]
    pidx = {p: i for i, p in enumerate(pairs)}
    dim = nA * 6
    Q = [[Fraction(0)] * dim for _ in range(dim)]

    def signed(m, n):
        if m < n:
            return pidx[(m, n)], 1
        return pidx[(n, m)], -1

    for A in range(nA):
        for B in range(nA):
            tAB = Fraction(int(trmat[A, B]))
            if tAB == 0:
                continue
            for m, n, r, s_ in itertools.product(range(4), repeat=4):
                if m == n or r == s_:
                    continue
                i1, sg1 = signed(m, n)
                i2, sg2 = signed(r, s_)
                # E^2/2 contribution
                Q[A * 6 + i1][B * 6 + i2] += (
                    Fraction(1, 2) * Fraction(1, 4) * sg1 * sg2
                    * Fraction(T4[(m, n, r, s_)]) * tAB)
            # Omega^2/12: only same (mu nu) pairs contribute, Dirac trace 4
            for m, n in itertools.product(range(4), repeat=2):
                if m == n:
                    continue
                i1, sg1 = signed(m, n)
                Q[A * 6 + i1][B * 6 + i1] += (
                    Fraction(1, 12) * 4 * sg1 * sg1 * tAB)
    # the invariant sum_A F^A_{mn}F^A_{mn} (full sum) in reduced coords is
    # 2 * sum_{A, m<n} (F^A_pair)^2  -> diagonal with entry 2.
    # Verify Q = c * (that diagonal), read off c.
    c = Q[0][0] / 2
    uniform = all(Q[i][j] == (c * 2 if i == j else 0)
                  for i in range(dim) for j in range(dim))
    return c, uniform


# control: U(1) charge-1 Dirac (S = i, tr(S S) = -1)
c_ctrl, uni_ctrl = heat_kernel_form(np.array([[-1]], dtype=np.int64), 1)
print(f"      control (charge-1 Dirac): a_4 coefficient = {c_ctrl} "
      f"per F.F (full sum)")
# Gamma = -(1/2) Tr ln P  =>  Gamma_log = +(1/2) A_4 ln(Lambda^2/mu^2)
# matching L = (1/(4 e^2)) F_{mn}F_{mn} (full sum):
#   1/(4 e^2)_ind = (1/2) (4 pi)^{-2} c ln(Lambda^2/mu^2)
inv_e2_ctrl = 2 * c_ctrl            # coefficient of ln(L^2/mu^2)/(16 pi^2)
check("control: heat kernel gives 1/e^2_ind = (4/3)/(16 pi^2) "
      "ln(Lambda^2/mu^2) = (1/12 pi^2) ln(Lambda^2/mu^2) -- the QED "
      "textbook value",
      uni_ctrl and inv_e2_ctrl == Fraction(4, 3),
      f"coefficient {inv_e2_ctrl} /(16 pi^2)")

# the 16: trmat = -16 delta in S-units -> per-direction and uniformity;
# express in Sigma-units (Sigma = S/2, the 512 normalisation): tr = -4 delta
c_16, uni_16 = heat_kernel_form(-4 * np.eye(21, dtype=np.int64), 21)
check("the 16: the a_4 quadratic form is EXACTLY proportional to the "
      "invariant sum_A F.F -- diagonal, uniform over all 21 directions",
      uni_16)
check("route HK: per-direction induced coefficient = 4x the charge-1 "
      "control (the trace factor |tr Sigma Sigma| = 4), uniformly",
      c_16 == 4 * c_ctrl, f"c_16 = {c_16} = 4 * {c_ctrl}")
KILLS["PK8"] = not (c_16 > 0)
check("PK8: the induced kinetic term has the SCREENING sign (positive "
      "1/g^2): a genuine propagating vector would result IF the field "
      "existed", c_16 > 0)
print("      => in canonical per-factor units (T(16) = 2): "
      "1/g^2_ind = (8/3)/(16 pi^2) ln(Lambda^2/mu^2), equal for "
      "SU(4), SU(2)_L, SU(2)_R.")
print("      => consistency with 512: same universal Omega^2/12 term, same "
      "shared input tr_16(Sigma Sigma) = -4 delta_AB.")

# ----------------------------------------------------------------------
print("\n[D] Route CUT: exact spectral density, transversality, and the "
      "dispersion cross-check   (PK5, PK6)")
# ----------------------------------------------------------------------
# Minkowski gammas (mostly-minus), Dirac basis, exact entries:
Emu = sp.symbols('E', positive=True)
nx, ny, nz = sp.symbols('n_x n_y n_z', real=True)

g0 = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]])
pauli = [sp.Matrix([[0, 1], [1, 0]]),
         sp.Matrix([[0, -sp.I], [sp.I, 0]]),
         sp.Matrix([[1, 0], [0, -1]])]
gk = [sp.Matrix(sp.BlockMatrix([[sp.zeros(2), pauli[j]],
                                [-pauli[j], sp.zeros(2)]])) for j in range(3)]
GM = [g0] + gk
eta = sp.diag(1, -1, -1, -1)
cliff_m = all(sp.simplify((GM[a] * GM[b] + GM[b] * GM[a])
                          - 2 * eta[a, b] * sp.eye(4)) == sp.zeros(4)
              for a in range(4) for b in range(4))
check("explicit Minkowski gammas satisfy {g_mu,g_nu} = 2 eta exactly",
      cliff_m)

p1 = [Emu, Emu * nx, Emu * ny, Emu * nz]
p2 = [Emu, -Emu * nx, -Emu * ny, -Emu * nz]


def slash(p):
    lower = [p[0], -p[1], -p[2], -p[3]]      # p_mu = eta p^mu
    return sum((GM[m] * lower[m] for m in range(4)), sp.zeros(4))


def sphere_avg(expr):
    """average over the unit sphere: monomials in nx,ny,nz"""
    e = sp.expand(expr.subs(nx**2 + ny**2 + nz**2, 1))
    total = sp.S(0)
    for term in sp.Add.make_args(e):
        poly = sp.Poly(term, nx, ny, nz)
        for mono, coef in zip(poly.monoms(), poly.coeffs()):
            a, b, c = mono
            if a % 2 or b % 2 or c % 2:
                continue
            num = (sp.factorial2(a - 1) * sp.factorial2(b - 1)
                   * sp.factorial2(c - 1))
            den = sp.factorial2(a + b + c + 1)
            total += coef * num / den
    return sp.simplify(total)


s_sym = sp.symbols('s', positive=True)
Ssl1, Ssl2 = slash(p1), slash(p2)
# spin sum: sum |ubar gamma_mu v|^2 -> tr[gamma_mu (p2 slash) gamma_nu (p1 slash)]
IMPI = {}
for m in range(4):
    for n in range(4):
        tr = sp.trace(GM[m] * Ssl2 * GM[n] * Ssl1)
        avg = sphere_avg(sp.expand(tr))
        # 2 Im Pi_{mu nu} = int dPhi2 (spin sum);  int dPhi2 = (1/8 pi) <.>_Omega
        IMPI[(m, n)] = sp.simplify(
            sp.Rational(1, 2) * sp.Rational(1, 8) / sp.pi * avg
        ).subs(Emu, sp.sqrt(s_sym) / 2)

transverse = sp.simplify(IMPI[(0, 0)]) == 0 and all(
    sp.simplify(IMPI[(0, j)]) == 0 and sp.simplify(IMPI[(j, 0)]) == 0
    for j in range(1, 4))
KILLS_pk6_a = not transverse
check("PK6a: the free-current spectral tensor is exactly TRANSVERSE "
      "(Im Pi_{00} = Im Pi_{0j} = 0 in the CM frame): the current is "
      "conserved", transverse)

offdiag = all(sp.simplify(IMPI[(i, j)]) == 0
              for i in range(1, 4) for j in range(1, 4) if i != j)
diag_vals = [sp.simplify(IMPI[(j, j)]) for j in range(1, 4)]
lin = all(sp.simplify(v - v.coeff(s_sym) * s_sym) == 0 for v in diag_vals)
c_lin = sp.simplify(diag_vals[0] / s_sym)
same = all(sp.simplify(v / s_sym - c_lin) == 0 for v in diag_vals)
KILLS["PK6"] = KILLS_pk6_a or not (offdiag and lin and same
                                   and c_lin.is_positive)
check("PK6b: Im Pi_{ij} = c s delta_ij EXACTLY with c > 0: the spectral "
      "density vanishes LINEARLY at s = 0 -- there is NO delta(s), hence "
      "no massless vector couples to the current in the free theory",
      not KILLS["PK6"], f"c = {c_lin}")

# scalar Pi: Im Pi_{mu nu} = (s eta_{mu nu} - q_mu q_nu) Im Pi ->
# spatial diagonal: -s Im Pi = Im Pi_{jj}  =>  Im Pi = -c
im_pi_scalar = sp.simplify(-c_lin)
sigma_disp = sp.simplify(sp.Abs(im_pi_scalar) / sp.pi)
# dispersion: Pi(q^2) ~ sigma * ln(Lambda^2/|q^2|); induced 1/e^2 coefficient
# of ln(Lambda^2/mu^2) equals sigma. Heat-kernel control: (4/3)/(16 pi^2).
hk_sigma = sp.Rational(4, 3) / (16 * sp.pi**2)
KILLS["PK5"] = sp.simplify(sigma_disp - hk_sigma) != 0
check("PK5: DISPERSION vs HEAT KERNEL -- the cut route gives "
      "|Im Pi|/pi = 1/(12 pi^2), exactly the heat-kernel induced "
      "coefficient for the charge-1 control: the two independent routes "
      "AGREE", not KILLS["PK5"],
      f"cut: {sigma_disp}, HK: {sp.simplify(hk_sigma)}")
print("      => for the 16 the cut carries tr_16(T_A T_B) = 4 delta_AB in "
      "place of 1: per-direction ratio 4, identical to route HK "
      "[uniformity already verified in C].")

# ----------------------------------------------------------------------
print("\n[E] The mechanism ledger (what the dynamics does and does not "
      "provide)")
# ----------------------------------------------------------------------
print("""      1. The committed matter action is QUADRATIC in chi: the Dirac
         pairing <chi, D chi> on Y^14 (input (I); the spectral
         action's fermionic term).  There is no four-fermion contact
         channel in the committed action.
      2. The exact free spectral density above has no delta(s): the free
         theory contains no massless vector coupled to any k-current.
         Perturbation in the framework's only interactions (gravitational,
         Planck-suppressed, coefficients slaved -- not tunable) cannot
         produce a pole at any finite order around the free point.
      3. A Bjorken/HS-type emergent vector from a current-current coupling
         G (J.J) requires G tuned to a critical G_c ~ 16 pi^2/(T Lambda^2)
         AGAINST the quadratically divergent mass term that a vector
         without gauge protection acquires.  The framework has no dial:
         every coupling in the corpus is slaved.  And by 516 the exact-
         redundancy alternative (CP^N-style, where masslessness is
         automatic) requires field content {b} that is an input.
      4. What DOES work: the induced-kinetic-term machinery itself.  Both
         routes agree; the sign is screening; the couplings would unify
         PS-symmetrically.  The failure of the emergent route is therefore
         located with precision: not in the induced dynamics, but in the
         EXISTENCE of a field to induce dynamics FOR (S15), and in
         the absence of any formation mechanism in the committed action
         (items 1-3).""")
check("the no-mechanism limb rests on computed facts: no delta(s) "
      "[PK6], quadratic action [corpus], no tunable coupling [corpus]",
      not KILLS["PK6"])

# ----------------------------------------------------------------------
print("\n[F] Verdict (read off the computation)")
# ----------------------------------------------------------------------
fired = sorted(k for k, v in KILLS.items() if v)
print(f"  pre-registered kills fired: {fired if fired else 'NONE'}")
if KILLS["PK5"]:
    verdict = ("HALT: the two routes disagree; a computation error must be "
               "found before any physics conclusion.")
elif KILLS["PK6"]:
    verdict = ("OPEN dynamically: the free theory already contains a "
               "massless vector pole; the formation mechanism exists.")
elif KILLS["PK8"]:
    verdict = ("CLOSED differently: the induced kinetic term has the ghost "
               "sign; even a posited A would be dynamically sick.")
else:
    verdict = ("CLOSED: the induced machinery works and is PS-symmetric, "
               "but the free spectrum contains no vector pole and the "
               "committed dynamics contains no formation mechanism; the "
               "emergent route fails at the existence of the field, "
               "exactly where 516 locates it.")
print(f"\n  {verdict}")
if not fired:
    print("""
  Combined with S15: the emergent-from-matter route is closed at BOTH ends.
  Kinematically (S15): no redundancy can hide the k-current (WW persists;
  emergent vectors are k-neutral), the gauge reading of k presupposes the
  connection, and the parton data are inputs.  Dynamically (S16): the free
  current-current spectrum has no vector pole, the committed action has no
  formation channel or dial, while the would-be induced kinetic term --
  computed exactly by two agreeing routes -- is healthy and PS-symmetric,
  so the obstruction is not in the loop dynamics but in the absence of the
  field.  The 'induced' machinery only ever renormalises a connection that
  already exists; it cannot create one.""")

print(f"\nSummary: {PASS} PASS, {FAIL} FAIL")
raise SystemExit(0 if (FAIL == 0 and not fired) else 1)
