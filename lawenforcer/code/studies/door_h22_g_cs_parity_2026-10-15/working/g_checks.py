"""g_checks.py -- door H22-dagger, sub-case (g): the kill test of KILL_TEST.txt (15 Oct 2026).

Does a seven-dimensional Chern-Simons (CS) term, together with exact left-right parity, give the scoping's filter
"integral CS in every factor" (which keeps exactly A-I-I and B-I-I)? Everything is exact (integers, Fractions, sympy),
apart from floating-point cross-checks that are labelled as such.

  T  Topology of L(3,1) and of two fillings W1, W2; chirality of L(3,1); the S^5/Z3 contrast; C-evenness of the
     quartic invariants.
  E  eta-invariants of the twisted Dirac operators on round L(3,1): a Hurwitz-zeta sum and Abel sums (projected and
     equivariant); the spectral gap; APS consistency with the fillings and the cot formula for the signature eta.
  R  Reduction of 7D CS terms to 4D, per sector, through an 8D extension over M4 x W, evaluated on maximal-torus
     bundles over S^2 x S^2 (which detects any non-trivial term on spin 4-manifolds):
     - filling, lift and extension independence;
     - the FULL reading (is the induced term trivial mod 1?) and the NA reading (theta of each non-abelian factor);
     - fermion-induced terms by the local index density and by eta-invariants, and their agreement;
     - condition (i) of the kill test.
  P  Parity on the space of CS levels: the invariant subspace; P-consistency of the induced terms in every sector; the
     fractional terms that exact parity allows; condition (ii).
Output: g_checks_output.txt and g_checks.json beside this file.
Runtime: Codex CPython 3.12.14; numpy, sympy and mpmath from SR/scripts/_deps.  Usage: python g_checks.py
"""
import os
import sys
import io
import json
import itertools
import random
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
DEPS = os.path.normpath(os.path.join(HERE, '..', '..', '..', 'scripts', '_deps'))
if DEPS not in sys.path:
    sys.path.insert(0, DEPS)
import numpy as np      # noqa: E402
import sympy as sp      # noqa: E402
import mpmath as mp     # noqa: E402

OUT = io.StringIO()
CHECKS = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')


def check(cond, label):
    CHECKS.append((bool(cond), label))
    say('  [%s] %s' % ('PASS' if cond else 'FAIL', label))
    return bool(cond)


def head(t):
    say('=' * 116)
    say(t)
    say('=' * 116)


def fs(x):
    return str(Fr(x))


# ---------------------------------------------------------------------------------------------------------- data
# Exponent vectors (mod 3) of the classes, as in the scoping (h22_twist_identity.py SU4, SU2).
SU4_EXP = {'A': (0, 0, 0, 0), 'B': (1, 1, 1, 0), 'Binv': (2, 2, 2, 0), 'C': (0, 0, 1, 2), 'D': (1, 1, 2, 2)}
SU2_EXP = {'I': (0, 0), 'w': (1, 2)}
# The scoping's CS values (block CS of h22_post_referee_checks_output.txt), quoted in KILL_TEST.txt.
CS_SCOPING = {'A': Fr(0), 'B': Fr(0), 'Binv': Fr(0), 'C': Fr(2, 3), 'D': Fr(1, 3), 'I': Fr(0), 'w': Fr(2, 3)}
# Standard integer lifts with sum zero.
LIFT4 = {'A': (0, 0, 0, 0), 'B': (1, 1, 1, -3), 'Binv': (-1, -1, -1, 3), 'C': (0, 0, 1, -1), 'D': (1, 1, -1, -1)}
LIFT2 = {'I': (0, 0), 'w': (1, -1)}
SECTORS = [(x, y, z) for x in ('A', 'B', 'C', 'D') for y in ('I', 'w') for z in ('I', 'w')]
SECTORS_X = SECTORS + [('Binv', y, z) for y in ('I', 'w') for z in ('I', 'w')]


def NAME(s):
    return '%s-%s-%s' % s


def Pmap(s):
    """Parity on sectors: commutes with SU(4) (B and B^-1 merged), exchanges SU(2)_L and SU(2)_R."""
    return (s[0], s[2], s[1])


def cs_scoping_formula(a, p=3):
    return Fr(-sum(x * x for x in a), 2 * p) % 1


def all_lifts(e, p=3, rng=1):
    out = []
    for sh in itertools.product(range(-rng, rng + 1), repeat=len(e)):
        a = tuple(e[i] + p * sh[i] for i in range(len(e)))
        if sum(a) == 0:
            out.append(a)
    return out


# ---------------------------------------------------------------------------------------------------------- fillings
FILL = {}


def make_filling(name, Q, gen, sigma, note):
    Qm = sp.Matrix(Q)
    Qi = Qm.inv()
    Qinv = [[Fr(int(sp.fraction(Qi[i, j])[0]), int(sp.fraction(Qi[i, j])[1])) for j in range(Qm.shape[1])]
            for i in range(Qm.shape[0])]
    Qinv3 = [[3 * x for x in row] for row in Qinv]
    assert all(x.denominator == 1 for row in Qinv3 for x in row)
    Qinv3 = [[int(x) for x in row] for row in Qinv3]
    even = all(Q[i][i] % 2 == 0 for i in range(len(Q)))
    FILL[name] = dict(Q=Q, Qinv=Qinv, Qinv3=Qinv3, gen=tuple(gen), sigma=sigma, spin=even, note=note,
                      det=int(Qm.det()))


make_filling('W1', [[-3]], (1,), -1, 'disk bundle over S^2 of Euler number -3; boundary L(3,1)')
make_filling('W2', [[2, -1], [-1, 2]], (1, 0), 2, 'A2 plumbing with reversed orientation; boundary L(3,1)')
make_filling('PA2', [[-2, 1], [1, -2]], (1, 0), -2, 'A2 plumbing; boundary L(3,2) = -L(3,1) (eta convention check)')


def qw(Qinv, x, y):
    """The rational intersection form Q^-1 of W (exact Fractions)."""
    return sum(Fr(x[i]) * Qinv[i][j] * Fr(y[j]) for i in range(len(x)) for j in range(len(y)))


def qw3(F, x, y):
    """3 x Q^-1 on integer classes: an integer."""
    Q3 = F['Qinv3']
    return sum(x[i] * Q3[i][j] * y[j] for i in range(len(x)) for j in range(len(y)))


def qm(x, y):
    """Intersection form of S^2 x S^2 (hyperbolic, even, unimodular) on H^2 = Z h1 + Z h2 (integer data)."""
    return x[0] * y[1] + x[1] * y[0]


# ---------------------------------------------------------------------------------------------------------- block T
def block_T():
    head('T. Topology: CS values, the fillings, chirality of L(3,1), the S^5/Z3 contrast, C-evenness')
    say('  T1. CS per class: the scoping formula over lifts, and int_W c2 of the extended reducible bundle on W1, W2')
    for k, e in list(SU4_EXP.items()) + list(SU2_EXP.items()):
        vals = sorted(set(cs_scoping_formula(a) for a in all_lifts(e, rng=2)))
        say('    %-5s exponents %-14s CS (scoping formula, all lifts) %s' % (k, e, [fs(v) for v in vals]))
        check(len(vals) == 1 and vals[0] == CS_SCOPING[k], 'T1 %s: lift independent and equal to the scoping value %s'
              % (k, fs(CS_SCOPING[k])))
        for wn in ('W1', 'W2'):
            F = FILL[wn]
            ints = set()
            for a in all_lifts(e, rng=1):
                c2W = -Fr(1, 2) * sum(Fr(x) ** 2 * qw(F['Qinv'], F['gen'], F['gen']) for x in a)
                ints.add(c2W % 1)
            check(ints == {(-CS_SCOPING[k]) % 1},
                  'T1 %s on %s: int_W c2(F_W) = -CS mod 1 for every lift (%s)' % (k, wn, [fs(v) for v in sorted(ints)]))
    say('')
    say('  T2. The fillings (intersection form Q on H_2(W); H^2(W) -> H^2(dW) = Z3; linking form -Q^-1 on the generator)')
    for wn, F in FILL.items():
        Qi = sp.Matrix(F['Q']).inv()
        g = sp.Matrix(F['gen'])
        in_image = all(x.is_integer for x in (Qi * g))
        in_image3 = all(x.is_integer for x in (Qi * 3 * g))
        lk = (-qw(F['Qinv'], F['gen'], F['gen'])) % 1
        lks = sorted(set((n * n * lk) % 1 for n in range(3)))
        say('    %-4s Q = %-18s det %2d  sigma %+d  spin %-5s  Q^-1 = %s  linking {n^2 lk} = %s   (%s)'
            % (wn, F['Q'], F['det'], F['sigma'], F['spin'], [[fs(x) for x in row] for row in F['Qinv']],
               [fs(x) for x in lks], F['note']))
        check(abs(F['det']) == 3 and not in_image and in_image3,
              'T2 %s: |det Q| = 3 and gen restricts to a generator of H^2(dW) = Z3' % wn)
        F['lk'] = lks
    check(FILL['W1']['lk'] == FILL['W2']['lk'] and FILL['PA2']['lk'] != FILL['W1']['lk'],
          'T2 W1 and W2 bound the same oriented lens space (linking {0,1/3}); PA2 bounds its reverse ({0,2/3})')
    say('')
    say('  T3. Chirality of L(3,1)')
    sols = [n for n in range(3) if (n * n + 1) % 3 == 0]
    say('    solutions of n^2 = -1 mod 3: %s' % sols)
    check(not sols, 'T3 no unit n with n^2 lk = -lk: no orientation-reversing self-homotopy equivalence of L(3,1)')
    bad = [p for p in range(3, 61, 3) if any((q * q + 1) % p == 0 for q in range(1, p))]
    check(not bad, 'T3 every L(p,q) with 3 | p (p <= 60) has q^2 != -1 mod p: all are chiral')
    cs2 = sorted({CS_SCOPING['I'], CS_SCOPING['w']})
    cs2rev = sorted({(-x) % 1 for x in cs2})
    say('    SU(2) CS values on L(3,1): %s; on -L(3,1): %s' % ([fs(x) for x in cs2], [fs(x) for x in cs2rev]))
    check(cs2 != cs2rev, 'T3 the SU(2) CS value sets of L(3,1) and -L(3,1) differ (an oriented invariant)')
    rng = np.random.default_rng(15102026)
    dets = []
    for n in (2, 3):
        conj = np.diag([1.0, -1.0] * n)
        for _ in range(5):
            Z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
            U, _r = np.linalg.qr(Z)
            R = np.block([[U.real, -U.imag], [U.imag, U.real]])
            perm = [2 * i for i in range(n)] + [2 * i + 1 for i in range(n)]
            P = np.eye(2 * n)[perm]
            Rr = P.T @ R @ P
            dets.append((n, round(float(np.linalg.det(Rr)), 9), round(float(np.linalg.det(conj @ Rr)), 9)))
    say('    real determinants of unitary maps U and of antiunitary maps conj.U on C^n (float, 5 random each):')
    say('      %s' % sorted(set(dets)))
    ok2 = all(d1 == 1.0 and d2 == 1.0 for (n, d1, d2) in dets if n == 2)
    ok3 = all(d1 == 1.0 and d2 == -1.0 for (n, d1, d2) in dets if n == 3)
    check(ok2, 'T3 C^2: every isometry normalising the scalar Z3 (unitary or antiunitary) preserves orientation')
    check(ok3, 'T3 C^3: conjugation reverses orientation and normalises Z3, so S^5/Z3 is amphicheiral (contrast)')
    say('')
    say('  T4. C-evenness of the quartic invariants (float; F random in su(4), C: F -> -F^T)')
    mx = 0.0
    odd = 0.0
    for _ in range(20):
        Z = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
        F = Z - Z.conj().T
        F = F - np.trace(F) / 4 * np.eye(4)
        Fc = -F.T
        for f in (lambda X: np.trace(X @ X @ X @ X), lambda X: np.trace(X @ X) ** 2):
            mx = max(mx, abs(f(F) - f(Fc)))
        odd = max(odd, abs(np.trace(F @ F @ F) + np.trace(Fc @ Fc @ Fc)))
    check(mx < 1e-9, 'T4 tr F^4 and (tr F^2)^2 are invariant under charge conjugation (max diff %.1e)' % mx)
    check(odd < 1e-9, 'T4 contrast: tr F^3 is odd (max |sum| %.1e)' % odd)
    say('')


# ---------------------------------------------------------------------------------------------------------- block E
ETA = {}


def N_count_brute(a, n, p=3):
    return sum(1 for i in range(n + 1) if (n - 2 * i - a) % p == 0)


def N_count(a, n):
    """#{i in [0, n] : n - 2i = a mod 3} = #{i in [0, n] : i = 2(n - a) mod 3}."""
    c = (2 * (n - a)) % 3
    return (n - c) // 3 + 1 if c <= n else 0


def mdiff(a, k):
    """(multiplicity of +(k+3/2)) - (multiplicity of -(k+3/2)) on the chi_a-twisted spinors of the LEFT quotient
    S^3/Z3, Z3 = <diag(zeta, zeta^-1)> in SU(2)_A. On S^3 = SU(2) the +(k+3/2) eigenspace is V_{k/2}(A) x V_{(k+1)/2}(B)
    and the -(k+3/2) eigenspace is V_{(k+1)/2}(A) x V_{k/2}(B)."""
    return N_count(a, k) * (k + 2) - N_count(a, k + 1) * (k + 1)


def hurwitz_eta0(a):
    """eta(0) exactly: m(3j+r) = alpha_r j + beta_r; sum_j (alpha j + beta)(3j + r + 3/2)^-s at s = 0."""
    al, be = [], []
    for r in range(3):
        al.append(mdiff(a, 3 + r) - mdiff(a, r))
        be.append(mdiff(a, r))
    okfit = all(mdiff(a, 3 * j + r) == al[r] * j + be[r] for j in range(80) for r in range(3))
    tot = Fr(0)
    for r in range(3):
        x = Fr(2 * r + 3, 6)
        z0 = Fr(1, 2) - x
        zm1 = -(x * x - x + Fr(1, 6)) / 2
        tot += al[r] * (zm1 - x * z0) + be[r] * z0
    return tot, al, be, okfit


def hurwitz_eta_s(al, be, s):
    tot = mp.mpf(0)
    for r in range(3):
        x = mp.mpf(2 * r + 3) / 6
        tot += mp.power(3, -s) * (al[r] * (mp.zeta(s - 1, x) - x * mp.zeta(s, x)) + be[r] * mp.zeta(s, x))
    return tot


def direct_eta_s(a, s, K=200000):
    tot = 0.0
    for k in range(K):
        m = mdiff(a, k)
        if m:
            tot += m * (k + 1.5) ** (-s)
    return tot


def abel_projected(a):
    """lim_{r->1} sum_k m_a(k) r^k (the projected series is entire, so this equals eta_a(0))."""
    r = sp.symbols('r', positive=True)
    al, be = [], []
    for q in range(3):
        al.append(mdiff(a, 3 + q) - mdiff(a, q))
        be.append(mdiff(a, q))
    S = 0
    for q in range(3):
        S += r ** q * (al[q] * r ** 3 / (1 - r ** 3) ** 2 + be[q] / (1 - r ** 3))
    Sc = sp.cancel(sp.together(S))
    return sp.nsimplify(sp.limit(Sc, r, 1, '-'))


def abel_equivariant():
    """eta_{g^t}(0) for t = 1, 2 from characters chi_j(g^t) = sum_m zeta^{2mt}, then eta_a = (1/3) sum_t w^{-at} eta_t."""
    r = sp.symbols('r', positive=True)
    w = sp.Rational(-1, 2) + sp.sqrt(3) * sp.I / 2

    def chi(n, t):      # character of V_{n/2} at g^t, g = diag(zeta, zeta^-1), zeta = w
        return sp.expand(sum(w ** ((t * (n - 2 * i)) % 3) for i in range(n + 1)))
    Et = {}
    for t in (1, 2):
        c = [sp.expand((k + 2) * chi(k, t) - (k + 1) * chi(k + 1, t)) for k in range(9)]
        al = [sp.simplify(c[3 + q] - c[q]) for q in range(3)]
        be = [c[q] for q in range(3)]
        okfit = all(sp.simplify((k + 2) * chi(k, t) - (k + 1) * chi(k + 1, t) - (al[k % 3] * (k // 3) + be[k % 3])) == 0
                    for k in range(30))
        S = 0
        for q in range(3):
            S += r ** q * (al[q] * r ** 3 / (1 - r ** 3) ** 2 + be[q] / (1 - r ** 3))
        Sc = sp.cancel(sp.together(sp.expand(S)))
        Et[t] = (sp.nsimplify(sp.simplify(sp.limit(Sc, r, 1, '-'))), okfit)
    eta = {}
    for a in range(3):
        v = sp.Rational(1, 3) * sum(w ** ((-a * t) % 3) * Et[t][0] for t in (1, 2))
        eta[a] = sp.nsimplify(sp.simplify(sp.expand(v)))
    return Et, eta


def eta_sign_lens(p, q):
    v = -sp.Rational(1, p) * sum(sp.cot(sp.pi * k / p) * sp.cot(sp.pi * k * q / p) for k in range(1, p))
    return sp.nsimplify(sp.simplify(v))


def block_E():
    head('E. eta-invariants of the twisted Dirac operators on round L(3,1); spectral gap; APS consistency')
    say('  E1. Hurwitz-zeta evaluation on the left quotient S^3/<diag(zeta,zeta^-1)> (characters chi_a, a = 0, 1, 2)')
    check(all(N_count(a, n) == N_count_brute(a, n) for a in range(3) for n in range(200)),
          'E1 closed-form multiplicity count equals the brute-force count (n < 200)')
    left = {}
    for a in range(3):
        e0, al, be, okfit = hurwitz_eta0(a)
        left[a] = e0
        check(okfit, 'E1 a=%d: m(3j+r) = alpha_r j + beta_r (alpha %s, beta %s), verified for j < 80' % (a, al, be))
        for s in (4, 5):
            h = hurwitz_eta_s(al, be, s)
            d = direct_eta_s(a, s)
            check(abs(float(h) - d) < 1e-9, 'E1 a=%d: Hurwitz form equals the direct sum at s=%d (%.12f vs %.12f; float)'
                  % (a, s, float(h), d))
        say('    a=%d: eta(0) = %s' % (a, fs(e0)))
    say('  E2. Abel sums (the twisted series are entire, so the Abel limit is eta(0))')
    for a in range(3):
        v = abel_projected(a)
        check(sp.Rational(v) == sp.Rational(left[a].numerator, left[a].denominator),
              'E2 a=%d: Abel limit of the projected series = %s (Hurwitz %s)' % (a, v, fs(left[a])))
    Et, eq = abel_equivariant()
    for t in (1, 2):
        say('    equivariant eta_{g^%d}(0) = %s (quasi-polynomial fit verified: %s)' % (t, Et[t][0], Et[t][1]))
    for a in range(3):
        check(sp.simplify(eq[a] - sp.Rational(left[a].numerator, left[a].denominator)) == 0,
              'E2 a=%d: equivariant route (1/3) sum_t w^-at eta_{g^t} = %s' % (a, eq[a]))
    say('  E3. Spectral gap (no 4D zero modes from 7D bulk fermions on L(3,1), for any character)')
    for a in range(3):
        kmin = min(k for k in range(10) if N_count(a, k) * (k + 2) > 0 or N_count(a, k + 1) * (k + 1) > 0)
        say('    a=%d: smallest |lambda| R = %s' % (a, fs(Fr(2 * kmin + 3, 2))))
        check(kmin == 0, 'E3 a=%d: |lambda| >= 3/(2R) > 0 (Lichnerowicz bound sqrt(R_scal/4) = sqrt(3/2)/R)' % a)
    say('  E4. APS consistency (standard: ind = int_W Ahat ch - (h + eta)/2; int_W p1 = 3 sigma(W) + 3 eta_sign(dW))')
    es31 = eta_sign_lens(3, 1)
    es32 = eta_sign_lens(3, 2)
    say('    eta_sign (cot formula): L(3,1) %s, L(3,2) %s' % (es31, es32))
    check(es31 == -es32, 'E4 eta_sign(L(3,2)) = -eta_sign(L(3,1))')
    es31 = Fr(int(sp.fraction(es31)[0]), int(sp.fraction(es31)[1]))

    def ahat_eta(F, es):     # eta(D) = 2 int_W Ahat = -int_W p1 / 12  (mod 2), h = 0 by E3
        return (-(3 * F['sigma'] + 3 * es) / 12) % 2
    F = FILL['PA2']
    y2 = qw(F['Qinv'], F['gen'], F['gen'])
    ok = (left[0] % 2 == ahat_eta(F, -es31))
    check(ok, 'E4 the left quotient is dPA2 = L(3,2): eta_0 = %s = -(sigma + eta_sign)/4 mod 2' % fs(left[0]))
    for a in (1, 2):
        check((left[a] - left[0] - a * a * y2) % 2 == 0,
              'E4 PA2: eta_%d - eta_0 = a^2 y^2 = %s mod 2 (twisted APS)' % (a, fs(a * a * y2)))
    K = {a: -left[a] for a in range(3)}
    F = FILL['W2']
    y2 = qw(F['Qinv'], F['gen'], F['gen'])
    check(K[0] % 2 == ahat_eta(F, es31), 'E4 K = L(3,1) = dW2: eta_0(K) = %s = -(sigma(W2) + eta_sign)/4 mod 2' % fs(K[0]))
    for a in (1, 2):
        check((K[a] - K[0] - a * a * y2) % 2 == 0, 'E4 W2: eta_%d(K) - eta_0(K) = %s mod 2' % (a, fs(a * a * y2)))
    check(K[1] == K[2], 'E4 eta_1 = eta_2 (the conjugation isometry exchanges the two characters)')
    say('    on K = L(3,1): eta_0 = %s, eta_1 = eta_2 = %s; eta_sign = %s' % (fs(K[0]), fs(K[1]), fs(es31)))
    ETA.update(K=K, sign=es31)
    say('')


# ---------------------------------------------------------------------------------------------------------- block R
def C(mu, nu):
    return (tuple(int(x) for x in mu), tuple(int(x) for x in nu))


def lc(pairs):
    r = len(pairs[0][1][1])
    mu = [0, 0]
    nu = [0] * r
    for c, (m, n) in pairs:
        mu[0] += c * m[0]
        mu[1] += c * m[1]
        for i in range(r):
            nu[i] += c * n[i]
    return (tuple(mu), tuple(nu))


SPLITS = [((i, j), tuple(m for m in range(4) if m not in (i, j))) for (i, j) in itertools.combinations(range(4), 2)]


def I44_3(X, F):
    """3 x the (4,4)-component of a product of four degree-2 classes on M x W, integrated: the sum over the six ways
    of taking two M-parts (paired by the intersection form of M) and two W-parts (paired by Q^-1). An integer."""
    tot = 0
    for (i, j), (k, l) in SPLITS:
        tot += qm(X[i][0], X[j][0]) * qw3(F, X[k][1], X[l][1])
    return tot


DIM = 10    # 4D data: u0, u1, u2 (SU(4), u3 = -sum), w0 (SU(2)_L), z0 (SU(2)_R), each in Z h1 + Z h2


def roots(sector, Xv, F, lifts=None, ext=None, negate=False):
    s4, sL, sR = sector
    a4, aL, aR = lifts if lifts else (LIFT4[s4], LIFT2[sL], LIFT2[sR])
    if negate:      # the deck inversion phi (orientation preserving on K): rho -> rho^-1
        a4, aL, aR = tuple(-x for x in a4), tuple(-x for x in aL), tuple(-x for x in aR)
    r = len(F['gen'])
    u = [tuple(Xv[0:2]), tuple(Xv[2:4]), tuple(Xv[4:6])]
    u3 = tuple(-(u[0][i] + u[1][i] + u[2][i]) for i in range(2))
    U4 = u + [u3]
    w0, z0 = tuple(Xv[6:8]), tuple(Xv[8:10])
    UL = [w0, tuple(-x for x in w0)]
    UR = [z0, tuple(-x for x in z0)]

    def nus(a, key):
        base = [[aj * g for g in F['gen']] for aj in a]
        if ext and key in ext:
            for j, m in enumerate(ext[key]):
                for kk in range(r):
                    base[j][kk] += sum(m[i] * F['Q'][i][kk] for i in range(r))
        return [tuple(b) for b in base]
    N4, NL, NR = nus(a4, '4'), nus(aL, 'L'), nus(aR, 'R')
    return {'4': [C(U4[j], N4[j]) for j in range(4)], 'L': [C(UL[j], NL[j]) for j in range(2)],
            'R': [C(UR[j], NR[j]) for j in range(2)]}


def c2sq(R, f, F):
    """[c2(f)^2]_(4,4) with c2 = -(1/2) sum_j V_j^2 over the Chern roots of factor f."""
    V = R[f]
    return Fr(sum(I44_3([V[j], V[j], V[l], V[l]], F) for j in range(len(V)) for l in range(len(V))), 12)


def mixc(R, f, g, F):
    return Fr(sum(I44_3([R[f][j], R[f][j], R[g][l], R[g][l]], F) for j in range(len(R[f])) for l in range(len(R[g]))),
              12)


def c2_40(R, f):
    return Fr(-sum(qm(v[0], v[0]) for v in R[f]), 2)


def c2_04(R, f, F):
    return Fr(-sum(qw3(F, v[1], v[1]) for v in R[f]), 6)


def P1W(F):
    return 3 * F['sigma'] + 3 * ETA['sign']


REPS = {
    '(4,2,1)': [{('4', i): 1, ('L', j): 1} for i in range(4) for j in range(2)],
    '(4,1,2)': [{('4', i): 1, ('R', j): 1} for i in range(4) for j in range(2)],
    '(4b,2,1)': [{('4', i): -1, ('L', j): 1} for i in range(4) for j in range(2)],
    '(4b,1,2)': [{('4', i): -1, ('R', j): 1} for i in range(4) for j in range(2)],
}


def wcls(R, w):
    return lc([(c, R[f][j]) for (f, j), c in w.items()])


def ferm_local(R, rep, F):
    """Gauge part of [Ahat ch(R)]_(4,4) = ch4(R) - (p1(W)/24) ch2(R)_(4,0)."""
    ms = [wcls(R, w) for w in REPS[rep]]
    ch4 = Fr(sum(I44_3([m, m, m, m], F) for m in ms), 72)
    ch2 = Fr(sum(qm(m[0], m[0]) for m in ms), 2)
    return ch4 - P1W(F) / 24 * ch2


def ferm_eta(sector, Xv, rep):
    """(1/2) sum_chi ind_4(R_chi) eta(D_K^chi) on S^2 x S^2 (ind of L_v = v.v/2): the phase is -2 pi eps times this."""
    s4, sL, sR = sector
    a = {'4': LIFT4[s4], 'L': LIFT2[sL], 'R': LIFT2[sR]}
    u = [tuple(Xv[0:2]), tuple(Xv[2:4]), tuple(Xv[4:6])]
    U = {'4': u + [tuple(-(u[0][i] + u[1][i] + u[2][i]) for i in range(2))],
         'L': [tuple(Xv[6:8]), tuple(-x for x in Xv[6:8])], 'R': [tuple(Xv[8:10]), tuple(-x for x in Xv[8:10])]}
    tot = Fr(0)
    for w in REPS[rep]:
        mu_u = [sum(c * U[f][j][i] for (f, j), c in w.items()) for i in range(2)]
        mu_a = sum(c * a[f][j] for (f, j), c in w.items())
        tot += Fr(qm(mu_u, mu_u), 2) * ETA['K'][mu_a % 3]
    return tot / 2


STRUCT = {
    'c2sq_4': lambda R, F: c2sq(R, '4', F),
    'c2sq_L': lambda R, F: c2sq(R, 'L', F),
    'c2sq_R': lambda R, F: c2sq(R, 'R', F),
    'mix_4L': lambda R, F: mixc(R, '4', 'L', F),
    'mix_4R': lambda R, F: mixc(R, '4', 'R', F),
    'mix_LR': lambda R, F: mixc(R, 'L', 'R', F),
    'p1c2_4': lambda R, F: P1W(F) * c2_40(R, '4'),
    'p1c2_L': lambda R, F: P1W(F) * c2_40(R, 'L'),
    'p1c2_R': lambda R, F: P1W(F) * c2_40(R, 'R'),
}
for _rep in REPS:
    STRUCT['f' + _rep] = (lambda rp: (lambda R, F: ferm_local(R, rp, F)))(_rep)
OWN = {'4': 'c2sq_4', 'L': 'c2sq_L', 'R': 'c2sq_R'}


def basis_vecs():
    E = []
    for a in range(DIM):
        E.append(tuple(1 if i == a else 0 for i in range(DIM)))
    return E


BASIS = basis_vecs()
PAIRS = [(a, b) for a in range(DIM) for b in range(a + 1, DIM)]


def vadd(x, y):
    return tuple(x[i] + y[i] for i in range(len(x)))


TESTSET = list(BASIS) + [vadd(BASIS[a], BASIS[b]) for (a, b) in PAIRS]


def qform(fn, sector, F, **kw):
    """Values of the quadratic form X -> fn(roots(X)) on the basis (diagonal) and the polarisations (off-diagonal)."""
    diag = [fn(roots(sector, e, F, **kw), F) for e in BASIS]
    off = [fn(roots(sector, vadd(BASIS[a], BASIS[b]), F, **kw), F) - diag[a] - diag[b] for (a, b) in PAIRS]
    return diag, off


def qform_eta(sector, rep):
    diag = [ferm_eta(sector, e, rep) for e in BASIS]
    off = [ferm_eta(sector, vadd(BASIS[a], BASIS[b]), rep) - diag[a] - diag[b] for (a, b) in PAIRS]
    return diag, off


def mod1(q):
    return ([d % 1 for d in q[0]], [o % 1 for o in q[1]])


def is_trivial(q, k=1):
    """A quadratic form X^T B X on Z^n is integer-valued iff B_aa and 2 B_ab are integers, i.e. iff its values on the
    basis and its polarisations are integers."""
    return all((k * d) % 1 == 0 for d in q[0]) and all((k * o) % 1 == 0 for o in q[1])


def lin(qs, coeffs):
    d = [sum(c * q[0][i] for q, c in zip(qs, coeffs)) for i in range(DIM)]
    o = [sum(c * q[1][i] for q, c in zip(qs, coeffs)) for i in range(len(PAIRS))]
    return d, o


V_ROOT = (1, -1)    # h1 - h2: v.v = -2, so an SU(2) coroot bundle (v, -v) has c2 = 2


def na_factors(sector):
    """Non-abelian factors of H_s with a coroot 4D configuration (X vector); each such bundle has c2(h) = 2."""
    s4, sL, sR = sector
    out = []
    e = SU4_EXP[s4]
    blocks = {}
    for i, x in enumerate(e):
        blocks.setdefault(x, []).append(i)
    for x, idx in sorted(blocks.items()):
        if len(idx) >= 2:
            i, j = idx[0], idx[1]
            X = [0] * DIM
            if i < 3:
                X[2 * i:2 * i + 2] = V_ROOT
            if j < 3:
                X[2 * j:2 * j + 2] = (-V_ROOT[0], -V_ROOT[1])
            out.append(('SU(%d)@4%s' % (len(idx), idx), '4', tuple(X)))
    if sL == 'I':
        X = [0] * DIM
        X[6:8] = V_ROOT
        out.append(('SU(2)_L', 'L', tuple(X)))
    if sR == 'I':
        X = [0] * DIM
        X[8:10] = V_ROOT
        out.append(('SU(2)_R', 'R', tuple(X)))
    return out


def na_thetas(fn, sector, F):
    return [(nm, fac, fn(roots(sector, X, F), F) / 2) for nm, fac, X in na_factors(sector)]


def na_thetas_eta(sector, rep):
    return [(nm, fac, ferm_eta(sector, X, rep) / 2) for nm, fac, X in na_factors(sector)]


RES = {}


def block_R():
    head('R. Reduction of 7D CS terms to 4D, per sector (8D extension over M4 x W; maximal-torus bundles on S^2 x S^2)')
    rnd = random.Random(1510)
    say('  R1. Independence of the 8D extension (mod 1): fillings W1 and W2, three lifts, two extension classes, and the')
    say('      deck inversion, for every structure (the fermion densities on W2 only: W1 is not spin)')
    bad = []
    nchk = 0
    for s in SECTORS_X:
        for name, fn in STRUCT.items():
            fills = ['W2'] if name.startswith('f(') else ['W1', 'W2']
            ref = mod1(qform(fn, s, FILL['W2']))
            variants = []
            for wn in fills:
                F = FILL[wn]
                if wn != 'W2':
                    variants.append((wn + ' standard', qform(fn, s, F)))
                variants.append((wn + ' deck-inverted', qform(fn, s, F, negate=True)))
                for t in range(3):
                    a4 = rnd.choice(all_lifts(SU4_EXP[s[0]], rng=1))
                    aL = rnd.choice(all_lifts(SU2_EXP[s[1]], rng=1))
                    aR = rnd.choice(all_lifts(SU2_EXP[s[2]], rng=1))
                    variants.append(('%s lift %s %s %s' % (wn, a4, aL, aR), qform(fn, s, F, lifts=(a4, aL, aR))))
                r = len(F['gen'])
                for t in range(2):
                    ext = {}
                    for key, n in (('4', 4), ('L', 2), ('R', 2)):
                        ms = [[rnd.randint(-2, 2) for _ in range(r)] for _ in range(n - 1)]
                        ms.append([-sum(m[i] for m in ms) for i in range(r)])
                        ext[key] = ms
                    variants.append(('%s extension %d' % (wn, t), qform(fn, s, F, ext=ext)))
            for lab, q in variants:
                nchk += 1
                if mod1(q) != ref:
                    bad.append((NAME(s), name, lab))
    check(not bad, 'R1 %d variant evaluations agree mod 1 with W2 standard (%d disagreements%s)'
          % (nchk, len(bad), (': ' + str(bad[:4])) if bad else ''))
    F = FILL['W2']
    say('')
    say('  R2. Fermion-induced terms: local index density (W2) against eta-invariants (exact, mod 1)')
    badf = []
    for s in SECTORS_X:
        for rep in REPS:
            ql = qform(STRUCT['f' + rep], s, F)
            qe = qform_eta(s, rep)
            if not is_trivial(lin([ql, qe], [1, -1])):
                badf.append((NAME(s), rep))
    check(not badf, 'R2 the local density equals (1/2) sum_chi ind(R_chi) eta_chi mod 1 in all 20 x 4 cases %s'
          % (badf[:4] if badf else ''))
    say('')
    say('  R3. Per sector: CS per factor, and the terms induced by each factor\'s own double-trace term c2(f)^2')
    say('      FULL = induced term non-trivial mod 1 (generic level); NA = theta_h/2pi (mod 1) of each non-abelian factor')
    say('      %-8s %-14s %-6s | %-27s | %s' % ('sector', 'CS (4,L,R)', 'CS int', 'FULL nontrivial: 4, L, R',
                                             'NA thetas from the own terms (level 1)'))
    rows = {}
    for s in SECTORS_X:
        cs = (CS_SCOPING[s[0]], CS_SCOPING[s[1]], CS_SCOPING[s[2]])
        full = {}
        na = {}
        for f in ('4', 'L', 'R'):
            q = qform(STRUCT[OWN[f]], s, F)
            full[f] = not is_trivial(q, 1)
            assert (not is_trivial(q, 1)) == (not is_trivial(q, 2))     # generic level
            assert is_trivial(q, 3)                                     # thirds only
            na[f] = [(nm, th) for nm, fac, th in na_thetas(STRUCT[OWN[f]], s, F) if fac == f]
        rows[s] = dict(cs=cs, full=full, na=na)
        nastr = '; '.join('%s %s' % (nm, fs(th % 1)) for f in ('4', 'L', 'R') for nm, th in na[f]) or '-'
        say('      %-8s %-14s %-6s | %-27s | %s' % (NAME(s), '(%s,%s,%s)' % tuple(fs(x) for x in cs),
                                                  all(x == 0 for x in cs),
                                                  ', '.join('%s %s' % (f, 'YES' if full[f] else 'no') for f in ('4', 'L', 'R')),
                                                  nastr))
    check(all(rows[(('B' if s[0] == 'Binv' else s[0]),) + s[1:]]['full'] == rows[s]['full'] for s in SECTORS_X),
          'R3 B and B^-1 sectors give identical results (merging is consistent)')
    say('')
    say('  R4. Condition (i): "induced theta of factor f fractional" <=> "CS_f(rho) fractional", per sector and factor')
    mism_full, mism_na = [], []
    for s in SECTORS:
        for i, f in enumerate(('4', 'L', 'R')):
            csfrac = rows[s]['cs'][i] != 0
            ffull = rows[s]['full'][f]
            fna = any(th % 1 != 0 for nm, th in rows[s]['na'][f])
            if ffull != csfrac:
                mism_full.append('%s:%s (CS %s, induced %s)' % (NAME(s), f, fs(rows[s]['cs'][i]),
                                                               'nontrivial' if ffull else 'trivial'))
            if fna != csfrac:
                mism_na.append('%s:%s (CS %s, NA theta %s)' % (NAME(s), f, fs(rows[s]['cs'][i]),
                                                              'fractional' if fna else 'none fractional'))
    say('      FULL reading: %d mismatches' % len(mism_full))
    for m in mism_full:
        say('        %s' % m)
    say('      NA reading: %d mismatches' % len(mism_na))
    for m in mism_na:
        say('        %s' % m)
    cond_i_full = not mism_full
    cond_i_na = not mism_na
    say('      (i) holds in the FULL reading: %s; in the NA reading: %s' % (cond_i_full, cond_i_na))
    filt_cs = [NAME(s) for s in SECTORS if all(x == 0 for x in rows[s]['cs'])]
    filt_full = [NAME(s) for s in SECTORS if not any(rows[s]['full'].values())]
    filt_na = [NAME(s) for s in SECTORS if not any(th % 1 for f in ('4', 'L', 'R') for nm, th in rows[s]['na'][f])]
    say('      sectors kept: CS integrality %s' % filt_cs)
    say('                    no fractional induced term (FULL, own terms) %s' % filt_full)
    say('                    no fractional non-abelian theta (NA, own terms) %s' % filt_na)
    check(filt_cs == ['A-I-I', 'B-I-I'], 'R4 the CS filter reproduces the scoping: {A-I-I, B-I-I}')
    say('')
    say('  R5. The SU(4) class B (CS 0) in detail: the c2(4)^2 term on U(3) = S(U(3)xU(1)) bundles')
    s = ('B', 'I', 'I')
    q = qform(STRUCT['c2sq_4'], s, F)
    say('      values on the basis (u0, u1, u2, w0, z0 in h1, h2): %s' % [fs(x) for x in q[0]])
    say('      polarisations (first 12): %s' % [fs(x) for x in q[1][:12]])
    X = (1, 1, 0, 0, 0, 0, 0, 0, 0, 0)
    val = STRUCT['c2sq_4'](roots(s, X, F), F)
    say('      E3 = L(h1+h2) + O + O, fourth line L(-h1-h2): c1(E3)^2 = 2, c2(E3) = 0; induced value %s = %s mod 1'
        % (fs(val), fs(val % 1)))
    check(val % 1 != 0, 'R5 B-I-I: the double-trace term induces a non-trivial (P-odd) term on U(3) bundles with c1^2 = 2')
    na_b = [(nm, th) for nm, fac, th in na_thetas(STRUCT['c2sq_4'], s, F)]
    say('      while the SU(3) theta is %s (integral): the fractional part sits on the U(1)_{B-L} / Z3-flux direction'
        % [(nm, fs(th)) for nm, th in na_b if '@4' in nm])
    say('  R6. The SU(2) class omega (CS 2/3) in detail: c2(L)^2 on the unbroken U(1)_L')
    for s in (('A', 'w', 'I'), ('B', 'w', 'I')):
        q = qform(STRUCT['c2sq_L'], s, F)
        vals = sorted(set(fs(x) for x in q[0] + q[1]))
        say('      %s: values of the induced quadratic form %s' % (NAME(s), vals))
        check(is_trivial(q), 'R6 %s: the c2(L)^2 term induces nothing mod 1 (CS_L = 2/3 notwithstanding)' % NAME(s))
    say('  R7. Other structures: sectors with a non-trivial induced term (level 1; W2)')
    other = {}
    for name in ['mix_4L', 'mix_4R', 'mix_LR', 'p1c2_4', 'p1c2_L', 'p1c2_R'] + ['f' + r for r in REPS]:
        nt = [NAME(s) for s in SECTORS if not is_trivial(qform(STRUCT[name], s, F))]
        other[name] = nt
        say('      %-10s non-trivial in %2d of 16: %s' % (name, len(nt), nt))
    say('      (the gravitational angle of p1 c2(f), the coefficient of p1(M), is k_g int_W c2(F_W) = -k_g CS_f mod 1)')
    say('  R8. Fermion-induced non-abelian thetas (eta route, eps = +1): theta_h/2pi mod 1 per sector, R = (4,2,1)')
    for s in SECTORS:
        th = na_thetas_eta(s, '(4,2,1)')
        say('      %-8s %s' % (NAME(s), '; '.join('%s %s' % (nm, fs(t % 1)) for nm, fac, t in th)))
    a_ii = dict((nm, t % 1) for nm, fac, t in na_thetas_eta(('A', 'I', 'I'), '(4,2,1)'))
    b_ii = dict((nm, t % 1) for nm, fac, t in na_thetas_eta(('B', 'I', 'I'), '(4,2,1)'))
    check(any(v != 0 for v in a_ii.values()) and any(v != 0 for v in b_ii.values()),
          'R8 a single (4,2,1) bulk fermion induces fractional thetas in A-I-I and B-I-I (CS integral there)')
    say('  R9. G_PS-type 4D bundles: half-integral U(1)_L flux w0 = w\'/2 on spin M (the induced term is quadratic, so')
    say('      its value is 1/4 of the integer-flux value). The omega-sector term stays trivial for every level:')
    ok9 = True
    for wn in ('W1', 'W2'):
        for s in SECTORS:
            if s[1] != 'w':
                continue
            q = qform(STRUCT['c2sq_L'], s, FILL[wn])
            # I(w'/2) = I(w')/4 on the w0 block (indices 6, 7): integral for all w' iff the diagonal values and the
            # polarisation, divided by 4, are integers
            diag_ok = all((d / 4) % 1 == 0 for d in q[0][6:8])
            pol_ok = (q[1][PAIRS.index((6, 7))] / 4) % 1 == 0
            if not (diag_ok and pol_ok):
                ok9 = False
    check(ok9, 'R9 omega sectors: c2(L)^2 induces nothing mod 1 also on half-integral U(1)_L fluxes (W1 and W2)')
    RES.update(rows=rows, cond_i_full=cond_i_full, cond_i_na=cond_i_na, filt_cs=filt_cs, filt_full=filt_full,
               filt_na=filt_na, mism_full=mism_full, mism_na=mism_na, other=other)
    say('')


# ---------------------------------------------------------------------------------------------------------- block P
LEVELS = ['c2sq_4', 'c2sq_L', 'c2sq_R', 'mix_4L', 'mix_4R', 'mix_LR', 'p1c2_4', 'p1c2_L', 'p1c2_R',
          'f(4,2,1)', 'f(4,1,2)', 'f(4b,2,1)', 'f(4b,1,2)']
SIGMA = {'c2sq_4': 'c2sq_4', 'c2sq_L': 'c2sq_R', 'c2sq_R': 'c2sq_L', 'mix_4L': 'mix_4R', 'mix_4R': 'mix_4L',
         'mix_LR': 'mix_LR', 'p1c2_4': 'p1c2_4', 'p1c2_L': 'p1c2_R', 'p1c2_R': 'p1c2_L',
         'f(4,2,1)': 'f(4,1,2)', 'f(4,1,2)': 'f(4,2,1)', 'f(4b,2,1)': 'f(4b,1,2)', 'f(4b,1,2)': 'f(4b,2,1)'}


def swapLR(X):
    X = list(X)
    return tuple(X[0:6] + X[8:10] + X[6:8])


def total_form(levels, s, F, Xs):
    return [sum(Fr(k) * STRUCT[n](roots(s, X, F), F) for n, k in levels.items() if k) for X in Xs]


def p_violation(levels, s, F):
    """Fractional parts of I_{P(s)}(sigma X) + I_s(X) on the test set. All zero iff the induced terms of s and P(s) are
    P-images of each other (the mirror configuration lives on the orientation-reversed M, which flips the sign)."""
    A = total_form(levels, s, F, TESTSET)
    B = total_form(levels, Pmap(s), F, [swapLR(X) for X in TESTSET])
    return [((a + b) % 1) for a, b in zip(A, B)]


def block_P():
    head('P. Parity on the 7D CS levels; P-consistency of the induced terms; condition (ii)')
    F = FILL['W2']
    say('  P1. P = (4D parity) x (an orientation-preserving map of K, by T3) x (L <-> R) reverses the orientation of')
    say('      M4 x K, so k_X -> -k_{sigma X} (sigma relabels L <-> R; charge conjugation fixes every quartic invariant, T4;')
    say('      the 7D fermion mass is P-odd, so a fermion pair has eps_{sigma R} = -eps_R)')
    inv_basis = []
    seen = set()
    for X in LEVELS:
        if X in seen:
            continue
        Y = SIGMA[X]
        seen.update({X, Y})
        if X == Y:
            say('      %-10s fixed by sigma: P-invariance forces k = -k, so k = 0' % X)
        else:
            inv_basis.append({X: 1, Y: -1})
            say('      %-10s <-> %-10s: P-invariance forces k_%s = -k_%s' % (X, Y, Y, X))
    say('      dimension of the P-invariant level space: %d' % len(inv_basis))
    check(all(SIGMA[SIGMA[x]] == x for x in LEVELS), 'P1 sigma is an involution on the level labels')
    say('')
    say('  P2. The identity behind P1, on the induced terms: I_X^{P(s)}(sigma X) = I_{sigma X}^s(X) for every structure')
    say('      and sector, so P-invariant levels give P-consistent 4D terms')
    badid = []
    for s in SECTORS:
        for n in LEVELS:
            A = [STRUCT[n](roots(Pmap(s), swapLR(X), F), F) for X in TESTSET]
            B = [STRUCT[SIGMA[n]](roots(s, X, F), F) for X in TESTSET]
            if A != B:
                badid.append((NAME(s), n))
    check(not badid, 'P2 relabelling identity exact in 16 sectors x 13 structures %s' % (badid[:3] if badid else ''))
    rnd = random.Random(20261015)
    viol = []
    for t in range(4):
        lv = {}
        for b in inv_basis:
            c = rnd.choice([-2, -1, 1, 2])
            for X, sg in b.items():
                lv[X] = lv.get(X, 0) + sg * c
        for s in SECTORS:
            if any(v != 0 for v in p_violation(lv, s, F)):
                viol.append((t, NAME(s)))
    check(not viol, 'P2 random P-invariant levels (4 draws): induced terms P-consistent in all 16 sectors %s'
          % (viol[:3] if viol else ''))
    lv = {'c2sq_4': 1}
    v4 = [NAME(s) for s in SECTORS if any(v != 0 for v in p_violation(lv, s, F))]
    say('      control: the P-odd level k(c2(4)^2) = 1 gives P-violating induced terms in %s' % v4)
    check(len(v4) > 0, 'P2 control: the test detects P-violation (it is not vacuous)')
    say('')
    say('  P3. What exact parity leaves: P-symmetric sectors (P(s) = s) with a FRACTIONAL induced term at P-invariant')
    say('      levels; each is P-consistent by P2, so parity does not forbid it')
    reps = {'mix_4L - mix_4R': {'mix_4L': 1, 'mix_4R': -1}, 'c2sq_L - c2sq_R': {'c2sq_L': 1, 'c2sq_R': -1},
            'p1c2_L - p1c2_R': {'p1c2_L': 1, 'p1c2_R': -1}, 'f(4,2,1) - f(4,1,2)': {'f(4,2,1)': 1, 'f(4,1,2)': -1}}
    frac_psym = {}
    for lab, lv in reps.items():
        nt = []
        for s in SECTORS:
            if Pmap(s) != s:
                continue
            vals = total_form(lv, s, F, TESTSET)
            if any(v % 1 for v in vals):
                nt.append(NAME(s))
        frac_psym[lab] = nt
        say('      %-20s fractional and P-consistent in: %s' % (lab, nt))
    say('      the counterexample in detail: C-I-I with k(mix_4L) = -k(mix_4R) = 1')
    s = ('C', 'I', 'I')
    lv = reps['mix_4L - mix_4R']
    ths = {}
    for nm, fac, X in na_factors(s):
        ths[nm] = sum(Fr(k) * STRUCT[n](roots(s, X, F), F) for n, k in lv.items()) / 2
        say('        theta(%s)/2pi = %s' % (nm, fs(ths[nm])))
    check(ths['SU(2)_L'] % 1 != 0 and (ths['SU(2)_L'] + ths['SU(2)_R']) % 1 == 0,
          'P3 C-I-I: theta_L = -theta_R = 2pi x %s, fractional and parity-invariant' % fs(ths['SU(2)_L']))
    say('')
    say('  P4. The fermion version: a P-symmetric pair, (4,2,1) with eps and (4,1,2) with -eps (eta route)')
    pair_th = {}
    for s in SECTORS:
        th1 = na_thetas_eta(s, '(4,2,1)')
        th2 = na_thetas_eta(s, '(4,1,2)')
        tot = {}
        for (nm, fac, t1), (nm2, fac2, t2) in zip(th1, th2):
            assert nm == nm2
            tot[nm] = t1 - t2
        pair_th[s] = tot
    zero4, mirror4, oppLR = True, True, True
    for s in SECTORS:
        tot = pair_th[s]
        for nm, v in tot.items():
            if '@4' in nm:
                if Pmap(s) == s and v % 1 != 0:
                    zero4 = False
                if Pmap(s) != s and (v + pair_th[Pmap(s)][nm]) % 1 != 0:
                    mirror4 = False
        if Pmap(s) == s and 'SU(2)_L' in tot and (tot['SU(2)_L'] + tot['SU(2)_R']) % 1 != 0:
            oppLR = False
    check(zero4, 'P4 in every P-symmetric sector the pair induces no theta for the non-abelian factors inside SU(4)')
    check(mirror4, 'P4 in P-asymmetric sectors those thetas are opposite between mirror sectors')
    check(oppLR, 'P4 in P-symmetric sectors its SU(2)_L and SU(2)_R thetas are opposite (P-consistent)')
    for s in (('A', 'I', 'I'), ('C', 'w', 'w'), ('A', 'w', 'I'), ('A', 'I', 'w')):
        say('      %-8s pair thetas/2pi mod 1: %s' % (NAME(s), {k: fs(v % 1) for k, v in pair_th[s].items()}))
    say('')
    say('  P5. Sectors and parity')
    psym = [NAME(s) for s in SECTORS if Pmap(s) == s]
    pairs = sorted({tuple(sorted((NAME(s), NAME(Pmap(s))))) for s in SECTORS if Pmap(s) != s})
    say('      P-symmetric (8): %s' % psym)
    say('      P-pairs (degenerate mirrors under exact P; a vacuum in either breaks P spontaneously): %s' % pairs)
    removed_by_cs = [NAME(s) for s in SECTORS if NAME(s) not in RES['filt_cs']]
    psym_removed = [x for x in removed_by_cs if x in psym]
    say('      removed by the CS filter although P-symmetric: %s' % psym_removed)
    cond_ii = False
    say('      (ii) holds: %s. Exact parity sets every pure-SU(4) level to zero (P1) and removes no sector: in the' % cond_ii)
    say('      P-symmetric sectors the induced terms are P-consistent, fractional ones included (P2-P4), and the')
    say('      P-asymmetric sectors come in degenerate mirror pairs (P5).')
    RES.update(cond_ii=cond_ii, psym=psym, ppairs=pairs, frac_psym=frac_psym)
    say('')


# ---------------------------------------------------------------------------------------------------------- main
def main():
    say('g_checks.py: door H22-dagger sub-case (g), the kill test of KILL_TEST.txt (15 Oct 2026)')
    say('runtime: Python %s, numpy %s, sympy %s, mpmath %s' % (sys.version.split()[0], np.__version__, sp.__version__,
                                                               mp.__version__))
    say('')
    block_T()
    block_E()
    block_R()
    block_P()
    head('SUMMARY')
    say('  (i)  FULL reading holds: %s;  NA reading holds: %s' % (RES['cond_i_full'], RES['cond_i_na']))
    say('  (ii) holds: %s' % RES['cond_ii'])
    say('  filters: CS %s | FULL %s | NA %s' % (RES['filt_cs'], RES['filt_full'], RES['filt_na']))
    say('  P-symmetric sectors: %s' % RES['psym'])
    nfail = sum(1 for ok, _ in CHECKS if not ok)
    say('  checks: %d run, %d failed' % (len(CHECKS), nfail))
    for ok, lab in CHECKS:
        if not ok:
            say('    FAILED: %s' % lab)
    with open(os.path.join(HERE, 'g_checks_output.txt'), 'w', newline='\n', encoding='utf-8') as fh:
        fh.write(OUT.getvalue())
    js = dict(eta_K={str(k): str(v) for k, v in ETA['K'].items()}, eta_sign=str(ETA['sign']),
              cond_i_full=RES['cond_i_full'], cond_i_na=RES['cond_i_na'], cond_ii=RES['cond_ii'],
              filt_cs=RES['filt_cs'], filt_full=RES['filt_full'], filt_na=RES['filt_na'], psym=RES['psym'],
              ppairs=RES['ppairs'], frac_psym=RES['frac_psym'], mism_full=RES['mism_full'], mism_na=RES['mism_na'],
              other=RES['other'], checks_run=len(CHECKS), checks_failed=nfail)
    with open(os.path.join(HERE, 'g_checks.json'), 'w', newline='\n', encoding='utf-8') as fh:
        json.dump(js, fh, indent=1)


if __name__ == '__main__':
    main()
