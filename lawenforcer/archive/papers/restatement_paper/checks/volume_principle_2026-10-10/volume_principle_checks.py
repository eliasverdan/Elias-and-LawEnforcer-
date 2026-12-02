"""Check (A27) for the draft Proposition 'The volume element' (restatement, 10 Oct 2026 draft).

Conventions as in the restatement: eta = diag(1,-1,-1,-1), V = Sym^2, G_lam(h,k) = tr(g^-1 h g^-1 k)
+ lam tr(g^-1 h) tr(g^-1 k), T_g h = h - (1/2) g tr(g^-1 h), vol(g) = |det g|^(1/2), Gamma(g) = vol(g) g^-1.
Every claim of the proposition is checked; exact (sympy) where marked [exact].

 (i)   second variation of |det g|^p is -p |det g|^p G_{-p}(h,h)                       [exact, n = 4, general h]
 (ii)  d vol_g(h) = (1/2) vol tr(g^-1 h) = G_{-1/2}(-(1/2) vol g, h) in n = 4;           [exact]
       stab of g in so(V, G_{-1/2}) has dimension 36 = dim so(6,3); with the e0 majorant 18 = so(6)+so(3)
 (iii) Gamma(Gamma(g)) = |det g|^((n-4)/4) g                                           [exact, diagonal g, n = 2..7;
       numeric, random g]; d Gamma_g(h) = -vol(g) g^-1 (T_g h) g^-1                     [exact, n = 4, g = eta]
 (iv)  T^2 h - h = ((n-4)/4) g tr(g^-1 h); G_{-1/2}(Th,Tk) - G_{-1/2}(h,k) = -(n-2)(n-4)/8 t_h t_k;
       G_{-1/2}(h,Tk) - G_0(h,k) = ((n-4)/4) t_h t_k                                    [exact, symbolic n]
 (v)   R = tau o T with tau the reflection along e0: R^2 = 1, G_{-1/2}(h, R h) = sum h_{mu nu}^2,
       V_- = span(shifts, eta), V_+ = traceless spatial + lapse-like diag(1,1/3,1/3,1/3);
       stabiliser of R in so(V, G_{-1/2}) has dimension 21                               [exact + numeric rank]
 (vi)  the cosmological term: Lambda vol(eta + h) = Lambda (1 + (1/2) tr H - (1/4) G_{-1/2}(h,h) + O(h^3))  [exact]
Run with the Codex 3.12 runtime; sympy and numpy are vendored in spectral_route_2026-09/scripts/_deps.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
DEPS = HERE.parents[3] / 'spectral_route_2026-09' / 'scripts' / '_deps'
if DEPS.exists():
    sys.path.insert(0, str(DEPS))

import numpy as np
import sympy as sp

ETA = sp.diag(1, -1, -1, -1)
results = []


def report(name, ok):
    results.append((name, bool(ok)))
    print('   %-74s %s' % (name, 'PASS' if ok else 'FAIL'))


def sym_h(prefix):
    M = sp.zeros(4, 4)
    for i in range(4):
        for j in range(i, 4):
            M[i, j] = M[j, i] = sp.Symbol('%s%d%d' % (prefix, i, j))
    return M


def G(h, k, lam, g=ETA):
    gi = g.inv()
    return sp.expand((gi * h * gi * k).trace() + lam * (gi * h).trace() * (gi * k).trace())


def T(h, g=ETA):
    return h - sp.Rational(1, 2) * g * (g.inv() * h).trace()


h, k = sym_h('h'), sym_h('k')
t, p = sp.symbols('t p')

print('(i) second variation')
f = sp.exp(p * sp.log(sp.Abs(1) * (-(ETA + t * h).det())))       # |det| = -det near eta (det eta = -1)
d2 = sp.diff(f, t, 2).subs(t, 0)
report('d^2/dt^2 |det(eta+th)|^p = -p G_{-p}(h,h)  [exact]', sp.simplify(sp.expand(d2) + p * G(h, h, -p)) == 0)

print('(ii) first variation, gradient and its stabiliser')
vol = sp.sqrt(-(ETA + t * h).det())
d1 = sp.diff(vol, t).subs(t, 0)
report('d vol(h) = (1/2) tr(eta^-1 h)  [exact]', sp.simplify(d1 - (ETA.inv() * h).trace() / 2) == 0)
report('(1/2) tr(eta^-1 h) = G_{-1/2}(-(1/2) eta, h)  [exact]',
       sp.simplify((ETA.inv() * h).trace() / 2 - G(-ETA / 2, h, sp.Rational(-1, 2))) == 0)


def frob_basis():
    B = []
    for i in range(4):
        for j in range(i, 4):
            E = np.zeros((4, 4))
            if i == j:
                E[i, i] = 1.0
            else:
                E[i, j] = E[j, i] = 2 ** -0.5
            B.append(E)
    return B


EN = np.diag([1.0, -1.0, -1.0, -1.0])
EIN = np.linalg.inv(EN)
B = frob_basis()
co = lambda M: np.array([np.trace(E @ M) for E in B])
Gn = lambda x, y: np.trace(EIN @ x @ EIN @ y) - 0.5 * np.trace(EIN @ x) * np.trace(EIN @ y)
Gm = np.array([[Gn(a, b) for b in B] for a in B])


def nullity(rows):
    s = np.linalg.svd(np.array(rows), compute_uv=False)
    return int((s < 1e-9 * max(1.0, s[0])).sum())


def so_rows(Gm):
    N = Gm.shape[0]
    rows = []
    for a in range(N):
        for b in range(N):
            r = np.zeros(N * N)
            for c in range(N):
                r[c * N + a] += Gm[c, b]
                r[c * N + b] += Gm[a, c]
            rows.append(r)
    return rows


def kills(vec):
    N = len(vec)
    rows = []
    for a in range(N):
        r = np.zeros(N * N)
        for c in range(N):
            r[a * N + c] += vec[c]
        rows.append(r)
    return rows


def commutes(Rm):
    N = Rm.shape[0]
    rows = []
    for a in range(N):
        for b in range(N):
            r = np.zeros(N * N)
            for c in range(N):
                r[a * N + c] += Rm[c, b]
                r[c * N + b] -= Rm[a, c]
            rows.append(r)
    return rows


eta_c = co(EN)
report('dim stab(eta) in so(V,G_{-1/2}) = 36 (so(6,3))', nullity(so_rows(Gm) + kills(eta_c)) == 36)
report('dim so(V,G_{-1/2}) = 45', nullity(so_rows(Gm)) == 45)

print('(iii) the gothic map')
n = sp.Symbol('n', positive=True, integer=True)
ok_diag = True
for nn in range(2, 8):
    ds = sp.symbols('d0:%d' % nn, positive=True)
    signs = [1] + [-1] * (nn - 1)
    g = sp.diag(*[s * d for s, d in zip(signs, ds)])
    absdet = sp.prod(ds)
    Gam = lambda m, ad: sp.sqrt(ad) * m.inv()
    g1 = Gam(g, absdet)
    absdet1 = sp.simplify(sp.Abs(g1.det()))
    g2 = Gam(g1, absdet1)
    target = absdet ** sp.Rational(nn - 4, 4) * g
    ok_diag = ok_diag and sp.simplify(g2 - target) == sp.zeros(nn, nn)
report('Gamma(Gamma(g)) = |det g|^((n-4)/4) g, diagonal g, n = 2..7  [exact]', ok_diag)
rng = np.random.default_rng(20261010)
worst = 0.0
for nn in (3, 4, 5, 6):
    A = rng.normal(size=(nn, nn)) + 2 * np.eye(nn)
    g = A.T @ np.diag([1.0] + [-1.0] * (nn - 1)) @ A
    Gam = lambda m: np.sqrt(abs(np.linalg.det(m))) * np.linalg.inv(m)
    worst = max(worst, np.linalg.norm(Gam(Gam(g)) - abs(np.linalg.det(g)) ** ((nn - 4) / 4) * g)
                / np.linalg.norm(g))
report('same identity for random Lorentzian g, n = 3..6 (relative error %.0e)' % worst, worst < 1e-10)
Gam_t = sp.sqrt(-(ETA + t * h).det()) * (ETA + t * h).inv()
dG = sp.diff(Gam_t, t).subs(t, 0)
report('d Gamma_eta(h) = -eta^-1 (T h) eta^-1  [exact]',
       sp.simplify(dG + ETA.inv() * T(h) * ETA.inv()) == sp.zeros(4, 4))

print('(iv) trace reversal in dimension n (symbolic)')
th, tk, trhk = sp.symbols('t_h t_k tr_hk')
# for g-traces: tr(g^-1 T h) = t_h (1 - n/2); tr(g^-1 Th g^-1 Tk) = tr_hk + (n/4 - 1) t_h t_k
trT = th * (1 - n / 2)
trTT = trhk + (n / 4 - 1) * th * tk
T2_coeff = sp.simplify(-sp.Rational(1, 2) * (th - n * th / 2) - sp.Rational(1, 2) * th)   # T(Th) - h = coeff * g
report('T^2 h - h = ((n-4)/4) t_h g', sp.simplify(T2_coeff - (n - 4) / 4 * th) == 0)
iso = sp.simplify((trTT - sp.Rational(1, 2) * trT * tk * (1 - n / 2)) - (trhk - sp.Rational(1, 2) * th * tk))
report('G_{-1/2}(Th,Tk) - G_{-1/2}(h,k) = -(n-2)(n-4)/8 t_h t_k', sp.simplify(iso + (n - 2) * (n - 4) / 8 * th * tk) == 0)
mix = sp.simplify((trhk - sp.Rational(1, 2) * th * tk - sp.Rational(1, 2) * th * tk * (1 - n / 2)) - trhk)
report('G_{-1/2}(h,Tk) - G_0(h,k) = ((n-4)/4) t_h t_k', sp.simplify(mix - (n - 4) / 4 * th * tk) == 0)
# exact n = 4 matrix check of the same three identities
report('n = 4 matrices: T^2 = 1  [exact]', sp.simplify(T(T(h)) - h) == sp.zeros(4, 4))
report('n = 4 matrices: G_{-1/2}(Th,Tk) = G_{-1/2}(h,k)  [exact]',
       sp.simplify(G(T(h), T(k), sp.Rational(-1, 2)) - G(h, k, sp.Rational(-1, 2))) == 0)
report('n = 4 matrices: G_{-1/2}(h,Tk) = tr(g^-1 h g^-1 k)  [exact]',
       sp.simplify(G(h, T(k), sp.Rational(-1, 2)) - G(h, k, 0)) == 0)

print('(v) the observer polarisation R = tau o T')
tau = sp.diag(-1, 1, 1, 1)            # the reflection along e0 acting on vectors; on forms h -> tau^T h tau
taus = lambda m: tau.T * m * tau
R = lambda m: taus(T(m))
report('R^2 = 1  [exact]', sp.simplify(R(R(h)) - h) == sp.zeros(4, 4))
frob = sum(h[i, j] ** 2 for i in range(4) for j in range(4))
report('G_{-1/2}(h, R h) = sum_{mu,nu} h_{mu nu}^2  [exact]',
       sp.simplify(G(h, R(h), sp.Rational(-1, 2)) - frob) == 0)
shift = sp.zeros(4, 4); shift[0, 1] = shift[1, 0] = 1
lapse = sp.diag(1, sp.Rational(1, 3), sp.Rational(1, 3), sp.Rational(1, 3))
shear = sp.diag(0, 1, -1, 0)
report('R(shift) = -shift, R(eta) = -eta  [exact]', R(shift) == -shift and R(ETA) == -ETA)
report('R(lapse-like diag(1,1/3,1/3,1/3)) = lapse-like, R(traceless spatial) = itself  [exact]',
       R(lapse) == lapse and R(shear) == shear)
Rn = lambda m: (np.diag([-1.0, 1.0, 1.0, 1.0]) @ (m - 0.5 * EN * np.trace(EIN @ m)) @ np.diag([-1.0, 1.0, 1.0, 1.0]))
Rm = np.array([co(Rn(b)) for b in B]).T
report('dim of the stabiliser of R in so(V,G_{-1/2}) = 21 (so(6)+so(4))', nullity(so_rows(Gm) + commutes(Rm)) == 21)
report('K cap stab(eta) has dimension 18 (so(6)+so(3))',
       nullity(so_rows(Gm) + commutes(Rm) + kills(eta_c)) == 18)

print('(vi) the cosmological term')
ser = sp.series(sp.sqrt(-(ETA + t * h).det()), t, 0, 3).removeO()
report('vol(eta+th) = 1 + (t/2) tr H - (t^2/4) G_{-1/2}(h,h) + O(t^3)  [exact]',
       sp.simplify(ser - (1 + t * (ETA.inv() * h).trace() / 2 - t ** 2 * G(h, h, sp.Rational(-1, 2)) / 4)) == 0)

print()
npass = sum(ok for _, ok in results)
print('SUMMARY: %d/%d PASS' % (npass, len(results)))
