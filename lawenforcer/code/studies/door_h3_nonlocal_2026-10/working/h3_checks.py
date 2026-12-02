"""Door H3 (non-local rules) scoping: checks L1-L5 as frozen in H3_FROZEN.txt (prefix sha256 d7227024...06f2).

Conventions. eta = diag(-1, 1, 1, 1); since eta is its own inverse, a lower-index array contracts with ETA. In Fourier
space d_a -> i k_a, and the factors of i are dropped consistently: every relation checked is homogeneous in k.
- h is a symmetric 4x4 array h_ab; (h k)_a = h_ab eta^bc k_c; tr h = eta^ab h_ab; k^2 = eta^ab k_a k_b.
- v_a = (h k)_a - (1/2) k_a tr h is the Fourier form of the de Donder vector V_a = d^b h_ab - (1/2) d_a h.
- A linearised diffeomorphism acts as h -> h + k (.) xi, with (k (.) xi)_ab = k_a xi_b + k_b xi_a.
- For two covectors a, b, (a ^ b)_cd = a_c b_d - a_d b_c.

Run: python h3_checks.py   (system Python 3.11 with sympy and numpy; output captured to h3_checks_run1_output.txt)
"""
import hashlib
import itertools
import pathlib
import random

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
PREFIX_SHA = 'd7227024904f59a6afe771e8f693bdf634cdc34abd80cefeb1ec2efcade406f2'
RESULTS = []


def report(name, ok, detail=''):
    RESULTS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ''), flush=True)


def frozen_prefix_sha():
    b = (HERE / 'H3_FROZEN.txt').read_bytes()
    m = b'\n=== END OF FROZEN PREFIX ===\n'
    i = b.index(m) + len(m)
    return hashlib.sha256(b[:i]).hexdigest()


ETA = sp.diag(-1, 1, 1, 1)


def sym_h(name='h'):
    s = sp.symbols(f'{name}0:4_0:4')
    return sp.Matrix(4, 4, lambda a, b: s[4 * min(a, b) + max(a, b)])


def vec(name):
    return sp.Matrix(sp.symbols(f'{name}0:4'))


def dot(a, b):
    return (a.T * ETA * b)[0, 0]


def hk(h, k):
    return h * ETA * k


def tr(h):
    return (ETA * h).trace()


def dvec(h, k):
    return hk(h, k) - sp.Rational(1, 2) * k * tr(h)


def wedge(a, b):
    return a * b.T - b * a.T


def gauge(k, xi):
    return k * xi.T + xi * k.T


def eps4(a, b, c, d):
    return sp.LeviCivita(a, b, c, d)


def hodge_like(k, w):
    """Q_ab = eps_abcd k^c w^d, with the upper indices raised by eta."""
    ku, wu = ETA * k, ETA * w
    return sp.Matrix(4, 4, lambda a, b: sum(eps4(a, b, c, d) * ku[c] * wu[d] for c in range(4) for d in range(4)))


def three_form_of(k, F):
    """T_abc = k_a F_bc + k_b F_ca + k_c F_ab: zero iff the two-form F is closed (dF = 0 in Fourier space)."""
    return [sp.expand(k[a] * F[b, c] + k[b] * F[c, a] + k[c] * F[a, b])
            for a, b, c in itertools.combinations(range(4), 3)]


def is_zero_matrix(M):
    return all(sp.simplify(x) == 0 for x in M)


print(f'h3_checks: frozen prefix sha256 {frozen_prefix_sha()}')
report('L0 the frozen prefix of H3_FROZEN.txt verifies', frozen_prefix_sha() == PREFIX_SHA)

# ------------------------------------------------------------------ L1: the de Donder vector shifts by box xi
h, k, xi = sym_h(), vec('k'), vec('xi')
k2 = dot(k, k)
dv = sp.expand(dvec(h + gauge(k, xi), k) - dvec(h, k) - k2 * xi)
report('L1 de Donder shift: v(h + k(.)xi) = v(h) + k^2 xi, i.e. V -> V + box xi, so E * V is invariant under '
       'linearised diffeomorphisms of compact support [exact]', is_zero_matrix(dv))

# ------------------------------------------------------------------ L2: one-form ansatz
c1, c2, c3 = sp.symbols('c1 c2 c3')


def one_form(hh):
    return c1 * k * tr(hh) + c2 * k * dot(k, hk(hh, k)) + c3 * hk(hh, k)


dA = sp.expand(one_form(h + gauge(k, xi)) - one_form(h))
rest = dA - c3 * k2 * xi
par = is_zero_matrix(wedge(rest, k))
F_only_c3 = is_zero_matrix(wedge(k, one_form(h)) - c3 * wedge(k, hk(h, k)))
report('L2 one-forms: for A = c1 k tr h + c2 k (khk) + c3 (hk), the gauge variation is c3 k^2 xi plus a multiple of k, '
       'and the field strength k ^ A depends on c3 only (so invariance forces c3 k^2 = 0) [exact]', par and F_only_c3)

# ------------------------------------------------------------------ L3: two-forms
# (a) dimension count of so(1,3)-invariants in Sym^2 V (x) Sym^d V (x) Lambda^2 V, d = 0..3 (V = R^{1,3}).


def lorentz_gens():
    E = lambda i, j: np.eye(4)[:, [i]] @ np.eye(4)[[j], :]
    gens = []
    for i, j in itertools.combinations(range(1, 4), 2):
        gens.append(E(i, j) - E(j, i))
    for i in range(1, 4):
        gens.append(E(0, i) + E(i, 0))
    eta = np.diag([-1.0, 1, 1, 1])
    assert all(np.allclose(L.T @ eta + eta @ L, 0) for L in gens)
    return gens


def sym2_rep(L):
    basis = [(a, b) for a in range(4) for b in range(a, 4)]
    idx = {p: n for n, p in enumerate(basis)}
    M = np.zeros((10, 10))
    for n, (a, b) in enumerate(basis):
        T = np.zeros((4, 4))
        T[a, b] = T[b, a] = 1.0
        S = L @ T + T @ L.T
        for m, (c, d) in enumerate(basis):
            M[m, n] = S[c, d]
    return M


def lam2_rep(L):
    basis = list(itertools.combinations(range(4), 2))
    M = np.zeros((6, 6))
    for n, (a, b) in enumerate(basis):
        T = np.zeros((4, 4))
        T[a, b], T[b, a] = 1.0, -1.0
        S = L @ T + T @ L.T
        for m, (c, d) in enumerate(basis):
            M[m, n] = S[c, d]
    return M


def symd_rep(L, d):
    """Sym^d V as homogeneous polynomials in y; the representation D_L p = (L^T y) . grad p."""
    monos = [m for m in itertools.product(range(d + 1), repeat=4) if sum(m) == d]
    idx = {m: n for n, m in enumerate(monos)}
    M = np.zeros((len(monos), len(monos)))
    for n, m in enumerate(monos):
        for j in range(4):
            if m[j] == 0:
                continue
            # d/dy_j of y^m = m_j y^(m - e_j); multiply by (L^T y)_j = sum_i L[i, j] y_i
            for i in range(4):
                if L[i, j] == 0:
                    continue
                mm = list(m)
                mm[j] -= 1
                mm[i] += 1
                M[idx[tuple(mm)], n] += m[j] * L[i, j]
    return M


def invariant_dim(d):
    gens = lorentz_gens()
    rows = []
    for L in gens:
        A, B, C = sym2_rep(L), symd_rep(L, d), lam2_rep(L)
        IA, IB, IC = np.eye(A.shape[0]), np.eye(B.shape[0]), np.eye(C.shape[0])
        rows.append(np.kron(np.kron(A, IB), IC) + np.kron(np.kron(IA, B), IC) + np.kron(np.kron(IA, IB), C))
    # sanity: the three maps are representations (bracket closes) on the first pair of generators
    L1_, L2_ = gens[0], gens[3]
    br = L1_ @ L2_ - L2_ @ L1_
    for rep in (sym2_rep, lam2_rep, lambda X: symd_rep(X, max(d, 1))):
        assert np.allclose(rep(L1_) @ rep(L2_) - rep(L2_) @ rep(L1_), rep(br))
    S = np.vstack(rows)
    sv = np.linalg.svd(S, compute_uv=False)
    tol = 1e-9 * sv[0]
    nullity = S.shape[1] - int((sv > tol).sum())
    gap = (float(sv[sv > tol].min()) if (sv > tol).any() else None)
    return nullity, gap


dims = {d: invariant_dim(d) for d in range(4)}
report('L3a the so(1,3)-equivariant linear maps (h, k^d) -> two-form have dimension 0, 0, 2, 0 for d = 0..3, so at '
       'derivative degree 2 the only covariant two-forms are P = k ^ (hk) and Q = eps(k, hk) [SVD rank; smallest '
       'kept singular value reported]',
       [dims[d][0] for d in range(4)] == [0, 0, 2, 0], {d: (dims[d][0], round(dims[d][1], 4)) for d in dims})

# (b) P and Q: explicit, independent, gauge variations k^2 (k ^ xi) and k^2 eps(k, xi)
P = lambda hh: wedge(k, hk(hh, k))
Q = lambda hh: hodge_like(k, hk(hh, k))
dP = sp.expand(P(h + gauge(k, xi)) - P(h) - k2 * wedge(k, xi))
dQ = sp.expand(Q(h + gauge(k, xi)) - Q(h) - k2 * hodge_like(k, xi))
random.seed(20251020)
num = {s: sp.Integer(random.randint(-5, 5)) for s in list(h.free_symbols)}
num.update({k[0]: 2, k[1]: 1, k[2]: -3, k[3]: 1})
PQ_indep = sp.Matrix([[x for x in P(h).subs(num)], [x for x in Q(h).subs(num)]]).rank() == 2
report('L3b P = k ^ (hk) and Q = eps(k, hk) are independent, and shift by k^2 (k ^ xi) and k^2 eps(k, xi) under '
       'h -> h + k(.)xi, so invariance forces both coefficients to be supported on k^2 = 0 [exact]',
       is_zero_matrix(dP) and is_zero_matrix(dQ) and PQ_indep)

# (c) closure on the cone: k ^ P = 0 identically; k ^ Q != 0 for generic h on a null k (Q is not a field strength)
kn = sp.Matrix([5, 3, 4, 0])          # -25 + 9 + 16 = 0
assert dot(kn, kn) == 0
hn = sp.Matrix(4, 4, lambda a, b: sp.Integer(((a + 1) * (b + 2) + (b + 1) * (a + 2)) % 7 - 3))
closedP = all(x == 0 for x in three_form_of(k, P(h)))
Qn = hodge_like(kn, hk(hn, kn))
TQn = three_form_of(kn, Qn)
khk_n = dot(kn, hk(hn, kn))
report('L3c Bianchi on the cone: k ^ P = 0 identically, while k ^ Q is nonzero on a null k for a generic h (it is '
       'proportional to k.h.k), so a closed field strength has no Q part [exact]',
       closedP and any(x != 0 for x in TQn) and khk_n != 0, f'k.h.k = {khk_n}; nonzero components of k^Q: '
       f'{sum(1 for x in TQn if x != 0)}')

# ------------------------------------------------------------------ L4: harmonic coordinates to first order
t, X, Y, Z, e = sp.symbols('t x y z epsilon')
xs = [t, X, Y, Z]
random.seed(7)
hpoly = sp.Matrix(4, 4, lambda a, b: 0)
for a in range(4):
    for b in range(a, 4):
        p = sum(sp.Integer(random.randint(-3, 3)) * xs[i] * xs[j] for i in range(4) for j in range(i, 4))
        p += sum(sp.Integer(random.randint(-3, 3)) * xs[i] for i in range(4))
        hpoly[a, b] = hpoly[b, a] = p
point = {t: sp.Rational(1, 3), X: sp.Rational(-1, 2), Y: sp.Rational(2, 5), Z: sp.Rational(1, 7)}
s_ = sp.Symbol('s')
# box_g x^a = (1/sqrt(-g)) d_mu (sqrt(-g) g^{mu a}). Its first order in e at the point is sum_mu d_e d_mu f^{mu a} at
# e = 0, with f^{mu a} = sqrt(-g) g^{mu a} (at e = 0, f is the constant eta^{mu a}, so the 1/sqrt(-g) factor adds
# nothing at first order). Each d_mu is taken along the line x = point + s e_mu, which keeps the exact inverse small.
ok4 = True
vals = []
hup = ETA * hpoly * ETA
trh = (ETA * hpoly).trace()
for a in range(4):
    first = 0
    for mu in range(4):
        line = {xs[i]: point[xs[i]] + (s_ if i == mu else 0) for i in range(4)}
        g_line = ETA + e * hpoly.subs(line)
        det_line = sp.expand(g_line.det())
        f_mu_a = sp.sqrt(-det_line) * g_line.adjugate()[mu, a] / det_line
        first += sp.diff(f_mu_a, e, s_).subs({e: 0, s_: 0})
    # -V^a = -(d_mu h^{mu a} - (1/2) d^a tr h), indices raised with eta
    Va = sum(sp.diff(hup[mu, a], xs[mu]) for mu in range(4)) - sp.Rational(1, 2) * ETA[a, a] * sp.diff(trh, xs[a])
    diff_ = sp.simplify(first + Va.subs(point))
    vals.append(diff_)
    ok4 &= diff_ == 0
report('L4 harmonic coordinates: d/de (box_g x^a) at e = 0 equals -V^a for g = eta + e h (random quadratic h, exact '
       'at a sample point), so y = x + zeta harmonic needs box zeta = V and zeta_ret - zeta_adv = E * V [exact]', ok4,
       f'residuals {vals}')

# ------------------------------------------------------------------ L5: on-shell content
# Exact Ricci at x = 0 of g = eta + e * (1/2) H (k.x)^2 with null k: linear in e, equal to (k v + v k - k^2 H)/2.
kx = sum(kn[i] * xs[i] for i in range(4))   # k_a x^a, with lower k_a = kn and x^a = (t, x, y, z)
S = sp.Symbol('S')


def ricci_at_origin(Hm):
    gS = ETA + S * Hm
    giS = sp.simplify(gS.inv())                  # rational in the scalar S, then S -> e (k.x)^2 / 2
    prof = e * sp.Rational(1, 2) * kx ** 2
    gg = gS.subs(S, prof)
    gi = giS.subs(S, prof)
    Gam = [[[sum(gi[c, d] * (sp.diff(gg[d, a], xs[b]) + sp.diff(gg[d, b], xs[a]) - sp.diff(gg[a, b], xs[d]))
                 for d in range(4)) / 2 for b in range(4)] for a in range(4)] for c in range(4)]
    R = sp.zeros(4, 4)
    for a in range(4):
        for b in range(4):
            expr = 0
            for c in range(4):
                expr += sp.diff(Gam[c][a][b], xs[c]) - sp.diff(Gam[c][a][c], xs[b])
                for d in range(4):
                    expr += Gam[c][c][d] * Gam[d][a][b] - Gam[c][b][d] * Gam[d][a][c]
            R[a, b] = sp.simplify(expr.subs({t: 0, X: 0, Y: 0, Z: 0}))
    return R


Hnum = sp.Matrix(4, 4, lambda a, b: sp.Integer((3 * a + 5 * b + a * b) % 5 - 2) if a <= b else 0)
Hnum = Hnum + Hnum.T - sp.diag(*[Hnum[i, i] for i in range(4)])
Rn = ricci_at_origin(Hnum)
vn = dvec(Hnum, kn)
pred = (kn * vn.T + vn * kn.T) / 2 * e     # k^2 = 0
ricci_ok = is_zero_matrix(Rn - pred)
# On the cone: the H with Ricci = 0 form a linear space; on it k ^ v = 0. Ricci proportional to k k iff k ^ v = 0.
Hgen = sym_h('H')
vg = dvec(Hgen, kn)
Rg = (kn * vg.T + vg * kn.T) / 2
sol = sp.solve(list(Rg), list(Hgen.free_symbols), dict=True)
Fg = wedge(kn, vg)
flat_ok = all(is_zero_matrix(Fg.subs(s)) for s in sol) and len(sol) > 0
Fn = wedge(kn, vn)
generic_nonzero = not is_zero_matrix(Fn)
# Converse: k ^ v = 0 forces the on-shell Ricci tensor to be a multiple of k k (rank <= 1, along k).
sol2 = sp.solve(list(Fg), list(Hgen.free_symbols), dict=True)
conv_ok = len(sol2) > 0 and all((Rg.subs(s2)).rank() <= 1 and is_zero_matrix(wedge(Rg.subs(s2) * ETA * kn, kn))
                                for s2 in sol2)
report('L5 on-shell content: the exact Ricci tensor of eta + e (1/2) H (k.x)^2 at the origin is e (k v + v k)/2 for '
       'null k; Ricci-flat H give k ^ v = 0 (vacuum waves carry no light-cone field strength), a generic H gives '
       'k ^ v != 0, and k ^ v = 0 leaves a Ricci tensor proportional to k k. (A static source has k0 = 0, and with '
       'k^2 = 0 that forces k = 0: no static light-cone field.) [exact]',
       ricci_ok and flat_ok and generic_nonzero and conv_ok,
       f'Ricci match {ricci_ok}; Ricci-flat branches {len(sol)} give F = 0: {flat_ok}; generic F nonzero '
       f'{generic_nonzero}; converse {conv_ok}')

print()
print(f'{sum(RESULTS)}/{len(RESULTS)} checks passed')
