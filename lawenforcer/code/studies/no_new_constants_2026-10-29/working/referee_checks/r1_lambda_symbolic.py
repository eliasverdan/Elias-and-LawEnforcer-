"""r1_lambda_symbolic.py -- referee check, independent of nnc_*.py (29 Oct 2026).

Exact (sympy) checks on the irreducible Sym^2 bundles:
 (a) the O(1,3)-invariant symmetric forms on Sym^2 R^4 (covariant and contravariant) are exactly 2-dimensional,
     solved over all 55 symmetric forms (not assumed to be DeWitt);
 (b) the gauge planes P_k are DERIVED by differentiating the group action on the section |g|^s g (resp. |g|^s g^-1)
     along A = 1 + e X with X = xi k^T (X^mu_nu = xi^mu k_nu);
 (c) (N3a) on the 2-dim family, with exact rational null covectors, gives lambda(s) symbolically; compared with the
     closed forms -1/4 - 1/(4(1 +- 4s)^2);
 (d) unimodular weights: the solution is tr(x)tr only (degenerate);
 (e) signature of the solution at a few rational s (exact char-poly root count via numpy on exact matrix).
Run from this folder: python r1_lambda_symbolic.py > r1_lambda_symbolic_output.txt
"""
import itertools
import numpy as np
import sympy as sp

eta = sp.diag(-1, 1, 1, 1)
s = sp.symbols('s')
FAILS = []


def report(tag, ok, msg):
    print(('PASS ' if ok else 'FAIL ') + tag + '  ' + msg)
    if not ok:
        FAILS.append(tag)


# basis of Sym^2: symmetric 4x4 matrices E_ij + E_ji (i<j), E_ii -- deliberately NOT orthonormal
def symbasis():
    out = []
    for i in range(4):
        for j in range(i, 4):
            M = sp.zeros(4, 4)
            M[i, j] = 1
            M[j, i] = 1
            out.append(M)
    return out


SB = symbasis()


def coords(M):
    """coordinates of a symmetric matrix in SB (exact)."""
    c = []
    for i in range(4):
        for j in range(i, 4):
            c.append(M[i, j])
    return sp.Matrix(c)


def matrix_of(act):
    return sp.Matrix.hstack(*[coords(act(b)) for b in SB])


def so13_group_like():
    """so(1,3) generators acting on vectors: X = eta*(E_ij - E_ji)."""
    gens = []
    for i in range(4):
        for j in range(i + 1, 4):
            A = sp.zeros(4, 4)
            A[i, j] = 1
            A[j, i] = -1
            gens.append(eta * A)
    return gens


P = sp.diag(1, -1, 1, 1)
T = sp.diag(-1, 1, 1, 1)


def invariant_forms(rep_lie, rep_grp):
    """all symmetric 10x10 B with R^T B + B R = 0 (Lie) and G^T B G = B (group). Exact nullspace."""
    n = 10
    syms = sp.symbols('b0:%d' % (n * (n + 1) // 2))
    B = sp.zeros(n, n)
    k = 0
    for i in range(n):
        for j in range(i, n):
            B[i, j] = syms[k]
            B[j, i] = syms[k]
            k += 1
    eqs = []
    for R in rep_lie:
        eqs += list(R.T * B + B * R)
    for G in rep_grp:
        eqs += list(G.T * B * G - B)
    Msys, _ = sp.linear_eq_to_matrix(eqs, syms)
    ns = Msys.nullspace()
    forms = []
    for v in ns:
        Bv = B.subs(dict(zip(syms, v)))
        forms.append(Bv)
    return forms


# covariant: h -> A^{-T} h A^{-1}; Lie: h -> -X^T h - h X. contravariant: u -> A u A^T; Lie: X u + u X^T
cov_lie = [matrix_of(lambda h, X=X: -X.T * h - h * X) for X in so13_group_like()]
cov_grp = [matrix_of(lambda h, G=G: G.inv().T * h * G.inv()) for G in (P, T)]
con_lie = [matrix_of(lambda u, X=X: X * u + u * X.T) for X in so13_group_like()]
con_grp = [matrix_of(lambda u, G=G: G * u * G.T) for G in (P, T)]

Fcov = invariant_forms(cov_lie, cov_grp)
Fcon = invariant_forms(con_lie, con_grp)
report('a1', len(Fcov) == 2, f'O(1,3)-invariant symmetric forms on Sym^2 T* (all 55 unknowns): dim {len(Fcov)}')
report('a2', len(Fcon) == 2, f'O(1,3)-invariant symmetric forms on Sym^2 T  (all 55 unknowns): dim {len(Fcon)}')
Fcov_so = invariant_forms(cov_lie, [])
report('a3', len(Fcov_so) == 2, f'SO+ only: dim {len(Fcov_so)} (no epsilon-type symmetric form on Sym^2)')

# DeWitt basis in these coordinates, to identify the 2-dim spaces
def gram(form_fn):
    return sp.Matrix(10, 10, lambda a, b: form_fn(SB[a], SB[b]))


G1c = gram(lambda h, k: (eta * h * eta * k).trace())          # covariant, indices raised with eta
G2c = gram(lambda h, k: (eta * h).trace() * (eta * k).trace())
span_ok = all(sp.Matrix.hstack(G1c.reshape(100, 1), G2c.reshape(100, 1), F.reshape(100, 1)).rank() == 2 for F in Fcov)
report('a4', span_ok, 'covariant invariant forms = span{tr(g^-1 h g^-1 k), tr(g^-1 h) tr(g^-1 k)}')
span_ok2 = all(sp.Matrix.hstack(G1c.reshape(100, 1), G2c.reshape(100, 1), F.reshape(100, 1)).rank() == 2 for F in Fcon)
report('a5', span_ok2, 'contravariant invariant forms = span{tr(g u g u\'), tr(g u) tr(g u\')} (eta = eta^-1)')

# (b) gauge planes derived from the transformation law
e = sp.symbols('e')
nulls = [sp.Matrix([1, 1, 0, 0]), sp.Matrix([5, 3, 4, 0]), sp.Matrix([3, 1, 2, 2]), sp.Matrix([9, 1, 4, 8]),
         sp.Matrix([7, 2, 3, 6])]
for k in nulls:
    assert (k.T * eta * k)[0] == 0


def plane(kind, k):
    vecs = []
    for i in range(4):
        xi = sp.zeros(4, 1)
        xi[i] = 1
        X = xi * k.T                       # X^mu_nu = xi^mu k_nu
        A = sp.eye(4) + e * X
        if kind == 'cov':
            g_new = A.inv().T * eta * A.inv()
        else:
            g_new = A * eta * A.T          # the inverse metric transforms contravariantly
        detfac = (A.det()) ** (-2 * s)      # |det g'|^s / |det g|^s = det(A)^(-2s) near A = 1 (both cases)
        sec = detfac * g_new
        h = sec.applyfunc(lambda z: sp.diff(z, e)).subs(e, 0)
        vecs.append(sp.simplify(h))
    return vecs


lam = sp.symbols('lam')
for kind, closed in (('cov', -sp.Rational(1, 4) - 1 / (4 * (1 + 4 * s) ** 2)),
                     ('con', -sp.Rational(1, 4) - 1 / (4 * (1 - 4 * s) ** 2))):
    eqs = []
    for k in nulls:
        hs = plane(kind, k)
        for a, b in itertools.combinations_with_replacement(range(4), 2):
            ha, hb = hs[a], hs[b]
            val = (eta * ha * eta * hb).trace() + lam * (eta * ha).trace() * (eta * hb).trace()
            eqs.append(sp.expand(val))
    eqs = [q for q in eqs if q != 0]
    sol = sp.solve(eqs, lam, dict=True)
    ok = len(sol) == 1 and sp.simplify(sol[0][lam] - closed) == 0
    report('c-' + kind, ok, f'(N3a) on the DeWitt family gives lambda(s) = {sp.simplify(sol[0][lam]) if sol else None}; '
                            f'closed form {closed}')
    # unimodular weight
    su = -sp.Rational(1, 4) if kind == 'cov' else sp.Rational(1, 4)
    mu, nu = sp.symbols('mu nu')
    eqs_u = []
    for k in nulls:
        hs = [h.subs(s, su) for h in plane(kind, k)]
        for a, b in itertools.combinations_with_replacement(range(4), 2):
            ha, hb = hs[a], hs[b]
            eqs_u.append(sp.expand(mu * (eta * ha * eta * hb).trace() + nu * (eta * ha).trace() * (eta * hb).trace()))
    sol_u = sp.solve([q for q in eqs_u if q != 0], [mu, nu], dict=True)
    report('d-' + kind, sol_u == [{mu: 0}], f'unimodular s = {su}: solution {sol_u} (only tr x tr: degenerate, rank 1)')
    # gauge planes are traceless at the unimodular weight
    trs = [sp.simplify((eta * h.subs(s, su)).trace()) for k in nulls for h in plane(kind, k)]
    report('d2-' + kind, all(t == 0 for t in trs), 'at the unimodular weight every gauge-plane vector is traceless')

# (e) signatures of the solution at rational s
for kind in ('cov', 'con'):
    for sv in (sp.Integer(0), sp.Rational(1, 10), sp.Rational(-1, 10), sp.Rational(1, 2), sp.Rational(-3, 10),
               sp.Rational(3, 1), sp.Rational(-7, 2)):
        lamv = (-sp.Rational(1, 4) - 1 / (4 * (1 + (4 if kind == 'cov' else -4) * sv) ** 2))
        Gm = G1c + lamv * G2c
        # the Gram matrix in a non-orthonormal basis: signature = inertia of the matrix (Sylvester)
        ev = np.linalg.eigvalsh(np.array(Gm.evalf(), dtype=float))
        sig = (int(np.sum(ev > 1e-9)), int(np.sum(ev < -1e-9)))
        report('e-' + kind, sig in ((6, 4), (4, 6)), f's = {sv}: lambda = {lamv}, signature {sig}')

print(f"\nSUMMARY: {len(FAILS)} FAIL" + (f" {FAILS}" if FAILS else ''))
