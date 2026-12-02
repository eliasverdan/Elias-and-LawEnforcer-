"""nnc_reading2.py -- Theorem 2 under reading (ii), where forms and sections may use jets of g (30 Oct 2026; revised
after the third referee pass, T3-S2 and m1).

Reading (ii) at the base metric eta, with jets of g up to order r - 1 allowed. In normal coordinates every jet of eta
above the zeroth vanishes. So a natural form is an O(1,3)-invariant symmetric form on E (E restricted to GL(4) by the
linear jets), and a natural section is an SO+-fixed vector. Conversely, normal coordinates make every such form and
vector natural.
B_1-invariance is not imposed, so a section need not be B_1-fixed. A gauge wave xi = eps f(k.x) moves s by
sum_j c_j f^(j) psi_j(eps (x) k^j), with psi_j(b) = rho_*(b) s on g_j = T (x) Sym^j T*. The note uses three gauge planes:
  lumped:          P_k = sum_j psi_j(R^4 (x) k^j)   (the f^(j) at a point are independent);
  principal:       the top-order symbol only;
  plane wave:      xi = eps e^{ik.x} at fixed k, one complex line.

R0 checks the representation facts behind Lemma A' on T (x) (T*)^j, j = 1..4, with k null, from the Casimirs of so(1,3).
The calibrated nodes are tested against the Casimirs' minimal polynomials, and a wrong node must fail.
  j = 1: the (0,0) part of eps k^T is (k.eps)/4 times the identity.
  j = 2: the (1/2,1/2) part of eps (x) k (x) k spans one direction as eps varies, and vanishes when k.eps = 0.
  j >= 3: eps (x) k^j has no part of type (0,0), (1/2,1/2), (1,0) or (0,1), the only types a rank-10 bundle other than
  Sym^2 contains. A timelike-k control shows these types do occur when k is not null.
R1 runs twelve second-order rank-10 modules plus controls under reading (ii); their links run through tau: b1 -> T*.
  - lumped dim P_k <= 2, with 2 attained; principal dim P_k <= 1;
  - (N3a) imposes at most one condition;
  - Lemma B's count, deterministic: dim P_k in {1, 2}, or a Lorentz-nontrivial module with P_k = 0. No form of an (N2)
    signature can pass. The sampled column only reports what 60 random members of L happen to hit.
R2 builds the forms that pass (N3a), (N3b+) and (N0) on three rivals. It tests the three section conventions:
  - at the chosen section;
  - one form on further generic sections;
  - at a nonzero natural section in the kernel of the second-order link.
Run from this folder: python nnc_reading2.py > nnc_reading2_output.txt
"""
import itertools
import numpy as np
from nnc_common import (ALT, ETA, VTYPES, unit, so13_basis, REFLECTIONS, invariant_forms, invariant_vectors,
                        null_covectors, nullspace, _matrix_rep)

FAILS = []
RNG = np.random.default_rng(30)
KS = null_covectors(8, seed=5)
S_SIGS = {(6, 4), (4, 6), (10, 0), (0, 10)}


def check(tag, ok, msg):
    print(('PASS ' if ok else 'FAIL ') + tag + '  ' + msg)
    if not ok:
        FAILS.append(tag)


# ---------------------------------------------------------------------------------------------------------------
# R0. Lorentz types of eps (x) k^j in T (x) (T*)^j
# ---------------------------------------------------------------------------------------------------------------
def gen(i, j):
    return ETA @ (unit(i, j) - unit(j, i))


J = [gen(2, 3), gen(3, 1), gen(1, 2)]
K = [gen(0, 1), gen(0, 2), gen(0, 3)]


def tensor_action(X, j):
    """X on T (x) (T*)^j: X on the upper slot, -X^T on each lower slot (a Kronecker sum)."""
    mats = [X] + [-X.T] * j
    n = 4 ** (j + 1)
    out = np.zeros((n, n))
    for slot, M in enumerate(mats):
        left = np.eye(4 ** slot)
        right = np.eye(4 ** (j - slot))
        out += np.kron(np.kron(left, M), right)
    return out


def sl2_pair():
    """A_i, B_i = (J_i +- i K_i)/2 on R^4, chosen so that [A_i, B_k] = 0 (two commuting so(3)'s)."""
    for sgn in (1, -1):
        A = [(J[i] + sgn * 1j * K[i]) / 2 for i in range(3)]
        B = [(J[i] - sgn * 1j * K[i]) / 2 for i in range(3)]
        if all(np.allclose(a @ b - b @ a, 0) for a in A for b in B):
            return sgn
    raise RuntimeError('no commuting split found')


SGN = sl2_pair()


def _casimir_scale():
    """On R^4 = (1/2,1/2) both Casimirs are scalars; their value fixes c0 in C = c0 p(p+1)."""
    A = [(J[i] + SGN * 1j * K[i]) / 2 for i in range(3)]
    CA0 = sum(a @ a for a in A)
    c = CA0[0, 0]
    assert np.allclose(CA0, c * np.eye(4)), 'Casimir not scalar on R^4'
    return c / 0.75


C0 = _casimir_scale()


def casimirs(j):
    Jt = [tensor_action(x, j) for x in J]
    Kt = [tensor_action(x, j) for x in K]
    A = [(Jt[i] + SGN * 1j * Kt[i]) / 2 for i in range(3)]
    B = [(Jt[i] - SGN * 1j * Kt[i]) / 2 for i in range(3)]
    return sum(a @ a for a in A), sum(b @ b for b in B)


def spins(j):
    top = (j + 1) / 2
    return [top - m for m in range(int(top) + 1) if top - m >= 0]


def project(C, val, others, v):
    """Lagrange projector of the diagonalisable C onto eigenvalue val, applied to v (matrix-vector products only)."""
    out = v.astype(complex)
    for o in others:
        out = (C @ out - o * out) / (val - o)
    return out


def type_parts(v, j, CA, CB):
    ps = spins(j)
    cv = {p: C0 * p * (p + 1) for p in ps}
    parts = {}
    for p in ps:
        vp = project(CA, cv[p], [cv[x] for x in ps if x != p], v)
        for q in ps:
            parts[(p, q)] = project(CB, cv[q], [cv[x] for x in ps if x != q], vp)
    return parts


def eps_k_power(eps, k, j):
    v = eps
    for _ in range(j):
        v = np.kron(v, k)
    return v


ALLOWED = {(0.0, 0.0), (0.5, 0.5), (1.0, 0.0), (0.0, 1.0)}

print('== R0. Lorentz types of eps (x) k^j (k null), on T (x) (T*)^j')
k0 = KS[0]
ks_timelike = np.array([1.0, 0.3, -0.2, 0.1])
def minpoly_residual(C, nodes, v):
    out = v.astype(complex)
    for c in nodes:
        out = C @ out - c * out
    return np.linalg.norm(out) / np.linalg.norm(v)


for jj in (1, 2, 3, 4):
    CA, CB = casimirs(jj)
    nodes = [C0 * p * (p + 1) for p in spins(jj)]
    wrong = nodes[:-1] + [nodes[-1] + 0.37]
    v0 = RNG.normal(size=4 ** (jj + 1))
    res = max(minpoly_residual(CA, nodes, v0), minpoly_residual(CB, nodes, v0))
    res_wrong = minpoly_residual(CA, wrong, v0)
    check(f'R0.min{jj}', res < 1e-9 * res_wrong and res_wrong > 1e-6,
          f'j = {jj}: prod_p (C - c_p) v = 0 for both Casimirs (residual {res:.1e}); a wrong node fails '
          f'({res_wrong:.1e}), so the projectors are exact and complete')
    vecs_hh = []
    worst_allowed = 0.0
    worst_allowed_timelike = 0.0
    for trial in range(4):
        eps = RNG.normal(size=4)
        v = eps_k_power(eps, k0, jj)
        parts = type_parts(v, jj, CA, CB)
        nrm = np.linalg.norm(v)
        for t, pv in parts.items():
            if t in ALLOWED and not (jj == 1 and t == (0.0, 0.0)) and not (jj == 2 and t == (0.5, 0.5)):
                worst_allowed = max(worst_allowed, np.linalg.norm(pv) / nrm)
        if jj == 2:
            vecs_hh.append(parts[(0.5, 0.5)])
        if jj == 1:
            ident = (k0 @ eps) / 4 * np.eye(4).ravel()
            check('R0.1', np.allclose(parts[(0.0, 0.0)], ident, atol=1e-9 * nrm),
                  f'trial {trial}: (0,0) part of eps k^T = (k.eps)/4 * identity')
        vt = eps_k_power(eps, ks_timelike, jj)
        pt = type_parts(vt, jj, CA, CB)
        worst_allowed_timelike = max(worst_allowed_timelike,
                                     max(np.linalg.norm(pt[t]) / np.linalg.norm(vt) for t in pt if t in ALLOWED))
    if jj == 2:
        M = np.array(vecs_hh).T
        r = np.linalg.matrix_rank(M, tol=1e-8 * np.max(np.abs(M)))
        e_perp = nullspace(np.array([k0]))[:, 0]               # k is a covector, so k.eps = k_a eps^a = 0 here
        vp = type_parts(eps_k_power(e_perp, k0, 2), 2, CA, CB)[(0.5, 0.5)]
        check('R0.2', r == 1 and np.linalg.norm(vp) < 1e-9,
              f'j = 2: the (1/2,1/2) parts of eps (x) k (x) k span rank {r} (expected 1) and vanish at k.eps = 0 '
              f'(norm {np.linalg.norm(vp):.1e})')
    if jj >= 3:
        check(f'R0.{jj}a', worst_allowed < 1e-9,
              f'j = {jj}: largest relative part of type (0,0), (1/2,1/2), (1,0) or (0,1): {worst_allowed:.1e}')
        check(f'R0.{jj}b', worst_allowed_timelike > 1e-3,
              f'j = {jj} control: for a timelike k those types do occur (largest relative part '
              f'{worst_allowed_timelike:.2f}), so the null condition is what removes them')


# ---------------------------------------------------------------------------------------------------------------
# R1. Reading (ii) on explicit second-order modules
# ---------------------------------------------------------------------------------------------------------------
def l2_lie(X):
    return _matrix_rep(ALT, lambda w: X @ w + w @ X.T)


def l2_grp(A):
    return _matrix_rep(ALT, lambda w: A @ w @ A.T)


def l2s_lie(X):
    return _matrix_rep(ALT, lambda w: -X.T @ w - w @ X)


def l2s_grp(A):
    Ai = np.linalg.inv(A)
    return _matrix_rep(ALT, lambda w: Ai.T @ w @ Ai)


def vec_of_alt(M):
    return np.array([np.sum(b * M) for b in ALT])


def alt_of_vec(v):
    return sum(c * b for c, b in zip(v, ALT))


def tw(e):
    return lambda A: np.sign(np.linalg.det(A)) ** e


def dens(wt, e=0):
    return (1, lambda X: np.array([[wt * np.trace(X)]]), lambda A: np.ones((1, 1)) * tw(e)(A))


def vec(wt, e=0):
    return (4, lambda X: X + wt * np.trace(X) * np.eye(4), lambda A: A * tw(e)(A))


def covec(wt, e=0):
    return (4, lambda X: -X.T + wt * np.trace(X) * np.eye(4), lambda A: np.linalg.inv(A).T * tw(e)(A))


def alt(wt):
    return (6, lambda X: l2_lie(X) + wt * np.trace(X) * np.eye(6), l2_grp)


def alts(wt):
    return (6, lambda X: l2s_lie(X) + wt * np.trace(X) * np.eye(6), l2s_grp)


def sym2s(wt):
    d, rl, rg = VTYPES['S2s']
    return (d, lambda X: rl(X) + wt * np.trace(X) * np.eye(10), rg)


class Jet2Module:
    """blocks: (dim, lie(X), grp(A)); links: (src, dst, f), f(tau, x_src) -> x_dst, the b1-action through tau in T*."""

    def __init__(self, name, blocks, links=(), control=None):
        self.name, self.blocks, self.links, self.control = name, blocks, list(links), control
        self.off = np.cumsum([0] + [b[0] for b in blocks])
        self.dim = int(self.off[-1])

    def _diag(self, mats):
        out = np.zeros((self.dim, self.dim))
        for i, m in enumerate(mats):
            out[self.off[i]:self.off[i + 1], self.off[i]:self.off[i + 1]] = m
        return out

    def lie(self, X):
        return self._diag([b[1](X) for b in self.blocks])

    def grp(self, A):
        return self._diag([b[2](A) for b in self.blocks])

    def b1(self, tau):
        out = np.zeros((self.dim, self.dim))
        for src, dst, f in self.links:
            ds = self.blocks[src][0]
            for jx in range(ds):
                e = np.zeros(ds)
                e[jx] = 1.0
                out[self.off[dst]:self.off[dst + 1], self.off[src] + jx] = f(tau, e)
        return out


def module_ok(mod):
    """G^2-module relations: [rho(X), rho(tau)] = rho(-X^T tau), R rho(tau) R^-1 = rho(R^-T tau), the b1-action
    abelian."""
    ok = True
    for _ in range(3):
        X = RNG.normal(size=(4, 4))
        t, t2 = RNG.normal(size=4), RNG.normal(size=4)
        L, Bt, Bt2 = mod.lie(X), mod.b1(t), mod.b1(t2)
        ok &= np.allclose(L @ Bt - Bt @ L, mod.b1(-X.T @ t), atol=1e-9)
        ok &= np.allclose(Bt @ Bt2, Bt2 @ Bt, atol=1e-9)
    for R in REFLECTIONS:
        G = mod.grp(R)
        t = RNG.normal(size=4)
        ok &= np.allclose(G @ mod.b1(t) @ np.linalg.inv(G), mod.b1(np.linalg.inv(R).T @ t), atol=1e-9)
    return bool(ok)


def inertia(B, tol=1e-8):
    ev = np.linalg.eigvalsh(B)
    sc = max(np.max(np.abs(ev)), 1e-300)
    return int(np.sum(ev > tol * sc)), int(np.sum(ev < -tol * sc)), int(np.sum(np.abs(ev) <= tol * sc))


def positive_on_quotient(B, P, tol=1e-8):
    r = np.linalg.matrix_rank(P, tol=1e-9) if P.size else 0
    if r and np.max(np.abs(P.T @ B @ P)) > tol * max(np.max(np.abs(B)), 1.0):
        return False
    Pp = nullspace((B @ P).T) if r else np.eye(B.shape[0])
    ev = np.linalg.eigvalsh(Pp.T @ B @ Pp)
    sc = max(np.max(np.abs(ev)), 1e-300)
    return bool(np.all(ev > -tol * sc)) and int(np.sum(np.abs(ev) <= tol * sc)) == r


def orth(M, tol=1e-9):
    if M.size == 0:
        return M
    u, s, _ = np.linalg.svd(M, full_matrices=False)
    r = int(np.sum(s > tol * max(s[0], 1.0))) if len(s) else 0
    return u[:, :r]


SO13 = so13_basis()


def gauge_plane(mod, s, k):
    """Reading (ii), lumped: first-order symbol rho_1(eps k^T) s plus the second-order one rho_*(eps (x) k (x) k) s. The
    latter is b1(tau) s with tau = tr_1(eps (x) k (x) k) = (k.eps) k, so its span is that of b1(k) s."""
    cols = [mod.lie(np.outer(np.eye(4)[i], k)) @ s for i in range(4)] + [mod.b1(k) @ s]
    return orth(np.array(cols).T)


def principal_plane(mod, s, k):
    """The principal symbol alone: the second-order part where it is nonzero, else the first-order part."""
    v2 = mod.b1(k) @ s
    if np.linalg.norm(v2) > 1e-10 * max(np.linalg.norm(s), 1.0):
        return orth(v2[:, None])
    return orth(np.array([mod.lie(np.outer(np.eye(4)[i], k)) @ s for i in range(4)]).T)


def analyse(mod):
    lie = [mod.lie(X) for X in SO13]
    grp = [mod.grp(R) for R in REFLECTIONS]
    b1g = [mod.b1(t) for t in np.eye(4)]
    forms = invariant_forms(lie, grp, mod.dim)                    # reading (ii): no B_1 condition
    forms_i = invariant_forms(lie + b1g, grp, mod.dim)            # reading (i), for comparison
    secs = invariant_vectors(lie, [], mod.dim)                    # SO+-fixed
    secs_i = invariant_vectors(lie + b1g, [], mod.dim)            # SO+- and B_1-fixed
    s = sum(RNG.normal() * v for v in secs) if secs else None
    planes = [gauge_plane(mod, s, k) if s is not None else np.zeros((mod.dim, 0)) for k in KS]
    dimP = max(P.shape[1] for P in planes)
    if s is not None and forms:
        rows = []
        for P in planes:
            for a in range(P.shape[1]):
                for b in range(a, P.shape[1]):
                    rows.append([P[:, a] @ B @ P[:, b] for B in forms])
        ns = nullspace(np.array(rows)) if rows else np.eye(len(forms))
        L = [sum(c * B for c, B in zip(col, forms)) for col in ns.T]
    else:
        L = forms
    cands = [sum(RNG.normal() * B for B in L) for _ in range(60)] if L else []
    if len(L) == 1:
        cands = [L[0], -L[0]]
    if L:
        A = np.array([b.ravel() for b in L]).T
        E = np.eye(mod.dim).ravel()
        if np.linalg.norm(A @ np.linalg.lstsq(A, E, rcond=None)[0] - E) < 1e-9:
            cands.append(np.eye(mod.dim))
    passing = set()
    for B in cands:
        p, q, z = inertia(B)
        if z == 0 and all(positive_on_quotient(B, P) for P in planes):
            passing.add((p, q))
    new_section = bool(secs) and (len(secs) > len(secs_i))
    dimP_prin = max(principal_plane(mod, s, k).shape[1] for k in KS) if s is not None else 0
    lorentz_nontrivial = len(secs) < mod.dim
    # Lemma B, deterministically: a form passing (N3a) + (N3b+) has signature (dim - d, d) with d = dim P_k; for d = 0 it
    # is definite, which needs SO+ to act trivially.
    lemma_b_sigs = {(mod.dim - dimP, dimP)} if dimP > 0 else ({(mod.dim, 0)} if not lorentz_nontrivial else set())
    return dict(dimP=dimP, dimP_prin=dimP_prin, nforms=len(forms), nforms_i=len(forms_i), nsecs=len(secs),
                nsecs_i=len(secs_i), n3a=len(forms) - len(L), passing=passing, survivors=passing & S_SIGS,
                new_section=new_section, lorentz_nontrivial=lorentz_nontrivial, lemma_b_sigs=lemma_b_sigs)


w, w2 = 0.3, -0.4
J1 = lambda wt, c=None: ([dens(wt), covec(wt)], [(0, 1, (lambda t, x, cc=(wt if c is None else c): cc * x[0] * t))])
TL = lambda wt: ([vec(wt), dens(wt)], [(0, 1, lambda t, x: np.array([t @ x]))])


def compose(name, parts, control=None):
    blocks, links = [], []
    for p in parts:
        if isinstance(p, tuple) and len(p) == 2 and isinstance(p[0], list):
            off = len(blocks)
            blocks += p[0]
            links += [(a + off, b + off, f) for a, b, f in p[1]]
        else:
            blocks.append(p)
    return Jet2Module(name, blocks, links, control)


MODULES = [
    compose('J1(L_w) + J1(L_w2)', [J1(w), J1(w2)]),
    compose('J1(L_w) + 5 densities', [J1(w), dens(0.0), dens(0.2), dens(-0.5), dens(0.7), dens(1.1)]),
    compose('J1(L_w) + T L_v + L_u', [J1(w), vec(0.5), dens(-0.2)]),
    compose('J1(L_w) + T* L_v + L_u', [J1(w), covec(0.5), dens(-0.2)]),
    compose('H1 = J1(L_w) + (T L_w2 -> L_w2)', [J1(w), TL(w2)]),
    compose('(T L_w -> L_w) + (T L_w2 -> L_w2)', [TL(w), TL(w2)]),
    compose('(T L_w -> L_w) + T* L_v + L_u', [TL(w), covec(0.5), dens(-0.2)]),
    compose('(T L_w -> L_w) + 5 densities', [TL(w), dens(0.0), dens(0.2), dens(-0.5), dens(0.7), dens(1.1)]),
    compose('weight-0 extension (L_0 -> T* L_0, c = 1) + J1(L_w2)', [J1(0.0, c=1.0), J1(w2)]),
    compose('J1(L_w) twisted + J1(L_w2)', [([dens(w, 1), covec(w, 1)], [(0, 1, lambda t, x: w * x[0] * t)]), J1(w2)]),
    compose('H2: Lambda^2 T L_w -> T L_w', [([alt(w), vec(w)], [(0, 1, lambda t, x: t @ alt_of_vec(x))])]),
    compose('H3: T* L_w -> Lambda^2 T* L_w',
            [([covec(w), alts(w)], [(0, 1, lambda t, x: vec_of_alt(np.outer(t, x) - np.outer(x, t)))])]),
    compose('control: Sym^2 T* (s = 0)', [sym2s(0.0)], control={(6, 4)}),
    compose('control: 10 densities, weight 0', [dens(0.0)] * 10, control={(10, 0)}),
    compose('control: 10 densities, weights 0.1..1.0', [dens(0.1 * (i + 1)) for i in range(10)], control=set()),
]

print('\n== R1. Reading (ii) on explicit modules (forms O(1,3)-invariant, sections SO+-fixed), at one generic section')
print('  name | dim | G2 ok | forms (ii)/(i) | sections (ii)/(i) | dim P_k lumped/principal | (N3a) conditions | '
      'Lemma B signatures | (N3b+) passing, found by 60 samples')
rows = []
for mod in MODULES:
    ok = module_ok(mod)
    r = analyse(mod)
    rows.append((mod, ok, r))
    print(f"  {mod.name} | {mod.dim} | {ok} | {r['nforms']}/{r['nforms_i']} | {r['nsecs']}/{r['nsecs_i']} | "
          f"{r['dimP']}/{r['dimP_prin']} | {r['n3a']} | {sorted(r['lemma_b_sigs'])} | {sorted(r['passing'])}")

check('R1.dim', all(m.dim == 10 for m, _, _ in rows), 'every module has rank 10')
check('R1.G2', all(ok for _, ok, _ in rows), 'every module satisfies the G^2-module relations')
rivals = [(m, r) for m, _, r in rows if m.control is None]
check("R1.A'", all(r['dimP'] <= 2 for _, r in rivals), "Lemma A': lumped dim P_k <= 2 on every rival")
check('R1.sharp', any(r['dimP'] == 2 for _, r in rivals), 'for the lumped P_k the bound 2 is attained')
check('R1.prin', all(r['dimP_prin'] <= 1 for _, r in rivals), 'with the principal symbol, dim P_k <= 1 on every rival')
check('R1.new', any(r['new_section'] for _, r in rivals),
      'some rival has a reading (ii) section that is not B_1-fixed (the case reading (i) did not cover)')
check('R1.N3a', all(r['n3a'] <= 1 for _, r in rivals), '(N3a) imposes at most one condition on every rival')
check('R1.B', all(not (r['lemma_b_sigs'] & S_SIGS) for _, r in rivals),
      "Lemma B's count: on every rival a form passing (N3a) + (N3b+) would have signature (10 - d, d) with d = dim P_k "
      'in {1, 2}, or would be definite on a Lorentz-nontrivial module; none is an (N2) signature')
check('R1.ctrl', all((r['lemma_b_sigs'] & S_SIGS) == m.control and (r['survivors'] == m.control)
                     for m, _, r in rows if m.control is not None),
      'controls: Sym^2 gives (6,4) and 10 weight-0 densities the definite form (both found and counted); '
      '10 weighted densities give (9,1) by the count, no (N2) signature')
print('  (The sampled column reports what 60 random members of L hit; it is not used in any check except the')
print('   controls, where the candidates are exact. R2 constructs the passing forms that do exist.)')


# ---------------------------------------------------------------------------------------------------------------
# R2. What (N2) does under reading (ii): explicit forms that pass (N3a) and (N3b+) on a rival, with (N0) holding
# ---------------------------------------------------------------------------------------------------------------
def in_span(B, basis, tol=1e-8):
    A = np.array([b.ravel() for b in basis]).T
    c = np.linalg.lstsq(A, B.ravel(), rcond=None)[0]
    return np.linalg.norm(A @ c - B.ravel()) <= tol * max(np.linalg.norm(B), 1.0)


def n3a_space(mod, s):
    lie = [mod.lie(X) for X in SO13]
    grp = [mod.grp(R) for R in REFLECTIONS]
    forms = invariant_forms(lie, grp, mod.dim)
    planes = [gauge_plane(mod, s, k) for k in KS]
    rows = [[P[:, a] @ B @ P[:, b] for B in forms] for P in planes for a in range(P.shape[1])
            for b in range(a, P.shape[1])]
    ns = nullspace(np.array(rows))
    return [sum(c * B for c, B in zip(col, forms)) for col in ns.T], planes


def constructed(mod, dens_idx, vec_idx, s):
    """B = S on the densities (a hyperbolic pair on the first-order gauge direction, the identity elsewhere) plus
    eta^-1 on the single T* block, on which the second-order gauge direction (0, k) is null."""
    n = mod.dim
    m = (mod.lie(np.eye(4)) @ s)[dens_idx]                  # rho_1(1) s, the first-order gauge direction
    nd = len(dens_idx)
    S = np.eye(nd)
    if np.linalg.norm(m) > 1e-12:
        mh = m / np.linalg.norm(m)
        f = nullspace(np.array([mh]))[:, 0]
        S = S - np.outer(mh, mh) - np.outer(f, f) + np.outer(mh, f) + np.outer(f, mh)
    B = np.zeros((n, n))
    B[np.ix_(dens_idx, dens_idx)] = S
    B[np.ix_(vec_idx, vec_idx)] = np.linalg.inv(ETA)
    return B


def passes_at(mod, B, s):
    """B passes (N3a) and (N3b+) at the section s, with the lumped P_k, at every test covector."""
    for k in KS:
        P = gauge_plane(mod, s, k)
        if not positive_on_quotient(B, P):
            return False
    return True


# (module, density indices, the T* block, expected signature, generic convention expected to hold)
R2_MODULES = [
    (compose('J1(L_w) + 5 densities of distinct weights', [J1(w), dens(0.0), dens(0.2), dens(-0.5), dens(0.7),
                                                           dens(1.1)]),
     [0, 5, 6, 7, 8, 9], [1, 2, 3, 4], (8, 2), False),
    (compose('J1(L_w) + 5 weight-0 densities', [J1(w)] + [dens(0.0)] * 5),
     [0, 5, 6, 7, 8, 9], [1, 2, 3, 4], (8, 2), True),
    (compose('(L_0 -> T* L_0, c = 1) + 5 weight-0 densities', [J1(0.0, c=1.0)] + [dens(0.0)] * 5),
     [0, 5, 6, 7, 8, 9], [1, 2, 3, 4], (9, 1), True),
]
print('\n== R2. Rivals that pass (N3a) and (N3b+) with (N0), and the section convention (T3-M1)')
for mod, di, vi, expect, generic_expected in R2_MODULES:
    lie = [mod.lie(X) for X in SO13]
    secs = invariant_vectors(lie, [], mod.dim)
    s = sum(RNG.normal() * v for v in secs)
    L, planes = n3a_space(mod, s)
    B = constructed(mod, di, vi, s)
    p, q, z = inertia(B)
    dimP = max(P.shape[1] for P in planes)
    ok = (module_ok(mod) and in_span(B, L) and z == 0 and all(positive_on_quotient(B, P) for P in planes)
          and (p, q) == expect and (p, q) == (mod.dim - dimP, dimP) and (p, q) not in S_SIGS
          and any(np.linalg.norm(Lm) > 0 for Lm in lie))
    check('R2.chosen', ok, f'{mod.name}: at the chosen section B is admissible ((N3a)), nondegenerate and positive on '
                           f'every P_k^perp/P_k ((N3b+)), and Lorentz acts ((N0)); signature {(p, q)} = '
                           f'(10 - dim P_k, dim P_k) with dim P_k = {dimP} (Lemma B), which (N2) excludes')
    others = [sum(RNG.normal() * v for v in secs) for _ in range(10)]
    n_ok = sum(passes_at(mod, B, s2) for s2 in others)
    check('R2.generic', (n_ok == 10) == generic_expected,
          f'{mod.name}: the same B passes at {n_ok}/10 further generic sections '
          f"({'one form for an open dense set: survives' if generic_expected else 'fitted to one section only'})")
    # every nonzero natural section: the second-order link a: F -> R (here s -> s_0) has a kernel; at s0 = 0 the
    # plane is spanned by rho_1(1) s alone, and no nondegenerate B with a T* block passes there.
    s_ker = np.zeros(mod.dim)
    s_ker[di[1]] = 1.0                                       # a weight-0 or weighted density, with s_0 = 0
    fails_every = not passes_at(mod, B, s_ker)
    check('R2.every', fails_every, f'{mod.name}: at the nonzero natural section e_{di[1]} (in the kernel of the '
                                   'second-order link) B fails (N3a) + (N3b+)')
print("  (R2.every shows these forms failing. The every-section result for all rivals is the argument in NOTE Sec. 9,")
print("   from the third referee pass, checked on the twelve R1 rivals in referee_checks/r7c_note_checks.py.)")
print(f"\nSUMMARY: {len(FAILS)} FAIL" + (f" ({FAILS})" if FAILS else ''))
