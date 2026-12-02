"""nnc_higher_order.py -- the no-new-constants check on second-order natural bundles of rank 10 (29 Oct 2026).

Three G^2_4-modules on which B_1 acts, each a GL(4)-module E with a link rho2: b1 (x) E -> E. Every link used factors
through the trace tr1: b1 = T (x) Sym^2 T* -> T*, so b1 acts through four generators tau in T*. Reading (i): the form
depends on the metric pointwise, so at eta it must be invariant under O(1,3) and under B_1; the metric section must be
B_1-fixed. The script also checks Lemma 2's mechanism: forms pulled back from the top quotient E / b1E are admissible.
Run from this folder: python nnc_higher_order.py > nnc_higher_order_output.txt
"""
import numpy as np
from nnc_common import (ALT, so13_basis, REFLECTIONS, invariant_forms, invariant_vectors, null_covectors,
                        n3a_restrict, signatures, nullspace, _matrix_rep)

SO13 = so13_basis()
KS = null_covectors(8)
FAILS = []


def check(tag, ok, msg):
    print(('PASS ' if ok else 'FAIL ') + tag + '  ' + msg)
    if not ok:
        FAILS.append(tag)


def l2s_lie(X):   # Lambda^2 T*, omega_ab: omega -> -X^T omega - omega X
    return _matrix_rep(ALT, lambda w: -X.T @ w - w @ X)


def l2s_grp(A):
    Ai = np.linalg.inv(A)
    return _matrix_rep(ALT, lambda w: Ai.T @ w @ Ai)


def l2_lie(X):
    return _matrix_rep(ALT, lambda w: X @ w + w @ X.T)


def l2_grp(A):
    return _matrix_rep(ALT, lambda w: A @ w @ A.T)


def vec_of_alt(M):
    return np.array([np.sum(b * M) for b in ALT])


def alt_of_vec(v):
    return sum(c * b for c, b in zip(v, ALT))


class Jet2Module:
    """blocks: list of (dim, lie(X), grp(A)); links: list of (src, dst, f) with f(tau, x_src) -> x_dst."""

    def __init__(self, name, blocks, links):
        self.name, self.blocks, self.links = name, blocks, links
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
            for j in range(ds):
                e = np.zeros(ds)
                e[j] = 1.0
                out[self.off[dst]:self.off[dst + 1], self.off[src] + j] = f(tau, e)
        return out


def analyse(mod):
    lie = [mod.lie(X) for X in SO13]
    grp = [mod.grp(R) for R in REFLECTIONS]
    b1 = [mod.b1(t) for t in np.eye(4)]
    forms = invariant_forms(lie + b1, grp, mod.dim)
    secs = invariant_vectors(lie + b1, [], mod.dim)
    if secs:
        s = sum(np.random.default_rng(7).normal() * v for v in secs)
        L = n3a_restrict(forms, mod.lie, s, KS)
    else:
        L = forms
    nondeg = {g for g in signatures(L) if g[2] == 0} if L else set()
    verdict = 'DEGENERATE' if not nondeg else ('RIGID' if len(L) == 1 else 'FREE')
    image = np.hstack(b1)
    I = nullspace(image.T)          # basis of the complement of the image, i.e. of (b1 E)^perp in E*
    print(f"  {verdict:10s} dim={mod.dim} forms={len(forms)} B1-fixed sections={len(secs)} dim L={len(L)} "
          f"nondeg={sorted(nondeg)}  dim b1E={mod.dim - I.shape[1]}  {mod.name}")
    return dict(verdict=verdict, L=L, nondeg=nondeg, coimage=I, lie=lie, grp=grp, b1=b1, secs=secs)


def in_span(B, basis, tol=1e-8):
    A = np.array([b.ravel() for b in basis]).T
    c = np.linalg.lstsq(A, B.ravel(), rcond=None)[0]
    return np.linalg.norm(A @ c - B.ravel()) <= tol * max(np.linalg.norm(B), 1.0)


w, w2 = 0.3, -0.4
dens = lambda wt: (1, lambda X: np.array([[wt * np.trace(X)]]), lambda A: np.ones((1, 1)))
vec = lambda wt: (4, lambda X: X + wt * np.trace(X) * np.eye(4), lambda A: A)
covec = lambda wt: (4, lambda X: -X.T + wt * np.trace(X) * np.eye(4), lambda A: np.linalg.inv(A).T)
alt = lambda wt: (6, lambda X: l2_lie(X) + wt * np.trace(X) * np.eye(6), l2_grp)
alts = lambda wt: (6, lambda X: l2s_lie(X) + wt * np.trace(X) * np.eye(6), l2s_grp)

H1 = Jet2Module('H1: J^1(L_w) + (T L_w2 -> L_w2): rho -> w rho tau, v -> tau(v)',
                [dens(w), covec(w), vec(w2), dens(w2)],
                [(0, 1, lambda t, x: w * x[0] * t), (2, 3, lambda t, x: np.array([t @ x]))])
H2 = Jet2Module('H2: Lambda^2 T L_w -> T L_w: omega -> tau_b omega^bc',
                [alt(w), vec(w)], [(0, 1, lambda t, x: t @ alt_of_vec(x))])
H3 = Jet2Module('H3: T* L_w -> Lambda^2 T* L_w: alpha -> tau ^ alpha',
                [covec(w), alts(w)], [(0, 1, lambda t, x: vec_of_alt(np.outer(t, x) - np.outer(x, t)))])

print('== Second-order modules (reading (i): forms pointwise in g, so B_1-invariant)')
res = {m.name[:2]: analyse(m) for m in (H1, H2, H3)}

r = res['H1']
check('H1', r['verdict'] == 'FREE' and r['nondeg'] == {(5, 5, 0)},
      f"nondegenerate forms exist, all of signature (5,5) (the B_1-fixed bottom b1E is isotropic, dim 5); dim L = {len(r['L'])}")
check('H2', res['H2']['verdict'] == 'DEGENERATE', 'no nondegenerate admissible form (b1E = T must pair with Lambda^2 T)')
check('H3', res['H3']['verdict'] == 'DEGENERATE', 'no nondegenerate admissible form (b1E = Lambda^2 T* must pair with T*)')

# Lemma 2's mechanism on H1: invariant forms on the top quotient Q = E / b1E, pulled back, are admissible.
coim = r['coimage']                                   # columns span the annihilator of b1E
Qforms = invariant_forms([coim.T @ Lm @ np.linalg.pinv(coim.T) for Lm in r['lie']],
                         [coim.T @ G @ np.linalg.pinv(coim.T) for G in r['grp']], coim.shape[1])
pulled = [coim @ C @ coim.T for C in Qforms]
ok = bool(pulled) and all(in_span(C, r['L']) for C in pulled)
B = r['L'][0] if r['nondeg'] else None
fam_ok = False
if B is not None and pulled:
    for t in (0.1, 0.5, 2.0):
        cand = sum(np.random.default_rng(3).normal() * Lm for Lm in r['L'])
        ev = np.linalg.eigvalsh(cand + t * pulled[0])
        fam_ok = fam_ok or bool(np.all(np.abs(ev) > 1e-9))
check('L2', ok and fam_ok, f"H1: {len(pulled)} forms pulled back from the top quotient are admissible, "
                           "and adding them keeps a nondegenerate form nondegenerate: a free constant")
print(f"\nSUMMARY: {len(FAILS)} FAIL" + (f" ({FAILS})" if FAILS else ''))
