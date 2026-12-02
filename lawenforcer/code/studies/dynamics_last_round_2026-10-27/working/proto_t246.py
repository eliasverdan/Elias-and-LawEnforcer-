"""Prototype (27 Oct 2026, last-round scoping; NOT a frozen test): does the twisted compact subalgebra of the
rank-10 Kac-Moody algebra T_{2,4,6} (A9 gravity line + a 4-form node) act on the programme's chiral 16?

Why: the K(E10) kill test (../../e_series_2026-10/NOTE.md section 4) closed E10 by level parity: a level-l root has
sum m_a = 3l, so Ad(-1) = (-1)^level and every odd generator flips gamma_F. Among rank-10 trees with an A9 chain
(T_{2,k,10-k}: a k-form node), only even k escape that argument; k = 2 is finite (D10), k = 4 (= 6) is T_{2,4,6}.

Conventions are those of ke10_common.py (0-based): nodes 0..8 = A9 chain, node 9 = e_6+e_7+e_8+e_9 attached to node 5.
The Cartan metric G^{ab} = delta - c with (alpha_9, alpha_9) = 4 - 16c = 2, so c = 1/8 (E10 has 1/9).
"""
import itertools
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "e_series_2026-10"))
import ke10_common as kc  # noqa: E402

nrm, comm = kc.nrm, kc.comm

# ---- the algebra
roots = np.zeros((10, 10), int)
for i in range(9):
    roots[i, i], roots[i, i + 1] = 1, -1
roots[9, 6:10] = 1
Ginv = np.eye(10) - 1.0 / 8.0
Af = roots @ Ginv @ roots.T
A = np.rint(Af).astype(int)
assert np.allclose(Af, A)
print("T_{2,4,6} Cartan matrix: diag", set(np.diag(A)), " det =", round(float(np.linalg.det(A)), 6))
print("  node 9 neighbours:", [j for j in range(10) if A[9, j] == -1])
ev = np.linalg.eigvalsh(A.astype(float))
print("  Cartan eigenvalue signs (neg, zero, pos):", int(np.sum(ev < -1e-9)), int(np.sum(abs(ev) < 1e-9)),
      int(np.sum(ev > 1e-9)))
# hyperbolicity: every connected proper subdiagram finite or affine
def kind(sub):
    if len(sub) == 0:
        return "empty"
    e = np.linalg.eigvalsh(A[np.ix_(sub, sub)].astype(float))
    return "finite" if e.min() > 1e-9 else ("affine" if e.min() > -1e-9 else "indefinite")
bad = [k for k in range(10) if kind([j for j in range(10) if j != k]) == "indefinite"]
print("  removing one node leaves an indefinite diagram for nodes:", bad, "-> hyperbolic:", not bad)

# ---- the programme's Clifford module and the chiral 16
P = kc.programme_gammas()
Gam, gF = P["Gam"], P["gF"]
I32 = np.eye(32)
Q16 = np.linalg.svd((I32 + gF) / 2)[0][:, :16]
Q16b = np.linalg.svd((I32 - gF) / 2)[0][:, :16]
assert nrm(Q16.conj().T @ gF @ Q16 - np.eye(16)) < 1e-12


def gens(neg, scale):
    pi, eps = kc.placement(neg)
    s = kc.sign_character(eps, roots)
    Gp = [Gam[p] for p in pi]
    X = [0.5 * eps[i + 1] * (Gp[i] @ Gp[i + 1]) for i in range(9)]
    X.append(scale * (Gp[6] @ Gp[7] @ Gp[8] @ Gp[9]))
    return X, s, eps


# Find the level-one normalisation: the relation [x_9,[x_9,x_5]] = -s_9 x_5 is quadratic in x_9.
print("\nBerman residuals on the 32, by level-one scale (first placement, V- = directions 6..9):")
for scale in (0.5, 0.5j, -0.5, -0.5j):
    X, s, eps = gens([6, 7, 8, 9], scale)
    adj, non = kc.berman_residuals(X, A, s)
    print(f"  scale {scale}: adjacent {adj:.1e}, non-adjacent {non:.1e}")

# All 210 placements of the four V- directions: relations, chirality, restriction to the 16.
rows = []
for neg in itertools.combinations(range(10), 4):
    best = None
    for scale in (0.5, 0.5j):
        X, s, eps = gens(list(neg), scale)
        adj, non = kc.berman_residuals(X, A, s)
        if best is None or max(adj, non) < best[0]:
            best = (max(adj, non), scale, X, s, eps)
    res, scale, X, s, eps = best
    chir = max(nrm(comm(gF, x)) for x in X)
    rows.append((neg, res, scale, chir))
ok = [r for r in rows if r[1] < 1e-10]
print(f"\nplacements with all relations satisfied (some scale): {len(ok)} / {len(rows)}")
print(f"  max |[gamma_F, x_i]| over those placements: {max(r[3] for r in ok):.1e}" if ok else "  none")
print("  scales used:", sorted(set(str(r[2]) for r in ok)))

if ok:
    neg, _, scale, _ = ok[0]
    X, s, eps = gens(list(neg), scale)
    X16 = [Q16.conj().T @ x @ Q16 for x in X]
    X16b = [Q16b.conj().T @ x @ Q16b for x in X]
    adj, non = kc.berman_residuals(X16, A, s)
    print(f"\nOn the 16 (placement V- = {neg}): relation residuals adjacent {adj:.1e}, non-adjacent {non:.1e}")
    dim16 = kc.lie_closure_dim(X16, 600, real=True)[0]
    dim16_0 = kc.lie_closure_dim(X16[:9], 600, real=True)[0]
    print(f"  real Lie algebra generated on the 16: dim {dim16} (level zero alone: {dim16_0}; su(16) = 255, so(6,4) = 45)")
    C, gap = kc.commutant_dense(X16)
    print(f"  commutant dimension on the 16: {len(C)} (gap {gap})")
    # Invariant Hermitian forms H: x^dag H + H x = 0 for all generators (x anti-Hermitian w.r.t. H).
    n = 16
    rowsM = []
    for x in X16:
        M = np.zeros((n * n, n * n), complex)
        for k in range(n * n):
            E = np.zeros(n * n, complex); E[k] = 1
            H = E.reshape(n, n)
            M[:, k] = (x.conj().T @ H + H @ x).ravel()
        rowsM.append(M)
    Ns, sv = kc.null_space(np.vstack(rowsM))
    print(f"  invariant sesquilinear forms on the 16: {Ns.shape[1]}")
    for j in range(Ns.shape[1]):
        H = Ns[:, j].reshape(n, n)
        H = H / H[np.unravel_index(np.argmax(abs(H)), H.shape)]
        Hh = (H + H.conj().T) / 2
        if nrm(Hh) < 1e-9:
            Hh = (1j * H - 1j * H.conj().T) / 2
        e = np.linalg.eigvalsh(Hh)
        print(f"    form {j}: Hermitian part signature (+{int(np.sum(e > 1e-9))}, -{int(np.sum(e < -1e-9))})")
        # which PS blocks are positive? chi_- splits 2_L / 2_R inside the 16
        chim16 = Q16.conj().T @ P["chi_m"] @ Q16
        for lab, sgn in (("(4,2,1) [chi_- = +1]", 1), ("(4b,1,2) [chi_- = -1]", -1)):
            Qb = np.linalg.svd((np.eye(16) + sgn * chim16) / 2)[0][:, :8]
            eb = np.linalg.eigvalsh(Qb.conj().T @ Hh @ Qb)
            print(f"      on {lab}: eigenvalue signs (+{int(np.sum(eb > 1e-9))}, -{int(np.sum(eb < -1e-9))})")
    adjb, nonb = kc.berman_residuals(X16b, A, s)
    print(f"\nOn the mirror 16b: residuals adjacent {adjb:.1e}, non-adjacent {nonb:.1e} (also a module)")
