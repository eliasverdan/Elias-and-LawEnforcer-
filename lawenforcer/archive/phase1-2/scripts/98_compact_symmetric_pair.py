"""
WP-3 verification, script 98:  so(6,4) = k (+) m is a SYMMETRIC PAIR with
k = so(6) (+) so(4) and m = (6,4), underwriting the nonlinear-realisation
resolution of the A^m = 0 BRST objection.

The audit's COMPACT objection: setting A^m = 0 is not invariant under the full
SO(6,4) gauge/BRST transformations (a noncompact gauge parameter c^m gives
delta A^m = D c^m != 0).  Resolution (rem:cremmer-julia): in the
nonlinear-realisation reading one gauges only the COMPACT K = SO(6)xSO(4), keeps
SO(6,4) as a GLOBAL structure group, and the 24 m-directions are GOLDSTONE coset
fields of SO(6,4)/K -- not gauge fields.  Then there is no SO(6,4) gauge symmetry
for A^m = 0 to violate, and the BRST complex is built on K alone.  This reading
is consistent iff (so(6,4), k) is a symmetric pair:
    [k,k] subset k,   [k,m] subset m,   [m,m] subset k,
with m a genuine K-module (the (6,4)).  This script verifies all of that, plus
the Killing-form sign structure (k negative-definite, m positive-definite) that
drives the unitarity argument.
"""

import numpy as np

PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

# so(6,4): metric eta = diag(+1 x6, -1 x4).  Generators J_{ab} (a<b) that are
# antisymmetric w.r.t. eta:  J = eta_a E_{ab} - eta_b E_{ba}  (so that J^T eta + eta J = 0).
n, p = 10, 6
eta = np.diag([1.0] * p + [-1.0] * (n - p))
def J(a, b):
    M = np.zeros((n, n))
    M[a, b] = eta[a, a]
    M[b, a] = -eta[b, b]
    return M

gens, labels = [], []
for a in range(n):
    for b in range(a + 1, n):
        gens.append(J(a, b)); labels.append((a, b))
check("so(6,4) has dim 45", len(gens) == 45)
# verify the generators really preserve eta:  X^T eta + eta X = 0
check("all generators are so(6,4) (X^T eta + eta X = 0)",
      all(np.allclose(X.T @ eta + eta @ X, 0) for X in gens))

# k = so(6) (indices 0..5) (+) so(4) (indices 6..9);  m = mixed (a<6<=b).
def in_k(lbl):
    a, b = lbl
    return (a < p and b < p) or (a >= p and b >= p)
k_idx = [i for i, l in enumerate(labels) if in_k(l)]
m_idx = [i for i, l in enumerate(labels) if not in_k(l)]
check("dim k = 21 = dim so(6) + dim so(4) = 15 + 6", len(k_idx) == 21)
check("dim m = 24 = 6 x 4 (the (6,4) bifundamental)", len(m_idx) == 24 and 24 == 6 * 4)

# Express any matrix as a combination of the generators (they are a basis of so(6,4));
# build the coordinate map via least squares on the 45-dim space.
B = np.column_stack([X.flatten() for X in gens])         # 100 x 45
Bpinv = np.linalg.pinv(B)
def coords(M):
    return Bpinv @ M.flatten()
def comm(X, Y):
    return X @ Y - Y @ X

def bracket_lands_in(idx_set_src1, idx_set_src2, idx_target):
    target_mask = np.zeros(45, dtype=bool); target_mask[idx_target] = True
    for i in idx_set_src1:
        for j in idx_set_src2:
            c = coords(comm(gens[i], gens[j]))
            if np.any(np.abs(c[~target_mask]) > 1e-9):
                return False
    return True

check("[k,k] subset k  (k is a subalgebra)", bracket_lands_in(k_idx, k_idx, k_idx))
check("[k,m] subset m  (m is a K-module: the (6,4))", bracket_lands_in(k_idx, m_idx, m_idx))
check("[m,m] subset k  (symmetric-pair condition)", bracket_lands_in(m_idx, m_idx, k_idx))
check("=> (so(6,4), k) is a SYMMETRIC PAIR; SO(6,4)/K is a symmetric space",
      bracket_lands_in(k_idx, k_idx, k_idx) and bracket_lands_in(k_idx, m_idx, m_idx)
      and bracket_lands_in(m_idx, m_idx, k_idx))

# Killing form B(X,Y) = (n-2) tr(XY) for so(n) families; sign structure on k vs m.
def killing(i, j):
    return float(np.trace(gens[i] @ gens[j])) * (n - 2)
k_diag = np.array([killing(i, i) for i in k_idx])
m_diag = np.array([killing(i, i) for i in m_idx])
check("Killing form negative-definite on k (compact generators)", np.all(k_diag < 0),
      f"max diag(k) = {k_diag.max():.1f}")
check("Killing form positive-definite on m (noncompact: wrong-sign YM kinetic)",
      np.all(m_diag > 0), f"min diag(m) = {m_diag.min():.1f}")

print()
print("=" * 76)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 76)
print("""
CONCLUSION (WP-3, BRST objection resolved by the nonlinear-realisation reading):
  (so(6,4), so(6)+so(4)) is a symmetric pair: [k,k]<k, [k,m]<m, [m,m]<k, with m the
  24-dim (6,4) bifundamental and the Killing form negative-definite on k, positive
  on m.  Hence SO(6,4)/K is a Riemannian symmetric space and the 24 m-directions are
  bona fide GOLDSTONE coset fields, NOT gauge fields.  In the nonlinear-realisation
  reading the gauged group is the COMPACT K (whose Killing form is negative-definite,
  giving unitary, right-sign Yang-Mills), and SO(6,4) is a global structure group.
  The audit's objection -- "A^m = 0 is not SO(6,4) gauge/BRST invariant" -- therefore
  does not apply: there is no gauged SO(6,4) symmetry to preserve; the BRST complex is
  built on K, and the absence of an m gauge field is automatic.  The substantive input
  is the choice of Yang-Mills/spectral-action dynamics on the COMPACT K (Layer A), not
  a non-BRST-closed truncation of a gauged SO(6,4).
""")
import sys
sys.exit(0 if n_pass == len(PASS) else 1)
