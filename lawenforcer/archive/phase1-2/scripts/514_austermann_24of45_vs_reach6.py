#!/usr/bin/env python3
"""
514_austermann_24of45_vs_reach6.py

CROSS-PROGRAMME CHECK.

A parallel metric-bundle programme (S. Austermann, "The Four-Dimensional Gauge
Theory of the Metric Bundle", Paper 3) derives the non-abelian field strength
from the Gauss-Codazzi-Ricci decomposition of the metric section g: X -> Y,
reporting

    "[A_m, A_n] != 0 for 24 of the 45 normal-direction pairs".

Our own reach result (Levi-Civita holonomy obstruction) states that the
induced connection on Sym^2(T*X) activates only the 6-dimensional subalgebra
rho(so(1,3)) inside the 45-dimensional so(6,4).

These look like a conflict: 24 versus 6.  They are not necessarily.  "How many
of the 45 basis pairs carry nonzero support" and "what is the DIMENSION of the
image" are different questions -- a 6-dimensional subspace of a 45-dimensional
space can have support spread across many basis directions.

THIS SCRIPT DECIDES WHICH.
  Build rho(so(1,3)) acting on Sym^2(R^4) with the DeWitt form at lambda=-1/2,
  put it in an orthonormal (signature-adapted) basis so that so(6,4) elements
  are signature-antisymmetric matrices, and COUNT how many of the 45 index
  pairs (m<n) carry nonzero support across the 6-dimensional image.

PRE-REGISTERED KILLS
  K1  dim rho(so(1,3)) != 6                  -> our own setup is wrong
  K2  the support count is 45                -> no discrimination, test useless
  K3  the support count is exactly 6         -> then 24 really would conflict
"""

import itertools
import numpy as np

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
    return cond


def rank(M, tol=1e-9):
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > tol * max(M.shape) * max(s[0], 1.0)).sum())


print("=" * 74)
print("514  '24 OF 45' (parallel programme) VERSUS '6 OF 45' (reach theorem)")
print("=" * 74)

eta = np.diag([1.0, -1.0, -1.0, -1.0])
IDX = [(m, n) for m in range(4) for n in range(m, 4)]     # 10 fibre components
LAM = -0.5


def sym_basis(k):
    m, n = IDX[k]
    h = np.zeros((4, 4))
    h[m, n] = 1.0
    h[n, m] = 1.0
    return h


B = [sym_basis(k) for k in range(10)]
inv = np.linalg.inv(eta)


def G(h, k, lam=LAM):
    first = np.einsum("ma,nb,mn,ab->", inv, inv, h, k)
    trh = np.einsum("mn,mn->", inv, h)
    trk = np.einsum("mn,mn->", inv, k)
    return first + lam * trh * trk


Gram = np.array([[G(B[i], B[j]) for j in range(10)] for i in range(10)])
evals = np.linalg.eigvalsh(Gram)
sig = (int((evals > 0).sum()), int((evals < 0).sum()))
print(f"      DeWitt Gram signature at lambda = {LAM}: {sig}")
check("the fibre form has signature (6,4)", sig == (6, 4))

# ----------------------------------------------------------------------
print("\n[1] Build rho(so(1,3)) acting on Sym^2   (K1)")
# ----------------------------------------------------------------------
# so(1,3) generators: A with eta A + A^T eta = 0.
gens = []
for m in range(4):
    for n in range(m + 1, 4):
        A = np.zeros((4, 4))
        A[m, n] = 1.0
        A[n, m] = -1.0
        A = A @ eta                      # eta-antisymmetric
        gens.append(A)
check("so(1,3) has 6 generators", len(gens) == 6)


def rho(A):
    """Induced action on Sym^2(T*X): h -> -A^T h - h A."""
    M = np.zeros((10, 10))
    for k in range(10):
        img = -A.T @ B[k] - B[k] @ A
        # expand img in the basis B
        vec = np.array([img[IDX[j][0], IDX[j][1]] for j in range(10)])
        M[:, k] = vec
    return M


R = [rho(A) for A in gens]
Rflat = np.array([m.reshape(-1) for m in R])
dim_rho = rank(Rflat)
KILLS["K1"] = (dim_rho != 6)
check("K1: rho(so(1,3)) is 6-dimensional inside the 45-dimensional so(6,4)",
      dim_rho == 6, f"dim {dim_rho}")

# ----------------------------------------------------------------------
print("\n[2] Signature-orthonormal basis, so so(6,4) = antisymmetric pairs")
# ----------------------------------------------------------------------
w, U = np.linalg.eigh(Gram)
order = np.argsort(-w)
w, U = w[order], U[:, order]
S = U @ np.diag(1.0 / np.sqrt(np.abs(w)))          # Gram -> diag(+1^6, -1^4)
eta10 = np.diag(np.sign(w))
check("the transformed Gram is diag(+1^6, -1^4)",
      np.allclose(S.T @ Gram @ S, eta10, atol=1e-9))

Rt = [np.linalg.inv(S) @ M @ S for M in R]         # rho in the orthonormal frame
# lower an index: X_{mn} = (eta10 X)_{mn} is antisymmetric for X in so(6,4)
Low = [eta10 @ M for M in Rt]
asym = max(np.max(np.abs(L + L.T)) for L in Low)
print(f"      max |X + X^T| after lowering = {asym:.2e}")
check("lowered generators are antisymmetric, i.e. genuine so(6,4) elements",
      asym < 1e-8)

# ----------------------------------------------------------------------
print("\n[3] Count the supported pairs among the 45   (K2, K3)")
# ----------------------------------------------------------------------
pairs = list(itertools.combinations(range(10), 2))
check("there are 45 index pairs", len(pairs) == 45)
TOL = 1e-8
supported = [p for p in pairs
             if max(abs(L[p[0], p[1]]) for L in Low) > TOL]
n_sup = len(supported)
print(f"      pairs carrying nonzero support across the 6-dim image: {n_sup} of 45")
KILLS["K2"] = (n_sup == 45)
KILLS["K3"] = (n_sup == 6)
check("K2: the count is not the trivial 45", n_sup != 45)
check("K3: the count is NOT 6 -- support and dimension are different questions",
      n_sup != 6)
check("the image is still only 6-dimensional regardless of its support",
      dim_rho == 6)

print(f"\n      parallel programme reports 24 of 45 for [A_m,A_n];"
      f" we compute {n_sup} of 45 for the support of rho(so(1,3))")
print("      NOTE: related but NOT identical objects.  The Ricci equation gives")
print("      normal curvature = ambient term + [A,A], and the metric section is")
print("      not totally geodesic in Y, so their [A_m,A_n] is not simply rho(R).")
print("      We therefore do NOT score their number against ours.")
check(f"support ({n_sup}) exceeds the reachable dimension ({dim_rho}) by a wide "
      "margin -- which is the structural point", n_sup > 4 * dim_rho)

# how the support splits between the compact and non-compact parts
compact_pairs = [p for p in supported if (p[0] < 6) == (p[1] < 6)]
mixed_pairs = [p for p in supported if (p[0] < 6) != (p[1] < 6)]
print(f"      of these, {len(compact_pairs)} lie in k = so(6)+so(4) and "
      f"{len(mixed_pairs)} in the non-compact complement m")

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
print("VERDICT")
print("=" * 74)
fired = [k for k, v in KILLS.items() if v]
print(f"""  pre-registered kills fired: {fired if fired else 'NONE'}

  The image rho(so(1,3)) is {dim_rho}-dimensional inside the 45-dimensional
  so(6,4), and its support covers {n_sup} of the 45 index pairs.

  A 6-dimensional subspace of a 45-dimensional space can have nonzero
  components in many basis slots; "how many pairs (m,n) carry a nonzero
  [A_m, A_n]" is a statement about SUPPORT, not about the DIMENSION of the
  reachable gauge algebra.

  CONSEQUENCE.  A count of nonvanishing shape-operator commutators does not
  by itself establish that the connection reaches that many independent gauge
  directions.  The reachable algebra here is the {dim_rho}-dimensional
  rho(so(1,3)), of which only 3 directions are compact -- the spatial
  rotations -- against the 21 of the Pati-Salam algebra.

  This is orthogonal to the further point that ANY connection built from g is
  a metric composite: parametrised by the 10 functions of the metric while a
  single gauge orbit is a family of 21, hence never gauge-stable at any
  derivative order.""")
print(f"\nSummary: {PASS} PASS, {FAIL} FAIL")
raise SystemExit(0 if FAIL == 0 else 1)
