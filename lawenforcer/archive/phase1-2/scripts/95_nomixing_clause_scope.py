"""
WP-2 / GEN3 SCOPE script 95:  is the no-mixing clause forced?

Theorem thm:colour-period-root-summand derives the colour-period condition
Sigma perp A2 from "unbroken SU(3)_C" via the K3 gauge-enhancement masslessness
criterion (a (-2) root gives a massless gauge boson iff it is perp to the period
3-plane Sigma).  But that step also invokes the NO-MIXING CLAUSE: "compact gauge
roots do not mix with the hyperbolic base summands 3H", which places the colour
A2 inside a negative-definite E8(-1) block.  The audit flags this clause as
"the conclusion assumed as a hypothesis."

This script tests, honestly and concretely, whether the no-mixing clause is
FORCED by negative-definiteness + masslessness alone, or is a genuine geometric
input.  It does so by trying to EXHIBIT a primitive A2 that genuinely mixes with
3H, is negative-definite, and still admits unbroken SU(3) (a positive 3-plane
Sigma perp A2).  If such an A2 exists, the no-mixing clause is NOT automatic.

This is a SCOPE demonstration, not a closure: a PASS here means "we successfully
exhibited a mixing competitor", i.e. the no-mixing clause must be supplied by the
geometry (stable-saddle ADE-cycle placement), not by lattice positivity alone.
"""

import numpy as np
from math import gcd
from functools import reduce

PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

C_E8 = np.array([
    [2,0,-1,0,0,0,0,0],[0,2,0,-1,0,0,0,0],[-1,0,2,-1,0,0,0,0],[0,-1,-1,2,-1,0,0,0],
    [0,0,0,-1,2,-1,0,0],[0,0,0,0,-1,2,-1,0],[0,0,0,0,0,-1,2,-1],[0,0,0,0,0,0,-1,2]],
    dtype=float)
def blockdiag(*bs):
    n = sum(b.shape[0] for b in bs); G = np.zeros((n, n)); i = 0
    for b in bs:
        m = b.shape[0]; G[i:i+m, i:i+m] = b; i += m
    return G
H = np.array([[0.0, 1.0], [1.0, 0.0]])
G = blockdiag(-C_E8, -C_E8, H, H, H)           # K3 lattice 2E8(-1)(+)3H, sig (3,19)
def bv(i):
    v = np.zeros(22); v[i] = 1.0; return v
def gd(u, v): return float(u @ G @ v)

print("=" * 74)
print("Reference: a PURE-E8 colour A2 (the no-mixing placement) -----------------")
print("=" * 74)
# Simple roots e0, e2 of E8^(1): e0.e2 = -C_E8[0,2] = +1, each norm -2 -> A2.
r1 = bv(0)
r2_pure = bv(2)
gram_pure = np.array([[gd(r1, r1), gd(r1, r2_pure)], [gd(r2_pure, r1), gd(r2_pure, r2_pure)]])
check("pure-E8 A2 has Gram [[-2,1],[1,-2]] (det 3, negative-definite)",
      np.allclose(gram_pure, [[-2, 1], [1, -2]]) and np.linalg.det(gram_pure) > 0
      and gram_pure[0, 0] < 0)
check("pure-E8 A2 has NO 3H component (coords 16..21 all zero)",
      np.all(r1[16:] == 0) and np.all(r2_pure[16:] == 0))

print()
print("=" * 74)
print("Test: a 3H-MIXING primitive A2 (does the no-mixing clause exclude it?) ----")
print("=" * 74)
# Replace e2 by e2 + v, with v a NULL vector in the first H (coords 16,17):
# v = (1,0) in H has v^2 = 0 and v perp e0.  Then (e2+v)^2 = -2, e0.(e2+v) = 1.
v = bv(16)                                      # null: v^2 = H[0,0] = 0
r2_mix = bv(2) + v
gram_mix = np.array([[gd(r1, r1), gd(r1, r2_mix)], [gd(r2_mix, r1), gd(r2_mix, r2_mix)]])
check("null 3H vector v has v^2 = 0 and v perp e0", gd(v, v) == 0 and gd(r1, v) == 0)
check("mixing A2 has the SAME Gram [[-2,1],[1,-2]] (still negative-definite)",
      np.allclose(gram_mix, [[-2, 1], [1, -2]]) and np.linalg.det(gram_mix) > 0
      and gram_mix[0, 0] < 0)
check("mixing A2 GENUINELY mixes with 3H (r2 has a nonzero 3H component)",
      np.any(r2_mix[16:] != 0))

# Primitivity: the 2x22 integer matrix [r1; r2_mix] generates a primitive
# sublattice iff the gcd of its 2x2 minors is 1.
M = np.vstack([r1, r2_mix]).astype(int)
minors = []
for i in range(22):
    for j in range(i + 1, 22):
        minors.append(int(round(M[0, i] * M[1, j] - M[0, j] * M[1, i])))
g = reduce(gcd, [abs(m) for m in minors if m != 0])
check("mixing A2 is PRIMITIVE (gcd of 2x2 minors = 1)", g == 1, f"gcd = {g}")

# Unbroken SU(3): does a positive 3-plane Sigma perp A2 exist?
# A2^perp in L (x) R has signature = (3,19) minus (0,2) = (3,17): its positive
# part is 3-dimensional, so a period plane Sigma perp A2 exists.
A2 = np.vstack([r1, r2_mix])                    # 2 x 22
# orthogonal complement basis (G-orthogonal): null space of A2 @ G
GA = A2 @ G                                     # 2 x 22; perp = ker(GA)
ns = np.linalg.svd(GA)[2][2:].T                 # 22 x 20 basis of A2^perp
form = ns.T @ G @ ns                            # 20 x 20 restricted form
evp = np.linalg.eigvalsh(form)
sig_perp = (int(np.sum(evp > 1e-9)), int(np.sum(evp < -1e-9)))
check("A2^perp has signature (3,17): a positive 3-plane Sigma perp A2 EXISTS",
      sig_perp == (3, 17), f"signature(A2^perp) = {sig_perp}")

print()
print("=" * 74)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS (scope demonstration)")
print("=" * 74)
print("""
HONEST CONCLUSION (scope, not closure):
  A primitive, negative-definite A2 that GENUINELY mixes with 3H and still admits
  unbroken SU(3) (a positive 3-plane Sigma perp A2) DOES exist.  Therefore the
  no-mixing clause of thm:colour-period-root-summand is NOT forced by lattice
  positivity + the masslessness criterion alone: it is a genuine GEOMETRIC input
  -- the statement that the colour gauge-enhancement (-2) cycles sit in the
  E8(-1) ADE block (the resolved-singularity locus) rather than in the 3H base.
  This is exactly route (a)/(b) of rem:colour-period-sources, and it is the
  load-bearing assumption a full WP-5 A2-embedding classification would have to
  discharge (show every SU(3)-realising primitive A2 in the determinant-active
  stable saddle is, up to isometry, the E8-block placement).  The period
  condition is therefore VERIFIED AT THE LATTICE/STABILITY LEVEL given this
  clause; the clause itself remains open.
""")
import sys
sys.exit(0 if n_pass == len(PASS) else 1)
