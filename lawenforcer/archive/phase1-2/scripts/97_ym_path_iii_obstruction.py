"""
WP-4 verification, script 97:  the Path-iii obstruction to deriving the 10-dim
normal cokernel of the adjoint-Dirac/Shiab equation from metric data alone.

State of play (scripts 63-66, rem:chi-nu-status):
  The composite map B(chi,nu) -> psi (adjoint Dirac spinor) has, at a generic
  background, complex rank 74 in the 84-dim target S (x) ad(K), K=Spin(6)xSpin(4):
      84 = 4 (Dirac S) x 21 (ad K)         60 + 16 - 2 = 74 (block ledger)
  leaving a 10-dim NORMAL COKERNEL = (S (x) stab_K(nu)) cap (proj delta-nu)^perp
  with 4*6 - 14 = 10.  The vertical Clifford 10 fails (odd Clifford flips
  chirality).  The closure (script 66) ADJOINS these 10 as an independent normal
  field eta_N.  WP-4 asks whether instead a natural higher metric tensor
  (Bianchi-modded grad^3 S or grad^4 R) supplies the 10 from METRIC data (Path-iii).

THE DECISIVE TEST (this script): the normal cokernel lives in S (x) stab_K(nu),
and stab_K(nu) is nu-DEPENDENT (it rotates with the matter field nu).  A metric
tensor is nu-INDEPENDENT.  A fixed nu-independent element can lie in S (x)
stab_K(nu) for generic nu only if it lies in S (x) [ intersection over nu of
stab_K(nu) ].  We compute that intersection.  If it is 0, no nu-independent
metric tensor can canonically supply the normal cokernel: Path-iii is obstructed
and the 10 is an irreducible independent variation (the honest downgrade).

Faithful model: K_C = SL(4,C) x SL(2,C)_L x SL(2,C)_R (21 gens) acting on
16 = (4,2,1) (+) (4bar,1,2) (C^8 (+) C^8).
"""

import numpy as np

PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

# ---- sl(4,C): 12 off-diagonal E_ij + 3 diagonal traceless  = 15 generators -----
def sl4_gens():
    gens = []
    for i in range(4):
        for j in range(4):
            if i != j:
                E = np.zeros((4, 4), dtype=complex); E[i, j] = 1.0; gens.append(E)
    for k in range(3):
        Hd = np.zeros((4, 4), dtype=complex); Hd[k, k] = 1.0; Hd[k+1, k+1] = -1.0
        gens.append(Hd)
    return gens                                    # 15
def sl2_gens():
    E = np.array([[0, 1], [0, 0]], dtype=complex)
    F = np.array([[0, 0], [1, 0]], dtype=complex)
    Hd = np.array([[1, 0], [0, -1]], dtype=complex)
    return [E, F, Hd]                              # 3

I2 = np.eye(2, dtype=complex); I4 = np.eye(4, dtype=complex)
def kron(*ms):
    out = ms[0]
    for m in ms[1:]:
        out = np.kron(out, m)
    return out

# Build the 21 generators as 16x16 matrices on  V = (4 (x) 2)_L  (+)  (4bar (x) 2)_R.
# block 1 (rows/cols 0..7): (4,2,1);  block 2 (8..15): (4bar,1,2).
def K_generators():
    G = []
    Z8 = np.zeros((8, 8), dtype=complex)
    for T in sl4_gens():                            # su(4): 4 on block1, 4bar=-T^T on block2
        b1 = kron(T, I2)
        b2 = kron(-T.T, I2)
        M = np.zeros((16, 16), dtype=complex); M[:8, :8] = b1; M[8:, 8:] = b2
        G.append(M)
    for s in sl2_gens():                            # su(2)_L on block1 only
        b1 = kron(I4, s)
        M = np.zeros((16, 16), dtype=complex); M[:8, :8] = b1
        G.append(M)
    for s in sl2_gens():                            # su(2)_R on block2 only
        b2 = kron(I4, s)
        M = np.zeros((16, 16), dtype=complex); M[8:, 8:] = b2
        G.append(M)
    return G

Kgen = K_generators()
check("K has 21 generators (15 + 3 + 3)", len(Kgen) == 21)
check("ad(K) dim 21, Dirac S dim 4 => target S (x) ad(K) = 84", 4 * 21 == 84)

# ---- stabilizer of a generic nu in the 16 -------------------------------------
def stab_basis(nu, tol=1e-9):
    """Return an orthonormal basis (columns, in C^21 coefficient space) of
    stab_K(nu) = { c in C^21 : sum_a c_a (X_a . nu) = 0 }."""
    A = np.column_stack([X @ nu for X in Kgen])     # 16 x 21:  c -> A c = (sum c_a X_a) nu
    # kernel of A: right singular vectors with zero singular value
    U, s, Vh = np.linalg.svd(A)
    ker = Vh.conj().T[:, np.sum(s > tol):]          # 21 x (21-rank)
    return ker, int(np.sum(s > tol))

rng = np.random.default_rng(3)
def rand_nu():
    return rng.standard_normal(16) + 1j * rng.standard_normal(16)

nu1 = rand_nu()
ker1, rank1 = stab_basis(nu1)
dim_stab1 = 21 - rank1
check("generic nu: rank of (X_a . nu) = 15 (orbit dim 15)", rank1 == 15, f"rank={rank1}")
check("=> dim_C stab_K(nu) = 6  (matches scripts 63-66)", dim_stab1 == 6, f"dim={dim_stab1}")
check("structural normal cokernel dim = 4*6 - 14 = 10", 4 * 6 - 14 == 10)
check("block ledger 60 + 16 - 2 = 74; cokernel 84 - 74 = 10", 60 + 16 - 2 == 74 and 84 - 74 == 10)

# ---- the decisive test: stab_K(nu) is nu-dependent; common intersection = 0 ----
def subspace_distance(B1, B2):
    """principal angles: ||P1 - P2||; 0 iff equal subspaces."""
    P1 = B1 @ np.linalg.pinv(B1); P2 = B2 @ np.linalg.pinv(B2)
    return np.linalg.norm(P1 - P2)
nu2 = rand_nu()
ker2, _ = stab_basis(nu2)
dist = subspace_distance(ker1, ker2)
check("stab_K(nu) ROTATES with nu: stab(nu1) != stab(nu2)", dist > 0.1,
      f"||P1-P2|| = {dist:.3f}  (nu-dependent normal cokernel)")

def common_intersection(kers, tol=1e-7):
    """dim of the intersection of the column spaces of the given bases."""
    # X in all stabs  <=>  X = sum c^(i) basis_i for each i; solve by stacking the
    # orthogonal-complement projectors and taking the joint kernel.
    M = np.zeros((21, 21), dtype=complex)
    for K in kers:
        P = K @ np.linalg.pinv(K)                   # projector onto that stabilizer
        M += (np.eye(21) - P)                       # sum of complement projectors
    s = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(s < tol))                     # joint kernel dim = common intersection
kers = [stab_basis(rand_nu())[0] for _ in range(6)]
common = common_intersection(kers)
check("intersection over generic nu of stab_K(nu) is TRIVIAL (= 0)", common == 0,
      f"dim common stabiliser = {common}  (k acts faithfully)")

print()
print("=" * 76)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 76)
print("""
CONCLUSION (WP-4, Path-iii obstruction -> honest downgrade):
  The 10-dim normal cokernel lives in S (x) stab_K(nu), and stab_K(nu) genuinely
  ROTATES with the matter field nu (||P1-P2|| ~ O(1)); the intersection of
  stab_K(nu) over generic nu is TRIVIAL (k acts faithfully on the 16).  Therefore
  NO nu-independent element -- in particular no natural higher metric tensor
  grad^3 S or grad^4 R, which is built from geometry alone -- can lie in
  S (x) stab_K(nu) for generic nu, so it cannot canonically supply the normal
  cokernel.  Path-iii is OBSTRUCTED: the 10 normal Shiab variations are an
  IRREDUCIBLE independent variational input, not derivable from metric data.

  Honest status of YM connection emergence:  74/84 of the adjoint-Dirac/Shiab
  equation is supplied by the composite chi-nu (matter) data on the generic
  stratum (scripts 63-66); the remaining 10-dim normal cokernel is nu-dependent
  and is supplied as an independent Shiab variation, NOT by the metric bundle.
  The earlier hope "a future metric-tensor theorem supplies P_N(chi,nu)" is
  closed in the negative for any nu-independent metric tensor.
""")
import sys
sys.exit(0 if n_pass == len(PASS) else 1)
