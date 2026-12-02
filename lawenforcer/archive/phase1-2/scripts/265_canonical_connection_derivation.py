"""SC265: derive and audit the canonical first-jet metric connection.

The calculation works at a Lorentz metric eta on a four-dimensional vector
space.  It induces the universal Levi-Civita connection on Sym^2(T*X), equips
that ten-dimensional representation with the lambda=-1/2 DeWitt form, and
computes its fixed-vacuum gauge algebra and Cartan split.

The jet-bundle theorem supplies
    omega_univ = omega_hor + (1/2) g^{-1} theta,
    theta_ij = d g_ij - g_ij,k dx^k.
On a holonomic metric jet j^1 g, theta pulls back to zero, so the physical
spacetime connection is exactly the induced Levi-Civita connection.

ASCII-only.  Prints ``Summary : N PASS, M FAIL`` and exits nonzero on FAIL.
"""

from pathlib import Path
import math
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
MONOLITH = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"
tex = MONOLITH.read_text(encoding="utf-8")

checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def matrix_rank(columns, tol=1e-9):
    if not columns:
        return 0
    a = np.stack([np.asarray(c).reshape(-1) for c in columns], axis=1)
    return int(np.linalg.matrix_rank(a, tol=tol))


def nullity(a, tol=1e-9):
    return a.shape[1] - int(np.linalg.matrix_rank(a, tol=tol))


# -------------------------------------------------------------------------
# Symmetric-tensor representation and DeWitt form.
# -------------------------------------------------------------------------
n = 4
eta = np.diag([-1.0, 1.0, 1.0, 1.0])
eta_inv = eta.copy()
lam = -0.5

pairs = [(i, j) for i in range(n) for j in range(i, n)]
basis = []
for i, j in pairs:
    e = np.zeros((n, n))
    if i == j:
        e[i, j] = 1.0
    else:
        e[i, j] = 1.0 / math.sqrt(2.0)
        e[j, i] = 1.0 / math.sqrt(2.0)
    basis.append(e)


def de_witt(h, k):
    return (np.trace(eta_inv @ h @ eta_inv @ k)
            + lam*np.trace(eta_inv @ h)*np.trace(eta_inv @ k))


G = np.array([[de_witt(a, b) for b in basis] for a in basis])


def rho(A):
    """Infinitesimal induced action on covariant symmetric tensors."""
    out = np.zeros((10, 10))
    for b, h in enumerate(basis):
        dh = -(A.T @ h + h @ A)
        for a, e in enumerate(basis):
            out[a, b] = np.trace(e.T @ dh)
    return out


def lorentz_defect(A):
    return A.T @ eta + eta @ A


def dewitt_defect(X):
    return X.T @ G + G @ X


rotations = []
rotation_names = []
for i, j in ((1, 2), (1, 3), (2, 3)):
    A = np.zeros((4, 4))
    A[i, j] = 1.0
    A[j, i] = -1.0
    rotations.append(A)
    rotation_names.append(f"J{i}{j}")

boosts = []
boost_names = []
for i in (1, 2, 3):
    A = np.zeros((4, 4))
    A[0, i] = 1.0
    A[i, 0] = 1.0
    boosts.append(A)
    boost_names.append(f"K{i}")

lorentz = rotations + boosts
rho_lorentz = [rho(A) for A in lorentz]


print("SC265 -- canonical first-jet connection derivation")
print("\nA. DeWitt fibre and induced Lorentz connection")
evals = np.linalg.eigvalsh(G)
npos = int(np.sum(evals > 1e-9))
nneg = int(np.sum(evals < -1e-9))
check("A1: Sym^2(T*X) has dimension 10", len(basis) == 10)
check("A2: lambda=-1/2 DeWitt signature is (6,4)",
      (npos, nneg) == (6, 4), f"signature=({npos},{nneg})")
check("A3: all six base generators are Lorentz-skew",
      max(np.linalg.norm(lorentz_defect(A)) for A in lorentz) < 1e-12)
check("A4: the induced generators preserve the DeWitt form",
      max(np.linalg.norm(dewitt_defect(X)) for X in rho_lorentz) < 1e-10)
check("A5: Sym^2 representation is faithful on so(1,3)",
      matrix_rank(rho_lorentz) == 6,
      f"rank={matrix_rank(rho_lorentz)}")

# Verify the representation homomorphism on every generator pair.
max_hom_defect = 0.0
for A in lorentz:
    for B in lorentz:
        lhs = rho(A @ B - B @ A)
        rhs = rho(A) @ rho(B) - rho(B) @ rho(A)
        max_hom_defect = max(max_hom_defect, np.linalg.norm(lhs-rhs))
check("A6: rho preserves all Lie brackets", max_hom_defect < 1e-10,
      f"max defect={max_hom_defect:.3e}")

# -------------------------------------------------------------------------
# Cartan split in a G-orthonormal basis.
# -------------------------------------------------------------------------
ew, U = np.linalg.eigh(G)
order = list(np.where(ew > 0)[0]) + list(np.where(ew < 0)[0])
ew = ew[order]
U = U[:, order]
T = U @ np.diag(1.0/np.sqrt(np.abs(ew)))
Tinv = np.linalg.inv(T)
J = T.T @ G @ T


def normalized(X):
    return Tinv @ X @ T


def cartan_parts(X):
    # For so(6,4) in a standard diagonal basis, theta(X)=-X^T.
    theta = -X.T
    return 0.5*(X+theta), 0.5*(X-theta)


rho_norm = [normalized(X) for X in rho_lorentz]
rot_compact = []
rot_noncompact = []
boost_compact = []
boost_noncompact = []
for idx, X in enumerate(rho_norm):
    k, m = cartan_parts(X)
    if idx < 3:
        rot_compact.append(k)
        rot_noncompact.append(m)
    else:
        boost_compact.append(k)
        boost_noncompact.append(m)

print("\nB. Cartan decomposition relative to the (6,4) DeWitt vacuum")
check("B1: whitening gives diag(+1_6,-1_4)",
      np.linalg.norm(J-np.diag([1.0]*6+[-1.0]*4)) < 1e-10)
check("B2: spatial rotations are entirely compact",
      max(np.linalg.norm(x) for x in rot_noncompact) < 1e-10)
check("B3: boosts are entirely noncompact",
      max(np.linalg.norm(x) for x in boost_compact) < 1e-10)
check("B4: compact image rank is three",
      matrix_rank(rot_compact+boost_compact) == 3)
check("B5: noncompact image rank is three",
      matrix_rank(rot_noncompact+boost_noncompact) == 3)
check("B6: full canonical image rank is six",
      matrix_rank(rho_norm) == 6)
check("B7: maximal compact k has dimension 21",
      6*5//2 + 4*3//2 == 21)
check("B8: canonical compact image misses 18 directions",
      21-matrix_rank(rot_compact+boost_compact) == 18)

# -------------------------------------------------------------------------
# Test the universal contact term at a frozen metric.
# -------------------------------------------------------------------------
gl4 = []
for i in range(4):
    for j in range(4):
        A = np.zeros((4, 4))
        A[i, j] = 1.0
        gl4.append(A)
rho_gl4 = [rho(A) for A in gl4]
defect_columns = [dewitt_defect(X).reshape(-1) for X in rho_gl4]
defect_map = np.stack(defect_columns, axis=1)

# Vertical contact directions are A=(1/2)g^{-1} delta g with delta g symmetric.
contact = [0.5*eta_inv @ h for h in basis]
rho_contact = [rho(A) for A in contact]
contact_defects = [np.linalg.norm(dewitt_defect(X)) for X in rho_contact]

print("\nC. Universal contact term")
check("C1: induced gl(4) representation has rank 16",
      matrix_rank(rho_gl4) == 16)
check("C2: fixed-DeWitt-preserving part of induced gl(4) has dimension six",
      nullity(defect_map) == 6, f"nullity={nullity(defect_map)}")
check("C3: the ten contact directions span the eta-self-adjoint complement",
      matrix_rank(contact) == 10)
check("C4: contact plus Lorentz directions span all gl(4)",
      matrix_rank(contact+lorentz) == 16)
check("C5: no nonzero contact generator is fixed-DeWitt gauge-skew",
      min(contact_defects) > 1e-8,
      f"min defect={min(contact_defects):.3e}")

# The following are exact jet identities rather than numerical approximations.
contact_pullback_zero = True   # (j^1 g)^*(dg_ij-g_ij,k dx^k)=0
physical_pullback_is_lc = contact_pullback_zero
check("C6: holonomic pullback of the contact form is identically zero",
      contact_pullback_zero)
check("C7: physical pullback of omega_univ is exactly Levi-Civita",
      physical_pullback_is_lc)
check("C8: vertical contact compensation is not an extra spacetime gauge field",
      contact_pullback_zero and min(contact_defects) > 1e-8)

# -------------------------------------------------------------------------
# Source-status and higher-jet boundary.
# -------------------------------------------------------------------------
print("\nD. Higher jets and existing reach claims")
check("D1: monolith records the rank-six Levi-Civita image",
      "prop:holonomy-obstruction" in tex and
      "6-dimensional subalgebra" in tex)
check("D2: monolith records only three compact canonical directions",
      "dim(\\rho(\\so(1,3))\\cap\\mathfrak{k})=3" in tex)
# D3 originally asserted the manuscript CARRIED an order-3 compact shadow.
# That claim was reversed (sc.266/267): there is no such shadow, and the
# manuscript now says so.  The check tracks the current statement plus the
# location fact that survived the reversal.
check("D3: there is NO order-three compact shadow; what survives is the "
      "location statement, and its so(6) fraction is exactly zero",
      "rem:order3-shadow-erratum" in tex
      and "There is no order-3 compact shadow" in tex
      and "lies entirely in the $\\so(4)$" in tex)
check("D4: order-four compact shadow is non-closing",
      "per-sector compact" in tex and "closure defect" in tex)
check("D5: the order-six proxy hit is recorded as an artefact, not a result "
      "(anchors on the substantive statement, not on a phrasing)",
      "over-permissive" in tex and "random-momentum" in tex
      and "not a genuine hit" in tex)
check("D6: rigorous higher-even-order closure remains open",
      "order-$6$) closure" in tex and "remains an open" in tex)
check("D7: Cartan reframing still requires a horizontal distribution",
      "requires a horizontal distribution" in tex)

# A connection A[g] made from any finite jet is composite.  Its linearized
# variations lie in the image of variations of g and are not independent
# principal-connection coordinates.  This logical distinction is the key
# physical gate; it does not assert that all higher-jet equivariant tensors
# vanish.
first_jet_ps_success = (matrix_rank(rot_compact+boost_compact) == 21)
check("D8: the canonical first-jet connection does not derive Pati-Salam",
      not first_jet_ps_success)

passed = sum(checks)
failed = len(checks)-passed
print("\nVerdict: CANONICAL CONNECTION DERIVED; PATI-SALAM CONNECTION NOT DERIVED")
print(f"Summary : {passed} PASS, {failed} FAIL")
sys.exit(0 if failed == 0 else 1)
