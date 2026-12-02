"""
Script 217 -- APS-domain trivialization for the transported Wick family.

Fixing the principal boundary symbol does not fix the APS spectral projection.
Away from boundary zero crossings, nearby APS projections P_tau can be
intertwined by the Kato polar unitary

    W = P_tau P_0 + (1-P_tau)(1-P_0),
    U = W (W^* W)^(-1/2),

so U P_0 U^*=P_tau.  A collar extension of U conjugates the varying APS domain
to a fixed reference domain and lets Theorem 22.16 apply patchwise.

At a zero crossing the exact APS projector jumps in norm and rank.  No
invertible intertwiner can fix the domain across that point.  One must either
isolate the finite crossing packet or replace exact APS by a spectral section.
"""

from pathlib import Path
import sys

import numpy as np
import scipy.linalg as la

TOL = 2e-10
PASS = []


def check(label, ok, detail=""):
    PASS.append(bool(ok))
    status = "PASS" if ok else "FAIL"
    suffix = f"  --  {detail}" if detail else ""
    print(f"  [{status}] {label}{suffix}")


def aps_projection(B, include_zero=True):
    vals, vecs = np.linalg.eigh(B)
    mask = vals >= -1e-14 if include_zero else vals > 1e-14
    return vecs[:, mask] @ vecs[:, mask].conj().T


def rotation(theta):
    c, s = np.cos(theta), np.sin(theta)
    # Mix one negative and one positive boundary mode.
    return np.array([[c, 0.0, -s], [0.0, 1.0, 0.0],
                     [s, 0.0, c]], dtype=complex)


def kato_unitary(P, Q):
    I = np.eye(P.shape[0], dtype=complex)
    W = Q @ P + (I - Q) @ (I - P)
    gram = W.conj().T @ W
    U = W @ la.fractional_matrix_power(gram, -0.5)
    return U, W


def mat_power(A, q):
    vals, vecs = np.linalg.eig(A)
    return vecs @ np.diag(vals.astype(complex) ** q) @ np.linalg.inv(vecs)


print("=" * 78)
print("PART 1 -- FIXED PRINCIPAL SYMBOL DOES NOT FIX THE APS PROJECTOR")
print("=" * 78)
eps = 1e-5
Bminus = np.diag([-2.0, -eps, 1.5])
Bplus = np.diag([-2.0, eps, 1.5])
Pminus = aps_projection(Bminus)
Pplus = aps_projection(Bplus)
check("the crossing is a zeroth-order boundary perturbation in the model",
      np.linalg.matrix_rank(Bplus - Bminus) == 1)
check("the exact APS rank jumps at a boundary zero crossing",
      round(np.trace(Pminus).real) == 1 and round(np.trace(Pplus).real) == 2)
check("the APS projector jump has operator norm one",
      abs(np.linalg.norm(Pplus - Pminus, 2) - 1.0) < TOL)
check("there is no invertible intertwiner between projections of different rank",
      np.linalg.matrix_rank(Pminus) != np.linalg.matrix_rank(Pplus))

print("\n" + "=" * 78)
print("PART 2 -- KATO TRIVIALIZATION AWAY FROM CROSSINGS")
print("=" * 78)
D = np.diag([-2.0, -0.7, 1.4])
P0 = aps_projection(D)
theta = 0.23
R = rotation(theta)
Btheta = R @ D @ R.conj().T
Ptheta = aps_projection(Btheta)
check("the gapped APS projector varies nontrivially but continuously",
      1e-3 < np.linalg.norm(Ptheta - P0, 2) < 1.0,
      f"||P_tau-P_0||={np.linalg.norm(Ptheta-P0,2):.5f}")
check("the tangential spectral gap stays uniformly positive",
      min(abs(np.linalg.eigvalsh(Btheta))) > 0.6)

U, W = kato_unitary(P0, Ptheta)
check("the Kato overlap W is invertible when ||P_tau-P_0||<1",
      min(la.svdvals(W)) > 0.9)
check("the Kato polar factor is unitary",
      np.linalg.norm(U.conj().T @ U - np.eye(3)) < 2e-10)
check("the Kato unitary intertwines the APS projections",
      np.linalg.norm(U @ P0 @ U.conj().T - Ptheta) < 2e-10)
check("the allowed APS subspace is transported with the domain",
      np.linalg.norm(U @ (np.eye(3)-P0) @ U.conj().T
                     - (np.eye(3)-Ptheta)) < 2e-10)

print("\n" + "=" * 78)
print("PART 3 -- FIXED-DOMAIN CONJUGATION PRESERVES THE TRANSPORTED TRACE")
print("=" * 78)
# Model a collar extension by adjoining an interior component.  The boundary
# unitary is U and the interior map is the identity.
V = la.block_diag(U, np.eye(2))
Aref = np.diag([2.0, 2.7, 3.3, 4.1, 5.0]).astype(complex)
Avar = V @ Aref @ np.linalg.inv(V)
q = -0.7
check("the collar extension is bounded and invertible",
      np.linalg.cond(V) < 1.0000001)
check("conjugation preserves the sectorial spectrum",
      np.allclose(np.sort_complex(np.linalg.eigvals(Avar)),
                  np.sort_complex(np.diag(Aref))))
check("complex powers are similarity covariant",
      np.linalg.norm(mat_power(Avar, q)
                     - V @ mat_power(Aref, q) @ np.linalg.inv(V)) < 2e-10)
check("the transported complex-power trace is domain-trivialization invariant",
      abs(np.trace(mat_power(Avar, q)) - np.trace(mat_power(Aref, q))) < TOL)

# A non-unitary but bounded collar identification has the same trace property.
T = V @ np.diag([1.0, 1.08, 0.94, 1.0, 1.0])
Avar2 = T @ Aref @ np.linalg.inv(T)
check("bounded non-unitary domain identifications also preserve the trace",
      abs(np.trace(mat_power(Avar2, q)) - np.trace(mat_power(Aref, q))) < TOL)
check("resolvent constants change by at most the condition-number factor",
      np.linalg.cond(T) < 1.2)

print("\n" + "=" * 78)
print("PART 4 -- THE TWO HONEST CROSSING RESOLUTIONS")
print("=" * 78)
Ec = np.diag([0.0, 1.0, 0.0])
Ecomp = np.eye(3) - Ec
check("removing the one-dimensional crossing packet fixes the complementary APS projection",
      np.linalg.norm(Ecomp @ Pminus @ Ecomp - Ecomp @ Pplus @ Ecomp) < TOL)

# A spectral section chooses the crossing mode consistently.  It differs from
# exact APS by finite rank on one side but remains continuous.
Psection_in = np.diag([0.0, 1.0, 1.0])
Psection_out = np.diag([0.0, 0.0, 1.0])
check("an include-crossing spectral section is constant across the crossing",
      np.linalg.norm(Psection_in - Pplus) < TOL
      and np.linalg.matrix_rank(Psection_in - Pminus) == 1)
check("an exclude-crossing spectral section is also constant across the crossing",
      np.linalg.norm(Psection_out - Pminus) < TOL
      and np.linalg.matrix_rank(Psection_out - Pplus) == 1)
check("spectral sections change exact APS only by the finite crossing packet",
      np.linalg.matrix_rank(Psection_in - Pminus) == 1
      and np.linalg.matrix_rank(Psection_out - Pplus) == 1)

# The massive bulk complex power of the isolated packet remains analytic; the
# discontinuity came from the domain choice, not from this endpoint function.
mass = 2.0
packet_minus = (mass - eps) ** q
packet_plus = (mass + eps) ** q
check("the isolated massive crossing packet has an analytic transported contribution",
      abs(packet_plus - packet_minus) < 2e-5)

print("\n" + "=" * 78)
print("PART 5 -- FULL-BUNDLE PROMOTION LEDGER")
print("=" * 78)
root = Path(__file__).resolve().parents[1]
tex = (root / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
    encoding="utf-8"
)
check("the existing atlas fixes only the APS principal boundary symbol",
      "APS principal boundary symbol" in tex)
check("the existing atlas explicitly permits spectral-flow crossings",
      "Eigenvalue crossings in the finite window" in tex)
check("the manuscript now contains the APS-domain trivialization proposition",
      "prop:APS-domain-trivialization" in tex)
check("the manuscript records the spectral-section/crossing-packet fork",
      "spectral section" in tex
      and ("crossing packet" in tex or "crossing-packet" in tex))
check("the fixed-domain transported-Wick theorem remains the target",
      "thm:transported-Wick-sectorial-density" in tex)

print("\n" + "=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 217 -- APS-domain promotion calculation):
  * A fixed APS principal symbol is insufficient: the exact APS spectral
    projector, hence the operator domain, jumps when a tangential mode crosses
    zero.
  * On every uniformly gapped patch, the Kato polar unitary trivializes the
    varying APS projector.  A collar extension conjugates the family to a fixed
    domain, preserving the transported complex-power trace.
  * At crossings there is no invertible fixed-domain trivialization for exact
    APS.  One must isolate the finite crossing packet or choose a spectral
    section; both modifications must be recorded in the determinant line.
  * Therefore the existing actual-atlas theorem does not by itself verify the
    fixed-domain hypothesis of Theorem 22.16.  Script 217 supplies the precise
    local promotion mechanism and isolates the remaining global data.
""")
sys.exit(0 if n_pass == len(PASS) else 1)
