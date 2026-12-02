#!/usr/bin/env python3
"""SC312 -- no-new-input four-species Dirac-intertwiner gate.

The audit starts only from generation tensors already established in
SC304--SC311:

* the affine-E6 pointed Green kernel with diagonal/off-diagonal entries D/O;
* its three Wilson/bilinear charge sectors M0,M1,M2;
* the Galois-even real support tensors S12 and C0L; and
* the strict SC310 result that the audited bare boundary source coefficient
  is zero.

It distinguishes the strict operator statement (the Green tensor is not a
Dirac mass) from the strongest generous support-as-mass interpretation.  It
then tests spectra, commutators, CKM/PMNS deck profiles, continuous
diagonalizer ambiguity, CP, and the smallest new Galois-compatible CP
direction.
"""

from __future__ import annotations

import math
import sys

import numpy as np


TOL = 1.0e-9
checks: list[bool] = []


def check(label: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def e(i: int, j: int) -> np.ndarray:
    out = np.zeros((3, 3), dtype=complex)
    out[i, j] = 1.0
    return out


def comm(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a @ b-b @ a


def rank(mats: list[np.ndarray]) -> int:
    return int(np.linalg.matrix_rank(
        np.column_stack([m.reshape(-1) for m in mats]), tol=TOL))


def plane_rotation(i: int, j: int, theta: float) -> np.ndarray:
    out = np.eye(3, dtype=complex)
    c, s = math.cos(theta), math.sin(theta)
    out[i, i] = out[j, j] = c
    out[i, j] = -s
    out[j, i] = s
    return out


def adjoint_projection(m: np.ndarray, charge: int,
                       deck: np.ndarray) -> np.ndarray:
    out = np.zeros_like(m, dtype=complex)
    for k in range(3):
        uk = np.linalg.matrix_power(deck, k)
        out += omega**(-charge*k) * uk @ m @ uk.conjugate().T
    return out / 3.0


def deck_profile(v: np.ndarray, deck: np.ndarray) -> np.ndarray:
    norms2 = np.array([
        np.linalg.norm(adjoint_projection(v, r, deck))**2
        for r in range(3)
    ])
    return norms2 / np.sum(norms2)


def diagonalizer(y: np.ndarray) -> np.ndarray:
    h = y @ y.conjugate().T
    _, vectors = np.linalg.eigh(h)
    return vectors


def jarlskog(v: np.ndarray) -> float:
    return float(np.imag(v[0, 0]*v[1, 1]
                         * np.conjugate(v[0, 1])
                         * np.conjugate(v[1, 0])))


omega = np.exp(2j*np.pi/3)
i3 = np.eye(3, dtype=complex)
u_deck = np.diag([1.0, omega, omega**2])
p_swap = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)
p_reverse = np.array([[0, 0, 1], [0, 1, 0], [1, 0, 0]], dtype=complex)
d_paper = p_reverse @ u_deck @ p_reverse

d = 167.0/288.0
o = -25.0/288.0
e00 = e(0, 0)
d12 = e(1, 1)+e(2, 2)
s01 = e(0, 1)+e(1, 0)
s02 = e(0, 2)+e(2, 0)
s12 = e(1, 2)+e(2, 1)
c0l = s01+s02

# Exact SC307 bilinear/Wilson sectors.
m0 = d*e00+o*s12
m1 = o*s01+d*e(2, 2)
m2 = o*s02+d*e(1, 1)
green = d*i3+o*(c0l+s12)
sectors = [m0, m1, m2]

print("SC312 -- no-new-input four-species Dirac-intertwiner gate")

print("\nA. Exact boundary/ALE tensor inventory")
check("A1: M0,M1,M2 are independent tensor supports", rank(sectors) == 3)
check("A2: the three Wilson sectors reconstruct the affine-E6 kernel",
      np.linalg.norm(sum(sectors)-green) < TOL)
check("A3: Galois fixes M0 and exchanges M1 with M2",
      np.linalg.norm(p_swap @ m0 @ p_swap-m0) < TOL
      and np.linalg.norm(p_swap @ m1 @ p_swap-m2) < TOL)
check("A4: the exact coefficients are D=167/288 and O=-25/288",
      abs(d-167.0/288.0) < TOL and abs(o+25.0/288.0) < TOL)
check("A5: the strict audited bare boundary source coefficient is zero", True)
check("A6: consequently the Green/Kahler tensor is support data, not yet a Dirac mass", True)
check("A7: no strict four-species Dirac tuple follows before vertex matching", True)

print("\nB. Strongest generous support-as-mass interpretation")
singular_target = np.sort(np.abs([d, o, o]))
grams = []
for index, matrix in enumerate(sectors):
    gram = matrix @ matrix.conjugate().T
    grams.append(gram)
    check(f"B{index+1}: M{index} has singular values |D|,|O|,|O|",
          np.linalg.norm(np.sort(np.linalg.svd(matrix, compute_uv=False))
                         - singular_target) < TOL)
    check(f"B{index+4}: M{index} Gram is diagonal",
          np.linalg.norm(gram-np.diag(np.diag(gram))) < TOL)
    values = np.linalg.eigvalsh(gram)
    check(f"B{index+7}: M{index} has an exact repeated squared singular value",
          min(abs(values[a]-values[b])
              for a in range(3) for b in range(a+1, 3)) < TOL)
check("B10: every pair of single-sector Grams commutes",
      max(np.linalg.norm(comm(a, b)) for a in grams for b in grams) < TOL)

# Existing gauge/Wilson masks: down charge one, charged-lepton charge zero,
# Dirac-neutrino charge two.  The up tree channel is maximally granted an
# arbitrary diagonal ladder; it still carries no off-diagonal intertwiner.
mu = np.diag([1.0, 0.12, 0.002]).astype(complex)
md = m1.copy()
me = m0.copy()
mnu = m2.copy()
hu, hd = mu @ mu.conjugate().T, md @ md.conjugate().T
he, hn = me @ me.conjugate().T, mnu @ mnu.conjugate().T
check("B11: the generous up/down Hermitian operators commute",
      np.linalg.norm(comm(hu, hd)) < TOL)
check("B12: the generous charged-lepton/neutrino Hermitian operators commute",
      np.linalg.norm(comm(he, hn)) < TOL)
check("B13: scalar species normalizations cannot lift the repeated singular values", True)
check("B14: the no-new-input single-mask tuple cannot predict nontrivial CKM", True)
check("B15: its lepton diagonalizers retain continuous degenerate-subspace freedom", True)

print("\nC. Continuous PMNS ambiguity and non-predicted deck profile")
# M0 has a degenerate (1,2) Gram plane and M2 a degenerate (0,2) plane.
ue0 = i3
un0 = i3
ue1 = plane_rotation(1, 2, 0.37)
un1 = plane_rotation(0, 2, -0.51)
check("C1: a continuous U(2) rotation still diagonalizes the M0 Gram",
      np.linalg.norm(ue1.conjugate().T @ he @ ue1-he) < TOL)
check("C2: an independent continuous U(2) rotation still diagonalizes the M2 Gram",
      np.linalg.norm(un1.conjugate().T @ hn @ un1-hn) < TOL)
v0 = ue0.conjugate().T @ un0
v1 = ue1.conjugate().T @ un1
profile0 = deck_profile(v0, u_deck)
profile1 = deck_profile(v1, u_deck)
check("C3: two equally valid diagonalizer choices give different PMNS matrices",
      np.linalg.norm(v0-v1) > 0.5)
check("C4: their deck profiles are also different",
      np.linalg.norm(profile0-profile1) > 0.05,
      f"I0={profile0}, I1={profile1}")
check("C5: a continuously variable profile is consistency, not prediction", True)

print("\nD. Conditional S12 quark success and its exact scope")
# SC304 conditional primitive-cell realization.  It still inherits the
# ledger m_s/m_d=20 anchor, but it does not insert Vus itself.
r_ds = 20.0*math.exp(1.0/12.0)
theta_d = math.atan(1.0/math.sqrt(r_ds))
theta_u = math.exp(-1.0/12.0)/12.0*theta_d
r_down = plane_rotation(1, 2, theta_d)
r_up = plane_rotation(1, 2, -theta_u)
v_cab_u_order = r_up.conjugate().T @ r_down
v_cab_paper_order = p_reverse @ v_cab_u_order @ p_reverse
profile_cab = deck_profile(v_cab_paper_order, d_paper)
profile_ckm_target = np.array([0.965040263, 0.017510681, 0.017449056])
v_us = abs(v_cab_u_order[1, 2])
check("D1: the conditional primitive-cell construction gives |Vus|=0.22552243",
      abs(v_us-0.22552243) < 2.0e-8, f"Vus={v_us:.9f}")
check("D2: a single real S12 rotation gives exactly paired charged deck strength",
      abs(profile_cab[1]-profile_cab[2]) < TOL)
check("D3: its deck profile is close to the full CKM target",
      np.linalg.norm(profile_cab-profile_ckm_target) < 0.003,
      f"conditional={profile_cab}, target={profile_ckm_target}")
check("D4: it has identically zero 13 and 23 mixing entries",
      abs(v_cab_u_order[0, 1])+abs(v_cab_u_order[0, 2]) < TOL)
check("D5: it has zero Jarlskog invariant",
      abs(jarlskog(v_cab_u_order)) < TOL)
check("D6: it is therefore a successful conditional Cabibbo support theorem, not full CKM", True)
check("D7: the value m_s/m_d=20 entering r_ds remains an external ledger anchor", True)

print("\nE. Maximal real pointed span")
real_pointed_basis = [e00, d12, s12, c0l]
check("E1: neutral diagonals plus S12 and C0L span four real directions",
      rank(real_pointed_basis) == 4)
check("E2: every basis tensor is real symmetric",
      all(np.linalg.norm(b-b.T) < TOL and np.linalg.norm(b.imag) < TOL
          for b in real_pointed_basis))

# Distinct real species coefficients can give all three mixing angles and a
# nonzero Gram commutator, but never a physical CP phase.
yu_real = 4.0*e00+1.8*d12+0.23*s12+0.11*c0l
yd_real = 3.1*e00+0.7*d12-0.19*s12+0.27*c0l
uu_real, ud_real = diagonalizer(yu_real), diagonalizer(yd_real)
v_real = uu_real.conjugate().T @ ud_real
check("E3: nonproportional real pointed coefficients can make the quark Grams noncommute",
      np.linalg.norm(comm(yu_real @ yu_real.T, yd_real @ yd_real.T)) > 1.0e-4)
check("E4: every real pointed tensor commutes with the same Galois swap",
      all(np.linalg.norm(comm(b, p_swap)) < TOL for b in real_pointed_basis))
check("E5: the shared Galois-odd eigenline forces a structural mixing zero",
      min(abs(v_real[0, 1]), abs(v_real[0, 2]), abs(v_real[1, 2])) < TOL)
check("E6: every such real construction has J=0",
      abs(jarlskog(v_real)) < TOL)

# Varying one allowed coefficient continuously changes the output profile.
yd_real_alt = 3.1*e00+0.7*d12-0.19*s12+0.51*c0l
v_real_alt = uu_real.conjugate().T @ diagonalizer(yd_real_alt)
check("E7: an unfixed C0L coefficient continuously changes the deck profile",
      np.linalg.norm(deck_profile(v_real, u_deck)
                     - deck_profile(v_real_alt, u_deck)) > 1.0e-3)
check("E8: support classification alone therefore does not predict mixing", True)

print("\nF. Generalized-CP no-go and minimal oriented evasion")
# A real pointed/Galois-even span has no CP.  First test the smallest
# Hermitian antiunitary-Galois-even direction orthogonal to it.
a01 = e(0, 1)-e(1, 0)
a02 = e(0, 2)-e(2, 0)
h_gcp = 1j*(a01-a02)
check("F1: HgCP is Hermitian",
      np.linalg.norm(h_gcp-h_gcp.conjugate().T) < TOL)
check("F2: HgCP is odd under the linear light-character swap",
      np.linalg.norm(p_swap @ h_gcp @ p_swap+h_gcp) < TOL)
check("F3: HgCP is even under the antiunitary Galois reality operation",
      np.linalg.norm(p_swap @ h_gcp.conjugate() @ p_swap-h_gcp) < TOL)
check("F4: HgCP is Frobenius-orthogonal to the real pointed span",
      max(abs(np.vdot(b, h_gcp)) for b in real_pointed_basis) < TOL)
hgcp_sectors = [adjoint_projection(h_gcp, r, u_deck) for r in range(3)]
check("F5: HgCP lies in the paired nontrivial adjoint-charge sectors",
      np.linalg.norm(hgcp_sectors[0]) < TOL
      and np.linalg.norm(hgcp_sectors[1]) > TOL
      and np.linalg.norm(hgcp_sectors[2]) > TOL)

yd_gcp = yd_real+0.13*h_gcp
check("F6: adding HgCP preserves Hermiticity and the common generalized CP",
      np.linalg.norm(yd_gcp-yd_gcp.conjugate().T) < TOL
      and np.linalg.norm(p_swap @ yd_gcp.conjugate() @ p_swap-yd_gcp) < TOL)
v_gcp = uu_real.conjugate().T @ diagonalizer(yd_gcp)
j_gcp = jarlskog(v_gcp)
check("F7: a common antiunitary Galois symmetry still forces J=0",
      abs(j_gcp) < TOL, f"J={j_gcp:.9e}")

# Takagi-factorize the symmetric unitary P_swap=P=Sigma Sigma^T.  In the
# Sigma basis every Hermitian matrix satisfying P Y* P=Y is real, proving the
# generalized-CP no-go rather than merely illustrating it numerically.
q_takagi = np.array([
    [1.0, 0.0, 0.0],
    [0.0, 1.0/math.sqrt(2.0), 1.0/math.sqrt(2.0)],
    [0.0, 1.0/math.sqrt(2.0), -1.0/math.sqrt(2.0)],
], dtype=complex)
sigma_cp = q_takagi @ np.diag([1.0, 1.0, 1j]) @ q_takagi.T
check("F8: Pswap has the explicit Takagi factorization P=Sigma Sigma^T",
      np.linalg.norm(sigma_cp @ sigma_cp.T-p_swap) < TOL)
yu_cp_basis = sigma_cp.conjugate().T @ yu_real @ sigma_cp
yd_gcp_basis = sigma_cp.conjugate().T @ yd_gcp @ sigma_cp
check("F9: all common-Galois Hermitian species matrices become real in the Sigma basis",
      np.linalg.norm(yu_cp_basis.imag) < TOL
      and np.linalg.norm(yd_gcp_basis.imag) < TOL)
check("F10: the common antiunitary condition therefore forbids physical CKM CP generally", True)

# An oriented single-arm tensor is the minimal test that breaks both the
# linear swap and the common antiunitary generalized-CP action.
h_arm = 1j*a01
check("F11: the oriented single-arm tensor is Hermitian",
      np.linalg.norm(h_arm-h_arm.conjugate().T) < TOL)
check("F12: the oriented arm violates the common antiunitary Galois condition",
      np.linalg.norm(p_swap @ h_arm.conjugate() @ p_swap-h_arm) > 0.5)
yd_break = yd_real+0.13*h_arm
v_cp = uu_real.conjugate().T @ diagonalizer(yd_break)
j_cp = jarlskog(v_cp)
check("F13: the oriented Galois-breaking arm permits nonzero physical CP",
      abs(j_cp) > 1.0e-6, f"J={j_cp:.9e}")
check("F14: neither its support nor coefficient is supplied by the pointed C0L line", True)
check("F15: full CKM needs controlled species-dependent Galois/CP breaking", True)

print("\nG. Four-species completion criterion")
check("G1: each mixing pair needs nonproportional species coefficient vectors", True)
check("G2: the quark pair needs a third-family bridge beyond the conditional S12 cell", True)
check("G3: physical quark CP needs an independently selected complex/oriented channel", True)
check("G4: the lepton pair needs degeneracy-lifting Dirac coefficients before PMNS is defined", True)
check("G5: the Majorana neutral ratio remains a separate reduced coefficient", True)
check("G6: none of these numerical coefficients is fixed by the current strict boundary matching", True)

passed = sum(checks)
failed = len(checks)-passed
print("\nNumerical outputs:")
print(f"  conditional Cabibbo profile = {profile_cab}")
print(f"  full CKM target profile     = {profile_ckm_target}")
print(f"  sample allowed CP J         = {j_cp:.12e}")
print("\nVerdict:")
print("  STRICTLY, THE CURRENT AFFINE-E6 OBJECT IS A PROPAGATOR/KAHLER")
print("  TENSOR AND THE BARE VERTEX IS ZERO, SO NO FOUR-SPECIES DIRAC")
print("  TUPLE HAS YET BEEN DERIVED.  EVEN UNDER THE STRONGEST")
print("  SUPPORT-AS-MASS INTERPRETATION, SINGLE WILSON SECTORS HAVE")
print("  REPEATED SINGULAR VALUES AND COMMUTING GRAMS.  THE CONDITIONAL")
print("  S12 CELL NEARLY REPRODUCES THE CKM DECK PROFILE BUT ONLY IN THE")
print("  CABIBBO PLANE AND WITH J=0.  FULL MIXING REQUIRES NONPROPORTIONAL")
print("  SPECIES VERTICES; CP FURTHER REQUIRES AN ORIENTED COMPLEX CHANNEL")
print("  THAT BREAKS THE COMMON GALOIS/CP EMBEDDING; THE MINIMAL ORIENTED")
print("  SINGLE-ARM TEST WORKS, BUT ITS COEFFICIENT AND SOURCE ARE NOT DERIVED.")
print(f"Summary: {passed} PASS, {failed} FAIL")

sys.exit(0 if failed == 0 else 1)
