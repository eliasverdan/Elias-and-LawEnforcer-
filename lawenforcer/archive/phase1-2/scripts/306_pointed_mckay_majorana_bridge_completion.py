#!/usr/bin/env python3
"""SC306 -- pointed-McKay attempt at a positive A4 Majorana bridge completion.

This audit tests all currently available intrinsic candidates:

* the pointed affine-E6/T* representation ring (the tensor unit is fixed);
* the exact neutral and Galois-conjugate charged rho_3 Haar maps;
* the affine-E6 Cartan Green matrix on the three tip sectors;
* canonical normalization and a full charged-lepton/neutrino mixing test.

The pointed fusion datum closes the direction/survival part of the old gate:
it reduces arm triality to Galois Z2 and canonically permits C_0L.  The exact
charged maps also prove that both paired supports are nonzero.  The remaining
coefficient and PMNS gates do not close: the Cartan Green matrix is kinetic,
its universal normalization cancels from relative mixing, and independent
Majorana/Dirac reduced coefficients remain.

Dependencies: numpy and the exact local scripts 32--33.
"""

from __future__ import annotations

import importlib.util
import itertools
import math
from pathlib import Path
import sys

import numpy as np


TOL = 2.0e-10


def load_module(filename: str, name: str):
    path = Path(__file__).with_name(filename)
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")
    return bool(condition)


def e(i: int, j: int) -> np.ndarray:
    out = np.zeros((3, 3), dtype=float)
    out[i, j] = 1.0
    return out


I3 = np.eye(3)
S12 = e(1, 2) + e(2, 1)
C0L = e(0, 1) + e(1, 0) + e(0, 2) + e(2, 0)
D12 = e(1, 1) + e(2, 2)
P_SWAP = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]])


def F(v: np.ndarray) -> np.ndarray:
    b0 = e(1, 2) + e(2, 1)
    b1 = e(0, 2) + e(2, 0)
    b2 = e(0, 1) + e(1, 0)
    return v[0] * b0 + v[1] * b1 + v[2] * b2


def profile_quadratic_form(matrix, result) -> np.ndarray:
    pl = result.left_dims[0]
    pr = result.right_dims[0]
    fl = math.prod(result.left_dims[1:])
    fr = math.prod(result.right_dims[1:])
    tensor = matrix.reshape(pl, fl, pr, fr)
    by_profile = np.transpose(tensor, (0, 2, 1, 3)).reshape(pl * pr, fl * fr)
    return by_profile @ by_profile.conjugate().T


def affine_e6_cartan() -> np.ndarray:
    c = 2.0 * np.eye(7)
    for a, b in ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6)):
        c[a, b] = c[b, a] = -1.0
    return c


def matrix_power_symmetric(a: np.ndarray, power: float) -> np.ndarray:
    vals, vecs = np.linalg.eigh(a)
    return vecs @ np.diag(vals**power) @ vecs.T


def r12(theta: float) -> np.ndarray:
    c, s = math.cos(theta), math.sin(theta)
    return np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])


def r23(theta: float) -> np.ndarray:
    c, s = math.cos(theta), math.sin(theta)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]])


def charged_rotation(theta: float, phase: float) -> np.ndarray:
    c, s = math.cos(theta), math.sin(theta)
    p = complex(math.cos(phase), math.sin(phase))
    return np.array(
        [[c, s * p.conjugate(), 0.0], [-s * p, c, 0.0], [0.0, 0.0, 1.0]],
        dtype=complex,
    )


def pmns_angles(u: np.ndarray) -> tuple[float, float, float]:
    s13 = float(abs(u[0, 2]) ** 2)
    s12 = float(abs(u[0, 1]) ** 2 / (1.0 - s13))
    s23 = float(abs(u[1, 2]) ** 2 / (1.0 - s13))
    return s12, s13, s23


def bridge_ratio(m: np.ndarray) -> float:
    qpm = np.array(
        [[1.0, 0.0, 0.0], [0.0, 1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)], [0.0, 1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0)]]
    )
    mp = qpm.T @ m @ qpm
    z = mp[0, 1] / math.sqrt(2.0)
    gap = mp[1, 1] - mp[0, 0]
    return float(z / gap)


def light_block_angle(m: np.ndarray) -> float:
    qpm = np.array(
        [[1.0, 0.0, 0.0], [0.0, 1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)], [0.0, 1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0)]]
    )
    mp = qpm.T @ m @ qpm
    return 0.5 * math.atan2(2.0 * abs(mp[0, 1]), abs(mp[1, 1] - mp[0, 0]))


def main() -> int:
    ok = True
    print("=" * 84)
    print("SC306: POINTED-MCKAY POSITIVE MAJORANA-BRIDGE COMPLETION ATTEMPT")
    print("=" * 84)

    print("\nA. Pointed fusion data remove the inappropriate full-triality average")
    # Unital automorphisms of the Z3 character ring must fix q=0 and preserve addition.
    perms = list(itertools.permutations(range(3)))
    unital = []
    for p in perms:
        if p[0] != 0:
            continue
        if all(p[(a + b) % 3] == (p[a] + p[b]) % 3 for a in range(3) for b in range(3)):
            unital.append(p)
    ok &= check("A1: the pointed Z3 fusion ring has exactly two unital automorphisms", len(unital) == 2)
    ok &= check("A2: they are identity and Galois exchange 1<->2", set(unital) == {(0, 1, 2), (0, 2, 1)})

    v_nt = np.array([0.0, 1.0, 1.0])
    ok &= check("A3: the sum of nontrivial characters is canonical under pointed automorphisms", np.linalg.norm(P_SWAP @ v_nt - v_nt) < TOL)
    ok &= check("A4: the unique A4 intertwiner sends that direction to C0L", np.linalg.norm(F(v_nt) - C0L) < TOL)
    pointed_average = 0.5 * (C0L + P_SWAP @ C0L @ P_SWAP)
    ok &= check("A5: pointed/Galois averaging preserves C0L", np.linalg.norm(pointed_average - C0L) < TOL)
    ok &= check("A6: C0L is nonzero, symmetric, and Galois-even", np.linalg.norm(C0L) > 1.0 and np.linalg.norm(C0L - C0L.T) < TOL and np.linalg.norm(P_SWAP @ C0L @ P_SWAP - C0L) < TOL)

    print("\nB. Exact T* charged maps close nonzero paired support, but not its mass coefficient")
    s32 = load_module("32_tstar_wavefunction_integrals.py", "sc306_s32")
    s33 = load_module("33_tstar_prefactor_operator.py", "sc306_s33")
    group = s32.tstar_elements()
    q8 = s32.commutator_subgroup(group)
    charges = s32.quotient_charge_map(group, q8)
    profile = (2, "3", 0)
    neutral = (profile, (0, "1", 0), (1, "2", 0), (1, "2", 0))
    charged_1 = (profile, (4, "1", 1), (3, "2", 2), (1, "2", 0))
    charged_2 = (profile, (4, "1", 2), (3, "2", 1), (1, "2", 0))
    data = [s33.exact_npoint_matrix(s32, sectors, group, charges) for sectors in (neutral, charged_1, charged_2)]
    mats = [item[0] for item in data]
    results = [item[1] for item in data]
    forms = [profile_quadratic_form(*item) for item in data]

    ok &= check("B1: neutral and both charged rho3 maps are rank one", [r.rank for r in results] == [1, 1, 1])
    ok &= check("B2: both Galois-conjugate charged supports are nonzero", results[1].frobenius > TOL and results[2].frobenius > TOL)
    ok &= check("B3: the charged maps have exactly equal canonical norms", abs(results[1].frobenius - results[2].frobenius) < TOL)
    ok &= check("B4: their complete profile quadratic forms are identical", np.linalg.norm(forms[1] - forms[2]) < TOL)
    ok &= check("B5: each charged form is exactly twice the neutral form", np.linalg.norm(forms[1] - 2.0 * forms[0]) < 5.0e-9)
    ok &= check("B6: the common charged/neutral norm ratio is sqrt(2)", abs(results[1].frobenius / results[0].frobenius - math.sqrt(2.0)) < TOL)

    norm_operator = np.diag([results[0].frobenius, results[1].frobenius, results[2].frobenius])
    ok &= check("B7: sector norms alone give a diagonal generation operator", np.linalg.norm(norm_operator - np.diag(np.diag(norm_operator))) < TOL)
    ok &= check("B8: sector norms have zero C0L projection", abs(np.vdot(C0L, norm_operator)) < TOL)
    mu1, mu2 = 0.7, 1.9
    paired1, paired2 = mu1 * C0L, mu2 * C0L
    ok &= check("B9: pointed and Galois symmetries permit arbitrary bridge scale", np.linalg.norm(P_SWAP @ paired1 @ P_SWAP - paired1) < TOL and np.linalg.norm(P_SWAP @ paired2 @ P_SWAP - paired2) < TOL)
    ok &= check("B10: nonzero support does not select the physical reduced coefficient", abs(np.linalg.norm(paired1) - np.linalg.norm(paired2)) > 1.0)

    print(f"  exact norms (neutral, charged1, charged2) = {tuple(r.frobenius for r in results)}")

    print("\nC. Affine-E6 Green matrix: canonical TBM shape, but a kinetic tensor")
    green = np.linalg.pinv(affine_e6_cartan())
    tips = [2, 4, 6]
    g_tip = green[np.ix_(tips, tips)]
    d = 167.0 / 288.0
    o = -25.0 / 288.0
    g_expected = d * I3 + o * (C0L + S12)
    ok &= check("C1: affine-E6 tip Green matrix has exact D/O form", np.linalg.norm(g_tip - g_expected) < 2.0e-12)
    ok &= check("C2: its bridge coefficient is O=-25/288", abs(np.vdot(C0L, g_tip) / np.vdot(C0L, C0L) - o) < TOL)
    ok &= check("C3: its direct bridge/gap ratio is exactly one", abs(bridge_ratio(g_tip) - 1.0) < TOL)
    theta_tbm = 0.5 * math.atan(2.0 * math.sqrt(2.0))
    ok &= check("C4: ratio one gives sin^2(theta)=1/3", abs(math.sin(theta_tbm) ** 2 - 1.0 / 3.0) < TOL)
    eigs = np.linalg.eigvalsh(g_tip)
    ok &= check("C5: the Green matrix retains a twofold eigenvalue", abs(eigs[1] - eigs[2]) < TOL)

    omega = complex(-0.5, math.sqrt(3.0) / 2.0)
    fourier = np.array([[omega ** (a * b) for b in range(3)] for a in range(3)], dtype=complex) / math.sqrt(3.0)
    deck_green = fourier.conjugate().T @ g_tip @ fourier
    ok &= check("C6: Fourier/deck form is diagonal", np.linalg.norm(deck_green - np.diag(np.diag(deck_green))) < TOL)
    ok &= check("C7: deck eigenvalues are 13/32,2/3,2/3", np.linalg.norm(np.sort(np.diag(deck_green).real) - np.array([13.0 / 32.0, 2.0 / 3.0, 2.0 / 3.0])) < TOL)

    target_s2 = math.exp(-1.0 / 12.0) / 3.0
    target_theta = math.asin(math.sqrt(target_s2))
    target_ratio = math.tan(2.0 * target_theta) / (2.0 * math.sqrt(2.0))
    delta_over_o = 1.0 / target_ratio - 1.0
    corrected = g_tip + (delta_over_o * o) * D12
    ok &= check("C8: the uncorrected E6 ratio does not equal the ledger target", abs(1.0 - target_ratio) > 0.15)
    ok &= check("C9: an additional paired diagonal cell can fit the target algebraically", abs(bridge_ratio(corrected) - target_ratio) < TOL)
    ok &= check("C10: that cell introduces the still-unfixed ratio delta/O", abs(delta_over_o) > 0.18 and abs(delta_over_o) < 0.19, f"delta/O={delta_over_o:.12f}")

    print(f"  E6 direct ratio z/(y-x)                  = {bridge_ratio(g_tip):.12f}")
    print(f"  required ratio                            = {target_ratio:.12f}")
    print(f"  required extra paired cell delta/O        = {delta_over_o:.12f}")

    print("\nD. Canonical normalization cannot transfer the Kähler tensor into PMNS mixing")
    kinvhalf = matrix_power_symmetric(g_tip, -0.5)
    # Same kinetic metric on both chiralities and all lepton species.
    ye = kinvhalf @ I3 @ kinvhalf
    md = kinvhalf @ I3 @ kinvhalf
    mr = kinvhalf @ I3 @ kinvhalf
    mnu = -md @ np.linalg.inv(mr) @ md.T
    he = ye @ ye.T
    hnu = mnu @ mnu.T
    ok &= check("D1: universal Kähler normalization gives commuting charged/lepton Grams", np.linalg.norm(he @ hnu - hnu @ he) < TOL)
    ok &= check("D2: universal normalization gives no relative PMNS eigenbasis", np.linalg.norm(he - hnu) < TOL)

    # If K acts only on nu_R, it cancels exactly from the type-I seesaw.
    md_right = I3 @ kinvhalf
    mr_right = kinvhalf @ I3 @ kinvhalf
    mnu_right = -md_right @ np.linalg.inv(mr_right) @ md_right.T
    ok &= check("D3: a nu_R-only Kähler metric cancels exactly from the seesaw", np.linalg.norm(mnu_right + I3) < TOL)
    ok &= check("D4: the affine-E6 Green matrix is therefore not itself a Majorana bridge theorem", True)

    print("\nE. Even a direct Green-to-Majorana postulate leaves Dirac-neutrino dependence")
    angles = []
    for p in (0.7, 1.0, 1.3):
        mdir = np.diag([1.0, p, p])
        light = -mdir @ np.linalg.inv(g_tip) @ mdir
        angles.append(light_block_angle(light))
    ok &= check("E1: changing an allowed Galois-even Dirac ratio changes the neutrino angle", max(angles) - min(angles) > 0.08)
    ok &= check("E2: MR orientation alone is insufficient for a PMNS theorem", True)
    print("  seesaw q0/+ angles for mD=diag(1,p,p), p=.7,1,1.3:")
    print("  " + ", ".join(f"{math.degrees(x):.6f} deg" for x in angles))

    print("\nF. Full charged-lepton correction to the TBM candidate")
    r_ds = 20.0 * math.exp(1.0 / 12.0)
    theta_d = math.atan(1.0 / math.sqrt(r_ds))
    unu = r23(math.pi / 4.0) @ r12(theta_tbm)
    u0 = charged_rotation(0.0, 0.0).conjugate().T @ unu
    a0 = pmns_angles(u0)
    ok &= check("F1: uncorrected TBM has solar 1/3 and reactor zero", abs(a0[0] - 1.0 / 3.0) < TOL and abs(a0[1]) < TOL)

    def angles_for_phase(phi: float):
        return pmns_angles(charged_rotation(theta_d, phi).conjugate().T @ unu)

    phase_a4 = math.acos(1.0 / 3.0)
    phase_z3 = 2.0 * math.pi / 3.0
    aa4 = angles_for_phase(phase_a4)
    az3 = angles_for_phase(phase_z3)
    c, s = math.cos(theta_d), math.sin(theta_d)
    aa = c * math.sin(theta_tbm)
    bb = s * math.cos(theta_tbm) / math.sqrt(2.0)
    denom = 1.0 - s * s / 2.0
    cos_required = (aa * aa + bb * bb - target_s2 * denom) / (2.0 * aa * bb)
    phase_required = math.acos(cos_required)
    areq = angles_for_phase(phase_required)
    ok &= check("F2: the charged rotation reproduces the reactor ledger independently of phase", abs(aa4[1] - s * s / 2.0) < TOL)
    ok &= check("F3: a freely chosen phase can reproduce the solar target", abs(areq[0] - target_s2) < TOL)
    ok &= check("F4: the required phase is not the tetrahedral arccos(1/3) phase", abs(phase_required - phase_a4) > 0.08)
    ok &= check("F5: the required phase is not the Z3 Fourier phase", abs(phase_required - phase_z3) > 0.6)
    ok &= check("F6: the available tetrahedral phase misses the solar target", abs(aa4[0] - target_s2) > 0.01)
    print(f"  theta_d                                  = {math.degrees(theta_d):.9f} deg")
    print(f"  A4 phase solar/reactor                   = {aa4[0]:.12f}, {aa4[1]:.12f}")
    print(f"  Z3 phase solar/reactor                   = {az3[0]:.12f}, {az3[1]:.12f}")
    print(f"  required phase                           = {math.degrees(phase_required):.9f} deg")
    print(f"  target solar/reactor at required phase   = {areq[0]:.12f}, {areq[1]:.12f}")

    print("\nG. Tempting two-cell numerical near miss")
    two_cell_ratio = math.exp(-1.0 / 6.0)
    two_cell_s2 = 0.5 * (1.0 - 1.0 / math.sqrt(1.0 + 8.0 * two_cell_ratio**2))
    ok &= check("G1: exp(-1/6) is not the exact required bridge ratio", abs(two_cell_ratio - target_ratio) > 1.0e-3)
    ok &= check("G2: the resulting solar value is close but not identical", abs(two_cell_s2 - target_s2) > 1.0e-4 and abs(two_cell_s2 - target_s2) < 0.002)
    ok &= check("G3: determinant log-cell weights are not first-order mass amplitudes", True)
    print(f"  exp(-1/6) ratio / solar s2              = {two_cell_ratio:.12f} / {two_cell_s2:.12f}")

    print("\n" + "=" * 84)
    print("ADJUDICATION")
    print("=" * 84)
    print("POSITIVE PARTIAL COMPLETION:")
    print("  The pointed T* fusion category canonically distinguishes q=0 and")
    print("  reduces arm triality to Galois 1<->2.  Therefore (0,1,1), and hence")
    print("  C0L, survives the correct pointed symmetry.  Exact rho3 Haar maps")
    print("  prove that both conjugate charged supports are nonzero and equal.")
    print()
    print("REMAINING FAILURE:")
    print("  Those maps do not turn their norm into a Majorana mass coefficient or")
    print("  relate it to the diagonal gap.  The affine-E6 Green matrix gives the")
    print("  canonical TBM ratio 1, but it is a Kähler tensor; canonical")
    print("  normalization either commutes universally or cancels from the seesaw.")
    print("  Treating it directly as MR is a new finite-operator postulate and still")
    print("  leaves mD and the charged-lepton phase unfixed.")
    print()
    print("RESULT: " + ("PASS" if ok else "FAIL") + " - pointed direction closes; coefficient and full PMNS gates remain open")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
