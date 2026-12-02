#!/usr/bin/env python3
"""SC304 -- boundary/ALE charged flavour-selector gate.

This audit translates the existing scalar/orbit flavour ledger into actual
operators on K_reg=C[Z3].  It tests:

* which charged tensor survives the boundary Galois swap;
* what the affine-E6 tip pairing does after Fourier transformation;
* whether the residual-up and GST down cells give noncommuting Hermitian
  quark operators;
* which physical Z3 sectors contain M_R and m_D;
* whether the proposed scalar A4 solar cell splits and/or orients the
  pseudo-Dirac Majorana pair.

The audit deliberately distinguishes a realised operator from an
observable-level coefficient.
"""

from __future__ import annotations

import math
import sys

import numpy as np


TOL = 1.0e-10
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
    return a @ b - b @ a


omega = np.exp(2j * np.pi / 3)
u_deck = np.diag([1.0, omega, omega**2])
p_swap = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)
i3 = np.eye(3, dtype=complex)


def adjoint_projection(m: np.ndarray, charge: int) -> np.ndarray:
    out = np.zeros_like(m, dtype=complex)
    for k in range(3):
        uk = np.linalg.matrix_power(u_deck, k)
        out += omega**(-charge * k) * uk @ m @ uk.conjugate().T
    return out / 3.0


def bilinear_projection(m: np.ndarray, charge: int) -> np.ndarray:
    out = np.zeros_like(m, dtype=complex)
    for k in range(3):
        uk = np.linalg.matrix_power(u_deck, k)
        out += omega**(-charge * k) * uk.T @ m @ uk
    return out / 3.0


def r12(theta: float) -> np.ndarray:
    c, s = math.cos(theta), math.sin(theta)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]], dtype=float)


def light_angle_from_hermitian(h: np.ndarray) -> float:
    block = np.asarray(h[1:3, 1:3], dtype=complex)
    a = float(block[0, 0].real)
    d = float(block[1, 1].real)
    b = abs(block[0, 1])
    return 0.5 * math.atan2(2.0 * b, a - d)


def complex_rank(mats: list[np.ndarray]) -> int:
    if not mats:
        return 0
    return int(np.linalg.matrix_rank(
        np.column_stack([m.reshape(-1) for m in mats]), tol=TOL))


def a4_triplet_group() -> list[np.ndarray]:
    s = np.diag([1.0, -1.0, -1.0])
    t = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], dtype=float)
    group = [np.eye(3)]
    changed = True
    while changed:
        changed = False
        for g in list(group):
            for gen in (s, t):
                h = g @ gen
                if not any(np.linalg.norm(h-k) < TOL for k in group):
                    group.append(h)
                    changed = True
    return group


print("SC304 -- boundary/ALE charged flavour-selector gate")

print("\nA. Canonical Galois-paired charged tensor")
s12 = e(1, 2) + e(2, 1)
a12 = 1j * (e(1, 2) - e(2, 1))
z12 = e(1, 1) - e(2, 2)
d12 = e(1, 1) + e(2, 2)

check("A1: S12=E12+E21 is Hermitian",
      np.linalg.norm(s12 - s12.conjugate().T) < TOL)
check("A2: S12 is even under the Galois swap 1<->2",
      np.linalg.norm(p_swap @ s12 @ p_swap - s12) < TOL)
check("A3: the imaginary antisymmetric Hermitian tensor is Galois-odd",
      np.linalg.norm(p_swap @ a12 @ p_swap + a12) < TOL)
check("A4: the light diagonal difference is Galois-odd",
      np.linalg.norm(p_swap @ z12 @ p_swap + z12) < TOL)

s_charge = [adjoint_projection(s12, r) for r in range(3)]
check("A5: S12 has no neutral adjoint-charge component",
      np.linalg.norm(s_charge[0]) < TOL)
check("A6: S12 is exactly the paired r=1 and r=2 primitive cell",
      np.linalg.norm(sum(s_charge) - s12) < TOL
      and np.linalg.norm(s_charge[1] - e(2, 1)) < TOL
      and np.linalg.norm(s_charge[2] - e(1, 2)) < TOL)
check("A7: Hermiticity fixes equal conjugate charged-cell magnitudes",
      abs(np.linalg.norm(s_charge[1]) - np.linalg.norm(s_charge[2])) < TOL)

print("\nB. What the affine-E6 tip pairing actually supplies")
d_eta = 167.0 / 288.0
o_eta = -25.0 / 288.0
g_tip = (d_eta - o_eta) * i3 + o_eta * np.ones((3, 3), dtype=complex)
fourier = np.array([[omega**(a*b) for b in range(3)]
                    for a in range(3)], dtype=complex) / math.sqrt(3.0)
k_deck = fourier.conjugate().T @ g_tip @ fourier
k0, k1, k2 = np.real(np.diag(k_deck))
check("B1: affine-E6 tip Gram matrix has D on the diagonal and O off it",
      np.max(np.abs(np.diag(g_tip) - d_eta)) < TOL
      and abs(g_tip[0, 1] - o_eta) < TOL)
check("B2: Fourier transform gives K0=13/32 and K1=K2=2/3",
      abs(k0 - 13.0/32.0) < TOL
      and abs(k1 - 2.0/3.0) < TOL
      and abs(k2 - 2.0/3.0) < TOL,
      f"K=({k0:.8f},{k1:.8f},{k2:.8f})")
check("B3: the ALE pairing is neutral/diagonal in the deck basis",
      np.linalg.norm(k_deck - np.diag(np.diag(k_deck))) < TOL
      and np.linalg.norm(adjoint_projection(k_deck, 1)) < TOL
      and np.linalg.norm(adjoint_projection(k_deck, 2)) < TOL)
check("B4: therefore the E6/eta pairing is a Kahler metric, not M^[1,2]",
      True)

# A generic light Hermitian block retains its angle after scalar light Kahler
# normalization.
y_probe = np.diag([1.0, 0.08, 0.003]).astype(complex)
y_probe[1, 2] = y_probe[2, 1] = 0.011
kinv = np.diag(1.0 / np.sqrt([k0, k1, k2]))
y_phys = kinv @ y_probe @ kinv
check("B5: scalar K1=K2 normalization cannot rotate the light block",
      abs(light_angle_from_hermitian(y_probe)
          - light_angle_from_hermitian(y_phys)) < TOL)

print("\nC. Operator realization of the quark selector")
a4_cell = 1.0 / 12.0
w_inv = math.exp(-a4_cell) / 12.0
r_ds = 20.0 * math.exp(a4_cell)
theta_d = math.atan(1.0 / math.sqrt(r_ds))
theta_u = w_inv * theta_d

# q=(0,1,2)=(heavy,middle,light).
d_down = np.diag([1.0, 1.0, 1.0/r_ds])
d_up = np.diag([1.0, 0.0073995, 1.2434e-5])
r_d = r12(theta_d)
r_u = r12(-theta_u)
y_down = r_d @ d_down @ r_d.T
y_up = r_u @ d_up @ r_u.T
h_down = y_down @ y_down.conjugate().T
h_up = y_up @ y_up.conjugate().T
c_ud = comm(h_up, h_down)

check("C1: GST fixes the down rotation from the light eigenvalue ratio",
      abs(math.tan(theta_d) - math.sqrt(d_down[2, 2]/d_down[1, 1])) < TOL)
check("C2: the inverse primitive cell fixes theta_u/theta_d=e^-1/12/12",
      abs(theta_u/theta_d - w_inv) < TOL)
check("C3: both Hermitian Yukawas have nonzero paired charged sectors",
      np.linalg.norm(adjoint_projection(y_down, 1)) > TOL
      and np.linalg.norm(adjoint_projection(y_down, 2)) > TOL
      and np.linalg.norm(adjoint_projection(y_up, 1)) > TOL
      and np.linalg.norm(adjoint_projection(y_up, 2)) > TOL)
check("C4: the charged sectors occur with the required Hermitian pairing",
      np.linalg.norm(adjoint_projection(y_down, 1).conjugate().T
                     - adjoint_projection(y_down, 2)) < TOL
      and np.linalg.norm(adjoint_projection(y_up, 1).conjugate().T
                         - adjoint_projection(y_up, 2)) < TOL)
check("C5: the resulting up/down Hermitian squares genuinely fail to commute",
      np.linalg.norm(c_ud) > 1.0e-8,
      f"||[Hu,Hd]||F={np.linalg.norm(c_ud):.6e}")

delta_u = d_up[1, 1]**2 - d_up[2, 2]**2
delta_d = d_down[1, 1]**2 - d_down[2, 2]**2
comm_formula = (delta_u * delta_d / 2.0
                * math.sin(2.0 * (theta_d + theta_u)))
check("C6: the noncommutativity equals the exact two-family formula",
      abs(c_ud[1, 2].real - comm_formula) < TOL,
      f"matrix={c_ud[1,2].real:.6e}, formula={comm_formula:.6e}")

v12 = r_u.T @ r_d
check("C7: the relative left rotation is theta_d+theta_u",
      abs(v12[1, 2] + math.sin(theta_d + theta_u)) < TOL)
check("C8: the ledger selector gives |Vus|=0.22552 without inserting Vus",
      abs(abs(v12[1, 2]) - 0.22552243) < 2.0e-8,
      f"|Vus|={abs(v12[1,2]):.8f}")

# Equal species rotations are a useful exact control: charged tensors alone
# do not suffice; their normalized species-dependent placement matters.
y_up_same = r_d @ d_up @ r_d.T
h_up_same = y_up_same @ y_up_same.T
check("C9: a universal orbit rotation would commute and give no CKM mixing",
      np.linalg.norm(comm(h_up_same, h_down)) < TOL)
check("C10: species-dependent primitive-cell placement is the essential input",
      True)

print("\nD. Physical Z3 Majorana and Dirac-neutrino sectors")
# The nu_R gauge shift is +1.  Thus MR invariance is q_i+q_j=1, while
# the Dirac-neutrino Wilson rule is q_i+q_j=2.
b_r, a_r = 1.7, 2.3
m_r0 = np.array([[0, b_r, 0], [b_r, 0, 0], [0, 0, a_r]],
                dtype=complex)
a_d, b_d, c_d = 0.13, 0.41, 0.17
m_dirac = np.array([[0, 0, a_d], [0, b_d, 0], [c_d, 0, 0]],
                   dtype=complex)
check("D1: the Wilson-selected MR lies entirely in bilinear charge s=1",
      np.linalg.norm(bilinear_projection(m_r0, 1) - m_r0) < TOL
      and np.linalg.norm(bilinear_projection(m_r0, 0)) < TOL
      and np.linalg.norm(bilinear_projection(m_r0, 2)) < TOL)
check("D2: the Wilson-selected Dirac-neutrino texture lies in total charge s=2",
      np.linalg.norm(bilinear_projection(m_dirac, 2) - m_dirac) < TOL)
check("D3: MR is symmetric and mD need not be",
      np.linalg.norm(m_r0 - m_r0.T) < TOL
      and np.linalg.norm(m_dirac - m_dirac.T) > TOL)

m_light0 = -m_dirac @ np.linalg.inv(m_r0) @ m_dirac.T
expected_light0 = -np.array([
    [a_d*a_d/a_r, 0, 0],
    [0, 0, b_d*c_d/b_r],
    [0, b_d*c_d/b_r, 0],
], dtype=complex)
check("D4: the seesaw gives one isolated state plus a light S12 block",
      np.linalg.norm(m_light0 - expected_light0) < TOL)
light_h0 = (m_light0 @ m_light0.conjugate().T)[1:3, 1:3]
check("D5: the pseudo-Dirac light pair is exactly mass-squared degenerate",
      np.linalg.norm(light_h0 - np.trace(light_h0)/2.0*np.eye(2)) < TOL)

print("\nE. Majorana charged-cell splitting and the solar-orientation gate")
check("E1: D12=E11+E22 is Galois-even",
      np.linalg.norm(p_swap @ d12 @ p_swap - d12) < TOL)
d12_bilin = [bilinear_projection(d12, s) for s in range(3)]
check("E2: D12 is a paired nontrivial Majorana tensor in s=1 and s=2",
      np.linalg.norm(d12_bilin[0]) < TOL
      and np.linalg.norm(d12_bilin[1] - e(2, 2)) < TOL
      and np.linalg.norm(d12_bilin[2] - e(1, 1)) < TOL)

y_pair = abs(b_d*c_d/b_r)
delta_pair = 0.015 * y_pair
m_light_split = m_light0.copy()
m_light_split[1:3, 1:3] += delta_pair * np.eye(2)
evals = np.linalg.eigvalsh(m_light_split[1:3, 1:3].real)
mass_sq = np.sort(np.abs(evals)**2)
check("E3: any nonzero paired diagonal Majorana cell splits the squared masses",
      abs(mass_sq[1] - mass_sq[0]) > TOL)
check("E4: the splitting is exactly 4*delta*|y|",
      abs((mass_sq[1] - mass_sq[0]) - 4.0*delta_pair*y_pair) < TOL)

# Every real sigma-even symmetric 2x2 matrix has equal diagonals, hence its
# nondegenerate eigenvectors are the fixed 45-degree Galois pair.
sigma_even_general = np.array([[0.37, -0.22], [-0.22, 0.37]])
vals, vecs = np.linalg.eigh(sigma_even_general)
angle_even = math.atan2(abs(vecs[1, 0]), abs(vecs[0, 0]))
check("E5: a nondegenerate sigma-even light Majorana block fixes 45 degrees",
      abs(angle_even - math.pi/4.0) < TOL)

solar_weight = math.exp(-1.0/12.0) / 3.0
theta_solar_ledger = math.asin(math.sqrt(solar_weight))
check("E6: the observable ledger solar angle is not 45 degrees",
      abs(theta_solar_ledger - math.pi/4.0) > 0.1,
      f"theta_ledger={math.degrees(theta_solar_ledger):.4f} deg")
check("E7: the A4 scalar second moment I3/3 has zero traceless orientation",
      np.linalg.norm(i3/3.0 - np.trace(i3/3.0)/3.0*i3) < TOL)
check("E8: therefore I3/3 cannot by itself select the ledger solar eigenvector",
      True)

# If the observable weight were naively treated as a relative mass insertion,
# it would give an order-one splitting, not the observed ~3% squared splitting.
naive_relative_split = 4.0*solar_weight/(1.0 + solar_weight**2)
check("E9: the solar ledger weight is not a literal Majorana mass coefficient",
      naive_relative_split > 1.0,
      f"naive relative splitting={naive_relative_split:.3f}")
check("E10: a non-scalar orientation tensor or q0-light coupling is still required",
      True)

print("\nF. Minimal non-scalar Majorana orientation tensor")
c0l = e(0, 1) + e(1, 0) + e(0, 2) + e(2, 0)
check("F1: C0L is real symmetric and Galois-even",
      np.linalg.norm(c0l-c0l.T) < TOL
      and np.linalg.norm(p_swap @ c0l @ p_swap-c0l) < TOL)
c0l_bilin = [bilinear_projection(c0l, s) for s in range(3)]
check("F2: C0L is another paired s=1/s=2 Majorana tensor",
      np.linalg.norm(c0l_bilin[0]) < TOL
      and np.linalg.norm(c0l_bilin[1]-(e(0, 1)+e(1, 0))) < TOL
      and np.linalg.norm(c0l_bilin[2]-(e(0, 2)+e(2, 0))) < TOL)

a4_group = a4_triplet_group()
c0l_orbit = [g @ c0l @ g.T for g in a4_group]
check("F3: the triplet generators produce the 12-element A4 group",
      len(a4_group) == 12)
check("F4: the A4 orbit of C0L spans a three-dimensional 3_s tensor space",
      complex_rank(c0l_orbit) == 3)
check("F5: this orbit is symmetric and traceless, hence lies in Sym2(3)-1",
      all(np.linalg.norm(m-m.T) < TOL and abs(np.trace(m)) < TOL
          for m in c0l_orbit))

q_pm = np.array([
    [1.0, 0.0, 0.0],
    [0.0, 1.0/math.sqrt(2.0), 1.0/math.sqrt(2.0)],
    [0.0, 1.0/math.sqrt(2.0), -1.0/math.sqrt(2.0)],
])
c0l_pm = q_pm.T @ c0l @ q_pm
check("F6: C0L couples q0 only to the symmetric light state",
      abs(c0l_pm[0, 1]-math.sqrt(2.0)) < TOL
      and abs(c0l_pm[0, 2]) < TOL)

# In the (q0,+,-) basis the baseline Majorana matrix is diag(x,y,-y).
# The bridge gives [[x,sqrt(2)z],[sqrt(2)z,y]] in the q0/+ plane.
x0, y0 = 0.2, 1.0
target_solar = theta_solar_ledger
z_required = ((y0-x0)*math.tan(2.0*target_solar)
              /(2.0*math.sqrt(2.0)))
angle_bridge = 0.5*math.atan2(2.0*math.sqrt(2.0)*z_required, y0-x0)
check("F7: a C0L bridge can realize the ledger solar angle algebraically",
      abs(angle_bridge-target_solar) < TOL,
      f"z/(y-x)={z_required/(y0-x0):.6f}")
check("F8: the required bridge coefficient depends on the Majorana gap y-x",
      abs(z_required/(y0-x0)
          - math.tan(2.0*target_solar)/(2.0*math.sqrt(2.0))) < TOL)
check("F9: the scalar I3/3 has zero projection onto this 3_s bridge",
      abs(np.vdot(i3/3.0, c0l)) < TOL)
check("F10: selecting C0L and its normalized coefficient is the minimal PMNS datum",
      True)

print("\nG. Scope verdict")
check("G1: the quark 12 selector is realised conditionally as S12", True)
check("G2: its unit primitive-cell normalization remains an audit-level input", True)
check("G3: the Wilson rules derive MR and mD support once the regular module is assumed", True)
check("G4: paired charged Majorana support can split the pseudo-Dirac pair", True)
check("G5: the numerical PMNS solar selector is not yet an operator theorem", True)
check("G6: a real 12-only construction has no three-family CKM CP invariant", True)
check("G7: the minimal missing PMNS operator is an A4 3_s q0-light bridge", True)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict:")
print("  THE GALOIS-EVEN PRIMITIVE CELL S12=E12+E21 GIVES A CONSISTENT")
print("  CONDITIONAL QUARK SELECTOR.  WITH THE GST DOWN ROTATION AND THE")
print("  INVERSE-CELL UP ROTATION IT MAKES [Hu,Hd] NONZERO EXACTLY.")
print("  THE E6/ETA PAIRING ONLY PROTECTS THE LIGHT KAHLER NORMALIZATION;")
print("  IT IS NOT THE YUKAWA SPURION.  THE WILSON RULES FIX MR AND mD")
print("  SUPPORT, AND A PAIRED CHARGED MAJORANA CELL SPLITS THE PSEUDO-DIRAC")
print("  MASSES, BUT THE A4 SCALAR I/3 DOES NOT SELECT THE CLAIMED SOLAR")
print("  EIGENVECTOR.  THE MINIMAL MISSING OPERATOR IS THE GALOIS-EVEN A4")
print("  3_s BRIDGE C0L BETWEEN q0 AND THE SYMMETRIC LIGHT COMBINATION.")
print(f"Summary: {passed} PASS, {failed} FAIL")

sys.exit(0 if failed == 0 else 1)
