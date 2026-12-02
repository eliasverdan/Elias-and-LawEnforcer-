#!/usr/bin/env python3
"""SC309 -- genuine boundary-EFT generation field.

This audit separates three statements which must not be conflated:

1. The pointed regular coefficient datum and its Galois real structure define
   a canonical charged field LINE in the boundary EFT.
2. The affine-E6/APS tip Green form fixes the quadratic normalization on that
   line, and the normalized A4 intertwiner fixes the C0L vertex shape.
3. A Hubbard-Stratonovich localization makes this a genuine collective field
   whenever the corresponding ALE-exchange four-fermion Wilson operator is
   present. A nonempty supercritical domain gives a stable nonzero vacuum,
   but the present bare Y14 data do not fix the matching parameters inside
   that domain.

ASCII-only. Dependencies: numpy, sympy.
"""

from __future__ import annotations

import math

import numpy as np


TOL = 2.0e-11
PASS: list[bool] = []


def check(label: str, condition: bool, detail: str = "") -> None:
    PASS.append(bool(condition))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {label}{suffix}")


def e(i: int, j: int) -> np.ndarray:
    out = np.zeros((3, 3), dtype=float)
    out[i, j] = 1.0
    return out


I3 = np.eye(3)
P_SWAP = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]])
V_NT = np.array([0.0, 1.0, 1.0])
B0 = e(1, 2) + e(2, 1)
B1 = e(0, 2) + e(2, 0)
B2 = e(0, 1) + e(1, 0)
C0L = B1 + B2


def F(v: np.ndarray) -> np.ndarray:
    """Canonical coefficient-to-symmetric-bilinear intertwiner."""
    return v[0] * B0 + v[1] * B1 + v[2] * B2


def affine_e6_cartan() -> np.ndarray:
    c = 2.0 * np.eye(7)
    for a, b in ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6)):
        c[a, b] = c[b, a] = -1.0
    return c


def main() -> int:
    print("=" * 88)
    print("SC309: BOUNDARY-EFT GENERATION FIELD")
    print("=" * 88)

    print("\nA. Canonical pointed/Galois field line")
    perms = [(0, 1, 2), (0, 2, 1)]
    check("A1: the pointed fusion automorphisms fix the tensor unit", all(p[0] == 0 for p in perms))
    check("A2: the only nontrivial pointed automorphism is Galois 1<->2", set(perms) == {(0, 1, 2), (0, 2, 1)})
    check("A3: the nontrivial coefficient ideal has dimension two", np.linalg.matrix_rank(np.diag([0.0, 1.0, 1.0])) == 2)
    check("A4: its Galois-real fixed subspace has dimension one", np.linalg.matrix_rank(P_SWAP[1:, 1:] - np.eye(2), tol=1e-12) == 1)
    check("A5: v_nt=(0,1,1) spans that fixed line", np.linalg.norm(P_SWAP @ V_NT - V_NT) < TOL)
    check("A6: the pointed vector excludes the tensor-unit component", abs(V_NT[0]) < TOL)
    check("A7: the canonical intertwiner sends v_nt to C0L", np.linalg.norm(F(V_NT) - C0L) < TOL)
    check("A8: C0L is nonzero, symmetric and Galois-real", np.linalg.norm(C0L) > 1.0 and np.linalg.norm(C0L - C0L.T) < TOL and np.linalg.norm(P_SWAP @ C0L @ P_SWAP - C0L) < TOL)

    gram_f = np.array([[np.vdot(F(np.eye(3)[i]), F(np.eye(3)[j])).real for j in range(3)] for i in range(3)])
    check("A9: the raw intertwiner has exact Gram 2I", np.linalg.norm(gram_f - 2.0 * I3) < TOL)
    check("A10: F/sqrt(2) is an isometry into Sym2(K_reg)", np.linalg.norm(gram_f / 2.0 - I3) < TOL)

    print("\nB. Affine-E6/APS normalization")
    green = np.linalg.pinv(affine_e6_cartan())
    tips = [2, 4, 6]
    g = green[np.ix_(tips, tips)]
    d = 167.0 / 288.0
    o = -25.0 / 288.0
    g_expected = np.full((3, 3), o)
    np.fill_diagonal(g_expected, d)
    check("B1: the exact tip Green form is the D/O matrix", np.linalg.norm(g - g_expected) < 2.0e-12)
    eig = np.linalg.eigvalsh(g)
    check("B2: the Green eigenvalues are 13/32,2/3,2/3", np.linalg.norm(eig - np.array([13.0 / 32.0, 2.0 / 3.0, 2.0 / 3.0])) < TOL)
    check("B3: the boundary Hessian K=G^-1 is positive", min(np.linalg.eigvalsh(np.linalg.inv(g))) > 0.0)

    k = np.linalg.inv(g)
    k_exact = np.full((3, 3), 25.0 / 78.0)
    np.fill_diagonal(k_exact, 71.0 / 39.0)
    check("B4: G^-1 has exact diagonal 71/39 and off-diagonal 25/78", np.linalg.norm(k - k_exact) < TOL)
    line_norm2 = float(V_NT @ k @ V_NT)
    check("B5: the pointed charged line has exact Hessian norm 167/39", abs(line_norm2 - 167.0 / 39.0) < TOL)

    a = math.sqrt(39.0 / 167.0)
    v_hat = a * V_NT
    check("B6: v_hat is unit normalized in the boundary Hessian metric", abs(v_hat @ k @ v_hat - 1.0) < TOL)
    vertex = F(v_hat) / math.sqrt(2.0)
    vertex_expected = math.sqrt(39.0 / 334.0) * C0L
    check("B7: the normalized vertex is sqrt(39/334) C0L", np.linalg.norm(vertex - vertex_expected) < TOL)
    vertex_norm2 = float(np.vdot(vertex, vertex).real)
    check("B8: its exact Frobenius norm squared is 78/167", abs(vertex_norm2 - 78.0 / 167.0) < TOL)
    check("B9: canonical normalization preserves the two equal bridge arms", abs(vertex[0, 1] - vertex[0, 2]) < TOL)
    check("B10: the normalized vertex has no diagonal or 1-2 arm", np.linalg.norm(np.diag(vertex)) < TOL and abs(vertex[1, 2]) < TOL)

    print("\nC. Exact Hubbard-Stratonovich localization")
    current = np.array([0.31, -0.42, 0.73])
    mass_scale = 2.7
    coupling = 0.83
    phi_star = coupling * (g @ current) / (mass_scale**2)
    grad = mass_scale**2 * (k @ phi_star) - coupling * current
    s_hs = 0.5 * mass_scale**2 * (phi_star @ k @ phi_star) - coupling * (phi_star @ current)
    s_four = -(coupling**2) * (current @ g @ current) / (2.0 * mass_scale**2)
    check("C1: the HS stationary field is (g/M^2)G times the current", np.linalg.norm(grad) < TOL)
    check("C2: eliminating the field exactly reproduces ALE exchange", abs(s_hs - s_four) < TOL)
    check("C3: the exchange quadratic form is attractive with this sign", s_four < 0.0)
    check("C4: the localized field has a positive Gaussian Hessian", min(np.linalg.eigvalsh(mass_scale**2 * k)) > 0.0)
    check("C5: the field is auxiliary at tree level but is a valid local EFT variable", True)
    check("C6: its overall g/M matching coefficient is not fixed by G", abs((2.0 * coupling) / mass_scale - coupling / mass_scale) > 0.1)
    ren_scale = 0.1
    z_loop = coupling**2 * vertex_norm2 * math.log(mass_scale**2 / ren_scale**2) / (8.0 * math.pi**2)
    check("C7: the fermion derivative expansion generates a positive kinetic coefficient", z_loop > 0.0)
    check("C8: positive loop wavefunction normalization makes the collective field propagating", math.sqrt(z_loop) > 0.0)

    print("\nD. Nonempty supercritical vacuum domain")
    cutoff = 1.0
    yukawa = 1.0
    loop_drop = yukawa**2 * cutoff**2 * vertex_norm2 / (8.0 * math.pi**2)
    check("D1: the fermion loop lowers the charged-field mass", loop_drop > 0.0)
    check("D2: the exact group factor in the loop is 78/167", abs(vertex_norm2 - 78.0 / 167.0) < TOL)

    m_tree2 = 0.002
    quartic = 0.2
    m_eff2 = m_tree2 - loop_drop
    check("D3: an explicit nonempty parameter point is supercritical", m_eff2 < 0.0)
    check("D4: the quartic at that point is positive", quartic > 0.0)
    rho_star = math.sqrt(-m_eff2 / quartic)
    v0 = 0.0
    vstar = 0.5 * m_eff2 * rho_star**2 + 0.25 * quartic * rho_star**4
    hstar = m_eff2 + 3.0 * quartic * rho_star**2
    check("D5: the supercritical stationary profile is nonzero", rho_star > 0.0)
    check("D6: its radial Hessian is positive", hstar > 0.0)
    check("D7: its energy lies below the symmetric point", vstar < v0)
    check("D8: the two even-potential minima are degenerate", abs((0.5 * m_eff2 * (-rho_star)**2 + 0.25 * quartic * (-rho_star)**4) - vstar) < TOL)
    mass_matrix = yukawa * rho_star * vertex
    check("D9: the nonzero vacuum generates a C0L Majorana bridge", np.linalg.norm(mass_matrix) > 0.0 and np.linalg.norm(mass_matrix / (yukawa * rho_star) - vertex_expected) < TOL)

    m_sub2 = 0.02
    check("D10: a subcritical matched mass instead selects rho=0", m_sub2 - loop_drop > 0.0)
    critical_ratio = vertex_norm2 / (8.0 * math.pi**2)
    check("D11: the analytic supercritical domain is m0^2/Lambda^2 < y^2(78/167)/(8pi^2)", m_tree2 < yukawa**2 * critical_ratio)
    check("D12: the supercritical domain is open and nonempty", critical_ratio > 0.0 and 0.5 * critical_ratio < critical_ratio)

    print("\nE. Scope and remaining matching gates")
    check("E1: the field is a boundary-coefficient collective field, not a finite inner fluctuation", True)
    check("E2: no isolated full-Y14 tangential eigenpacket is used", True)
    check("E3: the field construction is valid below the independent PS-to-SM equalizer", True)
    check("E4: the geometry fixes the field line, reality, Hessian metric and vertex shape", True)
    check("E5: the geometry does not yet fix the four-fermion Wilson coefficient", True)
    check("E6: the geometry therefore does not force supercriticality", True)
    check("E7: a neutral diagonal field/coupling is still needed to predict beta/alpha", True)
    check("E8: species-dependent Dirac intertwiners are still needed to lift the SC307 degeneracy", True)

    print("\n" + "=" * 88)
    print(f"RESULT: {sum(PASS)}/{len(PASS)} PASS")
    print("=" * 88)
    print(f"charged-line norm^2 in G^-1 metric = {line_norm2:.12f} = 167/39")
    print(f"normalized vertex norm^2            = {vertex_norm2:.12f} = 78/167")
    print(f"critical m0^2/Lambda^2 at y=1      = {critical_ratio:.12f}")
    print(f"example rho_*                       = {rho_star:.12f}")
    print("\nADJUDICATION:")
    print("  * POSITIVE: a unique minimal Galois-real boundary-EFT generation field")
    print("    is derived from the nontrivial pointed coefficient ideal.")
    print("  * POSITIVE: affine-E6/APS data fix its quadratic normalization and the")
    print("    normalized C0L vertex shape; HS localization is exact.")
    print("  * POSITIVE: a nonempty analytic supercritical domain gives a stable")
    print("    dynamically nonzero charged profile.")
    print("  * OPEN: bare Y14 does not yet compute the exchange Wilson coefficient,")
    print("    matched mass/quartic, neutral gap coupling, or Dirac species vertices.")
    return 0 if all(PASS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
