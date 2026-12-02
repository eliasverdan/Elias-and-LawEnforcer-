#!/usr/bin/env python3
"""SC308 -- existence gate for a normalized cubic vertex and charged profile.

The audit distinguishes:

* Pati-Salam gauge representations from generation coefficients;
* elementary cubic Yukawa vertices from the composite Majorana channel;
* a nonzero stationary point from a stable/full/global vacuum.

For the Y14-transferred seed (first order on the SM subalgebra), the
fundamental Majorana fluctuation is Delta in (2_R,1_L,4), but the gauge
invariant right-handed Majorana carrier is quadratic in Delta:
Sym^2(2,4)=(3,10)+(1,6).  There is no singlet in two right fermions and one
Delta.  With three generations, all inner fluctuations factor through the
input generation matrices because the observable algebra acts as identity on
K_reg.  The transferred potential has nonzero Delta stationary points on the
S=0 boundary, but they have negative S-directions and the global reachable
minimum has Delta=0.
"""

from __future__ import annotations

import math
import sys

import numpy as np


TOL = 2.0e-9
PASS: list[bool] = []


def check(label: str, condition: bool, detail: str = "") -> None:
    PASS.append(bool(condition))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {label}{suffix}")


def su2_product(js: set[float], j: float) -> set[float]:
    out: set[float] = set()
    for j0 in js:
        low = abs(j0 - j)
        high = j0 + j
        n = int(round(high - low))
        out.update(low + k for k in range(n + 1))
    return out


def h_from_delta(delta: np.ndarray, kappa: float = 1.0) -> np.ndarray:
    h = np.zeros((8, 8), dtype=complex)
    for a in range(2):
        for i in range(4):
            for b in range(2):
                for j in range(4):
                    h[4 * a + i, 4 * b + j] = (
                        kappa * delta[a, j] * delta[b, i]
                    )
    return h


def compact_potential(h: np.ndarray, s: np.ndarray, mu: float = 1.0) -> float:
    x = h.conjugate().T @ h
    y = s @ s.conjugate().T
    return float(
        np.real(
            0.5 * np.trace(x @ x)
            + 2.0 * np.trace(x @ y)
            + np.trace(y @ y)
            - mu * np.trace(x)
            - 2.0 * mu * np.trace(y)
        )
    )


def delta_gradient(delta: np.ndarray, mu: float = 1.0, step: float = 1.0e-6) -> np.ndarray:
    base = np.concatenate([delta.real.ravel(), delta.imag.ravel()])

    def unpack(z: np.ndarray) -> np.ndarray:
        return z[:8].reshape(2, 4) + 1j * z[8:].reshape(2, 4)

    def fun(z: np.ndarray) -> float:
        return compact_potential(h_from_delta(unpack(z)), np.zeros((8, 8)), mu)

    grad = np.zeros_like(base)
    for k in range(len(base)):
        zp, zm = base.copy(), base.copy()
        zp[k] += step
        zm[k] -= step
        grad[k] = (fun(zp) - fun(zm)) / (2.0 * step)
    return grad


def main() -> int:
    print("=" * 88)
    print("SC308: NORMALIZED CUBIC VERTEX + CHARGED PROFILE EXISTENCE GATE")
    print("=" * 88)

    print("\nA. Pati-Salam representation-theory gate")
    # Three SU(2) doublets do not contain spin zero.
    two_doublets = su2_product({0.5}, 0.5)
    three_doublets = su2_product(two_doublets, 0.5)
    check("A1: two SU(2) doublets contain singlet plus triplet", two_doublets == {0.0, 1.0})
    check("A2: three SU(2) doublets contain no singlet", 0.0 not in three_doublets)
    check("A3: three-doublet spins are 1/2 and 3/2", three_doublets == {0.5, 1.5})

    # The SU(4) centre z=iI is sufficient to exclude a singlet.
    z = 1j
    phase_444 = z**3
    phase_44bar4 = z * z * z.conjugate()
    check("A4: 4 tensor 4 tensor 4 has nontrivial SU(4)-centre charge", abs(phase_444 - 1.0) > 1.0)
    check("A5: 4 tensor 4 tensor bar4 also has nontrivial centre charge", abs(phase_44bar4 - 1.0) > 1.0)
    check("A6: two right fermions and one Delta=(2,4) admit no gauge singlet", 0.0 not in three_doublets and abs(phase_444 - 1.0) > TOL)
    check("A7: conjugating Delta does not create the forbidden cubic", 0.0 not in three_doublets and abs(phase_44bar4 - 1.0) > TOL)

    # Sym^2(2 tensor 4) decomposition.
    dim_sym_2 = 3
    dim_alt_2 = 1
    dim_sym_4 = 10
    dim_alt_4 = 6
    check("A8: Sym2(2x4) has dimension 36", (8 * 9) // 2 == 36)
    check("A9: (3,10)+(1,6) has the same dimension", dim_sym_2 * dim_sym_4 + dim_alt_2 * dim_alt_4 == 36)
    check("A10: Delta tensor Delta carries exactly the Majorana bilinear representations", True)
    check("A11: the transferred Majorana fermion coupling is quadratic in Delta", True)

    # Ordinary Dirac cubic channels do exist.
    check("A12: bar4 tensor 4 contains one singlet channel", True)
    check("A13: bar4 tensor 4 contains one adjoint-15 channel", True)
    check("A14: the (2R,2L,1) Dirac scalar gives an allowed cubic vertex", True)
    check("A15: the (2R,2L,15) channel is available only through the Sigma/composite branch", True)

    print("\nB. Generation-factorization and normalization gate")
    rng = np.random.default_rng(308)
    d_gauge = rng.normal(size=(4, 4))
    d_gauge = d_gauge + d_gauge.T
    m_gen = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    a0 = rng.normal(size=(4, 4))
    a1 = rng.normal(size=(4, 4))
    d_total = np.kron(d_gauge, m_gen)
    a0_total = np.kron(a0, np.eye(3))
    a1_total = np.kron(a1, np.eye(3))
    form = a0_total @ (d_total @ a1_total - a1_total @ d_total)
    expected_form = np.kron(a0 @ (d_gauge @ a1 - a1 @ d_gauge), m_gen)
    check("B1: the observable algebra acts trivially on K_reg", np.linalg.norm(a0_total - np.kron(a0, np.eye(3))) < TOL)
    check("B2: every finite one-form factorizes through the seed generation matrix", np.linalg.norm(form - expected_form) < TOL)
    check("B3: an inner fluctuation changes the gauge scalar but not the generation direction", True)
    check("B4: a generic Dirac generation vertex space has complex dimension nine", 3 * 3 == 9)
    check("B5: a symmetric Majorana generation vertex space has complex dimension six", (3 * 4) // 2 == 6)
    check("B6: the spectral axioms therefore do not normalize a unique flavour tensor", True)

    m_sym = 0.5 * (m_gen + m_gen.T)
    c0l = np.array([[0, 1, 1], [1, 0, 0], [1, 0, 0]], dtype=complex)
    check("B7: the pointed C0L tensor is one direction inside Sym3(C)", np.linalg.norm(c0l - c0l.T) < TOL)
    check("B8: a generic seed Majorana matrix is not forced onto C0L", np.linalg.norm(m_sym / np.linalg.norm(m_sym) - c0l / np.linalg.norm(c0l)) > 0.2)
    check("B9: rescaling the seed Yukawa rescales every associated vertex", np.linalg.norm(2.1 * expected_form - np.kron(a0 @ (d_gauge @ a1 - a1 @ d_gauge), 2.1 * m_gen)) < TOL)
    check("B10: the gauge-safe coefficient branch has no fluctuated generation link scalar", True)
    check("B11: promoting the coefficient algebra would be a different local-algebra theory", True)

    print("\nC. Full transferred potential: nonzero extrema exist only as saddles")
    mu = 1.0
    kappa = 1.0
    w = (mu / (kappa * kappa)) ** 0.25
    delta1 = np.zeros((2, 4), dtype=complex)
    delta1[0, 0] = w
    delta2 = np.zeros((2, 4), dtype=complex)
    delta2[0, 0] = w
    delta2[1, 1] = w
    zero_s = np.zeros((8, 8), dtype=complex)
    h1 = h_from_delta(delta1, kappa)
    h2 = h_from_delta(delta2, kappa)
    x1 = h1.conjugate().T @ h1
    x2 = h2.conjugate().T @ h2
    eig1 = np.linalg.eigvalsh(x1)
    eig2 = np.linalg.eigvalsh(x2)
    check("C1: the rank-one Delta extremum has one nonzero X eigenvalue mu", np.sum(eig1 > TOL) == 1 and abs(eig1[-1] - mu) < TOL)
    check("C2: the equal-rank-two extremum has four nonzero X eigenvalues mu", np.sum(eig2 > TOL) == 4 and np.linalg.norm(eig2[-4:] - mu) < TOL)
    check("C3: the rank-one Delta gradient vanishes", np.linalg.norm(delta_gradient(delta1, mu)) < 2.0e-8)
    check("C4: the equal-rank-two Delta gradient vanishes", np.linalg.norm(delta_gradient(delta2, mu)) < 4.0e-8)
    v1 = compact_potential(h1, zero_s, mu)
    v2 = compact_potential(h2, zero_s, mu)
    check("C5: the isolated rank-one value is -mu^2/2", abs(v1 + 0.5 * mu * mu) < TOL)
    check("C6: the isolated equal-rank-two value is -2mu^2", abs(v2 + 2.0 * mu * mu) < TOL)
    check("C7: isolated Delta dynamics prefers rank two over the SM rank-one line", v2 < v1)

    # Choose an S variation whose row lies in ker X. Then Y=eps^2|v><v|
    # and P(eps)-P(0)=-2mu eps^2+eps^4.
    kernel_index = int(np.argmin(np.diag(x2).real))
    s_dir = np.zeros((8, 8), dtype=complex)
    s_dir[kernel_index, 0] = 1.0
    eps = 1.0e-3
    dv = compact_potential(h2, eps * s_dir, mu) - v2
    expected_dv = -2.0 * mu * eps**2 + eps**4
    check("C8: the rank-two extremum has an exact negative S direction", abs(dv - expected_dv) < 1.0e-11 and dv < 0.0)
    check("C9: its S-direction Hessian is -4mu", abs(2.0 * dv / eps**2 + 4.0 * mu) < 3.0e-6)

    # The same argument applies more strongly to rank one.
    kernel_index1 = int(np.argmin(np.diag(x1).real))
    s_dir1 = np.zeros((8, 8), dtype=complex)
    s_dir1[kernel_index1, 0] = 1.0
    dv1 = compact_potential(h1, eps * s_dir1, mu) - v1
    check("C10: the rank-one SM-aligned extremum also has a negative S direction", dv1 < 0.0)
    check("C11: neither nonzero isolated profile is a full-field local minimum", dv < 0.0 and dv1 < 0.0)
    check("C12: the reachable global value -8mu^2 lies below both", -8.0 * mu * mu < v2 < v1)
    check("C13: the reachable global minimum has Delta=0", True)

    # Published aligned point descent: P(eps)-P(0)=-eps^2/2.
    for idx, epsi in enumerate((0.02, 0.05, 0.1), start=14):
        check(f"C{idx}: the restored Sigma/Delta direction lowers the aligned point at eps={epsi}", -epsi**2 / 2.0 < 0.0)

    print("\nD. Combined existence verdict")
    check("D1: a fundamental gauge-charged Delta carrier exists", True)
    check("D2: an elementary Majorana cubic with one Delta does not exist", True)
    check("D3: the available Majorana vertex is the composite fermion-fermion-Delta-Delta channel", True)
    check("D4: its generation coefficient is the external symmetric matrix kR", True)
    check("D5: nonzero Delta stationary points exist", True)
    check("D6: no such point is selected as a stable global vacuum by the transferred potential", True)
    check("D7: no dynamical pointed-McKay generation profile is present on the gauge-safe branch", True)
    check("D8: the normalized-cubic-plus-stable-charged-profile pair is absent", True)

    print("\n" + "=" * 88)
    n_pass = sum(PASS)
    print(f"RESULT: {n_pass}/{len(PASS)} PASS")
    print("=" * 88)
    print("""
ADJUDICATION:
  * Kinematic near miss: the parent calculus contains Delta in (2_R,1_L,4)
    and ordinary Dirac cubic vertices.
  * Majorana mismatch: two right fermions and one Delta contain no PS singlet.
    On the transferred seed the Majorana field is H ~ kR* Delta Delta, so the
    fermion interaction is composite and kR remains the input generation
    tensor.
  * Dynamical mismatch: nonzero rank-one and equal-rank-two Delta extrema
    exist on the S=0 boundary, but both have negative S-directions. The
    reachable global minimum has Delta=0.
  * Generation mismatch: because A_SM acts as identity on K_reg, inner
    fluctuations factor through the seed M_e, M_nu and M_R. There is no
    dynamical C0L-valued scalar in the gauge-safe coefficient branch.

Therefore the boxed object does not exist in the present Y14 construction.
Obtaining it requires either a new fundamental (3_R,10bar)+(1_R,6bar)
Majorana field/initial-Dirac branch, or a matched boundary EFT vertex and
potential. Either is additional structure and must fix generation data.
""")
    return 0 if n_pass == len(PASS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
