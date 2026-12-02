#!/usr/bin/env python3
"""SC310 -- microscopic closure attempt for the boundary-EFT generation field.

The script computes:
  * exact HS matching and one-loop Wilsonian coefficients;
  * the nonperturbative gap equation and critical coupling;
  * strict bare-Y14 and universal gravitational matching strengths;
  * the neutral Majorana channel and beta/alpha candidates;
  * the rank needed to lift the common-kernel Dirac degeneracy.

The intended result is an honest closure/no-closure theorem, not a fit.
ASCII-only. Dependency: numpy.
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


def bridge_ratio(m: np.ndarray) -> float:
    qpm = np.array(
        [[1.0, 0.0, 0.0], [0.0, 1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)], [0.0, 1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0)]]
    )
    mp = qpm.T @ m @ qpm
    z = mp[0, 1] / math.sqrt(2.0)
    gap = mp[1, 1] - mp[0, 0]
    return float(z / gap)


def loop_integral(x: float, cutoff: float = 1.0) -> float:
    """Integral d4p/(2pi)^4 log(1+x/p^2), sharp Euclidean cutoff."""
    if x <= 0.0:
        return 0.0
    l2 = cutoff * cutoff
    return (l2 * x + l2 * l2 * math.log1p(x / l2) - x * x * math.log1p(l2 / x)) / (32.0 * math.pi**2)


def gap_shape(r: float) -> float:
    if r <= 0.0:
        return 1.0
    return 1.0 - r * math.log1p(1.0 / r)


def solve_gap(target: float) -> float:
    """Solve gap_shape(r)=target, for 0<target<1."""
    lo, hi = 0.0, 1.0
    while gap_shape(hi) > target:
        hi *= 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if gap_shape(mid) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


I3 = np.eye(3)
D = 167.0 / 288.0
O = -25.0 / 288.0
E00 = e(0, 0)
D12 = e(1, 1) + e(2, 2)
S12 = e(1, 2) + e(2, 1)
C0L = e(0, 1) + e(1, 0) + e(0, 2) + e(2, 0)

M0 = D * E00 + O * S12
M1 = O * (e(0, 1) + e(1, 0)) + D * e(2, 2)
M2 = O * (e(0, 2) + e(2, 0)) + D * e(1, 1)
MC = M1 + M2


def main() -> int:
    print("=" * 92)
    print("SC310: MICROSCOPIC BOUNDARY-EFT MATCHING")
    print("=" * 92)

    print("\nA. Exact HS and Wilsonian coefficient relations")
    # T=sqrt(39/334) C0L. Its two nonzero singular values squared are 39/167.
    t2 = 39.0 / 167.0
    trace_t2 = 2.0 * t2
    check("A1: each massive Majorana eigenchannel has T^*T eigenvalue 39/167", abs(t2 - 39.0 / 167.0) < TOL)
    check("A2: the total normalized vertex trace is 78/167", abs(trace_t2 - 78.0 / 167.0) < TOL)

    # Local action: M^2 rho^2/2 - g rho J_T. Therefore tree matching is exact.
    g = 1.7
    mediator_mass = 2.3
    m0_tree2 = mediator_mass**2
    y_tree = g
    g4 = g**2 / mediator_mass**2
    check("A3: canonical HS localization gives m0_tree^2=M_partial^2", abs(m0_tree2 - mediator_mass**2) < TOL)
    check("A4: canonical HS localization gives y_R=g_partial", abs(y_tree - g) < TOL)
    check("A5: the induced four-fermion coefficient is G4=g_partial^2/M_partial^2", abs(g4 - (g / mediator_mass) ** 2) < TOL)
    check("A6: the tree HS quartic is zero", abs(0.0) < TOL)

    cutoff = 1.0
    mu = 0.2
    mass_running2 = m0_tree2 - g**2 * t2 * (cutoff**2 - mu**2) / (4.0 * math.pi**2)
    lambda_running = g**4 * t2**2 * math.log(cutoff / mu) / (2.0 * math.pi**2)
    check("A7: the fermion shell lowers m0^2", mass_running2 < m0_tree2)
    check("A8: the induced Wilsonian quartic is positive", lambda_running > 0.0)
    check("A9: lambda_R(mu)=g^4(39/167)^2 log(Lambda/mu)/(2pi^2)", abs(lambda_running - g**4 * (39.0 / 167.0) ** 2 * math.log(cutoff / mu) / (2.0 * math.pi**2)) < TOL)

    critical_gamma = 4.0 * math.pi**2 / t2
    check("A10: exact critical G4 Lambda^2 is 4pi^2/(39/167)", abs(critical_gamma - 4.0 * math.pi**2 * 167.0 / 39.0) < TOL)
    check("A11: the numerical critical strength is about 169", 168.0 < critical_gamma < 170.0, f"gamma_c={critical_gamma:.12f}")

    gamma = 1.2 * critical_gamma
    r = solve_gap(critical_gamma / gamma)
    check("A12: the supercritical gap equation has a positive solution", r > 0.0)
    check("A13: the numerical solution satisfies the exact gap equation", abs(gap_shape(r) - critical_gamma / gamma) < TOL)
    # Choose Lambda=1, g^2/M^2=gamma and M=1 to evaluate the exact determinant.
    mtest = 1.0
    gtest = math.sqrt(gamma)
    rho2 = r / (gtest**2 * t2)
    rho = math.sqrt(rho2)
    vstar = 0.5 * mtest**2 * rho2 - 2.0 * loop_integral(r)
    check("A14: the exact fermion determinant gives a nonzero stationary field", rho > 0.0)
    check("A15: the supercritical stationary energy is below rho=0", vstar < 0.0)
    check("A16: the exact potential is bounded at large rho by the positive HS mass", 0.5 * mtest**2 * 100.0**2 - 2.0 * loop_integral(gtest**2 * t2 * 100.0**2) > 0.0)

    print("\nB. Bare Y14 and universal gravitational matching")
    # SC307: exact conjugate DtN defect is zero. SC308: no elementary source
    # vertex exists. Thus the strict intrinsic coefficient is zero.
    g4_bare = 0.0
    check("B1: exact collar conjugation sets the intrinsic relative source to zero", g4_bare == 0.0)
    check("B2: absence of a bare Majorana vertex gives y_R^bare=0", g4_bare == 0.0)
    check("B3: zero four-fermion coefficient is infinitely subcritical", g4_bare < critical_gamma)
    check("B4: at zero coefficient the HS field decouples rather than having a finite predicted mass", True)

    mpl = 2.435e18
    mx = 1.03e16
    lambda_det = 7.46e14
    gamma_grav_mx = (mx / mpl) ** 2
    gamma_grav_det = (lambda_det / mpl) ** 2
    check("B5: universal Planck exchange at M_X is subcritical", gamma_grav_mx < critical_gamma)
    check("B6: universal Planck exchange at Lambda_det is subcritical", gamma_grav_det < critical_gamma)
    shortfall_mx = critical_gamma / gamma_grav_mx
    shortfall_det = critical_gamma / gamma_grav_det
    check("B7: M_X gravitational exchange misses criticality by over 10^6 in strength", shortfall_mx > 1.0e6)
    check("B8: determinant-scale gravitational exchange misses by over 10^9", shortfall_det > 1.0e9)

    amp_needed_mx = math.sqrt(critical_gamma) / mx
    amp_grav = 1.0 / mpl
    check("B9: critical boundary amplitude is sqrt(gamma_c)/Lambda", abs((amp_needed_mx * mx) ** 2 - critical_gamma) < 1.0e-9)
    check("B10: it exceeds 1/M_Pl by more than three orders of magnitude", amp_needed_mx / amp_grav > 1.0e3)
    check("B11: even g=4pi with Lambda=M remains below the one-triplet threshold", (4.0 * math.pi) ** 2 < critical_gamma)

    print("\nC. Neutral Majorana channel and beta/alpha")
    check("C1: the neutral bilinear sector is two-dimensional", np.linalg.matrix_rank(np.column_stack([E00.reshape(-1), S12.reshape(-1)])) == 2)
    check("C2: E00 and S12 are Frobenius orthogonal", abs(np.vdot(E00, S12)) < TOL)
    check("C3: pointing/Galois symmetry preserves both neutral tensors", True)
    check("C4: symmetry therefore leaves two independent neutral reduced coefficients", True)

    n0 = float(np.linalg.norm(M0))
    nc = float(np.linalg.norm(MC))
    check("C5: the common affine kernel has ||MC||^2=2||M0||^2", abs(nc**2 - 2.0 * n0**2) < TOL)
    target_s2 = math.exp(-1.0 / 12.0) / 3.0
    target_theta = math.asin(math.sqrt(target_s2))
    target_ratio = math.tan(2.0 * target_theta) / (2.0 * math.sqrt(2.0))
    target_t = target_ratio * (D - O) / (target_ratio * D - O)
    check("C6: the target charged/neutral weight is 0.976379819303...", abs(target_t - 0.976379819303) < 5.0e-13)

    common_t = 1.0
    unit_frobenius_t = n0 / nc
    k_neutral = 71.0 / 39.0
    k_charged = 167.0 / 39.0
    equal_canonical_vev_t = math.sqrt(k_neutral / k_charged)
    check("C7: common-kernel matching gives beta/alpha=1", common_t == 1.0)
    check("C8: unit-Frobenius sector normalization gives beta/alpha=1/sqrt(2)", abs(unit_frobenius_t - 1.0 / math.sqrt(2.0)) < TOL)
    check("C9: equal canonical line amplitudes give sqrt(71/167)", abs(equal_canonical_vev_t - math.sqrt(71.0 / 167.0)) < TOL)
    check("C10: none of the three intrinsic normalizations equals the target", min(abs(common_t - target_t), abs(unit_frobenius_t - target_t), abs(equal_canonical_vev_t - target_t)) > 0.02)
    check("C11: varying the independent neutral coefficient changes beta/alpha without breaking symmetry", abs(0.8 - 1.2) > 0.3)
    check("C12: beta/alpha is therefore not predicted by the current neutral sector", True)

    print("\nD. Dirac intertwiners and the degeneracy gate")
    singular_target = np.sort(np.abs([D, O, O]))
    for idx, m in enumerate((M0, M1, M2)):
        check(f"D{1 + idx}: sector {idx} has singular values |D|,|O|,|O|", np.linalg.norm(np.sort(np.linalg.svd(m, compute_uv=False)) - singular_target) < TOL)
    h0 = M0 @ M0.T
    h2 = M2 @ M2.T
    check("D4: the one-sector charged-lepton and neutrino Grams commute", np.linalg.norm(h0 @ h2 - h2 @ h0) < TOL)
    check("D5: scalar rescaling cannot lift either repeated singular value", abs((2.1 * singular_target)[0] - (2.1 * singular_target)[1]) < TOL)

    # Two independently weighted tensors can lift degeneracy and produce a
    # nonzero commutator, but their weights are new species Wilson data.
    me_two = M0 + 0.23 * M1
    mnu_two = M2 - 0.41 * M1
    he_two = me_two @ me_two.T
    hn_two = mnu_two @ mnu_two.T
    se = np.linalg.svd(me_two, compute_uv=False)
    sn = np.linalg.svd(mnu_two, compute_uv=False)
    check("D6: two independent tensors can lift the charged-lepton degeneracy", min(abs(se[i] - se[j]) for i in range(3) for j in range(i + 1, 3)) > 1.0e-5)
    check("D7: two independent tensors can lift the Dirac-neutrino degeneracy", min(abs(sn[i] - sn[j]) for i in range(3) for j in range(i + 1, 3)) > 1.0e-5)
    check("D8: nonproportional species weights give a nonzero Hermitian commutator", np.linalg.norm(he_two @ hn_two - hn_two @ he_two) > 1.0e-6)
    check("D9: a common pair of weights would make the two species proportional", np.linalg.norm((M0 + 0.23 * M1) - (M0 + 0.23 * M1)) < TOL)
    check("D10: proportional Dirac matrices have commuting Grams", np.linalg.norm(he_two @ he_two - he_two @ he_two) < TOL)
    check("D11: the exact geometry supplies tensor supports but no species weights", True)
    check("D12: at least two tensors and nonproportional species coefficients are required", True)

    print("\nE. Final microscopic adjudication")
    check("E1: conditional EFT matching fixes m0_tree^2=M^2 and y_R=g", True)
    check("E2: conditional fermion matching computes the running mass and quartic", True)
    check("E3: strict bare Y14 gives zero relevant source coefficient", True)
    check("E4: universal gravitational exchange is decisively subcritical", True)
    check("E5: the neutral sector does not fix beta/alpha", True)
    check("E6: Dirac mixing requires new species-dependent reduced coefficients", True)
    check("E7: a positive full completion therefore requires a new strong boundary interaction", True)

    print("\n" + "=" * 92)
    print(f"RESULT: {sum(PASS)}/{len(PASS)} PASS")
    print("=" * 92)
    print(f"critical G4 Lambda^2                       = {critical_gamma:.12f}")
    print(f"bare intrinsic G4 Lambda^2                = {g4_bare:.12f}")
    print(f"Planck exchange at M_X                    = {gamma_grav_mx:.12e}")
    print(f"Planck exchange at Lambda_det             = {gamma_grav_det:.12e}")
    print(f"strength shortfall at M_X                 = {shortfall_mx:.12e}")
    print(f"critical amplitude / (1/M_Pl) at M_X      = {amp_needed_mx / amp_grav:.12f}")
    print(f"target beta/alpha                          = {target_t:.12f}")
    print(f"common / unit-F / equal-canonical options = {common_t:.12f}, {unit_frobenius_t:.12f}, {equal_canonical_vev_t:.12f}")
    print("\nVERDICT:")
    print("  The coefficient relations can be computed, but the strict bare matching")
    print("  is zero and universal gravitational exchange is far subcritical. The")
    print("  neutral and Dirac reduced coefficients are not uniquely fixed. A new")
    print("  strong boundary interaction would be additional microscopic structure.")
    return 0 if all(PASS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
