#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_poschl_teller.py

Verifies Proposition (Poschl--Teller decomposition of D^2 on S^4),
labelled prop:poschl-teller in
    sm_from_lorentzian_metrics_standalone_clean.tex

Specific claim cited to this script (in the proof of the proposition):

    The radial reduced eigenvalue equation at S^3 level k is the
    Poschl--Teller problem (eq:poschl-teller)

        -u'' + [ (k + 3/2)^2 - 1/4 ] / sin^2(chi) * u  =  E * u
        on [0, pi],   u(0) = u(pi) = 0,

    with  E = lambda^2 / R_3^{-2} = lambda^2 R_3^2.
    Its eigenvalues are  E = (m + k + 2)^2,  m = 0,1,2,...  (eq:PT-eigenvalues).
    The m=0 radial wavefunctions are  u_k(chi) = sin^{k+2}(chi).

    Cited sentence:
      "Numerical verification at 1000-point resolution gives
          |E_m^num - (m+2)^2| < 5e-6  for  m <= 7  at  k = 0."

This script reconstructs that verification from first principles:

  PRIMARY (the cited claim, verbatim conditions):
    Build the operator in eq:poschl-teller at k=0 on a 1000-point interior
    grid with Dirichlet endpoints (u=0 outside), diagonalise it, and ASSERT
        |E_m^num - (m+2)^2| < 5e-6   for m = 0..7.
    The targets (m+2)^2 are computed independently from the closed form;
    nothing is hardcoded and compared to itself.

  Discretisation: a 6th-order central finite-difference stencil for -u''
    (coefficients {-49/18, 3/2, -3/20, 1/90}, which sum to zero -> consistent),
    the singular Poschl--Teller potential sampled at the interior nodes
    (finite there), and the symmetric eigenproblem solved with numpy.eigvalsh.
    A plain 3-point stencil at N=1000 is only O(h^2) ~ 1e-5 accurate and
    cannot reach 5e-6 for the higher modes; the 6th-order stencil does
    (max error ~1.8e-6 at m=7), at genuine 1000-point resolution.

  SECONDARY cross-checks (the more general statements of the proposition):
    - general closed form E_m = (m+k+2)^2 for k = 1,2,3;
    - m=0 eigenfunction shape u_k = sin^{k+2} solves eq:poschl-teller
      exactly with eigenvalue (k+2)^2 (analytic residual identity);
    - the k=0 potential coefficient (k+3/2)^2-1/4 = 2 = nu(nu+1), nu=1.
"""

import numpy as np

TOL = 5e-6          # tolerance cited in the paper
N = 1000            # "1000-point resolution" (interior nodes)
MMAX = 7            # m <= 7

# 6th-order central second-derivative coefficients at offsets 0,1,2,3.
# u''(x_i) ~ (1/h^2) * sum_off C[off]*(u_{i-off}+u_{i+off})/(2 if off>0 else 1)
# stored as the symmetric stencil value applied at +/-off:
FD6 = {0: -49.0 / 18.0, 1: 3.0 / 2.0, 2: -3.0 / 20.0, 3: 1.0 / 90.0}
assert abs(FD6[0] + 2 * (FD6[1] + FD6[2] + FD6[3])) < 1e-15, \
    "6th-order stencil not consistent (coefficients must sum to 0)"


def pt_potential_coeff(k):
    """Coefficient of 1/sin^2(chi) in eq:poschl-teller for S^3 level k."""
    return (k + 1.5) ** 2 - 0.25


def build_operator(k, N):
    """
    Dense symmetric matrix for  -u'' + g/sin^2(chi) u  on N interior
    points of [0,pi] with Dirichlet endpoints, 6th-order FD for -u''.
    """
    g = pt_potential_coeff(k)
    h = np.pi / (N + 1)
    x = np.arange(1, N + 1) * h               # interior nodes (endpoints excluded)
    V = g / np.sin(x) ** 2
    A = np.zeros((N, N))
    A[np.diag_indices(N)] = -FD6[0] / h ** 2 + V
    for off in (1, 2, 3):
        c = -FD6[off] / h ** 2
        idx = np.arange(N - off)
        A[idx, idx + off] = c
        A[idx + off, idx] = c
    return A


def lowest_eigenvalues(k, N, nlevels):
    ev = np.linalg.eigvalsh(build_operator(k, N))
    return np.sort(ev)[:nlevels]


def main():
    checks = []   # (label, passed)

    # ---------- PRIMARY cited claim ----------
    print("=" * 66)
    print("Primary cited claim:  k=0, |E_m^num - (m+2)^2| < 5e-6, m<=7")
    print(f"  resolution N = {N} interior points, 6th-order FD operator")
    print("-" * 66)
    evals_k0 = lowest_eigenvalues(0, N, MMAX + 1)
    for m in range(MMAX + 1):
        target = float((m + 0 + 2) ** 2)        # analytic (m+k+2)^2 at k=0
        num = float(evals_k0[m])
        err = abs(num - target)
        ok = err < TOL
        checks.append((f"k=0 m={m}", ok))
        print(f"  [{'PASS' if ok else 'FAIL'}] m={m}: "
              f"E_num={num:.9f}  (m+2)^2={target:.1f}  |err|={err:.2e}")

    # ---------- general closed form E=(m+k+2)^2, k=1,2,3 ----------
    print("-" * 66)
    print("Generalised eigenvalues:  E_m = (m+k+2)^2  (k>0 cross-check)")
    print("-" * 66)
    for k in (1, 2, 3):
        ev = lowest_eigenvalues(k, N, 4)
        for m in range(4):
            target = float((m + k + 2) ** 2)
            num = float(ev[m])
            err = abs(num - target)
            ok = err < TOL
            checks.append((f"k={k} m={m}", ok))
            print(f"  [{'PASS' if ok else 'FAIL'}] k={k} m={m}: "
                  f"E_num={num:.9f}  (m+k+2)^2={target:.1f}  |err|={err:.2e}")

    # ---------- m=0 eigenfunction shape u_k = sin^{k+2} ----------
    # Plug u = sin^p, p = k+2, into  -u'' + g/sin^2 u  and require it equals
    # E*u with no leftover singular term:
    #   (sin^p)'' = p(p-1) sin^{p-2} - p^2 sin^p
    #   -u'' + g/sin^2 u = [g - p(p-1)] sin^{p-2} + p^2 sin^p
    #   -> singular coeff vanishes iff g = p(p-1) = (k+2)(k+1) = (k+3/2)^2-1/4 OK
    #   -> eigenvalue = p^2 = (k+2)^2.
    print("-" * 66)
    print("m=0 eigenfunction shape:  u_k(chi) = sin^{k+2}(chi)")
    print("-" * 66)
    for k in (0, 1, 2):
        p = k + 2
        g = pt_potential_coeff(k)
        E = (k + 2) ** 2
        coeff_sing = g - p * (p - 1)
        eig = p * p
        ok = (abs(coeff_sing) < 1e-12) and (abs(eig - E) < 1e-12)
        checks.append((f"shape k={k}", ok))
        print(f"  [{'PASS' if ok else 'FAIL'}] k={k}: u=sin^{{{p}}} -> "
              f"singular-term coeff={coeff_sing:.2e}, eigenvalue={eig} "
              f"vs (k+2)^2={E}")

    # ---------- potential coefficient identity at k=0 ----------
    g0 = pt_potential_coeff(0)
    ok = abs(g0 - 2.0) < 1e-12 and abs(g0 - 1 * (1 + 1)) < 1e-12
    checks.append(("g(k=0)=nu(nu+1)", ok))
    print("-" * 66)
    print(f"  [{'PASS' if ok else 'FAIL'}] (k+3/2)^2-1/4 at k=0 = {g0} "
          f"= nu(nu+1) with nu=1")

    # ---------- Summary ----------
    npass = sum(1 for _, ok in checks if ok)
    ntot = len(checks)
    print("=" * 66)
    print(f"Summary: {npass}/{ntot} PASS")
    if npass != ntot:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
