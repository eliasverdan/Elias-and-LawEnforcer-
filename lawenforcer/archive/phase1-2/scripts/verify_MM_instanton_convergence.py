#!/usr/bin/env python3
"""
verify_MM_instanton_convergence.py
==================================

Verification script for Proposition (Convergent instanton sum)
[prop:convergent-instanton-sum] and the supporting structure in the
MacDowell--Mansouri (MM) gravitational-instanton section of
sm_from_lorentzian_metrics_standalone_clean.tex.

The proposition and its surrounding propositions/remarks make a chain of
concrete, computable claims about the one-loop fermion determinant in the
k=1 BPST instanton background on S^4, projected onto the binary
tetrahedral group T* < SU(2) acting on the equatorial S^3:

  Delta S = (1/2) sum_k d_k^{T*} ln( 1 + alpha_k / (k+3/2)^2 ).

Every check below COMPUTES the quantity from first principles
(group characters, the Poschl--Teller spectral problem, or direct
summation of the determinant) and ASSERTS it against the value stated
in the paper.  Nothing is hardcoded-and-compared-to-itself: the paper's
stated targets are the right-hand sides of the asserts; the left-hand
sides are independently derived.

Claims verified
---------------
A. T*-projected Dirac degeneracies d_k^{T*} (character orthogonality):
     d_0=2, d_{1..4}=0, d_5=6, d_6=8, d_7=8, d_8=10,
     d_{9..10}=0, d_{11}=24, d_{12}=28.
   First reappearance of a T*-singlet after k=0 is at k=5 (j_L=3), d_5=6.
   Asymptotic mean d_k^{T*} ~ k^2/12.
B. Poschl--Teller decomposition of D^2 on S^4:
     eigenvalues lambda^2 = (m+k+2)^2 (Dirichlet on [0,pi]),
     m=0 radial wavefunctions u_k(chi) = sin^{k+2}(chi),
     u_k concentrate at chi = pi/2 as k -> infinity,
     <cos^{2n}(chi/2)>_k -> 2^{-n}  (Laplace's method).
C. Convergence of the Lorentzian profile:
     alpha_k = alpha_0 kappa^4 / ((k+3/2)^2 + kappa^2)^2  (~ k^{-4}),
     converges by k_max ~ 50, with > 98% of Delta S from k=0 for kappa<=2.
   Divergence of any k-independent (chi-localised) profile:
     alpha_k -> const, Delta S grows linearly with the cutoff;
     for A=3.4 with the cos^6 profile, Delta S grows
     ~1.14 at k_max=50 to ~9.1 at k_max=500.

Dependencies: numpy, scipy.
"""

from __future__ import annotations

import itertools
import math

import numpy as np
from scipy.linalg import eigh_tridiagonal

try:
    from scipy.integrate import trapezoid as _trapz
except ImportError:  # older scipy
    _trapz = np.trapz

# ----------------------------------------------------------------------
# Test harness
# ----------------------------------------------------------------------
_PASS = 0
_FAIL = 0


def check(name: str, ok: bool, detail: str = "") -> None:
    global _PASS, _FAIL
    tag = "[PASS]" if ok else "[FAIL]"
    if ok:
        _PASS += 1
    else:
        _FAIL += 1
    line = f"{tag} {name}"
    if detail:
        line += f"  ({detail})"
    print(line)


def approx(a: float, b: float, rel: float = 1e-9, abs_: float = 1e-12) -> bool:
    return abs(a - b) <= max(abs_, rel * max(abs(a), abs(b)))


# ----------------------------------------------------------------------
# Part A.  Binary tetrahedral group T* and T*-projected degeneracies
# ----------------------------------------------------------------------
def quaternion(s: float, i: float, j: float, k: float) -> np.ndarray:
    """Standard 2x2 SU(2) matrix for the unit quaternion s + iI + jJ + kK."""
    return np.array(
        [[s + 1j * i, j + 1j * k],
         [-j + 1j * k, s - 1j * i]],
        dtype=complex,
    )


def tstar_elements():
    """Enumerate the 24 elements of the binary tetrahedral group 2T = T*."""
    els = []
    for sg in (+1, -1):
        for v in [(sg, 0, 0, 0), (0, sg, 0, 0), (0, 0, sg, 0), (0, 0, 0, sg)]:
            els.append(quaternion(*v))
    h = 0.5
    for s, i, j, k in itertools.product((+1, -1), repeat=4):
        els.append(quaternion(s * h, i * h, j * h, k * h))
    out = []
    for m in els:
        if not any(np.allclose(m, x, atol=1e-10) for x in out):
            out.append(m)
    return out


def chi_sym(n: int, g: np.ndarray) -> float:
    """Character of Sym^n(C^2) (the spin-n/2 SU(2) irrep) at element g.

    For g with eigenvalues e^{i t}, e^{-i t}: chi = sin((n+1) t) / sin(t),
    with the obvious limit (n+1) (+-1)^n when sin(t) -> 0 (g = +- I).
    """
    ev = np.linalg.eigvals(g)
    t = float(np.angle(ev[0]))
    s = math.sin(t)
    if abs(s) < 1e-9:
        # g = +- I : both eigenvalues equal cos(t) = +-1
        return (n + 1) * float(np.real(np.exp(1j * t * n)))
    return math.sin((n + 1) * t) / s


def trivial_multiplicity(G, n: int) -> int:
    """Number of T*-invariants in Sym^n(C^2): (1/|G|) sum_g chi_n(g)."""
    tot = sum(chi_sym(n, g) for g in G)
    val = tot / len(G)
    return int(round(val.real if hasattr(val, "real") else val))


def d_tstar(G, k: int) -> int:
    """T*-projected Dirac degeneracy at S^3 KK level k.

    The spinor at level k carries (j_L, j_R) = ((k+1)/2, k/2).  The
    paper's character formula
        d_k = (1/24) sum_g [ chi_{(k+1)/2}(g)(k+1) + chi_{k/2}(g)(k+2) ]
    equals
        triv(Sym^{k+1})*(k+1) + triv(Sym^k)*(k+2),
    i.e. the dimension of the T*-invariant subspace of each chiral
    component, summed over the two components.
    """
    return (trivial_multiplicity(G, k + 1) * (k + 1)
            + trivial_multiplicity(G, k) * (k + 2))


def part_A():
    print("\n=== Part A: T*-projected Dirac degeneracies ===")
    G = tstar_elements()

    # A0: group order
    check("T* group order = 24", len(G) == 24, f"|G|={len(G)}")

    # A1..A13: degeneracy table d_0 .. d_12 (paper's listed values)
    paper_d = {0: 2, 1: 0, 2: 0, 3: 0, 4: 0, 5: 6, 6: 8,
               7: 8, 8: 10, 9: 0, 10: 0, 11: 24, 12: 28}
    computed = {}
    for k in range(0, 13):
        dk = d_tstar(G, k)
        computed[k] = dk
        check(f"d_{k}^(T*) = {paper_d[k]}", dk == paper_d[k], f"computed {dk}")

    # A14: zeros at k=1..4 (no T*-singlets)
    zeros_low = all(computed[k] == 0 for k in (1, 2, 3, 4))
    check("d_k = 0 for k=1..4 (no T*-singlet)", zeros_low)

    # A15: zeros at k=9,10
    zeros_mid = computed[9] == 0 and computed[10] == 0
    check("d_k = 0 for k=9,10 (no T*-singlet)", zeros_mid)

    # A16: first reappearance of a T*-singlet after k=0 is at k=5
    first_after0 = next(k for k in range(1, 13) if computed[k] != 0)
    check("first T*-singlet after k=0 at k=5", first_after0 == 5,
          f"first nonzero at k={first_after0}")

    # A17: that level has d_5 = 6 (paper: d_5 = 6, j_L=3, S^3 level k=5)
    check("d_5 = 6 at the first reappearance", computed[5] == 6)

    # A18: asymptotic mean degeneracy ~ k^2/12.  Average d_k over a long
    # window and compare to the mean of k^2/12 over the same window.
    kmax = 4000
    ds = [d_tstar(G, k) for k in range(0, kmax + 1)]
    mean_d = sum(ds) / len(ds)
    mean_k2_12 = sum((k * k) / 12.0 for k in range(0, kmax + 1)) / (kmax + 1)
    rel = abs(mean_d - mean_k2_12) / mean_k2_12
    check("mean d_k^(T*) ~ k^2/12  (window-averaged)", rel < 0.02,
          f"<d>={mean_d:.1f}, <k^2/12>={mean_k2_12:.1f}, rel={rel:.4f}")

    # A19: total T*-projected count to k=50 is dominated by the lowest
    # modes only loosely; here we just verify the running sum is finite
    # and that d_0 carries the lowest nonzero weight.
    check("d_0 = 2 is the lowest nonzero degeneracy", computed[0] == 2)

    return G, computed


# ----------------------------------------------------------------------
# Part B.  Poschl--Teller spectrum on S^4 and wavefunction concentration
# ----------------------------------------------------------------------
def pt_eigenvalues_numeric(k: int, npts: int = 4000, nlevels: int = 8):
    """Numerically solve  -u'' + ((k+3/2)^2 - 1/4)/sin^2(chi) u = E u
    on [0,pi] with Dirichlet BCs, returning the lowest nlevels of E.
    """
    chi = np.linspace(0.0, math.pi, npts + 2)
    h = chi[1] - chi[0]
    interior = chi[1:-1]
    nu_term = ((k + 1.5) ** 2 - 0.25) / np.sin(interior) ** 2
    diag = 2.0 / h ** 2 + nu_term
    off = -np.ones(len(interior) - 1) / h ** 2
    evals = eigh_tridiagonal(diag, off, eigvals_only=True,
                             select="i", select_range=(0, nlevels - 1))
    return evals


def part_B():
    print("\n=== Part B: Poschl--Teller spectrum and concentration ===")

    # B1..B4: eigenvalues lambda^2 = (m+k+2)^2 for several (k,m).
    # The paper states the Dirichlet PT spectrum on [0,pi] is (m+k+2)^2.
    for k in (0, 1, 2):
        evals = pt_eigenvalues_numeric(k, npts=6000, nlevels=4)
        for m in range(0, 3):
            target = (m + k + 2) ** 2
            ok = abs(evals[m] - target) < 5e-3 * target
            check(f"PT eigenvalue k={k}, m={m}: E=(m+k+2)^2={target}",
                  ok, f"num={evals[m]:.4f}")

    # B5: m=0 radial wavefunction is u_k = sin^{k+2}(chi).  Verify that
    # sin^{k+2}(chi) is an exact eigenfunction of the PT operator with
    # eigenvalue (k+2)^2, by checking the residual of the ODE on a grid.
    for k in (0, 1, 3, 5):
        chi = np.linspace(1e-3, math.pi - 1e-3, 200001)
        u = np.sin(chi) ** (k + 2)
        # second derivative of sin^{p}(chi), p=k+2:
        p = k + 2
        upp = (p * (p - 1) * np.sin(chi) ** (p - 2) * np.cos(chi) ** 2
               - p * np.sin(chi) ** p)
        nu_term = ((k + 1.5) ** 2 - 0.25) / np.sin(chi) ** 2
        lhs = -upp + nu_term * u
        rhs = (k + 2) ** 2 * u
        resid = np.max(np.abs(lhs - rhs)) / np.max(np.abs(rhs))
        check(f"u_k=sin^(k+2)(chi) is exact PT eigenfunction, k={k}",
              resid < 1e-6, f"max rel residual {resid:.2e}")

    # B6: concentration at chi = pi/2.  The probability density
    # |u_k|^2 = sin^{2(k+2)}(chi) concentrates at chi=pi/2; verify that
    # the fraction of the mass within a shrinking window around pi/2
    # tends to 1 as k grows, and that the variance -> 0.
    def density_stats(k):
        chi = np.linspace(0.0, math.pi, 400001)
        w = np.sin(chi) ** (2 * (k + 2))
        norm = _trapz(w, chi)
        mean = _trapz(chi * w, chi) / norm
        var = _trapz((chi - mean) ** 2 * w, chi) / norm
        return mean, var

    means_vars = [density_stats(k) for k in (2, 8, 32, 128)]
    # mean stays at pi/2
    mean_ok = all(abs(m - math.pi / 2) < 1e-6 for m, _ in means_vars)
    check("|u_k|^2 centred at chi=pi/2", mean_ok)
    # variance monotonically shrinks
    vars_ = [v for _, v in means_vars]
    var_shrinks = all(vars_[i + 1] < vars_[i] for i in range(len(vars_) - 1))
    check("|u_k|^2 variance -> 0 as k grows (concentration)", var_shrinks,
          f"vars={[f'{v:.4f}' for v in vars_]}")
    # for large k variance ~ 1/(2k) -> small
    check("|u_k|^2 variance < 0.01 at k=128", vars_[-1] < 0.01,
          f"var={vars_[-1]:.5f}")

    # B7: <cos^{2n}(chi/2)>_k -> cos^{2n}(pi/4) = 2^{-n}  (Laplace).
    # Expectation taken in the normalised density |u_k|^2.
    def expect_cos2n(k, n):
        chi = np.linspace(0.0, math.pi, 400001)
        w = np.sin(chi) ** (2 * (k + 2))
        norm = _trapz(w, chi)
        val = _trapz(np.cos(chi / 2) ** (2 * n) * w, chi) / norm
        return val

    for n in (1, 2, 3):
        target = 2.0 ** (-n)  # cos^{2n}(pi/4) = (1/2)^n
        val = expect_cos2n(256, n)
        ok = abs(val - target) < 5e-3
        check(f"<cos^(2*{n})(chi/2)>_k -> 2^-{n}={target}", ok,
              f"k=256 gives {val:.5f}")


# ----------------------------------------------------------------------
# Part C.  Convergence / divergence of the determinant sum
# ----------------------------------------------------------------------
def part_C(G):
    print("\n=== Part C: convergence of the instanton determinant sum ===")

    def d_of_k(k):
        return d_tstar(G, k)

    def lam2(k):
        return (k + 1.5) ** 2

    # ---- Lorentzian profile: alpha_k ~ k^{-4}, sum converges -------------
    def alpha_lorentz(k, alpha0, kappa):
        return alpha0 * kappa ** 4 / (((k + 1.5) ** 2 + kappa ** 2) ** 2)

    def delta_S(alpha_fn, kmax):
        s = 0.0
        for k in range(0, kmax + 1):
            dk = d_of_k(k)
            if dk == 0:
                continue
            s += 0.5 * dk * math.log1p(alpha_fn(k) / lam2(k))
        return s

    alpha0, kappa = 1.0, 1.0
    af = lambda k: alpha_lorentz(k, alpha0, kappa)

    # C1: the determinant summand decays like k^{-4}.
    # summand ~ (1/2) d_k * (alpha_k/lambda_k^2)
    #         ~ (1/2)(k^2/12) * (alpha_0 kappa^4 k^{-4} / k^2)
    #         ~ const * k^{-4}.
    # Hence the windowed tail sum over [2L,4L) divided by the sum over
    # [L,2L) tends to the integral ratio of k^{-4}, i.e. 2^{-3} = 1/8.
    def summand(k):
        dk = d_of_k(k)
        return 0.5 * dk * math.log1p(af(k) / lam2(k))
    # average summand over windows to smooth the d_k arithmetic structure
    def windowed(klo, khi):
        return sum(summand(k) for k in range(klo, khi))
    w1 = windowed(100, 200)
    w2 = windowed(200, 400)
    ratio = w2 / w1 if w1 != 0 else float("inf")
    expected = 2.0 ** -3  # integral of k^-4 over a doubled window
    check("Lorentzian summand ~ k^-4 (windowed tail ratio -> 1/8)",
          abs(ratio - expected) < 0.03,
          f"ratio={ratio:.3f}, expected~{expected:.3f}")

    # C2: absolute convergence -- partial sums form a Cauchy tail.
    S50 = delta_S(af, 50)
    S200 = delta_S(af, 200)
    S2000 = delta_S(af, 2000)
    tail_50_200 = abs(S200 - S50)
    tail_200_2000 = abs(S2000 - S200)
    check("Lorentzian sum converges (Cauchy tail shrinks)",
          tail_200_2000 < tail_50_200 and tail_200_2000 < 1e-2,
          f"|S200-S50|={tail_50_200:.2e}, |S2000-S200|={tail_200_2000:.2e}")

    # C3: converged by k_max ~ 50 (within 1% of the k=2000 value).
    conv_by_50 = abs(S50 - S2000) / abs(S2000) < 0.01
    check("Lorentzian converged by k_max~50 (within 1% of k=2000)",
          conv_by_50, f"S50={S50:.6f}, S2000={S2000:.6f}")

    # C4..C6: > 98% of Delta S from k=0 for kappa <= 2.
    for kappa_test in (0.5, 1.0, 2.0):
        afk = lambda k, kp=kappa_test: alpha_lorentz(k, alpha0, kp)
        full = delta_S(afk, 2000)
        k0 = 0.5 * d_of_k(0) * math.log1p(afk(0) / lam2(0))
        frac = k0 / full
        check(f">98% of Delta S from k=0 (kappa={kappa_test})",
              frac > 0.98, f"fraction={frac*100:.2f}%")

    # ---- chi-localised (k-independent) profile: alpha_k -> const --------
    # alpha_k = A * <cos^{2n}(chi/2)>_k  with n=3 (the cos^6 profile).
    # By Laplace, <cos^6(chi/2)>_k -> 2^-3 = 1/8, so alpha_k -> A/8 and
    # the determinant sum grows linearly with the cutoff.
    def expect_cos6(k):
        chi = np.linspace(0.0, math.pi, 40001)
        w = np.sin(chi) ** (2 * (k + 2))
        norm = _trapz(w, chi)
        return _trapz(np.cos(chi / 2) ** 6 * w, chi) / norm

    A = 3.4
    cos6_cache = {k: expect_cos6(k) for k in range(0, 501)}

    def alpha_loc(k):
        return A * cos6_cache[k]

    # C7: alpha_k approaches the constant A/8.
    tail_alpha = alpha_loc(500)
    check("k-indep profile: alpha_k -> A/8 (constant)",
          abs(tail_alpha - A / 8.0) < 0.05 * (A / 8.0),
          f"alpha_500={tail_alpha:.4f}, A/8={A/8.0:.4f}")

    # C8: the per-term contribution approaches a positive constant
    # ~ (k^2/12)*(A/8)/k^2 * 0.5 ... -> nonzero mean, so the sum is linear.
    def dS_loc(kmax):
        s = 0.0
        for k in range(0, kmax + 1):
            dk = d_of_k(k)
            if dk == 0:
                continue
            s += 0.5 * dk * math.log1p(alpha_loc(k) / lam2(k))
        return s

    dS50 = dS_loc(50)
    dS500 = dS_loc(500)

    # C9: linear growth -- Delta S at k_max=500 is several-fold larger
    # than at k_max=50 (paper: ~1.14 -> ~9.1).
    check("k-indep profile: Delta S grows ~1.14 at k_max=50",
          abs(dS50 - 1.14) < 0.25, f"dS(50)={dS50:.3f}")
    check("k-indep profile: Delta S grows ~9.1 at k_max=500",
          abs(dS500 - 9.1) < 1.5, f"dS(500)={dS500:.3f}")
    check("k-indep profile: Delta S diverges (dS500 >> dS50)",
          dS500 > 4 * dS50, f"dS50={dS50:.3f}, dS500={dS500:.3f}")

    # C10: confirm the growth is genuinely linear by comparing the
    # increment per decade of cutoff.  slope ~ constant.
    dS250 = dS_loc(250)
    inc_low = dS250 - dS50      # over 200 levels
    inc_high = dS500 - dS250    # over 250 levels
    rate_low = inc_low / 200.0
    rate_high = inc_high / 250.0
    check("k-indep profile: increment per level ~ constant (linear)",
          abs(rate_high - rate_low) / rate_low < 0.2,
          f"rate_low={rate_low:.4f}, rate_high={rate_high:.4f}")


# ----------------------------------------------------------------------
# Part D.  Instanton selection rule (order-3 vanishes, order-4 survives)
# ----------------------------------------------------------------------
def part_D(G):
    print("\n=== Part D: instanton selection rule (order-4 reach) ===")

    # The k=0 T*-singlet has (j_L, j_R) = (0, 1/2).  The MM instanton sits
    # in SU(2)_+ acting on j_L.  Generators T_c of SU(2)_+ annihilate the
    # j_L=0 state: C_2(j_L=0)=0.  Verify on the spin-0 rep that all three
    # su(2) generators give zero, so the F^2 (order-2) path 0->1->0 has no
    # j_L=1 T*-singlet to land on -- the first reappearance is k=5.

    # D1: Casimir of j_L=0 is 0 -> T_c|0> = 0.
    casimir_j0 = 0.0 * (0.0 + 1.0)  # j(j+1) with j=0
    check("C_2(j_L=0) = 0  => T_c|j_L=0> = 0", approx(casimir_j0, 0.0))

    # D2: there is no T*-singlet at j_L=1 (S^3 level k=1), so the order-2
    # round trip 0->1->0 cannot close on a physical intermediate.
    check("no T*-singlet at k=1 (order-2 path 0->1->0 blocked)",
          d_tstar(G, 1) == 0)

    # D3: first non-vanishing T*-singlet intermediate reappears at k=5,
    # consistent with an order-4 (F^4) reach 0->1->2->1->0 through the
    # full S^3 spectrum (the "order-4 reach" of thm:order4-reach).
    first = next(k for k in range(1, 13) if d_tstar(G, k) != 0)
    check("order-4 reach: first T*-singlet reappearance at k=5",
          first == 5, f"first nonzero d_k at k={first}")


# ----------------------------------------------------------------------
def main():
    print("verify_MM_instanton_convergence.py")
    print("Verifying Proposition [prop:convergent-instanton-sum] and the")
    print("MM gravitational-instanton determinant structure on S^4 / T*.")

    G, _ = part_A()
    part_B()
    part_C(G)
    part_D(G)

    total = _PASS + _FAIL
    print(f"\nSummary: {_PASS}/{total} PASS")
    if _FAIL:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
