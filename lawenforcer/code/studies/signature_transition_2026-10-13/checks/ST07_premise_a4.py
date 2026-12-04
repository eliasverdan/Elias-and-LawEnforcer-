"""ST07 - premise check: does the spectral action supply a Starobinsky R^2 term?

The brief's background states c(R^2) = 125/4 from a4 on Y^14 and M_S^2 = (24 Lambda^2/25)(f6/f5).
The record (Gate SC249, 15 Jul 2026; monolith prop:a4-starobinsky; topology/cosmology scoping C05/C07)
says this was a sign error (E = +R/4 used instead of E = -R/4) and that the dynamical scalaron
coefficient is exactly zero (4D conformal invariance of the massless Dirac operator).
Independent re-derivation:
 (a) tr(Omega_mn Omega^mn) = -1/2 |Riem|^2 for the spin connection, with explicit gammas;
 (b) Gilkey a4 for D^2 = nabla* nabla + R/4 (E = -R/4): per component R^2 coefficient 5/4 (naive basis),
     and in the {C^2, E4, R^2} basis the R^2 (scalaron) coefficient gamma = 0 exactly;
 (c) anomaly charges: tr a4 = (1/360)(-18 C^2 + 11 E4) -> c = 1/20, a = 11/360 (textbook Dirac);
 (d) the wrong sign E = +R/4 reproduces 125/4 per component and violates gamma = 0 by exactly 30;
 (e) the brief's M_S^2 = (24/25) Lambda^2 f6/f5 is 30 Lambda^2/c(R^2) f6/f5 at c = 125/4 (v50 formula);
 (f) control: conformally coupled scalar (E = -R/6) has gamma = 0 too.
"""
import itertools

import numpy as np
import sympy as sp

from st_common import Recorder, banner

banner("ST07  premise: no R^2 at a4 for the Dirac operator")
rec = Recorder("ST07_premise_a4")
rng = np.random.default_rng(3)

# (a) tr Omega^2 with explicit Euclidean gammas and a random algebraic curvature tensor
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2)
gam = [np.kron(s1, I2), np.kron(s2, I2), np.kron(s3, s1), np.kron(s3, s2)]


def random_riemann():
    # R_abcd = sum of products giving the algebraic symmetries: from a symmetric matrix pair (Kulkarni-Nomizu)
    R = np.zeros((4, 4, 4, 4))
    for _ in range(3):
        A = rng.normal(size=(4, 4)); A = A + A.T
        B = rng.normal(size=(4, 4)); B = B + B.T
        for a, b, c, d in itertools.product(range(4), repeat=4):
            R[a, b, c, d] += (A[a, c] * B[b, d] + A[b, d] * B[a, c] - A[a, d] * B[b, c] - A[b, c] * B[a, d])
    return R


R = random_riemann()
Om = {(m, n): 0.25 * sum(R[m, n, a, b] * gam[a] @ gam[b] for a in range(4) for b in range(4))
      for m in range(4) for n in range(4)}
trOm2 = sum(np.trace(Om[(m, n)] @ Om[(m, n)]) for m in range(4) for n in range(4)).real
riem2 = float(np.sum(R * R))
rec.add("ST07.a", "tr(Omega_mn Omega^mn) = -1/2 |Riem|^2 (explicit gammas, random curvature tensor)",
        "verified", abs(trOm2 + 0.5 * riem2) < 1e-10 * riem2, f"{trOm2:.6f} vs {-0.5 * riem2:.6f}", "1e-10 rel")

# (b)-(f) exact Gilkey bookkeeping
R2, Ric2, Riem2 = sp.symbols("R2 Ric2 Riem2")
Rs = sp.symbols("R")


def a4_density(E_coeff, rank, trOmega2_per_Riem2):
    """360 * tr a4 (local, dropping total derivatives) for E = E_coeff * R * 1 on a rank-`rank` bundle."""
    E = E_coeff
    return sp.expand(rank * (5 * R2 + 60 * E * R2 + 180 * E ** 2 * R2 - 2 * Ric2 + 2 * Riem2)
                     + 30 * trOmega2_per_Riem2 * Riem2)


def to_basis(expr):
    """write x R^2 + y Ric^2 + z Riem^2 = alpha C^2 + beta E4 + gamma R^2."""
    x = expr.coeff(R2); y = expr.coeff(Ric2); z = expr.coeff(Riem2)
    al, be, ga = sp.symbols("al be ga")
    sol = sp.solve([sp.Eq(al + be, z), sp.Eq(-2 * al - 4 * be, y), sp.Eq(al / 3 + be + ga, x)], [al, be, ga])
    return sol[al], sol[be], sol[ga]


dirac = a4_density(sp.Rational(-1, 4), 4, sp.Rational(-1, 2))
al, be, ga = to_basis(dirac)
per_comp_R2 = sp.Rational(1, 4) * dirac.coeff(R2)
rec.add("ST07.b", "Dirac (E = -R/4): per-component naive R^2 coefficient 5 - 15 + 45/4 = 5/4; scalaron "
        "coefficient gamma = 0 in the {C^2, E4, R^2} basis", "proved",
        per_comp_R2 == sp.Rational(5, 4) and ga == 0, f"naive {per_comp_R2}; (alpha, beta, gamma) = ({al}, {be}, {ga})",
        "exact")
rec.add("ST07.c", "tr a4 = (1/360)(-18 C^2 + 11 E4): Dirac anomaly charges c = 1/20, a = 11/360", "proved",
        (al, be) == (-18, 11), f"c = {sp.Rational(-al, 360)}, a = {sp.Rational(be, 360)}", "exact")
wrong = a4_density(sp.Rational(1, 4), 4, sp.Rational(-1, 2))
alw, bew, gaw = to_basis(wrong)
rec.add("ST07.d", "wrong sign E = +R/4: per-component naive coefficient 125/4 (the v50/brief value); "
        "scalaron coefficient 30 per component instead of 0", "proved",
        sp.Rational(1, 4) * wrong.coeff(R2) == sp.Rational(125, 4) and gaw / 4 == 30,
        f"naive {sp.Rational(1, 4) * wrong.coeff(R2)}; gamma/4 = {gaw / 4}", "exact")
rec.add("ST07.e", "the brief's M_S^2 = (24/25) Lambda^2 (f6/f5) equals 30 Lambda^2/c(R^2) (f6/f5) at "
        "c(R^2) = 125/4 (v50 eq.), i.e. it inherits the sign error", "proved",
        sp.Rational(30, 1) / sp.Rational(125, 4) == sp.Rational(24, 25), "30/(125/4) = 24/25", "exact")
scal = a4_density(sp.Rational(-1, 6), 1, 0)
_, _, gas = to_basis(scal)
rec.add("ST07.f", "control: conformally coupled scalar (E = -R/6) also has gamma = 0", "proved", gas == 0,
        f"gamma = {gas}", "exact")
rec.finish()
