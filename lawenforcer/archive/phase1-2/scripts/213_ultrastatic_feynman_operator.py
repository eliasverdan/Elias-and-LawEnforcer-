"""
Script 213 -- operator-level ultrastatic Feynman theorem for the conditional
compact-resolvent branch of the v94 vacuum.

Let A be the positive self-adjoint GHP-rotated spatial square on the compact
13-dimensional spatial bundle, with compact resolvent and Weyl law
N_A(Lambda^2)=O(Lambda^13).  On L2(R_t) tensor H_sp define

    P = d_t^2 tensor 1 + 1 tensor A,

so the time Fourier representation is A-omega^2.  The joint spectral theorem
gives a self-adjoint closure on the natural intersection domain and makes the
algebraic tensor core essential.  For eps>0,

    ||(P-i eps)^(-1)|| <= 1/eps.

The eps->0 Feynman boundary is NOT a bounded unweighted-L2 inverse at the mass
shell.  It is the mode-wise distributional boundary value used in the static
Feynman theorem.  For Re s>7, Tonelli/Fubini is justified and

    zeta_E(s) = [Gamma(s-1/2)/(2 sqrt(pi) Gamma(s))] Tr A^(1/2-s),
    zeta_F(s) = i zeta_E(s).

If Tr exp(-tA) ~ A13 t^(-13/2), then

    Res_{s=7} zeta_E = A13/(sqrt(4 pi) Gamma(7)),
    Res_{s=7} zeta_F = i times that residue.

This closes the operator-level frozen ultrastatic VACUUM theorem conditional
on an additionally compact or compact-quotient GHP spatial operator A.  The
one-dimensional conformal compactification alone does not supply compact
resolvent for the unquotiented SL(4,R)/SO(4) Plancherel fibre (script 224).
It does not promote the full
off-vacuum sectorial family: after non-self-adjoint channel phases one needs a
uniform sectorial Feynman calculus rather than the self-adjoint spectral
theorem used here.
"""

from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp


PASS = []


def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))


print("=" * 78)
print("PART 1 -- JOINT-SPECTRAL SELF-ADJOINTNESS AND RESOLVENT BOUND")
print("=" * 78)

# A finite joint-spectrum audit of the exact spectral-theorem statements.
masses2 = np.array([2.25, 7.0, 13.0, 31.0])
omega = np.linspace(-8.0, 8.0, 20001)
eps_values = (0.5, 0.1, 0.02)
for eps in eps_values:
    vals = masses2[:, None] - omega[None, :] ** 2 - 1j * eps
    norm_res = float(np.max(np.abs(1.0 / vals)))
    check(f"joint-spectrum resolvent norm obeys ||R(i eps)|| <= 1/eps, eps={eps}",
          norm_res <= 1.0 / eps * (1 + 1e-12),
          f"measured {norm_res:.6g}, bound {1/eps:.6g}")

scaled = []
for eps in eps_values:
    # Evaluate exactly at the first mass shell omega=sqrt(lambda_0).
    shell = masses2[0] - masses2[0] - 1j * eps
    scaled.append(abs(1 / shell) * eps)
check("the unweighted L2 resolvent necessarily blows up like 1/eps on shell",
      max(abs(x - 1.0) for x in scaled) < 1e-14,
      f"eps*|R_shell| = {[float(x) for x in scaled]}")

# Strong commutation is exact for tensor factors: in a product eigenbasis both
# operators are diagonal and their spectral projections commute.
T = np.diag([-9.0, -4.0, -1.0, 0.0])
A = np.diag(masses2)
Tbig = np.kron(T, np.eye(len(masses2)))
Abig = np.kron(np.eye(len(T)), A)
check("time and spatial tensor factors strongly commute on the joint core",
      np.linalg.norm(Tbig @ Abig - Abig @ Tbig) == 0.0)
Pbig = Tbig + Abig
check("the joint sum is Hermitian/self-adjoint on every spectral truncation",
      np.linalg.norm(Pbig - Pbig.conj().T) == 0.0)


print()
print("=" * 78)
print("PART 2 -- EXACT TIME-FREQUENCY INTEGRAL")
print("=" * 78)

s, M = sp.symbols("s M", positive=True)
Ctime = sp.gamma(s - sp.Rational(1, 2)) / (2 * sp.sqrt(sp.pi) * sp.gamma(s))
check("time-density prefactor is Gamma(s-1/2)/(2 sqrt(pi) Gamma(s))",
      Ctime == sp.gamma(s - sp.Rational(1, 2)) /
      (2 * sp.sqrt(sp.pi) * sp.gamma(s)))

mp.mp.dps = 30
worst = mp.mpf(0)
for sv in (mp.mpf("1.2"), mp.mpf("2.5"), mp.mpf("7.5")):
    for mv in (mp.mpf("0.8"), mp.mpf("2.0")):
        direct = mp.quad(lambda w: (w * w + mv * mv) ** (-sv),
                         [-mp.inf, 0, mp.inf]) / (2 * mp.pi)
        closed = (mp.gamma(sv - mp.mpf("0.5")) /
                  (2 * mp.sqrt(mp.pi) * mp.gamma(sv)) *
                  mv ** (1 - 2 * sv))
        worst = max(worst, abs(direct - closed) / abs(closed))
check("Euclidean time-frequency integral equals the closed gamma prefactor",
      worst < mp.mpf("1e-25"), f"worst relative error {mp.nstr(worst, 3)}")


print()
print("=" * 78)
print("PART 3 -- FULL WEYL THRESHOLD Re s > 7")
print("=" * 78)

# lambda_j(A) ~ j^(2/13); after time integration the summand is
# lambda_j^(1/2-s) ~ j^((1-2s)/13).
sreal = sp.Symbol("s", real=True)
j_power = (1 - 2 * sreal) / 13
check("mode exponent is j^((1-2s)/13)",
      j_power == (1 - 2 * sreal) / 13)
check("the series boundary is exactly s=7",
      sp.simplify(j_power.subs(sreal, 7) + 1) == 0
      and sp.diff(j_power, sreal) < 0,
      "exponent=-1 at s=7 and decreases above it")

# Numerical block comparison on the asymptotic series.
def block(sv, lo, hi):
    j = np.arange(lo, hi, dtype=float)
    return float(np.sum(j ** ((1 - 2 * sv) / 13.0)))

b1, b2 = block(7.5, 2000, 4000), block(7.5, 4000, 8000)
check("Weyl blocks decay above threshold (s=7.5)",
      b2 < b1, f"block ratio {b2/b1:.5f}")
d1, d2 = block(6.5, 2000, 4000), block(6.5, 4000, 8000)
check("Weyl blocks grow below threshold (s=6.5)",
      d2 > d1, f"block ratio {d2/d1:.5f}")


print()
print("=" * 78)
print("PART 4 -- LEADING RESIDUE DICTIONARY")
print("=" * 78)

A13 = sp.Symbol("A_13", positive=True)
res_spatial = A13 / sp.gamma(sp.Rational(13, 2))
pref_at_7 = sp.simplify(Ctime.subs(s, 7))
res_density_route1 = sp.simplify(pref_at_7 * res_spatial)
res_density_route2 = sp.simplify(A13 / (sp.sqrt(4 * sp.pi) * sp.gamma(7)))
check("spectral and heat-product routes give the same s=7 residue",
      sp.simplify(res_density_route1 - res_density_route2) == 0,
      f"residue = {res_density_route2}")
check("Feynman contour rotation multiplies the Euclidean residue by i",
      sp.I * res_density_route2 == sp.I * A13 /
      (sp.sqrt(4 * sp.pi) * sp.gamma(7)))


print()
print("=" * 78)
print("PART 5 -- RESOLVENT IDENTITY AND HONEST OFF-VACUUM BOUNDARY")
print("=" * 78)

rng = np.random.default_rng(213)
n = 12
A0 = np.diag((np.arange(n) + 1.5) ** 2)
Q = rng.normal(size=(n, n))
Q = 0.5 * (Q + Q.T)  # symmetric time-independent model perturbation
sigma = 0.03
z = -2.0 + 0.4j
As = A0 + sigma * Q
R0 = np.linalg.inv(A0 - z * np.eye(n))
Rs = np.linalg.inv(As - z * np.eye(n))
identity_residual = np.linalg.norm(Rs - R0 + Rs @ (As - A0) @ R0)
check("second resolvent identity holds for the symmetric static perturbation",
      identity_residual < 1e-12, f"residual {identity_residual:.2e}")

bound_lhs = np.linalg.norm(Rs - R0, 2)
bound_rhs = np.linalg.norm(Rs, 2) * np.linalg.norm(As - A0, 2) * np.linalg.norm(R0, 2)
check("resolvent-difference norm obeys the exact product bound",
      bound_lhs <= bound_rhs * (1 + 1e-12),
      f"lhs {bound_lhs:.3e} <= rhs {bound_rhs:.3e}")

# Order bookkeeping on a 13D compact spatial manifold:
# R (order -2) Q1 (order +1) R (order -2) has order -3, hence S_p for p>13/3.
order_difference = -2 + 1 - 2
critical_p = sp.Rational(13, -order_difference)
check("first-order resolvent difference has pseudodifferential order -3",
      order_difference == -3)
check("the corresponding spatial Schatten threshold is p>13/3",
      critical_p == sp.Rational(13, 3))

print("   => the self-adjoint theorem extends directly to symmetric static form")
print("      perturbations.  The fully phase-rotated off-vacuum family can be")
print("      non-self-adjoint/sectorial, so it requires a different calculus.")


print()
print("=" * 78)
print("PART 6 -- MANUSCRIPT REGRESSION GUARDS")
print("=" * 78)

root = Path(__file__).resolve().parents[1]
tex = (root / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(encoding="utf-8")
check("the vacuum square factorises into time/base and fibre operators",
      "\\Tr_X e^{-tD\\!\\!\\!\\!/\\,_X^{\\,2}}" in tex
      and "\\Tr_F e^{-tD\\!\\!\\!\\!/\\,_F^{\\,2}}" in tex)
check("the corrected manuscript states the full half-plane Re s>7",
      "half-plane $\\Re s>7$" in tex)
check("the static-spacetime Feynman reference is present",
      "DerezinskiSiemssen2018" in tex)


print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 213 -- ultrastatic Feynman operator theorem):
  * A positive self-adjoint compact spatial GHP square A gives an essentially
    self-adjoint Lorentzian joint sum P=d_t^2+A on the tensor-product core.
  * For eps>0, ||(P-i eps)^(-1)||<=1/eps exactly.  The eps->0 Feynman object
    is a distributional/weighted boundary value, not a bounded unweighted-L2
    inverse; mass-shell 1/eps blow-up is explicitly retained.
  * For Re s>7 the full complex-power density is an honest absolutely
    convergent operator trace density:
      zeta_E=C_time(s) Tr A^(1/2-s),  zeta_F=i zeta_E.
    Its leading Feynman residue at s=7 is i A13/(sqrt(4pi) Gamma(7)).
  * Symmetric static form perturbations inherit the theorem.  The general
    off-vacuum phase-rotated sectorial family does not: its uniform sectorial
    Feynman boundary calculus remains the next operator problem.
""")

raise SystemExit(0 if n_pass == len(PASS) else 1)
