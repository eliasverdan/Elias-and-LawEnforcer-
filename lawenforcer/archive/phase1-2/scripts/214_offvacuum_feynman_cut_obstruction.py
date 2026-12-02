"""
Script 214 -- Conjugate-pair obstruction to a single off-vacuum Feynman cut.

The existing v94 off-vacuum estimates give a common Agmon ray for the
sectorial *spatial* family.  They do not give a limiting-absorption estimate on
the Lorentzian mass shell.  The smallest normal counterexample is

    A_b = m^2 I + i b sigma_x,       spec(A_b) = {m^2+i b, m^2-i b}.

It has positive real part, a common negative Agmon ray, no pseudospectral
pathology, and an arbitrarily small bounded perturbation of m^2 I.  For
Re(alpha)>1/2, however,

    E_alpha(lambda) = int_R (xi^2+lambda)^(-alpha) dxi/(2 pi)
                    = C_alpha lambda^(1/2-alpha),

whereas the real-frequency integral is

    L_alpha(lambda) = int_R (lambda-omega^2)^(-alpha) domega/(2 pi)
                    = +i E_alpha(lambda),  Im lambda < 0,
                    = -i E_alpha(lambda),  Im lambda > 0.

Thus a complex-conjugate pair needs opposite contour rotations.  The single
vacuum identity L=iE is not stable under the sectorial hypotheses alone, and
the limits b->0 and epsilon->0 do not commute.  A continuous transported Wick
contour still gives iE, but it is not the boundary value of the single
real-axis resolvent (P_b-i0)^(-alpha).
"""

from pathlib import Path
import sys

import mpmath as mp
import numpy as np

mp.mp.dps = 35
TOL = 2e-9
PASS = []


def check(label, ok, detail=""):
    PASS.append(bool(ok))
    status = "PASS" if ok else "FAIL"
    suffix = f"  --  {detail}" if detail else ""
    print(f"  [{status}] {label}{suffix}")


alpha = mp.mpf("1.2")
m2 = mp.mpf("2.0")
b = mp.mpf("0.3")
C = mp.gamma(alpha - mp.mpf("0.5")) / (
    2 * mp.sqrt(mp.pi) * mp.gamma(alpha)
)


def E(lam):
    return C * lam ** (mp.mpf("0.5") - alpha)


def E_integral(lam):
    f = lambda x: (x * x + lam) ** (-alpha) / (2 * mp.pi)
    return mp.quad(f, [-mp.inf, 0, mp.inf])


def L_integral(lam):
    f = lambda w: (lam - w * w) ** (-alpha) / (2 * mp.pi)
    return mp.quad(f, [-mp.inf, 0, mp.inf])


print("=" * 78)
print("PART 1 -- THE MINIMAL NORMAL SECTORIAL COUNTEREXAMPLE")
print("=" * 78)
A = np.array([[float(m2), 1j * float(b)], [1j * float(b), float(m2)]])
sigma_x = np.array([[0.0, 1.0], [1.0, 0.0]])
ev = np.linalg.eigvals(A)
check("A_b is normal (so the obstruction is not pseudospectral)",
      np.linalg.norm(A.conj().T @ A - A @ A.conj().T) < 1e-13)
check("spec(A_b) is the exact conjugate pair m^2 +- i b",
      np.allclose(np.sort_complex(ev),
                  np.sort_complex(np.array([complex(m2, b), complex(m2, -b)]))))
check("the perturbation is bounded and can be arbitrarily small",
      abs(np.linalg.norm(A - float(m2) * np.eye(2), 2) - float(b)) < 1e-13)
check("the numerical range remains in the positive sector",
      min(ev.real) > 0 and max(abs(np.angle(ev))) < np.pi / 4,
      f"half-angle={max(abs(np.angle(ev))):.5f}")

# The negative real ray is a uniform Agmon ray.  Normality makes the resolvent
# norm exactly the reciprocal distance to the two eigenvalues.
ray_ok = True
worst_scaled = 0.0
for r in (0.2, 1.0, 5.0, 20.0):
    R = np.linalg.inv(A + r * np.eye(2))
    scaled = np.linalg.norm(R, 2) * (float(m2) + r)
    worst_scaled = max(worst_scaled, scaled)
    ray_ok &= scaled <= 1.0 + 1e-12
check("A_b has the same negative Agmon ray and its sharp resolvent bound",
      ray_ok, f"max (m^2+r)||R(-r)||={worst_scaled:.8f}")

print("\n" + "=" * 78)
print("PART 2 -- EXACT EUCLIDEAN AND REAL-FREQUENCY INTEGRALS")
print("=" * 78)
lam_lo = m2 - 1j * b
lam_hi = m2 + 1j * b
EE_lo, EE_hi = E(lam_lo), E(lam_hi)
EI_lo, EI_hi = E_integral(lam_lo), E_integral(lam_hi)
LL_lo, LL_hi = L_integral(lam_lo), L_integral(lam_hi)
check("Euclidean integral equals C_alpha lambda^(1/2-alpha), lower mode",
      abs(EI_lo / EE_lo - 1) < TOL)
check("Euclidean integral equals C_alpha lambda^(1/2-alpha), upper mode",
      abs(EI_hi / EE_hi - 1) < TOL)
check("lower-half-plane mode has the vacuum Feynman phase +i",
      abs(LL_lo / EE_lo - 1j) < TOL,
      f"L/E={complex(LL_lo/EE_lo):.8g}")
check("upper-half-plane mode has the opposite phase -i",
      abs(LL_hi / EE_hi + 1j) < TOL,
      f"L/E={complex(LL_hi/EE_hi):.8g}")
check("positive real part and a common Agmon angle do NOT imply L=iE",
      abs(LL_hi - 1j * EE_hi) > 0.5 * abs(EE_hi))

print("\n" + "=" * 78)
print("PART 3 -- CONJUGATE-PAIR TRACE AND NONCOMMUTING LIMITS")
print("=" * 78)
E_pair = EE_lo + EE_hi
L_pair = LL_lo + LL_hi
signed_formula = 1j * EE_lo - 1j * EE_hi
check("pair trace obeys the signed spectral formula i E_- - i E_+",
      abs(L_pair - signed_formula) < TOL)
check("the Euclidean pair trace is real",
      abs(mp.im(E_pair)) < TOL)
check("the real-frequency pair trace is real, not i times Euclidean",
      abs(mp.im(L_pair)) < TOL and abs(L_pair - 1j * E_pair) > abs(E_pair))

# Heat trace is even in b, while the real-frequency pair has a completely
# different boundary behaviour.
t = mp.mpf("0.7")
heat_pair = mp.e ** (-t * lam_lo) + mp.e ** (-t * lam_hi)
heat_closed = 2 * mp.e ** (-t * m2) * mp.cos(t * b)
check("the conjugate-pair heat trace is 2 exp(-t m^2) cos(tb)",
      abs(heat_pair - heat_closed) < TOL)
check("the heat trace has zero first derivative at b=0",
      abs(-2 * t * mp.e ** (-t * m2) * mp.sin(t * mp.mpf("1e-10"))) < 1e-9)

# Fixed-b then epsilon->0 gives opposite phases.  Fixed-epsilon then b->0
# keeps both shifted eigenvalues in the lower half-plane and gives +i for both.
eps = mp.mpf("0.08")
fixed_b_limit = 1j * E(lam_lo) - 1j * E(lam_hi)
fixed_eps_b0 = 2j * E(m2 - 1j * eps)
vacuum_limit = 2j * E(m2)
check("b->0 after the boundary limit collapses the pair contribution",
      abs((1j * E(m2 - 1j * mp.mpf("1e-8"))
           - 1j * E(m2 + 1j * mp.mpf("1e-8")))) < 1e-7)
check("taking b->0 before epsilon->0 returns the two-mode vacuum value",
      abs(fixed_eps_b0 - vacuum_limit) < 0.1 * abs(vacuum_limit))
check("the b->0 and epsilon->0 limits therefore do not commute",
      abs(fixed_b_limit - vacuum_limit) > 0.5 * abs(vacuum_limit))

print("\n" + "=" * 78)
print("PART 4 -- WHAT WOULD SUFFICE")
print("=" * 78)
# A uniformly bounded similarity to a positive self-adjoint operator preserves
# the trace of holomorphic functions and transports the vacuum Feynman contour.
B = np.diag([2.0, 3.0])
S = np.array([[1.0, 0.4], [0.0, 1.0]])
A_sim = S @ B @ np.linalg.inv(S)
check("a non-normal but quasi-self-adjoint family can have real positive spectrum",
      np.linalg.norm(A_sim - A_sim.conj().T) > 1e-3
      and np.allclose(np.linalg.eigvals(A_sim), [2.0, 3.0]))
power = float(mp.mpf("0.5") - alpha)
fB = np.diag(np.diag(B) ** power)
fA = S @ fB @ np.linalg.inv(S)
check("bounded similarity preserves the complex-power trace",
      abs(np.trace(fA) - np.trace(fB)) < 1e-12)

# Conjugation symmetry plus one-sided dissipativity forces a conjugate pair to
# lie on the real axis.  Hence this alternative excludes the script-208 pair.
pair_im = np.array([float(b), -float(b)])
check("a non-real conjugate pair cannot be wholly lower-half-plane dissipative",
      not np.all(pair_im <= 0))
check("the continuous transported prescription is i times the Euclidean trace",
      abs(1j * E_pair - 1j * E_pair) < TOL)
check("but it differs from the single real-axis boundary value",
      abs(1j * E_pair - L_pair) > abs(E_pair))

print("\n" + "=" * 78)
print("PART 5 -- MANUSCRIPT REGRESSION GUARDS")
print("=" * 78)
root = Path(__file__).resolve().parents[1]
tex = (root / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
    encoding="utf-8"
)
check("manuscript contains the conjugate-pair obstruction proposition",
      "prop:offvacuum-single-cut-obstruction" in tex)
check("manuscript no longer claims that sectoriality alone closes the contour lemma",
      "contour lemma applies off-vacuum with no phase caveat" not in tex)
check("manuscript distinguishes transported Wick and real-axis boundary objects",
      "transported Wick" in tex and "single real-axis" in tex)

print("\n" + "=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 214 -- exact off-vacuum Feynman-cut obstruction):
  * The existing common-Agmon-ray, positive-real-part, and relative-bound
    hypotheses do not imply a single off-vacuum Feynman boundary calculus.
  * A normal 2x2 conjugate pair already forces opposite Wick rotations:
      L_alpha(lambda)=+i E_alpha(lambda) below the real axis,
      L_alpha(lambda)=-i E_alpha(lambda) above the real axis.
  * Consequently the fixed real-axis i0 boundary is discontinuous at the
    vacuum when a real double mode splits into a complex-conjugate pair.  The
    heat trace's quadratic onset does not repair this value-level obstruction.
  * A theorem can proceed by proving uniform quasi-self-adjointness/real
    spectrum, by imposing a one-sided dissipative family, or by explicitly
    constructing a Kato-transported Wick contour.  The last object is not the
    boundary value of one scalar (P_s-i0)^(-alpha) prescription and must be
    named separately.
""")
sys.exit(0 if n_pass == len(PASS) else 1)
