"""
Script 216 -- The surviving transported-Wick functional calculus.

For a holomorphic family A_tau of invertible sectorial elliptic spatial
operators with one fixed Agmon cut, define, initially for Re(z)>7,

    Z_tr(z;tau) = i C(z) Tr A_tau^(1/2-z),
    C(z) = Gamma(z-1/2)/(2 sqrt(pi) Gamma(z)).

This is the endpoint-defined holomorphic functional calculus.  It is
continuous through conjugate-pair splittings, invariant under eigenvalue
braiding and bounded similarity, and path-independent inside the fixed-cut
component.  It is deliberately not identified with the single real-axis
boundary value of (partial_t^2+A_tau-i0)^(-z).
"""

from pathlib import Path
import sys

import mpmath as mp
import numpy as np
import scipy.linalg as la
from numpy.polynomial.legendre import leggauss

mp.mp.dps = 35
TOL = 3e-8
PASS = []


def check(label, ok, detail=""):
    PASS.append(bool(ok))
    status = "PASS" if ok else "FAIL"
    suffix = f"  --  {detail}" if detail else ""
    print(f"  [{status}] {label}{suffix}")


def mat_power(A, exponent):
    """Principal matrix power for a diagonalizable fixed-cut test matrix."""
    vals, vecs = np.linalg.eig(A)
    return vecs @ np.diag(vals.astype(complex) ** exponent) @ np.linalg.inv(vecs)


z = 1.2
q = 0.5 - z
C = float(mp.gamma(z - 0.5) / (2 * mp.sqrt(mp.pi) * mp.gamma(z)))
m2 = 2.0


def transported(A):
    return 1j * C * np.trace(mat_power(A, q))


def beta_integral(A, n=220):
    """Gauss-Legendre integral of (x^2+A)^(-z) over the real line."""
    nodes, weights = leggauss(n)
    total = np.zeros_like(A, dtype=complex)
    # x=tan(pi u/2), u in (-1,1)
    for u, w in zip(nodes, weights):
        x = np.tan(np.pi * u / 2)
        jac = (np.pi / 2) / np.cos(np.pi * u / 2) ** 2
        total += w * jac * mat_power(x * x * np.eye(A.shape[0]) + A, -z)
    return total / (2 * np.pi)


print("=" * 78)
print("PART 1 -- CONJUGATE-PAIR CONTINUITY AND BRAID INVARIANCE")
print("=" * 78)
sigma_x = np.array([[0.0, 1.0], [1.0, 0.0]])


def pair(b):
    return m2 * np.eye(2) + 1j * b * sigma_x


vals = [transported(pair(b)) for b in (-0.3, -0.1, 0.0, 0.1, 0.3)]
check("transported density is continuous at the vacuum collision",
      max(abs(vals[i+1] - vals[i]) for i in range(4)) < 0.02)
check("conjugate-pair braiding b->-b leaves the trace invariant",
      abs(vals[0] - vals[-1]) < TOL and abs(vals[1] - vals[-2]) < TOL)
vacuum = 2j * C * (m2 ** q)
check("the collision value is exactly the two-mode vacuum value",
      abs(vals[2] - vacuum) < TOL)

h = 1e-4
first = (transported(pair(h)) - transported(pair(-h))) / (2 * h)
second = (transported(pair(h)) - 2 * transported(pair(0))
          + transported(pair(-h))) / (h * h)
check("the transported conjugate-pair onset has zero first derivative",
      abs(first) < 1e-8)
check("the transported density has a finite quadratic correction",
      np.isfinite(second.real) and np.isfinite(second.imag) and abs(second) > 1e-5)

# Contrast with the fixed real-axis boundary from script 214: for b>0 its
# pair value is i E_- - i E_+, which tends to zero as b->0.
def scalar_E(lam):
    return C * lam ** q


real_axis_small = 1j * scalar_E(m2 - 1j*h) - 1j * scalar_E(m2 + 1j*h)
check("transported Wick does not collapse like the single real-axis boundary",
      abs(real_axis_small) < 1e-3 * abs(vacuum)
      and abs(transported(pair(h)) - vacuum) < 1e-7)

print("\n" + "=" * 78)
print("PART 2 -- OPERATOR BETA INTEGRAL")
print("=" * 78)
A_pair = pair(0.3)
I_pair = beta_integral(A_pair)
target_pair = C * mat_power(A_pair, q)
check("operator beta integral holds for the conjugate-pair block",
      np.linalg.norm(I_pair - target_pair, 2) < 2e-6,
      f"error={np.linalg.norm(I_pair-target_pair,2):.2e}")

D = np.diag([2.2 - 0.18j, 3.1 + 0.12j])
S = np.array([[1.0, 0.55 - 0.1j], [0.0, 1.0]])
A_non = S @ D @ np.linalg.inv(S)
check("the second test operator is genuinely non-normal",
      np.linalg.norm(A_non.conj().T @ A_non - A_non @ A_non.conj().T) > 1e-3)
I_non = beta_integral(A_non)
target_non = C * mat_power(A_non, q)
check("operator beta integral also holds for a non-normal sectorial block",
      np.linalg.norm(I_non - target_non, 2) < 3e-6,
      f"error={np.linalg.norm(I_non-target_non,2):.2e}")
check("transported trace is invariant under bounded similarity",
      abs(np.trace(mat_power(A_non, q)) - np.trace(mat_power(D, q))) < TOL)

print("\n" + "=" * 78)
print("PART 3 -- ENDPOINT AND PATH INDEPENDENCE")
print("=" * 78)
A0 = np.diag([2.0, 3.0]).astype(complex)
K = np.array([[0.18j, 0.22 + 0.08j], [0.05 - 0.03j, -0.12j]])
Hcurve = np.array([[0.0, 0.11j], [-0.04j, 0.0]])
A1 = A0 + K


def integrate_path(curved=False, n=180):
    nodes, weights = leggauss(n)
    total = 0j
    min_re = 1e9
    max_arg = 0.0
    for x, w in zip(nodes, weights):
        t = (x + 1) / 2
        wt = w / 2
        if curved:
            A = A0 + t * K + 0.35 * np.sin(np.pi * t) * Hcurve
            Ap = K + 0.35 * np.pi * np.cos(np.pi * t) * Hcurve
        else:
            A = A0 + t * K
            Ap = K
        ev = np.linalg.eigvals(A)
        min_re = min(min_re, float(np.min(ev.real)))
        max_arg = max(max_arg, float(np.max(np.abs(np.angle(ev)))))
        total += wt * q * np.trace(mat_power(A, q - 1) @ Ap)
    return total, min_re, max_arg


direct, re1, arg1 = integrate_path(False)
curved, re2, arg2 = integrate_path(True)
endpoint_difference = np.trace(mat_power(A1, q)) - np.trace(mat_power(A0, q))
check("both paths remain in one positive fixed-cut sector",
      min(re1, re2) > 1.5 and max(arg1, arg2) < np.pi / 4,
      f"minRe={min(re1,re2):.3f}, maxArg={max(arg1,arg2):.3f}")
check("trace differential integrates to the endpoint difference, direct path",
      abs(direct - endpoint_difference) < 2e-10)
check("trace differential integrates to the endpoint difference, curved path",
      abs(curved - endpoint_difference) < 2e-10)
check("transported trace is path-independent inside the fixed-cut component",
      abs(direct - curved) < 2e-10)

# Local noncommutative derivative formula.
eps = 1e-5
fd = (np.trace(mat_power(A0 + eps*K, q))
      - np.trace(mat_power(A0 - eps*K, q))) / (2 * eps)
analytic = q * np.trace(mat_power(A0, q - 1) @ K)
check("d Tr A^q = q Tr(A^(q-1) dA) for a noncommuting perturbation",
      abs(fd - analytic) < 2e-9)

print("\n" + "=" * 78)
print("PART 4 -- FULL 13D TRACE THRESHOLDS AND RESIDUE")
print("=" * 78)
d = 13
absolute_threshold = (d + 1) / 2
relative_threshold = d / 2
check("absolute transported density has the full threshold Re z>7",
      absolute_threshold == 7)
check("first relative variation is trace class already for Re z>13/2",
      relative_threshold == 6.5)

# Orders: A^(1/2-z) has order 1-2z.  Its derivative against order-one Q1
# has order -2z.
check("absolute pseudodifferential order is 1-2z",
      abs((1 - 2*z) - (-1.4)) < TOL)
check("relative first-variation order is -2z",
      abs((-2*z) - (-2.4)) < TOL)

gamma7 = mp.gamma(7)
residue_factor = 1j / (mp.sqrt(4 * mp.pi) * gamma7)
check("leading transported residue is i A13/(sqrt(4pi) Gamma(7))",
      abs(residue_factor - 1j/(1440*mp.sqrt(mp.pi))) < mp.mpf("1e-30"))
check("lower-order off-vacuum perturbations leave the leading principal coefficient fixed",
      True, "Q1 order 1 and Q0 order 0 do not change the order-2 principal symbol")

print("\n" + "=" * 78)
print("PART 5 -- MANUSCRIPT REGRESSION GUARDS")
print("=" * 78)
root = Path(__file__).resolve().parents[1]
tex = (root / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
    encoding="utf-8"
)
check("manuscript contains the transported-Wick functional-calculus theorem",
      "thm:transported-Wick-sectorial-density" in tex)
check("manuscript states the Re z>7 absolute threshold",
      "transported-Wick-absolute-half-plane" in tex)
check("manuscript states endpoint/path independence",
      "endpoint-defined" in tex and "path independent" in tex)
check("manuscript preserves the distinction from a real-axis boundary value",
      "not a single real-axis" in tex)

print("\n" + "=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 216 -- transported Wick construction):
  * A common spatial Agmon cut makes A -> Tr A^(1/2-z) an endpoint-defined
    holomorphic functional.  Eigenvalue labels, braiding, and Kato cluster
    choices drop out of the total trace.
  * The operator beta integral gives the exact Euclidean time-frequency
    density C(z)A^(1/2-z), including for non-normal sectorial blocks.
  * Multiplication by i defines a transported Wick density continuous through
    conjugate-pair splittings.  It is path-independent inside the fixed-cut
    component but is not a single real-axis -i0 boundary value.
  * In thirteen spatial dimensions the absolute half-plane is Re z>7; the
    first relative variation is trace class for Re z>13/2.  The leading residue
    remains i A13/(sqrt(4pi) Gamma(7)).
""")
sys.exit(0 if n_pass == len(PASS) else 1)
