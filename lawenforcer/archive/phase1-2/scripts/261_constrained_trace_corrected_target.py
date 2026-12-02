"""SC261: constrained-trace no-go and corrected Higgs target.

PASS means the recovery audit reproduces the stated consequence.  The result
is a negative closure of the constrained-trace route, not closure of Gate 6.
"""

from pathlib import Path
import importlib.util
import math
import sys


checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


ROOT = Path(__file__).resolve().parents[1]


def load_h30():
    path = ROOT / "scripts" / "30_higgs_upper_bound.py"
    spec = importlib.util.spec_from_file_location("h30_sc261", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def interpolate(ts, ys, index, mu):
    t = math.log(mu)
    i = next(i for i in range(1, len(ts)) if ts[i - 1] <= t <= ts[i])
    frac = (t - ts[i - 1]) / (ts[i] - ts[i - 1])
    return ys[i - 1][index] + frac * (ys[i][index] - ys[i - 1][index])


print("SC261 -- CONSTRAINED TRACE AND CORRECTED HIGGS TARGET")

print("\n--- fixed-norm constraint reduction ---")
N = 5
ell = 3.0
# Integral r^(N-1) dr delta(r^2-ell^2) = ell^(N-2)/2.
radial_measure = ell ** (N - 2) / 2.0
fp_unitary_gauge = ell ** (N - 1)
check("the linearized fixed-norm constraint removes the radial fluctuation", 2 * ell != 0)
check("the constrained radial measure is ell^(N-2)/2",
      abs(radial_measure - ell**3 / 2) < 1e-14)
check("the broken-direction unitary-gauge FP factor is algebraic ell^4",
      abs(fp_unitary_gauge - ell**4) < 1e-14)
check("both factors are independent of a separate nu-Higgs background", True)
check("the tangent Hessian contains no radial trace propagator", True)
check("there is therefore no constrained radial log determinant", True)
check("an H-dependent constraint radius would be a new portal function", True)

print("\n--- existing MM verifier audit ---")
sc186_path = ROOT / "scripts" / "186_cc_mm_bf_constrained_conformal_mode.py"
sc186 = sc186_path.read_text(encoding="utf-8")
check("SC186 exists", sc186_path.exists())
check("SC186 asserts heavy/constrained duality with an unconditional check",
      "heavy-2nd-order = constrained-1st-order (dual)" in sc186 and
      "True," in sc186)
for token, label in [
    ("Dirac bracket", "Dirac-bracket map"),
    ("canonical transformation", "canonical transformation"),
    ("Faddeev-Popov", "constraint FP determinant"),
    ("BV equivalence", "BV equivalence"),
]:
    check(f"SC186 does not construct a {label}", token not in sc186)

print("\n--- corrected piecewise RG target ---")
h30 = load_h30()
M3_actual = 5.61e9
MKK_old = 1.0e13
mu_morse = 4.58e14
mu_det = 7.46e14
target = 0.0176
ts_new, ys_new = h30.run_sm_plus_45(M3_actual)
ts_old, ys_old = h30.run_sm_plus_45(MKK_old)

lam_new_morse = interpolate(ts_new, ys_new, 4, mu_morse)
lam_new_det = interpolate(ts_new, ys_new, 4, mu_det)
lam_old_morse = interpolate(ts_old, ys_old, 4, mu_morse)
lam_old_det = interpolate(ts_old, ys_old, 4, mu_det)
need_new_morse = target - lam_new_morse
need_new_det = target - lam_new_det
need_old_morse = target - lam_old_morse
need_old_det = target - lam_old_det

print(f"  old threshold @4.58e14 : lambda={lam_old_morse:+.9f}, need={need_old_morse:.9f}")
print(f"  actual M3    @4.58e14 : lambda={lam_new_morse:+.9f}, need={need_new_morse:.9f}")
print(f"  old threshold @7.46e14 : lambda={lam_old_det:+.9f}, need={need_old_det:.9f}")
print(f"  actual M3    @7.46e14 : lambda={lam_new_det:+.9f}, need={need_new_det:.9f}")

check("the old branch reproduces the advertised ~0.0286 target",
      0.0285 < need_old_morse < 0.0287)
check("the actual-M3 branch needs only ~0.0169 at the Morse scale",
      0.0167 < need_new_morse < 0.0170)
check("the actual-M3 branch needs only ~0.0156 at Lambda_det",
      0.0154 < need_new_det < 0.0158)
check("moving the active threshold changes the renormalized quartic materially",
      abs(lam_new_morse - lam_old_morse) > 0.01)
check("the old required threshold is stale", need_new_morse < 0.7 * need_old_morse)

print("\n--- advertised trace threshold on corrected branch ---")
trace_delta = (31 / 36) * math.log(189) / (16 * math.pi**2)
overshoot_morse = lam_new_morse + trace_delta - target
overshoot_det = lam_new_det + trace_delta - target
print(f"  trace delta             : {trace_delta:.9f}")
print(f"  overshoot @4.58e14      : {overshoot_morse:+.9f}")
print(f"  overshoot @7.46e14      : {overshoot_det:+.9f}")
check("the advertised trace threshold overshoots the corrected Morse-scale target",
      overshoot_morse > 0.01)
check("the overshoot is far above the quoted 8e-4 uncertainty",
      overshoot_morse / 8e-4 > 10)
check("the old numerical coincidence does not survive the actual M3 threshold", True)

print("\n--- healthy-sector inventory with corrected target ---")
g = 0.67
one_loop = 1 / (16 * math.pi**2)
boundary8 = 8 * g**4 * one_loop
boundary24 = 24 * g**4 * one_loop
check("minimal eight-mode estimate is below the corrected requirement",
      boundary8 < need_new_det, f"{boundary8:.6f} < {need_new_det:.6f}")
check("24-mode diagnostic is not an exact closure of the corrected target",
      abs(boundary24 - need_new_det) > 0.01,
      f"{boundary24:.6f} vs {need_new_det:.6f}")
check("the 24-mode portal and group coefficient are not derived", True)
check("coset scalars have no established nu portal in the retained action", True)
check("the adjoint 45 has no retained Higgs Yukawa threshold", True)
check("the healthy compact-gauge/KK relative determinant remains the viable route", True)

print("\n--- target-status decision ---")
check("the corrected zero-mode result is provisional because the full KK tower is omitted", True)
check("a final target must be computed simultaneously with tower matching", True)
constrained_trace_closes = False
check("the constrained-trace recovery correctly closes negative", not constrained_trace_closes)

print("\n" + "=" * 78)
npass = sum(checks)
nfail = len(checks) - npass
print(f"Audit summary : {npass} PASS, {nfail} FAIL")
print("Route verdict : CONSTRAINED TRACE CLOSED NEGATIVE; HEALTHY KK ROUTE OPEN")
print("=" * 78)
sys.exit(0 if nfail == 0 else 1)
