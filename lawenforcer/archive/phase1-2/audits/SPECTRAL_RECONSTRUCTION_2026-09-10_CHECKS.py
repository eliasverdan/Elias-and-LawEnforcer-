"""Independent arithmetic/identity checks for the scale provenance reconstruction.

All formulas have conditional physical status in the companion notes. No old
script is imported or executed and no new physical spectrum is assumed.
"""
from fractions import Fraction as Q
import hashlib
import json
from math import exp, log, pi, sqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tmp" / "restriction_runtime_2026-09-09"))
import sympy as S

checks = {}


def check(name, condition):
    checks[name] = bool(condition)
    assert condition, name


# Radius stationarity for the supplied absolute potential, not a derived action.
t, C, D = S.symbols("t C D", real=True)
n, A = S.symbols("n A", positive=True)
potential = S.exp(-4 * t) * (C - D * t)
dV = S.diff(potential, t)
stationary = C / D + S.Rational(1, 4)
check("general_log_radius_stationarity", S.simplify(dV.subs(t, stationary)) == 0)
check("log_radius_local_minimum_if_D_positive", S.simplify(S.diff(potential, t, 2).subs(t, stationary) - 4 * D * S.exp(-4 * stationary)) == 0)
special = S.simplify(stationary.subs({C: A, D: A / n}))
check("assumed_exponent_sets_hierarchy", special == n + S.Rational(1, 4) and special.subs(n, 14) == Q(57, 4))

p, q = 9, 15
hessian = p * q
gap = p * (2 * q - p)
rho = sqrt(hessian) * exp(-57 / 4)
check("supplied_morse_scales_are_distinct", hessian == 135 and gap == 189 and q**2 == 225)
bound_excited = [k for k in range(1, 10) if k * p < q]
check("supplied_morse_has_one_excited_bound_level", bound_excited == [1])

# Finite-block analogy isolates the choice of an additional density normalization.
raw_block_det = Q(gap)**2
raw_bosonic_factor = 1 / sqrt(float(raw_block_det))
density_factor = gap**(-1 / 11)
check("determinant_multiplicativity_does_not_select_density_root", abs(raw_bosonic_factor - 1 / gap) < 1e-15 and abs(density_factor - raw_bosonic_factor) > 0.5)

Mplanck, alpha_s, MZ = 2.435e18, 0.1180, 91.1876
b1 = -477 / 2


def gauge_anchor(cutoff):
    alpha3_inv = 1 / alpha_s + 7 / (2 * pi) * log(rho * cutoff / MZ)
    alpha4_iso = sqrt(alpha3_inv**2 + b1 / (4 * pi**2) * log(1 / rho))
    return alpha3_inv, alpha4_iso


def solve_cutoff(v_cw):
    d_vac = exp(-v_cw) * density_factor
    lo, hi = log(1e10), log(1e18)

    def residual(log_cutoff):
        cutoff = exp(log_cutoff)
        return log_cutoff - log(Mplanck * d_vac) + pi / 12 * gauge_anchor(cutoff)[1]

    assert residual(lo) < 0 < residual(hi)
    for _ in range(110):
        mid = (lo + hi) / 2
        if residual(mid) > 0:
            hi = mid
        else:
            lo = mid
    cutoff = exp((lo + hi) / 2)
    return {"V_CW": v_cw, "D_vac": d_vac, "Lambda_GeV": cutoff,
            "M3_GeV": rho * cutoff, "log_equation_residual": residual(log(cutoff))}


cutoffs = {
    "early_calibrated_1p03": solve_cutoff(1.03),
    "rounded_model_0p50": solve_cutoff(0.50),
    "rational_model_977_over_1944": solve_cutoff(float(Q(977, 1944))),
}
check("historical_cutoff_equations_reproduced", abs(cutoffs["early_calibrated_1p03"]["Lambda_GeV"] / 4.970e14 - 1) < 0.01 and abs(cutoffs["rounded_model_0p50"]["Lambda_GeV"] / 7.46e14 - 1) < 0.001 and abs(cutoffs["rational_model_977_over_1944"]["Lambda_GeV"] / 7.445e14 - 1) < 0.001)
check("implicit_equation_residuals_small", all(abs(row["log_equation_residual"]) < 1e-12 for row in cutoffs.values()))
sensitivity_update = 7.46e14 * (exp(-977 / 1944) / exp(-0.50))**0.766
check("script197_sensitivity_update_reproduced", abs(sensitivity_update / 7.445e14 - 1) < 1e-4)

# Rebuild the preceding turn's explicitly threshold-free two-scale diagnostic.
mu0 = 172.69
low = [0.4632, 0.6478, 1.1666]
alpha0 = [4 * pi / g**2 for g in low]
DL, DR = alpha0[1] - alpha0[2], (5 / 3) * (alpha0[0] - alpha0[2])
bsm = [41 / 10, -19 / 6, -7]
As = (bsm[1] - bsm[2]) / (2 * pi)
Cs = (5 / 3) * (bsm[0] - bsm[2]) / (2 * pi)
ratio_tests = {}
for name, b4, bL, bR in [("minimal", -31 / 3, -3, -7 / 3), ("H15", -5, 2, 8 / 3)]:
    Bp, Dp = (bL - b4) / (2 * pi), (bR - b4) / (2 * pi)
    det = As * Dp - Bp * Cs
    tf, uf = (DL * Dp - Bp * DR) / det, (As * DR - DL * Cs) / det
    old_u = log(1 / rho)
    t_from_DL = (DL - Bp * old_u) / As
    t_from_DR = (DR - Dp * old_u) / Cs
    ratio_tests[name] = {
        "fitted_M_over_U": exp(-uf), "ratio_to_historical_M3_over_Lambda": exp(-uf) / rho,
        "formal_n_if_135_retained": uf - 0.25 + 0.5 * log(135),
        "fixed_old_ratio_log_M_from_DL": t_from_DL,
        "fixed_old_ratio_log_M_from_DR": t_from_DR,
        "scope": "Threshold-free running only; fit/sensitivity diagnostic, not a corrected dynamical scale.",
    }
check("common_cutoff_change_cannot_fit_both_channels_with_old_ratio", all(abs(v["fixed_old_ratio_log_M_from_DL"] - v["fixed_old_ratio_log_M_from_DR"]) > 5 for v in ratio_tests.values()))

# Vector masses of the separately selected local PS action at one declared w.
w, g4, gr = 5.61e9, 0.664, 0.570
vector_masses = {"m_X_GeV": g4 * w / sqrt(2), "m_WR_GeV": gr * w / sqrt(2),
                 "m_ZR_GeV": w * sqrt((gr**2 + 1.5 * g4**2) / 2)}
lambda_frozen = 7.445e14
trace_gap_mass = sqrt(189) * lambda_frozen
check("trace_gap_mass_not_local_leptoquark_mass", trace_gap_mass / vector_masses["m_X_GeV"] > 1e6)

# For the rank-one selector with Tr|dDelta|^2 kinetic normalization,
# coordinate Hessian entries 8 lambda w^2, 2 kappa w^2 divide by two.
lam, kap, w_s = S.symbols("lam kap w", positive=True)
x, y = S.symbols("x y", real=True)
radial_V = lam * ((w_s + x)**2 - w_s**2)**2
rank_V = lam * y**4 + kap * w_s**2 * y**2
check("local_selector_canonical_scalar_masses", S.diff(radial_V, x, 2).subs(x, 0) / 2 == 4 * lam * w_s**2 and S.diff(rank_V, y, 2).subs(y, 0) / 2 == kap * w_s**2)

sources = [
    ROOT / "scripts" / "104_lambda_det_reverse_engineering_audit.py",
    ROOT / "scripts" / "106_actual_dvac_w4_relative_determinant.py",
    ROOT / "scripts" / "197_vcw_next_digit_equivariant.py",
    ROOT / "scripts" / "342_m3_minimal_pati_salam_action.py",
    ROOT / "scripts" / "426_g6p_coupling_relation.py",
    Path(__file__),
]
result = {
    "scope": "Provenance/arithmetic checks of supplied prescriptions; no physical action or spectrum validation.",
    "checks": checks, "passed": sum(checks.values()), "total": len(checks),
    "historical_ratio_M3_over_Lambda": rho,
    "M3_from_frozen_7p445e14_GeV": rho * lambda_frozen,
    "cutoff_replays": cutoffs,
    "script197_sensitivity_update_GeV": sensitivity_update,
    "density_factor_189_minus_1_over_11": density_factor,
    "ordinary_finite_block_bosonic_factor": raw_bosonic_factor,
    "finite_potential_sensitivity": {"delta_C_over_A": 0.1, "M3_multiplier_at_fixed_D_A_over_14": exp(-1.4)},
    "ratio_compatibility_diagnostics": ratio_tests,
    "local_PS_vectors_at_w_equals_old_MKK": vector_masses,
    "supplied_Morse_first_excitation_mass_GeV": trace_gap_mass,
    "source_sha256": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
}
Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
print(json.dumps(result, indent=2))
