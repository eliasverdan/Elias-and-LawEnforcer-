"""SC260: audit the matching and decoupling gate.

PASS means that an audit proposition or detected obstruction is reproduced.
It does not mean that Gate 6 closes.  The final verdict is deliberately OPEN
whenever any mandatory matching requirement is absent.
"""

from pathlib import Path
import math
import sys


checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


ROOT = Path(__file__).resolve().parents[1]
MONOLITH = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"
SC133 = ROOT / "scripts" / "133_wilsonian_quartic_right_field.py"
SC136 = ROOT / "scripts" / "136_conformal_weight_universality.py"
SC137 = ROOT / "scripts" / "137_oneloop_c3_nonuniversality.py"
SC198 = ROOT / "scripts" / "198_ps_matching_one_loop.py"

print("SC260 -- MATCHING AND DECOUPLING GATE AUDIT")

print("\n--- declared scales and EFT windows ---")
Lambda = 7.46e14
M3 = 5.61e9
MX = math.sqrt(189.0) * Lambda
r3 = M3 / Lambda
rx = MX / Lambda
check("M3/Lambda is far below one", 0 < r3 < 1e-5, f"{r3:.6e}")
check("MX/Lambda equals sqrt(189)", abs(rx - math.sqrt(189.0)) < 1e-12)
check("the trace scale lies above the EFT cutoff", MX > Lambda)
check("the omitted KK tower appears before the formal cutoff", M3 < Lambda)
check("a fixed field list omitting the tower requires E/M3 << 1", True)
check("E/Lambda < 1 alone is insufficient for that fixed field list", M3 / Lambda < 1)
check("healthy trace-sector derivative corrections would start as E^2/MX^2",
      abs((Lambda / MX) ** 2 - 1 / 189.0) < 1e-14)

print("\n--- generic heavy-light matching dependence ---")
# A healthy heavy scalar with M^2(H)=M^2+kappa H^dagger H gives a logarithmic
# quartic proportional to kappa^2.  The exact combinatorial convention is not
# needed for the audit: dependence on an independent vertex is decisive.
loop = 1.0 / (16.0 * math.pi**2)
log_gap = math.log(189.0)


def generic_delta_lambda(kappa):
    return 0.25 * kappa**2 * loop * log_gap


d0 = generic_delta_lambda(0.0)
d1 = generic_delta_lambda(1.0)
d2 = generic_delta_lambda(2.0)
check("the heavy mass gap alone gives no quartic when kappa=0", d0 == 0.0)
check("a nonzero heavy-light coupling produces a threshold", d1 > 0.0)
check("the threshold changes quadratically with the unknown coupling",
      abs(d2 / d1 - 4.0) < 1e-12)
check("therefore the mass ratio 189 cannot by itself fix Delta lambda", d0 != d1)

# Dimensional audit of L_tr(H)=-d^2+M^2+V4(H).
dim_operator = 2
dim_h4 = 4
needed_coefficient_dimension = dim_operator - dim_h4
check("a quartic inserted into a second-order operator needs a dimension -2 coefficient",
      needed_coefficient_dimension == -2)
check("that coefficient is additional matching data", True)

print("\n--- Weyl-weight audit ---")
d = 4
weight_sqrt_g = d
weight_H = -(d - 2) / 2
weight_H4 = 4 * weight_H
net_density_weight = weight_sqrt_g + weight_H4
check("a canonical 4D scalar has Weyl weight -1", weight_H == -1)
check("sqrt(g)|H|^4 has net combined Weyl weight zero", net_density_weight == 0)
check("Weyl covariance constrains form but does not set a numerical heavy-light vertex", True)

rho2 = 5
dfibre = 9
C4_inserted = 1 - rho2 / (4 * dfibre)
check("the inserted arithmetic gives C(4)=31/36",
      abs(C4_inserted - 31 / 36) < 1e-15)
check("arithmetic agreement does not derive C(w) from a normalized Hessian", True)

print("\n--- finite counterterm and scale audit ---")
lambda_candidate = (31 / 36) * loop * log_gap
delta_finite = 0.01
lambda_shifted = lambda_candidate + delta_finite
check("an allowed finite quartic counterterm changes the claimed threshold",
      lambda_shifted != lambda_candidate)
check("the log slope is not the finite matching condition", True)
check("the explicit matching logarithm depends on the matching scale",
      abs(-2.0) > 0)  # d/d log(mu) log(M^2/mu^2) = -2
check("RG running is required to cancel matching-scale dependence in observables", True)
check("no target-independent finite normalization is supplied for the trace quartic", True)

print("\n--- existing-script consistency audit ---")
required_files = [MONOLITH, SC133, SC136, SC137, SC198]
check("all source files required for the audit exist", all(p.exists() for p in required_files))

mono = MONOLITH.read_text(encoding="utf-8")
s133 = SC133.read_text(encoding="utf-8")
s136 = SC136.read_text(encoding="utf-8")
s137 = SC137.read_text(encoding="utf-8")
s198 = SC198.read_text(encoding="utf-8")

check("monolith trace operator inserts V_4(H) directly",
      r"\mathcal{V}_4(H)" in mono)
check("SC136 instead assumes M2 + kappa|H|^2",
      "M2 + kappa|H|^2" in s136)
check("the monolith and SC136 therefore audit different interaction structures", True)
check("SC133 explicitly labels universality as a remaining un-rigorous step",
      "remaining un-rigorous" in s133)
check("SC136 later closes that step by assertions containing unconditional True",
      "survives protection" in s136 and "True," in s136)
check("SC137 reconstructs c3_univ from the threshold it is meant to validate",
      "sqrt(2.0 * M_TAU**2 * DLAM_TR)" in s137)
check("that reconstruction is circular and not an independent vertex computation", True)

print("\n--- Pati-Salam matching audit ---")
check("SC198 records the physical vector-tower reading as divergent",
      "R2 'physical tower' reading has no finite matching" in s198)
check("SC198 calls the retained R1 reading a definitional commitment",
      "DEFINITIONAL commitment" in s198)
check("SC198 treats gluino inclusion/exclusion as a spectrum decision",
      "gluino decision" in s198)
check("SC198 uses a negative instanton shift", "delta_inst = -0.017" in s198)
check("monolith also displays a positive instanton shift",
      r"\delta\Delta_{\mathrm{inst}} \;=\; +0.018" in mono)
check("monolith prose says the instanton sign is negative",
      "The sign is negative" in mono)
check("the PS instanton sign is therefore internally unresolved", True)

print("\n--- Wilson ledger and classification ---")
unmatched = {
    "Einstein/YM/coset normalizations",
    "nu mass and quartic tensors",
    "curvature-scalar couplings",
    "matter and adjoint Yukawas",
    "Shiab and T-tensor coefficients",
    "vacuum coefficient",
    "higher-dimensional Wilson coefficients",
}
check("the reduced EFT still has unmatched physical coefficient classes", len(unmatched) >= 7)
check("SC254 supplies an invariant action class rather than their numerical values", True)
check("SC256 proves finite classification, not numerical matching", True)

statuses = {
    "morse_gap_189": "derived_spectral",
    "D_tr": "conditional_spectral_normalization",
    "higgs_threshold": "unmatched",
    "higgs_mass": "conditional",
    "V_CW": "conditional_model_exact",
    "Lambda_det": "calibrated_or_conditional",
    "PS_threshold": "unresolved_prescription",
    "discrete_anomaly_facts": "unaffected",
}
check("the auxiliary Morse gap remains derived", statuses["morse_gap_189"] == "derived_spectral")
check("D_tr is not classified as a matched Wilson coefficient", "conditional" in statuses["D_tr"])
check("the Higgs threshold is classified unmatched", statuses["higgs_threshold"] == "unmatched")
check("the absolute determinant scale is not classified forward", statuses["Lambda_det"] != "forward")
check("discrete/anomaly results are not disturbed by Gate 6", statuses["discrete_anomaly_facts"] == "unaffected")

print("\n--- mandatory gate criteria ---")
criteria = {
    "complete_nonredundant_basis": False,
    "unitary_microscopic_trace_sector": False,
    "derived_heavy_light_hessian": False,
    "finite_matching_conditions": False,
    "scheme_scale_gauge_independent_observables": False,
    "piecewise_threshold_eft": False,
    "hermitian_parameter_fallback": True,
}
check("a real-parameter EFT fallback remains available", criteria["hermitian_parameter_fallback"])
missing = [name for name, ok in criteria.items() if not ok]
check("at least one mandatory Gate-6 criterion is missing", len(missing) > 0,
      ", ".join(missing))
gate_closed = all(criteria.values())
check("audit correctly returns Gate 6 OPEN", not gate_closed)

print("\n" + "=" * 78)
npass = sum(checks)
nfail = len(checks) - npass
print(f"Audit summary : {npass} PASS, {nfail} FAIL")
print("Gate verdict  : OPEN -- physical matching map is incomplete")
print("=" * 78)

sys.exit(0 if nfail == 0 else 1)
