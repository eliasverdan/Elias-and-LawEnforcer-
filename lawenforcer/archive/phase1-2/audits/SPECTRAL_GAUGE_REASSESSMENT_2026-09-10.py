"""Independent bounded replay of historical gauge matching, without imports/runs.

Reads constants from script 426 as syntax, never executes historical code.
No contemporary data fit, higher-loop calculation or corrected physical spectrum.
"""
import ast
from fractions import Fraction as Q
import hashlib
import json
from math import exp, log, pi, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "scripts" / "426_g6p_coupling_relation.py"
TREE = ast.parse(SOURCE.read_text(encoding="utf-8"))


def literal(node):
    if isinstance(node, ast.Constant):
        return node.value if isinstance(node.value, str) else Q(str(node.value))
    if isinstance(node, (ast.List, ast.Tuple)):
        return [literal(x) for x in node.elts]
    if isinstance(node, ast.Dict):
        return {literal(k): literal(v) for k, v in zip(node.keys, node.values)}
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -literal(node.operand)
    if isinstance(node, ast.BinOp):
        x, y = literal(node.left), literal(node.right)
        if isinstance(node.op, ast.Div):
            return x / y
        if isinstance(node.op, ast.Mult):
            return x * y
        if isinstance(node.op, ast.Add):
            return x + y
        if isinstance(node.op, ast.Sub):
            return x - y
    if (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
            and isinstance(node.func.value, ast.Name)
            and node.func.value.id == "np" and node.func.attr == "array"
            and len(node.args) == 1 and not node.keywords):
        return literal(node.args[0])
    raise ValueError(ast.dump(node))


def source_constant(name):
    for node in TREE.body:
        if not isinstance(node, ast.Assign) or len(node.targets) != 1:
            continue
        target = node.targets[0]
        if isinstance(target, ast.Name) and target.id == name:
            return literal(node.value)
        if isinstance(target, ast.Tuple):
            names = [x.id for x in target.elts if isinstance(x, ast.Name)]
            if name in names:
                return literal(node.value)[names.index(name)]
    raise KeyError(name)


checks = {}


def check(name, condition):
    checks[name] = bool(condition)
    assert condition, name


g_low = [float(x) for x in source_constant("G_LOW")]
bsm = source_constant("B_GAUGE")
forks = source_constant("FORKS")
M = float(source_constant("M_KK"))
U = float(source_constant("LAM_DET"))
mu0 = float(source_constant("MU0"))
g4 = float(source_constant("G4L"))
gr = float(source_constant("GRc"))
t, u = log(M / mu0), log(U / M)
alpha0 = [4 * pi / g**2 for g in g_low]
alphaM = [a - float(b) * t / (2 * pi) for a, b in zip(alpha0, bsm)]
DL = alpha0[1] - alpha0[2]
DR = (5 / 3) * (alpha0[0] - alpha0[2])
required = DR - DL
indices16 = [2 * Q(1, 2) + 2 * Q(1, 2), 4 * Q(1, 2), 4 * Q(1, 2)]
check("equal_half_spin_indices", indices16 == [2, 2, 2])

# One-loop coefficient b=-11 C_A/3 +2 sum(T_Weyl)/3 +sum(T_complex)/3.
# Three 16s; complex (1,2,2) and (4bar,1,2).
minimal_derived = [-Q(11, 3) * c + Q(2, 3) * 6 + Q(1, 3) * s
                   for c, s in zip([4, 2, 2], [1, 1, 3])]
check("minimal_beta_table_from_declared_representations", minimal_derived == forks["perturbative minimal"])
diffs = {name: {"L_minus_4": str(bL - b4), "R_minus_L": str(bR - bL)}
         for name, (b4, bL, bR) in forks.items()}
check("gate446_wrong_difference_identified", diffs["perturbative minimal"]["L_minus_4"] == "22/3" and diffs["perturbative H15-content"]["L_minus_4"] == "7" and diffs["perturbative minimal"]["R_minus_L"] == "2/3")

rows = []
for name, (b4, bL, bR) in forks.items():
    for wname, wfactor in [("w=MKK", 1), ("mX=MKK", sqrt(2) / g4)]:
        x, r = log(g4 * wfactor / sqrt(2)), log(gr * wfactor / sqrt(2))
        threshold_DL = (1 - 21 * x) / (12 * pi)
        threshold_DR = (-3 + 21 * x + 42 * r) / (12 * pi)
        pred_DL = float(bL - b4) * u / (2 * pi) + threshold_DL + float(bsm[1] - bsm[2]) * t / (2 * pi)
        pred_DR = float(bR - b4) * u / (2 * pi) + threshold_DR + (5 / 3) * float(bsm[0] - bsm[2]) * t / (2 * pi)
        pred = pred_DR - pred_DL
        rows.append({"fork": name, "w_id": wname, "D_L": pred_DL, "D_R": pred_DR,
                     "D_R_minus_D_L": pred, "remaining_residual": required - pred})
band = [min(r["D_R_minus_D_L"] for r in rows), max(r["D_R_minus_D_L"] for r in rows)]
check("historical_fixed_model_mismatch_reproduced", 38 < band[0] < 39 and 41 < band[1] < 42 and 61 < required < 62)
mid = sum(band) / 2
alpha_s_equivalent = 1 / (1.5 * ((5 / 3) * alpha0[0] - alpha0[1] - mid))

pair_crossings = {}
for name, (b4, bL, bR) in forks.items():
    db = float(bL - b4)
    if db == 0:
        continue
    log_cross = 2 * pi * (alphaM[1] - alphaM[2]) / db
    pair_crossings[name] = {"log_mu_over_M": log_cross, "mu_GeV": M * exp(log_cross),
                           "scope": "Tree matching at M, fixed historical running; a pair crossing only."}
check("corrected_pair_crossings_below_old_cutoff", all(8 < x["log_mu_over_M"] < 10 and x["mu_GeV"] < U for x in pair_crossings.values()))
check("original_conformal_fork_has_constant_gaps", forks["conformal (committed primary)"] == [0, 0, 0])

arM = (5 / 3) * alphaM[0] - (2 / 3) * alphaM[2]
rl_required = arM - alphaM[1]
rl_available = float(forks["perturbative minimal"][2] - forks["perturbative minimal"][1]) * u / (2 * pi)
check("right_left_running_shortfall_remains", rl_required > 20 and rl_available < 1.5)

# Diagnostic only: relax BOTH historical scales and discard finite thresholds.
# Solve the two independent difference equations for t=log(M/mu0), u=log(U/M).
# This uses all three measured anchors to fit scales; it is NOT a prediction.
two_scale = {}
for name, (b4, bL, bR) in forks.items():
    if bL == b4:
        continue
    A = float(bsm[1] - bsm[2]) / (2 * pi)
    B = float(bL - b4) / (2 * pi)
    C = (5 / 3) * float(bsm[0] - bsm[2]) / (2 * pi)
    D = float(bR - b4) / (2 * pi)
    det = A * D - B * C
    tf, uf = (DL * D - B * DR) / det, (A * DR - DL * C) / det
    fittedM, fittedU = mu0 * exp(tf), mu0 * exp(tf + uf)
    a4_at_M = alpha0[2] - float(bsm[2]) * tf / (2 * pi)
    aU = a4_at_M - float(b4) * uf / (2 * pi)
    residual = max(abs(A * tf + B * uf - DL), abs(C * tf + D * uf - DR))
    two_scale[name] = {"log_M_over_mu0": tf, "log_U_over_M": uf,
                       "M_GeV": fittedM, "U_GeV": fittedU,
                       "g_U": sqrt(4 * pi / aU), "difference_equation_residual": residual,
                       "scope": "Threshold-free, one-loop fit with both scales free; no dynamical scale derivation."}
check("two_free_scale_diagnostic_positive_ordered_solution", all(x["log_M_over_mu0"] > 0 and x["log_U_over_M"] > 0 and x["difference_equation_residual"] < 1e-10 for x in two_scale.values()))

# Common correction to PS inverse couplings cancels from both differences.
common = Q(37, 5)
check("common_spectral_normalization_cannot_change_differences", common - common == 0 and Q(5, 3) * (Q(3, 5) * common + Q(2, 5) * common - common) == 0)

sources = [SOURCE, ROOT / "scripts" / "446_g6p_reinterpretation.py", Path(__file__)]
result = {
    "scope": "Historical-input consistency audit; not a present data fit or a physical rescue.",
    "checks": checks, "passed": sum(checks.values()), "total": len(checks),
    "exact_beta_differences": diffs,
    "fixed_scales_GeV": {"M_KK": M, "Lambda": U},
    "historical_low_scale_D_R_minus_D_L": required,
    "replayed_prediction_range": band,
    "historical_alpha_s_equivalent": alpha_s_equivalent,
    "historical_alpha_s_anchor": 1 / alpha0[2],
    "fixed_card_rows": rows,
    "corrected_pair_crossings": pair_crossings,
    "right_left_at_fixed_M": {"required_tree_matching_gap": rl_required, "running_available": rl_available, "composition_gR": sqrt(4 * pi / arM)},
    "threshold_free_two_scale_diagnostic": two_scale,
    "source_sha256": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
}
Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
print(json.dumps(result, indent=2))
