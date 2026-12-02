#!/usr/bin/env python3
"""Gate 738 -- scale-honest deck-resolved continuation to E6 A1 walls.

The certificate corrects Gate 687 in three ways:

* it follows warm-started KN solutions along registered paths;
* it diagonalizes exact deck-charge sectors before classifying modes; and
* it measures lightness by lambda / local median rather than an absolute
  threshold borrowed from a different spectral venue.

It writes the complete low-spectrum record to scripts/_738_payload.json.
No physical mass or trapping rate is inferred here.
"""

import hashlib
import json
import math
import os
import platform
from pathlib import Path

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np
import scipy
from scipy.optimize import linear_sum_assignment, minimize


ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "scripts"
G6 = ROOT / "gates" / "600-699"
G7 = ROOT / "gates" / "700-799"
OUT = HERE / "_738_payload.json"

ETA0 = np.array([0.9, -0.7, 0.0, 0.5, -1.1, 0.8, -0.6], dtype=float)
ACTIVE = [0, 1, 3, 4, 5, 6]
R0 = float(np.linalg.norm(ETA0))
EPS0 = 0.8
KERNEL_TOL = 1.0e-10
CLOSE_RHO = 1.0e-3
MOMENT_TOL = 1.0e-8
COMM_TOL = 1.0e-10
PURITY_TOL = 1.0e-10
OVERLAP_MIN = 0.50
OVERLAP_MARGIN_MIN = 0.05

CHECKS = []


def check(kind, name, condition, detail=""):
    ok = bool(condition)
    CHECKS.append((kind, name, ok, detail))
    print(("[PASS] " if ok else "[FAIL] ") + kind + ": " + name
          + ((" -- " + detail) if detail else ""), flush=True)
    return ok


def sha256_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def flat(path):
    return " ".join(path.read_text(encoding="utf-8", errors="replace").split())


def load_prelude(fname, marker):
    path = HERE / fname
    src = path.read_text(encoding="utf-8", errors="replace")
    ns = {"__name__": "g549_prelude", "__file__": str(path)}
    exec(compile(src[:src.index(marker)], str(path), "exec"), ns)
    return ns


G = load_prelude("549_pde_free_normalization.py", '\nprint("\\n=== regressions')
dagger = G["dagger"]
solve_point = G["solve_point"]
cost_and_grad = G["cost_and_grad"]
gamma_project = G["gamma_project"]
pack = G["pack"]
unpack_amb = G["unpack_amb"]
Zmat = G["Zmat"]


def amat(Bq, z1=0.0, z2=0.0):
    B1, B2, ii, jj = Bq
    A = np.zeros((96, 100), dtype=complex)
    A[:48, :48] = -(B2 - z2 * np.eye(48))
    A[:48, 48:96] = B1 - z1 * np.eye(48)
    A[:48, 96:] = ii
    A[48:, :48] = dagger(B1 - z1 * np.eye(48))
    A[48:, 48:96] = dagger(B2 - z2 * np.eye(48))
    A[48:, 96:] = dagger(jj)
    return A


def deck_operator():
    elems, RV, RW = G["elems"], G["RV"], G["RW"]
    kidx = None
    for k, elem in enumerate(elems):
        if (np.allclose(elem @ elem @ elem, np.eye(2), atol=1e-9)
                and not np.allclose(elem, np.eye(2), atol=1e-9)
                and G["coset_class"](elem) == 1):
            kidx = k
            break
    if kidx is None:
        raise RuntimeError("no order-three coset-one deck generator")
    gm, U, Wm = elems[kidx], RV[kidx], RW[kidx]
    D = np.zeros((100, 100), dtype=complex)
    D[:48, :48] = gm[0, 0] * U
    D[:48, 48:96] = gm[0, 1] * U
    D[48:96, :48] = gm[1, 0] * U
    D[48:96, 48:96] = gm[1, 1] * U
    D[96:, 96:] = Wm
    return D


D = deck_operator()
OMEGA = np.exp(2j * np.pi / 3)
IDENTITY100 = np.eye(100, dtype=complex)
PROJECTORS = {}
SECTOR_BASES = {}
for charge in range(3):
    Pq = (IDENTITY100 + OMEGA ** (-charge) * D
          + OMEGA ** (-2 * charge) * (D @ D)) / 3.0
    Pq = 0.5 * (Pq + dagger(Pq))
    ew, ev = np.linalg.eigh(Pq)
    PROJECTORS[charge] = Pq
    SECTOR_BASES[charge] = ev[:, ew > 0.5]


def cold_solve(vec7, seed):
    G["eta"][:] = vec7
    G["rng"] = np.random.default_rng(seed)
    *sol, fres = solve_point(EPS0)
    return tuple(sol), float(fres), "cold"


def warm_solve(vec7, Bq0):
    """Continue the previous equivariant solution; never cold-fallback."""
    G["eta"][:] = vec7
    Z = Zmat(EPS0)

    def fg(xr):
        xc = xr[:4992] + 1j * xr[4992:]
        f, G1, G2, Gi, Gj = cost_and_grad(*unpack_amb(xc), Z)
        grad = pack(G1, G2, Gi, Gj)
        return f, np.concatenate([2 * grad.real, 2 * grad.imag])

    x0 = pack(*Bq0)
    xr = np.concatenate([x0.real, x0.imag])
    fres = math.inf
    for _ in range(4):
        result = minimize(
            fg, xr, jac=True, method="L-BFGS-B",
            options={"maxiter": 4000, "ftol": 1e-18, "gtol": 1e-14},
        )
        xc = result.x[:4992] + 1j * result.x[4992:]
        Bq = gamma_project(*unpack_amb(xc))
        packed = pack(*Bq)
        xr = np.concatenate([packed.real, packed.imag])
        fres, *_ = cost_and_grad(*Bq, Z)
        if fres < 1e-16:
            break
    return tuple(Bq), float(fres), "warm"


def wall_projection(vec7, node):
    result = np.array(vec7, dtype=float)
    result[node] = 0.0
    active = result[ACTIVE]
    result[ACTIVE] = R0 * active / np.linalg.norm(active)
    result[2] = 0.0
    return result


def chord_point(start, wall, s):
    vec = (1.0 - s) * start + s * wall
    active = vec[ACTIVE]
    out = np.zeros(7, dtype=float)
    out[ACTIVE] = R0 * active / np.linalg.norm(active)
    return out


def spectral_analysis(Bq, fres):
    A = amat(Bq)
    M = dagger(A) @ A
    M = 0.5 * (M + dagger(M))
    sector = {}
    combined = []
    max_eigenvalue = max(float(np.linalg.eigvalsh(M)[-1]), np.finfo(float).tiny)

    for charge in range(3):
        Qq = SECTOR_BASES[charge]
        Mc = dagger(Qq) @ M @ Qq
        Mc = 0.5 * (Mc + dagger(Mc))
        values_raw, local_vectors = np.linalg.eigh(Mc)
        values = np.maximum(values_raw.real, 0.0)
        vectors = Qq @ local_vectors
        residuals_absolute = np.linalg.norm(M @ vectors - vectors * values_raw, axis=0)
        residuals_relative_max = residuals_absolute / max_eigenvalue
        projected_weights = np.sum(vectors.conj() * (PROJECTORS[charge] @ vectors), axis=0).real
        purity = np.abs(1.0 - projected_weights)
        charge_error = np.linalg.norm(D @ vectors - OMEGA ** charge * vectors, axis=0)
        sector[charge] = {
            "values": values,
            "raw_values": values_raw.real,
            "vectors": vectors,
            "residuals_absolute": residuals_absolute,
            "residuals_relative_max": residuals_relative_max,
            "purity": purity,
            "charge_error": charge_error,
        }
        for local_index, value in enumerate(values):
            combined.append((float(value), charge, local_index))

    combined.sort(key=lambda item: (item[0], item[1], item[2]))
    all_values = np.array([item[0] for item in combined], dtype=float)
    scale = float(np.median(all_values[4:]))
    if not np.isfinite(scale) or scale <= 0.0:
        raise RuntimeError("invalid local nonzero median scale")
    for charge in range(3):
        sector[charge]["ratios"] = sector[charge]["values"] / scale
        sector[charge]["residuals_rho"] = sector[charge]["residuals_absolute"] / scale

    kernel_rank = int(np.sum(all_values / scale < KERNEL_TOL))
    Z = Zmat(EPS0)
    moment_relative = math.sqrt(max(float(fres), 0.0)) / max(float(np.linalg.norm(Z)), 1e-300)
    commutator_relative = float(np.linalg.norm(D @ M - M @ D) / np.linalg.norm(M))
    return {
        "M": M,
        "sector": sector,
        "combined": combined,
        "scale": scale,
        "kernel_rank": kernel_rank,
        "moment_objective": float(fres),
        "moment_relative": moment_relative,
        "commutator_relative": commutator_relative,
        "minimum_raw_eigenvalue": float(min(np.min(sector[q]["raw_values"]) for q in range(3))),
        "maximum_low_eigensolver_relative_max": float(max(
            sector[q]["residuals_relative_max"][i]
            for _, q, i in combined[:24]
        )),
        "maximum_low_eigensolver_rho_error": float(max(
            sector[q]["residuals_rho"][i]
            for _, q, i in combined[:24]
        )),
        "maximum_charge_purity_error": float(max(
            np.max(sector[q]["purity"]) for q in range(3)
        )),
        "maximum_charge_eigenvector_error": float(max(
            np.max(sector[q]["charge_error"]) for q in range(3)
        )),
    }


def track_branches(points):
    """Assign fixed-sector branches between adjacent points by overlap."""
    previous_columns = {q: np.arange(SECTOR_BASES[q].shape[1], dtype=int) for q in range(3)}
    points[0]["branch_columns"] = {q: previous_columns[q].copy() for q in range(3)}
    points[0]["branch_overlap"] = {
        q: np.ones(SECTOR_BASES[q].shape[1]) for q in range(3)
    }
    points[0]["branch_margin"] = {
        q: np.ones(SECTOR_BASES[q].shape[1]) for q in range(3)
    }

    for index in range(1, len(points)):
        current_columns = {}
        overlaps_by_q = {}
        margins_by_q = {}
        for charge in range(3):
            prev_vectors_raw = points[index - 1]["analysis"]["sector"][charge]["vectors"]
            prev_vectors = prev_vectors_raw[:, previous_columns[charge]]
            current_vectors = points[index]["analysis"]["sector"][charge]["vectors"]
            overlaps = np.abs(dagger(prev_vectors) @ current_vectors) ** 2
            rows, cols = linear_sum_assignment(1.0 - overlaps)
            assignment = np.empty(len(rows), dtype=int)
            assignment[rows] = cols
            chosen = overlaps[np.arange(len(rows)), assignment]
            margin = np.empty(len(rows), dtype=float)
            for row in range(len(rows)):
                alternatives = np.delete(overlaps[row], assignment[row])
                second = float(np.max(alternatives)) if alternatives.size else 0.0
                margin[row] = float(chosen[row] - second)
            current_columns[charge] = assignment
            overlaps_by_q[charge] = chosen
            margins_by_q[charge] = margin
        points[index]["branch_columns"] = current_columns
        points[index]["branch_overlap"] = overlaps_by_q
        points[index]["branch_margin"] = margins_by_q
        previous_columns = current_columns

    for point in points:
        point["branches"] = {}
        point["local_to_branch"] = {}
        for charge in range(3):
            columns = point["branch_columns"][charge]
            inverse = {int(local): int(branch) for branch, local in enumerate(columns)}
            point["local_to_branch"][charge] = inverse
            sq = point["analysis"]["sector"][charge]
            point["branches"][charge] = [
                {
                    "branch": int(branch),
                    "lambda": float(sq["values"][local]),
                    "rho": float(sq["ratios"][local]),
                    "overlap": float(point["branch_overlap"][charge][branch]),
                    "overlap_margin": float(point["branch_margin"][charge][branch]),
                    "eigensolver_relative_max": float(sq["residuals_relative_max"][local]),
                    "eigensolver_rho_error": float(sq["residuals_rho"][local]),
                }
                for branch, local in enumerate(columns)
            ]


def low_twenty(point):
    rows = []
    for rank, (value, charge, local_index) in enumerate(point["analysis"]["combined"][4:24], start=1):
        sq = point["analysis"]["sector"][charge]
        rows.append({
            "rank_after_kernel": rank,
            "lambda": float(value),
            "rho": float(value / point["analysis"]["scale"]),
            "charge": int(charge),
            "branch": int(point["local_to_branch"][charge][local_index]),
            "charge_purity_error": float(sq["purity"][local_index]),
            "charge_eigenvector_error": float(sq["charge_error"][local_index]),
            "eigensolver_relative_max": float(sq["residuals_relative_max"][local_index]),
            "eigensolver_rho_error": float(sq["residuals_rho"][local_index]),
        })
    return rows


def run_path(path_name, start, wall, wall_node, points_count, seed, run_name):
    points = []
    Bq = None
    for index, s in enumerate(np.linspace(0.0, 1.0, points_count)):
        eta = chord_point(start, wall, float(s))
        if index == 0:
            Bq, fres, solve_kind = cold_solve(eta, seed)
        else:
            Bq, fres, solve_kind = warm_solve(eta, Bq)
        analysis = spectral_analysis(Bq, fres)
        points.append({
            "index": index,
            "s": float(s),
            "eta": eta,
            "wall_distance": float(abs(eta[wall_node]) / R0),
            "solve_kind": solve_kind,
            "analysis": analysis,
        })
    track_branches(points)
    return {
        "path": path_name,
        "run": run_name,
        "seed": int(seed),
        "points_count": points_count,
        "wall_node": int(wall_node),
        "points": points,
    }


def branch_curve(run, charge, branch):
    return np.array([
        point["branches"][charge][branch]["rho"] for point in run["points"]
    ], dtype=float)


def nearest_same_charge_error(primary, charge, branch, comparison, primary_indices):
    errors = []
    for comparison_index, primary_index in enumerate(primary_indices):
        target = primary["points"][primary_index]["branches"][charge][branch]["rho"]
        ratios = comparison["points"][comparison_index]["analysis"]["sector"][charge]["ratios"]
        ratios = ratios[ratios > KERNEL_TOL]
        errors.append(float(np.min(np.abs(ratios - target))))
    return max(errors) if errors else math.inf


def assess_branch(primary, coarse, seed_repeat, charge, branch):
    curve = branch_curve(primary, charge, branch)
    coarse_indices = list(range(0, len(primary["points"]), 2))
    refinement_error = nearest_same_charge_error(
        primary, charge, branch, coarse, coarse_indices
    )
    seed_error = nearest_same_charge_error(
        primary, charge, branch, seed_repeat, list(range(len(primary["points"])))
    )
    eigensolver_error = max(
        point["branches"][charge][branch]["eigensolver_rho_error"]
        for point in primary["points"]
    )
    empirical_error = max(refinement_error, seed_error, eigensolver_error)
    separation = math.inf
    overlaps = []
    margins = []
    for index, point in enumerate(primary["points"]):
        target = curve[index]
        other = np.array([
            row["rho"] for row in point["branches"][charge]
            if row["branch"] != branch and row["rho"] > KERNEL_TOL
        ])
        if other.size:
            separation = min(separation, float(np.min(np.abs(other - target))))
        if index:
            overlaps.append(point["branches"][charge][branch]["overlap"])
            margins.append(point["branches"][charge][branch]["overlap_margin"])
    descent = float(curve[0] - curve[-1])
    monotonic_violations = int(np.sum(curve[1:] > curve[:-1] + 2.0 * empirical_error))
    endpoint_factor = float(curve[-1] / curve[0])
    minimum_overlap = min(overlaps) if overlaps else 1.0
    minimum_overlap_margin = min(margins) if margins else 1.0
    isolated = bool(separation > 5.0 * empirical_error)
    unambiguous = bool(
        minimum_overlap >= OVERLAP_MIN
        and minimum_overlap_margin >= OVERLAP_MARGIN_MIN
        and isolated
    )
    closes = bool(
        monotonic_violations == 0
        and curve[-1] <= CLOSE_RHO
        and endpoint_factor <= 0.25
        and descent > 10.0 * empirical_error
        and unambiguous
    )
    return {
        "charge": charge,
        "branch": branch,
        "curve_rho": curve.tolist(),
        "rho_interior": float(curve[0]),
        "rho_wall": float(curve[-1]),
        "minimum_rho": float(np.min(curve)),
        "endpoint_factor": endpoint_factor,
        "descent": descent,
        "refinement_error": refinement_error,
        "independent_seed_error": seed_error,
        "eigensolver_error": eigensolver_error,
        "empirical_error": empirical_error,
        "minimum_same_charge_separation": float(separation),
        "minimum_overlap": float(minimum_overlap),
        "minimum_overlap_margin": float(minimum_overlap_margin),
        "monotonic_violations": monotonic_violations,
        "isolated": isolated,
        "unambiguous": unambiguous,
        "closes": closes,
    }


def assess_path(primary, coarse, seed_repeat):
    """Test every nonstructural charged branch; do not cherry-pick one."""
    branches = []
    for charge in (1, 2):
        dimension = len(primary["points"][0]["branches"][charge])
        for branch in range(dimension):
            curve = branch_curve(primary, charge, branch)
            if curve[0] > KERNEL_TOL:
                branches.append(assess_branch(
                    primary, coarse, seed_repeat, charge, branch
                ))
    if not branches:
        raise RuntimeError("no nonstructural charged branch")
    passing = [row for row in branches if row["closes"]]
    lightest = min(branches, key=lambda row: (
        row["rho_wall"], row["endpoint_factor"], row["charge"], row["branch"]
    ))
    strongest = min(branches, key=lambda row: (
        row["endpoint_factor"], row["rho_wall"], row["charge"], row["branch"]
    ))
    headline = min(passing, key=lambda row: row["rho_wall"]) if passing else lightest
    return {
        "closes": bool(passing),
        "headline_basis": "passing-lightest" if passing else "lowest-wall-rho",
        "headline": headline,
        "lightest_wall_branch": lightest,
        "strongest_fractional_descent": strongest,
        "passing_branches": [
            {"charge": row["charge"], "branch": row["branch"]} for row in passing
        ],
        "all_nonstructural_charged_branches": branches,
    }


def all_points(runs):
    for run in runs:
        yield from run["points"]


def minimum_nonstructural_charged_rho(run):
    minimum_value = math.inf
    for charge in (1, 2):
        dimension = len(run["points"][0]["branches"][charge])
        for branch in range(dimension):
            curve = branch_curve(run, charge, branch)
            if curve[0] > KERNEL_TOL:
                minimum_value = min(minimum_value, float(np.min(curve)))
    return minimum_value


def rounded(value):
    """Canonicalize floating output enough to suppress irrelevant BLAS ulps."""
    if isinstance(value, dict):
        return {str(key): rounded(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [rounded(item) for item in value]
    if isinstance(value, np.ndarray):
        return rounded(value.tolist())
    if isinstance(value, (np.floating, float)):
        number = float(value)
        if not math.isfinite(number):
            return str(number)
        return float(f"{number:.12e}")
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    return value


def serializable_run(run):
    result = {key: value for key, value in run.items() if key != "points"}
    result["points"] = []
    for point in run["points"]:
        analysis = point["analysis"]
        kernel_charges = {str(q): int(np.sum(analysis["sector"][q]["ratios"] < KERNEL_TOL))
                          for q in range(3)}
        result["points"].append({
            "index": point["index"],
            "s": point["s"],
            "eta": point["eta"],
            "wall_distance": point["wall_distance"],
            "solve_kind": point["solve_kind"],
            "moment_objective": analysis["moment_objective"],
            "moment_relative": analysis["moment_relative"],
            "kernel_rank": analysis["kernel_rank"],
            "kernel_charge_counts": kernel_charges,
            "local_median_scale": analysis["scale"],
            "relative_deck_commutator": analysis["commutator_relative"],
            "minimum_raw_eigenvalue": analysis["minimum_raw_eigenvalue"],
            "maximum_low_eigensolver_relative_max": analysis["maximum_low_eigensolver_relative_max"],
            "maximum_low_eigensolver_rho_error": analysis["maximum_low_eigensolver_rho_error"],
            "maximum_charge_purity_error": analysis["maximum_charge_purity_error"],
            "maximum_charge_eigenvector_error": analysis["maximum_charge_eigenvector_error"],
            "low_twenty": low_twenty(point),
        })
    return result


def main():
    gate_note_path = G7 / "SCALE_HONEST_FRAMED_WALL_CONTINUATION_GATE_v94.md"
    note_source = gate_note_path.read_text(encoding="utf-8", errors="replace")
    note = " ".join(note_source.split())
    registration_source = note_source.split("## Post-registration clarification", 1)[0]
    gate687 = flat(G6 / "STRATUM_COMPUTATION_GATE_v94.md")
    state = json.loads((HERE / "_675_state.json").read_text(encoding="utf-8"))
    payload675 = json.loads((HERE / "_675_payload.json").read_text(encoding="utf-8"))
    cache675 = {}
    for line in (HERE / "_675_evals.jsonl").read_text(encoding="utf-8").splitlines():
        if line.strip():
            row = json.loads(line)
            cache675[row["key"]] = row

    check(
        "P", "the correction and exits were frozen before the run",
        "Everything above this line was frozen" in note
        and "The corrected follow-up, designed and offered (not run)" in gate687
        and abs(float(state["LAM2"]) - 3.224692545438692) < 1e-12,
    )

    projector_idempotence = max(
        float(np.linalg.norm(PROJECTORS[q] @ PROJECTORS[q] - PROJECTORS[q]))
        for q in range(3)
    )
    projector_orthogonality = max(
        float(np.linalg.norm(PROJECTORS[q] @ PROJECTORS[r]))
        for q in range(3) for r in range(3) if q != r
    )
    projector_resolution = float(np.linalg.norm(sum(PROJECTORS.values()) - IDENTITY100))
    deck_order_error = float(np.linalg.norm(D @ D @ D - IDENTITY100))
    deck_unitarity_error = float(np.linalg.norm(dagger(D) @ D - IDENTITY100))
    sector_dimensions = [int(SECTOR_BASES[q].shape[1]) for q in range(3)]
    projector_ok = (
        projector_idempotence <= PURITY_TOL
        and projector_orthogonality <= PURITY_TOL
        and projector_resolution <= PURITY_TOL
        and deck_order_error <= PURITY_TOL
        and deck_unitarity_error <= PURITY_TOL
        and sum(sector_dimensions) == 100
    )
    check(
        "D", "exact deck projectors resolve the 100-dimensional domain", projector_ok,
        f"dims={sector_dimensions}, idem={projector_idempotence:.2e}, "
        f"orth={projector_orthogonality:.2e}, sum={projector_resolution:.2e}",
    )

    gmin = np.array(cache675["S1-002"]["eta"], dtype=float)
    deep_row = min(payload675["converged"], key=lambda row: row["F"])
    framed_interior = np.array(deep_row["eta"], dtype=float)
    unframed_wall = wall_projection(gmin, 6)
    framed_wall = wall_projection(framed_interior, 4)
    path_ok = (
        abs(np.linalg.norm(gmin[ACTIVE]) - R0) < 1e-10
        and abs(np.linalg.norm(framed_interior[ACTIVE]) - R0) < 1e-10
        and unframed_wall[6] == 0.0
        and framed_wall[4] == 0.0
        and abs(np.linalg.norm(unframed_wall[ACTIVE]) - R0) < 1e-10
        and abs(np.linalg.norm(framed_wall[ACTIVE]) - R0) < 1e-10
    )
    check(
        "P", "registered fixed-radius paths hit the exact alpha_6 and framed alpha_4 walls",
        path_ok,
        f"U start component={gmin[6]:.6g}; F start component={framed_interior[4]:.6g}",
    )

    print("[INFO] running U coarse seed A", flush=True)
    u_coarse = run_path("U-unframed-alpha6", gmin, unframed_wall, 6, 9, 738100, "coarse-A")
    print("[INFO] running U fine seed A", flush=True)
    u_fine = run_path("U-unframed-alpha6", gmin, unframed_wall, 6, 17, 738100, "fine-A")
    print("[INFO] running U fine seed B", flush=True)
    u_seed = run_path("U-unframed-alpha6", gmin, unframed_wall, 6, 17, 738101, "fine-B")
    print("[INFO] running F coarse seed A", flush=True)
    f_coarse = run_path("F-framed-alpha4", framed_interior, framed_wall, 4, 9, 738200, "coarse-A")
    print("[INFO] running F fine seed A", flush=True)
    f_fine = run_path("F-framed-alpha4", framed_interior, framed_wall, 4, 17, 738200, "fine-A")
    print("[INFO] running F fine seed B", flush=True)
    f_seed = run_path("F-framed-alpha4", framed_interior, framed_wall, 4, 17, 738201, "fine-B")
    runs = [u_coarse, u_fine, u_seed, f_coarse, f_fine, f_seed]

    point_list = list(all_points(runs))
    solve_ok = all(point["analysis"]["moment_relative"] <= MOMENT_TOL for point in point_list)
    max_moment = max(point["analysis"]["moment_relative"] for point in point_list)
    check(
        "N", "all cold and warm KN solves meet the relative moment residual", solve_ok,
        f"max={max_moment:.2e} over {len(point_list)} path solves",
    )

    kernel_ok = all(point["analysis"]["kernel_rank"] == 4 for point in point_list)
    kernel_ranks = sorted({point["analysis"]["kernel_rank"] for point in point_list})
    check(
        "N", "the structural kernel rank is stable on every run", kernel_ok,
        f"observed ranks={kernel_ranks}",
    )

    max_comm = max(point["analysis"]["commutator_relative"] for point in point_list)
    max_purity = max(point["analysis"]["maximum_charge_purity_error"] for point in point_list)
    max_charge_error = max(point["analysis"]["maximum_charge_eigenvector_error"] for point in point_list)
    max_eigres_relmax = max(
        point["analysis"]["maximum_low_eigensolver_relative_max"] for point in point_list
    )
    max_eigres_rho = max(
        point["analysis"]["maximum_low_eigensolver_rho_error"] for point in point_list
    )
    charge_ok = (
        max_comm <= COMM_TOL and max_purity <= PURITY_TOL
        and max_charge_error <= PURITY_TOL and max_eigres_rho <= PURITY_TOL
    )
    check(
        "D", "sectorwise spectra are deck-equivariant and charge-pure", charge_ok,
        f"comm={max_comm:.2e}, purity={max_purity:.2e}, "
        f"D-eigen={max_charge_error:.2e}, eigres/rho={max_eigres_rho:.2e}",
    )

    u_assessment = assess_path(u_fine, u_coarse, u_seed)
    f_assessment = assess_path(f_fine, f_coarse, f_seed)
    check(
        "C", "unframed control continuation and empirical error envelope completed", True,
        f"lowest q={u_assessment['headline']['charge']}, rho "
        f"{u_assessment['headline']['rho_interior']:.3e}->"
        f"{u_assessment['headline']['rho_wall']:.3e}; strongest factor="
        f"{u_assessment['strongest_fractional_descent']['endpoint_factor']:.3f}",
    )
    check(
        "C", "framed target continuation and empirical error envelope completed", True,
        f"lowest q={f_assessment['headline']['charge']}, rho "
        f"{f_assessment['headline']['rho_interior']:.3e}->"
        f"{f_assessment['headline']['rho_wall']:.3e}; strongest factor="
        f"{f_assessment['strongest_fractional_descent']['endpoint_factor']:.3f}",
    )

    integrity_ok = projector_ok and kernel_ok and charge_ok
    numerical_ok = solve_ok
    min_charged_rho = min(
        minimum_nonstructural_charged_rho(u_fine),
        minimum_nonstructural_charged_rho(f_fine),
    )
    assessed_branches = (
        u_assessment["all_nonstructural_charged_branches"]
        + f_assessment["all_nonstructural_charged_branches"]
    )
    minimum_charged_lower_confidence = min(
        row["minimum_rho"] - 5.0 * row["empirical_error"]
        for row in assessed_branches
    )
    gapped = bool(
        integrity_ok and numerical_ok
        and all(
            row["minimum_rho"] - 5.0 * row["empirical_error"] > CLOSE_RHO
            for row in assessed_branches
        )
    )
    if not integrity_ok:
        exit_text = "EXIT A -- ANOMALOUS: deck-sector or structural-kernel integrity failed"
    elif numerical_ok and f_assessment["closes"]:
        exit_text = ("EXIT L -- GENUINE CHARGED CLOSING BRANCH: the framed alpha_4 "
                     "path passes the scale-honest continuation criteria")
    elif gapped:
        exit_text = ("EXIT G -- GENUINELY GAPPED: all nonstructural charged branches "
                     "remain above the registered scale-normalised floor")
    else:
        exit_text = ("EXIT I -- INCONCLUSIVE: no framed branch meets the registered "
                     "closing criteria and a uniform charged gap is not established")
    check("S", "classification under the frozen exits: " + exit_text, True)

    source_paths = [
        Path(__file__).resolve(),
        G6 / "STRATUM_CENSUS_GATE_v94.md",
        G6 / "Q8_FRAMING_CENSUS_GATE_v94.md",
        G6 / "STRATUM_COMPUTATION_GATE_v94.md",
        G6 / "CW_UNIVERSALITY_FORCING_GATE_v94.md",
        HERE / "549_pde_free_normalization.py",
        HERE / "675_pcwu_forcing.py",
        HERE / "687_stratum_computation.py",
        HERE / "_675_state.json",
        HERE / "_675_payload.json",
        HERE / "_675_evals.jsonl",
    ]
    diagnostics = {
        "projector_idempotence": projector_idempotence,
        "projector_orthogonality": projector_orthogonality,
        "projector_resolution": projector_resolution,
        "deck_order_error": deck_order_error,
        "deck_unitarity_error": deck_unitarity_error,
        "sector_dimensions": sector_dimensions,
        "maximum_moment_relative": max_moment,
        "kernel_ranks": kernel_ranks,
        "maximum_relative_deck_commutator": max_comm,
        "maximum_charge_purity_error": max_purity,
        "maximum_charge_eigenvector_error": max_charge_error,
        "maximum_low_eigensolver_relative_max": max_eigres_relmax,
        "maximum_low_eigensolver_rho_error": max_eigres_rho,
        "minimum_nonstructural_charged_rho": min_charged_rho,
        "minimum_charged_lower_confidence": minimum_charged_lower_confidence,
    }
    payload = {
        "gate": 738,
        "question": "scale-honest deck-resolved z=0 continuation to unframed and framed A1 walls",
        "physical_mass_claimed": False,
        "trapping_gate_739_licensed": exit_text.startswith("EXIT L"),
        "constants": {
            "epsilon": EPS0,
            "radius": R0,
            "kernel_ratio_tolerance": KERNEL_TOL,
            "closing_ratio": CLOSE_RHO,
            "moment_tolerance": MOMENT_TOL,
            "commutator_tolerance": COMM_TOL,
            "purity_tolerance": PURITY_TOL,
            "overlap_minimum": OVERLAP_MIN,
            "overlap_margin_minimum": OVERLAP_MARGIN_MIN,
        },
        "paths": {
            "U": {"start": gmin, "wall": unframed_wall, "wall_node": 6},
            "F": {"start": framed_interior, "wall": framed_wall, "wall_node": 4,
                  "source_descent_start": deep_row["start"]},
        },
        "deck_diagnostics": diagnostics,
        "assessments": {"U": u_assessment, "F": f_assessment},
        "runs": [serializable_run(run) for run in runs],
        "exit": exit_text,
        "registration_sha256": hashlib.sha256(
            registration_source.encode("utf-8")
        ).hexdigest(),
        "source_sha256": {str(path.relative_to(ROOT)).replace("\\", "/"): sha256_file(path)
                          for path in source_paths},
        "runtime": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
    }
    payload = rounded(payload)
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    payload_hash = hashlib.sha256(canonical.encode("utf-8")).hexdigest()
    record = {
        "common_id": "sc738-" + payload_hash[:20],
        "payload_sha256": payload_hash,
        "payload": payload,
    }
    OUT.write_text(json.dumps(record, sort_keys=True, indent=2) + "\n", encoding="utf-8")

    print("-" * 78)
    print(f"{sum(item[2] for item in CHECKS)}/{len(CHECKS)} checks passed")
    print(exit_text)
    print("Gate 739 licensed: " + ("YES" if exit_text.startswith("EXIT L") else "NO"))
    print("COMMON_ID=" + record["common_id"])
    print("PAYLOAD_SHA256=" + payload_hash)
    print("PAYLOAD_FILE=" + str(OUT.relative_to(ROOT)).replace("\\", "/"))
    return 0 if all(item[2] for item in CHECKS) else 2


if __name__ == "__main__":
    raise SystemExit(main())
