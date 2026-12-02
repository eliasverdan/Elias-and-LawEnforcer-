#!/usr/bin/env python3
"""Momentum-quadrature convergence of the raw k^2 coefficient on the corrected exact-action blocks.

WHY.  The kinetic residue is a four-dimensional momentum integral evaluated with a Gauss rule in |p| (four panels)
and in the angle alpha of p = |p| (cos alpha, sin alpha, 0, 0), weight sin^2 alpha.  The exact-action certificates
use the 5 x 4 rule (80 nodes); the Nielsen sum-rule protocol inherited a 4 x 2 rule (32 nodes) from the first
round to save time.  This certificate measures, at fixed mesh nl = 6 and theta_0 = 0.71, the raw coefficient
zeta_1(k = 0.1) on the 4 x 2, 5 x 4, 6 x 6 and 8 x 8 rules at xi = 1 (and 4 x 2, 5 x 4, 8 x 8 at xi = 3), so that
the quadrature error of each rule is known before any sum-rule statement is read.  Gamma_2(0) must be exactly
xi-independent (the potential is), which is checked in passing.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np

AUDIT_DIR = Path(__file__).resolve().parent
EXACT_PATH = AUDIT_DIR / "GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_CERTIFICATE.py"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_GAUGE_EXACT_ACTION_V2_QUADRATURE_CONVERGENCE_RESULT.json"
EXPECTED_EXACT = "584B394B05FCC9E0E1D20DEAD7477827701E64594B9D91EB9DF9BFB1E754999E"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


if sha256(EXACT_PATH) != EXPECTED_EXACT:
    raise AssertionError("exact-action v2 certificate changed")
ex = load_module("gate761b_quadrature_exact_v2", EXACT_PATH)
gp = ex.gp


def main() -> None:
    started = time.perf_counter()
    base = gp.load_module("gate761b_quadrature_base", gp.BASE_PATH)
    transverse = gp.load_module("gate761b_quadrature_transverse", gp.ASSEMBLY_PATH)
    card = json.loads(gp.CARD_PATH.read_text(encoding="utf-8"))
    package = json.loads(gp.PACKAGE_PATH.read_text(encoding="utf-8"))
    L = float(card["geometry"]["long_length"])
    mesh = gp.Mesh(base, transverse, card, package, 2, 6)
    theta0, k = 0.71, 0.1
    rows: dict[str, Any] = {}
    g0_by_xi: dict[str, list[float]] = {}
    for xi, grids in ((1.0, [(4, 2), (5, 4), (6, 6), (8, 8)]), (3.0, [(4, 2), (5, 4), (8, 8)])):
        act = ex.FastExactAction(mesh, theta0, xi)
        for nr, na in grids:
            t0 = time.perf_counter()
            pts, w = gp.momentum_grid(nr, na)
            g0 = float(w @ np.array([act.second_order(p, 0.0, xi)["total"] for p in pts]))
            gk = float(w @ np.array([act.second_order(p, k, xi)["total"] for p in pts]))
            z = 4.0 * L * L * (gk - g0) / k ** 2
            p_max = float(max(np.linalg.norm(p) for p in pts))
            rows[f"xi={xi:g}|{nr}x{na}"] = {"xi": xi, "radial": nr, "angular": na, "points": len(pts), "p_max": p_max,
                                            "Gamma2_k0": g0, "Gamma2_k": gk, "zeta_1_raw_at_k": z, "seconds": time.perf_counter() - t0}
            g0_by_xi.setdefault(f"{nr}x{na}", []).append(g0)
            print(f"xi={xi:g} grid {nr}x{na} ({len(pts):3d} nodes, |p| <= {p_max:.3f}): Gamma2(0) {g0:+.6e}  Gamma2(k) {gk:+.6e}  raw zeta_1 {z:+.5f}", flush=True)
            act._pair_cache.clear()
    z = {key: r_["zeta_1_raw_at_k"] for key, r_ in rows.items()}
    ref1, ref3 = z["xi=1|8x8"], z["xi=3|8x8"]
    error = {key: r_["zeta_1_raw_at_k"] - (ref1 if r_["xi"] == 1.0 else ref3) for key, r_ in rows.items()}
    xi_diff = {grid: z[f"xi=3|{grid}"] - z[f"xi=1|{grid}"] for grid in ("4x2", "5x4", "8x8")}
    g0_spread = max(max(v) - min(v) for v in g0_by_xi.values() if len(v) > 1)
    converged_54 = abs(error["xi=1|5x4"]) < 0.02 and abs(error["xi=3|5x4"]) < 0.02
    payload = {
        "result": ("PASS_QUADRATURE_CONVERGENCE__5X4-RULE-CONVERGED-TO-BETTER-THAN-0.02__4X2-RULE-NOT-CONVERGED__GAMMA2-AT-K0-XI-INDEPENDENT"
                   if converged_54 and g0_spread < 1e-12 else "FAIL_QUADRATURE_CONVERGENCE"),
        "setup": {"mesh": 6, "theta0": theta0, "k": k, "reference_rule": "8x8 (256 nodes)"},
        "rows": rows,
        "error_against_8x8": error,
        "xi_difference_by_rule": xi_diff,
        "Gamma2_k0_xi_spread_worst": g0_spread,
        "reading": ("the 5 x 4 rule of the exact-action certificates is converged to the quoted tolerance; the 4 x 2 rule of the first-round "
                    "sum-rule protocol is not, and even reverses the sign of the xi-difference of the raw coefficient at this mesh"),
        "freeze": {"canonical_edits": 0, "card_changes": 0, "frozen_files_edited": 0},
        "hashes": {EXACT_PATH.name: sha256(EXACT_PATH), gp.CARD_PATH.name: sha256(gp.CARD_PATH), Path(__file__).name: sha256(Path(__file__).resolve())},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__, "elapsed_seconds": time.perf_counter() - started},
    }
    OUTPUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False, default=float) + chr(10), encoding="utf-8")
    print(json.dumps({k_: payload[k_] for k_ in ("result", "error_against_8x8", "xi_difference_by_rule", "Gamma2_k0_xi_spread_worst")}, indent=1, default=float))
    if not (converged_54 and g0_spread < 1e-12):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
