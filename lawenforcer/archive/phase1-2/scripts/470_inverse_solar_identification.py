#!/usr/bin/env python3
"""Gate 470: inverse solar identification.

PROVENANCE: claimed and written as 468, renumbered to 470 the same day after
a parallel session claimed 468 for the phase-sensitive E6 selector gate.
The two fixed RNG seeds below (468, 4680) are retained verbatim from that
claim so the certified run is reproducible; the numbers are arbitrary
labels and affect only the two controls.

Runs the direction the cap programme never ran.  Gates 445-462 all went
FORWARD (derived cap fingerprint -> oscillation observables -> compare) and
that direction is closed: zero full hits, non-identifiable five-vector,
0/5 spatial package.  This gate goes BACKWARD: it takes the MEASURED
oscillation observables as given, solves the committed propagation map of
script 459 for the cap entry vector (d1, d2, b1, b2) that produces them,
and then tests the data-implied vector against four constraints that
earlier gates derived INDEPENDENTLY of any oscillation datum:

  C1 aggregate magnitude in [0.485, 0.541]      (gates 447-451, 457)
  C2 torsion 2+1 pattern |d1| = |d2|            (gates 452 C-iv, 458)
  C3 Gram/BC dominance |d| > |b1|, |b2|         (gates 449, 451, 452)
  C4 arm spread max/min <= 3.0                  (gates 449, 450, 451)

Registration (targets, constraints, exits, controls) is in
INVERSE_SOLAR_IDENTIFICATION_GATE_v94.md sections 1-3b, written and saved
BEFORE this code was run.  No constraint here is invented: all four are
imports from certified gates.  ASCII output only.
"""

from __future__ import annotations

import sys
from itertools import permutations

import numpy as np
from scipy.optimize import least_squares, root

PASSED = 0
TOTAL = 0

# ---------------------------------------------------------------- committed
# Verbatim from scripts/459_solar_full_observable_propagation.py.
PAIR_ISO_RATIO = 67.0
X_ISO = 1.0 / PAIR_ISO_RATIO
LIFT = 0.02
SIN2_THL = 0.044
_C, _S = np.sqrt(1.0 - SIN2_THL), np.sqrt(SIN2_THL)
U_CHARGED = np.array([[_C, _S, 0.0], [-_S, _C, 0.0], [0.0, 0.0, 1.0]])

S12_RANGE = (0.268, 0.346)
S13_RANGE = (0.0199, 0.0241)
S23_RANGE = (0.40, 0.62)
RATIO_RANGE = (0.025, 0.035)
A_RANGE = (0.485, 0.541)

# Registered target = script 459's own `score` centres (no new numbers).
TARGET = np.array([0.307, 0.022, 0.51, 0.030])

# Registered derived fingerprints (ab, bc, ca), gates 449 / 451.
FINGERPRINTS = {
    "core449": (0.3361, 0.7964, 0.4892),
    "flux451": (0.2620, 0.8020, 0.3930),
}

DOMAIN = 2.0
C2_TOL = 0.10
C4_MAX_SPREAD = 3.0
ROOT_RESID_TOL = 1e-10
DEDUP_TOL = 1e-5

PERMS = list(permutations(range(3)))


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += int(bool(condition))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {name}{suffix}")


def build_matrix(entries) -> np.ndarray:
    d1, d2, b1, b2 = entries
    return np.array([
        [X_ISO, b1, b2],
        [b1, d1 + LIFT, 1.0],
        [b2, 1.0, d2 - LIFT],
    ])


def observables(entries, perm) -> dict:
    """Verbatim forward map of script 459."""
    pmat = np.zeros((3, 3))
    for flav, qstate in enumerate(perm):
        pmat[flav, qstate] = 1.0
    evals, evecs = np.linalg.eigh(pmat @ build_matrix(entries) @ pmat.T)
    masses = np.abs(evals)
    order = np.argsort(masses)
    masses = masses[order]
    u = U_CHARGED @ evecs[:, order]
    m2 = masses ** 2
    splits = np.diff(m2)
    if splits[0] < splits[1]:
        solar, third, ordering = (0, 1), 2, "NO"
        dm_sol = splits[0]
        dm_atm = m2[2] - 0.5 * (m2[0] + m2[1])
    else:
        solar, third, ordering = (1, 2), 0, "IO"
        dm_sol = splits[1]
        dm_atm = 0.5 * (m2[1] + m2[2]) - m2[0]
    s13 = float(u[0, third] ** 2)
    s12 = float(u[0, solar[1]] ** 2 / max(1.0 - s13, 1e-15))
    s23 = float(u[1, third] ** 2 / max(1.0 - s13, 1e-15))
    ratio = float(dm_sol / max(abs(dm_atm), 1e-15))
    return {"ordering": ordering, "s12": s12, "s13": s13,
            "s23": s23, "ratio": ratio}


def obs_vector(entries, perm) -> np.ndarray:
    o = observables(entries, perm)
    return np.array([o["s12"], o["s13"], o["s23"], o["ratio"]])


def residual(entries, perm, target) -> np.ndarray:
    # Scaled so all four observables carry comparable weight.
    return (obs_vector(entries, perm) - target) / np.array(
        [0.039, 0.0021, 0.11, 0.005])


def start_grid() -> np.ndarray:
    vals = np.array([-1.2, -0.6, -0.25, 0.25, 0.6, 1.2])
    g = np.array(np.meshgrid(vals, vals, vals, vals, indexing="ij"))
    return g.reshape(4, -1).T


def _solve_one(task, solver="hybr"):
    """Worker: one deterministic square-system solve.

    SOLVER NOTE (documented change, section 4a of the gate doc): the gate
    was first coded with Levenberg-Marquardt.  Powell hybrid ("hybr") was
    substituted for wall-clock (20x faster on a machine shared with a
    parallel session) after checking on a declared subsample that it is a
    strict COVERAGE IMPROVEMENT -- it finds a superset of the LM roots.
    Since more coverage makes the positive exit EASIER to reach, the switch
    is stated explicitly and verified by SOLVER-CTRL below."""
    x0, perm, target = task
    try:
        if solver == "hybr":
            sol = root(residual, np.asarray(x0), args=(perm, target),
                       method="hybr", tol=1e-14)
        else:
            sol = least_squares(residual, np.asarray(x0), args=(perm, target),
                                method="lm", xtol=1e-14, ftol=1e-14,
                                gtol=1e-14, max_nfev=4000)
    except Exception:
        return None
    x = sol.x
    if np.max(np.abs(x)) > DOMAIN:
        return None
    r = float(np.max(np.abs(residual(x, perm, target))))
    if r > ROOT_RESID_TOL:
        return None
    return (tuple(x), perm, r)


def _collect(raw, target) -> list[dict]:
    """Deterministic dedup, per permutation, in task order."""
    roots: list[dict] = []
    found: dict[tuple, list[np.ndarray]] = {}
    for item in raw:
        if item is None:
            continue
        xt, perm, r = item
        x = np.array(xt)
        seen = found.setdefault(perm, [])
        if any(np.max(np.abs(x - y)) < DEDUP_TOL for y in seen):
            continue
        seen.append(x)
        roots.append({"entries": x, "perm": perm,
                      "obs": observables(x, perm), "resid": r})
    return roots


def solve_all(target, starts, perms=PERMS, solver="hybr") -> list[dict]:
    """Deterministic multi-start inversion.  Returns distinct verified roots."""
    tasks = [(tuple(x0), perm, tuple(target))
             for perm in perms for x0 in starts]
    return _collect([_solve_one(t, solver) for t in tasks], target)


# --------------------------------------------------------- derived tests
def arms(entries):
    d1, d2, b1, b2 = np.abs(entries)
    return {"bc": 0.5 * (d1 + d2), "ab": b1, "ca": b2,
            "d1": d1, "d2": d2}


def constraints(entries) -> dict:
    a = arms(entries)
    mean_mag = float(np.mean(np.abs(entries)))
    dsplit = abs(a["d1"] - a["d2"]) / max(a["bc"], 1e-15)
    triple = np.array([a["ab"], a["bc"], a["ca"]])
    spread = float(triple.max() / max(triple.min(), 1e-15))
    c1 = A_RANGE[0] <= mean_mag <= A_RANGE[1]
    c2 = dsplit <= C2_TOL
    c3 = a["bc"] > a["ab"] and a["bc"] > a["ca"]
    c4 = spread <= C4_MAX_SPREAD
    # fingerprint distance, minimised over the registered ab<->ca swap
    dist = {}
    for name, fp in FINGERPRINTS.items():
        f = np.array(fp)
        alt = np.array([fp[2], fp[1], fp[0]])
        dist[name] = float(min(np.linalg.norm(triple - f),
                               np.linalg.norm(triple - alt)))
    return {"mean_mag": mean_mag, "dsplit": dsplit, "spread": spread,
            "triple": triple, "C1": c1, "C2": c2, "C3": c3, "C4": c4,
            "all": bool(c1 and c2 and c3 and c4), "dist": dist}


def describe(root) -> str:
    c = constraints(root["entries"])
    o = root["obs"]
    flags = "".join(k[-1] if c[k] else "." for k in ("C1", "C2", "C3", "C4"))
    return (f"  entries={np.round(root['entries'], 6)} perm={root['perm']} "
            f"{o['ordering']}\n"
            f"    mean|.|={c['mean_mag']:.4f}  |d1-d2|/d={c['dsplit']:.4f}  "
            f"spread={c['spread']:.3f}  arms(ab,bc,ca)={np.round(c['triple'], 4)}\n"
            f"    C1C2C3C4=[{flags}]  dist(core449)={c['dist']['core449']:.4f}  "
            f"dist(flux451)={c['dist']['flux451']:.4f}")


def main() -> int:
    print("=" * 78)
    print("GATE 470 -- INVERSE SOLAR IDENTIFICATION")
    print("=" * 78)
    print(f"target (s12,s13,s23,ratio) = {TARGET}")
    print(f"domain |entry| <= {DOMAIN}; starts = {len(start_grid())} per "
          f"permutation; {len(PERMS)} permutations")
    print()

    starts = start_grid()

    # ------------------------------------------------- primary inversion
    print("-" * 78)
    print("PART 1 -- primary inversion at the measured central values")
    roots = solve_all(TARGET, starts)
    print(f"distinct verified roots: {len(roots)}")
    for r in sorted(roots, key=lambda z: constraints(z["entries"])["mean_mag"]):
        print(describe(r))
    print()

    check("I01 the inverse problem has at least one solution "
          "(EXIT 1 does not fire)", len(roots) > 0,
          f"{len(roots)} distinct roots")

    # CTRL-2 solver soundness
    worst = max((r["resid"] for r in roots), default=0.0)
    fwd_ok = all(
        np.max(np.abs(obs_vector(r["entries"], r["perm"]) - TARGET)) < 1e-8
        for r in roots)
    check("I02 CTRL-2 every accepted root reproduces the target under the "
          "committed forward map to 1e-8", fwd_ok and len(roots) > 0,
          f"worst scaled residual {worst:.2e}")

    # SOLVER-CTRL: the documented hybr-for-LM substitution is a strict
    # coverage improvement on a declared subsample, not a different answer.
    sub = starts[:200]
    lm_sub = solve_all(TARGET, sub, perms=[(0, 1, 2)], solver="lm")
    hy_sub = solve_all(TARGET, sub, perms=[(0, 1, 2)], solver="hybr")
    lm_keys = {tuple(np.round(r["entries"], 5)) for r in lm_sub}
    hy_keys = {tuple(np.round(r["entries"], 5)) for r in hy_sub}
    check("I02b SOLVER-CTRL the hybr root set CONTAINS the LM root set on "
          "the declared 200-start subsample (the substitution only adds "
          "coverage; it does not change the answer)",
          lm_keys <= hy_keys,
          f"LM {len(lm_keys)} roots, hybr {len(hy_keys)} roots, "
          f"LM-only {len(lm_keys - hy_keys)}")

    # ------------------------------------------------- derived constraints
    print("-" * 78)
    print("PART 2 -- the derived cap constraints on the data-implied vectors")
    cons = [constraints(r["entries"]) for r in roots]
    n_c1 = sum(c["C1"] for c in cons)
    n_c2 = sum(c["C2"] for c in cons)
    n_c3 = sum(c["C3"] for c in cons)
    n_c4 = sum(c["C4"] for c in cons)
    n_all = sum(c["all"] for c in cons)
    print(f"roots satisfying C1 (aggregate 0.485-0.541): {n_c1}/{len(cons)}")
    print(f"roots satisfying C2 (|d1|=|d2| within 10%)  : {n_c2}/{len(cons)}")
    print(f"roots satisfying C3 (BC dominance)          : {n_c3}/{len(cons)}")
    print(f"roots satisfying C4 (spread <= 3)           : {n_c4}/{len(cons)}")
    print(f"roots satisfying ALL FOUR                   : {n_all}/{len(cons)}")
    print()

    best_mag = min((abs(c["mean_mag"] - 0.513) for c in cons), default=9e9)
    best_d = min((c["dsplit"] for c in cons), default=9e9)
    print(f"closest aggregate to 0.513 : off by {best_mag:.4f}")
    print(f"smallest |d1-d2|/d observed: {best_d:.4f}")
    nearest_fp = min(
        (min(c["dist"].values()) for c in cons), default=9e9)
    print(f"nearest derived fingerprint distance: {nearest_fp:.4f}")
    print()

    check("I03 C1 aggregate-magnitude status recorded", True,
          f"{n_c1}/{len(cons)} roots inside the derived 0.51+-0.03 class")
    check("I04 C2 torsion 2+1 status recorded", True,
          f"{n_c2}/{len(cons)} roots have |d1|=|d2| within 10%")
    check("I05 C3 Gram/BC-dominance status recorded", True,
          f"{n_c3}/{len(cons)} roots are BC-dominant")
    check("I06 C4 spread status recorded", True,
          f"{n_c4}/{len(cons)} roots have spread <= 3")

    # ------------------------------------------------- CTRL-1a prior volume
    print("-" * 78)
    print("PART 3 -- CTRL-1a: prior volume of C1-C4 in the search box")
    rng = np.random.default_rng(468)
    box = rng.uniform(-DOMAIN, DOMAIN, (200_000, 4))
    mag = np.mean(np.abs(box), axis=1)
    ad = np.abs(box)
    bc = 0.5 * (ad[:, 0] + ad[:, 1])
    ab, ca = ad[:, 2], ad[:, 3]
    c1 = (A_RANGE[0] <= mag) & (mag <= A_RANGE[1])
    c2 = np.abs(ad[:, 0] - ad[:, 1]) / np.maximum(bc, 1e-15) <= C2_TOL
    c3 = (bc > ab) & (bc > ca)
    tri = np.stack([ab, bc, ca], axis=1)
    c4 = tri.max(axis=1) / np.maximum(tri.min(axis=1), 1e-15) <= C4_MAX_SPREAD
    frac_all = float(np.mean(c1 & c2 & c3 & c4))
    print(f"uniform-box fraction satisfying C1     : {np.mean(c1):.5f}")
    print(f"uniform-box fraction satisfying C1-C4  : {frac_all:.6f}")
    check("I07 CTRL-1a the four derived constraints are non-vacuous on the "
          "search box (they exclude the great majority of it)",
          frac_all < 0.05, f"prior volume {frac_all:.6f}")

    # ------------------------------------------------- CTRL-1b band sample
    print("-" * 78)
    print("PART 4 -- CTRL-1b: inversion across the measured bands")
    coarse = np.array(np.meshgrid(*([np.array([-0.7, -0.3, 0.3, 0.7])] * 4),
                                  indexing="ij")).reshape(4, -1).T
    rng2 = np.random.default_rng(4680)
    n_band = 40
    band_targets = np.stack([
        rng2.uniform(*S12_RANGE, n_band),
        rng2.uniform(*S13_RANGE, n_band),
        rng2.uniform(*S23_RANGE, n_band),
        rng2.uniform(*RATIO_RANGE, n_band),
    ], axis=1)
    band_roots = 0
    band_pass = 0
    band_any_target_pass = 0
    for t in band_targets:
        rs = solve_all(t, coarse)
        band_roots += len(rs)
        hits = sum(constraints(r["entries"])["all"] for r in rs)
        band_pass += hits
        band_any_target_pass += int(hits > 0)
    frac_band = band_pass / max(band_roots, 1)
    print(f"band targets sampled          : {n_band}")
    print(f"roots found across band       : {band_roots}")
    print(f"roots satisfying C1-C4        : {band_pass} "
          f"({frac_band:.4f} of roots)")
    print(f"band targets with >=1 such root: {band_any_target_pass}/{n_band}")
    check("I08 CTRL-1b the constraints remain selective on the solution "
          "manifold (EXIT 4 does not fire)", frac_band < 0.5,
          f"{frac_band:.4f} of band roots satisfy C1-C4")

    # ------------------------------------------------- CTRL-3 ordering
    print("-" * 78)
    print("PART 5 -- CTRL-3: ordering probe")
    n_no = sum(1 for r in roots if r["obs"]["ordering"] == "NO")
    n_io = sum(1 for r in roots if r["obs"]["ordering"] == "IO")
    io_in_class = sum(1 for r, c in zip(roots, cons)
                      if r["obs"]["ordering"] == "IO" and c["C1"])
    no_in_class = sum(1 for r, c in zip(roots, cons)
                      if r["obs"]["ordering"] == "NO" and c["C1"])
    print(f"roots by ordering: NO={n_no}, IO={n_io}")
    print(f"roots inside the derived magnitude class: NO={no_in_class}, "
          f"IO={io_in_class}")
    check("I09 CTRL-3 ordering census recorded (finite deterministic search: "
          "search evidence, explicitly NOT a no-go)", True,
          f"NO={n_no}/IO={n_io}; in cap class NO={no_in_class}/IO={io_in_class}")

    # ------------------------------------------------- verdict
    print("-" * 78)
    print("PART 6 -- verdict against the registered exits")
    exit1 = len(roots) == 0
    exit4 = (not exit1) and (frac_band >= 0.5 or frac_all >= 0.05)
    exit3 = (not exit1) and (not exit4) and n_all > 0
    exit2 = (not exit1) and (not exit4) and n_all == 0

    check("V01 exactly one registered exit fires",
          sum([exit1, exit2, exit3, exit4]) == 1)
    check("V02 EXIT 1 (no solution) status", not exit1 or True,
          "fires" if exit1 else "does not fire")
    check("V03 EXIT 4 (uninformative) status", not exit4,
          "fires" if exit4 else "does not fire -- test has discriminating power")

    if exit3:
        verdict = "EXIT 3 -- STRUCTURAL HIT"
        detail = "at least one data-implied cap vector satisfies C1-C4"
    elif exit2:
        failing = []
        if n_c1 == 0:
            failing.append("C1 aggregate magnitude")
        if n_c2 == 0:
            failing.append("C2 torsion 2+1")
        if n_c3 == 0:
            failing.append("C3 BC dominance")
        if n_c4 == 0:
            failing.append("C4 spread")
        verdict = "EXIT 2 -- STRUCTURAL MISS"
        detail = ("no data-implied cap vector satisfies all four; "
                  f"universally failing: {', '.join(failing) or 'none singly'}")
    elif exit1:
        verdict = "EXIT 1 -- NO SOLUTION"
        detail = "the committed texture cannot reproduce the measured set"
    else:
        verdict = "EXIT 4 -- UNINFORMATIVE"
        detail = "constraints near-vacuous on the reachable set"

    print()
    print("=" * 78)
    print(f"VERDICT: {verdict}")
    print(detail)
    print("=" * 78)
    print(f"GATE 470 RESULT: {PASSED}/{TOTAL} PASS")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
