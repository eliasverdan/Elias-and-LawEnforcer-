#!/usr/bin/env python3
"""Gate 472: cap-constraint forward image.

Successor to gate 470.  That gate found (CTRL-1b) that 3 of 40 targets drawn
inside the measured oscillation window admit a root satisfying all four
derived cap constraints -- so the constraint set is REACHABLE from the data
window and therefore picks out a sub-region of it.  Gate 470 could not say
which sub-region; inverting a 4D grid of targets is prohibitive.

This gate answers it forward instead of backward.  It samples the entire
C1-C4-satisfying region of cap-entry space and pushes it through the
committed script-459 map.  No root-finding, fully vectorised, deterministic.
The image IS the answer: the oscillation observables that the derived cap
constraints predict.

Distinct from gate 459, which pushed forward only three specific
fingerprints plus an unrestricted control and reported a HIT COUNT.  This
gate pushes forward the whole derived region and reports PROJECTIONS.

Registration in CAP_CONSTRAINT_FORWARD_IMAGE_GATE_v94.md sections 0-4,
written and saved BEFORE this code was run.  ASCII output only.
"""

from __future__ import annotations

import sys
from itertools import permutations, product

import numpy as np

PASSED = 0
TOTAL = 0

# ---------------------------------------------------------------- committed
# Verbatim from scripts/459_solar_full_observable_propagation.py.
X_ISO = 1.0 / 67.0
LIFT = 0.02
SIN2_THL = 0.044
_C, _S = np.sqrt(1.0 - SIN2_THL), np.sqrt(SIN2_THL)
U_CHARGED = np.array([[_C, _S, 0.0], [-_S, _C, 0.0], [0.0, 0.0, 1.0]])

WINDOW = {
    "s12": (0.268, 0.346),
    "s13": (0.0199, 0.0241),
    "s23": (0.40, 0.62),
    "ratio": (0.025, 0.035),
}
CENTRAL = {"s12": 0.307, "s13": 0.022, "s23": 0.51, "ratio": 0.030}

# imported constraint parameters
A_RANGE = (0.485, 0.541)      # C1, gates 447-451/457
DELTA_MAX = 0.10              # C2, gates 452 C-iv / 458
RATIO_MIN = 1.0 / 3.0         # C3+C4, gates 449/450/451/452

OBS = ("s12", "s13", "s23", "ratio")
PERMS = list(permutations(range(3)))
SIGNS = list(product((1.0, -1.0), repeat=4))


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += int(bool(condition))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {name}{suffix}")


def constraint_grid(n_uv: int, n_delta: int, n_amp: int) -> np.ndarray:
    """Exact coordinatisation of the C1-C4 region; returns (N,4) entries."""
    u = np.linspace(RATIO_MIN, 1.0, n_uv)          # ab/bc, C3+C4
    v = np.linspace(RATIO_MIN, 1.0, n_uv)          # ca/bc, C3+C4
    dl = np.linspace(-DELTA_MAX, DELTA_MAX, n_delta)   # C2
    am = np.linspace(A_RANGE[0], A_RANGE[1], n_amp)    # C1
    U, V, D, A = np.meshgrid(u, v, dl, am, indexing="ij")
    U, V, D, A = U.ravel(), V.ravel(), D.ravel(), A.ravel()
    # (2 bc + ab + ca)/4 = A  with ab = u bc, ca = v bc
    bc = 4.0 * A / (2.0 + U + V)
    mags = np.stack([bc * (1 + D / 2), bc * (1 - D / 2), U * bc, V * bc],
                    axis=1)
    out = np.concatenate([mags * np.array(s) for s in SIGNS], axis=0)
    return out


def forward(entries: np.ndarray, perm) -> dict:
    """Vectorised verbatim script-459 forward map."""
    n = entries.shape[0]
    m = np.zeros((n, 3, 3))
    m[:, 0, 0] = X_ISO
    m[:, 0, 1] = m[:, 1, 0] = entries[:, 2]
    m[:, 0, 2] = m[:, 2, 0] = entries[:, 3]
    m[:, 1, 1] = entries[:, 0] + LIFT
    m[:, 2, 2] = entries[:, 1] - LIFT
    m[:, 1, 2] = m[:, 2, 1] = 1.0
    p = np.zeros((3, 3))
    for flav, q in enumerate(perm):
        p[flav, q] = 1.0
    mf = np.einsum("ij,njk,lk->nil", p, m, p)
    evals, evecs = np.linalg.eigh(mf)
    masses = np.abs(evals)
    order = np.argsort(masses, axis=1)
    masses = np.take_along_axis(masses, order, axis=1)
    evecs = np.take_along_axis(evecs, order[:, None, :], axis=2)
    u = np.einsum("ij,njk->nik", U_CHARGED, evecs)
    m2 = masses ** 2
    d0 = m2[:, 1] - m2[:, 0]
    d1 = m2[:, 2] - m2[:, 1]
    is_no = d0 < d1
    third = np.where(is_no, 2, 0)
    solar2 = np.where(is_no, 1, 2)
    rows = np.arange(n)
    s13 = u[rows, 0, third] ** 2
    s12 = u[rows, 0, solar2] ** 2 / np.maximum(1.0 - s13, 1e-15)
    s23 = u[rows, 1, third] ** 2 / np.maximum(1.0 - s13, 1e-15)
    dm_sol = np.where(is_no, d0, d1)
    dm_atm = np.where(is_no, m2[:, 2] - 0.5 * (m2[:, 0] + m2[:, 1]),
                      0.5 * (m2[:, 1] + m2[:, 2]) - m2[:, 0])
    ratio = dm_sol / np.maximum(np.abs(dm_atm), 1e-15)
    return {"s12": s12, "s13": s13, "s23": s23, "ratio": ratio,
            "is_no": is_no}


def sweep(n_uv, n_delta, n_amp):
    entries = constraint_grid(n_uv, n_delta, n_amp)
    acc = {k: [] for k in OBS}
    acc["is_no"] = []
    for perm in PERMS:
        o = forward(entries, perm)
        for k in OBS:
            acc[k].append(o[k])
        acc["is_no"].append(o["is_no"])
    out = {k: np.concatenate(v) for k, v in acc.items()}
    hit = np.ones(out["s12"].shape, dtype=bool)
    for k in OBS:
        lo, hi = WINDOW[k]
        hit &= (out[k] >= lo) & (out[k] <= hi)
    return out, hit, entries.shape[0] * len(PERMS)


def projections(out, hit):
    return {k: (float(out[k][hit].min()), float(out[k][hit].max()))
            for k in OBS}


def main() -> int:
    print("=" * 78)
    print("GATE 472 -- CAP-CONSTRAINT FORWARD IMAGE")
    print("=" * 78)
    print("Pushing the ENTIRE derived C1-C4 region forward through the")
    print("committed script-459 map.  Deterministic; no random seeds.")
    print()

    # ---- CTRL-G(i): gate-470's data-implied vector must be excluded by C1
    g470_arms = np.array([0.3257, 0.7752, 0.5262])   # (ab, bc, ca)
    g470_agg = (2 * g470_arms[1] + g470_arms[0] + g470_arms[2]) / 4.0
    check("F01 CTRL-G(i) gate-470's data-implied vector is correctly OUTSIDE "
          "this gate's C1 region (its aggregate exceeds the derived band)",
          not (A_RANGE[0] <= g470_agg <= A_RANGE[1]),
          f"aggregate {g470_agg:.4f} vs band {A_RANGE}")

    # ---- fine sweep
    print("-" * 78)
    print("PART 1 -- fine registered grid (25 x 25 x 5 x 7 x 16 signs x 6 perms)")
    out, hit, ntot = sweep(25, 5, 7)   # registered fine grid
    n_hit = int(hit.sum())
    print(f"  forward evaluations : {ntot}")
    print(f"  full hits           : {n_hit}  ({n_hit/ntot:.5%})")
    check("F02 CTRL-G(ii) full hits exist, consistent with gate 470's "
          "CTRL-1b (3 of 40 band targets admitted satisfying roots)",
          n_hit > 0, f"{n_hit} hits")

    if n_hit == 0:
        print("\nVERDICT: EXIT 1 -- NO HITS (inconsistent with gate 470)")
        print(f"GATE 472 RESULT: {PASSED}/{TOTAL} PASS")
        return 1

    print()
    print("PART 2 -- forward image of the whole constraint region")
    for k in OBS:
        lo, hi = WINDOW[k]
        print(f"  {k:6s}: allowed range [{out[k].min():.5f}, "
              f"{out[k].max():.5f}]   window [{lo}, {hi}]")

    print()
    print("PART 3 -- PROJECTIONS of the full-hit subset (the prediction)")
    proj = projections(out, hit)
    narrow = {}
    for k in OBS:
        lo, hi = WINDOW[k]
        plo, phi = proj[k]
        frac = (phi - plo) / (hi - lo)
        narrow[k] = frac
        inside = plo <= CENTRAL[k] <= phi
        print(f"  {k:6s}: predicted [{plo:.5f}, {phi:.5f}]  "
              f"= {frac:6.1%} of window   "
              f"measured {CENTRAL[k]:.5f} {'INSIDE' if inside else 'OUTSIDE'}")

    best = min(narrow, key=narrow.get)
    check("F03 projection widths recorded", True,
          "; ".join(f"{k}={narrow[k]:.1%}" for k in OBS))

    print()
    print("PART 4 -- ordering census of the full hits")
    n_no = int((hit & out["is_no"]).sum())
    n_io = int((hit & ~out["is_no"]).sum())
    print(f"  NO hits: {n_no}    IO hits: {n_io}")
    check("F04 ordering census of the constraint-satisfying hits recorded "
          "(finite deterministic grid: search evidence, NOT a no-go)",
          True, f"NO={n_no}, IO={n_io}")

    # ---- CTRL-R refinement
    print()
    print("-" * 78)
    print("PART 5 -- CTRL-R: registered coarse-grid refinement check "
          "(13 x 13 x 3 x 4)")
    out_c, hit_c, ntot_c = sweep(13, 3, 4)   # registered coarse grid
    n_hit_c = int(hit_c.sum())
    stable = True
    if n_hit_c > 0:
        proj_c = projections(out_c, hit_c)
        for k in OBS:
            lo, hi = WINDOW[k]
            w = max(proj[k][1] - proj[k][0], 1e-12)
            shift = max(abs(proj_c[k][0] - proj[k][0]),
                        abs(proj_c[k][1] - proj[k][1])) / w
            stable &= shift <= 0.20
            print(f"  {k:6s}: coarse [{proj_c[k][0]:.5f}, {proj_c[k][1]:.5f}] "
                  f"vs fine [{proj[k][0]:.5f}, {proj[k][1]:.5f}]   "
                  f"shift {shift:.1%} of width")
    else:
        stable = False
        print("  coarse grid found no hits")
    check("F05 CTRL-R projections are stable under the registered grid "
          "refinement (EXIT 4 does not fire)", stable,
          f"coarse hits {n_hit_c}")

    # ---- verdict
    print()
    print("-" * 78)
    print("PART 6 -- verdict against the registered exits")
    exit2 = any(narrow[k] <= 0.5 for k in OBS)
    exit3 = all(narrow[k] > 0.5 for k in OBS)
    exit4 = not stable
    check("F06 exactly one registered exit fires",
          sum([n_hit == 0, exit2 and not exit4, exit3 and not exit4,
               exit4]) == 1)

    print()
    print("=" * 78)
    if exit4:
        print("VERDICT: EXIT 4 -- UNRESOLVED (resolution-limited)")
    elif exit2:
        print("VERDICT: EXIT 2 -- PREDICTION")
        for k in OBS:
            if narrow[k] <= 0.5:
                lo, hi = proj[k]
                inside = lo <= CENTRAL[k] <= hi
                print(f"  {k}: derived cap constraints localise this to "
                      f"[{lo:.5f}, {hi:.5f}]")
                print(f"       ({narrow[k]:.1%} of the input window); "
                      f"measured {CENTRAL[k]} is "
                      f"{'INSIDE' if inside else 'OUTSIDE'}")
        print(f"  tightest observable: {best} at {narrow[best]:.1%} of window")
    else:
        print("VERDICT: EXIT 3 -- NO PREDICTIVE CONTENT")
        print("  the cap constraints are compatible with the data window but")
        print("  do not localise any observable within it")
    print()
    print("  GUARD (registered): this does NOT identify the five-vector")
    print("  (gate 458 rank-3 untouched), does NOT supply the missing spatial")
    print("  package (gate 462), and does NOT itself upgrade rows 2 or 10.")
    print("=" * 78)
    print(f"GATE 472 RESULT: {PASSED}/{TOTAL} PASS")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
