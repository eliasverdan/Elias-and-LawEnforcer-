#!/usr/bin/env python3
"""Gate 473: cap-constraint forward-image refinement.

Gate 472 returned EXIT 4 (unresolved): its `ratio` projection moved 46.6% of
its width under the registered grid refinement, against a 20% tolerance.
Three of its four projections were stable, and the one candidate prediction
(s23, 25.7% of window, stable to 6.3%) was not the unstable one.

This gate re-runs the identical computation at 9.2x the sampling density.
It imports the machinery from script 472 BY FILE, so the constraint
parametrisation and the committed forward map are guaranteed byte-identical
to the run being refined -- no reimplementation drift.

Registration, INCLUDING FULL DISCLOSURE of what was already seen, is in
CAP_CONSTRAINT_FORWARD_IMAGE_REFINEMENT_v94.md sections 0-3, written and
saved BEFORE this code ran.  The only change is grid resolution.
ASCII output only.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np

PASSED = 0
TOTAL = 0

HERE = Path(__file__).resolve().parent
SRC = HERE / "472_cap_constraint_forward_image.py"

_spec = importlib.util.spec_from_file_location("g472", SRC)
g472 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(g472)

OBS = g472.OBS
WINDOW = g472.WINDOW
CENTRAL = g472.CENTRAL
PERMS = g472.PERMS

GRIDS = {"coarse": (13, 3, 4), "fine": (25, 5, 7), "ultra": (45, 9, 11)}
CHUNK = 400_000


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += int(bool(condition))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {name}{suffix}")


def sweep_chunked(n_uv, n_delta, n_amp):
    """Identical to g472.sweep but chunked; accumulates only hit rows."""
    entries = g472.constraint_grid(n_uv, n_delta, n_amp)
    n = entries.shape[0]
    hits = {k: [] for k in OBS}
    hits["is_no"] = []
    ntot = 0
    for perm in PERMS:
        for start in range(0, n, CHUNK):
            block = entries[start:start + CHUNK]
            o = g472.forward(block, perm)
            m = np.ones(block.shape[0], dtype=bool)
            for k in OBS:
                lo, hi = WINDOW[k]
                m &= (o[k] >= lo) & (o[k] <= hi)
            if m.any():
                for k in OBS:
                    hits[k].append(o[k][m])
                hits["is_no"].append(o["is_no"][m])
            ntot += block.shape[0]
    out = {k: (np.concatenate(v) if v else np.array([]))
           for k, v in hits.items()}
    return out, ntot


def main() -> int:
    print("=" * 78)
    print("GATE 473 -- CAP-CONSTRAINT FORWARD-IMAGE REFINEMENT")
    print("=" * 78)
    print(f"machinery imported by file from {SRC.name} (no reimplementation)")
    print("only change vs gate 472: grid resolution")
    print()

    results = {}
    for label, g in GRIDS.items():
        out, ntot = sweep_chunked(*g)
        nh = int(out["s12"].size)
        results[label] = (out, ntot, nh)
        print(f"  {label:6s} grid {g[0]}x{g[0]}x{g[1]}x{g[2]}: "
              f"{ntot:>10d} evaluations, {nh:>4d} full hits "
              f"({nh/ntot:.6%})")

    out_c, ntot_c, nh_c = results["coarse"]
    out_f, ntot_f, nh_f = results["fine"]
    out_u, ntot_u, nh_u = results["ultra"]

    check("G01 regression: the imported machinery reproduces gate 472's "
          "fine-grid hit count exactly", nh_f == 48,
          f"fine-grid hits = {nh_f} (gate 472 reported 48)")

    dens_ratio = ntot_u / ntot_f
    hit_ratio = nh_u / max(nh_f, 1)
    check("G02 CTRL-H hit count grows roughly in proportion to sampling "
          "density (no parametrisation bug)",
          0.3 * dens_ratio <= hit_ratio <= 3.0 * dens_ratio,
          f"density x{dens_ratio:.1f}, hits x{hit_ratio:.1f}")

    if nh_u == 0:
        print("\nVERDICT: no hits at ultra resolution -- inconsistent")
        print(f"GATE 473 RESULT: {PASSED}/{TOTAL} PASS")
        return 1

    def proj(out):
        return {k: (float(out[k].min()), float(out[k].max())) for k in OBS}

    p_c, p_f, p_u = proj(out_c), proj(out_f), proj(out_u)

    print()
    print("-" * 78)
    print("PART 2 -- CTRL-R2: three-grid convergence")
    print(f"  {'obs':6s} {'coarse':>20s} {'fine':>20s} {'ultra':>20s}"
          f" {'shift':>8s}")
    stable = True
    shifts = {}
    for k in OBS:
        w = max(p_f[k][1] - p_f[k][0], 1e-12)
        sh = max(abs(p_u[k][0] - p_f[k][0]), abs(p_u[k][1] - p_f[k][1])) / w
        shifts[k] = sh
        stable &= sh <= 0.20
        print(f"  {k:6s} [{p_c[k][0]:.5f},{p_c[k][1]:.5f}] "
              f"[{p_f[k][0]:.5f},{p_f[k][1]:.5f}] "
              f"[{p_u[k][0]:.5f},{p_u[k][1]:.5f}] {sh:7.1%}")
    check("G03 CTRL-R2 every projection is stable to 20% of its width "
          "between the fine and ultra grids", stable,
          "; ".join(f"{k}={shifts[k]:.1%}" for k in OBS))

    print()
    print("-" * 78)
    print("PART 3 -- projections at ultra resolution (the prediction)")
    narrow = {}
    for k in OBS:
        lo, hi = WINDOW[k]
        plo, phi = p_u[k]
        frac = (phi - plo) / (hi - lo)
        narrow[k] = frac
        inside = plo <= CENTRAL[k] <= phi
        print(f"  {k:6s}: [{plo:.5f}, {phi:.5f}] = {frac:6.1%} of window   "
              f"measured {CENTRAL[k]:.5f} "
              f"{'INSIDE' if inside else 'OUTSIDE'}")
    check("G04 per-observable projections recorded at ultra resolution "
          "(mandatory regardless of the exit)", True,
          "; ".join(f"{k}={narrow[k]:.1%}" for k in OBS))

    print()
    print("PART 4 -- CTRL-I: ordering census at ultra resolution")
    n_no = int(out_u["is_no"].sum())
    n_io = int((~out_u["is_no"]).sum())
    print(f"  NO hits: {n_no}    IO hits: {n_io}")
    check("G05 CTRL-I ordering census recorded (finite deterministic grid: "
          "search evidence, explicitly NOT a no-go at any resolution)",
          True, f"NO={n_no}, IO={n_io}")

    print()
    print("-" * 78)
    print("PART 5 -- verdict")
    exit2 = stable and any(narrow[k] <= 0.5 for k in OBS)
    exit3 = stable and all(narrow[k] > 0.5 for k in OBS)
    exit4 = not stable
    check("G06 exactly one registered exit fires",
          sum([exit2, exit3, exit4]) == 1)

    print()
    print("=" * 78)
    if exit4:
        bad = [k for k in OBS if shifts[k] > 0.20]
        print("VERDICT: EXIT 4 -- STILL UNRESOLVED")
        print(f"  unstable after 9.2x more sampling: {', '.join(bad)}")
        print("  Per the registration, a third escalation is FORBIDDEN: the")
        print("  honest reading is that min/max boundary estimates are the")
        print("  wrong estimator for these, not that more grid is needed.")
        good = [k for k in OBS if shifts[k] <= 0.20]
        print(f"  STABLE and therefore reportable: {', '.join(good)}")
        for k in good:
            lo, hi = p_u[k]
            print(f"    {k}: [{lo:.5f}, {hi:.5f}] = {narrow[k]:.1%} of "
                  f"window; measured {CENTRAL[k]} "
                  f"{'INSIDE' if lo <= CENTRAL[k] <= hi else 'OUTSIDE'}")
    elif exit2:
        print("VERDICT: EXIT 2 -- PREDICTION")
        for k in OBS:
            if narrow[k] <= 0.5:
                lo, hi = p_u[k]
                print(f"  {k}: derived cap constraints localise this to "
                      f"[{lo:.5f}, {hi:.5f}]")
                print(f"      ({narrow[k]:.1%} of window); measured "
                      f"{CENTRAL[k]} is "
                      f"{'INSIDE' if lo <= CENTRAL[k] <= hi else 'OUTSIDE'}")
        flat = [k for k in OBS if narrow[k] > 0.5]
        if flat:
            print(f"  no predictive content for: {', '.join(flat)}")
    else:
        print("VERDICT: EXIT 3 -- NO PREDICTIVE CONTENT")
    print()
    print("  GUARD (carried over): does NOT identify the five-vector "
          "(gate 458),")
    print("  does NOT supply the spatial package (gate 462), does NOT upgrade")
    print("  prediction rows 2 or 10.")
    print("=" * 78)
    print(f"GATE 473 RESULT: {PASSED}/{TOTAL} PASS")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
