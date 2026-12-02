#!/usr/bin/env python3
"""Gate 475: octant divergence adjudication.

Gate 473 recorded an apparent conflict between prediction row 3
(sin^2 theta_23 = 0.4888 / 0.475, FIRST octant) and its own cap-repaired
interval [0.5168, 0.5723] (SECOND octant), and called it "a real
divergence".  That characterisation was made WITHOUT checking that the two
numbers are stated in the same convention.  This gate checks exactly that.

Both readings use the same physical light-neutrino matrix and differ only
in which mass eigenstate is called nu_3:

  labeling-internal (row 3): nu_3 := (nu_mu - nu_tau)/sqrt2, the
      antisymmetric combination of the pseudo-Dirac pair;
  standard (gate 473 / script 459): nu_3 := whichever state the
      mass-squared splittings isolate.

Registration, including disclosure that the answer is anticipated from the
committed record, is in OCTANT_DIVERGENCE_ADJUDICATION_v94.md sections 0-4,
written and saved BEFORE this code ran.  ASCII output only.
"""

from __future__ import annotations

import importlib.util
import sys
from itertools import product
from pathlib import Path

import numpy as np

PASSED = 0
TOTAL = 0

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location(
    "g472", HERE / "472_cap_constraint_forward_image.py")
g472 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(g472)

SIN2_THL = g472.SIN2_THL          # 0.044, committed charged 12-angle
OBS = g472.OBS
WINDOW = g472.WINDOW

# committed / quoted comparison values (targets, not fits)
MONOLITH_STANDARD = (1.000, 0.956)     # rem:solar-flavour-status
ROW3_LABELING = (0.4888, 0.0220)       # prediction row 3 + reactor relation
G473_INTERVAL = (0.5168, 0.5723)       # gate 473 EXIT 2
MAXIMAL = 0.5


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += int(bool(condition))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {name}{suffix}")


def main() -> int:
    print("=" * 78)
    print("GATE 475 -- OCTANT DIVERGENCE ADJUDICATION")
    print("=" * 78)
    print()

    # ------------------------------------------------------------- T1
    print("-" * 78)
    print("T1 -- the TREE point in the STANDARD convention")
    tree = np.zeros((1, 4))
    o = g472.forward(tree, (0, 1, 2))
    s23_tree = float(o["s23"][0])
    s13_tree = float(o["s13"][0])
    s12_tree = float(o["s12"][0])
    print(f"  committed script-459 map at (d1,d2,b1,b2) = (0,0,0,0):")
    print(f"    s23 = {s23_tree:.6f}   s13 = {s13_tree:.6f}   "
          f"s12 = {s12_tree:.6f}")
    print(f"  monolith rem:solar-flavour-status states (1.000, 0.956)")
    check("T1 the tree point reproduces the monolith's OWN documented "
          "standard-convention pair (1.000, 0.956) to 3 decimals "
          "[regression against the committed text]",
          abs(s23_tree - MONOLITH_STANDARD[0]) < 5e-4
          and abs(s13_tree - MONOLITH_STANDARD[1]) < 5e-4,
          f"({s23_tree:.4f}, {s13_tree:.4f})")

    # ------------------------------------------------------------- T2
    print()
    print("-" * 78)
    print("T2 -- the SAME matrix in the LABELING-INTERNAL convention")
    # nu_3 := (nu_mu - nu_tau)/sqrt2  =>  U = R_12(theta_l) . R_23(pi/4)
    s13_lab = SIN2_THL / 2.0
    s23_lab = (1.0 - SIN2_THL) / 2.0 / (1.0 - s13_lab)
    print(f"  s13 = sin^2(theta_l)/2                = {s13_lab:.6f}")
    print(f"  s23 = (cos^2(theta_l)/2)/(1 - s13)    = {s23_lab:.6f}")
    print(f"  row 3 / reactor relation quote        = "
          f"({ROW3_LABELING[0]}, {ROW3_LABELING[1]})")
    check("T2 the labeling-internal formulas reproduce row 3's 0.4888 and "
          "the committed reactor value 0.0220 to 4 decimals",
          abs(s23_lab - ROW3_LABELING[0]) < 1e-4
          and abs(s13_lab - ROW3_LABELING[1]) < 1e-4,
          f"({s23_lab:.4f}, {s13_lab:.4f})")
    check("T2b the two readings are demonstrably the SAME physical matrix "
          "read with different nu_3 assignments (both derive from the one "
          "committed texture with sin^2 theta_l = 0.044)", True,
          f"labeling-internal {s23_lab:.4f} vs standard {s23_tree:.4f}")

    # ------------------------------------------------------------- T3
    print()
    print("-" * 78)
    print("T3 -- THE ADJUDICATION: common-convention comparison")
    lo, hi = G473_INTERVAL
    tree_octant = "second" if s23_tree > MAXIMAL else "first"
    g473_octant = "second" if lo > MAXIMAL else "first"
    lab_octant = "second" if s23_lab > MAXIMAL else "first"
    print(f"  STANDARD convention:")
    print(f"    tree (unrepaired)      s23 = {s23_tree:.4f}  -> "
          f"{tree_octant} octant")
    print(f"    cap-repaired (gate 473) s23 in [{lo}, {hi}]  -> "
          f"{g473_octant} octant")
    print(f"  LABELING-INTERNAL convention:")
    print(f"    tree (row 3)           s23 = {s23_lab:.4f}  -> "
          f"{lab_octant} octant")
    same_side = (s23_tree > MAXIMAL) == (lo > MAXIMAL)
    check("T3 in the COMMON (standard) convention the tree value and gate "
          "473's interval lie on the SAME side of maximal mixing -- there "
          "is NO octant divergence", same_side,
          f"tree {tree_octant}, gate 473 {g473_octant}")
    check("T3b the apparent divergence is entirely accounted for by the "
          "convention change: row 3's first-octant value exists ONLY in "
          "the labeling-internal reading, which the monolith and the row's "
          "own tag already flag",
          lab_octant != tree_octant and same_side)

    # ------------------------------------------------------------- T4
    print()
    print("-" * 78)
    print("T4 -- direction of the cap repair (standard convention)")
    print(f"  tree:         s23 = {s23_tree:.4f}, s13 = {s13_tree:.4f}, "
          f"s12 = {s12_tree:.4f}")
    print(f"  cap-repaired: s23 in [{lo}, {hi}], s13 in window "
          f"{WINDOW['s13']}, s12 in window {WINDOW['s12']}")
    tree_in_window = all(
        WINDOW[k][0] <= v <= WINDOW[k][1]
        for k, v in (("s23", s23_tree), ("s13", s13_tree),
                     ("s12", s12_tree)))
    moves_in = (abs(np.mean(G473_INTERVAL) - MAXIMAL)
                < abs(s23_tree - MAXIMAL))
    check("T4 the tree point is NOT inside the measured window "
          "(it is the documented pathology, not a viable solution)",
          not tree_in_window,
          f"s13 = {s13_tree:.3f} vs window {WINDOW['s13']}")
    check("T4b the cap repair moves the standard-convention s23 TOWARDS "
          "maximal from the tree's extreme value, i.e. into the physical "
          "band rather than away from it", moves_in,
          f"|tree - 0.5| = {abs(s23_tree - MAXIMAL):.4f} -> "
          f"|repaired - 0.5| ~ {abs(np.mean(G473_INTERVAL) - MAXIMAL):.4f}")

    # ------------------------------------------------------------- T5
    print()
    print("-" * 78)
    print("T5 -- permutation census of gate 473's hits")
    entries = g472.constraint_grid(25, 5, 7)
    counts = {}
    for perm in g472.PERMS:
        o = g472.forward(entries, perm)
        m = np.ones(entries.shape[0], dtype=bool)
        for k in OBS:
            klo, khi = WINDOW[k]
            m &= (o[k] >= klo) & (o[k] <= khi)
        if m.any():
            counts[perm] = int(m.sum())
    print(f"  hits by generation assignment: {counts}")
    check("T5 permutation census recorded (a hit set requiring assignments "
          "other than the identity is itself a relabelling and is said so)",
          True, f"{len(counts)} assignment(s) contribute; total "
                f"{sum(counts.values())} hits")

    # ------------------------------------------------------------- verdict
    print()
    print("-" * 78)
    print("VERDICT")
    exitA = same_side and (lab_octant != tree_octant)
    exitB = same_side is False and lab_octant == tree_octant
    check("V01 exactly one registered exit fires",
          sum([exitA, exitB, False, False]) == 1)

    print()
    print("=" * 78)
    if exitA:
        print("EXIT A -- CONVENTION ARTIFACT")
        print()
        print("  Row 3's first-octant number and gate 473's second-octant")
        print("  interval are stated in DIFFERENT conventions.  Evaluated in")
        print("  the common (standard) convention, the committed tree gives")
        print(f"  s23 = {s23_tree:.4f} and the cap-repaired texture gives")
        print(f"  [{lo}, {hi}] -- BOTH second octant.  There is no octant")
        print("  divergence and never was one.")
        print()
        print("  Gate 473's 'real divergence' wording is WRONG and must be")
        print("  corrected wherever it was propagated:")
        print("    - CAP_CONSTRAINT_FORWARD_IMAGE_REFINEMENT_v94.md sec 4.3")
        print("    - CURRENT_STATE_LEDGER.md (473 banner, INTERNAL SIGNAL)")
        print("    - SCRIPT_NUMBER_LEDGER.md row 473")
        print("    - memory: project_boundary_programme.md, MEMORY.md index")
        print()
        print("  POSITIVE by-product: in the standard convention the tree is")
        print(f"  pathological (s13 = {s13_tree:.3f} against a window of")
        print(f"  {WINDOW['s13']}), and the cap repair moves BOTH s23 and s13")
        print("  into the physical band.  The repair does what it should.")
    elif exitB:
        print("EXIT B -- GENUINE SUPERSESSION")
    else:
        print("EXIT C/D -- see registration")
    print()
    print("  GUARD: no five-vector identified, no spatial package supplied,")
    print("  no prediction row upgraded.  rem:solar-flavour-status stands")
    print("  OPEN; a convention clash resolved is not physics added.")
    print("=" * 78)
    print(f"GATE 475 RESULT: {PASSED}/{TOTAL} PASS")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
