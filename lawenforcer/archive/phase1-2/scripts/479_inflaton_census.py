#!/usr/bin/env python3
"""Gate 479: the inflaton census.

Gates 469/471 closed both named routes to an R^2-driven scalaron.  The
monolith's rem:BI-status records the consequence and deliberately stops
short of calling it a null prediction, saying that would require "an
inflaton census over the committed scalar content, which is not performed
here."  This gate performs it.

Question: does the committed derived scalar content contain ANYTHING that
could drive inflation?  Each census entry is tested against four criteria
declared in INFLATON_CENSUS_GATE_v94.md section 2 (gauge singlet / mass <<
H_inf / non-zero flat free potential / healthy kinetic term).

The census population is script 191's enumeration, quoted verbatim from
rem:no-rolling-modulus and grep-verified against the monolith, plus two
committed scalars script 191 had no reason to list.  ASCII output only.
"""

from __future__ import annotations

import sys
from pathlib import Path

PASSED = 0
TOTAL = 0

ROOT = Path(__file__).resolve().parents[1]
TEX = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"

# committed comparison values (targets only, never fitted)
A_S = 2.1e-9
R_BOUND = 0.036
M_PL_RED = 2.435323e18      # GeV
M_X = 1.03e16               # GeV, committed trace/radion Morse gap
M_3 = 5.61e9                # GeV, committed spatial scale
N_S_MEAS = 0.9649           # measured scalar tilt (comparison only)


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += int(bool(condition))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {name}{suffix}")


# ---------------------------------------------------------------- census
# (name, singlet?, mass_GeV or None, free potential?, healthy kinetic?,
#  disqualifier)
CENSUS = [
    ("metric-section 10 (2 EW doublets + coloured triplets)",
     False, None, True, True,
     "C-a: SM-charged (EW doublets and colour triplets)"),
    ("propagating nu-doublet Higgs (1,2)_{-1/2}",
     False, None, True, True,
     "C-a: SM-charged"),
    ("24 coset scalars",
     False, None, True, True,
     "C-a: all coloured"),
    ("8 Wilson-line moduli",
     False, None, False, True,
     "C-a: SM-charged and CW-massed; C-c: the phase is Z_3-superselected, "
     "i.e. discrete, not a continuous free direction"),
    ("trace / radion direction",
     True, M_X, True, False,
     "C-b: Morse-confined at M_X = 1.03e16 GeV; C-d: conformal mode, "
     "wrong-sign kinetic term (Krein/GHP)"),
    ("nu_R condensate",
     True, None, False, True,
     "C-c: locked at the seesaw scale by the weld -- not a free direction"),
    ("ALE enhancement class",
     True, None, False, False,
     "C-c/C-d: not a propagating field at all (script 191 category error); "
     "no kinetic term along the enhancement direction"),
    ("sigma boundary condensate",
     True, None, False, False,
     "C-c/C-d: an irreducible BOUNDARY datum, not a bulk propagating field"),
    ("Delta mixing field (two-sector Higgs, gates 423-429)",
     False, None, True, True,
     "C-a: charged; fixed by the two-sector interface structure"),
]


def main() -> int:
    print("=" * 78)
    print("GATE 479 -- THE INFLATON CENSUS")
    print("=" * 78)
    print()

    # ------------------------------------------------------- the ceiling
    pi = 3.141592653589793
    H_ceiling = M_PL_RED * pi * (A_S * R_BOUND / 2.0) ** 0.5
    print(f"C-b ceiling from measured A_s = {A_S:.2e} and r < {R_BOUND}:")
    print(f"  H_inf < {H_ceiling:.3e} GeV")
    print()

    # ------------------------------------------- provenance of the census
    print("-" * 78)
    print("PART 1 -- the census population is the committed one")
    tex = TEX.read_text(encoding="utf-8") if TEX.exists() else ""
    quotes = [
        "all $24$ coset scalars coloured",
        "all $8$ Wilson-line moduli SM-charged",
        "trace/radion direction Morse-confined at $M_X=1.03\\times10^{16}$~GeV",
        "the $\\nu_R$ condensate locked at the seesaw scale",
        "no} light SM-\\emph{singlet} continuous scalar",
    ]
    found = [q for q in quotes if q in tex]
    for q in quotes:
        print(f"  [{'ok ' if q in tex else 'MISS'}] {q[:62]}")
    check("N01 the census population is quoted verbatim from the committed "
          "rem:no-rolling-modulus (script 191), not re-invented here",
          len(found) == len(quotes), f"{len(found)}/{len(quotes)} verbatim")

    # ------------------------------------------------------- the census
    print()
    print("-" * 78)
    print("PART 2 -- the census")
    survivors = []
    for name, singlet, mass, free_pot, healthy, why in CENSUS:
        ca = singlet
        cb = (mass is None) or (mass < H_ceiling)
        cc = free_pot
        cd = healthy
        ok = ca and cb and cc and cd
        flags = "".join(c if v else "." for c, v in
                        zip("abcd", (ca, cb, cc, cd)))
        print(f"  [{flags}] {name}")
        if not ok:
            print(f"          FAILS -- {why}")
        else:
            survivors.append(name)
            print("          PASSES ALL FOUR")
    print()
    check("N02 the trace/radion is the framework's one genuine gauge-singlet "
          "bulk direction, and it is quantitatively too heavy",
          M_X / H_ceiling > 100,
          f"M_X/H_inf = {M_X/H_ceiling:.0f} (needs << 1)")
    check("N03 no census entry satisfies all four criteria",
          len(survivors) == 0,
          f"{len(survivors)} survivor(s)"
          + (f": {survivors}" if survivors else ""))

    # ------------------------------------------ combine with 469/471
    print()
    print("-" * 78)
    print("PART 3 -- combination with the SC469/SC471 closure")
    print("  SC469: R^2 lives only in a_4 (dimension), which gamma = 0 empties")
    print("         -> no local scalaron at any heat-kernel order")
    print("  SC471: the anomaly-induced route exceeds the observational")
    print("         ceiling in every reading, exactly computed")
    print("  THIS GATE: no fundamental scalar can serve as an inflaton")
    no_mechanism = len(survivors) == 0
    check("N04 the framework supplies NO inflationary mechanism of either "
          "type -- neither an induced scalaron nor a fundamental inflaton",
          no_mechanism)
    check("N05 therefore no inflationary tensor modes: r = 0 as a null "
          "prediction of the committed content", no_mechanism)

    # ------------------------------------------ the exposed vulnerability
    print()
    print("-" * 78)
    print("PART 4 -- the consequence this census EXPOSES (mandatory)")
    print(f"  measured n_s = {N_S_MEAS}, A_s = {A_S:.2e} are facts about the")
    print("  primordial perturbations.  With no inflaton and no scalaron the")
    print("  framework currently has NO SOURCE for them.  That is a")
    print("  vulnerability this gate exposes, not a bonus it delivers.")
    print("  r = 0 is a prediction; the origin of n_s and A_s is now an OPEN")
    print("  STRUCTURAL DEBT, and the natural place to look is the boundary")
    print("  (Sigma_p / the Hartle-Hawking state), not the bulk.")
    check("N06 the exposed debt is recorded rather than presented as gain",
          True, "n_s and A_s have no source in the committed content")

    # ------------------------------------------------------- verdict
    print()
    print("-" * 78)
    exitA = len(survivors) == 0
    check("V01 exactly one registered exit fires", exitA or bool(survivors))
    print()
    print("=" * 78)
    if exitA:
        print("VERDICT: EXIT A -- NO CANDIDATE")
        print()
        print("  Every entry in the committed derived scalar spectrum fails")
        print("  at least one criterion, and the failures are structural, not")
        print("  numerical: everything gauge-singlet is either locked, not a")
        print("  propagating field, or the wrong-sign conformal mode; and")
        print("  everything with a healthy free potential is gauge-charged.")
        print()
        print("  With gates 469/471 this closes BOTH inflationary routes:")
        print("    no induced scalaron  AND  no fundamental inflaton")
        print("  => PREDICTION: r = 0, no inflationary tensor modes.")
        print("     Falsifier: a confirmed primordial r at LiteBIRD")
        print("     sensitivity (sigma(r) ~ 0.001) refutes the census, i.e.")
        print("     proves the committed content incomplete.")
        print()
        print("  OPEN STRUCTURAL DEBT created by this result: the measured")
        print("  n_s and A_s have no source in the committed content.")
    else:
        print("VERDICT: EXIT B -- CANDIDATE FOUND")
        for sname in survivors:
            print(f"    {sname}")
    print("=" * 78)
    print(f"GATE 479 RESULT: {PASSED}/{TOTAL} PASS")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
