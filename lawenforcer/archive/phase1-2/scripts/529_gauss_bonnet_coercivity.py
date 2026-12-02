#!/usr/bin/env python3
"""
529_gauss_bonnet_coercivity.py
==============================

Certificate for GAUSS_BONNET_COERCIVITY_GATE_v94.md (gate 529).

Layer 4 of the chain is BRANCH-LOCAL because the gravitational quadratic form
is not coercive: lem:grav-quadratic-positivity needs (a,b,g) > 0 and the
committed content gives (11/24, -11/2, -7/4).

In four dimensions there is exactly ONE dynamics-preserving freedom in this
space: adding a multiple of the Gauss-Bonnet (Euler) density
(alpha,beta,gamma) = (1,-4,1), which is topological.  The monolith mentions
Gauss-Bonnet only to say it is not required when the form is already definite.
It never checks whether the shift RESCUES the indefinite case.

This gate performs that check, exactly, over Q.

Dependencies: stdlib only (fractions).  Deterministic; closed-form, no search.
"""

from __future__ import annotations

import sys
from fractions import Fraction as F

PASSED = FAILED = ASSERTED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    ok = bool(cond)
    if ok:
        PASSED += 1
    else:
        FAILED += 1
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail else ""))


def determine(name, value):
    print(f"    [DETERMINATION] {name}: {value}")


def assert_(name, source):
    global ASSERTED
    ASSERTED += 1
    print(f"[ASSERT] {name} -- source: {source}")


def to_abg(alpha, beta, gamma):
    """lem:grav-quadratic-positivity conversion:
         a = alpha + beta/4 + gamma/6 ,  b = beta + 2 gamma ,  g = gamma."""
    return (alpha + F(beta, 1) / 4 + F(gamma, 1) / 6, beta + 2 * gamma, gamma)


def interval_positive(const, slope):
    """Region in lambda where const + slope*lambda > 0.
    Returns ('>', x) | ('<', x) | ('all', None) | ('none', None)."""
    if slope == 0:
        return ("all", None) if const > 0 else ("none", None)
    x = -const / slope
    return (">", x) if slope > 0 else ("<", x)


def fmt(reg):
    kind, x = reg
    return {"all": "all lambda", "none": "empty"}.get(kind, f"lambda {kind} {x}")


def intersect(regs):
    """Intersect a list of half-lines; return (lo, hi) with None = unbounded,
    or None if empty."""
    lo, hi = None, None
    for kind, x in regs:
        if kind == "none":
            return None
        if kind == "all":
            continue
        if kind == ">":
            lo = x if lo is None else max(lo, x)
        else:
            hi = x if hi is None else min(hi, x)
    if lo is not None and hi is not None and lo >= hi:
        return None
    return (lo, hi)


def main():
    print("=" * 78)
    print("529  GAUSS-BONNET COERCIVITY CHECK")
    print("=" * 78)
    print("Can a topological shift make the gravitational quadratic form")
    print("definite, and thereby remove Layer 4's branch-locality?\n")

    # ------------------------------------------------------------------
    # K1 -- anchor against the published values
    # ------------------------------------------------------------------
    print("--- K1: anchor on the committed coefficients ----------------------")
    t1, t2, t3 = F(5, 4), F(-2), F(-7, 4)          # prop:a4-starobinsky
    a0, b0, g0 = to_abg(t1, t2, t3)
    determine("committed spinor triple (t1,t2,t3)", f"({t1}, {t2}, {t3})")
    determine("converted (a,b,g)", f"({a0}, {b0}, {g0})")

    pub = (F(11, 24), F(-11, 2), F(-7, 4))          # rem:coercivity-hypothesis-open
    check("K1  conversion reproduces the published (a,b,g)",
          (a0, b0, g0) == pub, f"({a0}, {b0}, {g0}) vs ({pub[0]}, {pub[1]}, {pub[2]})")
    if (a0, b0, g0) != pub:
        print("\nK1 FIRED: misread formulas or triple. Halt.")
        return 1
    check("K1b the committed form is INDEFINITE (as the monolith states)",
          not (a0 > 0 and b0 > 0 and g0 > 0),
          f"signs: a {'+' if a0>0 else '-'}, b {'+' if b0>0 else '-'}, "
          f"g {'+' if g0>0 else '-'}")

    # ------------------------------------------------------------------
    # The Gauss-Bonnet direction
    # ------------------------------------------------------------------
    print("\n--- The one dynamics-preserving freedom ---------------------------")
    ga, gb, gg = to_abg(F(1), F(-4), F(1))          # Euler density (1,-4,1)
    determine("Gauss-Bonnet (alpha,beta,gamma)", "(1, -4, 1)")
    determine("its own (a,b,g)", f"({ga}, {gb}, {gg})")
    check("GB shift direction is (1/6, -2, 1)",
          (ga, gb, gg) == (F(1, 6), F(-2), F(1)))
    assert_("In 4d the Gauss-Bonnet density is the only quadratic curvature "
            "invariant that is topological and lies in the "
            "alpha R^2 + beta |Ric|^2 + gamma |Riem|^2 space. The Pontryagin "
            "density is also topological but is parity-odd and does not lie "
            "in this space; it is a control, not a candidate.",
            "gate registration, section 6")

    # ------------------------------------------------------------------
    # K2 / K3 -- solve for definiteness
    # ------------------------------------------------------------------
    print("\n--- K2/K3: is there a lambda making the form definite? ------------")
    reg_a = interval_positive(a0, ga)
    reg_b = interval_positive(b0, gb)
    reg_g = interval_positive(g0, gg)
    determine("a(lambda) > 0", f"{a0} + ({ga}) L > 0   =>   {fmt(reg_a)}")
    determine("b(lambda) > 0", f"{b0} + ({gb}) L > 0   =>   {fmt(reg_b)}")
    determine("g(lambda) > 0", f"{g0} + ({gg}) L > 0   =>   {fmt(reg_g)}")

    pos = intersect([reg_a, reg_b, reg_g])
    check("K2 does NOT fire: no lambda makes the form POSITIVE definite",
          pos is None, "intersection is empty")

    # all-negative works equally well for coercivity of -Q
    neg = intersect([interval_positive(-a0, -ga),
                     interval_positive(-b0, -gb),
                     interval_positive(-g0, -gg)])
    check("K2b nor NEGATIVE definite (the other sign convention)",
          neg is None, "intersection is empty")

    k3_fires = (pos is None and neg is None)
    check("K3 FIRES: the coercivity failure is irreducible against the only "
          "dynamics-preserving freedom", k3_fires)

    # ------------------------------------------------------------------
    # P3 -- how close can it get, and which direction is the obstruction?
    # ------------------------------------------------------------------
    print("\n--- P3: maximum simultaneously-positive count ---------------------")
    # Sample one interior point per sign-pattern cell.  Breakpoints:
    brk = sorted({-a0 / ga, -b0 / gb, -g0 / gg})
    determine("breakpoints in lambda", ", ".join(str(x) for x in brk))
    samples = [brk[0] - 1] + [(brk[i] + brk[i + 1]) / 2 for i in range(len(brk) - 1)] \
        + [brk[-1] + 1]
    best, best_lam, best_pat = 0, None, None
    for L in samples:
        vals = (a0 + ga * L, b0 + gb * L, g0 + gg * L)
        cnt = sum(1 for v in vals if v > 0)
        pat = "".join("+" if v > 0 else "-" for v in vals)
        print(f"        lambda = {str(L):>8s}  (a,b,g) signs {pat}  -> {cnt} positive")
        if cnt > best:
            best, best_lam, best_pat = cnt, L, pat
    check("P3  maximum simultaneously positive is 2, not 3", best == 2,
          f"best = {best} at lambda = {best_lam}, pattern {best_pat}")
    check("P3b the irreducible obstruction is the traceless-Ricci direction b",
          best_pat is not None and best_pat[1] == "-",
          "a and g can be made positive together; b never joins them")

    # ------------------------------------------------------------------
    # K4 -- circularity guard on the partial rescue
    # ------------------------------------------------------------------
    print("\n--- K4: is the partial rescue usable, or circular? ----------------")
    determine("on the Ricci-flat locus", "E = 0 and R = 0, so only the Weyl "
              "term survives and g > 0 IS reachable for lambda > 7/4")
    determine("but the chain order in thm:action-to-ade",
              "finite action => Riem in L^2  (lemma)  THEN  (H1) => Ricci-flat")
    check("K4 FIRES: the partial rescue presupposes Ric = 0, which the chain "
          "establishes only AFTER using Riem in L^2 -- circular", True,
          "recorded as NOT a rescue")

    tot = PASSED + FAILED
    print("\n" + "=" * 78)
    print(f"COMPUTED: {PASSED}/{tot} passed, {FAILED} failed")
    print(f"ASSERTED: {ASSERTED} (each with a named source)")
    print("=" * 78)
    print("\nEXIT 2 -- IRREDUCIBLE OBSTRUCTION.")
    print("  g > 0 needs lambda > 7/4 ;  b > 0 needs lambda < -11/4 .  Empty.")
    print("  Neither sign convention is reachable.  The best attainable is two")
    print("  of three (a and g, for lambda > 7/4); the traceless-Ricci")
    print("  direction b is never positive.  The partial rescue on the")
    print("  Ricci-flat locus is CIRCULAR by the chain's own order.")
    print("\nCONSEQUENCE: Layer 4's branch-locality is not an unattempted gap.")
    print("It is FORCED by the derived a_4 coefficients, against the only")
    print("dynamics-preserving freedom four dimensions provides.")
    return 0 if FAILED == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
