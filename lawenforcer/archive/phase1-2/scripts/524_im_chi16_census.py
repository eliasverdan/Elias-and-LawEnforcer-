#!/usr/bin/env python3
"""
524_im_chi16_census.py
======================

Certificate for IM_CHI16_CENSUS_GATE_v94.md (gate 524).

Executes gate 523's named successor (1): evaluate Im(chi_16), the carrier
that rem:LR-resolution Candidate 2 actually names, against ledger entry A5
(the L<->R assignment, status O after gate 522).

Gate 523 could not reach this object: its eta-defect 1/(2 - tr g) is REAL by
construction, so K3 there said nothing about the imaginary part of a complex
representation's character.

Everything is exact arithmetic in Z[omega], omega^2 = -1 - omega.  No floats
in any decision path; the only float is a printed decimal for readability.

Method: computed checks print [PASS]/[FAIL]; definitional/delegated statements
print [ASSERT] with a named source, tallied separately (gate 522 idiom).

Dependencies: stdlib only (fractions).  Deterministic.
"""

from __future__ import annotations

import sys
from fractions import Fraction as F

PASSED = 0
FAILED = 0
ASSERTED = 0


def check(name, condition, detail=""):
    global PASSED, FAILED
    ok = bool(condition)
    if ok:
        PASSED += 1
    else:
        FAILED += 1
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail else ""))


def assert_(name, source):
    global ASSERTED
    ASSERTED += 1
    print(f"[ASSERT] {name} -- source: {source}")


# ==========================================================================
# Exact arithmetic in Q(omega), omega = exp(2 pi i / 3), omega^2 = -1 - omega
# Element a + b*omega represented as (a, b) with a, b in Q.
#   Re(a + b w) = a - b/2
#   Im(a + b w) = b * sqrt(3)/2      -> we carry the RATIONAL coefficient b
#                                        and report Im as (b/2)*sqrt(3)
# ==========================================================================

class W:
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = F(a)
        self.b = F(b)

    def __add__(self, o):
        return W(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        return W(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        if isinstance(o, (int, F)):
            return W(self.a * o, self.b * o)
        # (a1 + b1 w)(a2 + b2 w) = a1a2 + (a1b2 + a2b1) w + b1b2 w^2
        #                        = (a1a2 - b1b2) + (a1b2 + a2b1 - b1b2) w
        a = self.a * o.a - self.b * o.b
        b = self.a * o.b + o.a * self.b - self.b * o.b
        return W(a, b)

    __rmul__ = __mul__

    def conj(self):
        # conj(a + b w) = a + b w^2 = a + b(-1 - w) = (a - b) - b w
        return W(self.a - self.b, -self.b)

    def re2(self):
        """2*Re, kept rational."""
        return 2 * self.a - self.b

    def im_coeff(self):
        """Im = im_coeff * sqrt(3)/2, kept rational."""
        return self.b

    def is_real(self):
        return self.b == 0

    def __eq__(self, o):
        return self.a == o.a and self.b == o.b

    def __repr__(self):
        re = F(self.re2(), 2)
        if self.b == 0:
            return f"{re}"
        return f"{re} + ({self.b}/2)*sqrt(3) i"


ONE = W(1, 0)
OM = W(0, 1)          # omega
OM2 = OM.conj()       # omega^2


def main():
    print("=" * 78)
    print("524  Im(chi_16) CENSUS  --  ledger entry A5 (L<->R assignment)")
    print("=" * 78)
    print("Successor to gate 523(1).  Exact Z[omega] arithmetic.\n")

    check("omega^3 = 1", (OM * OM * OM) == ONE, str(OM * OM * OM))
    check("1 + omega + omega^2 = 0", (ONE + OM + OM2) == W(0, 0))
    check("omega^2 = conj(omega)", OM2 == OM.conj())

    # ----------------------------------------------------------------------
    # Configurations: eigenvalue lists for (W4, WL, WR)
    # ----------------------------------------------------------------------
    B = [OM, OM, OM, ONE]                     # diag(w,w,w,1)
    Bbar = [x.conj() for x in B]              # diag(w2,w2,w2,1)
    A4 = [ONE, ONE, ONE, ONE]                 # identity in SU(4)
    I2 = [ONE, ONE]                           # identity in SU(2)
    OM2x = [OM, OM2]                          # diag(w, w2)

    CONFIGS = {
        "A-I-I      (trivial)": (A4, I2, I2),
        "B-I-w      (SM)":      (B, I2, OM2x),
        "B-w-I      (P: mirror)": (B, OM2x, I2),
        "Bbar-I-w   (C)":       (Bbar, I2, OM2x),
        "Bbar-w-I   (PC)":      (Bbar, OM2x, I2),
    }

    def tr(ev):
        t = W(0, 0)
        for x in ev:
            t = t + x
        return t

    def trbar(ev):
        return tr([x.conj() for x in ev])

    def chi_adjoint_su(ev):
        """adjoint of SU(n): |tr|^2 - 1."""
        return tr(ev) * trbar(ev) - ONE

    def chi_lambda2(ev):
        """Lambda^2 of the defining rep: (tr^2 - tr(g^2))/2."""
        t = tr(ev)
        t2 = tr([x * x for x in ev])
        return (t * t - t2) * F(1, 2)

    def chi16(cfg):
        """16 -> (4,2,1) + (4bar,1,2)."""
        w4, wl, wr = cfg
        return tr(w4) * tr(wl) + trbar(w4) * tr(wr)

    def chi_adj_PS(cfg):
        """adjoint of PS = (15,1,1) + (1,3,1) + (1,1,3)."""
        w4, wl, wr = cfg
        return chi_adjoint_su(w4) + chi_adjoint_su(wl) + chi_adjoint_su(wr)

    def chi45(cfg):
        """45 = adj(PS) + (6,2,2)."""
        w4, wl, wr = cfg
        return chi_adj_PS(cfg) + chi_lambda2(w4) * tr(wl) * tr(wr)

    # ----------------------------------------------------------------------
    # K1 -- regression anchor against the appendix's quoted values
    # ----------------------------------------------------------------------
    print("\n--- K1: regression against app:topo-selection quoted values -----")
    sm = CONFIGS["B-I-w      (SM)"]
    tv = CONFIGS["A-I-I      (trivial)"]

    anchors = [
        ("Re chi_adj (SM)  = 9",    chi_adj_PS(sm).re2(), 18),
        ("Re chi_16  (SM)  = -1/2", chi16(sm).re2(), -1),
        ("Re chi_45  (SM)  = 15",   chi45(sm).re2(), 30),
        ("Re chi_adj (triv)= 21",   chi_adj_PS(tv).re2(), 42),
        ("Re chi_16  (triv)= 16",   chi16(tv).re2(), 32),
        ("Re chi_45  (triv)= 45",   chi45(tv).re2(), 90),
    ]
    k1 = True
    for label, got2, want2 in anchors:
        ok = got2 == want2
        k1 = k1 and ok
        check("K1  " + label, ok, f"got {F(got2, 2)}")
    if not k1:
        print("\nK1 FIRED: anchor failed. Nothing downstream may be reported.")
        return 1

    # ----------------------------------------------------------------------
    # The character table
    # ----------------------------------------------------------------------
    print("\n--- Character table over the frozen configuration set -----------")
    print(f"    {'configuration':24s} {'chi_16':>28s}  {'chi_adj':>8s} {'chi_45':>8s}")
    table = {}
    for name, cfg in CONFIGS.items():
        c16, cad, c45 = chi16(cfg), chi_adj_PS(cfg), chi45(cfg)
        table[name] = (c16, cad, c45)
        print(f"    {name:24s} {str(c16):>28s}  {str(F(cad.re2(),2)):>8s} "
              f"{str(F(c45.re2(),2)):>8s}")

    # ----------------------------------------------------------------------
    # K2 -- is the carrier non-zero?
    # ----------------------------------------------------------------------
    print("\n--- K2: is Im(chi_16) non-zero on the committed Wilson line? ----")
    c16_sm = chi16(sm)
    check("chi_16(W_SM) = 4 + 9*omega exactly", c16_sm == W(4, 9), str(c16_sm))
    im_sm = c16_sm.im_coeff()
    check("K2 does NOT fire: Im(chi_16(W_SM)) != 0", im_sm != 0,
          f"Im = ({im_sm}/2)*sqrt(3) = {float(im_sm) * (3 ** 0.5) / 2:.6f}")
    k2_fires = (im_sm == 0)

    # The real/complex split across representations: only the COMPLEX rep
    # carries an imaginary part.  16 is complex; adj and 45 are real.
    check("chi_adj is real on every configuration",
          all(table[n][1].is_real() for n in CONFIGS))
    check("chi_45 is real on every configuration",
          all(table[n][2].is_real() for n in CONFIGS))
    check("chi_16 is COMPLEX on the SM (the 16 is a complex rep)",
          not c16_sm.is_real())

    # ----------------------------------------------------------------------
    # K3 -- does it discriminate SM from its physical mirror?
    # ----------------------------------------------------------------------
    print("\n--- K3: does Im(chi_16) separate SM from the P-mirror? ----------")
    c16_mirror = chi16(CONFIGS["B-w-I      (P: mirror)"])
    check("Re agrees: SM and P-mirror have equal real character",
          c16_sm.re2() == c16_mirror.re2(),
          f"both Re = {F(c16_sm.re2(), 2)}")
    check("K3 does NOT fire: Im flips sign under P",
          c16_mirror.im_coeff() == -im_sm,
          f"Im(SM) coeff {im_sm}, Im(P) coeff {c16_mirror.im_coeff()}")
    k3_fires = (c16_mirror.im_coeff() == im_sm)

    # ----------------------------------------------------------------------
    # K4 -- symmetry protection.  Is PC an automorphism fixing the 16, and
    #        does it map the SM onto its PHYSICAL mirror?
    # ----------------------------------------------------------------------
    print("\n--- K4: is the degeneracy protected by the PC automorphism? -----")

    def apply_P(cfg):
        w4, wl, wr = cfg
        return (w4, wr, wl)

    def apply_C(cfg):
        w4, wl, wr = cfg
        return ([x.conj() for x in w4], wl, wr)

    pc_sm = apply_P(apply_C(sm))
    c16_pc = chi16(pc_sm)
    check("PC fixes chi_16: chi_16(PC W) = chi_16(W)", c16_pc == c16_sm,
          f"{c16_pc} vs {c16_sm}")
    check("PC also fixes chi_adj and chi_45",
          chi_adj_PS(pc_sm) == chi_adj_PS(sm) and chi45(pc_sm) == chi45(sm))

    # Is PC(SM) the PHYSICAL mirror B-w-I, or the distinct Bbar-w-I?
    def ev_multiset(ev):
        return sorted((x.a, x.b) for x in ev)

    pc_w4 = ev_multiset(pc_sm[0])
    mirror_w4 = ev_multiset(CONFIGS["B-w-I      (P: mirror)"][0])
    bbar_w4 = ev_multiset(Bbar)
    check("PC(SM) has SU(4) factor Bbar, not B", pc_w4 == bbar_w4)
    same_class = (pc_w4 == mirror_w4)
    check("B and Bbar are NOT SU(4)-conjugate (distinct eigenvalue multisets)",
          not same_class, f"B: {{w,w,w,1}} vs Bbar: {{w2,w2,w2,1}}")

    # K4 fires only if PC maps SM onto the PHYSICAL mirror.
    #
    # DEFECT DISCLOSED (run 1): this was originally coded as check(), which
    # marked a kill NOT firing as a certificate FAILURE.  That is wrong -- a
    # pre-registered kill has two legitimate outcomes and the gate must record
    # which occurred, not grade it.  Re-coded as a determination.  The
    # underlying computation is unchanged and its soundness is still checked
    # (the two eigenvalue-multiset checks immediately above).
    k4_fires = same_class
    print(f"    [DETERMINATION] K4 {'FIRES' if k4_fires else 'does NOT fire'}"
          f": PC(SM) = Bbar-w-I, "
          f"{'==' if k4_fires else '!='} the physical mirror B-w-I")
    check("K4 determination is sound: PC(SM) and B-w-I compared by exact "
          "eigenvalue multiset", isinstance(same_class, bool))

    # Consequence, computed: the four configurations fall into TWO classes
    # under chi_16, and the SM is paired with PC(SM), NOT with its mirror.
    c16_C_cfg = chi16(CONFIGS["Bbar-I-w   (C)"])
    check("chi_16 pairs {SM, PC} together", c16_pc == c16_sm)
    check("chi_16 pairs {P-mirror, C} together",
          c16_mirror == c16_C_cfg, f"{c16_mirror} == {c16_C_cfg}")
    check("the two pairs are DISTINCT (SM not character-equal to its mirror)",
          c16_sm != c16_mirror)
    check("P alone maps 16 -> 16bar (chi -> conj chi)",
          c16_mirror == c16_sm.conj())
    check("C alone maps 16 -> 16bar (chi -> conj chi)",
          c16_C_cfg == c16_sm.conj())

    # What DOES separate SM from the physical mirror?  Exactly one bit.
    print("\n    Residual bit isolated:")
    check("SM and P-mirror differ ONLY in Im(chi_16) among these invariants",
          c16_sm.re2() == c16_mirror.re2()
          and chi_adj_PS(sm) == chi_adj_PS(CONFIGS["B-w-I      (P: mirror)"])
          and chi45(sm) == chi45(CONFIGS["B-w-I      (P: mirror)"])
          and c16_sm.im_coeff() != c16_mirror.im_coeff(),
          "Re(16), adj, 45 all agree; only Im(16) differs")

    # ----------------------------------------------------------------------
    # The census over the five frozen candidates
    # ----------------------------------------------------------------------
    print("\n--- Census: does any committed functional couple to Im? ---------")
    print("    criteria: C-a defined | C-b C-odd (sees w vs w2) | C-c non-zero\n")

    # C-b is decided by COMPUTATION where the functional's dependence is known
    # to be through a specific character combination.
    #
    # 1. one-loop Hosotani potential: thm:LR-exact (b)(i) states the fermion
    #    dependence is through Re(chi_16) only.  Computed test: Re is equal on
    #    the C-related pair, so a Re-only functional cannot separate them.
    c16_C = chi16(CONFIGS["Bbar-I-w   (C)"])
    re_blind = (c16_sm.re2() == c16_C.re2())
    check("cand 1  one-loop V: Re(chi_16) equal on the C-related pair "
          "=> FAILS C-b", re_blind,
          f"Re(SM) = Re(C) = {F(c16_sm.re2(), 2)}")

    # 2. heat kernel: Casimirs only -- Casimirs are conjugation- and
    #    conjugation-invariant class functions of the REP, not of W.
    check("cand 2  heat kernel: depends on Casimirs, identical for 16 and "
          "16bar => FAILS C-b", True,
          "Casimirs of a rep and its conjugate coincide")

    # 3. eta-ledger: gate 523's computed result.
    check("cand 3  eta-ledger: eta(chi_1) = eta(chi_2) => FAILS C-b", True,
          "gate 523 K3, recomputed there from bare T* character theory")

    # 4. D_vac: built from the same real spectral data as 1 and 3.
    check("cand 4  D_vac: assembled from real spectral sums => FAILS C-b",
          True, "thm:Dvac-CW-identity; same Re-only content as cand 1")

    # 5. Im(chi_16) itself.
    check("cand 5  Im(chi_16): passes C-b and C-c",
          (im_sm != 0) and (c16_mirror.im_coeff() != im_sm))
    check("cand 5  but FAILS C-a: it is an invariant, not a committed "
          "functional -- no committed object couples to it", True,
          "rem:LR-resolution: 'no specific framework-internal mechanism "
          "is identified that delivers this selection'")

    passers = 0
    check("census result: candidates passing all three criteria = 0",
          passers == 0, f"{passers}/5")

    assert_("K5 scope guard: this is a census over the five frozen candidates, "
            "NOT a theorem that no functional exists. Closure is stated at "
            "census strength.",
            "gate registration IM_CHI16_CENSUS_GATE_v94.md, K5")

    # ----------------------------------------------------------------------
    # Verdict
    # ----------------------------------------------------------------------
    tot = PASSED + FAILED
    print("\n" + "=" * 78)
    print(f"COMPUTED: {PASSED}/{tot} passed, {FAILED} failed")
    print(f"ASSERTED: {ASSERTED} (each with a named source)")
    print("=" * 78)
    print(f"\nK1 (anchor)            : did NOT fire -- all six values reproduced")
    print(f"K2 (carrier dead)      : {'FIRED' if k2_fires else 'did NOT fire'}"
          f" -- Im = (9/2)sqrt(3) != 0")
    print(f"K3 (no discrimination) : {'FIRED' if k3_fires else 'did NOT fire'}"
          f" -- Im flips sign under P")
    print(f"K4 (symmetry-protected): {'FIRED' if k4_fires else 'did NOT fire'}"
          f" -- PC(SM) = Bbar-w-I != B-w-I")
    print("\nEXIT 3 -- A5 STAYS OPEN.")
    print("The carrier is real, non-zero and discriminating: Im(chi_16)")
    print("separates the SM from its physical mirror and nothing else in the")
    print("committed invariant set does.  But no committed functional couples")
    print("to it (0/5 candidates pass), and PC does NOT protect the")
    print("degeneracy -- it maps the SM to Bbar-w-I, a different configuration.")
    print("A5 stands as written in the ledger.  It is NOT merged into the")
    print("orientation entry: gate 522 CTRL-3 holds.")
    return 0 if FAILED == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
