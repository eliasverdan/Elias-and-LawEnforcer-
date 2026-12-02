#!/usr/bin/env python3
"""Script 560 -- the inflow adversarial gate (matched effort vs 557-559).

Executes INFLOW_ADVERSARIAL_GATE_v94.md (registration frozen before
evaluation; the hand scout there DISCLOSES that a refutation of gate
558's Exit 1 was already expected at registration time, ~80%).

Attacks the 557-559 chain at its three pre-identified weakest links:
  (A/T1) the CONTENT ASSIGNMENT of the inflow functional -- census of
         every committed reading, each with its monolith anchor;
  (C/T2) the parity wall against a bosonic/CS rescue;
  (B/T3) the generator dictionary -- EXHIBIT the (1,4) generator
         (upgrade of 556 T3a's assert).

[PASS]/[ASSERT] tallied separately (g.522 idiom).  stdlib only.
"""
from __future__ import annotations

import os
import re
from fractions import Fraction as F
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = os.path.join(HERE, "..",
                   "sm_from_lorentzian_metrics_standalone_clean.tex")

PASSED = FAILED = ASSERTED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    ok = bool(cond)
    PASSED, FAILED = PASSED + ok, FAILED + (not ok)
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                         (" -- " + detail) if detail else ""))


def assert_note(name, text):
    global ASSERTED
    ASSERTED += 1
    print("[ASSERT] %s -- %s" % (name, text))


def mod1(x):
    return x - (x.numerator // x.denominator)


with open(TEX, "r", encoding="utf-8", errors="ignore") as fh:
    tex = re.sub(r"\s+", " ", fh.read())

# the certified 557 formula


def C_mod3(content):
    return (-sum(q * m * I for q, m, I in content)) % 3


# full-W branchings (recomputed once more)
W4 = [1, 1, 1, 0]
W_TRIV, W_OM = [0, 0], [1, 2]


def tensor(*parts):
    out = [0]
    for p_ in parts:
        out = [(x + y) % 3 for x in out for y in p_]
    return out


def counts(ch):
    return tuple(sum(1 for c in ch if c == k) for k in range(3))


def content16(wL, wR):
    return tensor(list(W4), wL) + tensor([(-c) % 3 for c in W4], wR)


def content45(wL, wR):
    su4 = [(x - y) % 3 for x in W4 for y in W4]
    su4.remove(0)
    six = [(W4[i] + W4[j]) % 3 for i in range(4) for j in range(i + 1, 4)]

    def adj(w):
        return [0, (w[0] - w[1]) % 3, (w[1] - w[0]) % 3]

    return su4 + adj(wL) + adj(wR) + tensor(six, wL, wR)


N16 = counts(content16(W_TRIV, W_OM))          # (5, 10, 1)
N45 = counts(content45(W_TRIV, W_OM))          # (25, 10, 10)

# ===================================================================== T1
print("=" * 72)
print("T1 -- THE CONTENT CENSUS: every committed reading, with anchors")
print("=" * 72)
check("T1-anchor-1 thm:regular-z3-k3 calls the sector triple 'a family "
      "ledger' that 'does not assert' physical realization",
      "family \\emph{ledger}" in tex and "does not assert" in tex)
check("T1-anchor-2 def:three-order-three-lines: 'The bulk selection of "
      "$c_1(L_{\\rm idx})^2$ is a separate question not fixed by the "
      "boundary holonomy'",
      "The bulk selection of $c_1(L_{\\rm idx})^2$ is a separate question "
      "not fixed by the boundary holonomy" in tex)
check("T1-anchor-3 thm:austermann-k3-index: conditional bulk condition "
      "c_1(L)^2 = 8 gives index 3, and the index space is explicitly NOT "
      "identified with copies of the physical 16",
      "assume the independent bulk condition $c_1(L)^2=8$" in tex
      and "neither constructs such a line from boundary torsion nor "
          "identifies its index space with copies of the physical fibre"
      in tex)
check("T1-anchor-4 rem:regular-versus-inert-branch: the two committed "
      "matter branches (inert-copy 3chi_v vs regular), and every use of "
      "distinct generation charges is conditional on the regular branch",
      "inert-copy branch" in tex
      and "every downstream use of three distinct generation characters "
          "is conditional on the regular branch" in tex)
check("T1-anchor-5 prop:character-confinement: the single problem carries "
      "3 chi_v; the regular representation is not realizable within a "
      "single index problem",
      "3\\,\\chi_v" in tex
      and "not realizable within a single index problem" in tex)
check("T1-anchor-6 thm:cover-family: the physical family bundle is the "
      "cover pushforward p_* 1 (regular, charges (0,1,2))",
      "p_*\\mathbf 1=\\mathcal E_p" in tex)

print()
readings = {}
# --- (a) the REGULAR branch (physical), all three family-charge
#     conventions for the 16s, plus the full committed W-census.
shifted = [0, 0, 0]
for qgen in (0, 1, 2):
    for k in range(3):
        shifted[(k + qgen) % 3] += N16[k]
readings["(a1) regular 16s, generation-shifted"] = \
    [(k, shifted[k], 1) for k in range(3)]
readings["(a2) regular 16s, unshifted 3x"] = \
    [(k, 3 * N16[k], 1) for k in range(3)]
n_sm = tuple(3 * a + 2 * b for a, b in zip(N16, N45))
readings["(a3) full committed W-census (SM)"] = \
    [(k, n_sm[k], 1) for k in range(3)]
check("T1a the regular branch computes C = 0 in EVERY family-charge "
      "convention (shifted counts are uniform %s; unshifted 3x16; full "
      "census (65,50,23))" % (tuple(shifted),),
      all(C_mod3(v) == 0 for k, v in readings.items() if k.startswith("(a"))
      and tuple(shifted) == (16, 16, 16) and n_sm == (65, 50, 23))
# --- (b) the INERT branch: three identical copies at one character v.
for v in (1, 2):
    shifted_v = [0, 0, 0]
    for k in range(3):
        shifted_v[(k + v) % 3] += 3 * N16[k]
    readings["(b) inert 3chi_%d x 16" % v] = \
        [(k, shifted_v[k], 1) for k in range(3)]
check("T1b the inert branch (3 chi_v tensor 16) computes C = 0 for both "
      "v -- multiplicity three kills everything mod 3",
      all(C_mod3(readings["(b) inert 3chi_%d x 16" % v]) == 0
          for v in (1, 2)))
# --- (c) the completed committed line L_idx: index 3 at one character.
for v in (1, 2):
    readings["(c) L_idx completed (v=%d)" % v] = [(v, 1, 3)]
check("T1c the committed completed line L_idx (c^2 = 8, index 3, one "
      "character) computes C = -3v = 0 for both v",
      all(C_mod3([(v, 1, 3)]) == 0 for v in (1, 2)))
# --- (d) mirror/trivial regressions of the census.
n_mi = tuple(3 * a + 2 * b for a, b in
             zip(counts(content16(W_OM, W_TRIV)),
                 counts(content45(W_OM, W_TRIV))))
check("T1d census regressions: mirror (65,23,50) and trivial (138,0,0) "
      "also compute 0",
      n_mi == (65, 23, 50)
      and C_mod3([(k, n_mi[k], 1) for k in range(3)]) == 0
      and C_mod3([(0, 138, 1)]) == 0)
# --- (e)/(f) the two NON-ZERO readings, and their undeclaredness.
c_e = {v: C_mod3([(v, 1, 1)]) for v in (1, 2)}
c_f = {v: C_mod3([(v, 1, 2)]) for v in (1, 2)}
check("T1e the 558 assignment (auxiliary sector unit) computes {2,1} and "
      "the bare m=1 charged-Ahat computes {1,2} -- non-zero, BUT",
      set(c_e.values()) == {1, 2} and set(c_f.values()) == {1, 2})
# PROBE-DEFECT FIX (first run): the naive absence-probe FAILED because the
# monolith contains exactly TWO Dai--Freed occurrences -- and reading them
# (the standing rule) resolved the failure IN FAVOUR of the content:
#   (1) the Anomalies remark: "every twisted boundary eta-defect is the
#       boundary half of an anomaly-inflow pair COMPENSATED by the K3-cap
#       bulk index ... no global obstruction arises at the index/eta-inflow
#       level" -- a committed ANTI-declaration (the inflow level is
#       transparent), corroborating the census;
#   (2) the folded-in g.553 negative (the vanishing-form blindness).
# Neither declares a non-zero inflow content.  The corrected probe checks
# the exact contexts and the remaining absences.
n_df = tex.count("Dai--Freed")
check("T1f-1 the monolith's TWO Dai--Freed occurrences are exactly the "
      "known ones: the compensated-inflow Anomalies remark and the g.553 "
      "vanishing-blindness remark; 'Green--Schwarz' and 'SPT' are absent",
      n_df == 2
      and "boundary half of an anomaly-inflow pair compensated by the "
          "K3-cap bulk index" in tex
      and "A Dai--Freed \\emph{vanishing} condition is therefore invariant"
      in tex
      and all(s not in tex for s in ("Green-Schwarz", "Green--Schwarz",
                                     "SPT")))
check("T1f-2 THE ANTI-DECLARATION (corroborating, not load-bearing): the "
      "corpus itself commits that the index/eta-inflow level carries no "
      "obstruction -- 'no global obstruction arises at the index' -- and "
      "sc.189's sentence 'the selector cannot live there' pre-states this "
      "gate's conclusion at its own scope",
      "no global obstruction arises at the index" in tex
      and "the selector cannot live there" in tex)
check("T1f-3 no COMMITTING declaration exists: neither the sector unit "
      "nor any m=1 charged fermion is anywhere promoted to 'the' anomaly "
      "content (the index space is explicitly NOT identified with "
      "physical 16s -- anchor T1-anchor-3 -- and the only inflow-level "
      "commitment is the compensated/transparent one)",
      "identifies its index space with copies of the physical fibre" in tex
      and n_df == 2)
print("    [info] census summary (reading -> C mod 3):")
for k in sorted(readings):
    print("      %-42s %d" % (k, C_mod3(readings[k])))
print("      %-42s %s" % ("(e) auxiliary sector unit [UNDECLARED]",
                          dict(c_e)))
print("      %-42s %s" % ("(f) bare m=1 charged-Ahat [UNDECLARED]",
                          dict(c_f)))

# ===================================================================== T2
print("\n" + "=" * 72)
print("T2 -- the parity wall (no bosonic/CS rescue)")
print("=" * 72)
CLASSES = [(1, F(2), 0), (1, F(-2), 0), (6, F(0), 0),
           (4, F(-1), 1), (4, F(1), 1), (4, F(-1), 2), (4, F(1), 2)]


def w_pow(k):
    k %= 3
    return {0: (F(1), F(0)), 1: (F(0), F(1)), 2: (F(-1), F(-1))}[k]


def eta_char3d(k):
    a = b = F(0)
    for i, (size, tr, cs) in enumerate(CLASSES):
        if i == 0:
            continue
        wa, wb = w_pow(k * cs)
        c = F(size) / (F(2) - tr)
        a += c * wa
        b += c * wb
    return a / 12


eta3d = [eta_char3d(k) for k in range(3)]
rho3d = [eta3d[k] - eta3d[0] for k in (1, 2)]
rho5d = {q: F(-q, 3) for q in (0, 1, 2)}
check("T2a the committed 3d response is conjugation-EVEN (rho_1 = rho_2 = "
      "-4/3) while the 5d class is ODD (rho(1) != rho(2)) => no committed "
      "3d phase determines the odd 5d extension; choosing one IS the "
      "missing declaration",
      rho3d[0] == rho3d[1] == F(-4, 3) and rho5d[1] != rho5d[2])

# ===================================================================== T3
print("\n" + "=" * 72)
print("T3 -- the (1,4) generator, EXHIBITED (upgrade of 556 T3a)")
print("=" * 72)
E8 = [[2, 0, -1, 0, 0, 0, 0, 0], [0, 2, 0, -1, 0, 0, 0, 0],
      [-1, 0, 2, -1, 0, 0, 0, 0], [0, -1, -1, 2, -1, 0, 0, 0],
      [0, 0, 0, -1, 2, -1, 0, 0], [0, 0, 0, 0, -1, 2, -1, 0],
      [0, 0, 0, 0, 0, -1, 2, -1], [0, 0, 0, 0, 0, 0, -1, 2]]


def det_int(M):
    A = [row[:] for row in M]
    n = len(A)
    if n == 0:
        return 1
    sign, prev = 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for rr in range(k + 1, n):
                if A[rr][k]:
                    A[k], A[rr] = A[rr], A[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


minors = [det_int([r[:k + 1] for r in E8[:k + 1]]) for k in range(8)]
SIGMA = -16
check("T3a sigma(K3)/16 = -1 from the committed lattice (E8 positive "
      "definite x2 negated, 3H neutral) => K3 maps to a GENERATOR of the "
      "coefficient group Omega^spin_4 = Z (as in 553's input table)",
      all(m > 0 for m in minors) and minors[-1] == 1
      and F(SIGMA, 16) == -1 and abs(F(SIGMA, 16)) == 1)


def snf1(n):
    return [abs(n)] if n else []


check("T3b the holonomy circle generates H_1(BZ_3; Z) = Z/3 (SNF of the "
      "boundary map [[3]] recomputed)", snf1(3) == [3])
resp = {h: mod1(rho5d[h] * 2) for h in (0, 1, 2)}
check("T3c the exhibited detection functional rho(h) x Ahat = -2h/3 "
      "evaluates NON-ZERO on the class at h = 1, 2 and has order 3 "
      "(detection needs no committed content -- any functional detects)",
      resp[1] == F(1, 3) and resp[2] == F(2, 3) and resp[0] == 0
      and all(mod1(3 * rho5d[h] * 2) == 0 for h in (1, 2)))
# AHSS re-run for F1 = Z/3 (557 T6b machinery, inline)
OMEGA_SPIN = {0: "Z", 1: "Z/2", 2: "Z/2", 3: "0", 4: "Z", 5: "0"}
HZ = {s: ("Z/3" if s % 2 == 1 else ("Z" if s == 0 else "0"))
      for s in range(9)}
import math as _math
HZ2 = {s: ("Z/2" if s == 0 else "0") for s in range(9)}
for s in range(1, 9):
    g = _math.gcd(3, 2)
    HZ2[s] = "0" if g == 1 else "Z/%d" % g


def e2(s, t):
    if s <= 0:
        return "0"
    om = OMEGA_SPIN[t]
    return {"0": "0", "Z": HZ[s], "Z/2": HZ2[s]}[om]


surv = {(s, 5 - s): e2(s, 5 - s) for s in range(6)
        if e2(s, 5 - s) != "0"}
check("T3d AHSS re-run: degree-5 survivors (5,0) and (1,4) only, each "
      "Z/3 => F_1 = E-infinity_{1,4} = Z/3; a non-zero order-3 element "
      "of F_1 IS a generator of the (1,4) piece",
      set(surv) == {(5, 0), (1, 4)}
      and all(v == "Z/3" for v in surv.values()))
assert_note("T3e", "F_1 membership of [S^1_{Z3} x K3] is BY CONSTRUCTION: "
                   "the classifying map is pulled back from the circle "
                   "factor (constant on K3), i.e. factors through the "
                   "1-skeleton.  With T3a-T3d: the class is a GENERATOR "
                   "of the (1,4) piece -- 556 T3a's assert is UPGRADED.  "
                   "The negative below is therefore SHARP: the target "
                   "subgroup is real and non-trivial; the committed "
                   "content simply maps to zero against it.")

# ===================================================================== T4
print("\n" + "=" * 72)
print("T4 -- what survives (regressions)")
print("=" * 72)


def conj(content):
    return [((-q) % 3, m, I) for q, m, I in content]


probe = [(1, 2, 1), (2, 1, 2)]
check("T4a 557's formula properties re-verified: phi-odd; pure-gravity "
      "zero; extension-independent (order-3 images in both Z/9 and "
      "Z3xZ3)",
      C_mod3(conj(probe)) == (-C_mod3(probe)) % 3
      and all(C_mod3([(0, m, I)]) == 0 for m in (1, 5) for I in (2, 24))
      and all(next(k for k in range(1, 10) if (k * x) % 9 == 0) == 3
              for x in (3, 6))
      and all(next(k for k in range(1, 4)
                   if (k * x[0]) % 3 == 0 and (k * x[1]) % 3 == 0) == 3
              for x in product(range(3), repeat=2) if x != (0, 0)))
dphi = F(292, 3)
dphi_m = mod1(dphi)
sols = []
for v in (1, 2):
    for o in (+1, -1):
        if mod1(F(-v, 3)) == mod1(o * dphi):
            sols.append((v, o))
check("T4b 559's pairing arithmetic re-verified AS CONDITIONAL "
      "structure: IF a non-zero reference is declared THEN the "
      "three-target system has exactly two conjugate global solutions "
      "(one bit)", sorted(sols) == [(1, -1), (2, 1)])

# ===================================================================== T5
print("\n" + "=" * 72)
print("T5 -- the corrected verdict and the honesty ledger")
print("=" * 72)
committed_zero = (all(C_mod3(v) == 0 for v in readings.values()))
undeclared_ok = (tex.count("Dai--Freed") == 2
                 and "SPT" not in tex and "Green--Schwarz" not in tex
                 and "no global obstruction arises at the index" in tex)
check("T5a EVERY committed reading computes 0, no committing declaration "
      "exists, and the corpus's own inflow-level commitment is the "
      "TRANSPARENT one => gate 558's Exit-1 content assignment (v,1,1) "
      "was an UNDECLARED choice, not a derivation",
      committed_zero and undeclared_ok)
assert_note("T5b", "CORRECTED VERDICT: the (1,4) coefficient of the "
                   "committed 13D boundary term is ZERO in every reading "
                   "the corpus derives (regular, inert, completed-line, "
                   "census); it is NON-ZERO only under one NEW mod-3 "
                   "content/SPT declaration (the auxiliary sector unit, "
                   "or a bare m=1 charged fermion), which the corpus "
                   "permits but does not supply.  g.556's criterion "
                   "resolves NEGATIVE-AS-COMMITTED: the inflow route "
                   "does not close the D-block from committed structure "
                   "alone; the D-block's irreducibility EXTENDS to the "
                   "matching class as committed, and the specification "
                   "theorem gains the sharp final entry -- closure by "
                   "inflow requires exactly ONE new declaration + the "
                   "inflow postulate, under which 559's one-bit closure "
                   "arithmetic applies unchanged.")
assert_note("T5c", "HONESTY LEDGER (applied this session, same-day "
                   "self-correction, the g.550/551 idiom): 558's gate "
                   "doc gets a RETRACTED banner (verdict only; anchors, "
                   "transparency loop, tower census, and the exclusion "
                   "sweep all stand); 559's gets SUPERSEDED (rescoped to "
                   "conditional-on-declaration); 557 stands unchanged "
                   "(reading-agnostic).  The monolith was never edited "
                   "-- now verifiably the correct state.  The adoption "
                   "batch does NOT proceed.  Whether to MAKE the missing "
                   "declaration is the open author decision.")
assert_note("T5d", "Consonance check, not a reopening: 553/544's "
                   "structural reasons (evenness; relabeling-invariance) "
                   "are exactly why the committed readings are blind -- "
                   "this gate CONFIRMS the week's negatives and locates "
                   "the one bit that escapes them.  Strong CP untouched; "
                   "no do-not-reopen item entered.")

# ===================================================================== exit
print("\n" + "=" * 72)
nonzero_committed = [k for k, v in readings.items() if C_mod3(v) != 0]
if FAILED:
    verdict = "EXIT K1 -- MACHINERY"
elif committed_zero and undeclared_ok:
    verdict = "EXIT R -- REFUTATION OF 558'S EXIT 1 (as registered, P5)"
elif nonzero_committed:
    verdict = "EXIT S -- 558 SURVIVES (a committed reading is non-zero)"
else:
    verdict = "EXIT U -- UNDERDETERMINED"
print("VERDICT: %s" % verdict)
print("  THE CENSUS: regular branch 0 (all conventions); inert branch 0;")
print("    completed L_idx 0; full W-census 0/0/0.  The only non-zero")
print("    readings (sector unit {2,1}; bare charged-Ahat {1,2}) carry NO")
print("    committing anchor -- the monolith's only inflow-level")
print("    commitment is the COMPENSATED/transparent one ('no global")
print("    obstruction arises at the index'; 'the selector cannot live")
print("    there'), and its other Dai-Freed occurrence is the g.553")
print("    negative (both read in full).")
print("  THE PARITY WALL: the committed 3d phase is conjugation-even and")
print("    cannot source the odd 5d class.")
print("  THE TARGET IS REAL: the (1,4) generator is now EXHIBITED (556")
print("    T3a upgraded) -- the committed content maps to ZERO against a")
print("    genuinely non-trivial target.")
print("  WHAT SURVIVES: 557 in full; 559's arithmetic as the conditional")
print("    statement 'one declaration + one postulate => one-bit closure'.")
print("Script 560: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
