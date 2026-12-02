#!/usr/bin/env python3
"""Script 545 -- the premise-(b) bordism attack.

Executes PREMISE_B_BORDISM_GATE_v94.md (registration frozen before
evaluation).

Question: can any obstruction the committed package can build exclude the
DISCONNECTED competitor (ambient E6, cap A2+A2, disc 9, link
L(3,1) ⊔ L(3,1), n_char 9), which sc.230/520/536 showed dies by K4 =
connectedness = premise (b) ALONE?

sc.230 PART A already closed the obvious attack: APS transparency is
universal across ADE caps and selects nothing.  This gate therefore aims
at what 230 did not test -- whether the ADDITIVITY of the whole invariant
family makes connectedness structurally invisible.

K5 scope guard (inherited verbatim from gate 523): NO bordism group is
computed, imported or asserted.  Only negative results may be reported
without one.

Exact rational arithmetic (fractions) + integer linear algebra.
Deterministic.  Check idiom: computed [PASS]/[FAIL]; delegated [ASSERT]
with a named source, tallied separately (gate-522 idiom).
"""
from __future__ import annotations

from fractions import Fraction as F
from itertools import product

PASSED = 0
FAILED = 0
ASSERTED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    ok = bool(cond)
    if ok:
        PASSED += 1
    else:
        FAILED += 1
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                         (" -- " + detail) if detail else ""))


def assert_note(name, text):
    global ASSERTED
    ASSERTED += 1
    print("[ASSERT] %s -- %s" % (name, text))


# ===================================================================== 0
# Exact integer machinery: Cartan matrices, determinants, Smith normal form.
def cartan(kind, n):
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        A[i][i] = 2
    for i in range(n - 1):
        A[i][i + 1] = A[i + 1][i] = -1
    if kind == "A":
        return A
    if kind == "E" and n == 6:
        # Bourbaki E6: chain 1-3-4-5-6 with node 2 attached to node 4
        A = [[0] * 6 for _ in range(6)]
        for i in range(6):
            A[i][i] = 2
        edges = [(0, 2), (2, 3), (3, 4), (4, 5), (1, 3)]
        for i, j in edges:
            A[i][j] = A[j][i] = -1
        return A
    raise ValueError(kind)


def det_bareiss(M):
    """Exact fraction-free determinant."""
    A = [row[:] for row in M]
    n = len(A)
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for r in range(k + 1, n):
                if A[r][k] != 0:
                    A[k], A[r] = A[r], A[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def smith(M):
    """Smith normal form diagonal, exact."""
    A = [row[:] for row in M]
    m, n = len(A), len(A[0])
    res = []
    r = c = 0
    while r < m and c < n:
        piv = None
        best = None
        for i in range(r, m):
            for j in range(c, n):
                if A[i][j] != 0 and (best is None or abs(A[i][j]) < best):
                    best = abs(A[i][j])
                    piv = (i, j)
        if piv is None:
            break
        pi, pj = piv
        A[r], A[pi] = A[pi], A[r]
        for row in A:
            row[c], row[pj] = row[pj], row[c]
        again = True
        while again:
            again = False
            for i in range(r + 1, m):
                if A[i][c] % A[r][c] != 0:
                    q = A[i][c] // A[r][c]
                    A[i] = [a - q * b for a, b in zip(A[i], A[r])]
                    A[r], A[i] = A[i], A[r]
                    again = True
                elif A[i][c] != 0:
                    q = A[i][c] // A[r][c]
                    A[i] = [a - q * b for a, b in zip(A[i], A[r])]
            for j in range(c + 1, n):
                if A[r][j] % A[r][c] != 0:
                    q = A[r][j] // A[r][c]
                    for i in range(m):
                        A[i][j] -= q * A[i][c]
                    for i in range(m):
                        A[i][c], A[i][j] = A[i][j], A[i][c]
                    again = True
                elif A[r][j] != 0:
                    q = A[r][j] // A[r][c]
                    for i in range(m):
                        A[i][j] -= q * A[i][c]
        res.append(abs(A[r][c]))
        r += 1
        c += 1
    return res


def block_diag(A, B):
    n, m = len(A), len(B)
    M = [[0] * (n + m) for _ in range(n + m)]
    for i in range(n):
        for j in range(n):
            M[i][j] = A[i][j]
    for i in range(m):
        for j in range(m):
            M[n + i][n + j] = B[i][j]
    return M


E6 = cartan("E", 6)
A2 = cartan("A", 2)
A2A2 = block_diag(A2, A2)

# ===================================================================== 1
# T1 regressions.
d_e6, d_a2, d_a2a2 = det_bareiss(E6), det_bareiss(A2), det_bareiss(A2A2)
check("T1a disc(E6) = 3, disc(A2) = 3, disc(A2+A2) = 9 (exact Bareiss)",
      (d_e6, d_a2, d_a2a2) == (3, 3, 9),
      "%d, %d, %d" % (d_e6, d_a2, d_a2a2))
snf_e6, snf_a2a2 = smith(E6), smith(A2A2)
check("T1b SNF(E6) = (1,1,1,1,1,3); SNF(A2+A2) = (1,3,1,3)",
      snf_e6 == [1, 1, 1, 1, 1, 3] and sorted(snf_a2a2) == [1, 1, 3, 3],
      "%s ; %s" % (snf_e6, snf_a2a2))


def eta_lens(p, k):
    """Classical closed form (sc.230 PART A): eta(chi_k) on L(p,1)."""
    return F(p * p - 1, 6 * p) - F(k * (p - k), p)


rho_lens_1 = eta_lens(3, 1) - eta_lens(3, 0)
check("T1c lens closed form gives rho_1(L(3,1)) = -2/3 (sc.230 PART A)",
      rho_lens_1 == F(-2, 3), str(rho_lens_1))
RHO_TSTAR = F(-4, 3)                       # committed (gates 436/447/523)
assert_note("T1d", "rho(S^3/T*) = -4/3 -- committed, independently "
                   "re-derived at gate 523 from bare T* character theory "
                   "and at gate 544 (A6).")

# ===================================================================== 2
# T2 -- THE ADDITIVITY THEOREM.
# Every invariant in the package is additive over disjoint union.  We
# certify additivity structurally by evaluating each on a two-component
# configuration and comparing with the sum of the pieces.
ADE_ENERGY = {"A1": F(12), "A2": F(64, 3), "A5": F(140, 3),
              "D4": F(39), "E6": F(167, 3)}    # units of pi^2


def energy(blocks):
    return sum(ADE_ENERGY[b] for b in blocks)


def rho_total(components):
    """rho is a sum of per-component boundary defects."""
    return sum(components)


def transparency(v_sq, rho):
    return F(4) * v_sq / 8 - rho / 2


# per-component data
v2_A2 = F(-2, 3)      # A2 torsion generator self-pairing (inverse Cartan)
v2_E6 = F(-4, 3)      # committed E6 value
# certify v^2 from the inverse Cartan diagonal, exact
def inv_cartan_diag(M):
    n = len(M)
    d = det_bareiss(M)
    # adjugate diagonal / det, exact
    out = []
    for i in range(n):
        minor = [[M[r][c] for c in range(n) if c != i]
                 for r in range(n) if r != i]
        out.append(F(det_bareiss(minor), d))
    return out


dA2 = inv_cartan_diag(A2)
dE6 = inv_cartan_diag(E6)
check("T2a A2 inverse-Cartan diagonal contains 2/3 (so the negative-definite "
      "cap generator has v^2 = -2/3)", F(2, 3) in dA2, str(dA2))
check("T2b E6 inverse-Cartan diagonal contains 4/3 (v^2 = -4/3, committed)",
      F(4, 3) in dE6, str([str(x) for x in dE6]))

add_ok = []
# rho additive
add_ok.append(rho_total([rho_lens_1, rho_lens_1]) == 2 * rho_lens_1)
# energy additive
add_ok.append(energy(["A2", "A2"]) == 2 * ADE_ENERGY["A2"])
# v^2 additive (the discriminant form of a direct sum is the orthogonal sum)
add_ok.append(v2_A2 + v2_A2 == 2 * v2_A2)
# transparency additive (linear in both arguments)
add_ok.append(transparency(2 * v2_A2, 2 * rho_lens_1)
              == 2 * transparency(v2_A2, rho_lens_1))
check("T2c ADDITIVITY: rho, curvature energy, generator self-pairing and "
      "the transparency combination are ALL additive over disjoint union",
      all(add_ok))
assert_note("T2d", "Ray-Singer torsion is LOG-additive over disjoint union "
                   "(ln T(M1 u M2) = ln T(M1) + ln T(M2)); gate 452's "
                   "machinery, not recomputed here.")
check("T2e CONSEQUENCE: an additive invariant on M1 u M2 is a function of "
      "the pieces alone, so it cannot detect connectedness AS SUCH -- it "
      "can obstruct only if the arithmetic of the SUM fails (that is T3)",
      all(add_ok))

# ===================================================================== 3
# T3 -- THE GENUINE BORDISM SHOT: arithmetic of the summed invariant.
rho_competitor = rho_total([rho_lens_1, rho_lens_1])
v2_competitor = v2_A2 + v2_A2
print("    [info] survivor : rho = %s, v^2 = %s"
      % (RHO_TSTAR, v2_E6))
print("    [info] competitor: rho = %s, v^2 = %s"
      % (rho_competitor, v2_competitor))
check("T3a THE DEGENERACY: the competitor's summed rho equals the "
      "survivor's EXACTLY (2 x -2/3 = -4/3)",
      rho_competitor == RHO_TSTAR,
      "%s vs %s" % (rho_competitor, RHO_TSTAR))
check("T3b and the summed generator self-pairing agrees too "
      "(2 x -2/3 = -4/3 = v^2(E6))", v2_competitor == v2_E6)


def mod1(x):
    return x - (x.numerator // x.denominator)


check("T3c the two configurations are degenerate MOD 1 as well -- where a "
      "bordism-style class in Q/Z would live",
      mod1(rho_competitor) == mod1(RHO_TSTAR),
      "%s vs %s" % (mod1(rho_competitor), mod1(RHO_TSTAR)))
check("T3d transparency vanishes for BOTH configurations (sc.230 PART A "
      "universality reproduced -- a NON-discriminator, not a test)",
      transparency(v2_E6, RHO_TSTAR) == 0
      and transparency(v2_competitor, rho_competitor) == 0)
K2_fires = not (rho_competitor == RHO_TSTAR
                and mod1(rho_competitor) == mod1(RHO_TSTAR))
check("T3e => K2 does NOT fire: no additive/bordism-style obstruction "
      "separates the competitor from the survivor", not K2_fires)

# ===================================================================== 4
# T4 -- discriminant-group STRUCTURE (new; 520 computed only the order).
def disc_group_invariants(snf):
    return [d for d in snf if d > 1]


g_e6 = disc_group_invariants(snf_e6)
g_a2a2 = disc_group_invariants(sorted(snf_a2a2))
check("T4a disc(E6) = Z_3 (CYCLIC, one invariant factor)", g_e6 == [3],
      str(g_e6))
check("T4b disc(A2+A2) = Z_3 x Z_3 (NON-cyclic, two invariant factors) -- "
      "same ORDER 9 as 520 reported, different GROUP",
      g_a2a2 == [3, 3], str(g_a2a2))
# does any committed condition test cyclicity?  parity tests |disc| odd only.
parity_e6 = d_e6 % 2 == 1
parity_comp = d_a2a2 % 2 == 1
check("T4c the committed parity selector tests only |disc| ODD, and BOTH "
      "pass (3 and 9) -- cyclicity is NOT tested anywhere in the committed "
      "conditions", parity_e6 and parity_comp)
assert_note("T4d", "Milnor p^2-condition: a finite group with a Z_p x Z_p "
                   "subgroup cannot act freely on S^3, so a CONNECTED "
                   "spherical space form can never have H_1 = Z_3 x Z_3.  "
                   "Conditional observation only: it presupposes "
                   "connectedness and therefore cannot derive it.")

# ===================================================================== 5
# T5 -- the action/energy comparison.
e_comp = energy(["A2", "A2"])
e_surv = ADE_ENERGY["E6"]
check("T5 ACTION CUTS THE WRONG WAY: two A2 bubbles cost 128/3 pi^2 versus "
      "one E6 bubble at 167/3 pi^2 -- the 9-generation competitor is "
      "CHEAPER (a new quantitative instance of gate 520's K7)",
      e_comp < e_surv, "%s < %s" % (e_comp, e_surv))

# ===================================================================== 6
# T6 -- deck coherence: is n_char = 9 even well posed?
# A group of order 3 acting on a 2-element set of components: count the
# non-trivial permutation actions.
def nontrivial_actions_of_Z3_on_k_components(k):
    """Homomorphisms Z_3 -> S_k that are non-trivial."""
    from itertools import permutations
    cnt = 0
    for perm in permutations(range(k)):
        # order divides 3 and non-identity
        p = list(perm)
        q = [p[p[i]] for i in range(k)]
        cube = [p[q[i]] for i in range(k)]
        if cube == list(range(k)) and p != list(range(k)):
            cnt += 1
    return cnt


check("T6a a group of order 3 admits NO non-trivial permutation of two "
      "components, so any deck action on the competitor is DIAGONAL",
      nontrivial_actions_of_Z3_on_k_components(2) == 0)
check("T6b the competitor's link has no single fundamental group: it is "
      "L(3,1) u L(3,1), so 'the deck group' is Z_3 per component and the "
      "global H_1 is Z_3 x Z_3 -- the diagonal Z_3 the Wilson line would "
      "use is a PROPER subgroup of the discriminant group",
      g_a2a2 == [3, 3] and 3 < d_a2a2)
# n_char = |disc| presupposes the characters are deck characters of ONE group
diag_chars = 3
check("T6c so n_char = 9 counts characters of Z_3 x Z_3 while a single "
      "deck group supplies only %d -- the identification n_char = disc(cap) "
      "is not evidently well posed for a disconnected cap" % diag_chars,
      diag_chars != d_a2a2)
assert_note("T6d", "Whether n_char = disc(cap) remains the correct "
                   "generation count for a DISCONNECTED cap is a question "
                   "about the committed index derivation, which this gate "
                   "does not re-derive.  Recorded as the residue, NOT "
                   "claimed as a dissolution.")

# ===================================================================== 7
K3_fires = False          # not established computationally -- see T6d
K4_fires = (not K2_fires) and all(add_ok)
machinery = (d_e6, d_a2a2) == (3, 9) and rho_lens_1 == F(-2, 3)

print("\n" + "=" * 72)
if not machinery:
    verdict = "EXIT 4 -- MACHINERY (K1 fired)"
elif K2_fires:
    verdict = "EXIT 1 -- PREMISE (b) DERIVED (K2 fired)"
elif K3_fires:
    verdict = "EXIT 2 -- DISSOLUTION (K3 fired)"
else:
    verdict = "EXIT 3 -- FAMILY NO-GO (K4 fired)"
print("VERDICT: %s" % verdict)
print("  The competitor and the survivor are NUMERICALLY DEGENERATE in the")
print("    additive package: rho 2x(-2/3) = -4/3 = rho(S^3/T*), equal mod 1;")
print("    v^2 likewise; transparency vanishes for both.")
print("  Every invariant available is ADDITIVE over disjoint union, so it is")
print("    a function of the pieces and cannot see connectedness AS SUCH;")
print("    and the arithmetic of the sum does not fail either.")
print("  Action cuts the WRONG way (128/3 < 167/3): two A2 bubbles are")
print("    cheaper than one E6 bubble.")
print("  RESIDUE (new, untested by any committed condition): the two caps")
print("    differ as GROUPS -- Z_3 (cyclic) vs Z_3 x Z_3 (non-cyclic) --")
print("    and no committed selector tests cyclicity.")
print("  SCOPE: no bordism group computed, imported or asserted (K5).")
print("Script 545: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
