#!/usr/bin/env python3
"""Script 546 -- is n_char = disc(cap) well posed for a disconnected cap?

Executes NCHAR_WELLPOSEDNESS_GATE_v94.md (registration frozen before
evaluation).  Executes gate 545's T6 residue -- the only named successor
that could REDUCE the framework's exposure.

sc.230 PART D (T31-T33) derives n_char through the DECK GROUP:
    cap => disc => deck = Ab(Gamma) (McKay, single Gamma)
        => boundary S^3/Gamma => sector family => n_char = |deck|
T32 is the load-bearing identity "cap discriminant = deck order".  This
gate audits whether that chain assigns any count to a TWO-BLOCK cap.

Exact integer arithmetic (Smith normal form of Cartan matrices).
Deterministic.  Computed checks [PASS]/[FAIL]; delegated [ASSERT] with a
named source, tallied separately (gate-522 idiom).
"""
from __future__ import annotations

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
def cartan(kind, n):
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        A[i][i] = 2
    if kind == "A":
        for i in range(n - 1):
            A[i][i + 1] = A[i + 1][i] = -1
        return A
    if kind == "D":
        # chain 0-1-...-(n-3); nodes (n-2),(n-1) both attached to (n-3)
        for i in range(n - 3):
            A[i][i + 1] = A[i + 1][i] = -1
        A[n - 3][n - 2] = A[n - 2][n - 3] = -1
        A[n - 3][n - 1] = A[n - 1][n - 3] = -1
        return A
    if kind == "E":
        edges = {6: [(0, 2), (2, 3), (3, 4), (4, 5), (1, 3)],
                 7: [(0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (1, 3)],
                 8: [(0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (1, 3)]}[n]
        A = [[0] * n for _ in range(n)]
        for i in range(n):
            A[i][i] = 2
        for i, j in edges:
            A[i][j] = A[j][i] = -1
        return A
    raise ValueError(kind)


def smith(M):
    A = [row[:] for row in M]
    m, n = len(A), len(A[0])
    res = []
    r = c = 0
    while r < m and c < n:
        piv, best = None, None
        for i in range(r, m):
            for j in range(c, n):
                if A[i][j] != 0 and (best is None or abs(A[i][j]) < best):
                    best, piv = abs(A[i][j]), (i, j)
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
                if A[i][c] != 0:
                    q = A[i][c] // A[r][c]
                    A[i] = [a - q * b for a, b in zip(A[i], A[r])]
                    if A[i][c] != 0:
                        A[r], A[i] = A[i], A[r]
                        again = True
            for j in range(c + 1, n):
                if A[r][j] != 0:
                    q = A[r][j] // A[r][c]
                    for i in range(m):
                        A[i][j] -= q * A[i][c]
                    if A[r][j] != 0:
                        for i in range(m):
                            A[i][c], A[i][j] = A[i][j], A[i][c]
                        again = True
        res.append(abs(A[r][c]))
        r += 1
        c += 1
    return res


def disc_group(M):
    """Invariant factors > 1 of the discriminant group."""
    return [d for d in smith(M) if d > 1]


def order(g):
    o = 1
    for d in g:
        o *= d
    return o


def is_cyclic(g):
    return len(g) <= 1


# ===================================================================== 1
# T1 -- McKay regression across all ADE of rank <= 8.
LATTICES = ([("A", n) for n in range(1, 9)]
            + [("D", n) for n in range(4, 9)]
            + [("E", n) for n in (6, 7, 8)])
DISC = {}
for kind, n in LATTICES:
    DISC[(kind, n)] = disc_group(cartan(kind, n))

# McKay-side expectations (asserted to the correspondence, compared here)
MCKAY_AB = {}
for n in range(1, 9):
    MCKAY_AB[("A", n)] = [n + 1] if n + 1 > 1 else []
for n in range(4, 9):
    MCKAY_AB[("D", n)] = [4] if n % 2 == 1 else [2, 2]
MCKAY_AB[("E", 6)] = [3]
MCKAY_AB[("E", 7)] = [2]
MCKAY_AB[("E", 8)] = []

mismatch = [k for k in DISC if sorted(DISC[k]) != sorted(MCKAY_AB[k])]
print("    [info] discriminant groups by type:")
for k in LATTICES:
    print("      %s%-2d -> %s (order %d, %s)"
          % (k[0], k[1], DISC[k] or ["1"], order(DISC[k]),
             "cyclic" if is_cyclic(DISC[k]) else "NON-cyclic"))
check("T1a discriminant groups computed by SNF match the McKay "
      "abelianisations for ALL 16 ADE types of rank <= 8",
      not mismatch, "mismatches: %s" % mismatch)
assert_note("T1b", "McKay side (A_n->Z_{n+1}, D_n->Z_4 / Z_2xZ_2, E6->Z_3, "
                   "E7->Z_2, E8->1) cited to the McKay correspondence; "
                   "sc.230 T31 computes Ab(T*) = Z_3 from the presentation.")

# ===================================================================== 2
# T2 -- THE SHARP FACT: is Z_3 x Z_3 realisable by a SINGLE ADE cap?
noncyclic = {k: DISC[k] for k in DISC if not is_cyclic(DISC[k])}
z3z3 = [k for k in DISC if sorted(DISC[k]) == [3, 3]]
print("    [info] non-cyclic single-block discriminant groups: %s"
      % {("%s%d" % k): v for k, v in noncyclic.items()})
check("T2a the ONLY non-cyclic discriminant groups from a single ADE block "
      "are Z_2 x Z_2 (from D_even)",
      all(sorted(v) == [2, 2] for v in noncyclic.values()) and noncyclic,
      str(sorted({tuple(sorted(v)) for v in noncyclic.values()})))
check("T2b Z_3 x Z_3 is NOT the discriminant group of ANY single ADE cap of "
      "rank <= 8 ==> the competitor's discriminant group is not the deck "
      "group of any single bubble, and its 9 'characters' cannot be the "
      "character family of any one deck group", z3z3 == [], str(z3z3))

# the competitor as a two-block lattice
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


A2A2 = block_diag(cartan("A", 2), cartan("A", 2))
g_comp = disc_group(A2A2)
check("T2c the competitor cap A2+A2 has discriminant group Z_3 x Z_3 "
      "(order 9, NON-cyclic)", sorted(g_comp) == [3, 3] and order(g_comp) == 9,
      str(g_comp))

# ===================================================================== 3
# T3 -- the two readings.
read_multiplicative = order(g_comp)                       # |disc| = 9
read_additive = order(DISC[("A", 2)]) + order(DISC[("A", 2)])  # 3 + 3 = 6
print("    [info] competitor count under the two readings: "
      "multiplicative/lattice = %d, additive/index = %d"
      % (read_multiplicative, read_additive))
check("T3a the multiplicative (lattice |disc|) reading gives 9",
      read_multiplicative == 9)
check("T3b the additive (per-bubble index; gate 545 certified every "
      "invariant in this package is additive over disjoint union) gives 6",
      read_additive == 6)
readings_disagree = read_multiplicative != read_additive
check("T3c THE READINGS DISAGREE (9 vs 6) ==> the committed chain "
      "adjudicates neither and assigns the disconnected cap NO determined "
      "count", readings_disagree)

# ===================================================================== 4
# T4 -- deck coherence regression (gate 545 T6).
from itertools import permutations
nontrivial = 0
for p in permutations(range(2)):
    q = [p[p[i]] for i in range(2)]
    cube = [p[q[i]] for i in range(2)]
    if cube == list(range(2)) and list(p) != list(range(2)):
        nontrivial += 1
check("T4 a group of order 3 admits NO non-trivial permutation of two "
      "components, so there is no single deck group acting transitively; "
      "the competitor has two deck groups, not one (g.545 T6 regressed)",
      nontrivial == 0)

# ===================================================================== 5
# T5 -- NON-VACUITY CONTROL: the survivor's chain must survive intact.
surv_single_block = len(disc_group(cartan("E", 6))) == 1
surv_disc = DISC[("E", 6)]
surv_ok = (surv_single_block and surv_disc == [3]
           and is_cyclic(surv_disc) and order(surv_disc) == 3)
check("T5 CONTROL: the SURVIVOR's chain is untouched -- E6 is a single "
      "block with cyclic disc Z_3 of order 3, matching Ab(T*), so "
      "n_char = 3 is derived exactly as sc.230 PART D has it.  The audit "
      "does NOT prove too much.", surv_ok, str(surv_disc))

# ===================================================================== 6
# T6 -- successor (ii): cyclicity.
odd_disc = {k: DISC[k] for k in DISC if order(DISC[k]) % 2 == 1
            and order(DISC[k]) > 1}
all_odd_cyclic = all(is_cyclic(v) for v in odd_disc.values())
check("T6a every single ADE cap with ODD discriminant has a CYCLIC "
      "discriminant group (the non-cyclic case Z_2 x Z_2 is even-order and "
      "dies on the committed parity selector anyway)", all_odd_cyclic,
      str({("%s%d" % k): v for k, v in odd_disc.items()}))
check("T6b so 'the discriminant group is cyclic' is satisfied AUTOMATICALLY "
      "by every connected parity-surviving candidate, and VIOLATED by the "
      "competitor -- a candidate replacement for premise (b) that is no "
      "stronger on the survivors",
      all_odd_cyclic and not is_cyclic(g_comp) and order(g_comp) % 2 == 1)
assert_note("T6c", "sc.221's admissibility survivors are {Z_odd, T*}; "
                   "Ab(Z_odd) = Z_odd and Ab(T*) = Z_3 are both CYCLIC, so "
                   "cyclicity holds across the selector's survivors too.  "
                   "Whether it is independently motivated or a restatement "
                   "of premise (b) is NOT settled here.")

# ===================================================================== 7
K1 = not surv_ok or bool(mismatch)
K4 = readings_disagree or (z3z3 == [])
print("\n" + "=" * 72)
if K1:
    verdict = "EXIT 4 -- MACHINERY / PROVED TOO MUCH (K1 fired)"
elif not readings_disagree and read_multiplicative == 9:
    verdict = "EXIT 2 -- DETERMINED = 9 (gate 520 stands verbatim)"
elif not readings_disagree:
    verdict = "EXIT 3 -- DETERMINED, != 9 (520 numerically corrected)"
else:
    verdict = "EXIT 1 -- NOT DETERMINED (K4 fired)"
print("VERDICT: %s" % verdict)
print("  sc.230 PART D derives n_char through the DECK GROUP:")
print("    n_char = |deck| = |Ab(Gamma)| = |disc(cap)|, the middle equality")
print("    being McKay FOR A SINGLE Gamma (T32: 'cap disc = deck order').")
print("  Z_3 x Z_3 is the discriminant group of NO single ADE cap, so the")
print("    competitor's 9 characters are not any one deck group's family.")
print("  The two defensible readings DISAGREE: 9 (lattice, multiplicative)")
print("    vs 6 (index, additive -- and g.545 proved this package additive).")
print("  ==> the committed chain assigns the DISCONNECTED cap no count.")
print("  Premise (b) is therefore a WELL-FORMEDNESS condition (there is one")
print("    deck group), not a selector between three and nine.")
print("  CONTROL: the survivor's n_char = 3 derivation is untouched.")
print("Script 546: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
