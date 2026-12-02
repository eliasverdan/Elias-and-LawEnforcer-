#!/usr/bin/env python3
"""Script 548 -- is discriminant-group cyclicity independently motivated?

Executes CYCLICITY_MOTIVATION_GATE_v94.md (registration frozen before
evaluation).  Gate 546's successor (ii).

sc.221 PART A's certificate is a statement about the REALITY OF CHARACTERS
("every non-trivial Wilson/deck character is complex"), with |Gamma^ab| odd
as its corollary.  This gate tests the criterion in its own terms against
the disconnected competitor, then prices what dropping premise (b) would
actually cost.

Exact arithmetic (fractions / integer group theory).  Deterministic.
Computed checks [PASS]/[FAIL]; delegated [ASSERT] with a named source,
tallied separately (gate-522 idiom).
"""
from __future__ import annotations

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
# Finite abelian groups as tuples of invariant factors.
def elements(inv):
    return list(product(*[range(d) for d in inv]))


def characters(inv):
    """Characters of prod Z_{d_i}, indexed by the same tuples:
    chi_a(x) = exp(2 pi i sum a_j x_j / d_j)."""
    return elements(inv)


def chi_value_exponents(a, x, inv):
    """Return the rational exponent sum_j a_j x_j / d_j, mod 1, as a pair
    (num, den) in lowest terms -- exact, no floating point."""
    from fractions import Fraction as F
    t = sum(F(a[j] * x[j], inv[j]) for j in range(len(inv)))
    t = t - int(t)
    if t < 0:
        t += 1
    return t


def is_real_character(a, inv):
    """chi is real iff chi(x) in {+1,-1} for every x, i.e. every exponent
    is 0 or 1/2."""
    from fractions import Fraction as F
    for x in elements(inv):
        t = chi_value_exponents(a, x, inv)
        if t != 0 and t != F(1, 2):
            return False
    return True


def is_trivial(a):
    return all(v == 0 for v in a)


def order_of(inv):
    o = 1
    for d in inv:
        o *= d
    return o


def is_cyclic_group(inv):
    """Invariant-factor list with all factors > 1; cyclic iff <= 1 factor."""
    nz = [d for d in inv if d > 1]
    return len(nz) <= 1


# ===================================================================== 1
# T1 -- does sc.221's criterion reach the competitor?
SURV = (3,)            # deck group of the survivor: Ab(T*) = Z_3
COMP = (3, 3)          # the competitor's discriminant group Z_3 x Z_3

for name, G in (("survivor Z_3", SURV), ("competitor Z_3 x Z_3", COMP)):
    chars = characters(G)
    nontriv = [a for a in chars if not is_trivial(a)]
    real_nontriv = [a for a in nontriv if is_real_character(a, G)]
    print("    [info] %s: %d characters, %d non-trivial, %d of them REAL"
          % (name, len(chars), len(nontriv), len(real_nontriv)))
    if G == COMP:
        comp_real = real_nontriv
    else:
        surv_real = real_nontriv

check("T1a the SURVIVOR passes sc.221's certificate: every non-trivial deck "
      "character is complex", len(surv_real) == 0)
check("T1b the COMPETITOR ALSO passes sc.221's certificate: all 8 "
      "non-trivial characters of Z_3 x Z_3 are complex too",
      len(comp_real) == 0 and order_of(COMP) == 9)
check("T1c => sc.221's admissibility selector does NOT deliver cyclicity: "
      "it is blind to the difference between Z_3 and Z_3 x Z_3",
      len(surv_real) == 0 and len(comp_real) == 0
      and is_cyclic_group(SURV) and not is_cyclic_group(COMP))
assert_note("T1d", "sc.221 PART A: the certificate exists iff every "
                   "non-trivial Wilson/deck character is COMPLEX (a real "
                   "self-conjugate sector is permanently pinned); "
                   "|Gamma^ab| odd is the corollary, not the primitive.")

# ===================================================================== 2
# T2 -- the connected theorem: for finite Gamma in SU(2), odd => cyclic.
# Abelianisations of the binary polyhedral groups (McKay side, regressed
# against lattice discriminants at gate 546).
GAMMA_AB = {}
for n in range(1, 13):
    GAMMA_AB["Z_%d (A_%d)" % (n, n - 1)] = (n,) if n > 1 else ()
for n in range(4, 13):
    GAMMA_AB["BD (D_%d)" % n] = (4,) if n % 2 == 1 else (2, 2)
GAMMA_AB["T* (E_6)"] = (3,)
GAMMA_AB["O* (E_7)"] = (2,)
GAMMA_AB["I* (E_8)"] = ()

viol = [k for k, g in GAMMA_AB.items()
        if order_of(g) % 2 == 1 and order_of(g) > 1 and not is_cyclic_group(g)]
noncyclic = {k: g for k, g in GAMMA_AB.items() if not is_cyclic_group(g)}
print("    [info] non-cyclic abelianisations over the full ADE list: %s"
      % {k: v for k, v in noncyclic.items()})
check("T2a THEOREM: for every finite Gamma in SU(2), |Gamma^ab| ODD implies "
      "Gamma^ab CYCLIC (no counterexample over the complete ADE list)",
      not viol, "violations: %s" % viol)
check("T2b the only non-cyclic abelianisations are Z_2 x Z_2 (D_even), and "
      "they are EVEN-order, so the committed parity selector kills them "
      "independently",
      all(tuple(sorted(v)) == (2, 2) and order_of(v) % 2 == 0
          for v in noncyclic.values()) and noncyclic)
check("T2c => ON CONNECTED CAPS cyclicity is already implied by parity and "
      "adds NOTHING", not viol)

# ===================================================================== 3
# T3 -- logical placement.
stronger_only_disconnected = (
    not viol                                  # connected: parity => cyclic
    and len(comp_real) == 0                   # disconnected: parity passes
    and not is_cyclic_group(COMP))            # but cyclicity fails
check("T3 cyclicity is strictly stronger than parity ONLY on disconnected "
      "configurations -- exactly where premise (b) already acts; given the "
      "other committed conditions the two are EQUIVALENT IN FORCE",
      stronger_only_disconnected)

# ===================================================================== 4
# T4 -- the cost accounting.
def subgroups_of_order(inv, p):
    """Distinct subgroups of order p (p prime) = distinct kernels of order
    p subgroups; enumerate cyclic subgroups generated by order-p elements."""
    subs = set()
    for x in elements(inv):
        if is_trivial(x):
            continue
        # order of x
        o = 1
        cur = x
        while not is_trivial(cur):
            cur = tuple((cur[j] + x[j]) % inv[j] for j in range(len(inv)))
            o += 1
        if o == p:
            gen = set()
            cur = tuple(0 for _ in inv)
            for _ in range(p):
                gen.add(cur)
                cur = tuple((cur[j] + x[j]) % inv[j] for j in range(len(inv)))
            subs.add(frozenset(gen))
    return subs


sub_comp = subgroups_of_order(COMP, 3)
sub_surv = subgroups_of_order(SURV, 3)
check("T4a I3 COST: Z_3 x Z_3 has %d subgroups of order 3, so identifying "
      "'the' deck Z_3 with the colour centre requires a 1-of-%d discrete "
      "choice the bridge does not supply"
      % (len(sub_comp), len(sub_comp)), len(sub_comp) == 4)

# surjections Z_3 x Z_3 -> Z_3 (needed to state the v+c fusion at all)
def homs_to_Z3(inv):
    out = []
    for a in product(*[range(3) for _ in inv]):
        # phi(x) = sum a_j x_j mod 3 is well defined iff 3 | (3/d_j)... here
        # every d_j = 3 so all a are valid
        out.append(a)
    return out


homs = homs_to_Z3(COMP)
surj = [a for a in homs if any(v % 3 for v in a)]
check("T4b v+c FUSION COST: there are %d non-trivial homomorphisms "
      "Z_3 x Z_3 -> Z_3, none canonical, so sc.221 PART B's fusion "
      "(deck shift = gauge-centre shift, a THEOREM on S^3/T*) cannot even "
      "be STATED for the competitor without a further choice" % len(surj),
      len(surj) == 8)
assert_note("T4c", "n_char is ill-posed for a disconnected cap (gate 546, "
                   "EXIT 1): the committed chain derives the count through "
                   "a SINGLE deck group, and the two defensible readings "
                   "disagree (9 vs 6).")

# ===================================================================== 5
# T5 -- CONTROL: the survivor needs none of these.
canonical_surv = (len(sub_surv) == 1 and is_cyclic_group(SURV)
                  and order_of(SURV) == 3)
check("T5 CONTROL: the survivor needs NONE of these -- deck = Z_3 exactly, "
      "exactly %d subgroup of order 3 (itself), and the v+c fusion is the "
      "identity, hence canonical.  The cost accounting is not measuring an "
      "artifact." % len(sub_surv), canonical_surv)

# ===================================================================== 6
K2 = len(comp_real) > 0
cost_items = (len(sub_comp) > 1) + (len(surj) > 1) + 1   # +1 = n_char (546)
K4 = (not K2) and cost_items >= 2
K3 = (not K2) and not K4
machinery = (not viol) and canonical_surv

print("\n" + "=" * 72)
if not machinery:
    verdict = "EXIT 4 -- MACHINERY (K1 fired)"
elif K2:
    verdict = "EXIT 1 -- INDEPENDENTLY MOTIVATED (K2 fired)"
elif K3:
    verdict = "EXIT 2 -- PURE RESTATEMENT (K3 fired)"
else:
    verdict = "EXIT 3 -- RESTATEMENT WITH A PRICE (K4 fired)"
print("VERDICT: %s" % verdict)
print("  sc.221's certificate is about the REALITY of deck characters.")
print("    Z_3 x Z_3 has odd order, so ALL 8 non-trivial characters are")
print("    complex and the competitor PASSES it: the admissibility selector")
print("    is blind to cyclicity.  Cyclicity is NOT independently forced.")
print("  On CONNECTED caps, parity already implies cyclicity (theorem over")
print("    the full ADE list), so as a condition it adds nothing there;")
print("    it bites only on disconnected configurations -- exactly where")
print("    premise (b) already acts.")
print("  BUT dropping premise (b) is not free.  The competitor costs %d"
      % cost_items)
print("    named additional inputs: a 1-of-4 identification for the I3")
print("    bridge, a 1-of-8 choice to even STATE the v+c fusion, and an")
print("    ill-posed n_char (gate 546).")
print("  => premise (b) is a BOOKKEEPING ECONOMY, not a hidden assumption:")
print("     removing it RELOCATES cost rather than saving it.")
print("Script 548: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
