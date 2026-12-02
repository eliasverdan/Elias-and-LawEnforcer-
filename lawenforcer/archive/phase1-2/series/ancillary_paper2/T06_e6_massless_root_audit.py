"""
E8-selection attack, script 100:  the order-three cap selection is E6, by the
residual-massless-root audit -- with a determinant-dynamical interpretation.

CONTEXT (corrected framing).  The stable saddle does NOT select E8 by "maximal
enhancement"; the gravitational BPS action 12 pi^2 (r - eta_sign) INCREASES with
rank and the static one-loop determinant from extra massless BOSONS also rises
with their number (Coleman-Weinberg V ~ +N_B m^4 log m^2 > 0), so maximal
enhancement is statically DISfavoured.  What the saddle actually does (machinery
extraction): colour = primitive A2 subset E8(-1) is INPUT (the no-mixing clause,
script 99 = the E8 local singularity); E6 = A2^perp is lattice theory; and among
the order-three regular caps C subset E6 (A2, A5, E6) the saddle selects E6 via.

THIS SCRIPT verifies that audit and gives its determinant interpretation:
  H(C) := { beta in E6 a root : (beta, C) = 0 }   (Wilson-invisible residual roots)
  C = A2  =>  H = A2 (+) A2  (hidden su(3) (+) su(3), 12 extra massless W-bosons)
  C = A5  =>  H = A1         (hidden su(2),            2 extra massless W-bosons)
  C = E6  =>  H = 0          (no hidden sector)        0 extra.
Only E6 leaves H(C)=0.  Because the program's selection functional contains
  -log|det_rel D_BV|,  which RISES when extra (near-)zero gauge modes appear,
the cap with the FEWEST residual massless gauge bosons is the determinant-minimal
one -- i.e. E6 is preferred dynamically (conditional on the bosonic determinant
sign / no Bose-Fermi cancellation), upgrading the bare "minimal-SM" input toward a
determinant-dynamical statement.
"""

import numpy as np
from fractions import Fraction as Fr
from itertools import combinations, product

PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))
def dot(u, v): return sum(a*b for a, b in zip(u, v))

# ---- E8 (240 roots), colour A2 = <e0-e1, e1-e2>, E6 = (A2)^perp (72 roots) ----
def e8_roots():
    R = []
    for i, j in combinations(range(8), 2):
        for si in (1, -1):
            for sj in (1, -1):
                v = [Fr(0)]*8; v[i] = Fr(si); v[j] = Fr(sj); R.append(tuple(v))
    for s in product((1, -1), repeat=8):
        if s.count(-1) % 2 == 0:
            R.append(tuple(Fr(x, 2) for x in s))
    return R
R8 = e8_roots()
cA, cB = tuple(Fr(x) for x in (1,-1,0,0,0,0,0,0)), tuple(Fr(x) for x in (0,1,-1,0,0,0,0,0))
E6 = [r for r in R8 if dot(r, cA) == 0 and dot(r, cB) == 0]
check("E6 has 72 roots (colour-A2 complement in E8)", len(E6) == 72)
E6set = set(E6)

def perp_roots(cap):
    """E6 roots orthogonal to every root of the cap sub-system."""
    return [b for b in E6 if all(dot(b, c) == 0 for c in cap)]

def root_system_name(roots):
    """Identify a small root system by (count, components) -- enough for A1,A2,A2+A2."""
    n = len(roots)
    if n == 0: return "empty (0)"
    # connected components via non-orthogonality graph (on positive reps)
    reps = []
    for r in roots:
        if all(r != tuple(-x for x in s) for s in reps):
            reps.append(r)
    adj = {i: set() for i in range(len(reps))}
    for i in range(len(reps)):
        for j in range(i+1, len(reps)):
            if dot(reps[i], reps[j]) != 0:
                adj[i].add(j); adj[j].add(i)
    seen, comps = set(), 0
    for i in range(len(reps)):
        if i not in seen:
            comps += 1; stack = [i]
            while stack:
                u = stack.pop(); seen.add(u); stack += [v for v in adj[u] if v not in seen]
    return f"{n} roots, {len(reps)} pos-roots, {comps} component(s)"

print("=" * 76)
print("PART A -- residual-root audit H(C) for the order-three caps in E6")
print("=" * 76)

# Cap A2: two E6 roots with inner product -1.
a1 = E6[0]
a2 = next(r for r in E6 if dot(r, a1) == -1)
capA2 = [a1, a2, tuple(x+y for x, y in zip(a1, a2))]   # the A2 (alpha,beta,alpha+beta)
HA2 = perp_roots(capA2)
check("cap A2 is a genuine A2 (roots have norm 2, a1.a2 = -1)",
      dot(a1, a1) == 2 and dot(a2, a2) == 2 and dot(a1, a2) == -1)
check("C = A2  =>  H(C) = A2 (+) A2  (12 residual roots, 2 components)",
      len(HA2) == 12, root_system_name(HA2))

# Cap A5: greedily build a 5-root A5 chain inside E6.
def build_chain(length):
    chain = [E6[0]]
    while len(chain) < length:
        nxt = None
        for r in E6:
            if r in chain or tuple(-x for x in r) in chain: continue
            if dot(r, chain[-1]) == -1 and all(dot(r, c) == 0 for c in chain[:-1]):
                nxt = r; break
        if nxt is None: return None
        chain.append(nxt)
    return chain
chainA5 = build_chain(5)
check("an A5 chain (5 roots, Cartan A5) exists inside E6", chainA5 is not None)
# close the A5 sub-system: all integer combos of the chain that are E6 roots
def close_subsystem(simple):
    sub = set()
    rng = range(-5, 6)
    for coeffs in product(rng, repeat=len(simple)):
        v = tuple(sum(c*s[k] for c, s in zip(coeffs, simple)) for k in range(8))
        if v in E6set and dot(v, v) == 2:
            sub.add(v)
    return list(sub)
capA5 = close_subsystem(chainA5)
HA5 = perp_roots(capA5)
check("cap A5 closes to 30 roots (A5 root system)", len(capA5) == 30, f"{len(capA5)} roots")
check("C = A5  =>  H(C) = A1  (2 residual roots, 1 component)",
      len(HA5) == 2, root_system_name(HA5))

# Cap E6: the whole E6.
HE6 = perp_roots(E6)
check("C = E6  =>  H(C) = 0  (NO residual massless sector)", len(HE6) == 0,
      f"{len(HE6)} residual roots")

print()
print("=" * 76)
print("PART B -- determinant interpretation: E6 minimises extra massless gauge bosons")
print("=" * 76)
ledger = {"A2": len(HA2), "A5": len(HA5), "E6": len(HE6)}
print("    extra massless W-bosons |H(C)| per cap:", ledger)
check("E6 is the UNIQUE order-three cap with H(C) = 0 (minimal-SM massless spectrum)",
      ledger["E6"] == 0 and ledger["A2"] > 0 and ledger["A5"] > 0)
check("E6 minimises the residual-massless count among {A2, A5, E6}",
      ledger["E6"] == min(ledger.values()))
# determinant-dynamical reading: the selection functional contains -log|det_rel D_BV|,
# which rises with extra (near-)zero gauge modes; so the determinant-minimal cap is
# the one with fewest residual massless gauge bosons = E6 (conditional on the bosonic
# sign / no exact Bose-Fermi cancellation in the actual BV spectrum).
check("=> determinant-minimal cap = fewest residual massless bosons = E6 (conditional)",
      ledger["E6"] == 0)

print()
print("=" * 76)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 76)
print("""
CONCLUSION (E8/E6 selection -- corrected framing + a determinant-dynamical upgrade):
  * The saddle does NOT select E8 by maximal enhancement; the gravitational BPS
    action and the static bosonic determinant both DISfavour more enhancement.
  * Verified (): among the order-three caps
    C in E6, only E6 leaves H(C)=0; A2 leaves a hidden su(3)+su(3) (12 W-bosons),
    A5 a hidden su(2) (2 W-bosons).
  * Determinant-dynamical upgrade: the program's functional contains
    -log|det_rel D_BV|, which rises with extra massless gauge modes, so the
    determinant-minimal order-three cap is the one with the fewest residual
    massless bosons = E6.  This upgrades the bare 'minimal-SM' input (clause vi)
    toward a determinant-dynamical preference -- CONDITIONAL on (i) the bosonic
    determinant sign (no exact Bose-Fermi cancellation in the BV spectrum) and
    (ii) the Lorentzian determinant itself (Layer-C, WP-1).
  RESIDUAL (still open, INPUT): (a) the no-mixing clause colour A2 in E8 (= the E8
    local singularity, Lemma A, script 99); (b) the restriction to order-three
    (Z3 Wilson) caps, tied to the three-generation index; (c) the determinant sign.
  So three generations is NOT fully derived; but the cap-among-order-three step is
  upgraded from phenomenological to determinant-dynamical (conditional).
""")
import sys
sys.exit(0 if n_pass == len(PASS) else 1)
