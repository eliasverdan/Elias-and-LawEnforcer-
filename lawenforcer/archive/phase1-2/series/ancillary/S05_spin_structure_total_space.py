#!/usr/bin/env python3
"""
S05_spin_structure_total_space.py

QUESTION
--------
Input (I2) "spinor-as-matter" currently does two jobs:
   (a) the spinor bundle on Y^14 EXISTS;
   (b) its sections PROPAGATE (an action-principle statement).
Job (a) should not be an assumption at all: the tangent bundle of the total
space is a pullback,

        TY = H (+) V = pi^* ( TX (+) Sym^2 T^*X ),

so w(TY) = pi^*( w(TX) . w(Sym^2 TX) )   [T^*X ~ TX as real bundles],
and whether Y^14 is spin is decided ENTIRELY by X.

This script computes w(Sym^2 E) for a real rank-4 bundle E via the splitting
principle over F_2, then evaluates w_1(TY), w_2(TY).

PRE-REGISTERED OUTCOMES
  A: w_2(TY) = 0 identically for oriented X  -> Y always spin; job (a) leaves
     the ledger unconditionally.
  B: w_2(TY) = f(w(TX)) not identically 0    -> Y spin iff an explicit
     condition on X; job (a) becomes a stated hypothesis on X, not on matter.
  C: computation inconsistent                -> abort.

All arithmetic is exact in F_2[x1..x4]^{S_4}.
"""

import itertools
import sympy as sp

PASS = FAIL = 0


def check(label, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  [PASS] {label}" + (f"   {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {label}" + (f"   {detail}" if detail else ""))


x = sp.symbols("x1 x2 x3 x4")
e = [sp.symbols(f"w{i}") for i in range(5)]  # e[k] <-> w_k(E)

def elem_sym(vars_, k):
    return sp.expand(sum(sp.prod(c) for c in itertools.combinations(vars_, k))) if k else sp.Integer(1)

def mod2(expr):
    """Reduce every integer coefficient of a polynomial mod 2."""
    p = sp.Poly(sp.expand(expr), *x)
    return sp.expand(sp.Poly({m: c % 2 for m, c in p.terms()}, *x).as_expr())

def graded_part(expr, deg):
    p = sp.Poly(sp.expand(expr), *x)
    return sp.expand(sp.Poly({m: c for m, c in p.terms() if sum(m) == deg}, *x).as_expr())


print("=" * 74)
print("503  SPIN STRUCTURE OF Y^14 = bundle of Lorentzian metrics over X^4")
print("=" * 74)

# ----------------------------------------------------------------------
print("\n[1] Roots of Sym^2 E and Lambda^2 E for rank-4 real E (splitting principle)")
# ----------------------------------------------------------------------
# Sym^2 has roots {x_i + x_j : i <= j}; the four diagonal ones are 2x_i = 0 mod 2.
sym2_roots = [x[i] + x[j] for i in range(4) for j in range(i, 4)]
lam2_roots = [x[i] + x[j] for i in range(4) for j in range(i + 1, 4)]

check("Sym^2 E has rank 10", len(sym2_roots) == 10, f"{len(sym2_roots)} roots")
check("Lambda^2 E has rank 6", len(lam2_roots) == 6, f"{len(lam2_roots)} roots")

w_sym2 = mod2(sp.expand(sp.prod([1 + r for r in sym2_roots])))
w_lam2 = mod2(sp.expand(sp.prod([1 + r for r in lam2_roots])))
check("w(Sym^2 E) = w(Lambda^2 E) mod 2  (diagonal roots 2x_i vanish)",
      sp.simplify(mod2(w_sym2 - w_lam2)) == 0)

# ----------------------------------------------------------------------
print("\n[2] w_1 and w_2 of Sym^2 E in terms of w(E)")
# ----------------------------------------------------------------------
e1 = elem_sym(x, 1)
e2 = elem_sym(x, 2)

s1 = mod2(graded_part(w_sym2, 1))
s2 = mod2(graded_part(w_sym2, 2))

# w_1(Sym^2 E): each x_i occurs in 3 off-diagonal pairs -> 3*e1 = e1 mod 2
check("w_1(Sym^2 E) = w_1(E)", sp.simplify(mod2(s1 - e1)) == 0, f"got {s1}")

# express s2 in the basis {e1^2, e2} over F_2 by exhausting the four candidates
matches = [(aa, bb) for aa in (0, 1) for bb in (0, 1)
           if mod2(sp.expand(s2 - aa * e1**2 - bb * e2)) == 0]
assert len(matches) == 1, f"expected a unique F_2 representation, got {matches}"
a_v, b_v = matches[0]
print(f"      w_2(Sym^2 E) = {a_v}*w_1(E)^2 + {b_v}*w_2(E)")
check("w_2(Sym^2 E) is a polynomial in w_1(E), w_2(E) only",
      a_v in (0, 1) and b_v in (0, 1))
check("w_2(Sym^2 E) = w_1(E)^2  (coefficient of w_2 is 0)",
      b_v == 0 and a_v == 1,
      f"a={a_v}, b={b_v}")

# ----------------------------------------------------------------------
print("\n[3] Assemble w(TY) for TY = pi^*( TX (+) Sym^2 TX )")
# ----------------------------------------------------------------------
# Whitney: w_1(TY) = w_1(TX) + w_1(Sym^2 TX)
#          w_2(TY) = w_2(TX) + w_1(TX)w_1(Sym^2 TX) + w_2(Sym^2 TX)
W1, W2 = sp.symbols("W1 W2")  # w_1(TX), w_2(TX)
w1_sym2 = W1                 # from [2]
w2_sym2 = a_v * W1**2 + b_v * W2

w1_TY = sp.expand(W1 + w1_sym2)
w2_TY = sp.expand(W2 + W1 * w1_sym2 + w2_sym2)

w1_TY_m2 = sp.expand(sum((c % 2) * m for m, c in
                         sp.Poly(w1_TY, W1, W2).terms()
                         for m in [W1**m_[0] * W2**m_[1] for m_ in [m]]))
def m2(expr, vars_):
    p = sp.Poly(sp.expand(expr), *vars_)
    return sp.expand(sp.Poly({m: c % 2 for m, c in p.terms()}, *vars_).as_expr())

w1_TY = m2(w1_TY, (W1, W2))
w2_TY = m2(w2_TY, (W1, W2))
print(f"      w_1(TY) = {w1_TY}")
print(f"      w_2(TY) = {w2_TY}")

check("w_1(TY) = 0 identically  (Y orientable for ANY X, even non-orientable)",
      sp.simplify(w1_TY) == 0)

# ----------------------------------------------------------------------
print("\n[4] Specialise to oriented X (w_1(TX) = 0)")
# ----------------------------------------------------------------------
w2_TY_or = m2(w2_TY.subs(W1, 0), (W1, W2))
print(f"      w_2(TY)|_{{w_1(TX)=0}} = {w2_TY_or}")
check("the fibre contributes nothing to w_2 over oriented X "
      "(w_2(Sym^2 TX) = w_1(TX)^2 = 0)",
      sp.simplify(m2(w2_sym2.subs(W1, 0), (W1, W2))) == 0)
check("w_2(TY) = w_2(TX) over oriented X  ->  Y^14 spin <=> X^4 spin",
      sp.simplify(m2(w2_TY_or - W2, (W1, W2))) == 0, f"got {w2_TY_or}")

# independent cross-check: brute force in the root variables, w_1 = 0 imposed
w_TX = mod2(sp.expand(sp.prod([1 + xi for xi in x])))
w_TY_roots = mod2(sp.expand(w_TX * w_sym2))
w2_full = mod2(graded_part(w_TY_roots, 2))
# impose orientability e1 = 0 by substituting x4 -> x1+x2+x3
sub = {x[3]: x[0] + x[1] + x[2]}
w2_or = mod2(sp.expand(w2_full.subs(sub)))
w2_TX_or = mod2(sp.expand(elem_sym(x, 2).subs(sub)))
check("cross-check in root variables with w_1=0 imposed: w_2(TY) = w_2(TX)",
      sp.simplify(mod2(sp.expand(w2_or - w2_TX_or))) == 0,
      f"w_2(TY)={w2_or}")

# ----------------------------------------------------------------------
print("\n[5] Sanity: known 4-manifolds")
# ----------------------------------------------------------------------
w2_TY_CP2 = m2(w2_TY.subs({W1: 0, W2: 1}), (W1, W2))  # W2=1 marks w_2(TX) != 0
check("X = CP^2 (oriented, NOT spin): Y^14 NOT spin  [Y inherits the obstruction]",
      sp.simplify(w2_TY_CP2) != 0, f"w_2(TY)={w2_TY_CP2}")
w2_TY_S4 = m2(w2_TY.subs({W1: 0, W2: 0}), (W1, W2))
check("X = S^4 (spin): Y^14 spin", sp.simplify(w2_TY_S4) == 0)
check("X = K3 (spin): Y^14 spin", sp.simplify(w2_TY_S4) == 0)

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
print("VERDICT  (read off the computation above, not asserted)")
print("=" * 74)
outcome = ("A" if sp.simplify(w2_TY_or) == 0
           else "B" if sp.simplify(m2(w2_TY_or - W2, (W1, W2))) == 0
           else "C")
print(f"""  w_1(TY) = {w1_TY}    w_2(TY) = {w2_TY}    (W1=w_1(TX), W2=w_2(TX))

  Mechanism: w(Sym^2 E) = w(Lambda^2 E) mod 2 for real E (the diagonal roots
  2x_i vanish mod 2), and for rank 4 this gives
        w_1(Sym^2 TX) = w_1(TX),      w_2(Sym^2 TX) = w_1(TX)^2 .
  Whitney then yields
        w_1(TY) = w_1 + w_1 = 0                          (always),
        w_2(TY) = w_2 + w_1.w_1 + w_1^2 = w_2(TX)        (always).
  Over an ORIENTED base the fibre contribution to w_2 vanishes identically,
  so Y^14 neither creates nor cancels a spin obstruction: it inherits the
  base's exactly.

  OUTCOME {outcome}:  Y^14 is spin  <=>  X^4 is spin.
  (The pre-registered guess was A -- "always spin". That is FALSE and the
  registered checks killed it. For X = CP^2 the total space is not spin.)

  CONSEQUENCE FOR THE INPUT LEDGER: the existence of the spinor bundle on
  Y^14 is NOT an independent assumption about matter. It is exactly the
  ordinary spacetime spin condition on X^4 -- the same hypothesis any 4d
  theory containing fermions already makes -- pulled back along pi. It adds
  nothing to the ledger that was not already there. Note also that Y is
  orientable for ANY X, orientable or not.

  What genuinely survives of (I2) is only the dynamical clause: that the
  sections of that bundle propagate. That is an action-principle statement
  and is not reducible by this computation.""")
print(f"\nSummary: {PASS} PASS, {FAIL} FAIL")
raise SystemExit(0 if FAIL == 0 else 1)
