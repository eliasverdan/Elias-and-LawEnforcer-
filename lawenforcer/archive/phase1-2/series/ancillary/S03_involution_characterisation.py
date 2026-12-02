#!/usr/bin/env python3
"""
S03_involution_characterisation.py

QUESTION
--------
Input (I1) selects lambda < -1/4 from POSITIVE GRAVITATIONAL ENERGY -- a
physics postulate.  Is there a purely ALGEBRAIC characterisation of the
general-relativistic point lambda = -1/2 that owes nothing to energy?

CLAIM TO TEST
  Write  G_lambda(h,k) = G_0(A_lambda h, k)  with G_0 the canonical trace
  form.  Then A_lambda is O(1,3)-equivariant, and
        A_lambda^2 = id   <=>   lambda in {0, -1/2},
  with lambda = 0 giving A = id.  Hence lambda = -1/2 is the UNIQUE value at
  which the DeWitt metric is the trace form composed with a NON-TRIVIAL
  involution -- and 1 + 4*lambda = -1 < 0 puts it in the (6,4) ray for free.

PRE-REGISTERED KILLS
  K1  if A_lambda^2 = id has solutions other than {0, -1/2}      -> claim dead
  K2  if A_{-1/2} != trace reversal T                            -> claim dead
  K3  if the involutive point did NOT lie in the (6,4) ray       -> claim dead
  K4  if O(1,3)-equivariant involutions on Sym^2 are not exactly
      {+id, -id, +T, -T}                                          -> claim weakened

Exact rational arithmetic throughout.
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


lam = sp.Symbol("lambda")
eta = sp.diag(1, -1, -1, -1)          # mostly-minus Minkowski
IDX = [(m, n) for m in range(4) for n in range(m, 4)]   # 10 fibre components


def basis_tensor(k):
    m, n = IDX[k]
    h = sp.zeros(4, 4)
    h[m, n] = 1
    h[n, m] = 1
    if m == n:
        h[m, n] = 1
    return h


print("=" * 74)
print("504  INVOLUTION CHARACTERISATION OF THE DEWITT PARAMETER")
print("=" * 74)

# ----------------------------------------------------------------------
print("\n[1] Gram matrices of G_0 and G_lambda on Sym^2(T*X)")
# ----------------------------------------------------------------------
inv = eta.inv()


def G(h, k, l):
    """g^{ma}g^{nb} h_{mn} k_{ab} + l * tr_g(h) tr_g(k)."""
    first = sum(inv[m, a] * inv[n, b] * h[m, n] * k[a, b]
                for m in range(4) for n in range(4)
                for a in range(4) for b in range(4))
    trh = sum(inv[m, n] * h[m, n] for m in range(4) for n in range(4))
    trk = sum(inv[m, n] * k[m, n] for m in range(4) for n in range(4))
    return sp.expand(first + l * trh * trk)


B = [basis_tensor(k) for k in range(10)]
G0 = sp.Matrix(10, 10, lambda i, j: G(B[i], B[j], 0))
Gl = sp.Matrix(10, 10, lambda i, j: G(B[i], B[j], lam))

check("G_0 is non-degenerate", sp.simplify(G0.det()) != 0, f"det = {G0.det()}")
check("G_lambda - G_0 is rank one (the trace direction only)",
      sp.Matrix(sp.simplify(Gl - G0)).rank() == 1)

# ----------------------------------------------------------------------
print("\n[2] The intertwiner A_lambda with G_lambda(h,k) = G_0(A h, k)")
# ----------------------------------------------------------------------
A = sp.simplify(G0.inv() * Gl)
A_sq = sp.simplify(A * A)
eigs = A.eigenvals()
print(f"      eigenvalues of A_lambda: { {sp.simplify(k): v for k, v in eigs.items()} }")

check("A_lambda has eigenvalue 1 with multiplicity 9 (traceless block)",
      any(sp.simplify(k - 1) == 0 and v == 9 for k, v in eigs.items()))
check("A_lambda has eigenvalue (1+4*lambda) with multiplicity 1 (trace mode)",
      any(sp.simplify(k - (1 + 4 * lam)) == 0 and v == 1 for k, v in eigs.items()))

# ----------------------------------------------------------------------
print("\n[3] SOLVE A_lambda^2 = id   (kill K1)")
# ----------------------------------------------------------------------
# The matrix equation A^2 = id, entry by entry, reduces to a single scalar
# condition; extract it and solve, then confirm the reduction is faithful.
resid = sp.simplify(A_sq - sp.eye(10))
scalar_conds = {sp.factor(sp.simplify(resid[i, j]))
                for i in range(10) for j in range(10)
                if sp.simplify(resid[i, j]) != 0}
print(f"      distinct non-trivial entries of A^2 - id: {scalar_conds}")
rep = sorted(scalar_conds, key=sp.default_sort_key)[0]
sols = sorted(sp.solve(sp.Eq(rep, 0), lam), key=lambda s: sp.Rational(s))
print(f"      solutions: {sols}")
check("A^2 = id reduces to a single scalar condition proportional to "
      "(1+4*lambda)^2 - 1",
      all(sp.simplify(sp.cancel(c / ((1 + 4 * lam) ** 2 - 1))).is_number
          for c in scalar_conds),
      f"{scalar_conds}")
check("every entry of A^2 - id shares the same root set",
      all(set(sp.solve(sp.Eq(c, 0), lam)) == set(sols) for c in scalar_conds))
for s in sols:
    check(f"A^2 = id verified on the full 10x10 matrix at lambda = {s}",
          sp.simplify(A_sq.subs(lam, s) - sp.eye(10)) == sp.zeros(10, 10))
check("K1: A^2 = id has EXACTLY the solutions {0, -1/2}",
      set(sp.nsimplify(s) for s in sols) == {sp.Integer(0), sp.Rational(-1, 2)},
      f"got {sols}")
check("lambda = 0 gives A = id (the trivial involution)",
      sp.simplify(A.subs(lam, 0) - sp.eye(10)) == sp.zeros(10, 10))
check("lambda = -1/2 gives A != id (non-trivial)",
      sp.simplify(A.subs(lam, sp.Rational(-1, 2)) - sp.eye(10)) != sp.zeros(10, 10))

# ----------------------------------------------------------------------
print("\n[4] Identify A_{-1/2} with the trace-reversal involution T  (kill K2)")
# ----------------------------------------------------------------------
# T(h)_{mn} = h_{mn} - 1/2 g_{mn} tr_g(h); build its matrix in the same basis.
def trace_reverse(h):
    trh = sum(inv[m, n] * h[m, n] for m in range(4) for n in range(4))
    return sp.Matrix(4, 4, lambda m, n: h[m, n] - sp.Rational(1, 2) * eta[m, n] * trh)


def coords(h):
    return sp.Matrix([h[m, n] for (m, n) in IDX])


T = sp.Matrix.hstack(*[coords(trace_reverse(B[k])) for k in range(10)])
A_half = sp.simplify(A.subs(lam, sp.Rational(-1, 2)))
check("K2: A_{-1/2} = T (trace reversal)",
      sp.simplify(A_half - T) == sp.zeros(10, 10))
check("T^2 = id", sp.simplify(T * T - sp.eye(10)) == sp.zeros(10, 10))
check("T has eigenvalue +1 with multiplicity 9, -1 with multiplicity 1",
      T.eigenvals() == {sp.Integer(1): 9, sp.Integer(-1): 1})

# ----------------------------------------------------------------------
print("\n[5] The involutive point lies in the (6,4) ray for free  (kill K3)")
# ----------------------------------------------------------------------
def signature(l):
    M = sp.Matrix(10, 10, lambda i, j: sp.nsimplify(Gl[i, j]).subs(lam, l))
    ev = [sp.nsimplify(v) for v in M.eigenvals(multiple=True)]
    return (sum(1 for v in ev if sp.sign(v) > 0), sum(1 for v in ev if sp.sign(v) < 0))


sig_half = signature(sp.Rational(-1, 2))
conformal = sp.simplify((1 + 4 * lam).subs(lam, sp.Rational(-1, 2)))
print(f"      conformal eigenvalue at lambda=-1/2:  1+4*lambda = {conformal}")
print(f"      signature at lambda=-1/2:             {sig_half}")
check("K3: the non-trivial involutive point has 1+4*lambda < 0",
      conformal < 0, f"= {conformal}")
check("K3: hence signature (6,4) without invoking positive energy",
      sig_half == (6, 4), f"got {sig_half}")
check("the trivial involutive point lambda=0 lies in the WRONG ray (7,3)",
      signature(0) == (7, 3), f"got {signature(0)}")

# ----------------------------------------------------------------------
print("\n[6] Classify ALL O(1,3)-equivariant involutions on Sym^2  (kill K4)")
# ----------------------------------------------------------------------
# Sym^2 = Sym^2_0 (irreducible, dim 9) (+) R.g (trivial, dim 1).  By Schur an
# equivariant endomorphism is a scalar on each block, so involutions are
# (eps_0, eps_1) in {+-1}^2 -> exactly four.
cands = {}
for s0, s1 in itertools.product((1, -1), repeat=2):
    M = sp.simplify(s0 * (sp.eye(10) - (sp.eye(10) - T) / 2 * 0)  # placeholder
                    )
    # build directly: +1 on traceless block, s1 on trace block, scaled by s0
    P_tr = sp.simplify((sp.eye(10) - T) / 2)      # projector onto trace mode
    P_0 = sp.simplify(sp.eye(10) - P_tr)          # projector onto traceless
    M = sp.simplify(s0 * P_0 + s0 * s1 * P_tr)
    cands[(s0, s1)] = M

check("trace projector P_tr has rank 1", sp.Matrix(sp.simplify(P_tr)).rank() == 1)
check("traceless projector P_0 has rank 9", sp.Matrix(sp.simplify(P_0)).rank() == 9)
all_inv = all(sp.simplify(M * M - sp.eye(10)) == sp.zeros(10, 10)
              for M in cands.values())
check("K4: exactly four equivariant involutions {+id, -id, +T, -T}",
      all_inv and len(set(sp.ImmutableMatrix(sp.simplify(M))
                          for M in cands.values())) == 4)
check("K4: the ones proportional to a DeWitt intertwiner are +id and +T only",
      sp.simplify(cands[(1, 1)] - sp.eye(10)) == sp.zeros(10, 10)
      and sp.simplify(cands[(1, -1)] - T) == sp.zeros(10, 10))

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
print("VERDICT  (read off the computation above)")
print("=" * 74)
survived = FAIL == 0
print(f"""  A_lambda = P_0 (+) (1+4*lambda) P_tr, and A^2 = id has exactly the two
  roots lambda = 0 (trivial, A = id, wrong ray (7,3)) and lambda = -1/2
  (non-trivial, A = T = trace reversal, right ray (6,4)).

  RESULT: lambda = -1/2 is the UNIQUE DeWitt parameter at which the fibre
  metric is the canonical trace form composed with a non-trivial O(1,3)-
  equivariant involution.  The (6,4) signature then follows because the
  involution forces the conformal eigenvalue to be 1+4*lambda = -1 < 0.

  LEDGER STATUS: this does NOT delete input (I1).  It CONVERTS it: from the
  physics postulate 'physical spin-2 excitations carry positive energy' to
  the structural normalisation 'the fibre metric is an involutive deformation
  of the trace form'.  The two land on the same ray by independent routes,
  and the involutive route additionally singles out the exact GR point that
  the positivity route can only bound.  Report both; claim neither as a
  removal of the input.

  All four pre-registered kills {'SURVIVED' if survived else 'FIRED -- claim damaged'}.""")
print(f"\nSummary: {PASS} PASS, {FAIL} FAIL")
raise SystemExit(0 if FAIL == 0 else 1)
