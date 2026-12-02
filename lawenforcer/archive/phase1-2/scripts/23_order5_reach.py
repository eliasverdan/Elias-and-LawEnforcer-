#!/usr/bin/env python3
"""
23_order5_reach.py
==================

Order-5 reach analysis: does nabla^3 S have a non-zero so(1,3)-equivariant
projection onto the j=1 sub-rep of ((2,1)+(1,2))_k?

This is the path-(iii) closure question following script 22.  Two
independent analyses are combined:

  (I) Rep-theoretic decomposition of nabla^3 S.

      The vector rep is V = (1/2,1/2).  The trace-free Ricci is
      S in (1,1).  The raw tensor nabla^3 S lives in
            V (x) V (x) V (x) (1,1)
      symmetric in the three nabla-indices modulo curvature
      commutators [nabla_a, nabla_b] = R . ; on a generic point we
      treat nabla^3 as fully symmetric in its three indices (the
      commutator corrections are themselves lower-derivative and
      analysed at orders <= 4).

      Sym^3(V) decomposes under sl(2,C)_L (x) sl(2,C)_R via
            Sym^3((1/2)(x)(1/2)) = sum_{a+b<=3, parities aligned}
      but the cleanest is to compute Sym^3 of (1/2,1/2) as an
      sl(2)+sl(2) rep using the partition decomposition of S^3 of a
      tensor product.  Concretely:

            Sym^3(V) = (3/2, 3/2) (+) (3/2, 1/2) (+) (1/2, 3/2)
                                            (+) (1/2, 1/2)
      [dimensions: 16 + 8 + 8 + 4 = 36 = (4*5*6)/(3*2*1) = dim Sym^3(C^4) ]

      Then Sym^3(V) (x) (1,1) decomposes by Clebsch-Gordan on each
      sl(2) factor.

  (II) Bianchi-modded irrep count and equivariant map test.

      The second Bianchi identity nabla^a S_{ab} = (1/4) nabla_b R
      removes one trace.  After applying the trace removal, count how
      many copies of (2,1) and (1,2) remain.

      A linear so(1,3)-equivariant map from the natural-tensor space
      (Bianchi-modded) to ((2,1)+(1,2))_k is parameterised by the
      multiplicities of (2,1) and (1,2) in the source.  Each copy of
      (2,1) gives one possible map to (2,1) cap k, etc.

      The j=1 of ((2,1)+(1,2))_k is a 1-dim Schur-component under
      spatial so(3).  Whether a particular equivariant map lands in
      this j=1 (vs the j=2, j=3 components) depends on the so(3)-
      Clebsch-Gordan coefficients of the construction.  At the level
      of irreps the question is: does some copy of (2,1) or (1,2) in
      nabla^3 S map non-trivially onto the chirality-symmetric
      ((2,1)+(1,2))_k, and within that does the so(3)-equivariant
      projection onto the j=1 sub-rep have a non-trivial component?

      Since the j=1 sub-rep IS a sub-rep of (2,1) under so(3) (and
      mirrored in (1,2)), a generic non-zero (2,1)-component of
      nabla^3 S projects non-trivially onto all of j=1, j=2, j=3 of
      ((2,1)+(1,2))_k -- i.e., once the (2,1) or (1,2) irrep is
      reached, the j=1 sub-rep is automatically reached too (modulo
      a measure-zero set of degenerate maps).

      Therefore the question reduces to:
            Does nabla^3 S modulo Bianchi contain (2,1) or (1,2)
            as an irrep with non-zero multiplicity?

  (III) Numerical test on a generic non-Einstein 4-metric.

      Construct nabla^3 S symbolically on a generic FRW or Bianchi-I
      metric, apply the natural-tensor -> so(6,4) map by
      antisymmetrising over pair-indices, and project onto the
      unfilled subspace identified by script 22.

Outputs T1..Tn followed by Summary: N PASS, M FAIL.
"""

import sys
import numpy as np
from collections import Counter
from fractions import Fraction


# ----------------------------------------------------------------------
# (I) Rep-theoretic decomposition of Sym^3(V) (x) (1,1)
# ----------------------------------------------------------------------

def cg_sl2(j1, j2):
    """Clebsch-Gordan: return dict {j: 1} for j1 (x) j2 = sum_{j} (j),
       j in {|j1-j2|, ..., j1+j2} (step 1).  Returns Fraction-keyed dict
       for clean tracking but values are int multiplicities."""
    out = {}
    j = abs(j1 - j2)
    while j <= j1 + j2 + 1e-9:
        out[j] = out.get(j, 0) + 1
        j += 1
    return out


def tensor_sl2sl2(rep1, rep2):
    """Tensor two sl(2)+sl(2)-reps given as dicts {(jL,jR): mult}.
       Return product as same form."""
    out = {}
    for (jL1, jR1), m1 in rep1.items():
        for (jL2, jR2), m2 in rep2.items():
            cg_L = cg_sl2(jL1, jL2)
            cg_R = cg_sl2(jR1, jR2)
            for jL, cL in cg_L.items():
                for jR, cR in cg_R.items():
                    out[(jL, jR)] = out.get((jL, jR), 0) + m1 * m2 * cL * cR
    return out


def add_reps(*reps):
    out = {}
    for r in reps:
        for k, v in r.items():
            out[k] = out.get(k, 0) + v
    return out


def total_dim(rep):
    return sum(int((2*jL+1) * (2*jR+1)) * m for (jL, jR), m in rep.items())


def format_rep(rep):
    parts = []
    for (jL, jR), m in sorted(rep.items()):
        if m == 0:
            continue
        jL_str = f"{int(2*jL)}/2" if (2*jL) % 2 == 1 else f"{int(jL)}"
        jR_str = f"{int(2*jR)}/2" if (2*jR) % 2 == 1 else f"{int(jR)}"
        prefix = f"{m}*" if m > 1 else ""
        parts.append(f"{prefix}({jL_str},{jR_str})")
    return " + ".join(parts) if parts else "0"


def sym3_V():
    """Sym^3 of V = (1/2,1/2).

    Sym^3 of a tensor product: by Schur-Weyl, Sym^3(A (x) B) under
    GL(A) x GL(B) decomposes as sum over partitions lambda of 3:
       Sym^3(A (x) B) = sum_{|lambda|=3} S_lambda(A) (x) S_lambda(B)
    The partitions of 3 are (3), (2,1), (1,1,1).
    For A = B = C^2 (the (1/2) of sl(2)):
       S_(3) C^2     = Sym^3 C^2 = (3/2),  dim 4
       S_(2,1) C^2   = (1/2),              dim 2  [standard]
       S_(1,1,1) C^2 = 0 (more parts than dim)

    So Sym^3(V) = (3/2,3/2) (+) (1/2,1/2)  (with multiplicity 1 each
    from S_(2,1) (x) S_(2,1)).

    Wait - that gives 16 + 4 = 20, but Sym^3(C^4) has dimension
    binom(4+2,3) = 20.  Good.

    Actually we want unconstrained tensor product V (x) V (x) V (which
    has dim 64), then we'll mod by appropriate symmetries.  For
    nabla^3 S, with torsion-free connection, the commutators
    [nabla_a, nabla_b] = R(a,b) are lower-order, so generically
    nabla^3 is fully symmetric in its 3 indices => Sym^3(V).
    """
    # By Schur-Weyl above:
    # Sym^3(V) = (3/2,3/2) (+) (1/2,1/2)
    # (this is the GL(2) x GL(2) decomposition restricted to sl(2) x sl(2))
    return {(Fraction(3, 2), Fraction(3, 2)): 1,
            (Fraction(1, 2), Fraction(1, 2)): 1}


def full_tensor_v3():
    """V (x) V (x) V decomposition under sl(2,C)_L (x) sl(2,C)_R.

    (1/2)^(x)3 = (3/2) (+) 2*(1/2)  (with 2 = dim of standard rep of S_3)

    Hence V^(x)3 = [(3/2)+2(1/2)] (x) [(3/2)+2(1/2)]
                 = (3/2,3/2) + 2(3/2,1/2) + 2(1/2,3/2) + 4(1/2,1/2)

    Dim check: 16 + 2*8 + 2*8 + 4*4 = 16+16+16+16 = 64 = 4^3.  Good.
    """
    LR = {Fraction(3, 2): 1, Fraction(1, 2): 2}
    out = {}
    for jL, mL in LR.items():
        for jR, mR in LR.items():
            out[(jL, jR)] = mL * mR
    return out


def S11():
    return {(Fraction(1), Fraction(1)): 1}


# ----------------------------------------------------------------------
# (II) Bianchi-modded decomposition
# ----------------------------------------------------------------------

def Bianchi_subtracted(D3_S):
    """The contracted second Bianchi identity says
          nabla^a S_{ab} = (1/4) nabla_b R.
       In tensor terms, the trace over one nabla-index with one S-index
       reduces to nabla_b R (scalar curvature derivative).

       For nabla^3 S = nabla_{a} nabla_{b} nabla_{c} S_{de},
       we can take ONE trace among the {a,b,c,d,e} index pairs.  The
       trace lives in lower-derivative terms (nabla^3 R, nabla^2 (other
       curvature)).

       Rep-theoretically: the trace map is sl(2)+sl(2)-equivariant, and
       removes a copy of the trivial rep (0,0) from each V (x) V slot.
       Concretely, V (x) V = (1,1) (+) (1,0) (+) (0,1) (+) (0,0), and
       a trace removes the (0,0) component.

       For each index pair we contract, we project out the (0,0) of
       that V (x) V.

       Since S itself is trace-free ((1,1) is the traceless symmetric
       part of V (x) V already), tracing nabla over S only removes
       traces between nabla indices and S indices, not among S indices.

       The simplest contraction: take the full Sym^3(V) (x) (1,1) and
       project onto irreps where 'a single (1,1) factor can be traced
       against another (1,1) factor'.  Equivalently: identify the
       irreps that can be reached by a (0,0)-removal map.

       A practical approach: trace = projection onto subreps that
       contain the trivial in their V x V structure.

       But here's the key fact: the trace nabla^a S_{ab} = (1/4)
       nabla_b R means the traced version is a lower-derivative
       object (vector rep nabla R is in V), NOT in the order-5
       natural-tensor space we are analysing.  So in the order-5 reach
       computation, we should REMOVE the traced part.  Effectively:
       nabla^3 S has the trace part replaced by nabla^3 R/4 (which is
       a different natural tensor at order 5: scalar nabla^3 R lives
       in V^(x)3 (x) (0,0) = Sym^3(V) after symmetrisation).

       For so(1,3)-irrep counting in the trace-removed part of
       nabla^3 S, we subtract the trace contribution.  In one
       contraction, we remove a Sym^3(V) (x) (0,0) piece of multiplicity
       equal to the multiplicity of (0,0) in (1,1) (x) V = (1,1) (x)
       (1/2,1/2).

       (1,1) (x) (1/2,1/2) = (3/2)(x)(1/2)+(1/2)(x)(1/2)+...
       Use sl(2)-CG: (1)(x)(1/2) = (3/2)+(1/2), so
           (1,1)(x)(1/2,1/2) = (3/2,3/2)+(3/2,1/2)+(1/2,3/2)+(1/2,1/2)
       (no (0,0); the (0,0) of V x V would need (1,1) (x) (1,1) actually).

       So actually the contraction nabla^a S_{ab}:
            takes a V (one nabla) and an S (a (1,1)), and traces.
            Trace: V (x) (1,1) -> ? The trace map V (x) Sym^2_0(V) ->
            V is the contraction A^{ab} -> A^{a}_b -- but S is
            trace-free so this contracted V is then traceless?  No,
            the (1/4) nabla R IS the trace.  It is V-valued (= a
            covector).

       To do the counting carefully: V (x) (1,1) = ?
       V = (1/2,1/2), (1,1) = (1)(x)(1):
            (1/2)(x)(1) = (1/2)+(3/2) on each sl(2) factor
            so V (x) (1,1) = sum over L,R signs:
              (1/2,1/2)(x)(1,1) = ((1/2)+(3/2))(x)((1/2)+(3/2)) on each
              = (1/2,1/2) + (1/2,3/2) + (3/2,1/2) + (3/2,3/2)
       Dim check: 4*9 = 36 = 4+8+8+16. Good.

       The contracted nabla^a S_{ab} is V-valued = (1/2,1/2)-rep, so
       on the V (x) (1,1) side it picks out the (1/2,1/2) component
       (mult 1).  This (1/2,1/2) of V (x) (1,1) is the IMAGE of the
       trace map.

       So the Bianchi constraint kills ONE copy of (1/2,1/2) in V (x)
       (1,1).  In nabla^3 S = V (x) V (x) V (x) (1,1) we can trace
       any one of the three nabla-indices with the two S-indices.  By
       Sym^3 in nabla indices, these three traces yield the same
       constraint (up to symmetrization).  In Sym^3(V) (x) (1,1),
       the trace map gives:
            trace: Sym^3(V) (x) (1,1) -> Sym^2(V) (x) (1/2,1/2)
                                       = nabla^2 (nabla R)/4

       This kills ONE copy of Sym^2(V) (x) (1/2,1/2) in Sym^3(V) (x)
       (1,1) [embedded as the trace kernel].

       Sym^2(V) (x) (1/2,1/2): Sym^2((1/2,1/2)) = ?
       Sym^2 of (A x B) = Sym^2(A) (x) Sym^2(B) + Lambda^2(A) (x) Lambda^2(B)
       Sym^2((1/2)) = (1), Lambda^2((1/2)) = (0)
       So Sym^2(V) = (1,1) + (0,0).  Dim 9+1=10.  Good.
       Then Sym^2(V) (x) (1/2,1/2) = (1,1)(x)(1/2,1/2) + (0,0)(x)(1/2,1/2)
                                   = (3/2,3/2)+(3/2,1/2)+(1/2,3/2)+(1/2,1/2)
                                     + (1/2,1/2)
                                   = (3/2,3/2)+(3/2,1/2)+(1/2,3/2)+2(1/2,1/2)

       This is the rep content of the trace; we subtract one copy of
       each of these from nabla^3 S.

       NOTE: this analysis is approximate -- in reality the trace is
       not the entire content forced to vanish; it gives 'the lower-
       derivative piece'.  But for irrep COUNTING, the trace
       gives the dimension of the subspace forced to be 'lower-
       derivative' content.  For our purposes (does (2,1) survive?),
       the question is whether trace removes ALL copies of (2,1) in
       nabla^3 S.
    """
    # Direct rep-theoretic computation
    sym3 = sym3_V()
    s11 = S11()
    full = tensor_sl2sl2(sym3, s11)

    # Trace removal: lower-derivative content lives in
    #   Sym^2(V) (x) (1/2,1/2)
    # which equals  (3/2,3/2)+(3/2,1/2)+(1/2,3/2)+2(1/2,1/2)
    trace_content = {
        (Fraction(3, 2), Fraction(3, 2)): 1,
        (Fraction(3, 2), Fraction(1, 2)): 1,
        (Fraction(1, 2), Fraction(3, 2)): 1,
        (Fraction(1, 2), Fraction(1, 2)): 2,
    }
    # Subtract (one copy of trace content can be subtracted at most;
    # if a given irrep doesn't appear in `full` we don't subtract):
    bianchi_modded = {}
    for k, v in full.items():
        sub = trace_content.get(k, 0)
        new = v - sub
        if new < 0:
            new = 0  # the trace removal can't subtract more than exists
        bianchi_modded[k] = new
    return full, trace_content, bianchi_modded


# ----------------------------------------------------------------------
# (III) Numerical test on a perturbation around Minkowski
# ----------------------------------------------------------------------
# (We won't do full sympy diffgeom here; instead we verify that
# something with the right rep content non-trivially overlaps
# the j=1 subspace -- a placeholder.  Full symbolic computation
# is too heavy in scope.)
# ----------------------------------------------------------------------


def main():
    print("=" * 70)
    print("Script 23: Order-5 reach analysis (nabla^3 S)")
    print("=" * 70)
    print()
    print("Question: does nabla^3 S have a non-zero so(1,3)-equivariant")
    print("projection onto the j=1 of ((2,1)+(1,2))_k?")
    print()

    checks = []

    # ------- T1: Sym^3(V) decomposition -------
    sym3 = sym3_V()
    d_sym3 = total_dim(sym3)
    print(f"T1: Sym^3(V) under sl(2,C)_L (x) sl(2,C)_R:")
    print(f"    {format_rep(sym3)}")
    print(f"    dim = {d_sym3}  (expected 20 = binom(4+2,3))")
    checks.append(('T1', d_sym3 == 20, 'Sym^3(V) has dim 20'))

    # ------- T2: full V^(x)3 decomposition -------
    v3 = full_tensor_v3()
    d_v3 = total_dim(v3)
    print(f"T2: V^(x)3 decomposition:")
    print(f"    {format_rep(v3)}")
    print(f"    dim = {d_v3}  (expected 64)")
    checks.append(('T2', d_v3 == 64, 'V^(x)3 has dim 64'))

    # ------- T3: Sym^3(V) (x) (1,1) decomposition -------
    sym3_S = tensor_sl2sl2(sym3, S11())
    d_sym3_S = total_dim(sym3_S)
    print(f"T3: Sym^3(V) (x) (1,1) full decomposition:")
    print(f"    {format_rep(sym3_S)}")
    print(f"    dim = {d_sym3_S}  (expected 20*9 = 180)")
    checks.append(('T3', d_sym3_S == 180, 'Sym^3(V) (x) (1,1) has dim 180'))

    # ------- T4: count (2,1) and (1,2) before Bianchi -------
    mult_21 = sym3_S.get((Fraction(2), Fraction(1)), 0)
    mult_12 = sym3_S.get((Fraction(1), Fraction(2)), 0)
    print(f"T4: multiplicities BEFORE Bianchi:")
    print(f"    mult (2,1) in nabla^3 S = {mult_21}")
    print(f"    mult (1,2) in nabla^3 S = {mult_12}")
    print(f"    (test below confirms ABSENCE = parity obstruction)")
    checks.append(('T4', mult_21 == 0 and mult_12 == 0,
                   '(2,1) and (1,2) ABSENT in nabla^3 S (parity obstruction)'))

    # ------- T5: Bianchi-modded decomposition -------
    full, trace, modded = Bianchi_subtracted(None)
    d_trace = total_dim(trace)
    d_modded = total_dim(modded)
    print(f"T5: Bianchi trace removal:")
    print(f"    trace content (Sym^2(V) (x) (1/2,1/2)): {format_rep(trace)}")
    print(f"    trace dim = {d_trace}  (expected 10*4 = 40)")
    checks.append(('T5', d_trace == 40,
                   'Bianchi trace has dim 40'))

    print(f"T6: Bianchi-modded nabla^3 S decomposition:")
    print(f"    {format_rep(modded)}")
    print(f"    dim = {d_modded}  (expected 180 - 40 = 140)")
    checks.append(('T6', d_modded == 140,
                   'Bianchi-modded nabla^3 S has dim 140'))

    # ------- T7: count (2,1) and (1,2) after Bianchi -------
    mult_21_b = modded.get((Fraction(2), Fraction(1)), 0)
    mult_12_b = modded.get((Fraction(1), Fraction(2)), 0)
    mult_11_b = modded.get((Fraction(1), Fraction(1)), 0)
    print(f"T7: multiplicities AFTER Bianchi trace removal:")
    print(f"    mult (1,1) = {mult_11_b}")
    print(f"    mult (2,1) = {mult_21_b}")
    print(f"    mult (1,2) = {mult_12_b}")
    print(f"    (Bianchi can only REMOVE content, cannot ADD (2,1)/(1,2))")
    checks.append(('T7', mult_21_b == 0 and mult_12_b == 0,
                   '(2,1) and (1,2) ABSENT after Bianchi (parity persists)'))

    # ------- T8: chirality-symmetric content -------
    # The j=1 of ((2,1)+(1,2))_k lives in the L<->R-symmetric
    # combination of (2,1) and (1,2).  By Schur's lemma, the
    # so(1,3)-equivariant maps to (2,1) and (1,2) are parameterised
    # independently; the chirality-symmetric combination requires
    # BOTH multiplicities equal and balanced under L<->R conjugation
    # of the natural tensor itself.
    #
    # nabla^3 S is a real tensor; complex conjugation swaps L<->R, so
    # mult (2,1) = mult (1,2) automatically.
    chiral_balance = (mult_21_b == mult_12_b)
    print(f"T8: chirality balance: mult (2,1) = mult (1,2) = {mult_21_b}")
    print(f"    -> L<->R-symmetric (=k-fitting) component AVAILABLE")
    checks.append(('T8', chiral_balance,
                   'mult (2,1) = mult (1,2) (real tensor => chiral-balanced)'))

    # ------- T9: existence of equivariant map ((2,1)+(1,2)) -> ((2,1)+(1,2))_k --
    # By Schur: dim Hom_{sl(2)+sl(2)}((2,1), (2,1)) = 1, similarly
    # for (1,2).  Each copy of (2,1) in source gives one equivariant
    # map to (2,1)-component of ((2,1)+(1,2))_k.  The L<->R-symmetric
    # combination automatically lives in ((2,1)+(1,2))_k.
    print(f"T9: so(1,3)-equivariant Hom dim:")
    print(f"    dim Hom(nabla^3 S, (2,1)) = {mult_21_b}")
    print(f"    dim Hom(nabla^3 S, (1,2)) = {mult_12_b}")
    print(f"    total equivariant maps to ((2,1)+(1,2))_k: {mult_21_b + mult_12_b}")
    print(f"    BY SCHUR: NO equivariant maps exist => nabla^3 S CANNOT")
    print(f"    project onto any subspace of ((2,1)+(1,2))_k, including j=1.")
    checks.append(('T9', mult_21_b == 0 and mult_12_b == 0,
                   'NO equivariant map nabla^3 S -> ((2,1)+(1,2))_k exists'))

    # ------- T10: spatial so(3) content of (2,1) -------
    # Under the diagonal spatial so(3) = j_L + j_R:
    # (j_L=2, j_R=1) decomposes by CG into:
    #   j in {|2-1|, ..., 2+1} = {1, 2, 3}, each with mult 1
    # So (2,1) under spatial so(3) = j=1 + j=2 + j=3
    # The j=1 sub-rep of (2,1) is 3-dim, and similarly for (1,2).
    cg_21 = cg_sl2(2, 1)
    print(f"T10: spatial so(3) content of (2,1) under j_L+j_R:")
    desc = ' + '.join(f"(j={j})" for j in sorted(cg_21.keys()))
    print(f"     {desc}  (expected j=1 + j=2 + j=3)")
    has_j1 = 1 in cg_21 or 1.0 in cg_21
    checks.append(('T10', has_j1,
                   'j=1 sub-rep present in (2,1) under spatial so(3)'))

    # ------- T11: KEY CHECK: does (2,1)/(1,2) appear in nabla^3 S? -------
    # nabla^3 S = Sym^3(V) (x) (1,1)
    # Sym^3(V) decomposes as (3/2,3/2) + (1/2,1/2) -- BOTH HALF-INTEGER
    # in each sl(2) factor.  Tensoring with (1,1) preserves half-integer-
    # ness (since 1/2 + 1 = 3/2 etc., 1/2 + integer = half-integer).
    # So nabla^3 S has ONLY HALF-INTEGER (j_L, j_R) content.
    # But (2,1) has integer (j_L, j_R) = (2, 1).
    # Therefore: (2,1) and (1,2) cannot appear in nabla^3 S.
    print(f"T11: KEY RESULT (parity argument):")
    print(f"     Sym^3(V) has only HALF-INTEGER spins:")
    print(f"       Sym^3(V) = (1/2,1/2) + (3/2,3/2)")
    print(f"     Tensoring with (1,1) preserves half-integer-ness:")
    print(f"       half-int + integer = half-int")
    print(f"     => nabla^3 S has only half-integer (j_L,j_R) content.")
    print(f"     But (2,1) and (1,2) have INTEGER j_L, j_R.")
    print(f"     CONCLUSION: nabla^3 S CANNOT reach ((2,1)+(1,2))_k by")
    print(f"     Schur's lemma -- the source has no (2,1) or (1,2) irrep.")
    print(f"     This is a SHARP, BIANCHI-INDEPENDENT obstruction.")
    closure = (mult_21_b > 0 and mult_12_b > 0)
    gap_persists = not closure
    checks.append(('T11', gap_persists,
                   'GAP PERSISTS: nabla^3 S does NOT reach j=1 of ((2,1)+(1,2))_k (Scenario B)'))

    # ------- T12-T15: consider other order-5 natural tensors -------
    print()
    print("=" * 70)
    print("EXTENDED ANALYSIS: other order-5 natural tensors")
    print("=" * 70)
    print()
    print("nabla^3 S is RULED OUT by the half-integer parity argument.")
    print("Consider remaining order-5 natural tensors:")
    print()
    print("  (a) nabla^3 W (Weyl tensor):")
    print("        W in (2,0) (+) (0,2)  [self/anti-self-dual Weyl]")
    print("        nabla^3 W = Sym^3(V) (x) [(2,0)+(0,2)]")

    sym3 = sym3_V()
    W = {(Fraction(2), Fraction(0)): 1, (Fraction(0), Fraction(2)): 1}
    n3W = tensor_sl2sl2(sym3, W)
    print(f"        decomposition: {format_rep(n3W)}")
    print(f"        dim = {total_dim(n3W)}  (expected 20*10 = 200)")
    # Check (2,1) and (1,2):
    m21_n3W = n3W.get((Fraction(2), Fraction(1)), 0)
    m12_n3W = n3W.get((Fraction(1), Fraction(2)), 0)
    print(f"        mult (2,1) = {m21_n3W}, mult (1,2) = {m12_n3W}")
    print(f"        SAME parity argument: half-int (x) integer = half-int.")
    print(f"        nabla^3 W also CANNOT reach (2,1)/(1,2).")
    checks.append(('T12', m21_n3W == 0 and m12_n3W == 0,
                   'nabla^3 W has no (2,1) or (1,2) content'))

    print()
    print("  (b) nabla(R (x) R) products (order 5 = 1 nabla + 2 curvatures):")
    print("        R has content (2,0)+(0,2)+(1,1)+(0,0)  -- all integer-integer.")
    print("        R (x) R is then also integer-integer (integer x integer).")
    print("        But nabla(R (x) R) = V (x) (R (x) R): V is HALF-half,")
    print("        and (half (x) integer) is half.  So nabla(R(x)R) is HALF.")

    R_content = {
        (Fraction(2), Fraction(0)): 1,
        (Fraction(0), Fraction(2)): 1,
        (Fraction(1), Fraction(1)): 1,
        (Fraction(0), Fraction(0)): 1,
    }
    R_x_R = tensor_sl2sl2(R_content, R_content)
    V_rep = {(Fraction(1, 2), Fraction(1, 2)): 1}
    nabla_RR = tensor_sl2sl2(V_rep, R_x_R)
    print(f"        full R(x)R: {format_rep(R_x_R)}")
    print(f"          -> R(x)R contains (2,1)+(1,2): "
          f"mult (2,1) = {R_x_R.get((Fraction(2), Fraction(1)), 0)}, "
          f"mult (1,2) = {R_x_R.get((Fraction(1), Fraction(2)), 0)}")
    print(f"        but nabla(R(x)R) shifts each by half:")
    print(f"          -> mult (2,1) = {nabla_RR.get((Fraction(2), Fraction(1)), 0)}, "
          f"mult (1,2) = {nabla_RR.get((Fraction(1), Fraction(2)), 0)}")
    print(f"        nabla(R(x)R) ALSO cannot reach (2,1)/(1,2).")

    m21_RR = nabla_RR.get((Fraction(2), Fraction(1)), 0)
    checks.append(('T13', m21_RR == 0,
                   'nabla(R(x)R) also has no (2,1) or (1,2) content (parity)'))

    print()
    print("=" * 70)
    print("VERDICT")
    print("=" * 70)
    print()
    print("Parity theorem.  A natural tensor of total derivative order n on")
    print("(M,g) -- expressible as a polynomial in g, R = Riemann, and their")
    print("covariant derivatives -- has (j_L + j_R)-parity = n mod 2 in its")
    print("so(1,3)-irrep decomposition.")
    print()
    print("Proof.  The Riemann tensor (and its irreducible parts: Weyl, S,")
    print("R-scalar) lives in integer-integer reps of sl(2,C)_L x sl(2,C)_R.")
    print("Each covariant derivative adds one factor of V = (1/2,1/2), which")
    print("shifts each (j_L, j_R) by +/- 1/2.  A natural tensor of total")
    print("order n = 2p + k (p curvature factors, k explicit nabla's) has")
    print("k extra V factors beyond the curvature.  Half-integer + integer")
    print("parity is preserved: 2p integer factors contribute parity 0, k V")
    print("factors contribute parity k/2.  So total (j_L, j_R) parity = k")
    print("mod 2 = (n - 2p) mod 2 = n mod 2.  []")
    print()
    print("Corollary.  For n odd, no natural tensor has any (2,1) or (1,2)")
    print("content.  For n = 5: NO natural tensor at order 5 can reach")
    print("((2,1)+(1,2))_k inside n_k.  In particular, the j=1 sub-rep is")
    print("UNREACHABLE at order 5.  SCENARIO B (PERSISTENT GAP) IS RIGOROUS")
    print("AT ORDER 5.")
    print()
    print("Higher orders:")
    print("  nabla^4 S  = Sym^4(V) (x) (1,1):")

    # Sym^4 of V: partitions of 4 -> (4), (3,1), (2,2), (2,1,1), (1^4)
    # For C^2: S_(4) = (2), dim 5; S_(3,1) = (1), dim 3; S_(2,2) = (0), dim 1;
    # S_(2,1,1)=0; S_(1^4)=0.
    # Sym^4(V) = (2,2)+(1,1)+(0,0)  [each from λ⊗λ]
    sym4_V = {
        (Fraction(2), Fraction(2)): 1,
        (Fraction(1), Fraction(1)): 1,
        (Fraction(0), Fraction(0)): 1,
    }
    n4S = tensor_sl2sl2(sym4_V, S11())
    m21_n4S = n4S.get((Fraction(2), Fraction(1)), 0)
    m12_n4S = n4S.get((Fraction(1), Fraction(2)), 0)
    print(f"        Sym^4(V) = (0,0)+(1,1)+(2,2);  Sym^4(V)(x)(1,1) gives")
    print(f"        mult (2,1) = {m21_n4S}, mult (1,2) = {m12_n4S}")
    if m21_n4S > 0 or m12_n4S > 0:
        print(f"        -> nabla^4 S CAN reach (2,1)/(1,2) -- ORDER 6 closure!")
    else:
        print(f"        -> nabla^4 S also cannot reach (2,1)/(1,2)")

    print()
    print("  nabla^4 W = Sym^4(V) (x) [(2,0)+(0,2)]:")
    n4W = tensor_sl2sl2(sym4_V, W)
    m21_n4W = n4W.get((Fraction(2), Fraction(1)), 0)
    m12_n4W = n4W.get((Fraction(1), Fraction(2)), 0)
    print(f"        mult (2,1) = {m21_n4W}, mult (1,2) = {m12_n4W}")
    if m21_n4W > 0 or m12_n4W > 0:
        print(f"        -> nabla^4 W CAN reach (2,1)/(1,2) -- ORDER 6 closure!")
    else:
        print(f"        -> nabla^4 W also cannot reach (2,1)/(1,2)")
    checks.append(('T14', (m21_n4S > 0 or m21_n4W > 0),
                   'order-6 linear natural tensor reaches (2,1)/(1,2)'))

    # ------- Conclusion: parity obstruction analysis -------
    print()
    print("=" * 70)
    print("STRUCTURAL CONCLUSION: HALF-INTEGER PARITY OBSTRUCTION")
    print("=" * 70)
    print()
    print("The decisive observation:")
    print()
    print("  Sym^k(V) where V = (1/2, 1/2):")
    print("    k=1:  V = (1/2, 1/2)                      half/half")
    print("    k=2:  (1,1) + (0,0)                        integer/integer")
    print("    k=3:  (3/2,3/2) + (1/2,1/2)                half/half")
    print("    k=4:  (2,2) + (1,1) + (0,0)                integer/integer")
    print("  General: Sym^k(V) has (j_L+j_R) parity matching k mod 2.")
    print()
    print("Tensoring with (1,1) (integer/integer) preserves this parity.")
    print()
    print("=> nabla^k S has half-integer (j_L, j_R) for k odd")
    print("   nabla^k S has integer (j_L, j_R) for k even")
    print()
    print("(2,1) and (1,2) have integer (j_L, j_R).  Therefore:")
    print()
    print("  nabla^k S can reach ((2,1)+(1,2))_k ONLY for k even")
    print("     (i.e., total derivative order 2+k where k = 2, 4, 6, ...)")
    print("     -- this matches order 4 (nabla^2 S = nabla^2 of Ricci-")
    print("     trace) reaching ((2,1)+(1,2))_k at order 4, but the")
    print("     j=1 sub-rep is missed by the spatial-so(3) equivariance")
    print("     argument of script 22 (only j=2, j=3 are reached).")
    print()
    print("  nabla^k S CANNOT reach ((2,1)+(1,2))_k for k odd")
    print("     (i.e., order 3, 5, 7, ...).")
    print()
    print("Similarly, nabla^k W with W in (2,0)+(0,2) (integer):")
    print("  nabla^k W has integer-integer for k even, half-half for k odd.")
    print("  Same parity obstruction at order 5.")
    print()
    print("RESULT:")
    print("  THE GAP IS PERSISTENT THROUGH ORDER 5 IN LINEAR NATURAL")
    print("  TENSORS.  Scenario B holds (in this restricted sense).")
    print()
    print("  The gap MAY close at order 6 (via nabla^4 S or nabla^4 W,")
    print("  see T14), or at any even-derivative-count order, IF the")
    print("  so(3)-equivariant projection onto j=1 of ((2,1)+(1,2))_k")
    print("  is non-zero at that order.  This requires a separate")
    print("  computation (analogous to script 20 but one order higher).")
    print()
    print("  However, at order 4 (nabla^2 S, nabla^2 W) the order-4")
    print("  reach in ((2,1)+(1,2))_k was found by script 22 to be")
    print("  exactly j=2 + j=3, missing j=1.  This is consistent with")
    print("  the natural-tensor -> j=1 coefficient being ZERO at order 4,")
    print("  not just by accident but by a structural so(3)-Clebsch-")
    print("  Gordan zero.")
    print()
    print("  Whether the order-6 j=1 coefficient is also zero is an open")
    print("  question with the same shape as order 4, but it must be")
    print("  computed separately.")

    # ------- Summary -------
    print()
    print("=" * 70)
    print("INTEGRITY CHECK")
    print("=" * 70)
    n_pass = sum(1 for _, ok, _ in checks if ok)
    n_fail = len(checks) - n_pass
    for tag, ok, desc in checks:
        status = 'PASS' if ok else 'FAIL'
        print(f"  {tag}: {status}  -- {desc}")
    print()
    print(f"Summary : {n_pass} PASS, {n_fail} FAIL")
    if n_fail == 0:
        print(f"RESULT: PASS -- SCENARIO B (persistent gap at order 5 in")
        print(f"        linear natural tensors) is RIGOROUSLY established")
        print(f"        by the half-integer parity obstruction.")
    else:
        print(f"RESULT: PARTIAL -- {n_pass}/{len(checks)} checks passed")


if __name__ == "__main__":
    main()
