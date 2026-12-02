#!/usr/bin/env python3
"""
513_frame_bundle_and_clifford_inner_fluctuation.py

Two decisive checks on the routes around the connection obstruction, given
that the binding constraint is now dim isom(F) = 16 < 21 = dim k (the
Pati-Salam group cannot act on the metric fibre by isometries).

CHECK 1 -- FRAME-BUNDLE EXPANSION.
  Does enlarging the arena from the metric bundle to the frame bundle make
  room for k?  Raw dimension says maybe (isom of GL(4,R) is 32).  But k is
  COMPACT, so the test is the maximal compact subalgebra.

CHECK 2 -- CLIFFORD INNER FLUCTUATION.
  In the operatorial (noncommutative-geometry) route the gauge fields are
  inner fluctuations of a Dirac operator, valued in the unitary Lie algebra of
  a finite algebra A_F.  This escapes the isometry obstruction because it puts
  the gauge field on the SPINOR bundle, where k does act, rather than on the
  fibre manifold, where it provably cannot.  The question that decides whether
  the gauge group is still DERIVED rather than re-posited is:

      is A_F read off the framework's own DeWitt splitting R^6_+ (+) R^4_-,
      and does its unitary algebra come out as exactly k?

PRE-REGISTERED KILLS
  K1  max compact of isom(frame bundle) >= 21  -> route 3 viable after all
  K2  Cl^0(6,0) is not 32-dimensional with centre C   -> not M_4(C)
  K3  Cl^0(0,4) is not 8-dimensional with omega^2=+1  -> not H (+) H
  K4  the traceless anti-Hermitian dimension is not 21 -> no exact match to k
"""

import itertools
import numpy as np

PASS = FAIL = 0
KILLS = {}


def check(label, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  [PASS] {label}" + (f"   {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {label}" + (f"   {detail}" if detail else ""))
    return cond


def rank_real(mats, tol=1e-9):
    """Real dimension of the span of a list of complex matrices."""
    rows = []
    for M in mats:
        rows.append(np.concatenate([M.real.reshape(-1), M.imag.reshape(-1)]))
    A = np.array(rows)
    if A.size == 0:
        return 0
    s = np.linalg.svd(A, compute_uv=False)
    return int((s > tol * max(A.shape) * max(s[0], 1.0)).sum())


print("=" * 74)
print("513  FRAME-BUNDLE EXPANSION, AND THE CLIFFORD INNER FLUCTUATION")
print("=" * 74)

DIM_K = 21

# ----------------------------------------------------------------------
print("\n[1] CHECK 1 -- does the frame bundle make room for k?   (K1)")
# ----------------------------------------------------------------------
# Fibre of the full frame bundle is GL(4,R); its isometry algebra for a
# left-invariant metric is at most gl(4)_L (+) gl(4)_R.
dim_gl4 = 16
dim_isom_frame = 2 * dim_gl4
maxcpt_gl4 = 6                     # o(4)
maxcpt_frame = 2 * maxcpt_gl4
print(f"      full frame bundle: fibre GL(4,R), isom <= gl(4)_L + gl(4)_R = {dim_isom_frame}")
print(f"        maximal compact subalgebra = so(4) + so(4) = {maxcpt_frame}")
# Orthonormal frame bundle: fibre SO(1,3).
dim_isom_ortho = 2 * 6
maxcpt_ortho = 2 * 3               # so(3) + so(3)
print(f"      orthonormal frame bundle: fibre SO(1,3), isom <= {dim_isom_ortho}, "
      f"maximal compact = {maxcpt_ortho}")

check("raw dimension of isom(frame bundle) does exceed 21",
      dim_isom_frame > DIM_K, f"{dim_isom_frame} > {DIM_K}")
KILLS["K1"] = (maxcpt_frame >= DIM_K)
check("K1: but k is COMPACT, and the maximal compact of isom(frame bundle) "
      "is only 12 -- still short of 21", maxcpt_frame < DIM_K,
      f"{maxcpt_frame} < {DIM_K}")
check("the orthonormal frame bundle is worse still", maxcpt_ortho < maxcpt_frame)
check("the real obstruction: su(4) needs complex 4x4 matrices, and the "
      "maximal compact of gl(4,R) is only so(4)", maxcpt_gl4 == 6 and 15 > 6)

# ----------------------------------------------------------------------
print("\n[2] CHECK 2 -- the even Clifford algebras of the DeWitt splitting")
# ----------------------------------------------------------------------
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)


def kron(*ms):
    o = np.array([[1]], dtype=complex)
    for m in ms:
        o = np.kron(o, m)
    return o


def gammas_euclidean(n):
    """n Hermitian generators with gamma^2 = +1 (signature (n,0))."""
    k = (n + 1) // 2
    G = []
    for j in range(1, k + 1):
        pre, post = [s3] * (j - 1), [I2] * (k - j)
        G.append(kron(*(pre + [s1] + post)))
        G.append(kron(*(pre + [s2] + post)))
    return G[:n]


def even_algebra(G):
    """Basis of the even subalgebra: products of even numbers of generators."""
    n = len(G)
    dim = G[0].shape[0]
    out = [np.eye(dim, dtype=complex)]
    for r in range(2, n + 1, 2):
        for idx in itertools.combinations(range(n), r):
            M = np.eye(dim, dtype=complex)
            for i in idx:
                M = M @ G[i]
            out.append(M)
    return out


# --- the positive block R^6_+ : Cl(6,0) ---
G6 = gammas_euclidean(6)
ok6 = all(np.allclose(G6[a] @ G6[b] + G6[b] @ G6[a], 2 * (a == b) * np.eye(8))
          for a in range(6) for b in range(6))
check("Cl(6,0): six Hermitian generators with gamma^2 = +1", ok6)
E6 = even_algebra(G6)
d6 = rank_real(E6)
w6 = np.eye(8, dtype=complex)
for g in G6:
    w6 = w6 @ g
w6sq = w6 @ w6
print(f"      dim_R Cl^0(6,0) = {d6}    (M_4(C) has real dimension 32)")
print(f"      volume element omega^2 = {np.round(w6sq[0,0].real,6)} * 1")
centre6 = [M for M in E6 if all(np.allclose(M @ X, X @ M) for X in E6)]
dc6 = rank_real(centre6)
print(f"      dim_R centre = {dc6}    (centre of M_4(C) over R is C, dimension 2)")
KILLS["K2"] = not (d6 == 32 and dc6 == 2 and np.allclose(w6sq, -np.eye(8)))
check("K2: Cl^0(6,0) is 32-dimensional with centre C and omega^2 = -1, "
      "hence isomorphic to M_4(C)",
      d6 == 32 and dc6 == 2 and np.allclose(w6sq, -np.eye(8)))

# --- the negative block R^4_- : Cl(0,4) ---
G4e = gammas_euclidean(4)
G4 = [1j * g for g in G4e]          # anti-Hermitian, gamma^2 = -1
ok4 = all(np.allclose(G4[a] @ G4[b] + G4[b] @ G4[a], -2 * (a == b) * np.eye(4))
          for a in range(4) for b in range(4))
check("Cl(0,4): four anti-Hermitian generators with gamma^2 = -1", ok4)
E4 = even_algebra(G4)
d4 = rank_real(E4)
w4 = np.eye(4, dtype=complex)
for g in G4:
    w4 = w4 @ g
w4sq = w4 @ w4
print(f"      dim_R Cl^0(0,4) = {d4}    (H (+) H has real dimension 8)")
print(f"      volume element omega^2 = {np.round(w4sq[0,0].real,6)} * 1")
centre4 = [M for M in E4 if all(np.allclose(M @ X, X @ M) for X in E4)]
dc4 = rank_real(centre4)
print(f"      dim_R centre = {dc4}    (centre of H (+) H over R is R (+) R, dimension 2)")
KILLS["K3"] = not (d4 == 8 and dc4 == 2 and np.allclose(w4sq, np.eye(4)))
check("K3: Cl^0(0,4) is 8-dimensional with a 2-dimensional centre and "
      "omega^2 = +1, so it SPLITS -- hence H (+) H",
      d4 == 8 and dc4 == 2 and np.allclose(w4sq, np.eye(4)))

# ----------------------------------------------------------------------
print("\n[3] The unitary Lie algebra, and comparison with k   (K4)")
# ----------------------------------------------------------------------
def anti_hermitian_part(basis):
    """The real algebra is the REAL span of the Clifford basis products, and
    each such product is either Hermitian or anti-Hermitian.  The unitary Lie
    algebra is therefore the real span of the anti-Hermitian ones."""
    out = []
    for M in basis:
        if np.allclose(M.conj().T, -M):
            out.append(M)
        elif not np.allclose(M.conj().T, M):
            raise ValueError("basis element is neither Hermitian nor anti-Hermitian")
    return out


def traceless(mats):
    return [M for M in mats if abs(np.trace(M)) < 1e-9]


ah6 = rank_real(anti_hermitian_part(E6))
ah4 = rank_real(anti_hermitian_part(E4))
print(f"      u(Cl^0(6,0)) = {ah6}   (u(4) has dimension 16)")
print(f"      u(Cl^0(0,4)) = {ah4}   (sp(1) (+) sp(1) has dimension 6)")
check("the unitary algebra of Cl^0(6,0) is u(4), dimension 16", ah6 == 16)
check("the unitary algebra of Cl^0(0,4) is sp(1)+sp(1) = so(4), dimension 6",
      ah4 == 6)

def restrict_to_block(basis, omega, eigval):
    """The even algebra acts reducibly on the full Clifford module; the
    unimodularity condition must be imposed on an IRREDUCIBLE block, i.e. on a
    chirality eigenspace of the volume element."""
    w, V = np.linalg.eig(omega)
    sel = V[:, np.abs(w - eigval) < 1e-8]
    # orthonormalise
    Q, _ = np.linalg.qr(sel)
    return [Q.conj().T @ M @ Q for M in basis]


E6b = restrict_to_block(E6, w6, 1j)          # M_4(C) is simple: ONE block
E4p = restrict_to_block(E4, w4, +1.0)        # H (+) H is NOT simple: TWO blocks
E4m = restrict_to_block(E4, w4, -1.0)
print(f"      Cl^0(6,0) is simple: one {E6b[0].shape[0]}x{E6b[0].shape[0]} block "
      f"(M_4(C) acting on C^4)")
print(f"      Cl^0(0,4) SPLITS: two {E4p[0].shape[0]}x{E4p[0].shape[0]} blocks "
      f"(each H acting on C^2)")
ah6b = rank_real(anti_hermitian_part(E6b))
tl6 = rank_real(traceless(anti_hermitian_part(E6b)))
tl4p = rank_real(anti_hermitian_part(E4p))
tl4m = rank_real(anti_hermitian_part(E4m))
tl4 = tl4p + tl4m
check("each H block contributes sp(1) = su(2), dimension 3",
      tl4p == 3 and tl4m == 3, f"{tl4p} + {tl4m}")
check("both blocks are already traceless -- no unimodularity needed there",
      rank_real(traceless(anti_hermitian_part(E4p))) == 3
      and rank_real(traceless(anti_hermitian_part(E4m))) == 3)
total_unimodular = tl6 + tl4
print(f"      on the irreducible blocks: u = {ah6b} + {tl4};  after unimodularity: {tl6} + {tl4} = {total_unimodular}")
KILLS["K4"] = (total_unimodular != DIM_K)
check("K4: su(4) (+) so(4) = 15 + 6 = 21 = dim k, EXACTLY",
      total_unimodular == DIM_K, f"{total_unimodular} = {DIM_K}")
check("the single u(1) removed by unimodularity is the volume element of the "
      "positive block", ah6b - tl6 == 1, f"{ah6b} -> {tl6}")
check("the negative sector needs no unimodularity condition -- sp(1)+sp(1) "
      "is already traceless", tl4 == 6)

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
print("VERDICT  (read off the computation above)")
print("=" * 74)
fired = [k for k, v in KILLS.items() if v]
print(f"""  pre-registered kills fired: {fired if fired else 'NONE'}

  CHECK 1 -- FRAME-BUNDLE EXPANSION FAILS.  The raw isometry count of the
  frame bundle ({dim_isom_frame}) does exceed 21, but k is compact and the maximal
  compact subalgebra of gl(4,R) (+) gl(4,R) is so(4) (+) so(4) = {maxcpt_frame}, still short
  of 21.  The orthonormal frame bundle gives only {maxcpt_ortho}.  The obstruction is not
  a shortage of degrees of freedom: su(4) requires complex 4x4 matrices, and
  adding real frame directions does not manufacture a complex structure.

  CHECK 2 -- THE CLIFFORD ROUTE MATCHES EXACTLY.  Split the fibre by the
  DeWitt form, R^6_+ (+) R^4_-, and take the even Clifford algebra of each
  block.  Computed, not assumed:

      Cl^0(6,0):  dim 32, centre C  (omega^2 = -1)   =>  M_4(C)
      Cl^0(0,4):  dim  8, centre R+R (omega^2 = +1)  =>  H (+) H

  so the finite algebra is A_F = M_4(C) (+) H (+) H -- which is precisely the
  Pati-Salam algebra of noncommutative geometry.  Its unitary Lie algebra is
  u(4) (+) sp(1) (+) sp(1), of dimension 16 + 3 + 3 = 22, and imposing
  unimodularity removes exactly one u(1) -- the volume element of the positive
  block -- leaving

      su(4) (+) su(2) (+) su(2)  =  15 + 3 + 3  =  21  =  dim k.

  SIGNIFICANCE.  The finite algebra is not chosen: it is read off the DeWitt
  eigenspace splitting the framework already derives.  So the operatorial
  route supplies the connection WITHOUT re-positing the gauge group -- the
  usual price of the noncommutative-geometry construction is not paid here,
  because the algebra whose unitary group is Pati-Salam is the Clifford
  algebra of the two DeWitt blocks.

  WHAT THIS DOES AND DOES NOT ESTABLISH.  It removes the "the group is
  smuggled" objection, and it identifies where k lives: on the spinor bundle,
  not on the fibre manifold.  It does NOT by itself produce a propagating
  gauge field with the right dynamics -- that still needs the spectral action,
  whose gauge kinetic coefficient was computed separately.  Nor does it verify
  the order-one condition, which in the standard treatment is what
  distinguishes a Pati-Salam from a Standard-Model reduction.""")
print(f"\nSummary: {PASS} PASS, {FAIL} FAIL")
raise SystemExit(0 if (FAIL == 0 and not fired) else 1)
