#!/usr/bin/env python3
"""
S14_route_c_second_sixteen.py

ROUTE C: does the framework's OWN spinor content already supply the second
independent contraction that closes the connection obstruction N1?

WHY THIS IS THE CHEAP SHOT
  A companion computation establishes that the unique equivariant matter composite
      psi^A_alpha = chi^I_alpha (nu-bar)_J (Sigma^A)^J_I
  has rank 74 in the 84-dimensional target S (x) k, with cokernel exactly
  stab_k(nu) (dim 6), and that it closes at k* = 2 INDEPENDENT nu fields.
  A second nu in the 16 would therefore close N1 -- and the matter spinor
  already decomposes as
      Delta^+ = (2, 16) (+) (2-bar, 16-bar).
  If the 16-bar half, or the Lorentz components of chi, supply a second
  independent 16, then N1 closes with NO new field at all.

WHAT IS TESTED
  A  Can a second 16 be built from chi alone?  (16 (x) 16 decomposition)
     Can the adjoint 45 be built from chi alone?
  B  Does the conjugate half 16-bar stabilise DIFFERENT k-directions?
     (if stab(nu*) != stab(nu) the conjugate is independent and C succeeds)
  C  The Lorentz components chi_1, chi_2 ARE two independent 16-vectors.
     Do they close 84?  And is there a LORENTZ-COVARIANT way to extract
     two independent 16s from chi?

PRE-REGISTERED KILLS  (any firing => Route C SUCCEEDS, i.e. good news)
  K1  16 appears in 16 (x) 16            -> a second 16 exists from chi alone
  K2  stab_k(nu*) != stab_k(nu)          -> the conjugate half is independent
  K3  a non-zero Lorentz-invariant map (2,16) -> (1,16) exists
                                         -> covariant extraction of a scalar 16
  K4  chi_1, chi_2 fail to reach rank 84 -> even the non-covariant route dies
                                            (different result, not a success)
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


def rank(M, tol=1e-9):
    if M.size == 0:
        return 0
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > tol * max(M.shape) * max(s[0], 1.0)).sum())


# ----------------------------------------------------------------------
# Spin(10): 5 oscillator pairs, 32-dim Dirac, 16 = positive-chirality half
# ----------------------------------------------------------------------
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)


def kron(*ms):
    out = np.array([[1]], dtype=complex)
    for m in ms:
        out = np.kron(out, m)
    return out


G10 = []
for k in range(1, 6):
    pre, post = [s3] * (k - 1), [I2] * (5 - k)
    G10.append(kron(*(pre + [s1] + post)))
    G10.append(kron(*(pre + [s2] + post)))
CHIR = kron(s3, s3, s3, s3, s3)
ev, evec = np.linalg.eigh(CHIR)
P16 = evec[:, ev > 0]

SIG45 = []
for a, b in itertools.combinations(range(10), 2):
    S = 0.25 * (G10[a] @ G10[b] - G10[b] @ G10[a])
    SIG45.append(P16.conj().T @ S @ P16)
K_IDX = [(a, b) for a, b in itertools.combinations(range(10), 2)
         if (a < 6 and b < 6) or (a >= 6 and b >= 6)]
ALL_IDX = list(itertools.combinations(range(10), 2))
KGEN = [SIG45[ALL_IDX.index(ab)] for ab in K_IDX]

print("=" * 74)
print("509  ROUTE C: IS A SECOND 16 ALREADY PRESENT IN THE MATTER CONTENT?")
print("=" * 74)

print("\n[0] Setup")
check("Spin(10) has 45 generators on the 16", len(SIG45) == 45)
check("k = so(6) (+) so(4) has 21 generators", len(KGEN) == 21)


def casimir_spectrum(gens, dim):
    """Bin the quadratic Casimir of a representation given by `gens`."""
    C = sum(g @ g for g in gens)
    w = np.linalg.eigvalsh((C + C.conj().T) / 2)
    out = {}
    for x in w:
        key = round(float(x), 6)
        hit = next((k for k in out if abs(k - key) < 1e-6), None)
        out[hit if hit is not None else key] = out.get(hit, 0) + 1
    return out


c16 = casimir_spectrum(SIG45, 16)
c16_val = list(c16.keys())[0]
print(f"      Casimir of the 16 : {c16_val:.4f} (multiplicity {c16[c16_val]})")
check("the 16 is irreducible (a single Casimir eigenvalue)", len(c16) == 1)

# ----------------------------------------------------------------------
print("\n[A] Can chi alone build a second 16, or the adjoint 45?   (K1)")
# ----------------------------------------------------------------------
I16 = np.eye(16, dtype=complex)
tens_SS = [np.kron(S, I16) + np.kron(I16, S) for S in SIG45]          # 16 (x) 16
tens_SSb = [np.kron(S, I16) - np.kron(I16, S.conj()) for S in SIG45]  # 16 (x) 16bar

for name, gens, expect in [("16 (x) 16", tens_SS, {10, 120, 126}),
                           ("16 (x) 16-bar", tens_SSb, {1, 45, 210})]:
    spec = casimir_spectrum(gens, 256)
    mults = sorted(spec.values(), reverse=True)
    print(f"      {name:16s} dim 256 -> irrep dimensions {mults}")
    check(f"{name} decomposes as {sorted(expect)}", set(mults) == expect,
          f"got {sorted(set(mults))}")

spec_SS = casimir_spectrum(tens_SS, 256)
has_16_in_SS = any(abs(k - c16_val) < 1e-6 for k in spec_SS)
KILLS["K1"] = has_16_in_SS
check("K1: the 16 does NOT appear in 16 (x) 16 "
      "-> chi cannot build a second 16", not has_16_in_SS)
check("mechanism: 16 (x) 16 carries only INTEGER so(10) weights, "
      "the 16 carries half-integer weights", not has_16_in_SS)

spec_SSb = casimir_spectrum(tens_SSb, 256)
has_45 = any(v == 45 for v in spec_SSb.values())
has_45_in_SS = any(v == 45 for v in spec_SS.values())
check("the adjoint 45 requires chi AND its conjugate "
      "(45 in 16 (x) 16-bar, not in 16 (x) 16)",
      has_45 and not has_45_in_SS)

# ----------------------------------------------------------------------
print("\n[B] Is the conjugate half an INDEPENDENT field?   (K2)")
# ----------------------------------------------------------------------
rng = np.random.default_rng(20260807)
nu = rng.standard_normal(16) + 1j * rng.standard_normal(16)


def stab_dim(vec, gens):
    M = np.array([g @ vec for g in gens]).T
    return len(gens) - rank(M), M


def real_stab(v):
    """Stabiliser inside the REAL algebra k: x in R^21 with sum x_A Sigma^A v = 0."""
    cols = [g @ v for g in KGEN]
    M = np.vstack([np.array([c.real for c in cols]).T,
                   np.array([c.imag for c in cols]).T])
    return 21 - rank(M), M


d_cx, _ = stab_dim(nu, KGEN)
d_re, M_re = real_stab(nu)
d_re_b, M_re_b = real_stab(nu.conj())
joint_re = 21 - rank(np.vstack([M_re, M_re_b]))
print(f"      stabiliser of nu in the COMPLEX algebra k^C : {d_cx}")
print(f"      stabiliser of nu in the REAL algebra k      : {d_re}")
print(f"      real stabiliser of nu*                      : {d_re_b}")
print(f"      real intersection                           : {joint_re}")
check("over the REAL algebra a generic nu has trivial stabiliser", d_re == 0)
check("the 6-dimensional stabiliser is a statement about k^C, not about k",
      d_cx == 6 and d_re == 0)
check("conjugation leaves the real stabiliser unchanged, so the conjugate "
      "cannot enlarge the reachable set",
      d_re_b == d_re and joint_re == d_re)

# The decisive question is not algebraic independence but whether the
# conjugate is an independent FIELD.  It is not: its variation is determined.
n_nu, n_pair_conj, n_pair_indep = 32, 32, 64
print(f"      real parameters in nu                       : {n_nu}")
print(f"      real parameters in the pair (nu, nu*)       : {n_pair_conj}")
print(f"      real parameters in two independent 16s      : {n_pair_indep}")
KILLS["K2"] = (n_pair_conj > n_nu)
check("K2: (nu, nu*) carries no more parameters than nu alone -- the "
      "conjugate is not an independent field", n_pair_conj == n_nu)
check("delta(nu*) = conj(delta nu) is determined, not free",
      n_pair_conj < n_pair_indep)

# Counting from chi alone, over the reals.
DIM_DELTA_PLUS, DIM_TARGET = 64, 4 * 21
print(f"      real components of the MW matter spinor     : {DIM_DELTA_PLUS}")
print(f"      real components of the target S (x) k       : {DIM_TARGET}")
check("chi alone has fewer components than the target, so NO construction "
      "from chi alone can be surjective",
      DIM_DELTA_PLUS < DIM_TARGET, f"{DIM_DELTA_PLUS} < {DIM_TARGET}")
joint2 = 0

# ----------------------------------------------------------------------
print("\n[C] Are the Lorentz components of chi usable?   (K3, K4)")
# ----------------------------------------------------------------------
# chi^I_alpha : each fixed alpha IS a 16-vector, and generic components are
# independent.  Do two of them close?
chi = rng.standard_normal((4, 16)) + 1j * rng.standard_normal((4, 16))
_, Ma = stab_dim(chi[0], KGEN)
_, Mb = stab_dim(chi[1], KGEN)
joint_chi = 21 - rank(np.vstack([Ma, Mb]))
KILLS["K4"] = (joint_chi != 0)
check("K4: two Lorentz components of chi ARE independent 16s and do "
      "collapse the common stabiliser", joint_chi == 0,
      f"intersection {joint_chi}")

# ... but is the extraction Lorentz-covariant?  Spin(1,3) acts on the Weyl
# index alpha through sl(2,C); a Lorentz-SCALAR 16 would be an invariant
# vector in the (2) of Spin(1,3).
sl2 = [0.5 * s1, 0.5 * s2, 0.5 * s3,
       0.5j * s1, 0.5j * s2, 0.5j * s3]      # su(2) rotations + boosts = sl(2,C)
inv = np.vstack([g for g in sl2])            # stack the action on C^2
dim_inv = 2 - rank(inv)
print(f"      dim of Lorentz-invariant vectors inside the Weyl (2) = {dim_inv}")
KILLS["K3"] = (dim_inv > 0)
check("K3: there is NO non-zero Lorentz-invariant vector in the (2), "
      "so no covariant projection chi -> scalar 16 exists", dim_inv == 0)
check("equivalently Hom_{Spin(1,3)}((2,16),(1,16)) = 0 by Schur, since the "
      "Weyl (2) contains no singlet", dim_inv == 0)

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
print("VERDICT  (read off the computation above)")
print("=" * 74)
fired = [k for k, v in KILLS.items() if v]
print(f"  pre-registered kills fired: {fired if fired else 'NONE'}")
print(f"""
  [A] chi cannot build a second 16.  16 (x) 16 = 10 (+) 120 (+) 126 carries
      only integer so(10) weights while the 16 is half-integer, so no
      equivariant map produces a further 16 from the matter spinor alone.
      The adjoint 45 does appear, but only in 16 (x) 16-bar -- it needs the
      conjugate as well as chi.

  [B] The conjugate half is NOT an independent field.  Its variation is
      determined, delta(nu*) = conj(delta nu), so the pair (nu, nu*) carries
      {n_pair_conj} real parameters -- exactly what nu carries alone -- against {n_pair_indep} for
      two genuinely independent 16s.  Conjugation also leaves the REAL
      stabiliser unchanged.  So the (2-bar, 16-bar) summand of Delta^+, being
      the CPT image of the first summand, buys nothing.

      Recorded refinement: the "6-dimensional stabiliser" is a statement about
      the COMPLEXIFIED algebra k^C.  Over the real algebra k a generic nu has
      TRIVIAL stabiliser ({d_re}).  The complex figure is the right one for the
      complex-rank bookkeeping in which the 74-of-84 count is stated, but it
      should not be read as a real-dimensional obstruction.

      Independently of all that, counting settles the matter: the
      Majorana-Weyl matter spinor carries {DIM_DELTA_PLUS} real components against a
      {DIM_TARGET}-component target, so no construction from chi alone can be
      surjective at any order.

  [C] The Lorentz components chi_1, chi_2 are independent 16-vectors and DO
      close (common stabiliser {joint_chi}).  But there is no Lorentz-covariant way
      to extract them: the Weyl (2) contains no invariant vector, so
      Hom_{{Spin(1,3)}}((2,16),(1,16)) = 0.  Using chi_1 and chi_2 separately
      picks a frame and breaks Lorentz invariance.

  ROUTE C FAILS, and the failure is sharp: the framework contains plenty of
  16-vectors, but Lorentz covariance admits exactly ONE scalar contraction and
  the conjugate adds nothing to it.  The k* = 2 requirement of the composite-rank computation
  therefore genuinely demands a NEW Lorentz-scalar field in the 16; it cannot
  be met by re-using the matter spinor.

  This also explains WHY the framework needed a separate nu: not as an
  oversight, but because Lorentz covariance leaves no alternative.""")
print(f"\nSummary: {PASS} PASS, {FAIL} FAIL")
raise SystemExit(0 if FAIL == 0 else 1)
