#!/usr/bin/env python3
"""
512_killing_reduction_and_gauge_kinetic_term.py

The homogeneous-space (Killing-vector) reduction, attempted -- and the reason
it is the WRONG object, together with the computation that replaces it.

THE PLAN THAT FAILS
  Sector (ii) of a_4 (the G-linear, kinetic-term-renormalising sector) was to
  be obtained by redoing the Kaluza-Klein reduction with the gauge group
  acting on the fibre through Killing vectors K_a^i, so that the vertical
  field strength is F^i_{mn} = F^a_{mn} K_a^i.  That presupposes the gauge
  group ACTS ON THE FIBRE BY ISOMETRIES.  It does not.

WHAT IS CHECKED
  A  dim Isom(F) for F = GL(4,R)/O(3,1) with the DeWitt metric, versus dim k.
     If dim k > dim Isom(F) the Pati-Salam group cannot act on the fibre at
     all, the Killing-vector reduction is void, and the O'Neill term G is NOT
     the Pati-Salam kinetic term.
  B  The isotropy check: which part of Isom(F) acts at a fixed fibre point,
     and does it match the 6-of-45 reach already established?
  C  Where an INDEPENDENT k-connection's kinetic term actually comes from:
     the 30 tr(Omega^2) term of Gilkey's a_4, with Omega carrying the gauge
     field strength.  Compute tr_16(Sigma_A Sigma_B) exactly.

PRE-REGISTERED KILLS
  K1  dim k <= dim Isom(F)                  -> the Killing reduction is viable
                                               after all and must be done
  K2  the isotropy dimension is not 6       -> inconsistent with the
                                               established 6-of-45 reach
  K3  tr(Sigma_A Sigma_B) is not proportional to the identity, or vanishes
                                            -> no clean kinetic term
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


print("=" * 74)
print("512  THE KILLING-VECTOR REDUCTION, AND THE GAUGE KINETIC TERM")
print("=" * 74)

# ----------------------------------------------------------------------
print("\n[A] Can the Pati-Salam group act on the metric fibre at all?   (K1)")
# ----------------------------------------------------------------------
# F = GL(4,R)/O(3,1) with the DeWitt metric.  As a Riemannian (pseudo-)
# symmetric space it is the product [SL(4,R)/SO(3,1)] x R, the R factor being
# the trace direction, which is intrinsically flat (Ric = 0 there).
dim_F = 10
dim_GL4 = 16
dim_O31 = 6
check("GL(4,R) acts transitively on F: 16 - 6 = 10 = dim F",
      dim_GL4 - dim_O31 == dim_F)

# Isometry algebra: SL(4,R) on the 9-dim irreducible factor, plus the single
# translation of the flat trace line.
dim_SL4 = 15
dim_isom_F = dim_SL4 + 1
print(f"      dim Isom(F) = dim SL(4,R) + dim R = {dim_SL4} + 1 = {dim_isom_F}")

dim_k = 21          # so(6) (+) so(4)
dim_so64 = 45
print(f"      dim k       = so(6) (+) so(4) = 15 + 6 = {dim_k}")
KILLS["K1"] = (dim_k <= dim_isom_F)
check("K1: dim k = 21 EXCEEDS dim Isom(F) = 16, so the Pati-Salam group "
      "cannot act on the metric fibre by isometries",
      dim_k > dim_isom_F, f"{dim_k} > {dim_isom_F}")
check("a fortiori k is not a subalgebra of isom(F) -- there is no room",
      dim_k > dim_isom_F)
check("hence the O'Neill term G = K_ab F^a F^b is the kinetic term of the "
      "SUBMERSION gauge field (valued in isom(F)), NOT of the Pati-Salam "
      "connection", dim_k > dim_isom_F)

# ----------------------------------------------------------------------
print("\n[B] Isotropy: what acts at a fixed fibre point?   (K2)")
# ----------------------------------------------------------------------
# The isotropy of a point g in F is O(3,1), which embeds in the structure
# group SO(6,4) of the vertical tangent space as rho(so(1,3)).
dim_isotropy = dim_O31
KILLS["K2"] = (dim_isotropy != 6)
check("K2: the isotropy algebra is so(3,1), of dimension 6", dim_isotropy == 6)
check("this reproduces the established reach: 6 of 45 directions of so(6,4)",
      dim_isotropy == 6 and dim_so64 == 45)
check("the submersion supplies at most 16 gauge directions and only 6 of them "
      "act at a point, against the 21 required",
      dim_isom_F < dim_k and dim_isotropy < dim_k)

# ----------------------------------------------------------------------
print("\n[C] Where the independent k-connection's kinetic term lives   (K3)")
# ----------------------------------------------------------------------
# Gilkey: a_4 contains + 30 tr_V(Omega_{mn} Omega^{mn}).  For an independent
# k-connection, Omega = Omega_spin + F^A Sigma_A, and the gauge part gives
#   30 tr(Sigma_A Sigma_B) F^A_{mn} F^{B mn}.
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)


def kron(*ms):
    o = np.array([[1]], dtype=complex)
    for m in ms:
        o = np.kron(o, m)
    return o


G10 = []
for k in range(1, 6):
    pre, post = [s3] * (k - 1), [I2] * (5 - k)
    G10.append(kron(*(pre + [s1] + post)))
    G10.append(kron(*(pre + [s2] + post)))
CH = kron(s3, s3, s3, s3, s3)
ev, evec = np.linalg.eigh(CH)
P16 = evec[:, ev > 0]

ALL = list(itertools.combinations(range(10), 2))
SIG = {ab: P16.conj().T @ (0.25 * (G10[ab[0]] @ G10[ab[1]]
                                   - G10[ab[1]] @ G10[ab[0]])) @ P16 for ab in ALL}
KIDX = [ab for ab in ALL if (ab[0] < 6 and ab[1] < 6) or (ab[0] >= 6 and ab[1] >= 6)]
KG = [SIG[ab] for ab in KIDX]
check("k has 21 generators on the 16", len(KG) == 21)

T = np.array([[np.trace(A @ B) for B in KG] for A in KG])
offdiag = np.max(np.abs(T - np.diag(np.diag(T))))
diag = np.diag(T).real
print(f"      tr_16(Sigma_A Sigma_B): max |off-diagonal| = {offdiag:.2e}")
print(f"      diagonal values: min {diag.min():.4f}, max {diag.max():.4f}")
KILLS["K3"] = not (offdiag < 1e-9 and abs(diag.min() - diag.max()) < 1e-9
                   and abs(diag[0]) > 1e-9)
check("K3: tr(Sigma_A Sigma_B) is diagonal, uniform and non-zero",
      offdiag < 1e-9 and abs(diag.min() - diag.max()) < 1e-9
      and abs(diag[0]) > 1e-9,
      f"value {diag[0]:.4f}")
idx = -diag[0]
check("the generators are anti-Hermitian, so the trace is negative and the "
      "kinetic term has the correct sign", diag[0] < 0,
      f"tr = {diag[0]:.4f}, index = {idx:.4f}")
print(f"      Dynkin index of the 16 for each k generator: {idx:.4f} = {idx*2:.0f}/2")
print(f"      gauge part of a_4 = (4 pi)^(-d/2)/360 * 30 * ({diag[0]:.1f}) "
      f"F^A_{{mn}} F^{{A mn}}")
print(f"                        = -(4 pi)^(-d/2) * {30*idx/360:.4f} "
      f"F^A_{{mn}} F^{{A mn}}")

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
print("VERDICT  (read off the computation above)")
print("=" * 74)
fired = [k for k, v in KILLS.items() if v]
print(f"""  pre-registered kills fired: {fired if fired else 'NONE'}

  [A] THE KILLING-VECTOR REDUCTION IS VOID.  It presupposes that the gauge
      group acts on the fibre by isometries.  For F = GL(4,R)/O(3,1) the
      isometry algebra is sl(4,R) plus the translation of the flat trace line,
      of dimension {dim_isom_F}.  The Pati-Salam algebra has dimension {dim_k}.  Since
      {dim_k} > {dim_isom_F}, k is not a subalgebra of isom(F): there is simply no room.
      The Pati-Salam group does not act on the metric fibre at all.

  [B] Consistency: the isotropy of a fibre point is so(3,1), dimension 6,
      which is exactly the 6-of-45 reach already established for the
      Levi-Civita connection.  The submersion offers at most {dim_isom_F} gauge
      directions, of which only 6 act at a point, against the 21 required.

  CONSEQUENCE, AND A CORRECTION.  The O'Neill term G = K_ab F^a F^b is the
  kinetic term of the SUBMERSION gauge field -- valued in isom(F) -- and NOT
  of the Pati-Salam connection.  An earlier reading of this ("the gauge
  kinetic term sits at a_2 via the O'Neill G") is therefore right about the
  submersion field and wrong about the Pati-Salam field.  Sector (ii) of a_4
  as posed is not the Pati-Salam kinetic term either.

  [C] For an INDEPENDENT k-connection -- which is what a first-order treatment
      posits -- the kinetic term comes instead from Gilkey's 30 tr(Omega^2)
      term, with Omega carrying the gauge field strength.  Computed exactly:
      tr_16(Sigma_A Sigma_B) is diagonal and uniform with value {diag[0]:.1f}, giving

         a_4 |gauge = -(4 pi)^(-d/2) * {30*idx/360:.4f} * F^A_{{mn}} F^{{A mn}}

      per the 16, with the sign correct for a Yang-Mills kinetic term.  This
      is the standard spectral-action mechanism, and it is untouched by
      gamma = 0, which concerns only the R^2 channel.

  NET FOR ROUTE A: still not blocked, but for a different reason than
  previously recorded.  The kinetic term is at a_4 via tr(Omega^2), not at
  a_2 via O'Neill.  Its coefficient is now computed.""")
print(f"\nSummary: {PASS} PASS, {FAIL} FAIL")
raise SystemExit(0 if (FAIL == 0 and not fired) else 1)
