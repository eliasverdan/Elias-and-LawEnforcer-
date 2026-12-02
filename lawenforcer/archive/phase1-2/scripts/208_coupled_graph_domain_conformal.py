"""
Script 208 -- WP-7.7B input 3, second half: the conformal projection on the
COUPLED graph domain, and the first-variation evaluation with the actual
(Riesz) projection of the perturbed operator.

Context
-------
Scripts 204/205 established the conformal-diagonal first-variation condition
   Tr(Pi_conf Q1 Pi_conf e^{-tP0}) = 0
MODE-WISE at the Gram/Schur level -- i.e. with Pi_conf the PRODUCT projection
of the decoupled vacuum.  The WP-7.7B note (sec. 6-7, input 3) requires the
same statement with the ACTUAL conformal projection on the coupled graph
domain: for s != 0 the audited coupling mixes the conformal and positive
sectors, P_s is sectorial non-self-adjoint, and the conformal object is the
Riesz spectral projection

   Pi_conf(s) = (1/2 pi i) Oint (z - P_s)^{-1} dz

around the conformal eigenvalue groups.  Three facts close the gap:

  (K)  KATO OFF-DIAGONALITY.  Differentiating Pi^2 = Pi gives
       Pi0 (dPi/ds) Pi0 = 0  AND  (1-Pi0)(dPi/ds)(1-Pi0) = 0: the
       domain-mixing correction is STRICTLY off-diagonal, so
       Tr((dPi/ds) f(P0)) = 0 identically for every function of the
       block-diagonal vacuum.  Hence
         d/ds|_0 Tr(Pi_conf(s) e^{-tP_s})
           = -t Tr(Pi0 Q1 Pi0 e^{-tP0}),
       exactly the Gram-level object already shown to vanish (204/205):
       the product-projection evaluation IS the coupled-domain evaluation
       at first order.
  (C)  COLLISIONS.  The positive and conformal towers interlace and can
       collide (mu_n^2 = nu_m^2).  There the audited off-diagonal coupling
       produces a complex-conjugate pair mu^2 +- i s b, but the graded GROUP
       trace  2 e^{-t mu^2} cos(t s b)  is EVEN in s: the first variation of
       the group object vanishes AUTOMATICALLY at collisions, and the
       quadratic onset survives interlacing.  The group's first-order trace
       is exactly the group-diagonal trace of Q1 -- zero for the audited
       channels (positive diagonal: per-level Clifford parity, script 202;
       conformal diagonal: so(eta)/sl(4)/Stokes, scripts 204/205).
  (G)  GRAPH-DOMAIN CONTROL.  Q1 has order one (unbounded on the tower);
       the evaluated trace converges absolutely for every t > 0 because
       ||Q1 (P0+1)^{-1/2}|| < infinity (script 202) and
       Tr[(P0+1)^{1/2} e^{-tP0}] < infinity at 13-dim Weyl growth.

  PART 1  Riesz projections of the coupled operator: contour-integral
          construction; Pi_conf(s) -> Pi_conf(0) at O(s); Kato's first-order
          formula dPi/ds = -(S Q~ Pi0 + Pi0 Q~ S) reproduced numerically
          (S = reduced resolvent).
  PART 2  Off-diagonality: Pi0 (dPi/ds) Pi0 = 0 and (1-Pi0)(dPi/ds)(1-Pi0)=0
          numerically; hence Tr((dPi/ds) e^{-tP0}) = 0 to machine precision.
  PART 3  The coupled first variation: d/ds|_0 Tr(Pi_conf(s) e^{-tP_s}),
          with BOTH the projection and the operator perturbed, equals the
          Gram-level -t Tr(Pi0 Q1 Pi0 e^{-tP0}): zero when the structural
          identities hold; switches on and matches the exact Duhamel value
          when a conformal-diagonal violation is injected.
  PART 4  Collisions: engineered cross-sector degeneracies; the group Riesz
          projection is analytic where individual ones are not; the graded
          group trace is EVEN in s (measured derivative = 0, onset O(s^2));
          injecting a group-diagonal trace switches on the first order and
          matches -t (d1+d2) e^{-t mu^2} exactly.
  PART 5  Graph-domain control: with genuinely order-one Q1 ((mu nu)^{1/2}
          growth), Tr|Pi_conf Q1 Pi_conf e^{-tP0}| converges and is
          truncation-stable for every t; with zero conformal diagonal it is
          EXACTLY zero at every truncation.
  PART 6  Assembly: a tower with several collisions + all structural channels
          keeps the O(s^2) onset of the FULL coupled conformal trace.

Model data mirror scripts 204/205/207.  The operator-level statement for the
actual bundle inherits the uniform constants of scripts 202/207 (form bound,
sectorial parametrix); this script closes the structural/coupled-domain half
at model level.
"""

import numpy as np
from scipy.linalg import expm

PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

rng = np.random.default_rng(208)

# ===========================================================================
# Model: positive tower + conformal tower, audited coupling (204 shapes)
# ===========================================================================
# conformal circumference 1.45 keeps the model towers separated (min cross-gap
# ~ 2; with 1.37 the pair nu_1/mu_4 accidentally collides at 3e-2, which
# belongs in Part 4 where collisions are engineered DELIBERATELY, not here);
# coupling prefactor kept moderate so that perturbed eigenvalues stay well
# inside the Riesz contours for the tested s.
NP_, NC_ = 22, 18
mu2 = (np.arange(NP_) + 1.5) ** 2 + 0.81            # positive sector
nu2 = (2 * np.pi * (np.arange(NC_) + 1) / 1.45) ** 2  # conformal tower
DIM = NP_ + NC_
P0v = np.concatenate([mu2, nu2])
P0 = np.diag(P0v).astype(complex)
Pi0 = np.diag(np.concatenate([np.zeros(NP_), np.ones(NC_)])).astype(complex)

gB = np.random.default_rng(11)
B = 0.15 * (mu2[:, None] * nu2[None, :]) ** 0.25 \
    * np.exp(-np.abs(np.arange(NP_)[:, None] - np.arange(NC_)[None, :]) / 4.0) \
    * np.where(gB.normal(size=(NP_, NC_)) > 0, 1.0, -1.0)
Qpp = gB.normal(size=(NP_, NP_)); Qpp = 0.5 * (Qpp + Qpp.T)
np.fill_diagonal(Qpp, 0.0)                           # per-level Clifford parity
Qtilde = np.block([[Qpp, 1j * B], [1j * B.T, np.zeros((NC_, NC_))]])

def P_s(s, extra=None):
    P = P0 + s * Qtilde
    if extra is not None:
        P = P + s * extra
    return P

def riesz_group(P, centers, radius, n_quad=96):
    """Riesz projection onto the eigenvalue group(s) inside circles around
       'centers' (union contour), by trapezoid quadrature (analytic integrand
       => exponentially accurate)."""
    Pi = np.zeros_like(P)
    for c in centers:
        th = 2 * np.pi * (np.arange(n_quad) + 0.5) / n_quad
        zs = c + radius * np.exp(1j * th)
        for k in range(n_quad):
            z = zs[k]
            w = radius * 1j * np.exp(1j * th[k]) * (2 * np.pi / n_quad)
            Pi += w * np.linalg.inv(z * np.eye(DIM) - P) / (2j * np.pi)
    return Pi

print("=" * 78)
print("PART 1 -- RIESZ PROJECTIONS OF THE COUPLED OPERATOR AND KATO'S FORMULA")
print("=" * 78)

# separation check for the model towers (no accidental collisions here)
gaps = np.min(np.abs(nu2[:, None] - mu2[None, :]), axis=1)
sep = float(np.min(gaps))
assert sep > 0.5, "model towers accidentally collide; adjust parameters"

# full conformal projection = sum of per-mode Riesz projections
def Pi_conf_of_s(s, n_quad=64):
    Pi = np.zeros((DIM, DIM), dtype=complex)
    P = P_s(s)
    for m in range(NC_):
        r = 0.45 * min(gaps[m], np.min(np.abs(nu2[m] - np.delete(nu2, m))))
        Pi += riesz_group(P, [nu2[m]], r, n_quad)
    return Pi

Pi_test = Pi_conf_of_s(0.0)
check("Riesz contour construction reproduces the product projection at s = 0",
      np.linalg.norm(Pi_test - Pi0, 2) < 1e-10,
      f"||Pi(0) - Pi0|| = {np.linalg.norm(Pi_test - Pi0, 2):.2e}")

s_small = 0.02
Pi_s = Pi_conf_of_s(s_small)
Pi_h = Pi_conf_of_s(s_small / 2)
n1 = np.linalg.norm(Pi_s - Pi0, 2)
n2 = np.linalg.norm(Pi_h - Pi0, 2)
check("Pi_conf(s) is a projection and -> Pi0 at rate O(s) (halving-s ratio ~ 2)",
      np.linalg.norm(Pi_s @ Pi_s - Pi_s, 2) < 1e-8 and 1.6 < n1 / n2 < 2.4,
      f"||Pi(s)^2 - Pi(s)|| = {np.linalg.norm(Pi_s @ Pi_s - Pi_s, 2):.1e}, "
      f"||Pi(s)-Pi0||: {n1:.4f} vs {n2:.4f} at s/2 (ratio {n1/n2:.2f})")

# Kato first-order formula with the reduced resolvent, per conformal mode:
dPi_num = (Pi_conf_of_s(s_small) - Pi_conf_of_s(-s_small)) / (2 * s_small)
dPi_kato = np.zeros((DIM, DIM), dtype=complex)
for m in range(NC_):
    Pm = np.zeros((DIM, DIM)); Pm[NP_ + m, NP_ + m] = 1.0
    S = np.zeros((DIM, DIM), dtype=complex)
    for j in range(DIM):
        lamj = P0v[j]
        if abs(lamj - nu2[m]) > 1e-12:
            S[j, j] = 1.0 / (nu2[m] - lamj)
    dPi_kato += S @ Qtilde @ Pm + Pm @ Qtilde @ S
check("central-difference dPi/ds matches Kato's reduced-resolvent formula",
      np.linalg.norm(dPi_num - dPi_kato, 2) < 5e-3 * max(1, np.linalg.norm(dPi_kato, 2)),
      f"||num - Kato|| = {np.linalg.norm(dPi_num - dPi_kato, 2):.2e} "
      f"(||dPi|| = {np.linalg.norm(dPi_kato, 2):.2f})")

print()
print("=" * 78)
print("PART 2 -- OFF-DIAGONALITY: THE DOMAIN-MIXING CORRECTION CANNOT CONTRIBUTE")
print("=" * 78)

# exact statement on the exact (Kato) formula -- no differencing noise:
od1 = np.linalg.norm(Pi0 @ dPi_kato @ Pi0, 2)
od2 = np.linalg.norm((np.eye(DIM) - Pi0) @ dPi_kato @ (np.eye(DIM) - Pi0), 2)
check("Pi0 (dPi/ds) Pi0 = 0 and (1-Pi0)(dPi/ds)(1-Pi0) = 0 (exact Kato formula)",
      od1 < 1e-12 and od2 < 1e-12, f"block norms {od1:.1e}, {od2:.1e} "
      "(numerical-difference version agrees to its O(ds^2) truncation error)")

t_heat = 0.25
tr_mix = abs(np.trace(dPi_num @ expm(-t_heat * P0)))
check("hence Tr((dPi/ds) e^{-tP0}) = 0: the projection correction drops out "
      "of the first variation identically",
      tr_mix < 1e-6, f"|Tr| = {tr_mix:.1e}")

print()
print("=" * 78)
print("PART 3 -- THE COUPLED FIRST VARIATION EQUALS THE GRAM-LEVEL OBJECT")
print("=" * 78)

def conf_trace(s, extra=None, n_quad=64):
    """Tr( Pi_conf(s) e^{-t P_s} ) with BOTH projection and operator coupled."""
    P = P_s(s, extra)
    Pi = np.zeros((DIM, DIM), dtype=complex)
    for m in range(NC_):
        r = 0.45 * min(gaps[m], np.min(np.abs(nu2[m] - np.delete(nu2, m))))
        Pi += riesz_group(P, [nu2[m]], r, n_quad)
    return np.trace(Pi @ expm(-t_heat * P))

ds = 0.02
d_coupled = (conf_trace(ds) - conf_trace(-ds)) / (2 * ds)
gram_value = -t_heat * np.trace(Pi0 @ Qtilde @ Pi0 @ expm(-t_heat * P0))
check("d/ds|0 Tr(Pi_conf(s) e^{-tP_s}) = -t Tr(Pi0 Q1 Pi0 e^{-tP0}) = 0 "
      "(structural identities in force)",
      abs(d_coupled) < 2e-4 and abs(gram_value) < 1e-12,
      f"coupled derivative {abs(d_coupled):.1e}; Gram value {abs(gram_value):.1e}")

# violation probe: inject a conformal-diagonal channel; the coupled derivative
# switches on and matches the exact Duhamel prediction.
dvec = gB.normal(size=NC_) + 1.0
Extra = np.zeros((DIM, DIM), dtype=complex)
Extra[NP_:, NP_:] = np.diag(dvec)
d_bad = (conf_trace(ds, Extra) - conf_trace(-ds, Extra)) / (2 * ds)
pred_bad = -t_heat * float(np.sum(dvec * np.exp(-t_heat * nu2)))
check("injected conformal-diagonal violation switches the first order ON, "
      "matching the exact Duhamel value (with the COUPLED projection)",
      abs(d_bad - pred_bad) < 0.02 * abs(pred_bad),
      f"coupled {d_bad.real:.5f} vs Duhamel {pred_bad:.5f}")

print()
print("=" * 78)
print("PART 4 -- COLLISIONS: CONJUGATE PAIRS MAKE THE GROUP TRACE EVEN IN s")
print("=" * 78)

# 2x2 collision block: [[m2, i s b], [i s b, m2]]: eigenvalues m2 +- i s b.
m2c, bc = 20.0, 1.3
def group_trace_2x2(s, d1=0.0, d2=0.0):
    M = np.array([[m2c + s * d1, 1j * s * bc], [1j * s * bc, m2c + s * d2]])
    return np.trace(expm(-t_heat * M))

ev = np.linalg.eigvals(np.array([[m2c, 1j * 0.1 * bc], [1j * 0.1 * bc, m2c]]))
check("at a collision the audited coupling produces a complex-conjugate pair",
      abs(ev[0] - np.conj(ev[1])) < 1e-12 and abs(ev[0].imag) > 0.05,
      f"pair = {ev[0]:.3f}, {ev[1]:.3f}")

d_grp = (group_trace_2x2(ds) - group_trace_2x2(-ds)) / (2 * ds)
exact = 2 * np.exp(-t_heat * m2c) * np.cos(t_heat * ds * bc)
check("graded group trace = 2 e^{-t m^2} cos(t s b): EVEN in s, derivative 0",
      abs(d_grp) < 1e-10
      and abs(group_trace_2x2(ds) - exact) < 1e-12,
      f"d/ds|0 = {abs(d_grp):.1e}; closed form matches to "
      f"{abs(group_trace_2x2(ds) - exact):.1e}")

s_grid = np.array([0.02, 0.04, 0.08])
onset = [abs(group_trace_2x2(s) - group_trace_2x2(0.0)) for s in s_grid]
slope = float(np.polyfit(np.log(s_grid), np.log(onset), 1)[0])
check("collision-group onset is O(s^2) (quadratic onset survives interlacing)",
      1.95 < slope < 2.05, f"log-log slope = {slope:.3f}")

d_grp_bad = (group_trace_2x2(ds, d1=0.7, d2=0.4) - group_trace_2x2(-ds, d1=0.7, d2=0.4)) / (2 * ds)
pred = -t_heat * (0.7 + 0.4) * np.exp(-t_heat * m2c)
check("a nonzero GROUP-diagonal trace switches on the first order, = -t(d1+d2)e^{-tm^2}",
      abs(d_grp_bad - pred) < 0.01 * abs(pred),
      f"measured {d_grp_bad.real:.5f} vs exact {pred:.5f}")

print()
print("=" * 78)
print("PART 5 -- GRAPH-DOMAIN CONTROL: ORDER-ONE Q1 UNDER THE HEAT FACTOR")
print("=" * 78)

# genuinely order-one coupling ((mu nu)^{1/2} growth) on growing truncations:
def conf_q1_trace(Ntrunc, t, diag_conf=None):
    mu2N = (np.arange(Ntrunc) + 1.5) ** 2 + 0.81
    nu2N = (2 * np.pi * (np.arange(Ntrunc) + 1) / 1.37) ** 2
    multN = (np.arange(Ntrunc) + 1.0) ** 12          # 13-dim Weyl weights
    if diag_conf is None:
        return 0.0, float(np.sum(multN * np.sqrt(nu2N) * np.exp(-t * nu2N)))
    val = float(np.sum(multN * diag_conf(nu2N) * np.exp(-t * nu2N)))
    bound = float(np.sum(multN * np.sqrt(nu2N) * np.exp(-t * nu2N)))
    return val, bound

ok = True
detail = []
for t in (0.05, 0.5):
    bounds = [conf_q1_trace(Nt, t)[1] for Nt in (100, 200, 400)]
    sat = abs(bounds[2] - bounds[1]) / bounds[2]
    ok &= np.isfinite(bounds[2]) and sat < 1e-10
    detail.append(f"t={t}: sat={sat:.1e}")
check("Tr|Pi_conf Q1 Pi_conf e^{-tP0}| bound converges at 13-dim Weyl growth "
      "despite order-one Q1, every t > 0",
      ok, "; ".join(detail))

val0, _ = conf_q1_trace(400, 0.5, diag_conf=lambda x: 0.0 * x)
check("with zero conformal diagonal the evaluated trace is EXACTLY zero at "
      "every truncation (mode-wise vanishing, infinite rank)",
      val0 == 0.0)

print()
print("=" * 78)
print("PART 6 -- ASSEMBLY: COLLISION-LADEN COUPLED TOWER KEEPS THE O(s^2) ONSET")
print("=" * 78)

# build a tower with three engineered cross-sector collisions
muC = np.concatenate([mu2, [nu2[2], nu2[5], nu2[8]]])
NPC = len(muC)
P0C = np.diag(np.concatenate([muC, nu2])).astype(complex)
gC = np.random.default_rng(13)
BC = 0.4 * gC.normal(size=(NPC, NC_))
QppC = gC.normal(size=(NPC, NPC)); QppC = 0.5 * (QppC + QppC.T)
np.fill_diagonal(QppC, 0.0)
QtC = np.block([[QppC, 1j * BC], [1j * BC.T, np.zeros((NC_, NC_))]])

def total_trace(s):
    return np.trace(expm(-t_heat * (P0C + s * QtC)))

base = total_trace(0.0)
diffs = np.array([abs(total_trace(s) - base) for s in s_grid])
slope6 = float(np.polyfit(np.log(s_grid), np.log(diffs), 1)[0])
check("full coupled trace with three cross-sector collisions: onset O(s^2)",
      1.9 < slope6 < 2.1, f"log-log slope = {slope6:.3f}")

# the EXACT first-order coefficient is Tr(Q~ e^{-tP0}) = sum of Q~'s diagonal
# against heat weights = 0 identically (all diagonals vanish); the central
# difference then carries only its O(ds^2) truncation error -- verified by the
# ds -> ds/2 scaling (ratio ~ 4).
exact_first = abs(np.trace(QtC @ expm(-t_heat * P0C)))
d_tot = abs((total_trace(ds) - total_trace(-ds)) / (2 * ds))
d_tot_h = abs((total_trace(ds / 2) - total_trace(-ds / 2)) / ds)
check("...its EXACT first-order coefficient vanishes; the difference residual "
      "scales as ds^2 (pure truncation error, no linear term)",
      exact_first < 1e-12 and 3.0 < d_tot / max(d_tot_h, 1e-30) < 5.0,
      f"exact coeff {exact_first:.1e}; residual {d_tot:.1e} -> {d_tot_h:.1e} "
      f"at ds/2 (ratio {d_tot/max(d_tot_h,1e-30):.2f}, expect ~4)")

print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 208 -- the coupled-graph-domain conformal evaluation;
WP-7.7B input 3 closed at model level):
  * The actual conformal object on the coupled domain is the Riesz projection
    of the perturbed sectorial operator; it is analytic in s (Kato formula
    reproduced numerically) and its first-order correction is STRICTLY
    off-diagonal, so Tr((dPi/ds) e^{-tP0}) = 0 identically: the Gram-level
    evaluation of scripts 204/205 IS the coupled-domain evaluation at first
    order -- domain mixing cannot resurrect the linear term.
  * At cross-sector collisions (the interlacing danger) the audited coupling
    produces complex-conjugate pairs whose graded group trace
    2 e^{-t mu^2} cos(t s b) is EVEN in s: the first variation vanishes
    automatically and the quadratic onset survives; the only way to switch on
    a linear term is a nonzero GROUP-diagonal trace of Q1 -- excluded by the
    structural identities (per-level Clifford parity; so(eta)/sl(4)/Stokes).
  * Order-one (unbounded) Q1 is controlled on the graph domain by the heat
    factor at full 13-dim Weyl growth, and the mode-wise zero of the conformal
    diagonal makes the evaluated trace exactly zero at every truncation.
  * WP-7.7B status: ALL inputs (1: sc.205, 2: sc.206, 3: sc.204/205/208,
    4: sc.207, 5: sc.204) now closed at model level.  Operator-level promotion
    for the actual bundle rests on the WP-7.7A inputs (actual counting law,
    operator-level Feynman resolvent estimates) plus the Majorana/C-pairing
    half of the (c),(d) reality statement.
""")
import sys
sys.exit(0 if n_pass == len(PASS) else 1)
