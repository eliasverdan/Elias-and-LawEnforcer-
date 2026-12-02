"""
Script 204 -- The full-conformal-tower GHP/sectorial construction and its
W-stability: the corrected replacement for the global Pi_1 identification.

Context
-------
Script 203 (CONFORMAL_NEGATIVE_INDEX_PROBLEM_v94.md) established that the
compactified conformal sector is globally L2(M,E_-): the negative BUNDLE rank
is one, but the negative HILBERT index is infinite -- countably many conformal
Fourier modes.  The rank-one formula Tr_J f = Tr f - 2 Tr(P_- f) of
def:krein-structure cannot flip that tower; what script 88 actually verifies
is the Gibbons--Hawking--Perry rotation of EVERY conformal mode.  The
"immediate next theorem" isolated there is:

    On the compactified ultrastatic vacuum, define the conformal sector by
    rotating every eigenmode of the scalar conformal operator to the common
    positive sector.  Prove that the bounded/order-one perturbation found in
    script 202 preserves a common Agmon angle and that the resulting sectorial
    heat-resolvent difference is trace class for every positive proper time.

This script verifies the analytic content of that theorem on truncations of
the genuine structure, with tower-growth stability checks, plus ONE exact
symbolic result that resolves WP-7.7B remaining-input 3 in the corrected
infinite-mode setting.

Construction.  Post-base-Wick (13,1) stage: quadratic form
diag(+A_+, -A_-) + 2 s (coupling), A_+/- > 0 elliptic with discrete towers.
GHP substitution sigma -> i sigma on the WHOLE conformal field gives the
operator

    P_s = [[A_+, i s B], [i s B^T, A_-]]   (complex symmetric, non-Hermitian),

with P_0 = diag(A_+, A_-) > 0 -- exactly script 88's rotated vacuum -- and a
coupling B of relative order <= 1 (the {D_0,W} structure, script 202), modelled
with (mu nu)^{1/4} growth and band decay.  Diagonal off-vacuum channels enter
as Hermitian blocks Q_++ (bulk) and Q_-- (conformal-conformal).

  PART 1  Rotated vacuum trace exists with the FULL infinite conformal tower:
          Tr e^{-tP_0} converges for every t > 0 with 13-dim Weyl weights and
          saturates under truncation growth (no rank-one bookkeeping used).
  PART 2  UNIFORM SECTOR (common Agmon angle): the numerical range / spectrum
          of P_s lies in {Re > 0} with |Im lambda| <= delta Re lambda + C_delta
          (relative form bound); the maximal argument over the spectrum is
          bounded away from pi/2 UNIFORMLY as the truncation grows, and shrinks
          linearly in s.
  PART 3  Heat difference trace class for every proper time: the Schatten-1
          norm ||e^{-tP_s} - e^{-tP_0}||_S1 is finite, saturates under
          truncation growth (t = 0.05, 0.5, 5), and obeys a Duhamel envelope.
  PART 4  EXACT (sympy): the conformal-diagonal first-variation channel
          vanishes structurally.  For every gauge/so(eta) generator X the
          conformal direction is invariant (delta_X eta = X^T eta + eta X = 0),
          and for every TRACELESS coset generator S the DeWitt pairing
          G_lambda(eta, 2S) = 2(1+4 lambda) tr(S) = 0.  Since every conformal
          Fourier mode carries the SAME fibre direction eta, the corrected
          infinite-rank condition

              Tr(Pi_conf Q_1 Pi_conf e^{-tP_0}) = 0

          holds MODE-WISE -- it survives the infinite rank of Pi_conf.  The
          det-fixed coset (epsilon in SL(4)) is traceless precisely because the
          R^+ trace factor is the separately-confined Morse direction
          (rem:noncompact-definability's R^+ x SL(4)/SO(3,1) split).
  PART 5  First-variation assembly: with (i) block-off-diagonal coupling
          (trace-free against block-diagonal e^{-tP_0} IDENTICALLY), (ii)
          bulk-traceless Q_++ (Clifford parity, script 202), (iii) conformal-
          diagonal channel = 0 (Part 4), the trace difference starts at
          O(s^2) -- measured slope ~ 2.  Injecting an ARTIFICIAL conformal-
          diagonal term (violating Part 4) degrades the onset to O(s):
          the structural identity is exactly what protects the quadratic onset.
  PART 6  Resolvent difference on the sectorial contour: for z on the negative
          real axis, ||(P_s-z)^{-1} - (P_0-z)^{-1}|| is O(s) and decays at
          least like 1/|z| -- with the e^{-tz} damping this is the input the
          contour-integral representation of the heat difference needs.

Honest scope: finite truncations of the genuine towers with growth-stability
checks; the operator-level theorem for the actual v94 bundle needs the
remaining WP-7.7B inputs (D_H normalisation, channel phases, uniform Agmon
atlas) recorded in SEVEN_SEVEN_WP77B_Q1_Q0_DERIVATION.md sec. 7.  Channel (e)
is NOT covered by Part 4 until its v94 coefficient is displayed.
"""

import numpy as np
import sympy as sp
from scipy.linalg import expm

PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

rng = np.random.default_rng(204)

# ===========================================================================
# Model builder: positive tower + conformal tower + couplings
# ===========================================================================
L_CONF = 1.37
C_SHIFT2 = 0.81

def towers(N):
    mu2 = (np.arange(N) + 1.5) ** 2 + C_SHIFT2          # positive sector
    nu2 = (2 * np.pi * (np.arange(N) + 1) / L_CONF) ** 2  # conformal tower
    return mu2, nu2

NMAX = 400
_g7 = np.random.default_rng(7)
_SIGNS_MAX = np.where(_g7.normal(size=(NMAX, NMAX)) > 0, 1.0, -1.0)

def coupling(N, b=0.4, band=8.0):
    """relative-order-<=1 coupling: (mu nu)^{1/4} growth, band decay.
       NESTED across truncations (one fixed NMAX x NMAX sign array, sliced),
       so growing N genuinely extends the SAME operator."""
    mu2, nu2 = towers(N)
    idx = np.arange(N)
    r = np.exp(-np.abs(idx[:, None] - idx[None, :]) / band)
    B = b * (mu2[:, None] * nu2[None, :]) ** 0.25 * r * _SIGNS_MAX[:N, :N]
    return B

def P_s(N, s, B=None, q_pp=None, q_mm=None):
    """GHP-rotated off-vacuum operator on the truncation:
       [[diag(mu2)+s*q_pp, i s B],[i s B^T, diag(nu2)+s*q_mm]]"""
    mu2, nu2 = towers(N)
    if B is None:
        B = coupling(N)
    top = np.diag(mu2).astype(complex)
    bot = np.diag(nu2).astype(complex)
    if q_pp is not None:
        top += s * q_pp
    if q_mm is not None:
        bot += s * q_mm
    P = np.block([[top, 1j * s * B], [1j * s * B.T, bot]])
    return P

def trace_norm(A):
    return float(np.sum(np.linalg.svd(A, compute_uv=False)))

print("=" * 78)
print("PART 1 -- ROTATED VACUUM TRACE WITH THE FULL CONFORMAL TOWER")
print("=" * 78)

# 13-dim Weyl weights on the positive sector (mult ~ n^12), conformal tower
# mult 1 per mode (the E_- line bundle over each scalar mode).
def vacuum_trace(N, t):
    mu2, nu2 = towers(N)
    mult = (np.arange(N) + 1.0) ** 12
    return float(np.sum(mult * np.exp(-t * mu2)) + np.sum(np.exp(-t * nu2)))

ok = True
detail = []
for t in (0.05, 0.5, 5.0):
    vals = [vacuum_trace(N, t) for N in (100, 200, 400)]
    sat = abs(vals[2] - vals[1]) / vals[2]
    ok &= np.isfinite(vals[2]) and sat < 1e-12
    detail.append(f"t={t}: sat={sat:.1e}")
check("Tr e^{-tP0} finite for every t>0, saturates under truncation growth",
      ok, "; ".join(detail))
print("   (the WHOLE conformal tower is rotated -- no rank-one J bookkeeping; this is")
print("    what script 88 in fact computes, per script 203 / the conformal-index note)")

print()
print("=" * 78)
print("PART 2 -- UNIFORM SECTOR / COMMON AGMON ANGLE UNDER THE COUPLING")
print("=" * 78)

# Spectrum of P_s: Re > 0 and |arg| bounded away from pi/2, uniformly in N.
s_test = 0.3
max_args, min_res = [], []
for N in (40, 80, 160):
    ev = np.linalg.eigvals(P_s(N, s_test))
    max_args.append(float(np.max(np.abs(np.angle(ev)))))
    min_res.append(float(np.min(ev.real)))
check("spectrum stays in the right half-plane at every truncation",
      all(m > 0 for m in min_res), f"min Re lambda = {[f'{m:.3f}' for m in min_res]}")
check("maximal spectral argument is uniformly bounded away from pi/2 (common Agmon angle)",
      all(a < 0.9 * np.pi / 2 for a in max_args)
      and abs(max_args[2] - max_args[1]) < 0.05,
      f"max|arg| at N=40,80,160: {[f'{a:.4f}' for a in max_args]} rad (pi/2 = 1.5708)")

# The sector closes linearly as s -> 0.
angles_s = []
for s in (0.3, 0.15, 0.075):
    ev = np.linalg.eigvals(P_s(120, s))
    angles_s.append(float(np.max(np.abs(np.angle(ev)))))
slope = np.polyfit(np.log([0.3, 0.15, 0.075]), np.log(angles_s), 1)[0]
check("sector half-angle shrinks ~ linearly in s (relative form bound)",
      0.9 < slope < 1.1, f"log-log slope = {slope:.3f}")

# Relative form bound: |Im <u,P_s u>| <= delta <u,P_0 u> + C_delta ||u||^2,
# sampled over random unit vectors, with the (mu nu)^{1/4} coupling.
N = 120
P = P_s(N, s_test)
mu2, nu2 = towers(N)
P0diag = np.concatenate([mu2, nu2])
delta_form = 0.25
Cdelta = (s_test * 0.4) ** 2 / delta_form * 400   # generous explicit constant
ok = True; worst = 0.0
for _ in range(200):
    u = rng.normal(size=2 * N) + 1j * rng.normal(size=2 * N)
    u /= np.linalg.norm(u)
    im = abs(np.vdot(u, P @ u).imag)
    bound = delta_form * float(np.sum(P0diag * np.abs(u) ** 2)) + Cdelta
    ok &= im <= bound
    worst = max(worst, im / bound)
check("|Im <u,P_s u>| <= delta <u,P0 u> + C_delta (sampled, 200 vectors)",
      ok, f"worst sampled ratio = {worst:.4f}")

print()
print("=" * 78)
print("PART 3 -- HEAT DIFFERENCE IS TRACE CLASS FOR EVERY PROPER TIME")
print("=" * 78)

for t in (0.05, 0.5, 5.0):
    s1 = []
    for N in (40, 80, 160):
        D = expm(-t * P_s(N, s_test)) - expm(-t * np.diag(
            np.concatenate([towers(N)[0], towers(N)[1]]).astype(complex)))
        s1.append(trace_norm(D))
    sat = abs(s1[2] - s1[1]) / max(s1[2], 1e-300)
    check(f"||e^(-tP_s) - e^(-tP_0)||_S1 finite and truncation-stable at t = {t}",
          np.isfinite(s1[2]) and sat < 5e-3,
          f"S1 = {s1[2]:.6e}, saturation {sat:.1e}")

# Duhamel envelope: ||e^{-tP_s}-e^{-tP_0}||_S1 <= s t ||coupling relative|| *
# Tr[(P0+1)^{1/2} e^{-t P0 /2}] * sup ||e^{-r P_s}||-type constant.  We verify
# the measured S1 sits below the explicit envelope computed from the model.
t = 0.5; N = 160
mu2, nu2 = towers(N)
B = coupling(N)
rel = np.linalg.norm(B / np.sqrt(np.outer(np.sqrt(mu2), np.sqrt(nu2))), 2)
P0v = np.concatenate([mu2, nu2])
envelope = s_test * t * 2 * rel * float(np.sum(np.sqrt(P0v + 1) * np.exp(-t * P0v / 2))) * 2
D = expm(-t * P_s(N, s_test)) - expm(-t * np.diag(P0v.astype(complex)))
check("measured S1 difference sits below the explicit Duhamel envelope",
      trace_norm(D) <= envelope,
      f"measured {trace_norm(D):.4e} <= envelope {envelope:.4e}")

print()
print("=" * 78)
print("PART 4 -- EXACT: THE CONFORMAL-DIAGONAL CHANNEL VANISHES STRUCTURALLY")
print("=" * 78)

# DeWitt Gram machinery (script 103), symbolic lambda < -1/4.
lam_s = sp.symbols('lambda', real=True)
PAIRS = [(0,0),(1,1),(2,2),(3,3),(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]

def sym_basis(a):
    mu, nu = PAIRS[a]
    M = sp.zeros(4, 4)
    M[mu, nu] += 1
    M[nu, mu] += 1
    if mu == nu:
        M[mu, nu] = sp.Integer(1)
    return M

def G_pair(eta, lam, h, k):
    inv = eta.inv()
    return sp.trace(inv * h * inv * k) + lam * sp.trace(inv * h) * sp.trace(inv * k)

for eta_name, eta in (("Lorentzian", sp.diag(1, -1, -1, -1)),
                      ("Euclidean", sp.diag(1, 1, 1, 1))):
    # (i) gauge/so(eta) channel: X = eta^{-1} A, A antisymmetric (6 params).
    a_syms = sp.symbols(f'a0:6_{eta_name[0]}', real=True)
    A = sp.Matrix([[0, a_syms[0], a_syms[1], a_syms[2]],
                   [-a_syms[0], 0, a_syms[3], a_syms[4]],
                   [-a_syms[1], -a_syms[3], 0, a_syms[5]],
                   [-a_syms[2], -a_syms[4], -a_syms[5], 0]])
    X = eta.inv() * A
    delta_eta = X.T * eta + eta * X
    check(f"so(eta) generators leave the conformal direction invariant ({eta_name})",
          sp.simplify(delta_eta) == sp.zeros(4, 4),
          "delta_X eta = X^T eta + eta X = 0 identically (6-parameter generic X)")

    # (ii) coset channel: X = eta^{-1} S, S symmetric, with the DET-FIXED
    # (sl(4)) condition tr(X) = tr(eta^{-1} S) = 0 -- i.e. the eta-trace of S
    # vanishes, not the naive trace.  Solve the last diagonal entry from it.
    s_syms = sp.symbols(f's0:10_{eta_name[0]}', real=True)
    e0, e1, e2, e3 = eta[0, 0], eta[1, 1], eta[2, 2], eta[3, 3]
    s33 = -(e0 * s_syms[0] + e1 * s_syms[1] + e2 * s_syms[2]) / e3
    S = sp.Matrix([[s_syms[0], s_syms[4], s_syms[5], s_syms[6]],
                   [s_syms[4], s_syms[1], s_syms[7], s_syms[8]],
                   [s_syms[5], s_syms[7], s_syms[2], s_syms[9]],
                   [s_syms[6], s_syms[8], s_syms[9], s33]])
    X = eta.inv() * S
    assert sp.simplify(sp.trace(X)) == 0    # genuinely sl(4)
    delta_eta = X.T * eta + eta * X          # = 2S, nonzero...
    pairing = sp.simplify(G_pair(eta, lam_s, eta, delta_eta))
    check(f"det-fixed coset channel: G_lambda(eta, delta eta) = 0 exactly ({eta_name})",
          pairing == 0,
          "G(eta, 2S) = 2(1+4 lambda) tr(eta^{-1}S) = 2(1+4 lambda) tr(X) = 0 on sl(4)")

# and the pairing formula itself, so the mechanism is visible: for S with trace
tr_sym = sp.symbols('tr_s', real=True)
S_tr = sp.diag(tr_sym / 4, tr_sym / 4, tr_sym / 4, tr_sym / 4)
eta_E = sp.diag(1, 1, 1, 1)
X = eta_E.inv() * S_tr
pairing_tr = sp.simplify(G_pair(eta_E, lam_s, eta_E, X.T * eta_E + eta_E * X))
check("pure-trace generator gives 2(1+4 lambda) tr(S): the R^+ Morse direction, not W",
      sp.simplify(pairing_tr - 2 * (1 + 4 * lam_s) * tr_sym) == 0,
      f"pairing = {pairing_tr} (the separately-confined trace factor)")
print("   => every conformal Fourier mode carries the SAME fibre direction eta, so")
print("      Tr(Pi_conf Q1 Pi_conf e^{-tP0}) = sum_m e^{-t nu_m^2} * 0 = 0: the corrected")
print("      infinite-rank condition holds MODE-WISE for channels (a),(c),(d).")
print("      Channel (e) awaits its displayed v94 coefficient (WP-7.7B input 1).")

print()
print("=" * 78)
print("PART 5 -- FIRST-VARIATION ASSEMBLY: QUADRATIC ONSET, AND ITS NECESSITY")
print("=" * 78)

# Assemble: off-diagonal coupling (trace-free vs block-diagonal e^{-tP0}),
# per-level-traceless Q_++ (bulk Clifford parity: str_F of every odd fibre
# monomial vanishes AT EACH KK LEVEL -- in this multiplicity-one model the
# per-level fibre trace degenerates to the diagonal entry, so Clifford parity
# means ZERO DIAGONAL in the mode basis, and the weighted first-order trace
# Tr(Q_pp e^{-tA_+}) = sum_n (Q_pp)_nn e^{-t mu_n^2} vanishes identically),
# conformal-diagonal ZERO (Part 4).
N = 100
t = 0.3
mu2, nu2 = towers(N)
P0v = np.concatenate([mu2, nu2]).astype(complex)
g = np.random.default_rng(11)
Qpp = g.normal(size=(N, N)); Qpp = 0.5 * (Qpp + Qpp.T)
np.fill_diagonal(Qpp, 0.0)                    # per-level Clifford parity
B = coupling(N)

def trace_heat(s, q_mm=None):
    P = P_s(N, s, B=B, q_pp=Qpp, q_mm=q_mm)
    return np.trace(expm(-t * P))

s_grid = np.array([0.02, 0.04, 0.08, 0.16])
base = np.trace(expm(-t * np.diag(P0v)))
diffs = np.array([abs(trace_heat(s) - base) for s in s_grid])
slope2 = float(np.polyfit(np.log(s_grid), np.log(diffs), 1)[0])
check("with all three structural facts in place, the onset is O(s^2)",
      1.9 < slope2 < 2.1, f"log-log slope = {slope2:.3f}")

# necessity: inject an artificial conformal-diagonal channel (violating Part 4)
# and extract the PURE first-order coefficient by central difference; compare
# with the exact Duhamel prediction  d/ds Tr|_0 = -t sum_i (Q_mm)_ii e^{-t nu_i^2}.
Qmm_bad = np.diag(g.normal(size=N) + 1.5)     # nonzero conformal diagonal
ds = 0.005
d_bad = (trace_heat(ds, q_mm=Qmm_bad) - trace_heat(-ds, q_mm=Qmm_bad)) / (2 * ds)
d_clean = (trace_heat(ds) - trace_heat(-ds)) / (2 * ds)
pred_bad = -t * float(np.sum(np.diag(Qmm_bad) * np.exp(-t * nu2)))
scale = abs(pred_bad)
check("violating the conformal-diagonal identity switches ON a first-order term",
      abs(d_bad - pred_bad) < 0.02 * scale and abs(d_clean) < 1e-3 * scale,
      f"d/ds|0: with violation {d_bad.real:.4e} (exact Duhamel {pred_bad:.4e}); "
      f"with the identity {abs(d_clean):.2e} "
      "(the Part-4 identity is exactly what protects the quadratic onset)")

print()
print("=" * 78)
print("PART 6 -- RESOLVENT DIFFERENCE ALONG THE SECTORIAL CONTOUR")
print("=" * 78)

N = 120
P0m = np.diag(np.concatenate([towers(N)[0], towers(N)[1]]).astype(complex))
ok_s, ok_z = True, []
# O(s) at fixed z on the negative real axis:
z = -2.0
norms_s = []
for s in (0.3, 0.15, 0.075):
    R = np.linalg.inv(P_s(N, s) - z * np.eye(2 * N)) - np.linalg.inv(P0m - z * np.eye(2 * N))
    norms_s.append(np.linalg.norm(R, 2))
slope_s = float(np.polyfit(np.log([0.3, 0.15, 0.075]), np.log(norms_s), 1)[0])
check("resolvent difference is O(s) at fixed sectorial z",
      0.95 < slope_s < 1.05, f"log-log slope = {slope_s:.3f}")

# decay in |z| along the negative real axis: the damped contour representation
# of the heat difference needs decay no worse than ~|z|^{-1} (the e^{-tz}
# factor supplies the rest); the relative-order-one coupling delivers between
# |z|^{-1} and |z|^{-2} depending on which spectral shell dominates.
zs = np.array([-2.0, -8.0, -32.0, -128.0])
norms_z = []
for z in zs:
    R = np.linalg.inv(P_s(N, 0.3) - z * np.eye(2 * N)) - np.linalg.inv(P0m - z * np.eye(2 * N))
    norms_z.append(np.linalg.norm(R, 2))
slope_z = float(np.polyfit(np.log(-zs), np.log(norms_z), 1)[0])
check("resolvent difference decays at least ~|z|^{-1} along the contour",
      slope_z < -0.95, f"log-log slope = {slope_z:.3f} "
      "(with the e^{-tz} damping this suffices for the contour heat representation)")

print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 204 -- the corrected full-conformal GHP/sectorial route):
  * Rotating EVERY conformal mode (script 88's actual operation) gives a
    positive vacuum P0 whose trace exists for all t with the full 13-dim Weyl
    growth: the global Pi_1 bookkeeping was never needed, and is now replaced.
  * The script-202 perturbation classes preserve a COMMON AGMON ANGLE
    uniformly in the truncation (sector half-angle O(s)), and the sectorial
    heat difference is trace class for every proper time, below an explicit
    Duhamel envelope: the "immediate next theorem" of
    CONFORMAL_NEGATIVE_INDEX_PROBLEM_v94.md holds at model level.
  * NEW EXACT RESULT: the conformal-diagonal first-variation channel vanishes
    structurally -- so(eta) invariance of eta (gauge channel) and
    2(1+4 lambda) tr(S) = 0 for the det-fixed coset (T channel) -- and since
    every conformal mode carries the same fibre direction, the corrected
    infinite-rank condition Tr(Pi_conf Q1 Pi_conf e^{-tP0}) = 0 holds
    mode-wise.  With bulk Clifford parity (202) and block-off-diagonality of
    the coupling, the off-vacuum onset is O(s^2); violating the identity
    demonstrably degrades it to O(s).
  * Remaining before manuscript promotion: the D_H coefficient, per-channel
    Wick/Feynman phases, and the uniform Agmon atlas for the actual bundle
    (WP-7.7B inputs 1,2,4); channel (e) is excluded from the Part-4 identity
    until its coefficient is displayed.
""")
import sys
sys.exit(0 if n_pass == len(PASS) else 1)
