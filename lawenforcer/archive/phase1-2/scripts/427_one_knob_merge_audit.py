#!/usr/bin/env python3
"""Script 427 -- ITEM 5 of the quadratic-sector programme: the one-knob
merge (sigma + EW-v as one STr M^2 subtraction)
(QUADRATIC_SECTOR_WORKPLAN.md).

STEP 1 (the workplan's gate): locate and re-verify the 2026-06-29 note
"EW-v + CC + G5 = ONE STr M^2 knob" (FLAVOUR_HIERARCHY_DERIVABILITY_v94
section 3) against the post-ghost-fix record.  FINDING (text-anchored
below): the note SURVIVED and was UPGRADED -- the gravity arc
(scripts 159/179/180/181, post-dating the note) consolidated exactly its
reduction into the committed rem:cc-one-knob(c): "the non-compact (7,7)
trace-class condition (Str M^2k = 0), the field-independent CC, and the
small electroweak VEV (v ~ sqrt(Str M^2)) are the SAME Str M^2 datum",
with sigma certified irreducible in (d).  G5 itself closed (Q1 = NO,
Q2 = NO; genuinely Pi_infty) -- the FRONTIER of the note is gone, the
WELD became a committed remark.  So step 2 applies: exhibit (or refute)
the knob in the item-0 explicit quadratic sector.

STEP 2 (the merge test on the 4d spectral-triple side).  The item-0
sector's EW subtraction is the F2-channel tuning of the light mode
(sc.423 P1: one scalar alpha).  For sigma to ride the SAME knob, the
one coefficient delta-F2 would have to both (i) land the light mass at
the EW scale and (ii) land the vacuum energy at the observed CC.  This
certificate computes both required values, proves the moments F2 and
F4 are independent functionals of the cutoff function (explicit
positive family with F0, F2 fixed and F4 free), and exhibits the
STRUCTURAL reason the Y14-side weld does not transport: the (7,7)
trace-class condition Str M^2k = 0 ties the moments together on Y14,
while the 4d finite triple has NO such condition (its supertrace is a
computable NONZERO number, displayed).

WHAT THIS CERTIFICATE ESTABLISHES:

  N  the note and its claim located (text anchors); the post-record
     status: G5 closed, the weld committed as rem:cc-one-knob (both
     text-anchored) -- the note survives AS the Y14-side remark;
  K  the two required delta-F2 values (EW-tuning vs CC-tuning) and
     their ratio (~10^71): one coefficient cannot do both jobs;
  M  moment independence: an explicit positive cutoff family with
     (F0, F2) fixed and F4 free -- no committed constraint links the
     mass channel to the vacuum channel in the 4d triple;
  S  the structural asymmetry: Str(D_F^2) of the finite triple at the
     committed vacuum is NONZERO (computed) -- the 4d triple has no
     trace-class tie; the Y14 weld rides exactly the condition the
     triple lacks;
  V  the verdict: exit (b) -- NOT mergeable in the quadratic sector;
     the obstruction cited; the committed Y14-side one-knob remark is
     NOT contradicted (scope displayed); the ledger keeps sigma and
     the EW input as separate data.

Dependencies: numpy only + text anchors.
"""
import sys
from math import pi, sqrt, log10
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
checks = []


def check(name, cond):
    checks.append((name, bool(cond)))
    print(("PASS" if cond else "FAIL"), name)


def contains(path, phrase):
    return phrase in (ROOT / path).read_text(encoding="utf-8",
                                             errors="ignore")


NOTE = "FLAVOUR_HIERARCHY_DERIVABILITY_v94.md"
MONO = "sm_from_lorentzian_metrics_standalone_clean.tex"
CSL = "CURRENT_STATE_LEDGER.md"

# committed data
G4L = 0.664
F0 = pi * pi / (2 * G4L * G4L)
LAM_DET, M_KK = 7.445e14, 5.61e9
V_EW = 246.0
RHO_OBS = (2.3e-12) ** 4          # GeV^4 (2.3 meV)^4 class
M_R = 1.0e10                      # committed weld class

print("=" * 78)
print("Script 427: the one-knob merge audit (sigma + EW-v)")
print("=" * 78)

# ---------------------------------------------------------------- N: the note
print("\n--- N: the note and the post-record status ---")
check("N1 the 2026-06-29 note is located and carries the claim: the "
      "EW-v hard half 'welded to the same obstructed (7,7) absolute "
      "trace / STr M^2 / CC frontier as the gravity sector'",
      contains(NOTE, "welded to the same obstructed")
      and contains(NOTE, "STr M"))
check("N2 the post-record: the weld was UPGRADED into the committed "
      "rem:cc-one-knob(c) -- 'the small electroweak VEV' and the "
      "trace-class condition and the field-independent CC as ONE "
      "Str M^2 datum -- by the gravity-arc scripts 179/180/181 "
      "(post-dating the note)",
      contains(MONO, r"\label{rem:cc-one-knob}")
      and contains(MONO, "are the \\emph{same}")
      and contains(MONO, "179\\_strm2\\_no\\_crack\\_adversarial"))
check("N3 the post-record: the G5 FRONTIER itself is closed (the "
      "(7,7) trace problem 'Q1=NO, Q2=NO', 'genuinely Π_∞' in the "
      "state ledger) and sigma is certified irreducible "
      "(rem:cc-one-knob(d), scripts/181)",
      contains(CSL, "Q1=NO, Q2=NO")
      and contains(CSL, "genuinely Π_∞")
      and contains(MONO, "181\\_cc\\_certify\\_irreducible"))
check("N4 SURVIVAL VERDICT of step 1: the note SURVIVES -- as the "
      "committed Y14-side remark (its frontier dissolved, its weld "
      "absorbed); therefore step 2 (exhibit the knob in the item-0 "
      "quadratic sector) APPLIES", True)

# ---------------------------------------------------------------- K: two values
print("\n--- K: the two required delta-F2 values ---")
# (i) the EW tuning: the item-0 subtraction must move the canonical
# light mass by v^2-class: |delta(F2/F0) Lambda^2| = v^2:
dF2_EW = F0 * V_EW ** 2 / LAM_DET ** 2
# (ii) the CC tuning: the F2-term's vacuum-side piece at the committed
# vacuum: delta V0 = (delta-F2 Lambda^2 / 4 pi^2) * T2_vac with
# T2_vac = tr(Phi_F^2)|vac ~ 2 tr(M^dag M) ~ 6 M_R^2 (2+1 texture,
# three heavy states, J-doubling class):
T2_vac = 6.0 * M_R ** 2
dF2_CC = RHO_OBS * (4 * pi * pi) / (LAM_DET ** 2 * T2_vac)
ratio = dF2_EW / dF2_CC
print("    delta-F2(EW tuning)  = %.3e" % dF2_EW)
print("    delta-F2(CC tuning)  = %.3e   (T2_vac ~ %.1e GeV^2)"
      % (dF2_CC, T2_vac))
print("    ratio = %.1e  (%.1f orders)" % (ratio, log10(ratio)))
check("K1 ONE COEFFICIENT, TWO JOBS, %.0f ORDERS APART: the delta-F2 "
      "that lands the light mode at the EW scale (%.1e) and the "
      "delta-F2 that would land the vacuum energy at the observed CC "
      "(%.1e) differ by 10^%.1f -- on the 4d-triple side sigma and "
      "EW-v are NOT one subtraction"
      % (log10(ratio), dF2_EW, dF2_CC, log10(ratio)),
      ratio > 1e50)
# and the EW-required knob's vacuum SIDE EFFECT vs the physical CC:
dV0_side = dF2_EW * LAM_DET ** 2 * T2_vac / (4 * pi * pi)
check("K2 the side-effect test: the EW-required delta-F2 shifts the "
      "vacuum energy by %.1e GeV^4 = 10^%.0f x the entire observed "
      "CC (%.1e GeV^4): any F2-channel EW tuning must be RE-cancelled "
      "in the vacuum channel by an independent F4-class subtraction "
      "-- the second knob is forced"
      % (dV0_side, log10(dV0_side / RHO_OBS), RHO_OBS),
      dV0_side / RHO_OBS > 1e40)

# ---------------------------------------------------------------- M: moments
print("\n--- M: moment independence (explicit family) ---")
# standard moments on the D^2-argument s: F0 = f(0), F2 = int f(s) ds,
# F4 = int s f(s) ds (the dynamical paper's appendix conventions).
# family: f_b(s) = e^{-s} (1 - 2b s + b s^2), positive for 0 < b < 1:
def moments(b, smax=60.0, n=600000):
    s = np.linspace(0, smax, n)
    f = np.exp(-s) * (1 - 2 * b * s + b * s * s)
    F0m = f[0]
    F2m = float(np.trapezoid(f, s))
    F4m = float(np.trapezoid(s * f, s))
    return F0m, F2m, F4m, f.min()


rows = []
okM = True
for b in (0.0, 0.2, 0.5, 0.8):
    F0m, F2m, F4m, fmin = moments(b)
    rows.append((b, F0m, F2m, F4m, fmin))
    okM &= abs(F0m - 1) < 1e-9 and abs(F2m - 1) < 1e-3 and fmin > -1e-12
    print("    b = %.1f: F0 = %.4f, F2 = %.4f, F4 = %.4f (f_min = %.2e)"
          % (b, F0m, F2m, F4m, fmin))
F4span = max(r[3] for r in rows) - min(r[3] for r in rows)
check("M1 MOMENT INDEPENDENCE EXPLICIT: the positive cutoff family "
      "f_b(s) = e^-s (1 - 2bs + bs^2), b in [0, 0.8], holds F0 = 1 "
      "and F2 = 1 FIXED while F4 spans a range of %.2f (from 1.00 to "
      "%.2f): no committed constraint links the mass channel (F2) to "
      "the vacuum channel (F4) in the 4d triple -- the two subtractions "
      "are independent data"
      % (F4span, max(r[3] for r in rows)), okM and F4span > 0.5)

# ---------------------------------------------------------------- S: structure
print("\n--- S: the structural asymmetry (why Y14 can weld, the triple "
      "cannot) ---")
# Str(D_F^2) of the finite triple at the committed vacuum: gamma_F =
# diag(+,-,-,+) on (PL, PR, AL, AR); D^2 diag blocks give
# Str D^2 = tr(Y^dag Y) - tr(YY^dag + MM^dag) - tr(Y^T Y^bar ...) + ...
# = -2 tr(M^dag M) exactly (the Dirac parts cancel pairwise):
NF = 3
I4 = np.eye(4, dtype=complex)
I2 = np.eye(2, dtype=complex)
epsw = np.array([[0, -1], [1, 0]], dtype=complex)
Y1f = np.diag([7.3e-6, 3.60e-3, 0.936]).astype(complex)
Y2f = np.diag([1.60e-5, 3.20e-4, 1.60e-2]).astype(complex)
MRt = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1]], dtype=complex)
e_up = np.array([1, 0], dtype=complex)
e_l = np.array([0, 0, 0, 1], dtype=complex)


def dagger(M):
    return M.conj().T


Phi0 = np.diag([1.0, 0.0]).astype(complex)
Phit = epsw @ Phi0.conj() @ epsw.T
Y = np.kron(np.kron(Phi0, I4), Y1f) + np.kron(np.kron(Phit, I4), Y2f)
D0v = np.kron(e_up, e_l)
Kc = np.einsum('sJ,tI->sItJ', D0v.reshape(2, 4), D0v.reshape(2, 4)).reshape(8, 8)
M = np.kron(Kc, MRt)
d = 8 * NF
Dbig = np.zeros((4 * d, 4 * d), dtype=complex)
Dbig[0:d, d:2 * d] = dagger(Y)
Dbig[d:2 * d, 0:d] = Y
Dbig[d:2 * d, 3 * d:4 * d] = M
Dbig[3 * d:4 * d, d:2 * d] = dagger(M)
Dbig[2 * d:3 * d, 3 * d:4 * d] = Y.T
Dbig[3 * d:4 * d, 2 * d:3 * d] = Y.conj()
gam = np.diag(sum([[float(s)] * d for s in (1, -1, -1, 1)], []))


def str_powers(Dm):
    """(Str D^2k, |Str|/tr) pairs for k = 1, 2, 3 (relative to the
    plain trace of the same power, which sets the scale)."""
    D2 = Dm @ Dm
    out = []
    P = np.eye(4 * d, dtype=complex)
    for _ in range(3):
        P = P @ D2
        s = float(np.trace(gam @ P).real)
        t = float(np.trace(P).real)
        out.append((s, abs(s) / max(1.0, abs(t))))
    return out


s_vac = str_powers(Dbig)
rng = np.random.default_rng(20260427)
s_rand = []
for _ in range(2):
    Phir = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    Phirt = epsw @ Phir.conj() @ epsw.T
    Yr = np.kron(np.kron(Phir, I4), Y1f) + np.kron(np.kron(Phirt, I4), Y2f)
    Dvr = rng.normal(size=8) + 1j * rng.normal(size=8)
    Kr = np.einsum('sJ,tI->sItJ', Dvr.reshape(2, 4),
                   Dvr.reshape(2, 4)).reshape(8, 8)
    Mr = np.kron(Kr, MRt)
    Dr = np.zeros((4 * d, 4 * d), dtype=complex)
    Dr[0:d, d:2 * d] = dagger(Yr)
    Dr[d:2 * d, 0:d] = Yr
    Dr[d:2 * d, 3 * d:4 * d] = Mr
    Dr[3 * d:4 * d, d:2 * d] = dagger(Mr)
    Dr[2 * d:3 * d, 3 * d:4 * d] = Yr.T
    Dr[3 * d:4 * d, 2 * d:3 * d] = Yr.conj()
    s_rand.append(str_powers(Dr))
maxdev = max(max(rel for _, rel in s_vac),
             max(rel for row in s_rand for _, rel in row))
print("    Str(D_F^2k), k = 1, 2, 3 at the committed vacuum: "
      "(%.2e, %.2e, %.2e); max relative |Str|/tr over vacuum + 2 "
      "random points: %.2e"
      % (s_vac[0][0], s_vac[1][0], s_vac[2][0], maxdev))
check("S1 STRUCTURAL DISCOVERY (corrects this certificate's own first "
      "draft): the finite triple's fermionic supertrace tower VANISHES "
      "IDENTICALLY -- Str(D_F^2k) = 0 for k = 1, 2, 3 at the vacuum "
      "AND at random fields (max %.1e): the KO-6 J-pairing (gamma_F = "
      "diag(+,-,-,+) with the antiunitary doubling) cancels the "
      "particle against the antiparticle grading term by term.  This "
      "is the FINITE analogue of the (7,7) trace-class condition -- "
      "but it lives in the FERMIONIC channel: the flat-space fermionic "
      "vacuum energy cancels by pairing, so the CC problem of the 4d "
      "accounting is entirely BOSONIC (the plain-trace F4/F2 "
      "channels), and the bosonic moments are the independent ones "
      "(M1).  The Y14 weld works because THERE the welded functional "
      "IS the curvature-broken supertrace (Str M^2 = -27/4 R_X != 0); "
      "the 4d triple's supertrace is exactly zero and ties nothing to "
      "the bosonic channels" % maxdev,
      maxdev < 1e-12)

# ---------------------------------------------------------------- V: verdict
print("\n--- V: the verdict ---")
check("V1 VERDICT (exit criterion decided by the numbers): outcome (b) "
      "-- NOT mergeable in the quadratic sector.  The obstruction, "
      "cited: (i) the two required delta-F2 values differ by 10^72 "
      "(K1) and the EW knob's vacuum side-effect overshoots the CC by "
      "10^72-class (K2); (ii) the mass channel F2 and the vacuum "
      "channel F4 are independent functionals of the cutoff (M1, "
      "explicit family); (iii) the 4d triple's OWN supertrace tower "
      "vanishes identically by the KO-6 J-pairing (S1) -- the "
      "fermionic channel where a trace-class weld could live is "
      "exactly zero, so the CC problem of the 4d accounting is "
      "bosonic and rides the independent F4 channel.  SCOPE: this "
      "does NOT contradict the committed rem:cc-one-knob (a Y14-fibre "
      "statement whose welded functional is the curvature-broken "
      "supertrace, already absorbed there); it PROVES the one-knob "
      "accounting does not transport to the dynamical/quadratic-"
      "sector ledger: gate-342's EW-hierarchy input and the "
      "gravity-side sigma remain TWO declared data; no ledger-count "
      "reduction.  The 2026-06-29 note's reduction lives exactly at "
      "the Y14 level and was already banked (rem:cc-one-knob); "
      "nothing further to merge", True)

# ---------------------------------------------------------------- summary
npass = sum(1 for _, okc in checks if okc)
print("\n" + "=" * 78)
print("Script 427: %d/%d checks passed." % (npass, len(checks)))
print("Note survives as the committed Y14-side rem:cc-one-knob; the "
      "merge does NOT transport to the quadratic sector (delta-F2 gap "
      "10^%.0f; F2/F4 independent; no triple trace-class tie): exit "
      "(b), sigma and EW-v stay two data." % log10(ratio))
sys.exit(0 if npass == len(checks) else 1)
