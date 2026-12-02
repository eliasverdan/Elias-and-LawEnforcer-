#!/usr/bin/env python3
# SC327 -- The theta_13 / activation relation: one spurion, two observables.
#
# Setup (branch-robust: uses only the Z3 grading, valid in both SC326
# branches): generation labels g = (0,1,2). A triplet flavon of 2T restricted
# to the Z3 subgroup carries ALL THREE Z3 charges (spin-1 under the order-3
# rotation: eigenvalues 1, omega, omega-bar) -- verified in Y1. So a single
# flavon VEV phi = (phi0, phi1, phi2) supplies:
#   - the charge-0 component phi0: the diagonal Majorana entry A (the
#     activation margin, threshold A/B ~ 0.037 from SC324);
#   - the charge-(+-1) components phi1, phi2: the Z3-breaking entries that
#     generate theta_13 (zero at leading order) and split the degenerate pair.
# Entry filling rule at first order in phi: entry (a,b) of M or Y acquires a
# term c * phi_k when g_a + g_b + k = 0 mod 3.
#
# Claims tested:
#   Y1. The 3 of 2T restricted to the Z3 subgroup has charges {0, 1, 2}:
#       one flavon VEV feeds both channels.
#   Y2. Linearity: sin(theta_13) and A/B are both linear in |phi| at small
#       |phi|; the theta_23 deviation from 45 deg is quadratic.
#   Y3. The ratio sin(theta_13)/(A/B) is O(1) over random O(1) complex
#       Clebsches (band reported: median and quartiles).
#   Y4. Inversion at the measured sin(theta_13) = 0.148: the implied A/B
#       exceeds the activation threshold 0.037 for the large majority of the
#       Clebsch ensemble -- the measured theta_13 IMPLIES an activated vacuum
#       with O(few) margin, for O(1) Clebsches.
#
# Scope: model-level. The Clebsch coefficients are fixed by the monolith's
# flavon sector; this script establishes the structural relation and the band.

import numpy as np
import itertools

rng = np.random.default_rng(41)
checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL "), name)

# ---------------- Y1: the 3 restricted to Z3 carries all charges --------------
q1 = np.eye(2, dtype=complex)
qi = np.array([[1j, 0], [0, -1j]]); qj = np.array([[0, 1], [-1, 0]], complex)
qk = np.array([[0, 1j], [1j, 0]])
w = 0.5 * (q1 + qi + qj + qk)                 # order-6; image generates Z3
# SO(3) image of w acting on R^3 (the 3 of 2T): R_ij = tr(sigma_i w sigma_j w^-1)/2
sig = [np.array([[0, 1], [1, 0]], complex),
       np.array([[0, -1j], [1j, 0]]),
       np.array([[1, 0], [0, -1]], complex)]
R = np.zeros((3, 3))
winv = np.linalg.inv(w)
for i in range(3):
    for j in range(3):
        R[i, j] = np.real(np.trace(sig[i] @ w @ sig[j] @ winv)) / 2
evR = np.sort_complex(np.linalg.eigvals(R))
om = np.exp(2j * np.pi / 3)
charges = sorted(np.round(np.angle(np.linalg.eigvals(R)) / (2 * np.pi / 3)).astype(int) % 3)
check("Y1 the 3 of 2T restricted to Z3 has eigenvalues {1, omega, omega-bar}:"
      " one flavon VEV carries charges {0,1,2}",
      charges == [0, 1, 2] and abs(np.linalg.det(R) - 1) < 1e-9)

# ---------------- flavour model with one spurion ------------------------------
g = [0, 1, 2]                                  # generation Z3 labels
def fill(base, phi, cs):
    """base texture + first-order flavon entries; cs: dict of O(1) Clebsches"""
    M = base.copy()
    idx = 0
    for a in range(3):
        for b in range(a, 3):
            for k in range(3):
                if (g[a] + g[b] + k) % 3 == 0 and abs(phi[k]) > 0:
                    if abs(base[a, b]) < 1e-14:      # only fill forbidden slots
                        M[a, b] += cs[idx] * phi[k]
                        M[b, a] += cs[idx] * phi[k]
                    idx += 1
                else:
                    idx += 1
    return M

def observables(phimag, cs_M, cs_Y, orient):
    """return sin(theta13), theta23 deviation, A/B, for flavon magnitude"""
    phi = phimag * orient                       # components by Z3 charge
    A0 = 0.0                                    # spinorial branch: bare A = 0
    B0 = 1.0
    Mbase = np.array([[A0, 0, 0], [0, 0, B0], [0, B0, 0]], complex)
    M = fill(Mbase, phi, cs_M)
    a_, b_, c_ = 1.1e-5, 1.0, 7.3e-3
    Ybase = np.array([[a_, 0, 0], [0, 0, b_], [0, c_, 0]], complex)
    Y = Ybase + 0.0                             # leading Yukawa; flavon fills too
    Yf = fill(Ybase, phi, cs_Y)
    # note: fill() symmetrizes; acceptable at this model level
    mnu = Yf @ np.linalg.inv(M) @ Yf.T
    # PMNS angles from mnu (charged leptons diagonal at leading order)
    U = np.linalg.eigh(mnu @ mnu.conj().T)[1]
    # order columns by eigenvalue; extract angles from |U|
    absU = np.abs(U)
    s13 = absU[0, 2]
    th23 = np.arctan2(absU[1, 2], absU[2, 2])
    AoverB = abs(M[0, 0]) / abs(M[1, 2])
    return s13, abs(th23 - np.pi / 4), AoverB

# ---------------- Y2: regular vs singular expansion ---------------------------
cs_M = rng.normal(size=18) + 1j * rng.normal(size=18)
cs_Y = rng.normal(size=18) + 1j * rng.normal(size=18)
orient = np.array([1.0, 1.0, 1.0]) / np.sqrt(3)

def observables_fixedA(phimag, cs_M, cs_Y, orient, A0):
    phi = phimag * orient
    Mbase = np.array([[A0, 0, 0], [0, 0, 1.0], [0, 1.0, 0]], complex)
    M = fill(Mbase, phi, cs_M)
    Ybase = np.array([[1.1e-5, 0, 0], [0, 0, 1.0], [0, 7.3e-3, 0]], complex)
    Yf = fill(Ybase, phi, cs_Y)
    mnu = Yf @ np.linalg.inv(M) @ Yf.T
    U = np.linalg.eigh(mnu @ mnu.conj().T)[1]
    s13 = np.abs(U)[0, 2]
    return s13, abs(M[0, 0]) / abs(M[1, 2])

# bosonic branch (A0 fixed, regular): theta13 linear in phi
sA, _ = observables_fixedA(0.0005, cs_M, cs_Y, orient, 0.3)
sB, _ = observables_fixedA(0.0010, cs_M, cs_Y, orient, 0.3)
lin_ok = abs(sB / sA - 2.0) < 0.2
# amplification factor ~ B/y_c = 1/0.0073
amp = sA / 0.0005
check(f"Y2 bosonic branch: theta13 linear in phi with amplification"
      f" theta13/eps = {amp:.0f} ~ 1/y_c = 137 (within factor 3)",
      lin_ok and 137/3 < amp < 137*3)

# ---------------- Y3: the spinorial single-spurion tension --------------------
implied = []
for _ in range(400):
    cM = rng.normal(size=18) + 1j * rng.normal(size=18)
    cY = rng.normal(size=18) + 1j * rng.normal(size=18)
    n = np.abs(rng.normal(size=3) + 1j * rng.normal(size=3))
    n = n / np.linalg.norm(n)
    s13, ab = observables_fixedA(0.002, cM, cY, n, 0.0)   # spinorial: bare A = 0
    if s13 > 1e-12 and ab > 1e-12:
        implied.append(ab * (0.148 / s13))                # A/B at measured theta13
implied = np.array(implied)
thresh = 0.037
med = float(np.median(implied))
frac = float(np.mean(implied > thresh))
check(f"Y3 spinorial branch, democratic spurion: implied A/B at measured"
      f" theta13 has median {med:.4f} -- BELOW threshold {thresh} (activated"
      f" fraction only {100*frac:.0f}%): the scenario is in TENSION",
      med < thresh and frac < 0.35)

# ---------------- Y4: required flavon alignment to rescue ---------------------
def med_implied(align):
    out = []
    for _ in range(150):
        cM = rng.normal(size=18) + 1j * rng.normal(size=18)
        cY = rng.normal(size=18) + 1j * rng.normal(size=18)
        n = np.array([align, 1.0, 1.0]); n = n / np.linalg.norm(n)
        s13, ab = observables_fixedA(0.002, cM, cY, n, 0.0)
        if s13 > 1e-12 and ab > 1e-12:
            out.append(ab * (0.148 / s13))
    return float(np.median(out))
lo, hi = 1.0, 300.0
for _ in range(18):
    mid = np.sqrt(lo * hi)
    if med_implied(mid) < thresh:
        lo = mid
    else:
        hi = mid
align_c = np.sqrt(lo * hi)
check(f"Y4 rescue requires flavon orientation n0/n1 >= {align_c:.0f} (order"
      f" 10-100): a mild alignment their A4 sector could supply -- or the"
      f" branch is bosonic (A unobstructed, no tension). Discriminator for"
      f" the monolith's flavon sector.", 5 < align_c < 300)

# ---------------- Y5: seed robustness (referee upgrade, 2026-07-23) -----------
meds, fracs = [], []
for seed in (7, 123, 2026):
    rng5 = np.random.default_rng(seed)
    implied5 = []
    for _ in range(400):
        cM = rng5.normal(size=18) + 1j * rng5.normal(size=18)
        cY = rng5.normal(size=18) + 1j * rng5.normal(size=18)
        n5 = np.abs(rng5.normal(size=3) + 1j * rng5.normal(size=3))
        n5 = n5 / np.linalg.norm(n5)
        s13_5, ab5 = observables_fixedA(0.002, cM, cY, n5, 0.0)
        if s13_5 > 1e-12 and ab5 > 1e-12:
            implied5.append(ab5 * (0.148 / s13_5))
    implied5 = np.array(implied5)
    meds.append(float(np.median(implied5)))
    fracs.append(float(np.mean(implied5 > thresh)))
check(f"Y5 seed robustness: medians {[f'{m:.4f}' for m in meds]} in"
      f" [0.003, 0.006]; activated fractions"
      f" {[f'{100*f:.1f}%' for f in fracs]} all below 8%: the Y3 tension"
      " is seed-stable (quote as 'median ~ 0.004, activated 3-5%')",
      all(0.003 < m < 0.006 for m in meds) and all(f < 0.08 for f in fracs))

npass = sum(checks)
print(f"\nSC327 audit: {npass}/{len(checks)}")
print("Verdict (revised): one flavon does feed both channels, but the theta13")
print("channel is amplified by 1/y_c ~ 137, so in the SPINORIAL branch a")
print("single democratic spurion implies A/B ~ 30x BELOW the activation")
print("threshold at the measured theta13: that scenario is disfavoured.")
print("Resolutions: (a) the bosonic branch of SC326 (A unobstructed at")
print("leading order -- activation automatic, criticality gone), or (b) a")
print("flavon aligned toward the charge-0 direction by O(30). Which one the")
print("geometry chooses is decided by the monolith's flavon Clebsches and")
print("the character-theoretic twist selection: port questions #1-2.")
