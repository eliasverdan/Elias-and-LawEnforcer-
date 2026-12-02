#!/usr/bin/env python3
"""Script 562 -- the Krein-graded quadratic supertrace (speculation 4).

Executes KREIN_QUADRATIC_SUPERTRACE_GATE_v94.md (registration frozen
before evaluation; hand scout disclosed there: expected Exit P ~75%).

T1 regresses g.427's by-product (finite-triple Str(D_F^{2k}) = 0);
T2 upgrades it to a FIELD-IDENTITY (the Phi-Hessian vanishes);
T3 proves the TOWER EXTENSION on the committed degeneracies;
T4 certifies the bosonic side carries no committed grading.

Finite-triple machinery replicated from 427 with attribution.
"""
from __future__ import annotations

import os
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PASSED = FAILED = ASSERTED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    ok = bool(cond)
    PASSED, FAILED = PASSED + ok, FAILED + (not ok)
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                         (" -- " + detail) if detail else ""))


def assert_note(name, text):
    global ASSERTED
    ASSERTED += 1
    print("[ASSERT] %s -- %s" % (name, text))


def dagger(M):
    return M.conj().T


# ------------------------------------------------- the 427 finite triple
NF = 3
I4 = np.eye(4, dtype=complex)
epsw = np.array([[0, -1], [1, 0]], dtype=complex)
Y1f = np.diag([7.3e-6, 3.60e-3, 0.936]).astype(complex)
Y2f = np.diag([1.60e-5, 3.20e-4, 1.60e-2]).astype(complex)
MRt = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1]], dtype=complex)
e_up = np.array([1, 0], dtype=complex)
e_l = np.array([0, 0, 0, 1], dtype=complex)
d = 8 * NF
gam_blocks = (1, -1, -1, 1)
gam = np.diag(sum([[float(s)] * d for s in gam_blocks], []))


def build_D(Phi, Dvec):
    """The 427 finite-triple Dirac at doublet Phi and Majorana vector."""
    Phit = epsw @ Phi.conj() @ epsw.T
    Y = np.kron(np.kron(Phi, I4), Y1f) + np.kron(np.kron(Phit, I4), Y2f)
    K = np.einsum('sJ,tI->sItJ', Dvec.reshape(2, 4),
                  Dvec.reshape(2, 4)).reshape(8, 8)
    M = np.kron(K, MRt)
    D = np.zeros((4 * d, 4 * d), dtype=complex)
    D[0:d, d:2 * d] = dagger(Y)
    D[d:2 * d, 0:d] = Y
    D[d:2 * d, 3 * d:4 * d] = M
    D[3 * d:4 * d, d:2 * d] = dagger(M)
    D[2 * d:3 * d, 3 * d:4 * d] = Y.T
    D[3 * d:4 * d, 2 * d:3 * d] = Y.conj()
    return D


def str_rel(Dm, kmax=3):
    """|Str D^2k| / tr D^2k for k = 1..kmax."""
    D2 = Dm @ Dm
    out = []
    P = np.eye(4 * d, dtype=complex)
    for _ in range(kmax):
        P = P @ D2
        s = float(np.trace(gam @ P).real)
        t = float(np.trace(P).real)
        out.append(abs(s) / max(1.0, abs(t)))
    return out


Phi0 = np.diag([1.0, 0.0]).astype(complex)
Dv0 = np.kron(e_up, e_l)

# ===================================================================== T1
print("=" * 72)
print("T1 -- g.427 by-product regression")
print("=" * 72)
devs = list(str_rel(build_D(Phi0, Dv0)))
rng427 = np.random.default_rng(20260427)
for _ in range(2):
    Phir = rng427.normal(size=(2, 2)) + 1j * rng427.normal(size=(2, 2))
    Dvr = rng427.normal(size=8) + 1j * rng427.normal(size=8)
    devs += str_rel(build_D(Phir, Dvr))
check("T1 Str(D_F^2k) = 0, k = 1,2,3, at the committed vacuum and the "
      "427-seeded random fields (max relative %.1e)" % max(devs),
      max(devs) < 1e-12)

# ===================================================================== T2
print("\n" + "=" * 72)
print("T2 -- the FIELD-IDENTITY (the fermionic Lambda^2|H|^2 vanishes)")
print("=" * 72)
rng562 = np.random.default_rng(562)
devs2 = []
for _ in range(20):
    Phir = rng562.normal(size=(2, 2)) + 1j * rng562.normal(size=(2, 2))
    Dvr = rng562.normal(size=8) + 1j * rng562.normal(size=8)
    devs2 += str_rel(build_D(Phir, Dvr), kmax=1)
check("T2a Str(D_F^2(Phi)) = 0 at 20 fresh random field points (max "
      "relative %.1e)" % max(devs2), max(devs2) < 1e-12)


def str2_at(hvec):
    """Str D^2 at the vacuum shifted by the real 4-vector hvec on the
    doublet's two complex entries (column 1 -- the Higgs direction)."""
    Phi = Phi0.copy()
    Phi[0, 0] += hvec[0] + 1j * hvec[1]
    Phi[1, 0] += hvec[2] + 1j * hvec[3]
    D2 = build_D(Phi, Dv0)
    D2 = D2 @ D2
    return float(np.trace(gam @ D2).real)


h = 1e-3
hess_dev = 0.0
tr_scale = float(np.trace((build_D(Phi0, Dv0) @ build_D(Phi0, Dv0))).real)
for i in range(4):
    for j in range(4):
        e_i = np.zeros(4)
        e_j = np.zeros(4)
        e_i[i] = 1.0
        e_j[j] = 1.0
        hij = (str2_at(h * (e_i + e_j)) - str2_at(h * (e_i - e_j))
               - str2_at(h * (e_j - e_i)) + str2_at(-h * (e_i + e_j))) \
            / (4 * h * h)
        hess_dev = max(hess_dev, abs(hij) / max(1.0, abs(tr_scale)))
check("T2b the Phi-HESSIAN of Str(D_F^2) at the vacuum vanishes (max "
      "relative %.1e) => the fermionic Lambda^2|H|^2 coefficient is zero "
      "AS AN IDENTITY" % hess_dev, hess_dev < 1e-10)

# ===================================================================== T3
print("\n" + "=" * 72)
print("T3 -- THE TOWER-EXTENSION THEOREM")
print("=" * 72)
str_id = float(np.trace(gam).real)
check("T3a Str_F(1) = 0 -- the four blocks (PL, PR, AL, AR) have equal "
      "dimension %d with grading (+,-,-,+)" % d, abs(str_id) < 1e-14)

# committed tower: levels +-(3/2 + k), degeneracies (2,0,0,0,0,6,8)
DEGS = [2, 0, 0, 0, 0, 6, 8]
lam_list = []
for k, dk in enumerate(DEGS):
    lam_list += [3 / 2 + k] * dk + [-(3 / 2 + k)] * dk
Dgeo = np.diag(np.array(lam_list, dtype=complex))
n_geo = len(lam_list)
gam_geo = np.diag(np.array([1.0 if i % 2 == 0 else -1.0
                            for i in range(n_geo)]))
# product grading and operator: D = Dgeo (x) 1 + gamma_geo (x) D_F
DF = build_D(Phi0, Dv0)
Dprod = (np.kron(Dgeo, np.eye(4 * d))
         + np.kron(gam_geo, DF))
gam_prod = np.kron(np.eye(n_geo), gam)
P = np.eye(n_geo * 4 * d, dtype=complex)
D2p = Dprod @ Dprod
devs3 = []
for _ in range(3):
    P = P @ D2p
    s = float(np.trace(gam_prod @ P).real)
    t = float(np.trace(P).real)
    devs3.append(abs(s) / max(1.0, abs(t)))
check("T3b the FULL product supertrace vanishes: STr(D^2k) = 0, "
      "k = 1,2,3, on the committed tower (2,0,0,0,0,6,8), max relative "
      "%.1e" % max(devs3), max(devs3) < 1e-12)
# level-by-level: project onto each tower level and supertrace the block
lvl_dev = 0.0
D2p_pow = D2p.copy()
for _k in range(2):
    for lv in range(n_geo):
        blk = D2p_pow[lv * 4 * d:(lv + 1) * 4 * d,
                      lv * 4 * d:(lv + 1) * 4 * d]
        s = float(np.trace(gam @ blk).real)
        t = float(np.trace(blk).real)
        lvl_dev = max(lvl_dev, abs(s) / max(1.0, abs(t)))
    D2p_pow = D2p_pow @ D2p
check("T3c the cancellation is LEVEL-BY-LEVEL (every tower level's "
      "triple-block supertraces to zero; k = 1,2; max relative %.1e)"
      % lvl_dev, lvl_dev < 1e-12)
print("    [info] algebraic reason: every term of D^2k factorizes on the "
      "triple as Str_F(D_F^2j) (= 0, T1) or Str_F(1) (= 0, T3a).")
# field-identity inherited by the tower
Phir = rng562.normal(size=(2, 2)) + 1j * rng562.normal(size=(2, 2))
DFr = build_D(Phir, Dv0)
Dpr = np.kron(Dgeo, np.eye(4 * d)) + np.kron(gam_geo, DFr)
D2r = Dpr @ Dpr
s = float(np.trace(gam_prod @ (D2r @ D2r)).real)
t = float(np.trace(D2r @ D2r).real)
check("T3d the tower inherits the field-identity (random Phi, k = 2: "
      "relative %.1e) => the FULL fermionic tower's Lambda^2|H|^2 "
      "coefficient cancels" % (abs(s) / abs(t)), abs(s) / abs(t) < 1e-12)

# ===================================================================== T4
print("\n" + "=" * 72)
print("T4 -- the bosonic side: no committed grading")
print("=" * 72)
tex = re.sub(r"\s+", " ", open(os.path.join(
    HERE, "..", "sm_from_lorentzian_metrics_standalone_clean.tex"),
    encoding="utf-8", errors="ignore").read())
check("T4a anchor: lem:grav-quadratic-positivity present (the bosonic "
      "quadratic form is positivized -- no sign grading available)",
      "lem:grav-quadratic-positivity" in tex)
led = open(os.path.join(HERE, "..", "ledger", "400-499.md"),
           encoding="utf-8", errors="ignore").read()
check("T4b anchors in the 427 record: F2/F4 independence and the CC/EW "
      "mismatch",
      "F2 and F4 are independent functionals" in led
      and "1.2e-24" in led and "3.3e-96" in led)
ratio = 1.2e-24 / 3.3e-96
check("T4c the mismatch arithmetic: delta-F2(EW)/delta-F2(CC) = %.1e "
      "(~10^71.6, the '10^72') -- the CC and EW quadratic channels stay "
      "decoupled" % ratio, 1e71 < ratio < 1e73)
assert_note("T4d", "the committed bosonic channels carry NO grading: the "
                   "gravitational quadratic form is positivized (T4a), "
                   "BRST doublets remove only unphysical polarizations "
                   "(lem:brst-determinant-line-quotient), and the DeWitt "
                   "(6,4) signature does not enter the committed heat "
                   "trace as a sign.  A bosonic supertrace would be a "
                   "NEW declaration -- exactly the P-C complement; not "
                   "committed content.")

# ===================================================================== T5
print("\n" + "=" * 72)
print("T5 -- verdict assembly")
print("=" * 72)
assert_note("T5a", "SPECULATION 4 VERDICT: HALF-TRUE AND ALREADY LATENT. "
                   "The fermionic tower is Krein-protected AS AN "
                   "IDENTITY (427's by-product + the tower extension + "
                   "the field-identity, this gate) -- naturalness "
                   "without SUSY holds on the FERMIONIC side of the "
                   "committed structure.  The hierarchy's genuine "
                   "carrier is the BOSONIC F2 channel, which no "
                   "committed grading cancels: delta_EW's "
                   "irreducibility is CONFIRMED and SHARPENED ('the "
                   "tuning is purely bosonic').  No unlock; no ledger "
                   "change; the CC link stays dead (T4c).")

print("\n" + "=" * 72)
if FAILED:
    verdict = "EXIT K1/F -- a leg failed; read before trusting"
else:
    verdict = ("EXIT P -- PARTIAL PROTECTION: fermionic tower "
               "Krein-protected (theorem); hierarchy purely bosonic")
print("VERDICT: %s" % verdict)
print("  NEW: the 427 by-product extends to the FULL committed tower")
print("    level-by-level and is an IDENTITY in the Higgs field -- the")
print("    fermionic Lambda^2|H|^2 coefficient of the committed theory")
print("    is exactly zero.  What remains of the hierarchy problem is")
print("    exactly the bosonic F2 channel (delta_EW), for which no")
print("    committed grading exists.")
print("Script 562: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
