#!/usr/bin/env python3
"""Script 449 -- the CONNECTED cap-overlap quadrature (Gate A'').

Executes the quadrature PRE-REGISTERED in CAP_OVERLAP_CONNECTED_GATE_v94.md
SS2-3 (per-shell normalized mixing ratios; fixed CORE/MID/TAIL windows;
normed curvature channel; W-block flatness regression).  Venue: the cached
sc.418 stable point (_448_stable_point.npz).

numpy only (stable point cached; no scipy needed).
"""
import os
import time
from math import pi

import numpy as np

checks = []
T0 = time.time()


def check(name, cond):
    checks.append((name, bool(cond)))
    print(("PASS" if cond else "FAIL"), name, "[t=%.0fs]" % (time.time() - T0))


def dagger(M):
    return M.conj().T


HERE = os.path.dirname(os.path.abspath(__file__))
dat = np.load(os.path.join(HERE, "_448_stable_point.npz"))
B1, B2, ii, jj = dat["B1"], dat["B2"], dat["ii"], dat["jj"]
fres = float(dat["fres"])
check("R1 cached stable point: KN residual %.3e < 1e-8 (the committed "
      "sc.418 point)" % fres, fres < 1e-8)

# node bookkeeping (as in 418/448)
v = np.array([6, 3, 0, 5, 4, 4, 2])
delta = np.array([3, 2, 1, 2, 1, 2, 1])
Voff = {}
off = 0
for n in range(7):
    Voff[n] = off
    off += v[n] * delta[n]
assert off == 48


def P_full(z1, z2):
    A = np.zeros((96, 100), dtype=complex)
    A[:48, :48] = -(B2 - z2 * np.eye(48))
    A[:48, 48:96] = B1 - z1 * np.eye(48)
    A[:48, 96:] = ii
    A[48:, :48] = dagger(B1 - z1 * np.eye(48))
    A[48:, 48:96] = dagger(B2 - z2 * np.eye(48))
    A[48:, 96:] = dagger(jj)
    H = dagger(A) @ A
    ww, VV = np.linalg.eigh(H)
    Ek = VV[:, :4]
    return Ek @ dagger(Ek), ww[3], ww[4]


P4, w3, w4 = P_full(0.7 + 0.2j, -0.4 + 0.9j)
check("R2 fiber kernel rank 4 (w3 %.1e << w4 %.2f)" % (w3, w4),
      w3 < 1e-8 * max(1.0, w4))
e_lep = np.zeros(100, dtype=complex)
e_lep[96] = 1.0
check("R3 lepton flatness K[lep,lep] = 1 (%.10f)"
      % float(np.real(np.vdot(e_lep, P4 @ e_lep))),
      abs(float(np.real(np.vdot(e_lep, P4 @ e_lep))) - 1.0) < 1e-9)

ARMS = {"A": (1, 2), "B": (3, 4), "C": (5, 6)}
arm_proj = {}
for aname, nodes in ARMS.items():
    diag = np.zeros(100)
    for n in nodes:
        d = v[n] * delta[n]
        if d:
            diag[Voff[n]:Voff[n] + d] = 1.0
            diag[48 + Voff[n]:48 + Voff[n] + d] = 1.0
    arm_proj[aname] = np.diag(diag).astype(complex)

ANG_FIXED = np.random.default_rng(41800).normal(size=(40, 48, 4))
ANG_FIXED /= np.linalg.norm(ANG_FIXED, axis=2, keepdims=True)

NRAD, NANG, RMAX = 26, 40, 14.0
rs = np.geomspace(0.08, RMAX, NRAD)
pairs = [("A", "B"), ("B", "C"), ("C", "A")]
arm_names = list(ARMS)

# per-shell accumulators
Qsh = np.zeros((NRAD, 3, 3))
Xacc = {}
Xdiag = {a: 0.0 for a in arm_names}
for p_ in pairs:
    Xacc[p_] = 0.0
Tten = np.zeros((4, 4), dtype=complex)   # connected W-object regression
h = 1e-3
t_q = time.time()
for ir, r in enumerate(rs):
    dr = (rs[min(ir + 1, NRAD - 1)] - rs[max(ir - 1, 0)]) / 2
    wgt = 2 * pi * pi * r ** 3 * dr / NANG / 24.0
    for ia in range(NANG):
        u4 = ANG_FIXED[ir % 40, ia]
        z1 = r * (u4[0] + 1j * u4[1])
        z2 = r * (u4[2] + 1j * u4[3])
        P, *_ = P_full(z1, z2)
        for a_i, a in enumerate(arm_names):
            Pa = arm_proj[a] @ P
            for b_i, b in enumerate(arm_names):
                Qsh[ir, a_i, b_i] += float(
                    np.real(np.trace(Pa @ arm_proj[b] @ P))) / NANG
        Tten += wgt * (P[96:, 96:] - np.eye(4))
        if ia % 4 == 0:
            P1p, *_ = P_full(z1 + h, z2)
            P1m, *_ = P_full(z1 - h, z2)
            P2p, *_ = P_full(z1, z2 + h)
            P2m, *_ = P_full(z1, z2 - h)
            d1P = (P1p - P1m) / (2 * h)
            d2P = (P2p - P2m) / (2 * h)
            F = P @ (d1P @ d2P - d2P @ d1P) @ P
            if r <= 2.0:            # CORE-window curvature channel
                for (a, b) in pairs:
                    Xacc[(a, b)] += 4 * wgt * float(
                        np.linalg.norm(arm_proj[a] @ F @ arm_proj[b]) ** 2)
                for a in arm_names:
                    Xdiag[a] += 4 * wgt * float(
                        np.linalg.norm(arm_proj[a] @ F @ arm_proj[a]) ** 2)
print("    [info] quadrature %.0fs" % (time.time() - t_q))

# per-shell normalized ratios
qhat = np.zeros((NRAD, 3))
for ir in range(NRAD):
    for k, (a, b) in enumerate(pairs):
        a_i, b_i = arm_names.index(a), arm_names.index(b)
        den = np.sqrt(Qsh[ir, a_i, a_i] * Qsh[ir, b_i, b_i])
        qhat[ir, k] = Qsh[ir, a_i, b_i] / den if den > 1e-14 else 0.0

core = rs <= 2.0
mid = (rs > 2.0) & (rs <= 6.0)
tailw = rs > 6.0
core_mean = qhat[core].mean(axis=0)
mid_mean = qhat[mid].mean(axis=0)
tail_mean = qhat[tailw].mean(axis=0)
labels = ["AB", "BC", "CA"]
print("    CORE means q_ab:", {l: round(float(m), 4)
                               for l, m in zip(labels, core_mean)})
print("    MID  means q_ab:", {l: round(float(m), 4)
                               for l, m in zip(labels, mid_mean)})
print("    TAIL means q_ab:", {l: round(float(m), 4)
                               for l, m in zip(labels, tail_mean)})

x_hat = {}
for (a, b) in pairs:
    den = np.sqrt(Xdiag[a] * Xdiag[b])
    x_hat[(a, b)] = Xacc[(a, b)] / den if den > 1e-20 else 0.0
print("    CORE curvature ratios x_ab:", {f"{a}{b}": round(x_hat[(a, b)], 4)
                                          for (a, b) in pairs})

lep_chi_off = max(np.abs(Tten[0, 1:]).max(), np.abs(Tten[1:, 0]).max())
check("R4 W-block regression: connected lepton-chi off-diagonal EXACTLY "
      "zero (%.1e) -- the flatness theorem; the m12^2/sector-phase channel "
      "is not probed by this bundle (scope unchanged)" % lep_chi_off,
      lep_chi_off < 1e-9)

# ------------------------------------------------- pre-registered targets
print("\nPre-registered confrontation (SS3, fixed before evaluation):")
check("T-a (live): all three CORE means > 0.02",
      bool(np.all(core_mean > 0.02)))
spread = float(core_mean.max() / max(core_mean.min(), 1e-12))
check("T-b (pattern): CORE max/min <= 3 (spread = %.2f)" % spread,
      spread <= 3.0)
grand = float(core_mean.mean())
check("T-c (magnitude): grand CORE mean = %.3f in [0.2, 0.8] "
      "(445 band 0.3-0.6 for comparison)" % grand,
      0.2 <= grand <= 0.8)
stab = np.abs(core_mean - mid_mean) / np.maximum(core_mean, 1e-12)
no_secular = bool(np.all(tail_mean <= 2.0 * np.maximum(core_mean, 1e-12)))
check("T-d (tail-safety): |CORE-MID|/CORE < 0.5 per pair (%.2f/%.2f/%.2f) "
      "and no secular TAIL growth"
      % (stab[0], stab[1], stab[2]),
      bool(np.all(stab < 0.5)) and no_secular)
check("CTRL per-shell ratios bounded by Cauchy-Schwarz (max %.4f < 1.05)"
      % float(qhat.max()), float(qhat.max()) < 1.05)
strongest_q = labels[int(np.argmax(core_mean))]
strongest_x = max(pairs, key=lambda p_: x_hat[p_])
strongest_x = f"{strongest_x[0]}{strongest_x[1]}"
check("F3' concordance (secondary): curvature channel agrees on the "
      "strongest pair (q: %s, x: %s)" % (strongest_q, strongest_x),
      strongest_q == strongest_x)

in_445 = 0.3 <= grand <= 0.6
npass = sum(1 for _, c in checks if c)
print("\n" + "=" * 72)
print("Script 449: %d/%d checks passed." % (npass, len(checks)))
print("CORE q_AB = %.4f, q_BC = %.4f, q_CA = %.4f; grand mean = %.4f; "
      "445-band: %s" % (core_mean[0], core_mean[1], core_mean[2], grand,
                        "HIT" if in_445 else "no"))
print("=" * 72)
raise SystemExit(0 if npass == len(checks) else 1)
