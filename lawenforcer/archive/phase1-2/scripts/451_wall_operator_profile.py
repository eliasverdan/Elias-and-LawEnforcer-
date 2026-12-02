#!/usr/bin/env python3
"""Script 451 -- the wall-operator profile gate (Gate A'''', the selector).

Executes the registration of WALL_OPERATOR_PROFILE_GATE_v94.md SS1-3
(written before evaluation): the mechanism-derived flux-density weight
rho_F(r) = wgt * <||F||^2>, F = P[d1P, d2P]P, applied to the per-shell
mixing ratios; plus the independent all-shell normed curvature channel.

Venue: the cached sc.418 stable point.  numpy only.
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
check("R1 cached committed stable point (residual %.3e)" % float(dat["fres"]),
      float(dat["fres"]) < 1e-8)

v = np.array([6, 3, 0, 5, 4, 4, 2])
delta = np.array([3, 2, 1, 2, 1, 2, 1])
Voff = {}
off = 0
for n in range(7):
    Voff[n] = off
    off += v[n] * delta[n]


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
    return Ek @ dagger(Ek)


ARMS = {"A": (1, 2), "B": (3, 4), "C": (5, 6)}
arm_names = list(ARMS)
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
h = 1e-3

Qsh = np.zeros((NRAD, 3, 3))
rhoF = np.zeros(NRAD)
Xsh = np.zeros((NRAD, 3))     # pair channels
Xdg = np.zeros((NRAD, 3))     # diagonal channels
t_q = time.time()
for ir, r in enumerate(rs):
    dr = (rs[min(ir + 1, NRAD - 1)] - rs[max(ir - 1, 0)]) / 2
    wgt = 2 * pi * pi * r ** 3 * dr / NANG / 24.0
    for ia in range(NANG):
        u4 = ANG_FIXED[ir % 40, ia]
        z1 = r * (u4[0] + 1j * u4[1])
        z2 = r * (u4[2] + 1j * u4[3])
        P = P_full(z1, z2)
        for a_i, a in enumerate(arm_names):
            Pa = arm_proj[a] @ P
            for b_i, b in enumerate(arm_names):
                Qsh[ir, a_i, b_i] += float(
                    np.real(np.trace(Pa @ arm_proj[b] @ P))) / NANG
        if ia % 4 == 0:
            P1p = P_full(z1 + h, z2)
            P1m = P_full(z1 - h, z2)
            P2p = P_full(z1, z2 + h)
            P2m = P_full(z1, z2 - h)
            d1P = (P1p - P1m) / (2 * h)
            d2P = (P2p - P2m) / (2 * h)
            F = P @ (d1P @ d2P - d2P @ d1P) @ P
            rhoF[ir] += 4 * wgt * float(np.linalg.norm(F) ** 2)
            for k, (a, b) in enumerate(pairs):
                Xsh[ir, k] += 4 * wgt * float(
                    np.linalg.norm(arm_proj[a] @ F @ arm_proj[b]) ** 2)
            for a_i, a in enumerate(arm_names):
                Xdg[ir, a_i] += 4 * wgt * float(
                    np.linalg.norm(arm_proj[a] @ F @ arm_proj[a]) ** 2)
print("    [info] sweep %.0fs" % (time.time() - t_q))
np.savez(os.path.join(HERE, "_451_shells.npz"), rs=rs, Qsh=Qsh, rhoF=rhoF,
         Xsh=Xsh, Xdg=Xdg)

qhat = np.zeros((NRAD, 3))
for ir in range(NRAD):
    for k, (a, b) in enumerate(pairs):
        a_i, b_i = arm_names.index(a), arm_names.index(b)
        den = np.sqrt(Qsh[ir, a_i, a_i] * Qsh[ir, b_i, b_i])
        qhat[ir, k] = Qsh[ir, a_i, b_i] / den if den > 1e-14 else 0.0

primary = (rhoF[:, None] * qhat).sum(axis=0) / rhoF.sum()
Xtot = Xsh.sum(axis=0)
Xdtot = Xdg.sum(axis=0)
secondary = np.zeros(3)
for k, (a, b) in enumerate(pairs):
    a_i, b_i = arm_names.index(a), arm_names.index(b)
    secondary[k] = Xtot[k] / np.sqrt(Xdtot[a_i] * Xdtot[b_i])

labels = ["AB", "BC", "CA"]
core_frac = float(rhoF[rs <= 2.0].sum() / rhoF.sum())
tail3 = float(rhoF[-3:].sum() / rhoF.sum())
print("    flux density: core fraction %.3f, last-3-shell fraction %.4f"
      % (core_frac, tail3))
print("    PRIMARY (flux-weighted) q_ab:",
      {l: round(float(x), 4) for l, x in zip(labels, primary)})
print("    SECONDARY (curvature-channel) x_ab:",
      {l: round(float(x), 4) for l, x in zip(labels, secondary)})

print("\nDeclared confrontation (SS3):")
check("CTRL-1 (localization): flux density core-concentrated "
      "(core fraction %.3f >= 0.70)" % core_frac, core_frac >= 0.70)
check("CTRL-2 (convergence): last-3-shell fraction %.4f < 0.05" % tail3,
      tail3 < 0.05)
check("T-a (live): all primary q_ab > 0.02", bool(np.all(primary > 0.02)))
spread = float(primary.max() / max(primary.min(), 1e-12))
check("T-b (pattern): primary max/min <= 3 (spread = %.2f)" % spread,
      spread <= 3.0)
grand = float(primary.mean())
check("T-c (magnitude): grand primary mean = %.3f in [0.2, 0.8] "
      "(445 band 0.3-0.6 comparison)" % grand, 0.2 <= grand <= 0.8)
rel = np.abs(secondary - primary) / np.maximum(primary, 1e-12)
check("T-e (two-formulation concordance): within 30%% per pair "
      "(%.2f/%.2f/%.2f)" % tuple(rel), bool(np.all(rel < 0.30)))

in_445 = 0.3 <= grand <= 0.6
npass = sum(1 for _, c in checks if c)
print("\n" + "=" * 72)
print("Script 451: %d/%d checks passed." % (npass, len(checks)))
print("PRIMARY q_AB = %.4f, q_BC = %.4f, q_CA = %.4f; grand = %.4f; "
      "445-band: %s" % (primary[0], primary[1], primary[2], grand,
                        "HIT" if in_445 else "no"))
print("=" * 72)
raise SystemExit(0 if npass == len(checks) else 1)
