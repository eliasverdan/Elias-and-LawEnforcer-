#!/usr/bin/env python3
"""Script 450 -- the density-weighted deck-mixing aggregate (Gate A''').

Executes the DISCLOSED registration of DENSITY_WEIGHTED_AGGREGATE_GATE_v94.md
(SS0-2 written before evaluation; see the disclosure).  Window-free
aggregates of the per-shell mixing ratios, weighted by two declared
intrinsic V-density profiles (rho1 primary, rho2 robustness).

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
diag_v = np.zeros(100)
diag_v[:96] = 1.0
P_V = np.diag(diag_v).astype(complex)

ANG_FIXED = np.random.default_rng(41800).normal(size=(40, 48, 4))
ANG_FIXED /= np.linalg.norm(ANG_FIXED, axis=2, keepdims=True)

NRAD, NANG, RMAX = 26, 40, 14.0
rs = np.geomspace(0.08, RMAX, NRAD)
pairs = [("A", "B"), ("B", "C"), ("C", "A")]

Qsh = np.zeros((NRAD, 3, 3))
rho1 = np.zeros(NRAD)
rho2 = np.zeros(NRAD)
t_q = time.time()
for ir, r in enumerate(rs):
    dr = (rs[min(ir + 1, NRAD - 1)] - rs[max(ir - 1, 0)]) / 2
    wgt = 2 * pi * pi * r ** 3 * dr / NANG / 24.0
    for ia in range(NANG):
        u4 = ANG_FIXED[ir % 40, ia]
        z1 = r * (u4[0] + 1j * u4[1])
        z2 = r * (u4[2] + 1j * u4[3])
        P = P_full(z1, z2)
        rho1[ir] += wgt * float(np.real(np.trace(P_V @ P)))
        for a_i, a in enumerate(arm_names):
            Pa = arm_proj[a] @ P
            for b_i, b in enumerate(arm_names):
                val = float(np.real(np.trace(Pa @ arm_proj[b] @ P)))
                Qsh[ir, a_i, b_i] += val / NANG
                if a_i == b_i:
                    rho2[ir] += wgt * val
print("    [info] sweep %.0fs" % (time.time() - t_q))
np.savez(os.path.join(HERE, "_450_shells.npz"), rs=rs, Qsh=Qsh,
         rho1=rho1, rho2=rho2)

qhat = np.zeros((NRAD, 3))
for ir in range(NRAD):
    for k, (a, b) in enumerate(pairs):
        a_i, b_i = arm_names.index(a), arm_names.index(b)
        den = np.sqrt(Qsh[ir, a_i, a_i] * Qsh[ir, b_i, b_i])
        qhat[ir, k] = Qsh[ir, a_i, b_i] / den if den > 1e-14 else 0.0

agg1 = (rho1[:, None] * qhat).sum(axis=0) / rho1.sum()
agg2 = (rho2[:, None] * qhat).sum(axis=0) / rho2.sum()
labels = ["AB", "BC", "CA"]
print("    PRIMARY (rho1) aggregates:", {l: round(float(x), 4)
                                         for l, x in zip(labels, agg1)})
print("    rho2 aggregates:          ", {l: round(float(x), 4)
                                         for l, x in zip(labels, agg2)})
core_frac1 = float(rho1[rs <= 2.0].sum() / rho1.sum())
core_frac2 = float(rho2[rs <= 2.0].sum() / rho2.sum())
print("    core concentration: rho1 %.3f, rho2 %.3f" % (core_frac1, core_frac2))

print("\nDeclared confrontation (SS2):")
check("T-a (live): all primary aggregates > 0.02",
      bool(np.all(agg1 > 0.02)))
spread = float(agg1.max() / max(agg1.min(), 1e-12))
check("T-b (pattern): primary max/min <= 3 (spread = %.2f)" % spread,
      spread <= 3.0)
grand = float(agg1.mean())
check("T-c (magnitude): grand primary mean = %.3f in [0.2, 0.8] "
      "(445 band 0.3-0.6 comparison)" % grand, 0.2 <= grand <= 0.8)
rel = np.abs(agg2 - agg1) / np.maximum(agg1, 1e-12)
check("T-e (formulation robustness): rho2 within 30%% per pair "
      "(%.2f/%.2f/%.2f)" % tuple(rel), bool(np.all(rel < 0.30)))
check("CTRL density core-concentrated (rho1 core fraction %.2f >= 0.70)"
      % core_frac1, core_frac1 >= 0.70)

in_445 = 0.3 <= grand <= 0.6
npass = sum(1 for _, c in checks if c)
print("\n" + "=" * 72)
print("Script 450: %d/%d checks passed." % (npass, len(checks)))
print("PRIMARY q_AB = %.4f, q_BC = %.4f, q_CA = %.4f; grand = %.4f; "
      "445-band: %s" % (agg1[0], agg1[1], agg1[2], grand,
                        "HIT" if in_445 else "no"))
print("=" * 72)
raise SystemExit(0 if npass == len(checks) else 1)
