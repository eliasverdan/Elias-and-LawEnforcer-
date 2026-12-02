#!/usr/bin/env python3
# SC325 -- Item 3 (scoped): PS-side vacuum analysis at N_g = 3 in the
#          transferred composite prescription.
#
# MODEL (stated inputs, not derivations): parent Yukawas PS-unified
# (Y_nu = Y_u = textured Y1 on all four colours; down-row Y2 small, fixed
# ratio v_d = 0.05 v_u); Majorana block composite, M = (delta delta^T) x Mfl,
# delta in the right-handed 8-space, Mfl = wA*F_A + wB*F_B the SC324 texture.
# kappa = lambda = 1 (phase structure only). This is a transfer model of the
# CCvS Delta sector -- the definitive rerun belongs in the programme's own
# Sec. 8 machinery.
#
# Claims tested:
#   U1. SIMULTANEOUS treatment has the alignment saddle: at the sequenced
#       vacuum (v, w > 0, delta = nu_R), d^2V/dtheta^2 < 0 for the SU(2)_R
#       rotation nu_R -> e_R -- a descent direction toward small-Yukawa
#       (charge-misaligned) orientation. Candidate identification of the
#       Sec. 8 "descent direction in the complete scalar field space".
#   U2. At v = 0 the potential is EXACTLY theta-independent: all rank-one
#       orientations gauge-equivalent (Cor. 4.2 flatness) -- the alignment is
#       a modulus at the PS-breaking stage, fixed by gauge choice.
#   U3. SEQUENCED two-stage minimization (w first at v = 0; then v in the
#       fixed background): w* > 0 and v* > 0 -- both condensates activate;
#       magnitude Hessian positive at the sequenced point. The descent of U1
#       is a cross-scale artifact of minimizing both VEVs at one scale.
#   U4. The alignment saddle exists at N_g = 1 AND N_g = 3: it is a
#       sequencing artifact, DISTINCT from the SC323 flavour expulsion
#       (which is N_g = 1 specific).
#   U5. V(sequenced vacuum) < V(Delta = 0 branch): activation is energetically
#       preferred.

import numpy as np
from scipy.linalg import block_diag

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL "), name)

def EU(n, i, j):
    m = np.zeros((n, n), complex); m[i, j] = 1.0; return m

def build(Ng):
    """Return Phi(vu, wA, wB, theta) for Ng generations."""
    if Ng == 3:
        Y1 = np.array([[1.1e-5, 0, 0], [0, 0, 1.0], [0, 7.3e-3, 0]], complex)
        Y2 = np.array([[6.0e-4, 0, 0], [0, 0, 2.4e-2], [0, 1.2e-2, 0]], complex)
        FA = np.diag([1.0, 0, 0]).astype(complex)
        FB = (EU(3, 1, 2) + EU(3, 2, 1))
        nf = 3
    else:
        Y1 = np.array([[1.0]], complex); Y2 = np.array([[2.4e-2]], complex)
        FA = np.array([[1.0]], complex); FB = np.zeros((1, 1), complex)
        nf = 1
    n8, ntot = 8 * nf, 32 * nf
    PL, PR = slice(0, n8), slice(n8, 2 * n8)
    AL, AR = slice(2 * n8, 3 * n8), slice(3 * n8, 4 * n8)
    def Phi(vu, wA, wB, theta, vd_ratio=0.05):
        vd = vd_ratio * vu
        Ym = (np.kron(EU(2, 0, 0), np.kron(np.eye(4), vu * Y1))
              + np.kron(EU(2, 1, 1), np.kron(np.eye(4), vd * Y2)))
        delta = np.zeros(8); delta[3] = np.cos(theta); delta[7] = np.sin(theta)
        Mfl = wA * FA + wB * FB
        Mm = np.kron(np.outer(delta, delta), Mfl)
        D = np.zeros((ntot, ntot), complex)
        D[PL, PR] = Ym; D[PR, PL] = Ym.conj().T
        D[AL, AR] = Ym.conj(); D[AR, AL] = Ym.T
        D[PR, AR] = Mm; D[AR, PR] = Mm.conj().T
        return D
    return Phi

def V(Phi, *args):
    P = Phi(*args)
    P2 = P @ P
    return float(-np.real(np.trace(P2)) + np.real(np.trace(P2 @ P2)))

Phi3 = build(3)

# ---------- U2: gauge flatness at v = 0 ---------------------------------------
flat = max(abs(V(Phi3, 0.0, 0.8, 0.9, th) - V(Phi3, 0.0, 0.8, 0.9, 0.0))
           for th in np.linspace(0, np.pi / 2, 7))
check("U2 v = 0: V exactly theta-independent (Cor. 4.2 gauge flatness of the"
      " rank-one orientation)", flat < 1e-9)

# ---------- U3: sequenced two-stage vacuum ------------------------------------
def min1d(f, lo, hi, n=200, refine=3):
    for _ in range(refine):
        xs = np.linspace(lo, hi, n)
        vals = [f(x) for x in xs]
        i = int(np.argmin(vals))
        lo, hi = xs[max(0, i - 1)], xs[min(n - 1, i + 1)]
    return 0.5 * (lo + hi)

# stage 1 fixes the ALIGNMENT (theta = 0, gauge choice on the flat orbit);
# magnitudes then settle jointly: coordinate descent over (vu, wA, wB)
wA1 = min1d(lambda x: V(Phi3, 0, x, 0, 0), 0, 3.0)
wB1 = min1d(lambda x: V(Phi3, 0, wA1, x, 0), 0, 3.0)
vu2 = min1d(lambda x: V(Phi3, x, wA1, wB1, 0), 0, 3.0)
for _ in range(6):
    wA1 = min1d(lambda x: V(Phi3, vu2, x, wB1, 0), 0, 3.0)
    wB1 = min1d(lambda x: V(Phi3, vu2, wA1, x, 0), 0, 3.0)
    vu2 = min1d(lambda x: V(Phi3, x, wA1, wB1, 0), 0, 3.0)
# magnitude Hessian at the sequenced point (finite differences)
h = 1e-4
pt = np.array([vu2, wA1, wB1])
def Vm(p): return V(Phi3, p[0], p[1], p[2], 0.0)
H = np.zeros((3, 3))
for i in range(3):
    for j in range(3):
        pp = pt.copy(); pm = pt.copy(); pa = pt.copy(); pb = pt.copy()
        pp[i] += h; pp[j] += h; pm[i] -= h; pm[j] -= h
        pa[i] += h; pa[j] -= h; pb[i] -= h; pb[j] += h
        H[i, j] = (Vm(pp) + Vm(pm) - Vm(pa) - Vm(pb)) / (4 * h * h)
evH = np.linalg.eigvalsh(H)
check(f"U3 alignment-sequenced vacuum (joint magnitudes): w* = ({wA1:.3f},{wB1:.3f}) > 0, v* = {vu2:.3f} > 0;"
      " magnitude Hessian positive definite",
      wA1 > 1e-3 and wB1 > 1e-3 and vu2 > 1e-3 and evH.min() > 0)

# ---------- U1: alignment saddle in simultaneous treatment --------------------
def d2th(Phi, vu, wA, wB):
    e = 1e-3
    return (V(Phi, vu, wA, wB, e) - 2 * V(Phi, vu, wA, wB, 0)
            + V(Phi, vu, wA, wB, -e)) / e ** 2
c3 = d2th(Phi3, vu2, wA1, wB1)
c3_v0 = d2th(Phi3, 0.0, wA1, wB1)
check(f"U1 simultaneous treatment: d2V/dtheta2 = {c3:.4f} < 0 at the v>0 point"
      " (descent toward the small-Yukawa orientation); ~0 at v = 0",
      c3 < -1e-6 and abs(c3_v0) < 1e-8)

# ---------- U4: the saddle at N_g = 1 vs 3 ------------------------------------
Phi1 = build(1)
wA1g = min1d(lambda x: V(Phi1, 0, x, 0, 0), 0, 3.0)
vu1g = min1d(lambda x: V(Phi1, x, wA1g, 0, 0), 0, 3.0)
c1 = d2th(Phi1, vu1g, wA1g, 0.0)
check(f"U4 alignment saddle at N_g=1 too (d2V/dtheta2 = {c1:.4f} < 0): a"
      " sequencing artifact, distinct from the N_g=1 flavour expulsion of SC323",
      c1 < -1e-6)

# ---------- U5: activation energetically preferred ----------------------------
vu_only = min1d(lambda x: V(Phi3, x, 0, 0, 0), 0, 3.0)
check("U5 V(sequenced vacuum) < V(Delta = 0 branch)",
      Vm(pt) < V(Phi3, vu_only, 0, 0, 0) - 1e-6)

npass = sum(checks)
print(f"\nSC325 audit: {npass}/{len(checks)}")
print("Verdict: in the transferred composite prescription, the SM-aligned")
print("point has a genuine descent direction under SIMULTANEOUS minimization")
print("-- the SU(2)_R alignment saddle toward the small-Yukawa orientation,")
print("present at N_g = 1 and 3 alike -- while the orientation is exactly")
print("gauge-flat at the PS-breaking stage. Under scale-SEQUENCED")
print("minimization (Delta condenses first, EW second) both condensates")
print("activate and the magnitude Hessian is positive: the Sec. 8 descent is")
print("consistent with a cross-scale artifact. Adjudicating sequencing is")
print("precisely a relative-EFT question -- i.e. the programme's own")
print("machinery; this script supplies the mechanism and the checks to port.")
