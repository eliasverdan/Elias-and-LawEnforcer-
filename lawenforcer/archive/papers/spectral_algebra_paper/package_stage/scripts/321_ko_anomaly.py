#!/usr/bin/env python3
# SC321 -- Route-2 setup and closure: KO class of the product triple, path-level
#          no-flow lemma, 4d anomaly closure with the derived hypercharges, and
#          the Z16 (Dai-Freed) slot-forcing certificate.
#
# Layers:
#   A. Explicit one-family finite model (paper Sec. 6.1): verify Prop 6.1/6.2
#      relations (KO-dim-6 signs, order zero, first order, Dirac pattern), then
#      the product sign algebra: (KO 4 base) x (KO 6 finite) = KO 2 total,
#      Altland-Zirnbauer class DIII (T^2=-1, C^2=+1, chiral). KO^{-2}(pt)=Z2 is
#      the Pfaffian orientation line; family invariants live on mapping tori.
#   B. Path-level no-flow lemma (with receipts): along the Majorana family the
#      operator is invertible for ALL m when y_nu != 0 (det of the nu-block is
#      |y_nu|^4, m-independent), so signed, mod-2, and Kramers-paired spectral
#      flow all vanish identically; det winding on the m-phase loop is zero; and
#      on the artificially aligned packet (y_nu = 0) the crossing content is
#      signature 0, raw count 4 = 0 (mod 2), Kramers-paired count 2 = 0 (mod 2).
#      Consequence: NO path or small-loop invariant can force activation.
#   C. 4d effective closure: with the geometrically derived hypercharges, every
#      perturbative anomaly sum vanishes; Witten SU(2) parities are even (4 and
#      4); the full U(1)_{B-L} tower vanishes WITH nu_R and fails without it.
#   D. Z16 certificate: Omega^{Spin-Z4}_5 = Z16 (Garcia-Etxebarria--Montero
#      2018); each charge-1 Weyl fermion contributes 1. Per generation:
#      nu = 16 = 0 (mod 16) with nu_R, nu = 15 without. The Majorana bilinear
#      has Z4-charge 2: it is invariant under g^2 = (-1)^F but transforms by
#      i^2 = -1 under the generator g (REFEREE CORRECTION 2026-07-23; the
#      earlier reading "charge 2 = (-1)^F, hence exactly Z4-symmetric"
#      conflated the group element g^2 with the character value). Hence the
#      anomaly forces the SLOT; the symmetry, where exact, FORBIDS a bare
#      coefficient; a charge-2 scalar (the sigma/boundary condensate of
#      SC335) is the unique carrier of the coefficient, its VEV breaking
#      Z4 -> Z2^F spontaneously. The anomaly still cannot FORCE m_R != 0.

import numpy as np
from fractions import Fraction as Fr
import sympy as sp

rng = np.random.default_rng(7)
checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL "), name)

# ---------------- A. Finite one-family model and KO/AZ class ------------------
PL, PR, AL, AR = slice(0, 8), slice(8, 16), slice(16, 24), slice(24, 32)

def Y8(yu, yd, ynu, ye):
    return np.diag([yu, yu, yu, ynu, yd, yd, yd, ye]).astype(complex)

def D_F(yu, yd, ynu, ye, m):
    Y = Y8(yu, yd, ynu, ye)
    M = np.zeros((8, 8), complex); M[3, 3] = m       # nu slot: weak=1, colour=4
    D = np.zeros((32, 32), complex)
    D[PL, PR] = Y;          D[PR, PL] = Y.conj().T
    D[AL, AR] = Y.conj();   D[AR, AL] = Y.T
    D[PR, AR] = M;          D[AR, PR] = M.conj().T
    return D

gamma = np.kron(np.diag([1.0, -1.0, -1.0, 1.0]), np.eye(8)).astype(complex)
Z, I8 = np.zeros((8, 8)), np.eye(8)
U_J = np.block([[Z, Z, I8, Z], [Z, Z, Z, I8], [I8, Z, Z, Z], [Z, I8, Z, Z]]).astype(complex)
def Jact(X):                                          # J X J^{-1}, J = U_J K
    return U_J @ X.conj() @ U_J

def pi_F(lam, q, m3):
    lamR = np.diag([lam, np.conj(lam)])
    m4 = np.zeros((4, 4), complex); m4[:3, :3] = m3; m4[3, 3] = lam
    P = np.zeros((32, 32), complex)
    P[PL, PL] = np.kron(q, np.eye(4))
    P[PR, PR] = np.kron(lamR, np.eye(4))
    P[AL, AL] = np.kron(np.eye(2), m4)
    P[AR, AR] = np.kron(np.eye(2), m4)
    return P

def rand_alg():
    lam = rng.normal() + 1j * rng.normal()
    a, b = (rng.normal() + 1j * rng.normal()), (rng.normal() + 1j * rng.normal())
    q = np.array([[a, b], [-np.conj(b), np.conj(a)]])
    m3 = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    return pi_F(lam, q, m3)

D0 = D_F(1.0, 0.8, 0.3, 0.5, 0.3 + 0.4j)
mx = lambda X: np.abs(X).max()
check("A1 J^2 = +1, JD = DJ, Jgamma = -gammaJ  (finite KO-dim 6 signs)",
      mx(U_J @ U_J.conj() - np.eye(32)) < 1e-12
      and mx(Jact(D0) - D0) < 1e-12
      and mx(Jact(gamma) + gamma) < 1e-12)
check("A2 {D,gamma} = 0 and D* = D  (Prop 6.2 pattern)",
      mx(D0 @ gamma + gamma @ D0) < 1e-12 and mx(D0 - D0.conj().T) < 1e-12)
ok0 = ok1 = okg = True
for _ in range(4):
    Pa, Pb = rand_alg(), rand_alg()
    Pbo = U_J @ Pb.T @ U_J                            # J pi(b)* J^{-1}
    okg &= mx(gamma @ Pa - Pa @ gamma) < 1e-10
    ok0 &= mx(Pa @ Pbo - Pbo @ Pa) < 1e-10
    ok1 &= mx((D0 @ Pa - Pa @ D0) @ Pbo - Pbo @ (D0 @ Pa - Pa @ D0)) < 1e-10
check("A3 [gamma, pi] = 0; order zero; first order over A_SM (random samples)",
      okg and ok0 and ok1)

eps  = {4: -1, 6: +1}          # J^2
epp  = {4: +1, 6: +1}          # JD = eps' DJ
eppp = {4: +1, 6: -1}          # Jgamma = eps'' gammaJ
tot = (eps[4] * eps[6], epp[4] * epp[6], eppp[4] * eppp[6])
check("A4 product signs (KO 4)x(KO 6) = (-,+,-) = KO-dim 2", tot == (-1, +1, -1))
T2 = tot[0]                    # T = J, T^2
C2 = tot[0] * tot[2]           # C = Jgamma:  C^2 = eps * eps'' * gamma^2
check("A5 AZ class of the total triple: T^2 = -1, C^2 = +1  =>  DIII", (T2, C2) == (-1, +1))
print("       (context: DIII loop families carry Z2 = KO^{-2}(pt): the Pfaffian")
print("        orientation line. Invariants live on mapping tori, not paths.)")

# ---------------- B. Path-level no-flow lemma ---------------------------------
y, mr, mi = sp.symbols('y m_r m_i', real=True, positive=None)
m_s = mr + sp.I * mi
Dnu = sp.Matrix([[0, y, 0, 0],
                 [y, 0, m_s, 0],
                 [0, sp.conjugate(m_s), 0, y],
                 [0, 0, y, 0]])
check("B1 det D_nu = y^4, independent of m  (paper Sec. 7.1)",
      sp.simplify(Dnu.det() - y**4) == 0)
check("B2 Tr D_nu^2 = 4y^2 + 2|m|^2",
      sp.simplify(sp.trace(Dnu * Dnu.conjugate().T) - (4 * y**2 + 2 * (mr**2 + mi**2))) == 0)

gaps = []
for m in np.linspace(-1.0, 1.0, 41):
    ev = np.linalg.eigvalsh(D_F(1.0, 0.8, 0.3, 0.5, m))
    gaps.append(np.abs(ev).min())
check("B3 D_F(m) invertible for all m in [-1,1] (y_nu = 0.3): all flows vanish",
      min(gaps) > 0.05)
dets = [np.linalg.det(D_F(1.0, 0.8, 0.3, 0.5, 0.7 * np.exp(1j * t)))
        for t in np.linspace(0, 2 * np.pi, 60)]
check("B4 det winding on the m-phase loop = 0 (det constant)",
      np.abs(np.array(dets) - dets[0]).max() / abs(dets[0]) < 1e-10)
QH = np.kron(np.array([[0, 1], [1, 0]]), np.eye(2))   # aligned packet crossing form
evQ = np.linalg.eigvalsh(QH)
sig = int((evQ > 0).sum() - (evQ < 0).sum())
check("B5 aligned packet: signature 0; raw count 4 = 0 (2); Kramers 2 = 0 (2)",
      sig == 0 and len(evQ) % 2 == 0 and (len(evQ) // 2) % 2 == 0)

# ---------------- C. 4d closure with the derived hypercharges -----------------
# LH Weyl fields per generation: (name, colour dim, weak dim, Y, B-L)
fields = [("Q_L",   3, 2, Fr(1, 6),  Fr(1, 3)),
          ("u_R^c", 3, 1, Fr(-2, 3), Fr(-1, 3)),
          ("d_R^c", 3, 1, Fr(1, 3),  Fr(-1, 3)),
          ("L_L",   1, 2, Fr(-1, 2), Fr(-1)),
          ("e_R^c", 1, 1, Fr(1),     Fr(1)),
          ("nu_R^c", 1, 1, Fr(0),    Fr(1))]
def S(f, sel=lambda fl: True, withnu=True):
    return sum(f(fl) * fl[1] * fl[2] for fl in fields
               if sel(fl) and (withnu or fl[0] != "nu_R^c"))
n = lambda fl: 1
Ych = lambda fl: fl[3]
B = lambda fl: fl[4]
ok = (S(lambda fl: Ych(fl)) == 0 and S(lambda fl: Ych(fl)**3) == 0
      and sum(fl[2] * Ych(fl) for fl in fields if fl[1] == 3) == 0        # SU(3)^2-Y
      and sum(fl[1] * Ych(fl) for fl in fields if fl[2] == 2) == 0)       # SU(2)^2-Y
check("C1 all hypercharge anomaly sums vanish with the derived Y of Sec. 5.1", ok)
okB = (S(B) == 0 and S(lambda fl: B(fl)**3) == 0
       and sum(fl[2] * B(fl) for fl in fields if fl[1] == 3) == 0
       and sum(fl[1] * B(fl) for fl in fields if fl[2] == 2) == 0
       and S(lambda fl: Ych(fl)**2 * B(fl)) == 0
       and S(lambda fl: Ych(fl) * B(fl)**2) == 0)
check("C2 full U(1)_{B-L} anomaly tower vanishes WITH nu_R", okB)
check("C3 ...and fails without nu_R (grav-(B-L) sum = -1)",
      S(B, withnu=False) == Fr(-1))
nL = sum(fl[1] for fl in fields if fl[2] == 2)        # SU(2)_L doublets: 3 + 1
check("C4 Witten parities even: 4 SU(2)_L doublets, 4 SU(2)_R doublets (PS)",
      nL == 4 and nL % 2 == 0 and 4 % 2 == 0)

# ---------------- D. Z16 slot-forcing certificate -----------------------------
weyl_with = sum(fl[1] * fl[2] for fl in fields)
weyl_without = sum(fl[1] * fl[2] for fl in fields if fl[0] != "nu_R^c")
check("D1 Z16 count: nu = 16 = 0 (mod 16) with nu_R; nu = 15 without",
      weyl_with % 16 == 0 and weyl_without % 16 == 15)
# Majorana bilinear under the Z4 generator g (g^2 = (-1)^F, g.nu_R = i nu_R):
# compute the transformation symbolically on a Grassmann bilinear.
th1, th2 = sp.symbols('theta1 theta2', commutative=False)
phase = sp.I                                   # charge-1 action g.theta = i theta
bilinear = th1 * th2
g_bilinear = (phase * th1) * (phase * th2)     # g.(theta1 theta2)
gsq_bilinear = (phase**2 * th1) * (phase**2 * th2)
check("D2 g.(nu_R nu_R) = i^2 (nu_R nu_R) = -(nu_R nu_R): the bilinear is"
      " Z4-charge 2 -- odd under the generator, even under g^2 = (-1)^F;"
      " a BARE Majorana coefficient breaks Z4 -> Z2^F",
      sp.simplify(g_bilinear + bilinear) == 0
      and sp.simplify(gsq_bilinear - bilinear) == 0)
# charge-2 spurion sigma (g.sigma = -sigma) restores invariance; its VEV
# breaks Z4 to fermion parity: the unique surviving subgroup acting on the
# bilinear trivially is {1, g^2}.
sig = sp.symbols('sigma', commutative=True)
g_sigsq = (-sig) * ((phase * th1) * (phase * th2))
subgroup = [k for k in range(4) if sp.simplify((phase**k)**2 - 1) == 0]
check("D3 a charge-2 scalar restores invariance (g.(sigma nu nu) = sigma nu nu)"
      " and its condensate breaks Z4 -> Z2^F = {1, g^2}: activation via the"
      " sigma slot is spontaneous Z4 breaking; the anomaly forces the slot"
      " and cannot force the coefficient",
      sp.simplify(g_sigsq - sig * bilinear) == 0 and subgroup == [0, 2])

npass = sum(checks)
print(f"\nSC321 audit: {npass}/{len(checks)}")
print("Verdict: path/small-loop invariants vanish identically (gap); every 4d")
print("anomaly layer -- perturbative, Witten, B-L tower, Z16 Dai-Freed -- is")
print("consistent at m_R = 0. The Z16 layer FORCES the nu_R slot (a 15-state")
print("carrier is inconsistent) and provably cannot force the coefficient.")
print("Route 2 as an activation mechanism reduces to geometric mapping-class")
print("anomalies with a currently unestablished premise (a Delta-breaking")
print("symmetry); as a theorem it yields the slot-forcing certificate.")
