"""
Auditor F, F3 follow-up: normalisation of the one-loop Str M^4 pieces that use the boundary data
lambda = 8 g^2 rho (scalar), 64 g^4 rho (fermion), vector masses from the canonical kinetic term.
Field: H_c in Sym^2(C^8) with kinetic tr(dH_c^dag dH_c) (coefficient ONE: this is what
kappa_c^2 = 4 pi^2/(f0 a) gives, see F2_F3_boundary.py), potential V = lam tr[(H_c^dag H_c)^2].
Real coordinates x = (Re H_ij, Im H_ij), i <= j.  Kinetic = sum_ij W_ij xdot^2 with W = 1 (i=j), 2 (i<j),
i.e. L = (1/2) xdot^T (2W) xdot - V  =>  M_S^2 = (2W)^-1 Hess V.
Using W^-1 Hess V instead (kinetic (1/2) tr dH^dag dH) doubles every mass^2.
Record (RESULTS_2026-09-22_independent_audit.md C2): tr[(G^-1 Hess)^2] = lam^2 (96 z^4 - 336 z^2 d + 336 d^2)
with "Frobenius metric weights 1 diagonal, 2 off-diagonal".
Also recomputes the vector polynomial (record 3 tr M_V^4 = 99 z^4 - 264 z^2 d + 192 d^2 at g=1) and the
fermion polynomial (-2 z^4 + 8 z^2 d - 8 d^2).
"""
import numpy as np
from itertools import combinations_with_replacement
OUT = []
def rep(s): print(s); OUT.append(s)
n = 8
pairs = [(i, j) for i in range(n) for j in range(i, n)]
NR = 2*len(pairs)   # 72
def H_from_x(x):
    H = np.zeros((n, n), dtype=complex)
    for k, (i, j) in enumerate(pairs):
        v = x[2*k] + 1j*x[2*k+1]
        H[i, j] = v; H[j, i] = v
    return H
def x_from_H(H):
    x = np.zeros(NR)
    for k, (i, j) in enumerate(pairs):
        x[2*k] = H[i, j].real; x[2*k+1] = H[i, j].imag
    return x
W = np.array([1.0 if i == j else 2.0 for (i, j) in pairs for _ in range(2)])
# check kinetic: tr(dH^dag dH) = sum W x^2
xx = np.random.default_rng(1).normal(size=NR)
Hx = H_from_x(xx)
assert abs(np.trace(Hx.conj().T @ Hx).real - np.sum(W*xx**2)) < 1e-10
def V(x, lam=1.0):
    H = H_from_x(x); A = H.conj().T @ H
    return lam*np.trace(A @ A).real
def hess_quartic(x):
    # exact Hessian of a homogeneous quartic polynomial via polarisation (finite differences exact up to rounding)
    h = 1e-3
    Hs = np.zeros((NR, NR))
    E = np.eye(NR)
    f0 = V(x)
    for a in range(NR):
        for b in range(a, NR):
            # five-point mixed derivative exact for quartics: use central differences with two step sizes (Richardson)
            def d2(hh):
                return (V(x+hh*E[a]+hh*E[b]) - V(x+hh*E[a]-hh*E[b]) - V(x-hh*E[a]+hh*E[b]) + V(x-hh*E[a]-hh*E[b]))/(4*hh*hh)
            val = (4*d2(h/2) - d2(h))/3
            Hs[a, b] = Hs[b, a] = val
    return Hs
def cone_H(x, y):
    # X = x e_4 e_0^T + y e_1 e_1^T  (colour index 3 = lepton, weak index 0/1), H_{Ia,Jb} = X_{Ja} X_{Ib}
    X = np.zeros((4, 2)); X[3, 0] = x; X[0, 1] = y
    H = np.zeros((8, 8), dtype=complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    H[2*I+a, 2*J+b] = X[J, a]*X[I, b]
    return H
shapes = [(1.0, 0.0), (1.0, 0.5), (1.0, 1.0), (0.8, 0.3), (1.2, 0.9), (0.6, 0.6)]
rows_correct = []; rows_W = []; zd = []
for (xv, yv) in shapes:
    H = cone_H(xv, yv); x = x_from_H(H)
    Hs = hess_quartic(x)
    M2c = Hs/(2*W)[:, None]          # (2W)^-1 Hess
    M2w = Hs/W[:, None]              # W^-1 Hess
    z = xv**2 + yv**2; d = xv**2*yv**2
    zd.append((z, d)); rows_correct.append(np.trace(M2c@M2c)); rows_W.append(np.trace(M2w@M2w))
A = np.array([[z**4, z**2*d, d**2] for z, d in zd])
cc, *_ = np.linalg.lstsq(A, np.array(rows_correct), rcond=None)
cw, *_ = np.linalg.lstsq(A, np.array(rows_W), rcond=None)
res_c = np.max(np.abs(A@cc - rows_correct)); res_w = np.max(np.abs(A@cw - rows_W))
rep(f"scalar tr(M_S^4)/lam^2 with kinetic tr(dH^dag dH) [M^2 = (2W)^-1 Hess]: (z^4, z^2 d, d^2) = {np.round(cc, 6)}  (fit residual {res_c:.1e})")
rep(f"scalar tr(M_S^4)/lam^2 with M^2 = W^-1 Hess [kinetic (1/2) tr dH^dag dH]:  (z^4, z^2 d, d^2) = {np.round(cw, 6)}  (fit residual {res_w:.1e})")
rep("record C2: (96, -336, 336)")
# rank-one spectrum of M_S^2 (correct normalisation), unit H = e e^T
H1 = cone_H(1.0, 0.0); ev = np.linalg.eigvals(hess_quartic(x_from_H(H1))/(2*W)[:, None]).real
vals, cnts = np.unique(np.round(ev, 6), return_counts=True)
rep(f"unit rank-one scalar mass^2 spectrum (lam = 1, kinetic tr dH^dag dH): {dict(zip(vals, cnts))}")
# direct check on the nu_R entry: V = lam |w|^4 for H = w e e^T; canonical complex w with |dw|^2: m^2 of radial = d2V/dw dwbar ...
# For complex w with kinetic |dw|^2 and V = lam |w|^4: at |w| = 1 radial mass^2 = 4 lam? V = lam (r^2)^2 with w = r/sqrt2 canonical real r?
# |w|^4 = r^4/4 -> V = lam r^4/4 -> V'' = 3 lam r^2 = 6 lam |w|^2 = 6 lam at |w| = 1. (Goldstone: V'/r = lam r^2 = 2 lam)
rep("expected for the nu_R entry alone at |w| = 1: radial 6 lam, phase 2 lam (single complex field, kinetic |dw|^2)")

# vector loop: M_V^2_ab = 2 g_a g_b Re tr[(T_a H + H T_a^T)^dag (T_b H + H T_b^T)], g = 1
def gens(n):
    G = []
    for i in range(n):
        for j in range(i+1, n):
            E = np.zeros((n, n), complex); E[i, j] = 1; E[j, i] = 1; G.append(E/2)
            E = np.zeros((n, n), complex); E[i, j] = -1j; E[j, i] = 1j; G.append(E/2)
    for k in range(1, n):
        dd = np.zeros(n); dd[:k] = 1; dd[k] = -k
        G.append(np.diag(dd/np.sqrt(2*k*(k+1))).astype(complex))
    return G
T8 = [np.kron(t, np.eye(2)) for t in gens(4)] + [np.kron(np.eye(4), t) for t in gens(2)]
def MV2(H):
    K = [t@H + H@t.T for t in T8]
    return np.array([[2*np.trace(a.conj().T@b).real for b in K] for a in K])
rowsV = []
for (xv, yv) in shapes:
    M = MV2(cone_H(xv, yv)); rowsV.append(3*np.trace(M@M))
cv, *_ = np.linalg.lstsq(A, np.array(rowsV), rcond=None)
rep(f"vector 3 tr M_V^4 (g = 1): (z^4, z^2 d, d^2) = {np.round(cv, 6)}   record: (99, -264, 192)")
rowsF = []
for (xv, yv) in shapes:
    H = cone_H(xv, yv); B = H.conj().T@H; rowsF.append(-2*np.trace(B@B).real)
cf, *_ = np.linalg.lstsq(A, np.array(rowsF), rcond=None)
rep(f"fermion -2 tr (H^dag H)^2: (z^4, z^2 d, d^2) = {np.round(cf, 6)}   record: (-2, 8, -8)")
# combined shape coefficient b_tot (record): B_V + 64 rho B_F + 64 rho^2 B_S  (lam = 8 g^2 rho -> lam^2 = 64 g^4 rho^2)
for BS, lab in ((cc[1], "kinetic tr dH^dag dH (mine)"), (cw[1], "record's convention")):
    for r in (1.0, 0.5, 1/3):
        bt = cv[1] + 64*r*cf[1] + 64*r*r*BS
        rep(f"   b_tot(rho={r:.3f}) with B_S from {lab}: {bt:.1f}")
# eta/alpha normalised criterion B_eta + 4 B_alpha for the linear field (record +3204 per g^4 at the stated normalisation)
for BS, BA, lab in ((cc[1], cc[0], "mine"), (cw[1], cw[0], "record conv")):
    rep(f"   linear-field B_eta + 4 B_alpha style combination (vector+fermion+scalar at rho=1, per g^4): "
        f"{(cv[1] + 64*cf[1] + 64*BS) + 4*(cv[0] + 64*cf[0] + 64*BA):.1f}  [{lab}]")
with open(__file__.replace('.py', '_output.txt'), 'w') as fh:
    fh.write("\n".join(OUT) + "\n")
