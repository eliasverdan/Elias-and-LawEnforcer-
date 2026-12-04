"""Core: 80-field tree potential with one independent exchange coupling per PS channel of P = M^dag M.

Weyl basis psi = (L, R^c), L = (4,2,1) index (a,w), R^c = (4bar,1,2) index (a,r); 16 = 8 + 8.
M = [[0, O], [O^T, Y]], O = Phi (x) 1_4 (bidoublet (1,2,2)), Y symmetric 8x8 (Delta_R (10,1,3) + S (6,1,1)).
V4 = sum_r (b - c_r) |Pi_r P|^2_HS, sum_r Pi_r = 1 (orthogonal). Spectral quartic: c_r = 0 -> b |P|^2.
Channels (11): LL: L15 (15,1,1), L3 (1,3,1), L153 (15,3,1); RR: R15 (15,1,1), R3 (1,1,3), R153 (15,1,3);
LR: X6 (6,2,2), X10 (10,2,2); singlets: Sm (Tr P_LL - Tr P_RR), Sp (Tr P, total u(1)).
Uniform su(16) exchange (record SU16): c_r = kappa*b for all r except Sp (c_Sp = 0).
"""
import numpy as np

CH = ['L15', 'L3', 'L153', 'R15', 'R3', 'R153', 'X6', 'X10', 'Sm', 'Sp']
# note: 10 channel labels; the LL and RR (1,1,1) are carried by Sm and Sp.
b = 1.0

# ---- basis of the 80 real fields
def _basis():
    B = []
    # Y symmetric: entries (i<=j), real and imaginary
    for i in range(8):
        for j in range(i, 8):
            for ph in (1.0, 1j):
                Y = np.zeros((8, 8), complex)
                s = 1.0 if i == j else 1/np.sqrt(2)
                Y[i, j] += ph*s; Y[j, i] += ph*s if i != j else 0
                M = np.zeros((16, 16), complex); M[8:, 8:] = Y
                B.append(M)
    for w in range(2):
        for r in range(2):
            for ph in (1.0, 1j):
                F = np.zeros((2, 2), complex); F[w, r] = ph
                # index (a,w) -> 2a+w ; (a,r) -> 2a+r
                O = np.kron(np.eye(4), F)
                M = np.zeros((16, 16), complex); M[:8, 8:] = O; M[8:, :8] = O.T
                B.append(M)
    return np.array(B)
BAS = _basis()
NH, NF = 72, 8
# normalise Phi so that one unit of Phi coordinate has |M|^2_HS = 1 like H (|O|^2 counted twice -> 2*4 = 8)
BAS[NH:] /= np.sqrt(8.0)

def idx(a, s):  # colour a in 0..3, su2 index s in 0..1
    return 2*a + s

def _split8(X):
    """orthogonal pieces of an 8x8 matrix on C4 (x) C2 (index 2a+s): (1),(15,1),(1,3),(15,3)."""
    T = X.reshape(4, 2, 4, 2)
    A = np.einsum('asbs->ab', T)          # Tr_2 -> 4x4
    Bm = np.einsum('asat->st', T)         # Tr_4 -> 2x2
    tr = np.trace(A)
    p1 = tr/8*np.eye(8)
    p15 = np.kron(A - tr/4*np.eye(4), np.eye(2))/2
    p3 = np.kron(np.eye(4), Bm - tr/2*np.eye(2))/4
    p153 = X - p1 - p15 - p3
    return p1, p15, p3, p153

def Wmap(P, w):
    """W(P) = sum_r w_r Pi_r(P); w dict over CH."""
    LL, RR, LR = P[:8, :8], P[8:, 8:], P[:8, 8:]
    l1, l15, l3, l153 = _split8(LL)
    r1, r15, r3, r153 = _split8(RR)
    T = LR.reshape(4, 2, 4, 2)
    sym = (T + T.transpose(2, 1, 0, 3))/2
    asym = T - sym
    sL, sR = np.trace(LL).real, np.trace(RR).real
    sp, sm = (sL + sR)/16, (sL - sR)/16   # Pi_Sp = sp*1_16 ; Pi_Sm = sm*diag(1,-1)
    W = np.zeros((16, 16), complex)
    W[:8, :8] = w['L15']*l15 + w['L3']*l3 + w['L153']*l153 + (w['Sp']*sp + w['Sm']*sm)*np.eye(8)
    W[8:, 8:] = w['R15']*r15 + w['R3']*r3 + w['R153']*r153 + (w['Sp']*sp - w['Sm']*sm)*np.eye(8)
    xlr = w['X10']*sym.reshape(8, 8) + w['X6']*asym.reshape(8, 8)
    W[:8, 8:] = xlr; W[8:, :8] = xlr.conj().T
    return W

def weights(c):
    return {k: b - c.get(k, 0.0) for k in CH}

def Mof(x):
    return np.tensordot(x, BAS, 1)

def V4(x, w):
    M = Mof(x); P = M.conj().T @ M
    return np.real(np.vdot(P, Wmap(P, w)))

def V4grad(x, w):
    M = Mof(x); P = M.conj().T @ M
    W = Wmap(P, w)
    v = np.real(np.vdot(P, W))
    G = M @ W            # dV = 4 Re Tr(W M^dag dM) = 4 Re sum conj(G)_{ij} dM_ij
    g = 4*np.real(np.einsum('ij,kij->k', G.conj(), BAS))
    return v, g

# ---- special directions
def xD5():
    x = np.zeros(80)
    i = idx(3, 0)                 # colour 4 (lepton), r = 1 (nu_R)
    # find basis vector Y[i,i] real
    k = 0
    for a in range(8):
        for bb in range(a, 8):
            if a == i and bb == i:
                x[k] = 1.0
            k += 2
    return x

def xPhi(w_, r_):
    x = np.zeros(80); x[NH + 4*w_ + 2*r_] = 1.0; return x

XU = xPhi(0, 0)   # up-type neutral (nu_L nu_R, u u)
XD = xPhi(1, 1)   # down-type neutral

def coeffs(w):
    """Q = V4(D5), d_u = V4(phi_u), K_u, K_d portals: V4(h e_D5 + p e_u) = Q h^4 + K h^2 p^2 + d p^4."""
    h = xD5()
    Q = V4(h, w)
    out = {'Q': Q}
    for nm, e in (('u', XU), ('d', XD)):
        d = V4(e, w)
        K = V4(h + e, w) - Q - d
        out['K'+nm] = K; out['d'+nm] = d
    return out
