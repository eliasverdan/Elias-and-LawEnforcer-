"""Referee check of GL-C item 1 (two-loop quartic beta functions) on a SECOND known model: the Z2-symmetric
two-Higgs-doublet model, SU(3) x SU(2) x U(1), two scalar doublets, five quartics, type I and type II Yukawas
(y_t, y_b; y_tau = 0). Reference: Chowdhury and Eberhardt, arXiv:1503.08216, appendix (computed there with PyR@TE;
potential V = 1/2 l1 (F1+F1)^2 + 1/2 l2 (F2+F2)^2 + l3 (F1+F1)(F2+F2) + l4 (F1+F2)(F2+F1) + 1/2 l5 [(F1+F2)^2 + h.c.],
g1 = g' in SM normalisation; Yukawa: Y_t Q F2~ t, Y_b Q F_k b).

Three comparisons, each at random coupling points:
 (A) the referee's own index-form implementation of LWX (ref_lwx_index.py) against the published 2HDM betas;
 (B) GL-C's functional implementation (glc/twoloop.py, imported read-only) against the published 2HDM betas;
 (C) (A) against (B) term by term at random points with a random symmetric quartic tensor and random symmetric
     (non-invariant) Yukawa tensors (an algebraic identity test of GL-C's functional reduction, every term).
Usage: python ref_2hdm.py > ref_2hdm_run1_output.txt"""
import sys, math, itertools, pathlib, time
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
GLC = HERE.parents[1] / 'glc'
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(GLC))
import ref_lwx_index as R
import twoloop as TL          # GL-C's code, read-only

rng = np.random.default_rng(611)
t0 = time.time()
K16 = 16 * math.pi ** 2
# ------------------------------------------------------------------ gauge structure
s2 = [np.array([[0, 1], [1, 0]], complex) / 2, np.array([[0, -1j], [1j, 0]]) / 2, np.array([[1, 0], [0, -1]], complex) / 2]
g3s = R.su_gens(3)
NA = 8 + 3 + 1
factor = np.array(['su3'] * 8 + ['su2'] * 3 + ['u1'])
# scalars: phi = (x1(2), y1(2), x2(2), y2(2)); F_k = (x_k + i y_k)/sqrt2, Y = 1/2
n = 8
def emb(tk, k):
    T = np.zeros((n, n)); o = 4 * k
    T[o:o + 4, o:o + 4] = tk
    return T
t_s = []
for A in range(8):
    t_s.append(np.zeros((n, n)))
for T in s2:
    t_s.append(emb(R.real_gen(T), 0) + emb(R.real_gen(T), 1))
t_s.append(emb(R.real_gen(0.5 * np.eye(2)), 0) + emb(R.real_gen(0.5 * np.eye(2)), 1))
t_s = np.array(t_s)
theta = -1j * t_s
# fermions per family (Weyl, LH): Q (3,2)_1/6 [6, index 2i+al], u^c [3], d^c [3], L [2], e^c [1]
nf1 = 15
sl = dict(Q=slice(0, 6), u=slice(6, 9), d=slice(9, 12), L=slice(12, 14), e=slice(14, 15))
def blk(parts):
    G = np.zeros((nf1, nf1), complex)
    for k_, m_ in parts.items():
        G[sl[k_], sl[k_]] = m_
    return G
I2 = np.eye(2); I3 = np.eye(3)
tF1 = [blk(dict(Q=np.kron(T, I2), u=-T.conj(), d=-T.conj())) for T in g3s]
tF1 += [blk(dict(Q=np.kron(I3, T), L=T)) for T in s2]
tF1 += [blk(dict(Q=np.eye(6) / 6, u=-2 / 3 * I3, d=1 / 3 * I3, L=-0.5 * I2, e=np.eye(1)))]
tF1 = np.array(tF1)
nf = 3 * nf1
tF3 = np.zeros((NA, nf, nf), complex)
for fam in range(3):
    tF3[:, fam * nf1:(fam + 1) * nf1, fam * nf1:(fam + 1) * nf1] = tF1
C2G = {'su3': 3.0, 'su2': 2.0, 'u1': 0.0}
M_ref = R.Model(theta, tF3, factor, C2G)
print('referee model: S2S', M_ref.S2S, 'S2F', M_ref.S2F)

# Yukawas (family 3 only). Mass matrix M(phi) = sum_a Y^a phi_a, L = -1/2 psi M psi + h.c.
def yuk(yt, yb, kb, ku=1):
    """up type: M[Q(i,al), u_i] = yt eps_{al be} F_ku^be; down type: M[Q(i,al), d_i] = yb conj(F_kb)_al"""
    Y = np.zeros((n, nf1, nf1), complex)
    eps = np.array([[0, 1], [-1, 0]])
    for a in range(n):
        e = np.zeros(n); e[a] = 1.0
        F = [(e[4 * k:4 * k + 2] + 1j * e[4 * k + 2:4 * k + 4]) / math.sqrt(2) for k in range(2)]
        for i in range(3):
            for al in range(2):
                vu = yt * sum(eps[al, be] * F[ku][be] for be in range(2))
                vd = yb * np.conj(F[kb][al])
                Y[a, 2 * i + al, 6 + i] += vu; Y[a, 6 + i, 2 * i + al] += vu
                Y[a, 2 * i + al, 9 + i] += vd; Y[a, 9 + i, 2 * i + al] += vd
    return Y
def Yall(Y1):
    Y = np.zeros((n, nf, nf), complex); Y[:, 2 * nf1:, 2 * nf1:] = Y1
    return Y
# gauge invariance of the Yukawas (LWX eq. 17): Y^b theta^A_ba + t^A* Y^a + Y^a t^A = 0
Ychk = yuk(0.9, 0.7, kb=0)
inv_err = 0.0
for A in range(NA):
    for a in range(n):
        Z = np.einsum('b,bij->ij', theta[A][:, a], Ychk) + tF1[A].conj() @ Ychk[a] + Ychk[a] @ tF1[A]
        inv_err = max(inv_err, np.abs(Z).max())
print(f'Yukawa gauge invariance (LWX eq. 17), type II structure: max residual {inv_err:.1e}')

# quartic tensor from the five couplings
def sym2(A_, B_):
    return R.sp(np.einsum('ab,cd->abcd', A_, B_))
P1 = np.zeros((n, n)); P1[0:4, 0:4] = np.eye(4)
P2 = np.zeros((n, n)); P2[4:8, 4:8] = np.eye(4)
Rm = np.zeros((n, n)); Jm = np.zeros((n, n))
for k in range(2):
    Rm[k, 4 + k] = Rm[4 + k, k] = 0.5; Rm[2 + k, 6 + k] = Rm[6 + k, 2 + k] = 0.5
    Jm[k, 6 + k] = Jm[6 + k, k] = 0.5; Jm[2 + k, 4 + k] = Jm[4 + k, 2 + k] = -0.5
S_P1, S_P2, S_P12, S_RR, S_JJ = sym2(P1, P1), sym2(P2, P2), sym2(P1, P2), sym2(Rm, Rm), sym2(Jm, Jm)
def lam_tensor(l):
    l1, l2, l3, l4, l5 = l
    return l1 / 8 * S_P1 + l2 / 8 * S_P2 + l3 / 4 * S_P12 + l4 / 4 * (S_RR + S_JJ) + l5 / 4 * (S_RR - S_JJ)
def invariants(phi):
    x1, y1, x2, y2 = phi[0:2], phi[2:4], phi[4:6], phi[6:8]
    F1 = (x1 + 1j * y1) / math.sqrt(2); F2 = (x2 + 1j * y2) / math.sqrt(2)
    a11 = np.vdot(F1, F1).real; a22 = np.vdot(F2, F2).real; a12 = np.vdot(F1, F2)
    return np.array([0.5 * a11 ** 2, 0.5 * a22 ** 2, a11 * a22, abs(a12) ** 2, (a12 ** 2).real])
# sanity: V from the tensor equals the potential
lt = rng.normal(size=5); ph = rng.normal(size=n)
vt = np.einsum('abcd,a,b,c,d->', lam_tensor(lt), ph, ph, ph, ph) / 24
print(f'potential check: tensor {vt:.12f} vs direct {lt @ invariants(ph):.12f}')
PH = rng.normal(size=(40, n)); INV = np.array([invariants(p) for p in PH])

def project(T):
    F = np.einsum('abcd,xa,xb,xc,xd->x', T, PH, PH, PH, PH) / 24
    c, *_ = np.linalg.lstsq(INV, F, rcond=None)
    res = np.linalg.norm(INV @ c - F) / max(np.linalg.norm(F), 1e-300)
    return c, res

# ------------------------------------------------------------------ published 2HDM betas (y_tau = 0)
def ce_one(l, g1, g2, Yt, Yb, typ):
    l1, l2, l3, l4, l5 = l
    b = np.array([3 / 4 * g1 ** 4 + 3 / 2 * g1 ** 2 * g2 ** 2 + 9 / 4 * g2 ** 4 - 3 * g1 ** 2 * l1 - 9 * g2 ** 2 * l1 + 12 * l1 ** 2 + 4 * l3 ** 2 + 4 * l3 * l4 + 2 * l4 ** 2 + 2 * l5 ** 2,
                  3 / 4 * g1 ** 4 + 3 / 2 * g1 ** 2 * g2 ** 2 + 9 / 4 * g2 ** 4 - 3 * g1 ** 2 * l2 - 9 * g2 ** 2 * l2 + 12 * l2 ** 2 + 4 * l3 ** 2 + 4 * l3 * l4 + 2 * l4 ** 2 + 2 * l5 ** 2,
                  3 / 4 * g1 ** 4 - 3 / 2 * g1 ** 2 * g2 ** 2 + 9 / 4 * g2 ** 4 - 3 * g1 ** 2 * l3 - 9 * g2 ** 2 * l3 + (l1 + l2) * (6 * l3 + 2 * l4) + 4 * l3 ** 2 + 2 * l4 ** 2 + 2 * l5 ** 2,
                  3 * g1 ** 2 * g2 ** 2 - (3 * g1 ** 2 + 9 * g2 ** 2) * l4 + 2 * l1 * l4 + 2 * l2 * l4 + 8 * l3 * l4 + 4 * l4 ** 2 + 8 * l5 ** 2,
                  (-3 * g1 ** 2 - 9 * g2 ** 2 + 2 * l1 + 2 * l2 + 8 * l3 + 12 * l4) * l5])
    T2, B2 = Yt ** 2, Yb ** 2
    if typ == 'I':
        f = np.array([0.0, -12 * B2 ** 2 - 12 * T2 ** 2 + (12 * B2 + 12 * T2) * l2, (6 * B2 + 6 * T2) * l3, (6 * B2 + 6 * T2) * l4, (6 * B2 + 6 * T2) * l5])
    else:
        f = np.array([-12 * B2 ** 2 + 12 * B2 * l1, -12 * T2 ** 2 + 12 * T2 * l2, -12 * B2 * T2 + (6 * B2 + 6 * T2) * l3,
                      12 * B2 * T2 + (6 * B2 + 6 * T2) * l4, (6 * B2 + 6 * T2) * l5])
    return b + f

def ce_two(l, g1, g2, g3, Yt, Yb, typ):
    l1, l2, l3, l4, l5 = l
    def nlo_b_l1(l1, l2):
        return (-131 / 8 * g1 ** 6 - 191 / 8 * g1 ** 4 * g2 ** 2 - 101 / 8 * g1 ** 2 * g2 ** 4 + 291 / 8 * g2 ** 6
                + g1 ** 4 * (217 / 8 * l1 + 5 * l3 + 5 / 2 * l4) + g1 ** 2 * g2 ** 2 * (39 / 4 * l1 + 5 * l4)
                + g2 ** 4 * (-51 / 8 * l1 + 15 * l3 + 15 / 2 * l4)
                + g1 ** 2 * (18 * l1 ** 2 + 8 * l3 ** 2 + 8 * l3 * l4 + 4 * l4 ** 2 - 2 * l5 ** 2)
                + g2 ** 2 * (54 * l1 ** 2 + 6 * (2 * l3 + l4) ** 2)
                - 78 * l1 ** 3 - l1 * (20 * l3 ** 2 + 20 * l3 * l4 + 12 * l4 ** 2 + 14 * l5 ** 2)
                - 16 * l3 ** 3 - 24 * l3 ** 2 * l4 - 32 * l3 * l4 ** 2 - 40 * l3 * l5 ** 2 - 12 * l4 ** 3 - 44 * l4 * l5 ** 2)
    b3 = (-131 / 8 * g1 ** 6 + 101 / 8 * g1 ** 4 * g2 ** 2 + 11 / 8 * g1 ** 2 * g2 ** 4 + 291 / 8 * g2 ** 6
          + g1 ** 4 * (15 / 4 * l1 + 15 / 4 * l2 + 197 / 8 * l3 + 5 / 2 * l4) - g1 ** 2 * g2 ** 2 * (5 / 2 * l1 + 5 / 2 * l2 - 11 / 4 * l3 + 3 * l4)
          + g2 ** 4 * (45 / 4 * l1 + 45 / 4 * l2 - 111 / 8 * l3 + 15 / 2 * l4)
          + g1 ** 2 * ((l1 + l2) * (12 * l3 + 4 * l4) + 2 * l3 ** 2 - 2 * l4 ** 2 + 4 * l5 ** 2)
          + g2 ** 2 * ((l1 + l2) * (36 * l3 + 18 * l4) + 6 * (l3 - l4) ** 2)
          - (l1 ** 2 + l2 ** 2) * (15 * l3 + 4 * l4) - (l1 + l2) * (36 * l3 ** 2 + 16 * l3 * l4 + 14 * l4 ** 2 + 18 * l5 ** 2)
          - 12 * l3 ** 3 - 4 * l3 ** 2 * l4 - 16 * l3 * l4 ** 2 - 18 * l3 * l5 ** 2 - 12 * l4 ** 3 - 44 * l4 * l5 ** 2)
    b4 = (-73 / 2 * g1 ** 4 * g2 ** 2 - 14 * g1 ** 2 * g2 ** 4 + 157 / 8 * g1 ** 4 * l4 + g1 ** 2 * g2 ** 2 * (5 * l1 + 5 * l2 + 2 * l3 + 51 / 4 * l4)
          - 231 / 8 * g2 ** 4 * l4 + g1 ** 2 * (4 * l1 * l4 + 4 * l2 * l4 + 4 * l3 * l4 + 8 * l4 ** 2 + 16 * l5 ** 2)
          + g2 ** 2 * (36 * l3 * l4 + 18 * l4 ** 2 + 54 * l5 ** 2) - (7 * l1 ** 2 + 7 * l2 ** 2) * l4
          - (l1 + l2) * (40 * l3 * l4 + 20 * l4 ** 2 + 24 * l5 ** 2) - 28 * l3 ** 2 * l4 - 28 * l3 * l4 ** 2 - 48 * l3 * l5 ** 2 - 26 * l4 * l5 ** 2)
    b5 = (157 / 8 * g1 ** 4 + 19 / 4 * g1 ** 2 * g2 ** 2 - 231 / 8 * g2 ** 4 - g1 ** 2 * (2 * l1 + 2 * l2 - 16 * l3 - 24 * l4)
          + g2 ** 2 * (36 * l3 + 72 * l4) - 7 * l1 ** 2 - 7 * l2 ** 2 - (l1 + l2) * (40 * l3 + 44 * l4)
          - 28 * l3 ** 2 - 76 * l3 * l4 - 32 * l4 ** 2 + 6 * l5 ** 2) * l5
    bos = np.array([nlo_b_l1(l1, l2), nlo_b_l1(l2, l1), b3, b4, b5])
    T2, B2 = Yt ** 2, Yb ** 2
    q = 2 * l3 ** 2 + 2 * l3 * l4 + l4 ** 2 + l5 ** 2
    # type I (all Yukawas on F2), y_tau = 0
    I1 = -(12 * B2 + 12 * T2) * q
    I2 = (g1 ** 4 * (5 / 2 * B2 - 19 / 2 * T2) + g1 ** 2 * g2 ** 2 * (9 * B2 + 21 * T2) - g2 ** 4 * (9 / 2 * B2 + 9 / 2 * T2)
          + g1 ** 2 * (8 / 3 * B2 ** 2 - 16 / 3 * T2 ** 2 + 25 / 6 * B2 * l2 + 85 / 6 * T2 * l2) + g2 ** 2 * (45 / 2 * B2 + 45 / 2 * T2) * l2
          - g3 ** 2 * (64 * B2 ** 2 + 64 * T2 ** 2 - 80 * B2 * l2 - 80 * T2 * l2)
          + 60 * B2 ** 3 - 12 * B2 ** 2 * T2 - 12 * B2 * T2 ** 2 + 60 * T2 ** 3
          - (3 * B2 ** 2 + 42 * B2 * T2 + 3 * T2 ** 2) * l2 - (72 * B2 + 72 * T2) * l2 ** 2)
    I3 = (g1 ** 4 * (5 / 4 * B2 - 19 / 4 * T2) - g1 ** 2 * g2 ** 2 * (9 / 2 * B2 + 21 / 2 * T2) - g2 ** 4 * (9 / 4 * B2 + 9 / 4 * T2)
          + g1 ** 2 * (25 / 12 * B2 + 85 / 12 * T2) * l3 + g2 ** 2 * (45 / 4 * B2 + 45 / 4 * T2) * l3 + g3 ** 2 * (40 * B2 + 40 * T2) * l3
          - 27 / 2 * B2 ** 2 * l3 - B2 * T2 * (21 * l3 + 24 * l4) - 27 / 2 * T2 ** 2 * l3
          - (3 * B2 + 3 * T2) * (12 * l2 * l3 + 4 * l2 * l4 + 4 * l3 ** 2 + 2 * l4 ** 2 + 2 * l5 ** 2))
    I4 = (g1 ** 2 * g2 ** 2 * (9 * B2 + 21 * T2) + g1 ** 2 * (25 / 12 * B2 + 85 / 12 * T2) * l4 + g2 ** 2 * (45 / 4 * B2 + 45 / 4 * T2) * l4
          + 40 * g3 ** 2 * (B2 + T2) * l4 - 27 / 2 * (B2 - T2) ** 2 * l4 - (12 * B2 + 12 * T2) * (l2 * l4 + 2 * l3 * l4 + l4 ** 2 + 2 * l5 ** 2))
    I5 = (g1 ** 2 * (25 / 12 * B2 + 85 / 12 * T2) + g2 ** 2 * (45 / 4 * B2 + 45 / 4 * T2) + g3 ** 2 * (40 * B2 + 40 * T2)
          - 3 / 2 * (B2 - T2) ** 2 - (12 * B2 + 12 * T2) * (l2 + 2 * l3 + 3 * l4)) * l5
    if typ == 'I':
        return bos + np.array([I1, I2, I3, I4, I5])
    # type II: y_t on F2, y_b on F1 (y_tau = 0)
    II1 = (g1 ** 4 * (5 / 2 * B2) + g1 ** 2 * g2 ** 2 * (9 * B2) - g2 ** 4 * (9 / 2 * B2) + g1 ** 2 * (8 / 3 * B2 ** 2 + 25 / 6 * B2 * l1)
           + g2 ** 2 * (45 / 2 * B2 * l1) - g3 ** 2 * (64 * B2 ** 2 - 80 * B2 * l1) + 60 * B2 ** 3 + 12 * B2 ** 2 * T2
           - (3 * B2 ** 2 + 9 * B2 * T2) * l1 - 72 * B2 * l1 ** 2 - 12 * T2 * q)
    II2 = (-19 / 2 * g1 ** 4 * T2 + 21 * g1 ** 2 * g2 ** 2 * T2 - 9 / 2 * g2 ** 4 * T2 + g1 ** 2 * (-16 / 3 * T2 ** 2 + 85 / 6 * T2 * l2)
           + 45 / 2 * g2 ** 2 * T2 * l2 - g3 ** 2 * (64 * T2 ** 2 - 80 * T2 * l2) + 12 * B2 * T2 ** 2 + 60 * T2 ** 3
           - (9 * B2 * T2 + 3 * T2 ** 2) * l2 - 12 * B2 * q - 72 * T2 * l2 ** 2)
    II3 = (I3 - 4 / 3 * g1 ** 2 * B2 * T2 - 64 * g3 ** 2 * B2 * T2 + 36 * B2 ** 2 * T2 + 36 * B2 * T2 ** 2 + B2 * T2 * (36 * l3 + 24 * l4)
           - 3 * B2 * (l1 - l2) * (12 * l3 + 4 * l4))
    II4 = (I4 + 4 / 3 * g1 ** 2 * B2 * T2 + 64 * g3 ** 2 * B2 * T2 - 24 * B2 ** 2 * T2 - 24 * B2 * T2 ** 2 - B2 * T2 * (24 * l3 + 60 * l4)
           - 12 * B2 * (l1 - l2) * l4)
    II5 = I5 - (36 * B2 * T2 + 12 * B2 * (l1 - l2)) * l5
    return bos + np.array([II1, II2, II3, II4, II5])

# ------------------------------------------------------------------ GL-C functional on the same model
gdG = TL.GaugeData(t_s, np.array([{'su3': 3, 'su2': 2, 'u1': 1}[f] for f in factor]), tF1, {3: 3.0, 2: 2.0, 1: 0.0}, nfam=3)
def glc_beta2(lam, Y1, gA):
    Yf = [np.zeros_like(Y1), np.zeros_like(Y1), Y1]
    C2S, C2Sf = TL.scalar_casimir(gdG, gA); C2F = TL.fermion_casimir(gdG, gA)
    inv = TL.yukawa_invariants(Yf, C2F)
    V3 = np.einsum('abcd,xd->xabc', lam, PH); V2 = 0.5 * np.einsum('xabc,xc->xab', V3, PH)
    gradV = np.einsum('abcd,xb,xc,xd->xa', lam, PH, PH, PH) / 6
    F = TL.functional_terms(PH, V2, V3, gdG, gA, Yf, inv, C2S, C2F)
    Lam2 = np.einsum('acde,bcde->ab', lam, lam) / 6
    Q = TL.wavefunction_Q(gdG, gA, inv, Lam2, C2S, C2Sf)
    F = F + np.einsum('xa,xa->x', PH @ Q.T, gradV)
    c, *_ = np.linalg.lstsq(INV, F, rcond=None)
    res = np.linalg.norm(INV @ c - F) / np.linalg.norm(F)
    return c, res
def glc_beta1(lam, Y1, gA):
    Yf = [np.zeros_like(Y1), np.zeros_like(Y1), Y1]
    C2S, _ = TL.scalar_casimir(gdG, gA); inv = TL.yukawa_invariants(Yf, TL.fermion_casimir(gdG, gA))
    V3 = np.einsum('abcd,xd->xabc', lam, PH); V2 = 0.5 * np.einsum('xabc,xc->xab', V3, PH)
    gradV = np.einsum('abcd,xb,xc,xd->xa', lam, PH, PH, PH) / 6
    F = TL.one_loop_functional(PH, V2, gdG, gA, Yf) + np.einsum('xa,xa->x', PH @ (inv['Y2S'] - 3 * C2S).T, gradV)
    c, *_ = np.linalg.lstsq(INV, F, rcond=None)
    return c

# ------------------------------------------------------------------ (A), (B) against the published 2HDM betas
print('\n(A)/(B): random points; one loop and two loops; columns l1..l5; relative deviations max|x - ref| / max|ref|')
worstA = {}; worstB = {}; worstAB = 0.0; maxres = 0.0
for typ_label, typ, ny in (('bosonic (Y = 0)', 'I', 0), ('type I (y_t, y_b on F2)', 'I', 1), ('type II (y_t on F2, y_b on F1)', 'II', 1)):
    for trial in range(6):
        l = rng.uniform(-1.0, 1.5, 5)
        g1, g2, g3 = rng.uniform(0.3, 1.2, 3)
        Yt, Yb = (rng.uniform(0.3, 1.2, 2) if ny else (0.0, 0.0))
        lam = lam_tensor(l)
        Y1 = yuk(Yt, Yb, kb=(1 if typ == 'I' else 0))
        gA = np.array([g3] * 8 + [g2] * 3 + [g1])
        b1, b2 = M_ref.beta(lam, Yall(Y1), gA)
        c1, r1 = project(b1); c2, r2 = project(b2)
        maxres = max(maxres, r1, r2)
        ref1 = ce_one(l, g1, g2, Yt, Yb, typ); ref2 = ce_two(l, g1, g2, g3, Yt, Yb, typ)
        dA1 = np.abs(c1 - ref1).max() / np.abs(ref1).max(); dA2 = np.abs(c2 - ref2) / np.abs(ref2).max()
        cg2, rg = glc_beta2(lam, Y1, gA); cg1 = glc_beta1(lam, Y1, gA)
        maxres = max(maxres, rg)
        dB1 = np.abs(cg1 - ref1).max() / np.abs(ref1).max(); dB2 = np.abs(cg2 - ref2) / np.abs(ref2).max()
        worstAB = max(worstAB, np.abs(cg2 - c2).max() / np.abs(c2).max())
        worstA[typ_label] = max(worstA.get(typ_label, 0.0), dA1, dA2.max()); worstB[typ_label] = max(worstB.get(typ_label, 0.0), dB1, dB2.max())
        if trial < 2:
            print(f'  {typ_label:32s} trial {trial}: referee 1L {dA1:.1e}, 2L per coupling {np.array2string(dA2, precision=1)}; '
                  f'GL-C 1L {dB1:.1e}, 2L {np.array2string(dB2, precision=1)}; {time.time() - t0:.0f} s', flush=True)
for k_ in worstA:
    print(f'  worst over 6 points, {k_:32s}: referee index form {worstA[k_]:.1e}; GL-C functional {worstB[k_]:.1e}')
print(f'  referee index form vs GL-C functional (two-loop, all points): {worstAB:.1e}; largest projection residual {maxres:.1e}')

# ------------------------------------------------------------------ (C) algebraic identity, random non-invariant tensors
print('\n(C) term by term, random symmetric quartic tensor and random symmetric complex Yukawas (non-invariant):')
def rsym4(m):
    T = rng.normal(size=(m,) * 4)
    return R.sp(T) / 24
lamR = rsym4(n)
YR = rng.normal(size=(n, nf1, nf1)) + 1j * rng.normal(size=(n, nf1, nf1)); YR = 0.3 * (YR + np.transpose(YR, (0, 2, 1)))
gA = np.array([0.9] * 8 + [0.7] * 3 + [0.45])
b1, b2, parts = M_ref.beta(lamR, Yall(YR), gA, parts=True)
Yf = [np.zeros_like(YR), np.zeros_like(YR), YR]
C2S, C2Sf = TL.scalar_casimir(gdG, gA); C2F = TL.fermion_casimir(gdG, gA)
inv = TL.yukawa_invariants(Yf, C2F)
P = rng.normal(size=(5, n))
V3 = np.einsum('abcd,xd->xabc', lamR, P); V2 = 0.5 * np.einsum('xabc,xc->xab', V3, P)
_, pg = TL.functional_terms(P, V2, V3, gdG, gA, Yf, inv, C2S, C2F, return_parts=True)
_, pgr = TL.functional_terms_ref(P, V2, V3, gdG, gA, Yf, inv, C2S, C2F, return_parts=True)
Lam2 = np.einsum('acde,bcde->ab', lamR, lamR) / 6
Q = TL.wavefunction_Q(gdG, gA, inv, Lam2, C2S, C2Sf)
gradV = np.einsum('abcd,xb,xc,xd->xa', lamR, P, P, P) / 6
pg['wf'] = np.einsum('xa,xa->x', P @ Q.T, gradV); pgr['wf'] = pg['wf']
worstC = 0.0
for k_, T in parts.items():
    v = np.einsum('abcd,xa,xb,xc,xd->x', T, P, P, P, P) / 24
    d1 = np.abs(v - pg[k_]).max() / max(np.abs(v).max(), 1e-300); d2 = np.abs(v - pgr[k_]).max() / max(np.abs(v).max(), 1e-300)
    worstC = max(worstC, d1, d2)
    print(f'  {k_:8s}: size {np.abs(v).max():.3e}; GL-C BLAS form {d1:.1e}; GL-C reference form {d2:.1e}')
print(f'  worst {worstC:.1e}')
print(f'done in {time.time() - t0:.0f} s')
