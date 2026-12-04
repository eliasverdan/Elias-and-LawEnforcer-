# Referee A: how general is the note's portal M(H)? Counting PS-invariant portal structures, and explicit
# counterexamples to the DJ4 table (an adjoint with a d-type G-channel portal; a (1,1,3) with a (1,5) channel;
# the decuplet with the |<S,H>|^2 portal).
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from scipy.linalg import expm
from refA_base import *

rng = np.random.default_rng(7)

# ---------------- 1. invariant counting with characters (torus integration, exact on a fine grid) ----------
# weights: SU(4) fundamental weights e_k (k=0..3, sum=0 handled by theta_3 = -sum), SU(2)_R: +-1/2
def weights_sym2(n_wts):
    """weights of Sym^2 of a rep with weight list n_wts (each a vector)"""
    out = []
    for i in range(len(n_wts)):
        for j in range(i, len(n_wts)):
            out.append(n_wts[i] + n_wts[j])
    return out

def weights_lam2(n_wts):
    out = []
    for i in range(len(n_wts)):
        for j in range(i + 1, len(n_wts)):
            out.append(n_wts[i] + n_wts[j])
    return out

# a weight is a 5-vector: (colour charges c0..c3 as occupation numbers, weak 2*T3)
def fund4():
    return [np.array([1 if k == i else 0 for k in range(4)] + [0]) for i in range(4)]
def fund2():
    return [np.array([0, 0, 0, 0, 1]), np.array([0, 0, 0, 0, -1])]
def tensor(wa, wb):
    return [a + b for a in wa for b in wb]
def dual(w):
    return [-x for x in w]

w4 = fund4(); w2 = fund2()
w10 = weights_sym2(w4)                     # 10
w6 = weights_lam2(w4)                      # 6
w3R = weights_sym2(w2)                     # 3 of SU(2)_R (2T3 = 2,0,-2)
w1 = [np.zeros(5, int)]
# (10,1,3), (6,1,1), Sym^2(C^8)
w_dec = tensor(w10, w3R)
w_sex = tensor(w6, w1)
w_lin = w_dec + w_sex
# adjoint 15: e_i - e_j (i != j) plus 3 zero weights
w15 = [w4[i] - w4[j] for i in range(4) for j in range(4) if i != j] + [np.zeros(5, int)] * 3
w5R = [np.array([0, 0, 0, 0, m]) for m in (4, 2, 0, -2, -4)]

N = 20
th = 2 * np.pi * np.arange(N) / N
T1, T2, T3_, P = np.meshgrid(th, th, th, th, indexing="ij")
TH = [T1, T2, T3_, -(T1 + T2 + T3_)]
PH = P / 2  # SU(2) angle: weight 2T3 -> exp(i * 2T3 * phi/2)... use phi in [0, 2pi): exp(i m phi) with m=2T3
def char(wts):
    ch = np.zeros_like(T1, dtype=complex)
    for w in wts:
        ph = sum(w[k] * TH[k] for k in range(4)) + w[4] * P / 2
        ch += np.exp(1j * ph)
    return ch
# Weyl density: SU(4): prod_{i<j} |x_i - x_j|^2 / 4!,  SU(2): |y - 1/y|^2 / 2 with y = exp(i phi/2)
x = [np.exp(1j * t) for t in TH]
dens4 = np.ones_like(T1, dtype=complex)
for i in range(4):
    for j in range(i + 1, 4):
        dens4 *= np.abs(x[i] - x[j]) ** 2
y = np.exp(1j * P / 2)
dens2 = np.abs(y - 1 / y) ** 2
dens = dens4 * dens2 / (24 * 2)
def n_inv(ch):
    return np.mean(ch * dens).real

ch_dec = char(w_dec); ch_lin = char(w_lin); ch_15 = char(w15); ch_113 = char(tensor(w1, w3R)); ch_115 = char(w5R)
print("sanity: dim inv of trivial =", round(n_inv(np.ones_like(ch_dec)), 6),
      "; inv in dec x dec* =", round(n_inv(np.abs(ch_dec) ** 2), 6), "(Schur: 1)",
      "; inv in lin x lin* =", round(n_inv(np.abs(ch_lin) ** 2), 6), "(note P1: 2)")
print("Hermitian portal structures S^dag S H H^dag (complex dim = real dim of Hermitian forms):")
for name, chS in (("S=(10,1,3)", ch_dec), ("S=(15,1,1)", ch_15), ("S=(1,1,3)", ch_113), ("S=(1,1,5)", ch_115)):
    for hname, chH in (("H on decuplet carrier", ch_dec), ("H on linear field Sym^2(C^8)", ch_lin)):
        print("  %-11s, %-30s: %d" % (name, hname, round(n_inv(np.abs(chS) ** 2 * np.abs(chH) ** 2))))
# G-channel structures: S^dag S x G with G in (1+15) x (1+3) = the 8x8 Hermitian matrices
w_G = tensor(w4, w2); ch_G = char(w_G)  # C^8; G ~ C^8 x C^8*
for name, chS in (("S=(10,1,3)", ch_dec), ("S=(15,1,1)", ch_15), ("S=(1,1,3)", ch_113), ("S=(1,1,5)", ch_115)):
    print("  %-11s, couplings through G = H H^dag only: %d" % (name, round(n_inv(np.abs(chS) ** 2 * np.abs(ch_G) ** 2))))
# holomorphic S S H* H* (allowed for a Z2 stabiliser when S has H's charges)
def ch_sym2_of(wts):
    return char(weights_sym2(wts))
print("holomorphic S S H^* H^* structures for S=(10,1,3), H on decuplet: %d; on linear field: %d" % (
    round(n_inv(ch_sym2_of(w_dec) * np.conj(ch_sym2_of(w_dec)))),
    round(n_inv(ch_sym2_of(w_dec) * np.conj(ch_sym2_of(w_lin))))))

# ---------------- 2. explicit invariant tensors on the decuplet carrier: 9 contraction patterns ----------
def dec_tensor(v30):
    """30-vector in the kron(10,3) orthonormal basis -> tensor S[i,j,a,b] (symmetric in ij and ab)."""
    S = np.zeros((4, 4, 2, 2), complex)
    for m, e in enumerate(B10):
        for n, f in enumerate(B3):
            S += v30[3 * m + n] * np.einsum("ij,ab->ijab", e, f)
    return S
def dec_vector(S):
    v = np.zeros(30, complex)
    for m, e in enumerate(B10):
        for n, f in enumerate(B3):
            v[3 * m + n] = np.einsum("ij,ab,ijab->", e, f, S)
    return v
basisS = [dec_tensor(np.eye(30)[k]) for k in range(30)]

# patterns: colour (kc) and weak (kw) = number of S indices contracted with S*; rest of S with H*, H with H*/S*
def pattern_form(H, kc, kw):
    """Hermitian 30x30 matrix  A_{mn} with S^dag A S = invariant I_{kc,kw}(S,H)."""
    # build from einsum over tensors: S*_{ij ab} S_{.. ..} H_{.. ..} H*_{.. ..}
    col = {2: "ij,ij,kl,kl", 1: "ij,ik,jl,kl", 0: "ij,kl,ij,kl"}[kc]
    wk = {2: "ab,ab,cd,cd", 1: "ab,ac,bd,cd", 0: "ab,cd,ab,cd"}[kw]
    cs, ss, hs, hcs = col.split(",")
    ws, sw, hw, hcw = wk.split(",")
    expr = "%s%s,%s%s,%s%s,%s%s->" % (cs, ws, ss, sw, hs, hw, hcs, hcw)
    A = np.zeros((30, 30), complex)
    Hc = H.conj()
    for m in range(30):
        for n in range(30):
            A[m, n] = np.einsum(expr, basisS[m].conj(), basisS[n], H, Hc)
    return A

def rand_dec_H():
    v = rng.normal(size=30) + 1j * rng.normal(size=30)
    return dec_tensor(v / np.linalg.norm(v))

# PS group element on C^4 x C^2
def rand_unitary(n):
    A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, R = np.linalg.qr(A)
    Q = Q @ np.diag(np.diag(R) / np.abs(np.diag(R)))
    return Q / np.linalg.det(Q) ** (1 / n)
def act_dec(S, U4, U2):
    return np.einsum("ip,jq,ar,bs,pqrs->ijab", U4, U4, U2, U2, S)

Ht = rand_dec_H(); U4 = rand_unitary(4); U2 = rand_unitary(2)
forms = {}
inv_ok = True
for kc in (0, 1, 2):
    for kw in (0, 1, 2):
        A = pattern_form(Ht, kc, kw)
        A2 = pattern_form(act_dec(Ht, U4, U2), kc, kw)
        # invariance: S^dag A(H) S = (gS)^dag A(gH) (gS)
        Sv = rng.normal(size=30) + 1j * rng.normal(size=30)
        gS = dec_vector(act_dec(dec_tensor(Sv), U4, U2))
        a = Sv.conj() @ A @ Sv; b = gS.conj() @ A2 @ gS
        inv_ok &= abs(a - b) < 1e-9 * max(1, abs(a))
        forms[(kc, kw)] = A
print("\n9 contraction patterns (decuplet carrier): PS invariance verified:", inv_ok)
# linear independence of the 9 forms as functions of H (sample several H)
rows = []
for _ in range(6):
    Hs = rand_dec_H()
    rows.append(np.concatenate([pattern_form(Hs, kc, kw).ravel()[None, :] for kc in (0, 1, 2) for kw in (0, 1, 2)], 0))
Mat = np.concatenate(rows, axis=1)
sv = np.linalg.svd(Mat, compute_uv=False)
print("singular values of the 9 pattern forms over 6 random H:", np.round(sv / sv[0], 6))

# The note's M(H) (4 G-channel couplings) restricted to the decuplet carrier: how many of the 9 does it span?
def note_forms(Hten):
    H8 = np.einsum("ijab->iajb", Hten).reshape(8, 8)
    G = H8 @ H8.conj().T
    tg, gA, gB, gAB = channel_coeffs(G)
    return [tg * np.eye(30), sum(g * r for g, r in zip(gA, RA)), sum(g * r for g, r in zip(gB, RB)),
            sum(gAB[a, i] * RAB[a][i] for a in range(15) for i in range(3))]
rows = []
for _ in range(6):
    Hs = rand_dec_H()
    P9 = [pattern_form(Hs, kc, kw).ravel() for kc in (0, 1, 2) for kw in (0, 1, 2)]
    N4 = [f.ravel() for f in note_forms(Hs)]
    rows.append((P9, N4))
P9m = np.concatenate([np.array(r[0]) for r in rows], axis=1)
N4m = np.concatenate([np.array(r[1]) for r in rows], axis=1)
both = np.concatenate([P9m, N4m], axis=0)
print("rank(9 patterns) =", np.linalg.matrix_rank(P9m, tol=1e-8), "; rank(note's 4) =", np.linalg.matrix_rank(N4m, tol=1e-8),
      "; rank(9 patterns + note's 4) =", np.linalg.matrix_rank(both, tol=1e-8), "(=9: the note's 4 lie inside the 9)")

# ---------------- 3. the |<S,H>|^2 portal (pattern (0,0)) at D5 ----------
HD5 = np.zeros((4, 4, 2, 2), complex); HD5[3, 3, 0, 0] = 1.0
A00 = pattern_form(HD5, 0, 0)
ev = np.linalg.eigvalsh(A00)
print("\n|<S,H>|^2 at D5: eigenvalues", np.round(sorted(set(np.round(ev, 9))), 6),
      "; eigenvector of the nonzero one = the (ll, T3R=+1) state:",
      np.allclose(np.abs(np.linalg.eigh(A00)[1][:, -1]), np.abs(dec_vector(HD5)), atol=1e-9))
# with lambda_A > 0 (the 'wrong' sign of the note's table) the DM can still be lightest:
H8D5 = cfg_D5(); GD5 = G_of(H8D5)
lam = (0.0, +1.0, -1.0, -1.0)   # lambda_A positive
for lx in (0.0, -2.0):
    M = M_of(GD5, lam) + lx * A00
    d, V = np.linalg.eigh(M)
    k = np.argmax(np.abs(V[:, 0]))
    i10, i3 = divmod(k, 3)
    print("  lam=(0,+1,-1,-1), lambda_X=%.1f: lightest level %.4f (gap %.4f) state %s b=%.3f t=%.1f Q=%.3f" % (
        lx, d[0], d[1] - d[0], L10[i10], w10_bl[i10], w3_t[i3], w3_t[i3] + w10_bl[i10] / 2))

# ---------------- 4. (15,1,1) with a d-type G-channel portal ----------
# S = complex traceless 4x4 matrix; orthonormal basis sqrt(2) T_a
Bad = [np.sqrt(2) * t for t in T4]
def op_on_adj(fun):
    A = np.zeros((15, 15), complex)
    for n, e in enumerate(Bad):
        img = fun(e)
        for m, f in enumerate(Bad):
            A[m, n] = np.trace(f.conj().T @ img)
    return A
def adj_portal(G, l0, lf, ld):
    tg, gA, gB, gAB = channel_coeffs(G)
    X = sum(g * t for g, t in zip(gA, T4))   # su(4) element dual to G_(15,1)
    Mf = op_on_adj(lambda S: X @ S - S @ X)
    Md = op_on_adj(lambda S: X @ S + S @ X - 0.5 * np.trace(X @ S + S @ X) * np.eye(4))
    return l0 * tg * np.eye(15) + lf * Mf + ld * Md
# invariance check: H -> W H W^T, S -> u S u^dag (W = u x v)
H8 = rand_sym(rng); u = rand_unitary(4); v = rand_unitary(2); W = np.kron(u, v)
G1 = G_of(H8); G2 = G_of(W @ H8 @ W.T)
Sm = sum((rng.normal() + 1j * rng.normal()) * e for e in Bad)
Sv = np.array([np.trace(e.conj().T @ Sm) for e in Bad])
Sm2 = u @ Sm @ u.conj().T
Sv2 = np.array([np.trace(e.conj().T @ Sm2) for e in Bad])
A1_ = adj_portal(G1, 0.3, 0.7, -1.1); A2_ = adj_portal(G2, 0.3, 0.7, -1.1)
print("\n(15,1,1) adjoint portal with d-type term: Hermitian:", np.allclose(A1_, A1_.conj().T),
      "; PS-invariant:", np.isclose(Sv.conj() @ A1_ @ Sv, Sv2.conj() @ A2_ @ Sv2))
Mad = adj_portal(GD5, 0.0, 0.0, -1.0)
d, V = np.linalg.eigh(Mad)
BLdir = np.array([np.trace(e.conj().T @ BL) for e in Bad]); BLdir /= np.linalg.norm(BLdir)
print("  at D5, lam_d = -1: levels", np.round(d, 4))
print("  lightest is non-degenerate (gap %.4f) and is the B-L direction (colour singlet, Q=0): overlap %.6f" % (
    d[1] - d[0], abs(BLdir.conj() @ V[:, 0])))
for lf in (0.2, 0.4, 0.6):
    d = np.linalg.eigvalsh(adj_portal(GD5, 0.0, lf, -1.0))
    print("  with lam_f = %.1f too: lightest %.4f, next %.4f" % (lf, d[0], d[1]))
# tr_S M^2 for the adjoint is still a G-channel function: 30?  compare with |G15|^2
for _ in range(3):
    H8 = rand_sym(rng); G = G_of(H8); G /= np.trace(G).real
    Ma = adj_portal(G, 0.0, 0.0, 1.0); Mf = adj_portal(G, 0.0, 1.0, 0.0)
    n11, n151, n13, n153 = hs_norms(G)
    print("  tr M_d^2 / |G15|^2 = %.6f ; tr M_f^2 / |G15|^2 = %.6f ; tr M_d M_f = %.2e" % (
        np.trace(Ma @ Ma).real / n151, np.trace(Mf @ Mf).real / n151, abs(np.trace(Ma @ Mf))))

# ---------------- 5. (1,1,3) with a (1,5)-channel portal (outside G) ----------
# H on the decuplet carrier, K = colour-contracted weak 'marginal' of H on Sym^2(C^2) = 3
def K_of(Hten):
    Hv = np.array([[np.einsum("ijab,ab->ij", Hten, f) for f in B3]])[0]  # (3, 4, 4)
    K = np.einsum("mij,nij->mn", Hv, Hv.conj())   # 3x3 Hermitian
    return K
Jm = np.zeros((3, 3)); # map |+1><+1| <-> |-1><-1|: B3 order (0,0)=up-up t=+1, (1,1)=down-down t=-1, (0,1) t=0
Jm[0, 1] = Jm[1, 0] = 1; Jm[2, 2] = -1  # epsilon-type invariant form on the triplet (up to signs)
def triplet_portal(Hten, a, b, c):
    K = K_of(Hten)
    return a * np.trace(K).real * np.eye(3) + b * K + c * (Jm @ K.T @ Jm.T)
# invariance check under SU(2)_R (S -> rho3(v) S)
rho3_of = lambda vv: np.array([[np.sum(f.conj() * (vv @ e @ vv.T)) for e in B3] for f in B3])
Ht = rand_dec_H(); v = rand_unitary(2); u = rand_unitary(4)
Pa = triplet_portal(Ht, 0.2, 1.0, 1.0); Pb = triplet_portal(act_dec(Ht, u, v), 0.2, 1.0, 1.0)
r3 = rho3_of(v)
print("\n(1,1,3) portal b K + c J K^T J^T: Hermitian:", np.allclose(Pa, Pa.conj().T),
      "; SU(4)xSU(2)_R covariant:", np.allclose(r3 @ Pa @ r3.conj().T, Pb))
P0 = triplet_portal(HD5, 0.0, 1.0, 1.0)
print("  at D5 (b=c=+1): masses on (t=+1, t=-1, t=0):", np.round(np.real(np.diag(P0)), 4),
      "-> the neutral t=0 member is lightest")
# adding the note's lambda_B (linear in t) term, still lightest while |lambda_B|/2 < 1:
for lB in (0.5, 1.5):
    E = np.real(np.diag(P0)) + 0.5 * lB * np.array([1, -1, 0])
    print("  plus lambda_B=%.1f: (t=+1,-1,0) = %s ; lightest t=%s" % (lB, np.round(E, 3), ["+1", "-1", "0"][int(np.argmin(E))]))
# is the (1,5) part of tr_S M^2 a function of G's channel norms? regress |K|^2-type quartic on G-norm quartics
X = []; yv = []
for _ in range(60):
    Hs = rand_dec_H()
    H8 = np.einsum("ijab->iajb", Hs).reshape(8, 8)
    G = G_of(H8)
    n = hs_norms(G); tg = np.trace(G).real
    P = triplet_portal(Hs, 0.0, 1.0, 1.0)
    X.append([tg ** 2, n[1], n[2], n[3]]); yv.append(np.trace(P @ P).real)
X = np.array(X); yv = np.array(yv)
coef, res, rk, _ = np.linalg.lstsq(X, yv, rcond=None)
print("  tr_S M^2 of this portal regressed on {(trG)^2, |G15|^2, |G3|^2, |G153|^2}: max residual %.3e (scale %.3e)"
      % (np.max(np.abs(X @ coef - yv)), np.max(np.abs(yv))))
