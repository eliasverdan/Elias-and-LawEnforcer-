# one-family alignment machinery, extracted verbatim from vacuum_alignment.py lines 6-81 (2026-09-18)
import json
import numpy as np
import fst_check3 as F3
from fst_check3 import (N, chi, chi_p, chi_m, P16, P16b, P4, PL, PR, C, pi_CC, basis_AF, piA, e4, e2R, g4, g6, I8, I4, chi4, close,
                        su4_pi, suL_pi, suR_pi, l_segre)

np.set_printoptions(precision=5, suppress=True, linewidth=170)
rng = np.random.default_rng(11)
out = {}
def P(*a): print("##", *a, flush=True)
gU = 0.5281
def vec(M): return np.concatenate([M.real.ravel(), M.imag.ravel()])
def unvec(v): return v[:N*N].reshape(N, N) + 1j * v[N*N:].reshape(N, N)
def real_basis(mats, tol=1e-8):
    A = np.array([vec(m) for m in mats]); u, s, vt = np.linalg.svd(A, full_matrices=False)
    k = int(np.sum(s > tol * max(1.0, s[0]))); return [unvec(b) for b in vt[:k]]
def null_space(M, tol=1e-9):
    u, s, vt = np.linalg.svd(M, full_matrices=True); r = int(np.sum(s > tol * max(1.0, s[0]))) if s.size else 0
    return vt[r:].T
def sub_where(W, conds):
    A = np.vstack([np.array([vec(L(w)) for w in W]).T for L in conds]); ns = null_space(A)
    return real_basis([sum(c * w for c, w in zip(n, W)) for n in ns.T])
idx16 = np.where(np.abs(np.diag(P16)) > 0.5)[0]; idx16b = np.where(np.abs(np.diag(P16b)) > 0.5)[0]
def menu_general(Cc, beta):
    Ci = np.linalg.inv(Cc); gens = []
    for i in idx16:
        for j in idx16b:
            for (r, c) in ((i, j), (j, i)):
                E = np.zeros((N, N), complex); E[r, c] = 1.0
                for Y in (E, 1j * E):
                    Z = (Y + beta @ Y.conj().T @ beta) / 2; Z = (Z + Cc @ np.conj(Z) @ Ci) / 2; gens.append(Z)
    return real_basis(gens)
# ---------- charges ----------
E4m = np.array(e4).T
so6_8 = [0.5 * g6[a] @ g6[b] for a in range(6) for b in range(a + 1, 6)]
def fit(gens, target, block):
    A = np.array([block(g).ravel() for g in gens]).T
    x, *_ = np.linalg.lstsq(np.vstack([A.real, A.imag]), np.concatenate([target.ravel().real, target.ravel().imag]), rcond=None)
    return sum(xc * g for xc, g in zip(x, gens))
T_BL = np.kron(fit(so6_8, 0.5j * np.diag([1/3, 1/3, 1/3, -1.0]), lambda g: E4m.conj().T @ g @ E4m), I4)
eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]
def M4(a, b): return 0.5 * g4[a] @ g4[b] if a < b else -0.5 * g4[b] @ g4[a]
qA = [0.5 * (M4(j, k) + M4(0, i)) for (i, j, k) in eps3]; qB = [0.5 * (M4(j, k) - M4(0, i)) for (i, j, k) in eps3]
chi4L = (np.eye(4) + chi4) / 2
qL, qR = (qA, qB) if np.linalg.norm(chi4L @ qA[0] @ chi4L) > 1e-6 else (qB, qA)
idxL = np.where(np.abs(np.diag(chi4L)) > 0.5)[0]; E2L = np.eye(4)[:, idxL]; E2R = np.array(e2R).T
T3R4 = fit(qR, 0.5j * np.diag([1.0, -1.0]), lambda g: E2R.conj().T @ g @ E2R); T3L4 = fit(qL, 0.5j * np.diag([1.0, -1.0]), lambda g: E2L.conj().T @ g @ E2L)
T_3R, T_3L = np.kron(I8, T3R4), np.kron(I8, T3L4); Q_em = T_3L + T_3R + T_BL
so6_S = [np.kron(x, I4) for x in so6_8]
Mc = np.array([(g @ T_BL - T_BL @ g).ravel() for g in so6_S]).T
u_, s_, vt_ = np.linalg.svd(np.vstack([Mc.real, Mc.imag]), full_matrices=False)
u3 = [sum(c * g for c, g in zip(n, so6_S)) for n in vt_[int(np.sum(s_ > 1e-9)):]]
tb = T_BL / np.linalg.norm(T_BL); su3 = [g - np.trace(g.conj().T @ tb) * tb for g in u3]; su3 = [g for g in su3 if np.linalg.norm(g) > 1e-9]
dL = np.array([(E2L[:, k].conj() @ T3L4 @ E2L[:, k]) / 1j for k in range(2)]).real
nuL2, eL2 = E2L[:, int(np.argmax(dL))], E2L[:, int(np.argmin(dL))]
flav = {"nu": (np.kron(e4[3], nuL2), np.kron(e4[3], e2R[0])), "e": (np.kron(e4[3], eL2), np.kron(e4[3], e2R[1]))}
# ---------- Euclidean neutral bidoublet directions: chi_- times the (6,6)-menu directions ----------
W66 = menu_general(C, chi_m)
bid = sub_where(W66, [lambda w, g=g: g @ w - w @ g for g in so6_S]); bid_neutral = sub_where(bid, [lambda w: Q_em @ w - w @ Q_em])
def entries(D): return np.array([flav["nu"][0].conj() @ D @ flav["nu"][1], flav["e"][0].conj() @ D @ flav["e"][1]])
Mn = np.array([entries(w) for w in bid_neutral]).T; Mr = np.vstack([Mn.real, Mn.imag])
up_dirs = null_space(Mr[[1, 3], :]); dn_dirs = null_space(Mr[[0, 2], :])
E_upK = sum(c * w for c, w in zip(up_dirs[:, 0], bid_neutral)); E_upK /= np.linalg.norm(E_upK)
E_dnK = sum(c * w for c, w in zip(dn_dirs[:, 0], bid_neutral)); E_dnK /= np.linalg.norm(E_dnK)
E_up, E_dn = chi_m @ E_upK, chi_m @ E_dnK
Jc = lambda X: C @ np.conj(X) @ np.linalg.inv(C)
P(f"Euclidean neutral directions: E_up Hermitian {close(E_up, E_up.conj().T)}, odd {close(E_up @ chi, -chi @ E_up)}, J+-real {close(Jc(E_up), E_up)}; "
  f"E_dn Hermitian {close(E_dn, E_dn.conj().T)}, J+-real {close(Jc(E_dn), E_dn)}; entries E_up {np.round(np.abs(entries(E_up)), 4)}, E_dn {np.round(np.abs(entries(E_dn)), 4)}; [E_up, E_dn] = {np.linalg.norm(E_up @ E_dn - E_dn @ E_up):.1e}")
# ---------- the orbit ----------
def ell(c, d):
    c = np.asarray(c, complex); d = np.asarray(d, complex)
    c8 = sum(ci * e4[I] for I, ci in enumerate(c)); d4 = sum(di * e2R[a] for a, di in enumerate(d))
    v = np.kron(c8, d4); return v / np.linalg.norm(v)
def Dmaj(l, w):
    Jl = C @ np.conj(l); return w * (np.outer(Jl, l.conj()) + np.outer(l, Jl.conj()))
def Vtree(Phi): return 4 * gU**2 * np.trace(np.linalg.matrix_power(Phi, 4)).real
