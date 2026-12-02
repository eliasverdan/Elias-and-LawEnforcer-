"""Connes-Lott potential of the derived triple with three families, and the Majorana-scale dependence.
Reading A ((6,6): J = J_+, finite Krein form chi_-, total-space fibre Krein factor chi_+). Majorana line frozen; bidoublet field.
All prints prefixed '##'.
"""
import json
import numpy as np
import fst_check3 as F3
from fst_check3 import (N, chi, chi_p, chi_m, P16, P16b, P4, P4b, PL, PR, C, pi_CC, opp, basis_AF, piA, D_maj, l_segre,
                        e4, e2R, g4, g6, I8, I4, chi4, close)

np.set_printoptions(precision=4, suppress=True, linewidth=170)
rng = np.random.default_rng(5)
out = {}
def P(*a): print("##", *a, flush=True)
# ---------- generic helpers (dimension n) ----------
def vec(M): return np.concatenate([M.real.ravel(), M.imag.ravel()])
def unvec(v, n): return v[:n*n].reshape(n, n) + 1j * v[n*n:].reshape(n, n)
def real_basis(mats, n, tol=1e-8):
    if not mats: return []
    A = np.array([vec(m) for m in mats]); u, s, vt = np.linalg.svd(A, full_matrices=False)
    k = int(np.sum(s > tol * max(1.0, s[0]))); return [unvec(b, n) for b in vt[:k]]
def null_space(M, tol=1e-9):
    u, s, vt = np.linalg.svd(M, full_matrices=True)
    r = int(np.sum(s > tol * max(1.0, s[0]))) if s.size else 0
    return vt[r:].T
def sub_where(W, cond_maps, n):
    if not W: return []
    A = np.vstack([np.array([vec(L(w)) for w in W]).T for L in cond_maps])
    ns = null_space(A); return real_basis([sum(c * w for c, w in zip(nn, W)) for nn in ns.T], n)
idx16 = np.where(np.abs(np.diag(P16)) > 0.5)[0]; idx16b = np.where(np.abs(np.diag(P16b)) > 0.5)[0]
def menu_general(Cc, beta):
    Ci = np.linalg.inv(Cc); gens = []
    for i in idx16:
        for j in idx16b:
            for (r, c) in ((i, j), (j, i)):
                E = np.zeros((N, N), complex); E[r, c] = 1.0
                for Y in (E, 1j * E):
                    Z = (Y + beta @ Y.conj().T @ beta) / 2; Z = (Z + Cc @ np.conj(Z) @ Ci) / 2; gens.append(Z)
    return real_basis(gens, N)
def proj_real(D, W): return sum(np.real(np.vdot(w, D)) * w for w in W) if W else 0 * D
# ---------- charges and flavour states (one family) ----------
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
dL = np.array([(E2L[:, k].conj() @ T3L4 @ E2L[:, k]) / 1j for k in range(2)]).real
nuL2, eL2 = E2L[:, int(np.argmax(dL))], E2L[:, int(np.argmin(dL))]
flav = {"nu": (np.kron(e4[3], nuL2), np.kron(e4[3], e2R[0])), "e": (np.kron(e4[3], eL2), np.kron(e4[3], e2R[1])),
        "u": (np.kron(e4[0], nuL2), np.kron(e4[0], e2R[0])), "d": (np.kron(e4[0], eL2), np.kron(e4[0], e2R[1]))}
# ---------- one-family neutral bidoublet directions ----------
W66 = menu_general(C, chi_m)
bid = sub_where(W66, [lambda w, g=g: g @ w - w @ g for g in so6_S], N)
bid_neutral = sub_where(bid, [lambda w: Q_em @ w - w @ Q_em], N)
def entries(D): return np.array([flav["nu"][0].conj() @ D @ flav["nu"][1], flav["e"][0].conj() @ D @ flav["e"][1]])
Mn = np.array([entries(w) for w in bid_neutral]).T; Mr = np.vstack([Mn.real, Mn.imag])
up_dirs = null_space(Mr[[1, 3], :]); dn_dirs = null_space(Mr[[0, 2], :])
E_up = sum(c * w for c, w in zip(up_dirs[:, 0], bid_neutral)); E_up /= np.linalg.norm(E_up)
E_dn = sum(c * w for c, w in zip(dn_dirs[:, 0], bid_neutral)); E_dn /= np.linalg.norm(E_dn)
Jc = lambda X: C @ np.conj(X) @ np.linalg.inv(C)
def blocks(E):
    E_LR = PL @ P4 @ E @ P4 @ PR; E_RL = PR @ P4 @ E @ P4 @ PL
    return E_LR, E_RL
Eu_LR, Eu_RL = blocks(E_up); Ed_LR, Ed_RL = blocks(E_dn)
P(f"one-family directions: E_up entries {np.round(entries(E_up), 4)}, E_dn entries {np.round(entries(E_dn), 4)}; "
  f"E = E_p + J E_p J^-1 with E_p = LR + RL: {close(E_up, Eu_LR + Eu_RL + Jc(Eu_LR + Eu_RL))} {close(E_dn, Ed_LR + Ed_RL + Jc(Ed_LR + Ed_RL))}")
D_maj1 = proj_real(D_maj, W66); D_maj1 /= np.linalg.norm(D_maj1) / np.sqrt(2)          # one-family Majorana line, norm sqrt(2)
Jl = C @ np.conj(l_segre)
Kmaj = np.outer(Jl, l_segre.conj()); Kmaj_c = np.outer(l_segre, Jl.conj())              # |Jl><l| and |l><Jl|
P(f"one-family Majorana line = |Jl><l| + |l><Jl|: {close(D_maj1, Kmaj + Kmaj_c)}")

# ---------- Connes-Lott machinery for dimension n with algebra generators piA_n ----------
def cl_potential(D_F, piA_n, chi_p_n, n, label, uA_n=None, D_maj_n=None):
    Dcomm = [D_F @ a - a @ D_F for a in piA_n]
    M1 = np.array([vec(piA_n[i] @ Dcomm[j]) for i in range(40) for j in range(40)])
    U1, s1, Vt1 = np.linalg.svd(M1, full_matrices=False)
    r1 = int(np.sum(s1 > 1e-8 * s1[0])); Om1 = [unvec(b, n) for b in Vt1[:r1]]
    K1 = U1[:, r1:]                                                                       # kernel: c with c.M1 = 0
    prods = [Dcomm[i] @ Dcomm[j] for i in range(40) for j in range(40)]
    M2p = np.array([vec(m) for m in prods])
    Jmat = K1.T @ M2p; uj, sj, vtj = np.linalg.svd(Jmat, full_matrices=False)
    rj = int(np.sum(sj > 1e-8 * max(1.0, sj[0]))); Wr = vtj[:rj].copy(); del Jmat, uj
    Junk = [unvec(b, n) for b in Wr]
    Om2 = real_basis([w @ Dcomm[j] for w in Om1 for j in range(40)], n)
    Wf = np.array([vec(chi_p_n @ w @ chi_p_n) for w in Junk]); G = Wf @ Wr.T; G = (G + G.T) / 2
    evK = np.linalg.eigvalsh(G); nz = int(np.sum(np.abs(evK) <= 1e-9 * max(1.0, np.abs(evK).max())))
    Gi = np.linalg.inv(G)
    def Pperp(x): return x - Wr.T @ (Gi @ (Wf @ x))
    Phys1 = sub_where(Om1, [lambda w: chi_p_n @ w.conj().T @ chi_p_n + w], n)
    Bb = sub_where(Phys1, [lambda w: chi_p_n @ w - w @ chi_p_n], n); nb = len(Bb)
    P(f"[{label}] dim pi(Omega^1) {r1}, pi(Omega^2) {len(Om2)}, junk {rj} ({np.sum(evK > 1e-9)}+,{np.sum(evK < -1e-9)}-,{nz} zero), Omega^2_D {len(Om2) - rj}; CL field space {len(Phys1)}, bidoublet {nb}")
    if nz > 0 or nb == 0: return None
    pinv1 = np.linalg.pinv(M1.T, rcond=1e-8)
    dB = [sum(ci * p for ci, p in zip(pinv1 @ vec(E), prods)) for E in Bb]
    del M1, M2p, pinv1
    A = [Pperp(vec(d)) for d in dB]; B = [[Pperp(vec(Bb[k] @ Bb[l])) for l in range(nb)] for k in range(nb)]
    def twist(x): return vec(chi_p_n @ unvec(x, n) @ chi_p_n)
    At = [twist(a) for a in A]; Bt = [[twist(B[k][l]) for l in range(nb)] for k in range(nb)]
    T2 = np.array([[At[k] @ A[l] for l in range(nb)] for k in range(nb)])
    T3 = np.array([[[At[k] @ B[l][m] for m in range(nb)] for l in range(nb)] for k in range(nb)])
    T4 = np.array([[[[Bt[k][l] @ B[m][nn] for nn in range(nb)] for m in range(nb)] for l in range(nb)] for k in range(nb)])
    V = lambda phi: 4 * (phi @ T2 @ phi + 2 * np.einsum('klm,k,l,m->', T3, phi, phi, phi) + np.einsum('klmn,k,l,m,n->', T4, phi, phi, phi, phi))
    Kb = 4 * np.array([[np.trace(chi_p_n @ a.conj().T @ chi_p_n @ b).real for b in Bb] for a in Bb])
    H0 = 4 * (T2 + T2.T); evH, vecH = np.linalg.eigh(H0)
    odd_after = max(np.linalg.norm((unvec(a, n) - chi_p_n @ unvec(a, n) @ chi_p_n) / 2) for a in A)
    m2 = np.sort(np.linalg.eigvals(np.linalg.inv(2 * Kb) @ H0).real)
    zeros = int(np.sum(np.abs(evH) < 1e-8 * max(1.0, np.abs(evH).max())))
    P(f"    Hessian at rho=0: eigenvalues {np.round(evH, 5)}; colour-odd part of P(dE) {odd_after:.1e}; kinetic metric {np.linalg.eigvalsh(Kb)[0]:.2f}..{np.linalg.eigvalsh(Kb)[-1]:.2f}; zero modes {zeros}")
    res = dict(evH=evH.tolist(), m2=m2.tolist(), zeros=zeros, junk=rj, Om2=len(Om2), nb=nb, kin=float(np.linalg.eigvalsh(Kb)[0]))
    if uA_n is not None and D_maj_n is not None:
        Bmat = np.array([vec(b) for b in Bb]); Pb = Bmat.T @ Bmat
        stab = sub_where(uA_n, [lambda X: D_maj_n @ X - X @ D_maj_n], n)
        gS = [vec(D_F @ X - X @ D_F) for X in stab]
        inS = [g for g in gS if np.linalg.norm(g) > 1e-9 and np.linalg.norm(g - Pb @ g) < 1e-8]
        rS = int(np.linalg.matrix_rank(np.array([Bmat @ g for g in inS]), tol=1e-8)) if inS else 0
        flat = vecH[:, np.abs(evH) < 1e-8 * max(1.0, np.abs(evH).max())]
        resid = np.linalg.norm(np.array([Bmat @ g for g in inS]).T - flat @ (flat.T @ np.array([Bmat @ g for g in inS]).T)) if inS and flat.shape[1] else float('nan')
        P(f"    Majorana-preserving gauge algebra dim {len(stab)}; Goldstones inside the bidoublet: rank {rS} (in the null space: residual {resid:.1e}); physical massless modes: {zeros - rS}")
        res.update(stab=len(stab), goldstone=rS, phys_massless=zeros - rS)
    # charges of the massive modes
    def charge(v):
        rho = sum(p * E for p, E in zip(v, Bb)); Qn = np.kron(Q_em, np.eye(n // N)) if n > N else Q_em
        return np.linalg.norm(Qn @ rho - rho @ Qn) / max(np.linalg.norm(rho), 1e-12)
    P(f"    |[Q_em, mode]| for the eigenmodes in order: {np.round([charge(vecH[:, i]) for i in range(nb)], 3)}")
    best = min(np.linalg.norm(V(np.zeros(nb))), 0)
    worst = min(V(10.0 * v / np.linalg.norm(v)) for v in rng.normal(size=(100, nb)))
    P(f"    V(0) = {V(np.zeros(nb)):+.1e}; min on the sphere |phi|=10: {worst:+.3e}")
    return res

# ---------- one-family Majorana-scale scan (N = 32) ----------
P("=== one-family Majorana-scale scan ===")
uA1 = real_basis([pi_CC(m, q) - pi_CC(m, q).conj().T for (m, q) in basis_AF], N)
kap_u, kap_d = 0.42, 0.907
D_dir1 = kap_u * E_up + kap_d * E_dn
scan = {}
for w in (0.0, 0.5, np.sqrt(2), 10.0, 100.0):
    D1 = D_dir1 + w * D_maj1 / np.sqrt(2)
    r = cl_potential(D1, piA, chi_p, N, f"one family, w = {w:.3g}, kappa = ({kap_u},{kap_d})", uA1, w * D_maj1 / np.sqrt(2))
    if r: scan[str(w)] = r; P(f"    sqrt(m^2) = {np.round(np.sqrt(np.clip(r['m2'], 0, None)), 4)}  (m_u = {kap_u*0.25:.4f}, m_d = {kap_d*0.25:.4f}, w = {w})")
out["scan"] = scan

# ---------- three families (N3 = 96) ----------
P("=== three families ===")
Nf = 3; I3 = np.eye(Nf); n3 = N * Nf
C3 = np.kron(C, I3); C3i = np.linalg.inv(C3)
J3 = lambda X: C3 @ np.conj(X) @ C3i
chi_p3 = np.kron(chi_p, I3); chi_m3 = np.kron(chi_m, I3); gamF3 = np.kron(chi, I3)
piA3 = [np.kron(a, I3) for a in piA]
uA3 = real_basis([np.kron(pi_CC(m, q) - pi_CC(m, q).conj().T, I3) for (m, q) in basis_AF], n3)
def dirac3(Yu, Yd):
    X = np.kron(Eu_LR, Yu) + np.kron(Eu_RL, Yu.conj().T) + np.kron(Ed_LR, Yd) + np.kron(Ed_RL, Yd.conj().T)
    return X + J3(X)
def majorana3(M):
    return np.kron(Kmaj, M) + np.kron(Kmaj_c, np.conj(M))
def checks(D):
    return dict(odd=close(D @ gamF3, -gamF3 @ D), krein=close(chi_m3 @ D.conj().T @ chi_m3, D), Jreal=close(J3(D), D))
def fmass3(D):
    res = {}
    for k, (pL, pR) in flav.items():
        PLm = np.kron(pL[:, None], I3); PRm = np.kron(pR[:, None], I3)
        blk = PLm.conj().T @ D @ PRm
        res[k] = np.round(np.linalg.svd(blk, compute_uv=False), 5).tolist()
    return res
# CKM
s12, s23, s13 = 0.2250, 0.0420, 0.0037; c12, c23, c13 = np.sqrt(1 - s12**2), np.sqrt(1 - s23**2), np.sqrt(1 - s13**2)
Vckm = np.array([[c12*c13, s12*c13, s13], [-s12*c23 - c12*s23*s13, c12*c23 - s12*s23*s13, s23*c13], [s12*s23 - c12*c23*s13, -c12*s23 - s12*c23*s13, c23*c13]], complex)
Uran = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))[0]
M0 = Uran.T @ np.diag([1.0, 0.5, 0.2]) @ Uran                                  # complex symmetric, singular values 1, 0.5, 0.2
M0 /= np.linalg.norm(M0)
configs = {
    "one family embedded": (kap_u * np.diag([1.0, 0, 0]), kap_d * np.diag([1.0, 0, 0]), np.sqrt(2) * np.diag([1.0, 0, 0]) / np.sqrt(2)),
    "degenerate families": (0.42 * I3, 0.907 * I3, np.sqrt(2) * I3 / np.sqrt(3) / np.sqrt(2)),
    "hierarchical, w = 1": (np.diag([6e-6, 3e-3, 1.0]), Vckm @ np.diag([1.3e-5, 2.5e-4, 1.25e-2]), 1.0 * M0),
    "hierarchical, w = 10": (np.diag([6e-6, 3e-3, 1.0]), Vckm @ np.diag([1.3e-5, 2.5e-4, 1.25e-2]), 10.0 * M0),
    "hierarchical, w = 100": (np.diag([6e-6, 3e-3, 1.0]), Vckm @ np.diag([1.3e-5, 2.5e-4, 1.25e-2]), 100.0 * M0),
}
res3 = {}
for label, (Yu, Yd, M) in configs.items():
    Dd = dirac3(Yu, Yd); Dm = majorana3(M); D = Dd + Dm
    ck = checks(D); P(f"[{label}] D_F checks {ck}; masses (singular values of the flavour blocks) {fmass3(Dd)}; |M| = {np.linalg.norm(M):.3f}")
    r = cl_potential(D, piA3, chi_p3, n3, label, uA3, Dm)
    if r:
        mt = max(fmass3(Dd)["u"])
        P(f"    sqrt(m^2) = {np.round(np.sqrt(np.clip(r['m2'], 0, None)), 5)}; / m_t = {np.round(np.sqrt(np.clip(r['m2'], 0, None)) / max(mt, 1e-12), 4)}")
        res3[label] = r
out["three_families"] = res3
json.dump(out, open("../results/cl3_numbers.json", "w"), indent=1, default=str)
P("saved ../results/cl3_numbers.json")
