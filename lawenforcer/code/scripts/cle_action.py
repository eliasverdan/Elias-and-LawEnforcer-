"""Connes-Lott-Elsner bosonic action for the derived Pati-Salam finite triple in reading A.
Finite triple (A_F, S, D_F), CC representation, J = J_+, finite Krein form chi_-; on the total space beta_tot = beta_M x chi_+,
so the finite trace form for the junk projection and the potential is <A,B>_K = Re Tr(chi_+ A^dag chi_+ B).
All prints prefixed '##'.
"""
import json
import numpy as np
import scipy.optimize as opt
import fst_check3 as F3
from fst_check3 import (N, chi, chi_p, chi_m, P16, P16b, C, Jconj, pi_CC, opp, basis_AF, piA, D_maj, e4, e2R, g4, g6, I8, I4, chi4,
                        decompose, close)

np.set_printoptions(precision=4, suppress=True, linewidth=160)
rng = np.random.default_rng(5)
out = {}
def P(*a): print("##", *a)
# ---------- helpers ----------
def vec(M): return np.concatenate([M.real.ravel(), M.imag.ravel()])
def unvec(v): return v[:N*N].reshape(N, N) + 1j * v[N*N:].reshape(N, N)
def real_basis(mats, tol=1e-8):
    if not mats: return []
    A = np.array([vec(m) for m in mats]); u, s, vt = np.linalg.svd(A, full_matrices=False)
    k = int(np.sum(s > tol * max(1.0, s[0]))); return [unvec(b) for b in vt[:k]]
def null_space(M, tol=1e-9):
    u, s, vt = np.linalg.svd(M, full_matrices=True)
    r = int(np.sum(s > tol * max(1.0, s[0]))) if s.size else 0
    return vt[r:].T
def kform(A, B): return np.trace(chi_p @ A.conj().T @ chi_p @ B).real
def eform(A, B): return np.trace(A.conj().T @ B).real
idx16 = np.where(np.abs(np.diag(P16)) > 0.5)[0]; idx16b = np.where(np.abs(np.diag(P16b)) > 0.5)[0]
def menu_general(Cc, beta, s_krein=+1, s_J=+1):
    Ci = np.linalg.inv(Cc); gens = []
    for i in idx16:
        for j in idx16b:
            for (r, c) in ((i, j), (j, i)):
                E = np.zeros((N, N), complex); E[r, c] = 1.0
                for Y in (E, 1j * E):
                    Z = (Y + s_krein * beta @ Y.conj().T @ beta) / 2; Z = (Z + s_J * Cc @ np.conj(Z) @ Ci) / 2; gens.append(Z)
    return real_basis(gens)
def proj_real(D, W): return sum(np.real(np.vdot(w, D)) * w for w in W) if W else 0 * D
def sub_where(W, cond_maps):
    if not W: return []
    A = np.vstack([np.array([vec(L(w)) for w in W]).T for L in cond_maps])
    ns = null_space(A); return real_basis([sum(c * w for c, w in zip(n, W)) for n in ns.T])
def commutant_iter(gens):
    Eij = [np.eye(N, dtype=complex)[:, [i]] @ np.eye(N, dtype=complex)[[j], :] for i in range(N) for j in range(N)]
    basis = Eij + [1j * e for e in Eij]
    for g in gens:
        A = np.array([vec(g @ b - b @ g) for b in basis]).T
        ns = null_space(A)
        basis = [sum(c * b for c, b in zip(n, basis)) for n in ns.T]
        if not basis: break
    return real_basis(basis) if basis else []

# ---------- charge generators ----------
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
T_3R, T_3L = np.kron(I8, T3R4), np.kron(I8, T3L4)
Q_em = T_3L + T_3R + T_BL
so6_S = [np.kron(x, I4) for x in so6_8]
dL = np.array([(E2L[:, k].conj() @ T3L4 @ E2L[:, k]) / 1j for k in range(2)]).real
nuL2, eL2 = E2L[:, int(np.argmax(dL))], E2L[:, int(np.argmin(dL))]
flav = {"nu": (np.kron(e4[3], nuL2), np.kron(e4[3], e2R[0])), "e": (np.kron(e4[3], eL2), np.kron(e4[3], e2R[1])),
        "u": (np.kron(e4[0], nuL2), np.kron(e4[0], e2R[0])), "d": (np.kron(e4[0], eL2), np.kron(e4[0], e2R[1]))}
def fmass(D): return {k: float(abs(pL.conj() @ D @ pR)) for k, (pL, pR) in flav.items()}

# ---------- the finite Dirac operator of reading A ----------
W66 = menu_general(C, chi_m)
bid = sub_where(W66, [lambda w, g=g: g @ w - w @ g for g in so6_S])
bid_neutral = sub_where(bid, [lambda w: Q_em @ w - w @ Q_em])
D_dirK = sum(rng.normal() * w for w in bid_neutral); D_dirK *= 1.0 / np.linalg.norm(D_dirK)
D_majK = proj_real(D_maj, W66)
D_F = D_dirK + D_majK
P(f"menu (J+,chi-) dim {len(W66)}; colour-singlet (1,2,2) dim {len(bid)}; neutral directions dim {len(bid_neutral)}; "
  f"D_dir (neutral, unit norm) anti-Hermitian {close(D_dirK, -D_dirK.conj().T)}; D_maj in menu, norm {np.linalg.norm(D_majK):.3f}, Hermitian {close(D_majK, D_majK.conj().T)}")
m0 = fmass(D_F)
P("fermion masses |<p_L|D_F|p_R>| at rho = 0:", {k: round(v, 4) for k, v in m0.items()}, "; charge-violating |<nu_L|D|e_R>| =", round(abs(flav["nu"][0].conj() @ D_F @ flav["e"][1]), 6))

# ---------- E1, E2: forms and junk for the generic D_F ----------
def forms_and_junk(D_F):
    Dcomm = [D_F @ a - a @ D_F for a in piA]
    one_forms = [piA[i] @ Dcomm[j] for i in range(40) for j in range(40)]
    M1 = np.array([vec(m) for m in one_forms]); u1, s1, vt1 = np.linalg.svd(M1, full_matrices=False)
    r1 = int(np.sum(s1 > 1e-8 * s1[0])); Om1 = [unvec(b) for b in vt1[:r1]]
    K1 = null_space(M1.T); prods = [Dcomm[i] @ Dcomm[j] for i in range(40) for j in range(40)]
    Jmat = K1.T @ np.array([vec(m) for m in prods]); uj, sj, vtj = np.linalg.svd(Jmat, full_matrices=False)
    rj = int(np.sum(sj > 1e-8 * max(1.0, sj[0]))); Junk = [unvec(b) for b in vtj[:rj]]
    Om2 = real_basis([w @ Dcomm[j] for w in Om1 for j in range(40)])
    return dict(M1=M1, Om1=Om1, K1=K1, prods=prods, Junk=Junk, Om2=Om2)
fj = forms_and_junk(D_F)
M1, Om1, K1, prods, Junk, Om2 = fj["M1"], fj["Om1"], fj["K1"], fj["prods"], fj["Junk"], fj["Om2"]
P(f"E1: dim_R pi(Omega^1_F) = {len(Om1)}; dim ker = {K1.shape[1]}; dim_R pi(Omega^2_F) = {len(Om2)}; dim_R junk = {len(Junk)}; dim Omega^2_D = {len(Om2) - len(Junk)}; junk ⊂ pi(Omega^2): {len(real_basis(Om2 + Junk)) == len(Om2)}")
Je = sub_where(Junk, [lambda w: chi_p @ w - w @ chi_p]); Jo = sub_where(Junk, [lambda w: chi_p @ w + w @ chi_p])
P(f"    junk: colour-even part dim {len(Je)}, colour-odd part dim {len(Jo)} (sum = {len(Je)+len(Jo)})")
out["dims"] = dict(Om1=len(Om1), Om2=len(Om2), junk=len(Junk), junk_even=len(Je), junk_odd=len(Jo))
GJK = np.array([[kform(a, b) for b in Junk] for a in Junk]); evK = np.linalg.eigvalsh((GJK + GJK.T) / 2)
nz = int(np.sum(np.abs(evK) <= 1e-9 * max(1.0, np.abs(evK).max())))
P(f"E2: Krein trace form on the junk: eigenvalues in [{evK.min():+.3e}, {evK.max():+.3e}]; {np.sum(evK > 1e-9)} positive, {np.sum(evK < -1e-9)} negative, {nz} zero -> non-degenerate: {nz == 0}")
out["E2"] = dict(pos=int(np.sum(evK > 1e-9)), neg=int(np.sum(evK < -1e-9)), zero=nz)
def make_proj(Junk, form):
    Wr = np.array([vec(w) for w in Junk]); Wf = np.array([vec(chi_p @ w @ chi_p) if form == "K" else vec(w) for w in Junk])
    G = Wf @ Wr.T; Gi = np.linalg.inv((G + G.T) / 2)
    return np.eye(2 * N * N) - Wr.T @ Gi @ Wf
PKm = make_proj(Junk, "K"); PEm = make_proj(Junk, "E")
Xt = sum(rng.normal() * w for w in Om2)
P(f"    projection check: max|<junk,P_K X>_K| = {max(abs(kform(w, unvec(PKm @ vec(Xt)))) for w in Junk):.1e}; max|<junk,P_E X>_E| = {max(abs(eform(w, unvec(PEm @ vec(Xt)))) for w in Junk):.1e}; P_K idempotent: {np.allclose(PKm @ PKm, PKm, atol=1e-8)}")

# ---------- E3: z scalar and gauge normalisation ----------
gen_left = [sum(rng.normal() * a for a in piA) for _ in range(2)]; gen_right = [opp(g) for g in gen_left]
zbasis = commutant_iter(gen_left + gen_right + [D_F]); z0 = commutant_iter(gen_left + gen_right)
P(f"E3: commutant of (pi(A), pi(A)^o, D_F): real dim {len(zbasis)} (2 = C.1 => z is a scalar); without D_F: {len(z0)} (8 = one complex scalar per bimodule block)")
su4_left = [pi_CC(0.5 * g6[a] @ g6[b] / np.sqrt(2), np.zeros((4, 4))) for a in range(6) for b in range(a + 1, 6)]
qLm = [pi_CC(np.zeros((8, 8)), q) for q in qL]; qRm = [pi_CC(np.zeros((8, 8)), q) for q in qR]
P4blk = (np.eye(8) + F3.chi6) / 2
P(f"    generator normalisation: Tr_4(T^2) for su(4) = {np.trace(P4blk @ (0.5 * g6[0] @ g6[1] / np.sqrt(2)) @ (0.5 * g6[0] @ g6[1] / np.sqrt(2))).real:.3f}, Tr_2(q^2) for su(2)_L = {np.trace(chi4L @ qL[0] @ qL[0]).real:.3f}")
gm = lambda gs: np.array([[kform(a, b) for b in gs] for a in gs])
g4m, gLm, gRm = gm(su4_left), gm(qLm), gm(qRm)
P(f"    gauge kinetic form <T,T>_K with Killing-normalised generators: su(4) diag {np.round(np.diag(g4m)[:3], 4)}..., su(2)_L diag {np.round(np.diag(gLm), 4)}, su(2)_R diag {np.round(np.diag(gRm), 4)}; "
  f"equal => g_4 = g_L = g_R; positive definite: {np.all(np.linalg.eigvalsh(g4m) > 1e-9) and np.all(np.linalg.eigvalsh(gLm) > 1e-9) and np.all(np.linalg.eigvalsh(gRm) > 1e-9)}")
out["E3"] = dict(z_dim=len(zbasis), z0_dim=len(z0), su4=float(np.diag(g4m)[0]), suL=float(np.diag(gLm)[0]), suR=float(np.diag(gRm)[0]))

# ---------- E4: the Connes-Lott field space and its kinetic metric ----------
Phys1 = sub_where(Om1, [lambda w: chi_p @ w.conj().T @ chi_p + w])
PhysJ = sub_where(Om1, [lambda w: chi_p @ w.conj().T @ chi_p + w, lambda w: w - Jconj(w)])
Pe = sub_where(Phys1, [lambda w: chi_p @ w - w @ chi_p]); Po = sub_where(Phys1, [lambda w: chi_p @ w + w @ chi_p])
Kmat = 4 * np.array([[kform(a, b) for b in Phys1] for a in Phys1]); evKin = np.linalg.eigvalsh((Kmat + Kmat.T) / 2)
P(f"E4: Krein-s.a. part of pi(Omega^1) (the Connes-Lott field space) dim {len(Phys1)} = colour-even {len(Pe)} + colour-odd {len(Po)}; "
  f"(elements of pi(Omega^1) that are also J-real: {len(PhysJ)}); kinetic metric 4<E,E>_K: {np.sum(evKin > 1e-9)} positive, {np.sum(evKin < -1e-9)} negative eigenvalues")
if Pe: decompose(Pe, "   colour-even (bidoublet-type) 1-forms")
if Po: decompose(Po, "   colour-odd (Sigma-type) 1-forms")
if Pe and Po:
    Ke = 4 * np.array([[kform(a, b) for b in Pe] for a in Pe]); Ko = 4 * np.array([[kform(a, b) for b in Po] for a in Po])
    P(f"    kinetic metric on colour-even: eigenvalues in [{np.linalg.eigvalsh(Ke).min():.3f},{np.linalg.eigvalsh(Ke).max():.3f}]; on colour-odd: [{np.linalg.eigvalsh(Ko).min():.3f},{np.linalg.eigvalsh(Ko).max():.3f}]")
P(f"    colour-even part anti-Hermitian: {all(close(w, -w.conj().T) for w in Pe)}; colour-odd part Hermitian: {all(close(w, w.conj().T) for w in Po)}")
out["E4"] = dict(dim=len(Phys1), even=len(Pe), odd=len(Po), kin_pos=int(np.sum(evKin > 1e-9)), kin_neg=int(np.sum(evKin < -1e-9)))

# ---------- E5 and diagnostics: potential on the bidoublet for several Dirac-block configurations ----------
def entries(D):
    return np.array([flav["nu"][0].conj() @ D @ flav["nu"][1], flav["e"][0].conj() @ D @ flav["e"][1]])
Mn = np.array([entries(w) for w in bid_neutral]).T
Mr = np.vstack([Mn.real, Mn.imag])
up_dirs = null_space(Mr[[1, 3], :]); dn_dirs = null_space(Mr[[0, 2], :])
E_up = sum(c * w for c, w in zip(up_dirs[:, 0], bid_neutral)); E_up /= np.linalg.norm(E_up)
E_dn = sum(c * w for c, w in zip(dn_dirs[:, 0], bid_neutral)); E_dn /= np.linalg.norm(E_dn)
P(f"neutral bidoublet directions: up-type dim {up_dirs.shape[1]}, down-type dim {dn_dirs.shape[1]}; E_up masses {({k: round(v,3) for k,v in fmass(E_up).items()})}, E_dn masses {({k: round(v,3) for k,v in fmass(E_dn).items()})}")
uA = real_basis([pi_CC(m, q) - pi_CC(m, q).conj().T for (m, q) in basis_AF])
def analyse(D_F, label):
    f = forms_and_junk(D_F); M1, Om1, prods, Junk, Om2 = f["M1"], f["Om1"], f["prods"], f["Junk"], f["Om2"]
    GJK = np.array([[kform(a, b) for b in Junk] for a in Junk]); evK = np.linalg.eigvalsh((GJK + GJK.T) / 2)
    nz = int(np.sum(np.abs(evK) <= 1e-9 * max(1.0, np.abs(evK).max())))
    Pm = make_proj(Junk, "K")
    Phys1 = sub_where(Om1, [lambda w: chi_p @ w.conj().T @ chi_p + w]); Bb = sub_where(Phys1, [lambda w: chi_p @ w - w @ chi_p]); nb = len(Bb)
    P(f"[{label}] masses {({k: round(v, 4) for k, v in fmass(D_F).items()})}; dim pi(Omega^1) {len(Om1)}, pi(Omega^2) {len(Om2)}, junk {len(Junk)}, Omega^2_D {len(Om2) - len(Junk)}; Krein form on junk: zero eigenvalues {nz}; bidoublet field dim {nb}")
    if nb == 0 or nz > 0: return None
    pinv1 = np.linalg.pinv(M1.T, rcond=1e-8)
    dB = [sum(ci * p for ci, p in zip(pinv1 @ vec(E), prods)) for E in Bb]
    A = [unvec(Pm @ vec(d)) for d in dB]; B = [[unvec(Pm @ vec(Bb[k] @ Bb[l])) for l in range(nb)] for k in range(nb)]
    T2 = np.array([[kform(A[k], A[l]) for l in range(nb)] for k in range(nb)])
    T3 = np.array([[[kform(A[k], B[l][m]) for m in range(nb)] for l in range(nb)] for k in range(nb)])
    T4 = np.array([[[[kform(B[k][l], B[m][n]) for n in range(nb)] for m in range(nb)] for l in range(nb)] for k in range(nb)])
    V = lambda phi: 4 * (phi @ T2 @ phi + 2 * np.einsum('klm,k,l,m->', T3, phi, phi, phi) + np.einsum('klmn,k,l,m,n->', T4, phi, phi, phi, phi))
    Kb = 4 * np.array([[kform(a, b) for b in Bb] for a in Bb])
    H0 = 8 * (T2 + T2.T) / 2; evH, vecH = np.linalg.eigh(H0)
    odd_after = max(np.linalg.norm((a - chi_p @ a @ chi_p) / 2) for a in A)
    P(f"    Hessian at rho=0: eigenvalues {np.round(evH, 4)}; colour-odd part of P(dE): {odd_after:.1e}; kinetic metric eigenvalues [{np.linalg.eigvalsh(Kb).min():.3f}, {np.linalg.eigvalsh(Kb).max():.3f}]")
    Bmat = np.array([vec(b) for b in Bb]); Pb = Bmat.T @ Bmat
    gd = [vec(D_F @ X - X @ D_F) for X in uA]
    inside = [g for g in gd if np.linalg.norm(g - Pb @ g) < 1e-8 and np.linalg.norm(g) > 1e-9]
    n_out = sum(1 for g in gd if np.linalg.norm(g - Pb @ g) >= 1e-8)
    Gcoef = np.array([Bmat @ g for g in inside]) if inside else np.zeros((0, nb))
    rG = int(np.linalg.matrix_rank(Gcoef, tol=1e-8)) if inside else 0
    flat = vecH[:, np.abs(evH) < 1e-8]
    if rG:
        uG, sG, vtG = np.linalg.svd(Gcoef, full_matrices=False); Gs = vtG[:rG]
        pf = flat - Gs.T @ (Gs @ flat); u_, s_, vt_ = np.linalg.svd(pf, full_matrices=False); phys_flat = u_[:, s_ > 1e-8]
    else:
        phys_flat = flat
    P(f"    flat directions at rho=0: {flat.shape[1]}; gauge directions [D_F,u(A_F)] lying inside the bidoublet: rank {rG} (generators with components outside the bidoublet: {n_out}); physical flat directions: {phys_flat.shape[1]}")
    # gauge subgroup preserving the Majorana line: X in u(A_F) with [D_maj, X] = 0; its Goldstones [D_F, X] lie in the bidoublet
    Dm = proj_real(D_F, [D_majK / np.linalg.norm(D_majK)]) if np.linalg.norm(D_majK) > 0 else 0 * D_F
    stab = sub_where(uA, [lambda X: Dm @ X - X @ Dm])
    gS = [vec(D_F @ X - X @ D_F) for X in stab]
    inS = [g for g in gS if np.linalg.norm(g) > 1e-9 and np.linalg.norm(g - Pb @ g) < 1e-8]
    rS = int(np.linalg.matrix_rank(np.array([Bmat @ g for g in inS]), tol=1e-8)) if inS else 0
    # are these Goldstones inside the Hessian null space?
    if inS and flat.shape[1]:
        Gc = np.array([Bmat @ g for g in inS]); res_flat = np.linalg.norm(Gc.T - flat @ (flat.T @ Gc.T)) / max(np.linalg.norm(Gc), 1e-12)
    else:
        res_flat = float('nan')
    P(f"    Majorana-line-preserving gauge algebra: dim {len(stab)}; its Goldstone directions inside the bidoublet: rank {rS}; contained in the Hessian null space (relative residual {res_flat:.1e}); physical massless modes = {flat.shape[1] - rS}")
    def charge(v):
        rho = sum(p * E for p, E in zip(v, Bb)); c = Q_em @ rho - rho @ Q_em
        return np.linalg.norm(c) / max(np.linalg.norm(rho), 1e-12)
    P(f"    |[Q_em, mode]|/|mode| for the Hessian eigenmodes in order: {np.round([charge(vecH[:, i]) for i in range(nb)], 3)}")
    for j in range(phys_flat.shape[1]):
        v = phys_flat[:, j]; line = []
        for s in (-1.0, -0.5, 0.5, 1.0):
            rho = sum(p * E for p, E in zip(s * v, Bb)); mm = fmass(D_F + rho)
            line.append((s, round(float(V(s * v)), 6), round(mm["u"], 3), round(mm["d"], 3)))
        P(f"    along physical flat direction {j}: (s, V, m_u, m_d) = {line}")
    Dd = D_F - proj_real(D_F, [D_majK / np.linalg.norm(D_majK)])
    cD = Bmat @ vec(Dd); inb = np.linalg.norm(Bmat.T @ cD - vec(Dd)) < 1e-8
    P(f"    Dirac block inside the bidoublet field space: {inb}; V(t D_dir) for t = -1, -0.5, 0.5, 1: {[round(float(V(t * cD)), 6) for t in (-1.0, -0.5, 0.5, 1.0)] if inb else 'n/a'}; masses at t=-1 (Dirac block switched off): {({k: round(v,3) for k,v in fmass(D_F - Dd).items()}) if inb else 'n/a'}")
    m2 = np.sort(np.linalg.eigvals(np.linalg.inv(2 * Kb) @ H0).real)
    m = fmass(D_F); mu, md = m["u"], m["d"]
    P(f"    scalar masses at rho=0: sqrt(m^2) = {np.round(np.sqrt(np.clip(m2, 0, None)), 4)}; / m_u: {np.round(np.sqrt(np.clip(m2, 0, None)) / max(mu, 1e-12), 3)}; / m_d: {np.round(np.sqrt(np.clip(m2, 0, None)) / max(md, 1e-12), 3)}; sqrt(m_u^2+m_d^2) = {np.sqrt(mu**2+md**2):.4f}")
    best = min(opt.minimize(V, rng.normal(size=nb) * 0.7, method="BFGS", options=dict(gtol=1e-12, maxiter=5000)).fun for _ in range(20))
    worst = min(V(10.0 * v / np.linalg.norm(v)) for v in rng.normal(size=(200, nb)))
    P(f"    V >= 0 with V(0) = 0: global min found {best:+.2e}; min on the sphere |phi| = 10: {worst:+.3e}")
    return dict(evH=evH.tolist(), flat=int(flat.shape[1]), goldstone=rG, phys_flat=int(phys_flat.shape[1]), m2=m2.tolist(), masses=m, junk=len(Junk), Om2=len(Om2))
res = {}
res["generic (seed 5)"] = analyse(D_F, "generic (seed 5)")
import os
if os.environ.get("CLE_QUICK") != "1": res["degenerate m_u = m_d"] = analyse((E_up + E_dn) / np.sqrt(2) + D_majK, "degenerate m_u = m_d")
if os.environ.get("CLE_QUICK") != "1": res["single doublet m_d = 0"] = analyse(E_up + D_majK, "single doublet m_d = 0")
if os.environ.get("CLE_QUICK") != "1": res["m_d = 3 m_u"] = analyse((E_up + 3 * E_dn) / np.sqrt(10) + D_majK, "m_d = 3 m_u")
if os.environ.get("CLE_QUICK") != "1": res["no Majorana line"] = analyse(D_dirK, "no Majorana line (Dirac block only)")
out["configs"] = res
json.dump(out, open("../results/cle_numbers.json", "w"), indent=1, default=str)
P("saved ../results/cle_numbers.json")
