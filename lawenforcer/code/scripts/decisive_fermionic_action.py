"""Decisive computation: the one-family fermionic action on the total Lorentzian almost-commutative space
Cl(1,3) (x)^ Cl(6,4), for the four fibre readings (J_F, beta_F), with BBB's physical-state projection.
Two candidate forms: CCM Grassmann J-bilinear 1/2 (J Psi, D Psi) and the Elsner/BBB sesquilinear Krein form (Psi, D Psi)
with Psi = (1+J) Psi_p.  All prints are prefixed '##'.
"""
import json
import numpy as np
from scipy.linalg import expm
import fst_check3 as F3
from fst_check3 import (N, Gam, chi, chi_p, chi_m, P16, P16b, P4, P4b, C, g4, I8, I4, e4, e2R, l_segre, D_dir, D_maj,
                        decompose, close, chi4)
from fst_check import hermitian_gammas

np.set_printoptions(precision=4, suppress=True, linewidth=160)
rng = np.random.default_rng(5)
out = {}
def P(*a):
    print("##", *a)
gamF = chi
Cp, Cm = C, gamF @ C
# ---------------- helpers (as in test1) ----------------
def sign_of(A, B, name=""):
    if close(A, B): return +1
    if close(A, -B): return -1
    raise ValueError(f"{name}: neither equal nor opposite")
def signs(Cmat, eta, ch):
    n = Cmat.shape[0]
    eps = sign_of(Cmat @ np.conj(Cmat), np.eye(n)); epp = sign_of(Cmat @ np.conj(ch), ch @ Cmat)
    kappa = eps * sign_of(Cmat @ np.conj(eta), eta @ Cmat); kpp = epp * sign_of(eta @ ch, ch @ eta)
    return eps, epp, kappa, kpp
def prod(ms, n):
    Pm = np.eye(n, dtype=complex)
    for m in ms: Pm = Pm @ m
    return Pm
def paper_chi(G, p, q): return (1j) ** ((p - q) // 2) * prod(G, G[0].shape[0])
def paper_etas(G, p, q, ch):
    n = G[0].shape[0]
    Ms = prod([g for g in G if close(g, g.conj().T)], n); Mas = prod([g for g in G if close(g, -g.conj().T)], n)
    return (1j) ** (q * (q - 1) // 2) * np.linalg.matrix_power(ch, q) @ Mas, (1j) ** (p * (p + 1) // 2) * np.linalg.matrix_power(ch, p) @ Ms
def find_J(G):
    n = G[0].shape[0]
    imag = [g for g in G if close(np.conj(g), -g)]; real = [g for g in G if close(np.conj(g), g)]
    ch = paper_chi(G, sum(close(g, g.conj().T) for g in G), sum(close(g, -g.conj().T) for g in G))
    found = {}
    for base in (prod(imag, n), ch @ prod(imag, n), prod(real, n), ch @ prod(real, n)):
        for ph in (1, 1j):
            Cc = ph * base
            if not close(np.conj(Cc), Cc): continue
            for s in (+1, -1):
                if all(close(Cc @ np.conj(g) @ np.linalg.inv(Cc), s * g) for g in G): found.setdefault(s, Cc)
    return found
def parity(X, ch): return 0 if close(ch @ X, X @ ch) else 1
def parity_anti(Cc, ch): return 0 if close(Cc @ np.conj(ch), ch @ Cc) else 1
def real_basis(mats, n, tol=1e-8):
    A = np.array([np.concatenate([m.real.ravel(), m.imag.ravel()]) for m in mats])
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    k = int(np.sum(s > tol * max(1.0, s[0])))
    return [b[:n * n].reshape(n, n) + 1j * b[n * n:].reshape(n, n) for b in vt[:k]]
def proj_real(D, W):
    return sum(np.real(np.vdot(w, D)) * w for w in W) if W else 0 * D
idx16 = np.where(np.abs(np.diag(P16)) > 0.5)[0]; idx16b = np.where(np.abs(np.diag(P16b)) > 0.5)[0]
def menu_general(Cc, beta, s_krein=+1, s_J=+1):
    """real basis of {X odd on S_F : beta X^dag beta = s_krein X, Cc conj(X) Cc^-1 = s_J X}."""
    Ci = np.linalg.inv(Cc); gens = []
    for i in idx16:
        for j in idx16b:
            for (r, c) in ((i, j), (j, i)):
                E = np.zeros((N, N), complex); E[r, c] = 1.0
                for Y in (E, 1j * E):
                    Z = (Y + s_krein * beta @ Y.conj().T @ beta) / 2
                    Z = (Z + s_J * Cc @ np.conj(Z) @ Ci) / 2
                    gens.append(Z)
    return real_basis(gens, N)

# ---------------- base Cl(1,3), West coast ----------------
g4h = hermitian_gammas(4)
gst = [g4h[0]] + [1j * g for g in g4h[1:]]
chi_st = paper_chi(gst, 1, 3)
Jst = find_J(gst); C_M = Jst[-1]                         # J_- of Cl(1,3)
eta_p_st, _ = paper_etas(gst, 1, 3, chi_st); beta_M = eta_p_st   # = -gamma_0
eta4 = np.diag([1.0, -1.0, -1.0, -1.0])
P("base: beta_M = (%+d) gamma_0 ; J_M^2 = %+d ; signs (eps,eps'',kappa,kappa'') = %s" % (sign_of(beta_M, gst[0]), sign_of(C_M @ np.conj(C_M), np.eye(4)), signs(C_M, beta_M, chi_st)))
w_, V_ = np.linalg.eigh(chi_st); u_minus = V_[:, w_ < 0]; u_plus = V_[:, w_ > 0]     # 4x2 each, chi_M = -1 / +1
# random Spin+(1,3) element and its Lorentz matrix
def spin_element(scale=0.4):
    om = rng.normal(size=(4, 4)) * scale; om = om - om.T
    X = sum(om[a, b] * 0.25 * (gst[a] @ gst[b] - gst[b] @ gst[a]) for a in range(4) for b in range(4))
    S = expm(X)
    # Lambda: S gamma^mu S^-1 = Lambda^mu_nu gamma^nu  (gamma^mu = eta^{mu nu} gamma_nu ; use lower-index gammas: S gamma_mu S^-1 = L_mu^nu gamma_nu)
    Ls = np.array([np.linalg.lstsq(np.array([g.ravel() for g in gst]).T, (S @ gst[m] @ np.linalg.inv(S)).ravel(), rcond=None)[0] for m in range(4)])
    return S, Ls.real
S_L, Lam = spin_element()
P("Spin+(1,3) test element: Lambda^T eta Lambda = eta: %s ; S^dag gamma_0 S = gamma_0 (Krein-unitary): %s ; [S, chi_M] = 0: %s"
  % (close(Lam @ eta4 @ Lam.T, eta4) or close(Lam.T @ eta4 @ Lam, eta4), close(S_L.conj().T @ gst[0] @ S_L, gst[0]), close(S_L @ chi_st, chi_st @ S_L)))

# ---------------- fibre flavour states ----------------
chi4L = (np.eye(4) + chi4) / 2
idxL = np.where(np.abs(np.diag(chi4L)) > 0.5)[0]; e2L = [np.eye(4)[:, i].astype(complex) for i in idxL]
# T3L on the 2_L (potential.py construction) to label nu_L, e_L
eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]
def M4(a, b): return 0.5 * g4[a] @ g4[b] if a < b else -0.5 * g4[b] @ g4[a]
qA = [0.5 * (M4(j, k) + M4(0, i)) for (i, j, k) in eps3]; qB = [0.5 * (M4(j, k) - M4(0, i)) for (i, j, k) in eps3]
qL, qR = (qA, qB) if np.linalg.norm(chi4L @ qA[0] @ chi4L) > 1e-6 else (qB, qA)
E2L = np.array(e2L).T; E2R = np.array(e2R).T
def fit(gens, target, block):
    A = np.array([block(g).ravel() for g in gens]).T
    x, *_ = np.linalg.lstsq(np.vstack([A.real, A.imag]), np.concatenate([target.ravel().real, target.ravel().imag]), rcond=None)
    return sum(xc * g for xc, g in zip(x, gens))
T3L4 = fit(qL, 0.5j * np.diag([1.0, -1.0]), lambda g: E2L.conj().T @ g @ E2L)
dL = np.array([(e2L[k].conj() @ T3L4 @ e2L[k]) / 1j for k in range(2)]).real
nuL2, eL2 = e2L[int(np.argmax(dL))], e2L[int(np.argmin(dL))]
flav = {}
for I in range(4):
    lab = "lep" if I == 3 else f"q{I+1}"
    flav[f"{lab}_upL"] = np.kron(e4[I], nuL2); flav[f"{lab}_dnL"] = np.kron(e4[I], eL2)
    flav[f"{lab}_upR"] = np.kron(e4[I], e2R[0]); flav[f"{lab}_dnR"] = np.kron(e4[I], e2R[1])
pL_states = [flav[k] for k in flav if k.endswith("L")]; pR_states = [flav[k] for k in flav if k.endswith("R")]
assert all(close(gamF @ v, v) for v in pL_states) and all(close(gamF @ v, -v) for v in pR_states)
# physical particle basis: u_+ (x) (4,2,1)  +  u_- (x) (4,1,2)
Bp = np.hstack([np.kron(u_plus[:, [a]], v[:, None]) for a in range(2) for v in pL_states] +
               [np.kron(u_minus[:, [a]], v[:, None]) for a in range(2) for v in pR_states])   # 128 x 32
assert close(Bp.conj().T @ Bp, np.eye(32))
names = [f"+{a}|{k}" for a in range(2) for k in flav if k.endswith("L")] + [f"-{a}|{k}" for a in range(2) for k in flav if k.endswith("R")]

# ================= loop over the four fibre readings =================
pairs = {"(J+,chi+) (2,6)": (Cp, chi_p), "(J+,chi-) (6,6)": (Cp, chi_m), "(J-,chi+) (6,2)": (Cm, chi_p), "(J-,chi-) (2,2)": (Cm, chi_m)}
GT = [np.kron(g, np.eye(N)) for g in gst] + [np.kron(chi_st, g) for g in Gam]
chi_tot = np.kron(chi_st, gamF)
Pphys = (np.eye(4 * N) + chi_tot) / 2
idx_phys = np.where(np.abs(np.diag(Pphys)) > 0.5)[0]
for name, (C2, eta2) in pairs.items():
    P(f"================= fibre reading {name} =================")
    kF = signs(C2, eta2, gamF)[2]
    W = menu_general(C2, eta2)                                   # the finite menu
    # colour-singlet (1,2,2) subspace of the menu: elements commuting with the so(6) bivectors on S
    so6_S = [np.kron(0.5 * F3.g6[a] @ F3.g6[b], I4) for a in range(6) for b in range(a + 1, 6)]
    Acs = np.vstack([np.array([(X @ w - w @ X).ravel() for w in W]).T for X in so6_S])
    Acs = np.vstack([Acs.real, Acs.imag]); u_, s_, vt_ = np.linalg.svd(Acs, full_matrices=False)
    ns_cs = vt_[int(np.sum(s_ > 1e-8 * max(1.0, s_[0]))):]
    Wsing = [sum(c * w for c, w in zip(n, W)) for n in ns_cs]
    rng_d = np.random.default_rng(5)
    D_dirK = sum(rng_d.normal() * w for w in Wsing) if Wsing else 0 * W[0]
    D_dirK *= 2.0 / max(np.linalg.norm(D_dirK), 1e-300)
    Dmaj = proj_real(D_maj, W); Dmaj_i = proj_real(1j * D_maj, W)
    D_majK = Dmaj if np.linalg.norm(Dmaj) > 1e-9 else Dmaj_i
    D_F = D_dirK + D_majK
    P(f"finite menu dim {len(W)} (kappa_F = {kF:+d}); colour-singlet (1,2,2) subspace dim {len(Wsing)} (Dirac block taken there, seed 5, norm 2); "
      f"|proj D_maj| = {np.linalg.norm(Dmaj):.3f}, |proj iD_maj| = {np.linalg.norm(Dmaj_i):.3f}  -> Majorana line {'present' if np.linalg.norm(D_majK) > 1e-9 else 'ABSENT'}")
    P(f"    Euclidean D_dir in menu: {np.linalg.norm(proj_real(D_dir, W) - D_dir) < 1e-9}; i D_dir in menu: {np.linalg.norm(proj_real(1j*D_dir, W) - 1j*D_dir) < 1e-9}; "
      f"chi_- D_dir in menu: {np.linalg.norm(proj_real(chi_m @ D_dir, W) - chi_m @ D_dir) < 1e-9}; chi_+ D_dir in menu: {np.linalg.norm(proj_real(chi_p @ D_dir, W) - chi_p @ D_dir) < 1e-9}")
    ksJ = set(sign_of(C2 @ np.conj(g) @ np.linalg.inv(C2), g) for g in Gam)
    # ---- composition (paper eqs 7-9) ----
    C1, eta1, chi1, chi2 = C_M, beta_M, chi_st, gamF
    aJ1, aJ2 = parity_anti(C1, chi1), parity_anti(C2, chi2); ae1, ae2 = parity(eta1, chi1), parity(eta2, chi2)
    A = C1 @ np.linalg.matrix_power(np.conj(chi1), aJ2); B = C2 @ np.linalg.matrix_power(np.conj(chi2), aJ1)
    pB = parity_anti(B, chi2); Ap = A @ np.linalg.matrix_power(np.conj(chi1), pB)
    CJ = np.kron(Ap, B)
    E1 = eta1 @ np.linalg.matrix_power(chi1, ae2); E2 = eta2 @ np.linalg.matrix_power(chi2, ae1); pE2 = parity(E2, chi2)
    ph = (1j) ** (ae1 * ae2); bM = ph * E1 @ np.linalg.matrix_power(chi1, pE2); bF = E2
    beta = np.kron(bM, bF)
    sg = signs(CJ, beta, chi_tot); eps_t, epp_t, kap_t, kpp_t = sg
    TABLE1 = {(1, 1): 0, (-1, -1): 2, (-1, 1): 4, (1, -1): 6}
    P(f"total signs (eps,eps'',kappa,kappa'') = {sg} -> (m,n) = ({TABLE1[(kap_t, kpp_t)]},{TABLE1[(eps_t, epp_t)]}); eps*kappa = {eps_t*kap_t:+d}; "
      f"beta_tot = (base {'+' if sign_of(bM, gst[0]) > 0 else '-'}gamma_0) (x) (fibre {'chi_+' if close(bF, chi_p) or close(bF, -chi_p) else 'chi_-'})")
    # ---- F1 ----
    Dm = np.kron(chi_st, D_F)
    Kin = [np.kron(1j * g, np.eye(N)) for g in gst]
    Jc = lambda X: CJ @ np.conj(X) @ np.linalg.inv(CJ)
    kr = lambda X: beta @ X.conj().T @ beta
    P("F1: mass op odd %s, Krein-s.a. %s, J-commuting %s ; i gamma^mu (x) 1: odd %s, Krein-ANTI-s.a. %s, J-commuting %s" % (
        close(Dm @ chi_tot, -chi_tot @ Dm), close(kr(Dm), Dm), close(Jc(Dm), Dm),
        all(close(K @ chi_tot, -chi_tot @ K) for K in Kin), all(close(kr(K), -K) for K in Kin), all(close(Jc(K), K) for K in Kin)))
    # ---- F2 ----
    ks = set(sign_of(beta @ g.conj().T @ beta, g) for g in GT)
    def jsign(g):
        X = CJ @ np.conj(g) @ np.linalg.inv(CJ)
        return +1 if close(X, g) else (-1 if close(X, -g) else 0)
    kJ = set(jsign(g) for g in GT)
    P(f"F2: Krein signs of the 14 gammas under beta_tot: {sorted(ks)} -> Krein form Spin(7,7)-uniform: {len(ks) == 1}; "
      f"J_tot vs the 14 gammas: {sorted(kJ)} -> Clifford-compatible real structure of Cl(7,7): {len(kJ) == 1 and 0 not in kJ}")
    # ---- F3 ----
    Nkin = Bp.conj().T @ beta @ np.kron(gst[0], np.eye(N)) @ Bp
    evN = np.linalg.eigvalsh((Nkin + Nkin.conj().T) / 2)
    psi = Bp @ (rng.normal(size=32) + 1j * rng.normal(size=32))
    Jpsi = CJ @ np.conj(psi)
    kvec = rng.normal(size=4); Dk = sum(kvec[m] * np.kron(gst[m], np.eye(N)) for m in range(4))
    Dmd = np.kron(chi_st, D_dirK)                                  # Dirac-block mass operator (particle -> particle)
    r_mass = (np.vdot(Jpsi, beta @ Dmd @ Jpsi)) / (np.vdot(psi, beta @ Dmd @ psi))
    Ak = sum(kvec[m] * Kin[m] for m in range(4))                   # i gamma.k (x) 1 : Krein-anti-self-adjoint, J-commuting
    r_kin = (np.vdot(Jpsi, beta @ Ak @ Jpsi)) / (np.vdot(psi, beta @ Ak @ psi))
    P(f"F3: kinetic metric N = beta(gamma_0 x 1) on physical particles: eigenvalues in [{evN.min():+.3f}, {evN.max():+.3f}] "
      f"({np.sum(evN > 0)} positive, {np.sum(evN < 0)} negative) -> {'DEFINITE (overall sign conventional)' if np.sum(evN > 0) * np.sum(evN < 0) == 0 else 'INDEFINITE: ghost chirality'}")
    P(f"    (J psi, A J psi)/(psi, A psi): Dirac-mass operator {r_mass.real:+.3f} (expect eps*kappa = {eps_t*kap_t:+d}); "
      f"Krein-anti-self-adjoint i gamma.k x 1: {r_kin.real:+.3f} (expect -eps*kappa = {-eps_t*kap_t:+d}; for the operator i gamma.d the sign is +eps*kappa)")
    # ---- F4 ----
    SL = np.kron(S_L, np.eye(N))
    inv_mass = close(SL.conj().T @ beta @ Dm @ SL, beta @ Dm)
    # kinetic covariance: S^dag beta (gamma_mu x 1) S = beta (S^-1 gamma_mu S x 1) = sum_nu (Lambda^-1)_mu^nu beta (gamma_nu x 1)
    Kb = [beta @ np.kron(gst[n], np.eye(N)) for n in range(4)]
    Lfit = np.array([np.linalg.lstsq(np.array([k.ravel() for k in Kb]).T, (SL.conj().T @ Kb[m] @ SL).ravel(), rcond=None)[0] for m in range(4)])
    resid = max(np.linalg.norm(SL.conj().T @ Kb[m] @ SL - sum(Lfit[m, n] * Kb[n] for n in range(4))) for m in range(4))
    Lr = Lfit.real
    cov = resid < 1e-8 and np.max(np.abs(Lfit.imag)) < 1e-8 and (close(Lr @ eta4 @ Lr.T, eta4) or close(Lr.T @ eta4 @ Lr, eta4))
    cov_inv = close(Lr, np.linalg.inv(Lam)) or close(Lr, np.linalg.inv(Lam).T) or close(Lr, Lam) or close(Lr, Lam.T)
    commJ = close(CJ @ np.conj(SL), SL @ CJ)
    P(f"F4: Spin+(1,3): mass form invariant {inv_mass}; kinetic form covariant (transforms by a Lorentz matrix, residual {resid:.1e}) {cov}, "
      f"that matrix is Lambda^{{-1}} or Lambda: {cov_inv}; [S x 1, J_tot] = 0: {commJ}")
    # ---- F5 ----
    Mb = CJ.conj().T @ beta                                       # bilinear (J xi, . eta) = xi^T Mb (.) eta
    M0 = (Mb @ Dm)[np.ix_(idx_phys, idx_phys)]
    M1 = [(Mb @ np.kron(g, np.eye(N)))[np.ix_(idx_phys, idx_phys)] for g in gst]
    def symtype(M):
        s, a = np.linalg.norm(M + M.T), np.linalg.norm(M - M.T)
        return ("symmetric" if a < 1e-9 * max(1, s) else "antisymmetric" if s < 1e-9 * max(1, a) else "mixed"), s, a
    t0 = symtype(M0); t1 = [symtype(M)[0] for M in M1]
    P(f"F5: J-bilinear on H^phys: mass matrix M0 is {t0[0]} (|M0| = {np.linalg.norm(M0):.3f}); kinetic matrices M1^mu are {t1}; "
      f"Grassmann survival: mass needs antisymmetric, kinetic needs symmetric -> CCM form has kinetic: {t1[0]=='symmetric'}, masses: {t0[0]=='antisymmetric'}")
    # ---- F6: Dirac masses in the sesquilinear form ----
    MD = Bp.conj().T @ beta @ Dm @ Bp                             # 32x32, should be Hermitian
    P(f"F6: sesquilinear mass form on physical particles Hermitian: {close(MD, MD.conj().T)}; blocks: LL {np.linalg.norm(MD[:16,:16]):.2e}, RR {np.linalg.norm(MD[16:,16:]):.2e}, LR {np.linalg.norm(MD[:16,16:]):.3f}")
    # per-flavour masses: pair (+a|X_L) with (-b|X_R): 2x2 base block times the flavour matrix element
    def mass_entry(kL, kR):
        blk = np.array([[MD[names.index(f"+{a}|{kL}"), names.index(f"-{b}|{kR}")] for b in range(2)] for a in range(2)])
        return np.linalg.svd(blk, compute_uv=False)
    fl = ["lep_up", "lep_dn", "q1_up", "q1_dn"]
    P("    |m| (singular values of the 2x2 base block) for nu, e, u, d:", [np.round(mass_entry(f + "L", f + "R"), 4).tolist() for f in fl],
      "; charge-violating nu_L-e_R entry:", np.round(mass_entry("lep_upL", "lep_dnR"), 4).tolist())
    # Lorentz structure of the base block: B_X = c_X * (u_+^dag gamma_0 u_-) + residual  (u_+^dag gamma_0 u_- is the Dirac structure psi-bar psi)
    base_sc = u_plus.conj().T @ gst[0] @ u_minus
    for f in fl:
        blk = np.array([[MD[names.index(f"+{a}|{f}L"), names.index(f"-{b}|{f}R")] for b in range(2)] for a in range(2)])
        cX = np.vdot(base_sc, blk) / np.vdot(base_sc, base_sc)
        P(f"    {f}: base block = c * (u_+^dag gamma_0 u_-) with c = {cX:.4f} (|c| = {abs(cX):.4f}), residual {np.linalg.norm(blk - cX * base_sc):.1e}  -> standard Dirac mass psi-bar m psi with complex m (chiral phase arg m)")
    # ---- F7: Majorana cross term ----
    Mcross = (Bp.T @ Mb @ Dm @ Bp)                                # bilinear Psi_p^T Mcross Psi_p  (cross term (J Psi_p, D Psi_p))
    tc = symtype(Mcross)
    nuR = [names.index(f"-{b}|lep_upR") for b in range(2)]
    MnuR = Mcross[np.ix_(nuR, nuR)]
    others = np.linalg.norm(Mcross) ** 2 - np.linalg.norm(MnuR) ** 2
    # Lorentz invariance of the nu_R block: S_- ^T MnuR S_- = MnuR with S_- the chi_M=-1 block of S in the u_minus basis
    Sm = u_minus.conj().T @ S_L @ u_minus
    invM = close(Sm.T @ MnuR @ Sm, MnuR) if np.linalg.norm(MnuR) > 1e-9 else None
    # compare with the base Majorana matrix C_M^dag beta_M restricted to u_-
    Cbase = (u_minus.T @ C_M.conj().T @ beta_M @ u_minus)
    P(f"F7: J-cross term (J Psi_p, D Psi_p): {tc[0]} ; nu_R x nu_R block norm {np.linalg.norm(MnuR):.3f} (all other entries: {np.sqrt(max(others,0)):.1e}); "
      f"block antisymmetric: {close(MnuR, -MnuR.T)}; Spin+(1,3)-invariant: {invM}; proportional to the base Majorana matrix (C_M^dag beta_M)|_-: "
      f"{close(MnuR / (MnuR[0,1] if abs(MnuR[0,1])>1e-9 else 1), Cbase / (Cbase[0,1] if abs(Cbase[0,1])>1e-9 else 1)) if np.linalg.norm(MnuR) > 1e-9 else 'n/a'}")
    # ---- F8: total-space Lorentz-scalar mass channels ----
    sA = sign_of(Ap @ np.conj(chi1) @ np.linalg.inv(Ap), chi1)   # J-factor on chi_M
    sB = sign_of(bM @ chi1 @ bM, chi1)                            # Krein factor on chi_M (bM^2 = 1)
    ch_1 = menu_general(B, bF, +1, +1)                            # 1 (x) X : bF X^dag bF = X, B conj(X) B^-1 = X
    ch_chi = menu_general(B, bF, sB, sA)                          # chi_M (x) X
    P(f"F8: channels 1(x)X: dim {len(ch_1)} ; chi_M(x)X: dim {len(ch_chi)} (272 = Sym^2(16), 240 = Lambda^2(16)); "
      f"1(x)X = i * chi_M(x)X: {len(real_basis([1j*w for w in ch_chi] + ch_1, N)) == len(ch_1)}; chi_M(x)X = finite menu: {len(real_basis(ch_chi + W, N)) == len(W)}")
    # Majorana line in either channel?
    P(f"    |proj of D_maj onto 1(x)X channel| = {np.linalg.norm(proj_real(D_maj, ch_1)):.3f}, |proj iD_maj| = {np.linalg.norm(proj_real(1j*D_maj, ch_1)):.3f}")
    out[name] = dict(kappa_F=int(kF), menu_dim=len(W), total_signs=list(map(int, sg)), eps_kappa=int(eps_t * kap_t), krein_uniform=bool(len(ks) == 1),
                     N_pos=int(np.sum(evN > 0)), N_neg=int(np.sum(evN < 0)), M0=t0[0], M1=t1, cross=tc[0], nuR_block=float(np.linalg.norm(MnuR)),
                     majorana_present=bool(np.linalg.norm(D_majK) > 1e-9), ch1=len(ch_1), chchi=len(ch_chi), lorentz=[bool(inv_mass), bool(cov), bool(commJ)])
json.dump(out, open("../results/decisive_numbers.json", "w"), indent=1, default=str)
P("saved ../results/decisive_numbers.json")
