# Three-family vacuum alignment of the Majorana line against a neutral bidoublet vacuum, tree-level spectral-action potential,
# with seesaw-constrained Majorana matrices.  Machinery from vacuum_alignment.py (align_onefamily.py).  All prints prefixed '##'.
import json
import numpy as np
import align_onefamily as AL
from align_onefamily import E_up, E_dn, ell, gU, C, N, PL, PR, P4, e4, e2R, close
np.set_printoptions(precision=4, suppress=True, linewidth=170)
rng = np.random.default_rng(13)
out = {}
def P(*a): print("##", *a, flush=True)
NF = 3; NT = N * NF
I3 = np.eye(NF); Cinv = np.linalg.inv(C)
def Jc(X): return C @ np.conj(X) @ Cinv
def Jc3(X): return np.kron(C, I3) @ np.conj(X) @ np.kron(Cinv, I3)
# ---------- three-family Hermitian Dirac block ----------
def LR_block(E): return PL @ P4 @ E @ P4 @ PR
for name, E in (("E_up", E_up), ("E_dn", E_dn)):
    B = LR_block(E); rec = B + B.conj().T + Jc(B) + Jc(B).conj().T
    P(f"{name}: Hermitian {close(E, E.conj().T)}, J-real {close(Jc(E), E)}, E = B + B^dag + J B J^-1 + h.c. with B the particle LR block: {close(rec, E)}")
def dirac3(Ynu, Ye):
    Phi = np.zeros((NT, NT), complex)
    for E, Y in ((E_up, Ynu), (E_dn, Ye)):
        B = LR_block(E)
        Phi += np.kron(B, Y) + np.kron(B.conj().T, Y.conj().T) + np.kron(Jc(B), np.conj(Y)) + np.kron(Jc(B).conj().T, Y.T)
    return Phi
def maj3(l, M):
    Jl = C @ np.conj(l); return np.kron(np.outer(Jl, l.conj()), M) + np.kron(np.outer(l, Jl.conj()), np.conj(M))
def V(Phi): return 4 * gU ** 2 * np.trace(np.linalg.matrix_power(Phi, 4)).real
# ---------- Yukawa configurations (units of y_t) ----------
def ckm(t12, t23, t13, d):
    c12, s12, c23, s23, c13, s13 = np.cos(t12), np.sin(t12), np.cos(t23), np.sin(t23), np.cos(t13), np.sin(t13)
    e = np.exp(1j * d)
    return np.array([[c12 * c13, s12 * c13, s13 / e], [-s12 * c23 - c12 * s23 * s13 * e, c12 * c23 - s12 * s23 * s13 * e, s23 * c13],
                     [s12 * s23 - c12 * c23 * s13 * e, -c12 * s23 - s12 * c23 * s13 * e, c23 * c13]])
Vckm = ckm(np.deg2rad(13.04), np.deg2rad(2.38), np.deg2rad(0.201), np.deg2rad(68))
Yu = np.diag([6e-6, 3e-3, 1.0]); Yd = Vckm @ np.diag([1.3e-5, 2.5e-4, 1.25e-2])
Ye_phys = np.diag([2.9e-6, 6.1e-4, 1.0e-2]); Ynu_split = np.diag([6e-6, 3e-3, 1.44])
configs = {"U (unified: Y_nu = Y_u, Y_e = Y_d)": (Yu, Yd), "S (split: Y_nu3 = 1.44 y_t, Y_e physical)": (Ynu_split, Ye_phys)}
# ---------- Majorana matrices ----------
Upmns = ckm(np.deg2rad(33.4), np.deg2rad(49.0), np.deg2rad(8.6), 0.0); Upmns_d = ckm(np.deg2rad(33.4), np.deg2rad(49.0), np.deg2rad(8.6), 1.5 * np.pi)
vev = 174.0
def seesaw_M(Ynu, ordering, m_light, U):
    if ordering == "NO": m1 = m_light; m2 = np.sqrt(m1 ** 2 + 7.4e-5); m3 = np.sqrt(m1 ** 2 + 2.5e-3)
    else: m3 = m_light; m1 = np.sqrt(m3 ** 2 + 2.5e-3); m2 = np.sqrt(m1 ** 2 + 7.4e-5)
    mnu = U @ np.diag([m1, m2, m3]) @ U.T * 1e-9                         # GeV
    Yv = Ynu * vev                                                        # Dirac mass matrix in GeV (y_t = 1)
    M = Yv.T @ np.linalg.inv(mnu) @ Yv                                    # type-I seesaw inverted: m_nu = Yv M^-1 Yv^T
    M = (M + M.T) / 2; return M / np.linalg.norm(M), (m1, m2, m3), np.linalg.norm(M)
def rand_sym():
    A = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); A = (A + A.T) / 2; return A / np.linalg.norm(A)
eps_h = 0.05
# ---------- the scan ----------
thetas = np.linspace(0, np.pi / 2, 7); phis = (0.0, np.pi / 2)
def scan(Phi_dir, M):
    rows = []
    for ph in phis:
        for t in thetas:
            l = ell([0, 0, 0, 1], [np.cos(t), np.exp(1j * ph) * np.sin(t)])
            rows.append((ph, t, V(Phi_dir + maj3(l, M))))
    rows = np.array(rows); s2 = np.sin(rows[:, 1]) ** 2
    A = np.vstack([np.ones_like(s2), s2]).T; coef, *_ = np.linalg.lstsq(A, rows[:, 2], rcond=None)
    res = np.linalg.norm(A @ coef - rows[:, 2]) / max(abs(coef[1]), 1e-300)
    return coef[0], coef[1], res
def traces(M, Ynu, Ye):
    return dict(MMd_YdY=(np.trace(M @ M.conj().T @ Ynu.conj().T @ Ynu).real, np.trace(M @ M.conj().T @ Ye.conj().T @ Ye).real),
                MdM_YYd=(np.trace(M.conj().T @ M @ Ynu @ Ynu.conj().T).real, np.trace(M.conj().T @ M @ Ye @ Ye.conj().T).real),
                MMd_YYd=(np.trace(M @ M.conj().T @ Ynu @ Ynu.conj().T).real, np.trace(M @ M.conj().T @ Ye @ Ye.conj().T).real),
                MdM_YdY=(np.trace(M.conj().T @ M @ Ynu.conj().T @ Ynu).real, np.trace(M.conj().T @ M @ Ye.conj().T @ Ye).real))
for cname, (Ynu, Ye) in configs.items():
    Phi_dir = dirac3(Ynu, Ye)
    P(f"=== configuration {cname}: Phi_dir Hermitian {close(Phi_dir, Phi_dir.conj().T)}, J-real {close(Jc3(Phi_dir), Phi_dir)}, odd {close(np.kron(AL.chi, I3) @ Phi_dir, -Phi_dir @ np.kron(AL.chi, I3))} ===")
    cases = []
    for ordering in ("NO", "IO"):
        for ml in (0.001, 0.01, 0.05):
            for dlab, U in (("delta=0", Upmns), ("delta=3pi/2", Upmns_d)):
                M, ms, scale = seesaw_M(Ynu, ordering, ml, U); cases.append((f"seesaw {ordering} m_light={ml} eV {dlab} (heaviest M {scale:.2e} GeV)", M))
    cases += [("diag(eps^2, eps, 1)", np.diag([eps_h ** 2, eps_h, 1.0]) / np.linalg.norm(np.diag([eps_h ** 2, eps_h, 1.0]))),
              ("diag(1, eps, eps^2)", np.diag([1.0, eps_h, eps_h ** 2]) / np.linalg.norm(np.diag([1.0, eps_h, eps_h ** 2])))]
    cases += [(f"random symmetric #{i+1}", rand_sym()) for i in range(20)]
    # A1: formula check on the first seesaw case and on a random case, all orderings of the trace
    for lab, M in (cases[0], cases[-1]):
        a, b, res = scan(Phi_dir, M); tr = traces(M, Ynu, Ye)
        P(f"A1 [{lab}]: V = a + b sin^2(theta): b = {b:+.6e}, fit residual (incl. phi-independence) {res:.1e}; b/(32 g^2 (A_e - A_nu)) for the trace orderings: " +
          ", ".join(f"{k}: {b / (32 * gU ** 2 * (v[1] - v[0])):+.6f}" for k, v in tr.items()))
    # A2-A4: all cases
    summary = []
    for lab, M in cases:
        a, b, res = scan(Phi_dir, M); tr = traces(M, Ynu, Ye)["MMd_YdY"]
        slot = "neutral (nu_R)" if b > 0 else "CHARGED (e_R)"
        summary.append((lab, tr[0], tr[1], tr[0] / tr[1], slot, b / (32 * gU ** 2), res))
    for lab, Anu, Ae, ratio, slot, depth, res in summary:
        P(f"A2 {lab}: A_nu = {Anu:.3e}, A_e = {Ae:.3e}, ratio {ratio:.3e}, tree minimum: {slot}; depth (A_e - A_nu) = {depth:+.3e} (units 32 g^2 w^2 y_t^2); fit residual {res:.1e}")
    n_neutral = sum(1 for s in summary if s[4].startswith("neutral")); n_seesaw_neutral = sum(1 for s in summary if s[4].startswith("neutral") and s[0].startswith("seesaw"))
    P(f"A2 summary [{cname}]: neutral tree vacuum in {n_neutral} of {len(summary)} cases; among the 12 seesaw-constrained matrices: {n_seesaw_neutral}")
    out[cname] = [dict(label=s[0], A_nu=float(s[1]), A_e=float(s[2]), slot=s[4], depth=float(s[5]), res=float(s[6])) for s in summary]
# A3: which single-family dominance aligns
for cname, (Ynu, Ye) in configs.items():
    P(f"A3 [{cname}]: per-family |y_nu|^2 vs |y_e|^2 (neutral iff smaller): " + ", ".join(f"family {i+1}: {abs(Ynu[i,i])**2:.2e} vs {abs(np.linalg.norm(Ye[:, i]))**2:.2e} -> {'neutral' if abs(Ynu[i,i])**2 < np.linalg.norm(Ye[:, i])**2 else 'charged'}" for i in range(3)))
json.dump(out, open("../results/three_family_alignment_numbers.json", "w"), indent=1, default=str)
P("saved ../results/three_family_alignment_numbers.json")
