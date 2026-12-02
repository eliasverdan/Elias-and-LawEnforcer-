"""twr1_fluctuations.py -- TWR-1: relaxed-first-order twisted fluctuations at constant fields (31 Oct 2026).
Definitions (2103.15643): Pert = { sum_j a_j (x) b_j^o : sum_j a_j rho(b_j) = 1 } (Def. 5.1, Prop. 5.2), selfadjoint pairing
(a, b) <-> (b^*, a^*) (Lemma 5.4; omega = omega^*), D_omega = sum_{j,k} a_j hat-a_k D hat-b_k b_j (5.29), hat-x = J x J^-1;
equivalently D + omega + J omega J^-1 + omega_(2) (3.76)-(3.78). Twist by grading with Gamma = gamma5 (x) gamma_F; seed D5.
Run: python twr1_fluctuations.py > twr1_fluctuations_output.txt
"""
import numpy as np
from twr_common import *

rng = np.random.default_rng(31302)
out = []


def line(tag, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {tag}: {detail}")
    out.append(ok)


def rho(P):
    return Rtw @ P @ Rtw.conj().T


def semigroup(params, n):
    """params -> list of (Pa, Pb) operator pairs: n random doubled terms + normalising term, then *-symmetrised."""
    terms, i = [], 0
    for _ in range(n):
        el = []
        for _ in range(4):
            qL, qR = params[i:i + 4], params[i + 4:i + 8]
            m = (params[i + 8:i + 24] + 1j * params[i + 24:i + 40]).reshape(4, 4)
            el.append((qL, qR, m)); i += 40
        terms.append((pi2(el[0], el[1]), pi2(el[2], el[3])))
    S = sum(Pa @ rho(Pb) for Pa, Pb in terms)
    terms.append((np.eye(NT) - S, np.eye(NT)))
    sym = [(0.5 * Pa, Pb) for Pa, Pb in terms] + [(0.5 * Pb.conj().T, Pa.conj().T) for Pa, Pb in terms]
    return sym


NPAR = 160


def D_omega(terms, Dop):
    Ja = [J(Pa) for Pa, _ in terms]
    Jb = [J(Pb) for _, Pb in terms]
    inner = sum(Ja[k] @ Dop @ Jb[k] for k in range(len(terms)))       # (hat-A, D) = D + hat-omega
    return sum(Pa @ inner @ Pb for Pa, Pb in terms), inner


def finite_blocks(D):
    """D = 1_spin (x) A on S+ and 1_spin (x) B on S- ? return (A, B, max spin-structure residual)."""
    D4 = D.reshape(4, N, 4, N)
    res = 0.0
    blocks = {}
    for lab, (u0, u1) in [('+', (0, 1)), ('-', (2, 3))]:
        A0, A1 = D4[u0, :, u0, :], D4[u1, :, u1, :]
        res = max(res, mx(A0 - A1), mx(D4[u0, :, u1, :]), mx(D4[u1, :, u0, :]))
        blocks[lab] = A0
    res = max(res, mx(D4[:2, :, 2:, :]), mx(D4[2:, :, :2, :]))
    return blocks['+'], blocks['-'], res


def reshuffle(H):
    return H.reshape(4, 2, 4, 2).transpose(0, 3, 2, 1).reshape(8, 8)


def fit_X(H):
    Z = reshuffle(H)
    i = int(np.argmax(np.abs(np.diag(Z))))
    x = Z[:, i] / np.sqrt(Z[i, i])
    return x.reshape(4, 2)


DF = Dmaj(H_D5)
D0 = Dprod(np.zeros(4), DF)
xi = rng.normal(size=4)
Dxi = Dprod(xi, DF)
nonmaj = np.ones((N, N)); nonmaj[np.ix_(np.diag(SECT['R'] + SECT['Rb']) > 0.5, np.diag(SECT['R'] + SECT['Rb']) > 0.5)] = 0
RRb = SECT['R'] @ np.ones((N, N)) @ SECT['R'] + SECT['Rb'] @ np.ones((N, N)) @ SECT['Rb']

for trial in range(3):
    p = rng.normal(size=NPAR * 2) * 0.6
    T = semigroup(p, 2)
    norm = mx(sum(Pa @ rho(Pb) for Pa, Pb in T) - np.eye(NT))
    Dw, inner = D_omega(T, D0)
    # paper's decomposition (3.76)-(3.78)
    om = sum(Pa @ (D0 @ Pb - rho(Pb) @ D0) for Pa, Pb in T)
    omh = J(om)
    om2 = sum(J(Pa) @ (om @ J(Pb) - J(rho(Pb)) @ om) for Pa, Pb in T)
    dec = mx(Dw - (D0 + om + omh + om2))
    sa = mx(Dw - Dw.conj().T); jr = mx(J(Dw) - Dw); go = mx(Gamma @ Dw + Dw @ Gamma)
    oms = mx(om - om.conj().T); om2norm = float(np.linalg.norm(om2))
    Dwx, _ = D_omega(T, Dxi)
    free = mx(Dwx - Dw - np.kron(slash(xi), np.eye(N)))
    A, B, spin_res = finite_blocks(Dw)
    offmaj = max(mx(A * nonmaj), mx(B * nonmaj), mx(RRb * A), mx(RRb * B))
    Hp, Hm = Hblock(A), -Hblock(B)
    sym = max(mx(Hp - Hp.T), mx(Hm - Hm.T))
    rk = [np.linalg.svd(reshuffle(H), compute_uv=False) for H in (Hp, Hm)]
    Xp, Xm = fit_X(Hp), fit_X(Hm)
    cfit = max(mx(comp(Xp) - Hp), mx(comp(Xm) - Hm))
    dist = float(np.linalg.norm(Hp - Hm))
    ok = max(norm, dec, sa, jr, go, free, spin_res, offmaj, sym, cfit, oms) < 1e-9 and om2norm > 1e-6
    line(f'TWR-1 random normalised selfadjoint element #{trial}', ok,
         f'normalisation {norm:.1e}; D_omega = D + w + JwJ^-1 + w_(2) {dec:.1e}; w = w^* {oms:.1e}; |w_(2)| = {om2norm:.3f} '
         f'(nonzero: first order fails); D_omega selfadjoint {sa:.1e}, J-real {jr:.1e}, Gamma-odd {go:.1e}; free part '
         f'unchanged {free:.1e}; spin structure 1 (x) A on S+, 1 (x) B on S- {spin_res:.1e}; only R<->Rb blocks (phi = 0 '
         f'stays 0) {offmaj:.1e}; H+- symmetric {sym:.1e}; reshuffled H+- singular values (rank one => composite) '
         f'{np.round(rk[0][:2], 6)}, {np.round(rk[1][:2], 6)}; H+- = comp(X+-) residual {cfit:.1e}; |H+ - H-| = {dist:.3f}')

# ---- Jacobian rank of params -> (H+, H-) at a generic point
p0 = rng.normal(size=NPAR * 2) * 0.6


def HH(p):
    A, B, _ = finite_blocks(D_omega(semigroup(p, 2), D0)[0])
    Hp, Hm = Hblock(A), -Hblock(B)
    v = np.concatenate([Hp.ravel(), Hm.ravel()])
    return np.concatenate([v.real, v.imag])


h = 1e-6
base = HH(p0)
Jac = np.array([(HH(p0 + h * np.eye(len(p0))[i]) - HH(p0 - h * np.eye(len(p0))[i])) / (2 * h) for i in range(len(p0))]).T
sv = np.linalg.svd(Jac, compute_uv=False)
rank = int(np.sum(sv > 1e-6 * sv[0]))
# the same rank for the (H+, H-) Jacobian restricted to the Hp part and to the Hm part
svp = np.linalg.svd(Jac[np.r_[0:64, 128:192]], compute_uv=False); rp = int(np.sum(svp > 1e-6 * svp[0]))
svm = np.linalg.svd(Jac[np.r_[64:128, 192:256]], compute_uv=False); rm = int(np.sum(svm > 1e-6 * svm[0]))
line('TWR-1 image dimension', rank == 32 and rp == 16 and rm == 16,
     f'real rank of d(H+, H-)/d(params) = {rank} (params {len(p0)}); H+ alone {rp}, H- alone {rm}; '
     f'full linear arena Sym^2(C^8)^2 would be 144; composite cone pair (X+, X-) in (C^(4x2))^2 = 32; '
     f'singular values around the gap: {sv[rank - 1]:.2e} | {sv[rank]:.2e}')
# composite cone: E and S8 are not composites; reachability of the inherited field H = (H+ + H-)/2
for lab, H in [('D5', H_D5), ('E', H_E), ('S8', H_S8), ('cone spread', H_conespread)]:
    s = np.linalg.svd(reshuffle(H), compute_uv=False)
    print(f'  reshuffled singular values of {lab}: {np.round(s[:4], 4)}  (composite iff rank one)')
print(f'TWR-1: {sum(out)}/{len(out)} checks PASS')
