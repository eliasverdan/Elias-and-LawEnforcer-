"""r1_fluctuations.py -- referee check of TWR-1 with an independent construction (r_common.py) and a different
semigroup parametrisation: normalised elements built from weighted twisted "gauge-like" pairs
(w_j g_j, rho(g_j^-1)), sum w_j = 1, g_j random invertible doubled-algebra elements, then the Lemma 5.4 partners
(b^*, a^*); D_omega = sum_{j,k} a_j hat-a_k D hat-b_k b_j (2103.15643 (5.29)), hat-x = J x J^-1.
Run: python r1_fluctuations.py > r1_fluctuations_output.txt
"""
import numpy as np
from scipy.optimize import minimize
from r_common import *

rng = np.random.default_rng(777001)
res = {}

# ---------------- construction checks
cmc = np.real(CMCMbar[0, 0])
Hr = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)); Hr = (Hr + Hr.T) / 2
D0 = Dfull(np.zeros(4), DmajF(Hr))
a, b = [(rng.normal(size=4), rng.normal(size=4), rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))) for _ in range(2)]
A, B = piF(*a), piF(*b)
checks = {
    'J_M^2 (expect -1)': cmc,
    'J_F^2 = 1': np.allclose(CF @ np.conj(CF), np.eye(NF)),
    'J_F gF = -gF J_F': np.allclose(JF_op(gF), -gF),
    'D(H) J-real for symmetric H': np.allclose(JF_op(DmajF(Hr)), DmajF(Hr)),
    'order zero': np.allclose(A @ JF_op(B.conj().T), JF_op(B.conj().T) @ A),
    '[pi(a), gF] = 0': np.allclose(A @ gF, gF @ A),
    'pi(a^*) = pi(a)^dag': np.allclose(piF(a[0] * [1, -1, -1, -1], a[1] * [1, -1, -1, -1], a[2].conj().T), A.conj().T),
    'Gamma anticommutes with D': np.allclose(Gamma @ D0 + D0 @ Gamma, 0),
    'J Gamma = -Gamma J': np.allclose(Jop(Gamma), -Gamma),
    'J D = D J (xi = 0)': np.allclose(Jop(D0), D0),
    'R implements the flip': np.allclose(rho(pi2(a, b)), pi2(b, a)),
    'J R = -R J': np.allclose(Jop(Rop), -Rop),
    'spec D(H) = +-Takagi + 16 zeros': np.allclose(np.sort(np.linalg.eigvalsh(DmajF(Hr))),
                                                   np.sort(np.r_[np.linalg.svd(Hr, compute_uv=False), -np.linalg.svd(Hr, compute_uv=False), np.zeros(16)])),
}
print('construction checks:', checks)


def rand_el(z):
    """40 reals -> algebra element (qL, qR, m)."""
    return (z[0:4], z[4:8], (z[8:24] + 1j * z[24:40]).reshape(4, 4))


NTERM = 4
NPAR = NTERM * 80 + (NTERM - 1)


def inv_el(a):
    """inverse in A_PS: quaternion inverse conj(q)/|q|^2 on each H factor, matrix inverse on M_4(C)."""
    cj = np.array([1.0, -1, -1, -1])
    return (a[0] * cj / np.dot(a[0], a[0]), a[1] * cj / np.dot(a[1], a[1]), np.linalg.inv(a[2]))


def pairs_from(p):
    ws = list(p[NTERM * 80:]) + [1.0 - float(np.sum(p[NTERM * 80:]))]
    pr = []
    for j in range(NTERM):
        z = p[j * 80:(j + 1) * 80]
        a1, a2 = rand_el(z[:40]), rand_el(z[40:])
        g = pi2(a1, a2)
        gi = pi2(inv_el(a1), inv_el(a2))
        w = ws[j]
        pr.append((0.5 * w * g, rho(gi)))
        pr.append((rho(gi).conj().T, 0.5 * w * g.conj().T))
    return pr


def fluct(pr, Dop):
    inner = sum(Jop(Ak) @ Dop @ Jop(Bk) for Ak, Bk in pr)
    return sum(Aj @ inner @ Bj for Aj, Bj in pr)


def blocks(D):
    D4 = D.reshape(4, NF, 4, NF)
    A = 0.5 * np.einsum('ab,biaj->ij', PS_p, D4)
    Bm = 0.5 * np.einsum('ab,biaj->ij', PS_m, D4)
    resid = np.max(np.abs(D - np.kron(PS_p, A) - np.kron(PS_m, Bm)))
    return A, Bm, resid


mask_RRb = np.zeros((NF, NF), bool)
mask_RRb[np.ix_(Jr_idx, r_idx)] = True
mask_RRb[np.ix_(r_idx, Jr_idx)] = True


def analyse(p, seed_H, xi):
    pr = pairs_from(p)
    norm = np.max(np.abs(sum(Aj @ rho(Bj) for Aj, Bj in pr) - np.eye(NT)))
    Dseed = Dfull(np.zeros(4), DmajF(seed_H))
    Dw = fluct(pr, Dseed)
    # (3.76)-(3.78) decomposition
    om = sum(Aj @ (Dseed @ Bj - rho(Bj) @ Dseed) for Aj, Bj in pr)
    om2 = sum(Jop(Aj) @ (om @ Jop(Bj) - Jop(rho(Bj)) @ om) for Aj, Bj in pr)
    dec = np.max(np.abs(Dw - (Dseed + om + Jop(om) + om2)))
    Dwx = fluct(pr, Dfull(xi, DmajF(seed_H)))
    free = np.max(np.abs(Dwx - Dw - np.kron(slash(xi), np.eye(NF))))
    A_, B_, sres = blocks(Dw)
    offR = max(np.max(np.abs(A_[~mask_RRb])), np.max(np.abs(B_[~mask_RRb])))
    Hp, Hm = Hread(A_), -Hread(B_)
    return dict(norm=norm, dec=dec, om_sa=np.max(np.abs(om - om.conj().T)), om2=np.linalg.norm(om2),
                sa=np.max(np.abs(Dw - Dw.conj().T)), jreal=np.max(np.abs(Jop(Dw) - Dw)),
                godd=np.max(np.abs(Gamma @ Dw + Dw @ Gamma)), free=free, spin=sres, offRRb=offR,
                sym=max(np.max(np.abs(Hp - Hp.T)), np.max(np.abs(Hm - Hm.T))),
                resh_p=np.linalg.svd(reshuffle(Hp), compute_uv=False)[:3],
                resh_m=np.linalg.svd(reshuffle(Hm), compute_uv=False)[:3], Hp=Hp, Hm=Hm)


xi = rng.normal(size=4)
for trial in range(3):
    p = rng.normal(size=NPAR) * 0.5
    p[NTERM * 80:] = rng.normal(size=NTERM - 1)
    r = analyse(p, H_D5, xi)
    print(f'[D5 seed, element {trial}] normalisation {r["norm"]:.1e}; (5.29) vs D+w+JwJ^-1+w_(2) {r["dec"]:.1e}; w = w^* {r["om_sa"]:.1e}; '
          f'|w_(2)| {r["om2"]:.3f}; D_w selfadjoint {r["sa"]:.1e}, J-real {r["jreal"]:.1e}, Gamma-odd {r["godd"]:.1e}; '
          f'free part unchanged {r["free"]:.1e}; spin form PS+ (x) A + PS- (x) B {r["spin"]:.1e}; outside R<->Rb {r["offRRb"]:.1e}; '
          f'H+- symmetric {r["sym"]:.1e}; reshuffled sv H+ {np.round(r["resh_p"], 8)}, H- {np.round(r["resh_m"], 8)}')


def HH(p, seed_H):
    Dw = fluct(pairs_from(p), Dfull(np.zeros(4), DmajF(seed_H)))
    A_, B_, _ = blocks(Dw)
    v = np.concatenate([Hread(A_).ravel(), (-Hread(B_)).ravel()])
    return np.concatenate([v.real, v.imag])


def jac_rank(seed_H, label):
    p0 = rng.normal(size=NPAR) * 0.5
    p0[NTERM * 80:] = rng.normal(size=NTERM - 1)
    h = 1e-6
    cols = []
    for i in range(NPAR):
        d = np.zeros(NPAR); d[i] = h
        cols.append((HH(p0 + d, seed_H) - HH(p0 - d, seed_H)) / (2 * h))
    Jm = np.array(cols).T
    sv = np.linalg.svd(Jm, compute_uv=False)
    rk = int(np.sum(sv > 1e-6 * sv[0]))
    rows_p = np.r_[0:64, 128:192]; rows_m = np.r_[64:128, 192:256]
    rp = int(np.sum(np.linalg.svd(Jm[rows_p], compute_uv=False) > 1e-6 * sv[0]))
    rm = int(np.sum(np.linalg.svd(Jm[rows_m], compute_uv=False) > 1e-6 * sv[0]))
    print(f'[{label}] Jacobian of params ({NPAR}) -> (H+, H-) in R^256: real rank {rk} (H+ rows {rp}, H- rows {rm}); '
          f'singular values around the gap {sv[rk - 1]:.2e} | {sv[rk] if rk < len(sv) else 0:.2e}')
    return rk, rp, rm


res['rank_D5'] = jac_rank(H_D5, 'D5 seed')
Hgen = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)); Hgen = (Hgen + Hgen.T) / 2
Hgen /= np.linalg.norm(Hgen)
res['rank_generic'] = jac_rank(Hgen, 'generic symmetric seed (informative)')
r = analyse(rng.normal(size=NPAR) * 0.5, H_S8, xi)
print(f'[S8 seed, one element, informative] reshuffled sv H+ {np.round(r["resh_p"], 4)} (composite iff rank one)')

# ---------------- the arena: rank-one points are products; E is off the arena
Zr = []
for _ in range(200):
    Xp = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2)); Xm = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
    Zr.append(np.linalg.svd(reshuffle((comp(Xp) + comp(Xm)) / 2), compute_uv=False)[2] /
              np.linalg.svd(reshuffle((comp(Xp) + comp(Xm)) / 2), compute_uv=False)[0])
print(f'arena points (200 random): max third reshuffled singular value / first = {max(Zr):.1e} (reshuffle rank <= 2)')
ent = []
for _ in range(50):
    W = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
    w = W.reshape(8)
    ent.append(np.linalg.svd(reshuffle(np.outer(w, w)), compute_uv=False))
print(f'rank-one ww^T with entangled w (50 random): reshuffled singular values 4th/1st min = {min(s[3] / s[0] for s in ent):.3f}, '
      f'5th max = {max(s[4] for s in ent):.1e} (reshuffle rank 4); E: {np.round(np.linalg.svd(reshuffle(H_E), compute_uv=False)[:5], 4)}')


def rank1_obj(z):
    Xp = (z[0:8] + 1j * z[8:16]).reshape(4, 2); Xm = (z[16:24] + 1j * z[24:32]).reshape(4, 2)
    s = np.linalg.svd((comp(Xp) + comp(Xm)) / 2, compute_uv=False)
    return float(np.sum(s[1:] ** 2) / np.sum(s ** 2))


ends = []
for i in range(20):
    z0 = np.random.default_rng(778000 + i).normal(size=32)
    o = minimize(rank1_obj, z0, method='BFGS', options={'gtol': 1e-12, 'maxiter': 5000})
    z = o.x
    Xp = (z[0:8] + 1j * z[8:16]).reshape(4, 2); Xm = (z[16:24] + 1j * z[24:32]).reshape(4, 2)
    H = (comp(Xp) + comp(Xm)) / 2
    s = np.linalg.svd(H, compute_uv=False)
    rs = np.linalg.svd(reshuffle(H), compute_uv=False)
    ends.append((o.fun, rs[1] / rs[0]))
good = [e_ for e_ in ends if e_[0] < 1e-8]
print(f'minimising (sigma_2^2+..)/|H|^2 over the arena from 20 starts: {len(good)} reach rank one (< 1e-8); at those, the '
      f'reshuffled 2nd/1st singular value max = {max(e_[1] for e_ in good) if good else float("nan"):.1e} (product => D5 orbit)')
print('summary:', {k: v for k, v in res.items()})
