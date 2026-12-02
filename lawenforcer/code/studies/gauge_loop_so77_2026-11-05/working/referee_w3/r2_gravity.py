"""Referee check of W3 C2 (R2): own minimal construction, written from the formulas, not from w3_gravity.py.
Mostly-minus eta = diag(+,-,-,-). Fields: e^a_mu = delta + H[a,mu]; omega^{ab}_mu = W[a,b,mu] (both frame indices up,
antisymmetric). Momentum-space Hermitian forms: L = Phi^dag M(k) Phi, d_mu -> -i k_mu; a product A*B of real linear
forms contributes (1/2)(a^dag b + b^dag a). Healthy scalar: M = (1/2)(k^2 - m^2), i.e. dM/dk^2 > 0.
Palatini: s_P (M^2/2) |e| e^mu_a e^nu_b R^{ab}_{mu nu}, R = d omega + omega^omega (M = 1 below).
Mixed sector, one internal direction I with G_II = g: X[a,mu] = omega^{aI}_mu, using
  omega^a_I = g X, omega^{Ib} = -X, T^I_{mu nu} = eta_mu X[mu,nu] - eta_nu X[nu,mu],
  sigma model -(f^2/16) sum_mu eta_mu tr([w_mu,theta0]^2) (theta0 = diag(0_4, 1_6, -1_4)), as in the protocol's class."""
import sys, json, itertools
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
rng = np.random.default_rng(7)
eta = np.array([1., -1., -1., -1.])
pairs = [(a, b) for a in range(4) for b in range(a + 1, 4)]
nh, nw = 16, 24
def unpack(v):
    H = v[:16].reshape(4, 4)                       # H[a, mu]
    W = np.zeros((4, 4, 4), complex)
    for j, (a, b) in enumerate(pairs):
        W[a, b] = v[16 + 4 * j: 16 + 4 * j + 4]; W[b, a] = -W[a, b]
    return H, W
def lin_forms(v, k):
    """first-order quantities (complex amplitudes, d -> -ik) used by the Lagrangian terms"""
    H, W = unpack(v)
    dW = np.einsum('m,abn->abmn', -1j * k, W)      # dW[a,b,m,n] = d_m W^{ab}_n
    R1 = dW - dW.transpose(0, 1, 3, 2)             # R1[a,b,m,n]
    trH = np.trace(H)
    # (|e| E^mu_a E^nu_b)^(1) with E[mu,a] = delta - H[mu,a]
    d = np.eye(4)
    P1 = trH * np.einsum('ma,nb->mnab', d, d) - np.einsum('ma,nb->mnab', H, d) - np.einsum('ma,nb->mnab', d, H)
    # torsion T^a_{mn} = d_m H[a,n] - d_n H[a,m] + w^a_{b m} delta^b_n - w^a_{b n} delta^b_m,  w^a_{b m} = W[a,b,m] eta_b
    dH = np.einsum('m,an->amn', -1j * k, H)
    wl = W * eta[None, :, None]                    # w^a_{b mu}
    T = dH - dH.transpose(0, 2, 1) + np.einsum('anm->amn', wl) - np.einsum('amn->amn', wl)
    return dict(P1=P1, R1=R1, W=W, T=T)
def sesq(u, v, k, coef):
    """sum over terms of conj(A(u)) B(v) for the Lagrangian sum_terms A*B (symmetrised later)"""
    U, V = lin_forms(u, k), lin_forms(v, k)
    s = 0
    if coef.get('pal', 0):
        # linear part: P1(h) * R1(w) contracted mu=m, nu=n, a, b
        s += coef['pal'] * 0.5 * 0.5 * (np.einsum('mnab,abmn->', U['P1'].conj(), V['R1']) + np.einsum('abmn,mnab->', U['R1'].conj(), V['P1']))
        # quadratic part: delta^mu_a delta^nu_b (w^a_{c mu} w^{cb}_nu - w^a_{c nu} w^{cb}_mu)
        Wu, Wv = U['W'], V['W']
        q = 0
        for a in range(4):
            for b in range(4):
                for c in range(4):
                    q += eta[c] * (np.conj(Wu[a, c, a]) * Wv[c, b, b] - np.conj(Wu[a, c, b]) * Wv[c, b, a])
        s += coef['pal'] * 0.5 * q
    Tu, Tv = U['T'], V['T']
    if coef.get('t1', 0):   # T_lmn T^lmn
        s += coef['t1'] * np.einsum('l,m,n,lmn,lmn->', eta, eta, eta, Tu.conj(), Tv)
    if coef.get('t2', 0):   # T_lmn T^mln = sum eta_n T^l_mn T^m_ln
        s += coef['t2'] * np.einsum('n,lmn,mln->', eta, Tu.conj(), Tv)
    if coef.get('t3', 0):   # T^l_lm T_n^nm
        vu = np.einsum('llm->m', Tu); vv = np.einsum('llm->m', Tv)
        s += coef['t3'] * np.sum(eta * vu.conj() * vv)
    if coef.get('kL', 0):   # -(kL/4) eta eta tr(F F), tr(w w') = -sum_{a,b} eta_a eta_b W W'
        Ru, Rv = U['R1'], V['R1']
        s += coef['kL'] * (-0.25) * np.einsum('m,n,a,b,abmn,abmn->', eta, eta, eta, eta, Ru.conj(), Rv) * (-1.0)
    return s
def Mk(k, coef):
    n = nh + nw; I = np.eye(n)
    S = np.array([[sesq(I[i], I[j], k, coef) for j in range(n)] for i in range(n)])
    return 0.5 * (S + S.conj().T)
out = {}
# ---- C2(ii): sign, Schur complement, Fierz-Pauli comparison, torsion, torsion-squared terms
def schur(M):
    return M[:nh, :nh] - M[:nh, nh:] @ np.linalg.solve(M[nh:, nh:], M[nh:, :nh])
def fp_form(k):
    """massless Fierz-Pauli (linearised Einstein-Hilbert) form on h via gamma_{mu nu} = h_{mu nu} + h_{nu mu},
    h_{mu nu} = eta_mu H[mu,nu]; F(gamma) = k^2 g.g* - 2 |k.g|^2 + 2 Re[(k k g)^* tr g] - k^2 |tr g|^2 (eta-contracted)"""
    n = nh; I = np.eye(n); F = np.zeros((n, n), complex)
    ku = eta * k; k2 = np.sum(eta * k * k)
    def gam(v):
        H = v.reshape(4, 4); hl = eta[:, None] * H; return hl + hl.T
    for i in range(n):
        for j in range(n):
            gi, gj = gam(I[i]), gam(I[j])
            gu_i = eta[:, None] * eta[None, :] * gi; gu_j = eta[:, None] * eta[None, :] * gj
            t1 = k2 * np.sum(gu_i.conj() * gj)
            kg_i = ku @ gi; kg_j = ku @ gj                     # (k.g)_nu with g lower
            t2 = -2 * np.sum(eta * kg_i.conj() * kg_j)
            kkg_i = ku @ gi @ ku; kkg_j = ku @ gj @ ku
            tr_i = np.sum(eta * np.diag(gi)); tr_j = np.sum(eta * np.diag(gj))
            t3 = (np.conj(kkg_i) * tr_j + np.conj(tr_i) * kkg_j)
            t4 = -k2 * np.conj(tr_i) * tr_j
            F[i, j] = t1 + t2 + t3 + t4
    return 0.5 * (F + F.conj().T)
ks = [np.array([1.5, 0., 0., 0.5]), np.array([0.6, 0., 0., 1.4]), np.array([1.3, 0.2, -0.4, 0.7]), np.array([0.3, 1.1, 0.5, -0.2])]
hTT = np.zeros(16); hTT[1 * 4 + 1] = 1.0; hTT[2 * 4 + 2] = -1.0     # H[1,1] = -H[2,2]: TT for k along x3
for sP in (+1.0, -1.0):
    vals = []
    for k in ks[:2]:
        Me = schur(Mk(k, {'pal': sP})); k2 = k[0] ** 2 - k[3] ** 2
        vals.append(round(float(np.real(hTT @ Me @ hTT) / k2), 10))
    print(f'C2(ii) s_P = {sP:+.0f}: TT form / k^2 at timelike and spacelike k: {vals}')
sP = -1.0
print('   -> healthy graviton (positive TT form / k^2) needs s_P = -1 (same convention as the author)')
ratios, resid = [], []
for k in ks:
    Me = schur(Mk(k, {'pal': sP})); F = fp_form(k)
    c = np.real(np.vdot(F.ravel(), Me.ravel()) / np.vdot(F.ravel(), F.ravel()))
    ratios.append(c); resid.append(np.abs(Me - c * F).max() / np.abs(Me).max())
print(f'C2(ii) effective h form = c x Fierz-Pauli form: c = {np.round(ratios, 10).tolist()}, max residual {max(resid):.1e}')
out['FP_ratio'] = ratios; out['FP_resid'] = max(resid)
Me = schur(Mk(ks[2], {'pal': sP})); ev = np.linalg.eigvalsh(Me)
print(f'   null directions of the effective h form at generic k: {int((np.abs(ev) < 1e-9 * np.abs(ev).max()).sum())} (expected 10)')
def torsion_solution(M, k, h):
    w = -np.linalg.solve(M[nh:, nh:], M[nh:, :nh] @ h)
    return np.abs(lin_forms(np.concatenate([h, w]), k)['T']).max()
tmax = max(torsion_solution(Mk(ks[2], {'pal': sP}), ks[2], rng.normal(size=16) + 1j * rng.normal(size=16)) for _ in range(4))
print(f'C2(ii) torsion of the solved connection: max |T| = {tmax:.1e}')
out['torsion'] = tmax
M0 = schur(Mk(ks[2], {'pal': sP})); devs = []
for _ in range(6):
    t = rng.uniform(-2, 2, 3)
    Mt = Mk(ks[2], {'pal': sP, 't1': t[0], 't2': t[1], 't3': t[2]})
    sv = np.linalg.svd(Mt[nh:, nh:], compute_uv=False).min()
    devs.append((np.round(t, 3).tolist(), float(np.abs(schur(Mt) - M0).max() / np.abs(M0).max()), float(sv)))
print('C2(ii) torsion-squared terms (t1,t2,t3), relative change of the h form, min singular value of the w block:')
for d in devs: print('   ', d)
out['torsion_terms'] = devs
# ---- C2(i): mixed sector, algebraic form, analytic and numerical
def Qmix(g, tV, f2):
    """16x16 Hessian-normalised (L = (1/2) x^T Q x) algebraic form for X[a,mu], units M^2 = 1, s_P = -1"""
    Q = np.zeros((16, 16)); I = np.eye(16)
    def L(x):
        X = x.reshape(4, 4)
        pal = sP * 0.5 * (-g) * (np.trace(X) ** 2 - np.sum(X * X.T))
        T = eta[:, None] * X - (eta[:, None] * X).T           # T[mu,nu] = eta_mu X[mu,nu] - eta_nu X[nu,mu]
        tor = tV * g * np.sum(eta[:, None] * eta[None, :] * T * T)
        sig = -(f2 / 8.0) * g * np.sum(eta[:, None] * eta[None, :] * X * X)
        return pal + tor + sig
    for i in range(16):
        for j in range(16):
            Q[i, j] = L(I[i] + I[j]) - L(I[i]) - L(I[j])
        Q[i, i] = L(2 * I[i]) - 2 * L(I[i])
    return 0.5 * (Q + Q.T)
for g, lab in ((+1, 'V+'), (-1, 'V-')):
    e = np.linalg.eigvalsh(Qmix(g, 0.0, 0.0))
    print(f'C2(i) {lab}: Palatini only: rank {int((np.abs(e) > 1e-12).sum())}, signature (+{int((e > 1e-12).sum())}, -{int((e < -1e-12).sum())})')
print('C2(i) analytic: per I, Q/g = (1/2)(tr_eta Y)^2 - (1/2 + f^2/8)|Y^S|^2 + (1/2 + 4 tV - f^2/8)|Y^A|^2, Y = eta X')
print('   => degenerate on the LINE tV = -1/8 + f^2/32 (6 antisymmetric modes) and the PLANE f^2 = 12 (trace mode)')
tests = [(0.0, 0.0), (-0.125, 0.0), (-0.125, 0.5), (-0.125 + 0.5 / 32, 0.5), (-0.125 + 2 / 32, 2.0), (-0.125 + 1 / 32, 1.0),
         (0.3, 12.0), (-1.0, 12.0), (-0.11, 0.5), (-0.10, 0.5), (-0.06, 2.0), (-0.07, 2.0)]
rows = []
for (tV, f2) in tests:
    e = np.linalg.eigvalsh(Qmix(+1, tV, f2)); r = int((np.abs(e) > 1e-12 * max(1, np.abs(e).max())).sum())
    rows.append((tV, f2, r, float(np.abs(e).min())))
    print(f'   V+ tV = {tV:+.6f}, f^2 = {f2:5.2f}: rank {r}/16, smallest |eig| {np.abs(e).min():.3e}')
out['mixed_degeneracy'] = rows
# cross-check against the author's grid: none of tV = -1/8 + f^2/32 for f^2 = 0.5, 2 lies on the 0.01 grid
for f2 in (0.5, 2.0):
    tv = -0.125 + f2 / 32
    print(f'   f^2 = {f2}: degenerate tV = {tv:.6f}; nearest grid points of the author (step 0.01): {np.floor(tv * 100) / 100:+.2f}, {np.ceil(tv * 100) / 100:+.2f}')
json.dump(out, open(__file__.replace('.py', '_output.json'), 'w'), indent=1, default=str)
print('done')
