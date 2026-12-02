"""Shared Lorentz-sector builder: copied verbatim from r2_gravity.py (referee code), lines eta ... Mk."""
import numpy as np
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
