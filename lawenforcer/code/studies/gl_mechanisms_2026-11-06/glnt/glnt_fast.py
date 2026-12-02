"""glnt_fast.py -- Test GL-NT: a fast (double precision, vectorised) proxy of H3's required branching ratio, used only
to steer the H3 search (protocol s.4.4).  It never decides anything: every candidate is re-evaluated by glnt_engine.

Proxy at chart points U, class cls, producer p, z_p = M_p/T_RH (central configuration only):
- thermal: bau_common.scheme_fast at T_start = T_RH (per point), zero initial abundance, all stages producing (R_th) and
  non-tail stages only (R_th,core), M_Delta central, phantom OFF;
- non-thermal: the producer's asymmetry eps_p (central M_Delta) created at T_RH in the regime of T_RH (U > 5e11 GeV,
  2F > 5e8, else 3F), its own washout exp(-P0 K_p omega(z_p)) per flavour component when z_p <= 30 (instantaneous
  decay, then the full washout; none when z_p > 30), then every other state staged at T_RH washes it out
  (scheme_fast's washout steps with production off), times N1 = (3/2)(T_RH/m_phi)/Y1, m_phi = 1.001 x 2 M_p;
- BR_fast = max(0, (R_thr - R_th)/R_nt, (R_thr/2 - R_th,core)/R_nt) where R_nt > 0, else inf;
- masks (inf): m_phi > m_phi,max, T_RH > T_g, T_RH < T_RH_MIN, K_p z_p^2 < 1, the producer not hierarchical (ratio < 3 to
  any state, < 10 to a heavier state staged at T_RH), the producer's Delta L = 2 integral > 1.
"""
import math
import numpy as np

import glnt_lib as L

B, S = L.B, L.S
Z_FAST = (3.0, 3.5, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 40.0, 60.0, 100.0, 300.0, 1e3)


def _point_arrays(card, U, cls):
    p = card.point(U, cls)
    w = B.IN['w']
    G, ok, cm = B.g_from_takagi(p['sig'], p['UZ'], p['V'], card.D, p['vt'], w, cls[2])
    ok = ok & p['exists']
    mD = np.einsum('nji,j,njk->nik', p['V'].conj(), card.D, p['V'])
    with np.errstate(all='ignore'):
        M, mDp, UM = B.heavy_basis_batch(np.where(ok[:, None, None], G, np.eye(3)[None]), mD, w)
    ok = ok & np.isfinite(M).all(-1) & (M[:, 0] > 0)
    return p, G, ok, M, mDp


def washout_only(h, M, K, T_start, tabs, A0, skip):
    """bau_common.scheme_fast's decoherence and washout steps (no production) applied to an initial asymmetry A0
    (n, 3, 3), stages in decreasing mass, every state staged at T_start except index skip (the producer)."""
    n = M.shape[0]
    A = np.array(A0, complex)
    om = tabs['omega_cs']
    ar3 = np.arange(3)
    for i in (2, 1, 0):
        if i == skip:
            continue
        act = M[:, i] / T_start <= B.ZMAX_STAGE
        if not act.any():
            continue
        Mi = M[:, i]
        isU = act & (Mi > B.REG_U)
        is2 = act & (Mi > B.REG_2F) & (Mi <= B.REG_U)
        is3 = act & (Mi <= B.REG_2F)
        m2 = is2 | is3
        A[m2, 0:2, 2] = 0
        A[m2, 2, 0:2] = 0
        if is3.any():
            idx3 = np.nonzero(is3)[0]
            dg = np.einsum('nii->ni', A[idx3]).copy()
            A[idx3] = 0
            A[idx3[:, None], ar3[None, :], ar3[None, :]] = dg
        Ki = K[:, i, :].sum(-1)
        z0 = np.maximum(1e-4, Mi / T_start)
        omz = B.omega_interp(om, z0)
        if isU.any():
            hi = h[isU, :, i]
            l = hi / np.linalg.norm(hi, axis=-1, keepdims=True)
            P = np.einsum('na,nb->nab', l, l.conj())
            Q = np.eye(3)[None] - P
            sw = np.exp(-0.5 * Ki[isU] * omz[isU])
            X = sw[:, None, None] * P + Q
            A[isU] = np.einsum('nab,nbc,ncd->nad', X, A[isU], X)
        if is2.any():
            Kt, Kp = K[is2, i, 2], K[is2, i, 0] + K[is2, i, 1]
            Ai = A[is2]
            Ai[:, 2, 2] = Ai[:, 2, 2] * np.exp(-Kt * omz[is2])
            t = h[is2, 0:2, i]
            nt = np.linalg.norm(t, axis=-1, keepdims=True)
            t = t / np.where(nt > 0, nt, 1.0)
            P = np.einsum('na,nb->nab', t, t.conj())
            Q = np.eye(2)[None] - P
            X = np.exp(-0.5 * Kp * omz[is2])[:, None, None] * P + Q
            Ai[:, 0:2, 0:2] = np.einsum('nab,nbc,ncd->nad', X, Ai[:, 0:2, 0:2], X)
            A[is2] = Ai
        if is3.any():
            Ai = A[is3]
            d = np.real(np.einsum('nii->ni', Ai))
            Kk = K[is3, i, :]
            d = d * np.exp(-Kk * omz[is3][:, None])
            idx3 = np.nonzero(is3)[0]
            A[idx3] = 0
            A[idx3[:, None], ar3[None, :], ar3[None, :]] = d
    return np.real(np.einsum('nii->n', A))


def nt_initial(h, K, eps_p, T_RH, z_p, Kp_vec, tabs, p_index):
    """The producer's non-thermal asymmetry per unit abundance after its own washout, (n, 3, 3), in the regime of T_RH."""
    n = h.shape[0]
    A = np.zeros((n, 3, 3), complex)
    om = np.where(z_p <= B.ZMAX_STAGE, B.omega_interp(tabs['omega_cs'], np.minimum(z_p, 30.0)), 0.0)
    isU = T_RH > B.REG_U
    is2 = (T_RH > B.REG_2F) & ~isU
    is3 = ~isU & ~is2
    hp = h[:, :, p_index]
    if isU.any():
        l = hp[isU] / np.linalg.norm(hp[isU], axis=-1, keepdims=True)
        P = np.einsum('na,nb->nab', l, l.conj())
        Ki = Kp_vec[isU].sum(-1)
        A[isU] = (eps_p[isU].sum(-1) * np.exp(-Ki * om[isU]))[:, None, None] * P
    if is2.any():
        Kt = Kp_vec[is2, 2]
        Kpp = Kp_vec[is2, 0] + Kp_vec[is2, 1]
        Ai = np.zeros((int(is2.sum()), 3, 3), complex)
        Ai[:, 2, 2] = eps_p[is2, 2] * np.exp(-Kt * om[is2])
        t = hp[is2, 0:2]
        nt = np.linalg.norm(t, axis=-1, keepdims=True)
        t = t / np.where(nt > 0, nt, 1.0)
        P = np.einsum('na,nb->nab', t, t.conj())
        Ai[:, 0:2, 0:2] = ((eps_p[is2, 0] + eps_p[is2, 1]) * np.exp(-Kpp * om[is2]))[:, None, None] * P
        A[is2] = Ai
    if is3.any():
        d = eps_p[is3] * np.exp(-Kp_vec[is3] * om[is3][:, None])
        idx = np.nonzero(is3)[0]
        ar3 = np.arange(3)
        A[idx[:, None], ar3[None, :], ar3[None, :]] = d
    return A


def br_fast(card, U, cls, tabs, z_list=Z_FAST, producers=(0, 1, 2), F=None):
    """For chart points U: (best BR_fast over producers and z, its producer, its z) arrays.  F (optional) are the K0
    margins of U; points with F < 0 get inf."""
    U = np.atleast_2d(np.asarray(U, float))
    n = len(U)
    best = np.full(n, np.inf)
    bp = np.full(n, -1)
    bz = np.full(n, np.nan)
    p_, G, ok, M, mDp = _point_arrays(card, U, cls)
    ok = ok & (M[:, 2] <= B.IN['cap'])
    if F is not None:
        ok = ok & (np.asarray(F) >= 0)
    if not ok.any():
        return best, bp, bz
    idx = np.nonzero(ok)[0]
    Ma, mDa, Ga = M[idx], mDp[idx], G[idx]
    h = mDa / B.V_EW
    vt = p_['vt'][idx]
    mII = vt[:, None, None] * Ga.conj()
    with np.errstate(all='ignore'):
        e1, e2 = B.eps_parts(h, Ma, mII)
        eps = B.eps_total(e1, e2, Ma, B.gauge_dilution(h, Ma), B.IN['mR'])
        K = B.K_batch(mDa, Ma)
    keff_n = np.zeros((len(idx), 3))
    for i in range(3):
        ke = mII.copy()
        for j in range(3):
            heavier = Ma[:, j] > Ma[:, i]
            ke = ke + np.where(heavier[:, None, None],
                               B.V_EW ** 2 * np.einsum('na,nb->nab', h[:, :, j], h[:, :, j]) / Ma[:, j][:, None, None],
                               0.0)
        keff_n[:, i] = np.linalg.norm(ke, axis=(-2, -1)) * 1e9
    allm = np.ones((len(idx), 3), bool)
    for p in producers:
        Mp = Ma[:, p]
        m_phi = L.PHI_THRESH * 2.0 * Mp
        for z in z_list:
            T = Mp / z
            mask = (m_phi <= L.M_PHI_MAX) & (T <= B.T_G) & (T >= L.T_RH_MIN)
            Kp = K[:, p, :].sum(-1)
            mask &= Kp * z * z >= 1.0
            staged = Ma / T[:, None] <= B.ZMAX_STAGE
            for j in range(3):
                if j == p:
                    continue
                ratio = np.maximum(Ma[:, j], Mp) / np.minimum(Ma[:, j], Mp)
                need = np.where((Ma[:, j] > Mp) & staged[:, j], max(B.HIER, B.HIER_HEAVY), B.HIER)
                mask &= ratio >= need
            mask &= 0.186 * (Mp / 1e10) * keff_n[:, p] ** 2 / max(z, 1.0) <= B.DL2_MAX
            if not mask.any():
                continue
            with np.errstate(all='ignore'):
                tail = (Ma / T[:, None] > B.TAIL_Z) | (Ma > B.TAIL_M)
                Rth = B.CONV * B.scheme_fast(h, Ma, K, eps, T, 'zero', tabs, allm) / B.ETA_OBS
                Rthc = B.CONV * B.scheme_fast(h, Ma, K, eps, T, 'zero', tabs, ~tail) / B.ETA_OBS
                A0 = nt_initial(h, K, eps[:, p, :], T, np.full(len(idx), z), K[:, p, :], tabs, p)
                Nnt = washout_only(h, Ma, K, T, tabs, A0, p)
                N1 = L.n1_per_br(T, m_phi)
                Rnt = B.CONV * N1 * Nnt / B.ETA_OBS
                br = np.maximum(0.0, np.maximum((B.R_THR - Rth) / Rnt, (B.R_THR / 2 - Rthc) / Rnt))
                br = np.where((Rnt > 0) & mask & np.isfinite(br), br, np.inf)
                br = np.where(mask & (Rth >= B.R_THR) & (Rthc >= B.R_THR / 2), 0.0, br)
            better = br < best[idx]
            best[idx] = np.where(better, br, best[idx])
            bp[idx] = np.where(better, p, bp[idx])
            bz[idx] = np.where(better, z, bz[idx])
    return best, bp, bz
