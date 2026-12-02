"""Test GL-C, part C3 machinery: the heavy spectrum of the GW vacuum on D5 and m_R from one-loop threshold matching.

Record machinery reused (read-only imports from N/proton_decay_audit_2026-10-29/working/):
- audit_common.py (A): SM component tables, comp_b (GUT-normalised one-loop b of a scalar component);
- record_copies/pt_engine.py (E): Buttazzo et al. MS-bar couplings at M_t and the two-loop SM RGE (as in i2/i4);
- i4_thresholds_dim5.py part T2 (copied here, not imported, since that script runs at import): Hall's one-loop matching
    D_i = -(b_i^S / 2pi) ln(M_S/mu)  (each heavy scalar component),
    D_i = -(T_i(V) / 12pi) (1 - 21 ln(M_V/mu))  (each heavy vector multiplet, MS-bar constant),
    T(LQ) = (8/5, 0, 1), T(W_R) = (6/5, 0, 0) (b1 GUT, b2, b3 order); Z', the scalon and nu_R are SM singlets;
  and the parity condition (1/a1 - D1) - 0.6 (1/a2 - D2) - 0.4 (1/a3 - D3) = 0 solved for the matching scale.
Mass eigenspaces are classified by the SM Casimirs computed from W1's generators (no table lookup):
  b_i(E) = (1/6) tr_E(C2_i) / dim(G_i), C2_i = -sum_{A in i} t_A t_A (real scalars), U(1)_Y GUT factor 3/5,
  Y = T3R + sqrt(6)/3 T15 (unbroken at D5: Y n_D5 = 0 is checked)."""
import sys, math, pathlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import glc_common as G

AUD = G.NOTES / 'proton_decay_audit_2026-10-29' / 'working'
sys.path.insert(0, str(AUD)); sys.path.insert(0, str(AUD / 'record_copies'))
import audit_common as A      # noqa: E402
import pt_engine as E         # noqa: E402

PI = math.pi
W_T = {'LQ': np.array([8 / 5, 0.0, 1.0]), 'WR': np.array([6 / 5, 0.0, 0.0])}   # i4 T2


def sm_solution(inputs=None, loops=2):
    I = dict(E.INPUTS); I.update(inputs or {})
    cp = E.buttazzo_couplings(I['Mt'], I['Mh'], I['alphas'], I['MW'])
    return solve_ivp(lambda t, y: E.sm_rhs(t, y, loops=loops), (math.log(I['Mt']), math.log(1e17)),
                     [cp['g1'], cp['g2'], cp['g3'], cp['yt'], cp['lam']], method='DOP853', rtol=1e-11, atol=1e-13,
                     dense_output=True)


class SMEmbed:
    def __init__(self, m):
        self.m = m; C = m.C; n = C.n
        su3 = [np.pad(T, ((0, 1), (0, 1))) for T in __import__('pscore').su_n_generators(3)]
        self.t3 = np.array([self._real_gen4(C, T) for T in su3])
        self.tL = C.t[15:18]
        self.tY = C.t[20] + math.sqrt(6) / 3 * C.t[14]
        self.C3 = -np.einsum('aij,ajk->ik', self.t3, self.t3)
        self.CL = -np.einsum('aij,ajk->ik', self.tL, self.tL)
        self.CY = -self.tY @ self.tY
        nD5 = m.nD5
        self.check = dict(su3=float(np.abs(self.t3 @ nD5).max()), su2L=float(np.abs(self.tL @ nD5).max()),
                          Y=float(np.abs(self.tY @ nD5).max()))
        P0 = C.off['P']
        self.up = [P0 + k for k in (0, 2, 4, 6)]     # Re/Im of Phi[0,0], Phi[1,0]: column 0 = up type (W1 R9)
        self.dn = [P0 + k for k in (1, 3, 5, 7)]

    @staticmethod
    def _real_gen4(C, T):
        """real generator of an su(4) element T on all fields (fields.Content._gens rule, kind '4')."""
        I2 = np.eye(2)
        t = np.zeros((C.n, C.n))
        for name, nc in C.fields:
            o = C.off[name]
            for col in range(2 * nc):
                e = np.zeros(C.n); e[o + col] = 1.0
                F = C.tensor(e, name)
                if name in ('R', 'L'):
                    H = F.reshape(8, 8); Gm = np.kron(T, I2)
                    dF = (1j * (Gm @ H + H @ Gm.T)).reshape(4, 2, 4, 2)
                else:
                    dF = np.zeros_like(F)
                t[o:o + 2 * nc, o + col] = C.coords_from_tensor(name, dF)
        return t

    def b_of(self, V):
        """(b1 GUT, b2, b3) of the real subspace spanned by the orthonormal columns of V."""
        S3 = np.trace(V.T @ self.C3 @ V) / 8; S2 = np.trace(V.T @ self.CL @ V) / 3; SY = np.trace(V.T @ self.CY @ V)
        return np.array([3 / 5 * SY, S2, S3]) / 6.0


def spectrum(m, emb, c, g, v, second='portal', up_light=True, cluster_rtol=1e-7):
    """Heavy SM-charged scalar eigenspaces at v n_D5 from the tree Hessian of c (couplings g), and vector ratios.
    second: 'portal' (down-type doublet at its own portal mass, primary), 'light' (at 1 TeV), 'MWR' (at M_WR).
    Returns dict with list of (b, ln(M/M_WR)), r_LQ, r_Zp, M_WR, the Goldstone/radial count, the minimum mass^2."""
    C = m.C; n = C.n; nD5 = m.nD5
    Vpp = np.tensordot(c, m.H_D5, axes=1)
    M2 = v * v * Vpp
    Gs = np.array([t @ nD5 for t in C.t]).T            # n x 21
    U, s, _ = np.linalg.svd(Gs, full_matrices=False)
    Gb = U[:, s > 1e-9 * s.max()]                       # Goldstone basis (9)
    E_up = np.eye(n)[:, emb.up]; E_dn = np.eye(n)[:, emb.dn]
    m2_up = float(np.linalg.eigvalsh(E_up.T @ M2 @ E_up).mean()); m2_dn = float(np.linalg.eigvalsh(E_dn.T @ M2 @ E_dn).mean())
    mix_ud = float(np.abs(E_up.T @ M2 @ E_dn).max() / max(abs(m2_dn), 1e-300))
    remove = [Gb, nD5[:, None], E_up, E_dn]             # both doublets handled explicitly below
    Rm = np.concatenate(remove, axis=1)
    Q, _ = np.linalg.qr(Rm)
    Pc = np.eye(n) - Q @ Q.T
    Uc, sc, _ = np.linalg.svd(Pc)
    B = Uc[:, sc > 0.5]                                 # orthonormal basis of the complement
    Mr = B.T @ M2 @ B
    ev, evec = np.linalg.eigh(Mr)
    gv = {0: g['4'], 1: g['L'], 2: g['R']}
    MV = np.linalg.eigvalsh(C.mass2(v * nD5, gv))
    MWR2 = C.mass2(v * nD5, gv)[18, 18]
    MWR = math.sqrt(MWR2)
    # cluster eigenvalues
    out = []; i = 0
    order = np.argsort(ev)
    ev = ev[order]; evec = evec[:, order]
    while i < len(ev):
        j = i + 1
        while j < len(ev) and abs(ev[j] - ev[i]) <= cluster_rtol * max(abs(ev[i]), 1e-30) + 1e-14 * MWR2:
            j += 1
        Vsub = B @ evec[:, i:j]
        b = emb.b_of(Vsub)
        out.append(dict(m2=float(ev[i:j].mean()), dim=j - i, b=b))
        i = j
    tach = min(e['m2'] for e in out)
    heavy = []
    for e in out:
        if e['m2'] <= 0:
            heavy.append((e['b'], None, e)); continue
        heavy.append((e['b'], 0.5 * math.log(e['m2'] / MWR2), e))
    # the two doublets of Phi: up type tuned light (SM Higgs, stays in the SM running; input (v)); the down type at
    # its portal mass (primary), or at 1 TeV ('light') or at M_WR ('MWR') as variants
    b_dn = emb.b_of(E_dn)
    if second == 'portal':
        lm_dn = 0.5 * math.log(m2_dn / MWR2) if m2_dn > 0 else None
    elif second == 'light':
        lm_dn = math.log(1000.0 / MWR)
    else:
        lm_dn = 0.0
    heavy.append((b_dn, lm_dn, dict(m2=m2_dn, dim=4, b=b_dn, doublet='down')))
    if not up_light:
        heavy.append((emb.b_of(E_up), 0.5 * math.log(m2_up / MWR2) if m2_up > 0 else None, dict(m2=m2_up, dim=4, doublet='up')))
    nz = MV[MV > 1e-10 * MV.max()]
    vals, cnt = np.unique(np.round(nz / MWR2, 8), return_counts=True)
    rLQ = math.sqrt(vals[cnt == 6][0]); rZp = math.sqrt(vals[cnt == 1][0])
    return dict(heavy=heavy, rLQ=rLQ, rZp=rZp, MWR=MWR, nGold=Gb.shape[1], min_m2=tach, clusters=out,
                m2_up=m2_up, m2_dn=m2_dn, mix_ud=mix_ud, MV_counts=dict(zip(vals.tolist(), cnt.tolist())))


def thresholds_D(heavy, rLQ, ln_kappa=0.0, extra=()):
    """Delta(1/alpha_i) for i = 1, 2, 3 at the matching scale mu = kappa M_WR."""
    D = np.zeros(3)
    for b, lm, _ in heavy:
        if lm is None:
            continue
        D += -b / (2 * PI) * (lm - ln_kappa)
    for b, lm in extra:
        D += -b / (2 * PI) * (lm - ln_kappa)
    for key, r in (('LQ', rLQ), ('WR', 1.0)):
        D += -W_T[key] / (12 * PI) * (1 - 21 * (math.log(r) - ln_kappa))
    return D


def mR_own(sm, D, ln_kappa=0.0):
    """solve (a1 - D1) - 0.6 (a2 - D2) - 0.4 (a3 - D3) = 0 for the matching scale mu; M_WR = mu / kappa.
    Returns M_WR, mu, PS couplings at mu (g4, gL = gR), y_t(mu) (SM, no threshold)."""
    def f(t):
        a = 4 * PI / sm.sol(t)[:3] ** 2
        return (a[0] - D[0]) - 0.6 * (a[1] - D[1]) - 0.4 * (a[2] - D[2])
    tR = brentq(f, math.log(1e11), math.log(1e16), xtol=1e-12)
    a = 4 * PI / sm.sol(tR)[:3] ** 2
    g4 = math.sqrt(4 * PI / (a[2] - D[2])); gL = math.sqrt(4 * PI / (a[1] - D[1]))
    return dict(MWR=math.exp(tR - ln_kappa), mu=math.exp(tR), g4=g4, gL=gL, yt=float(sm.sol(tR)[3]))
