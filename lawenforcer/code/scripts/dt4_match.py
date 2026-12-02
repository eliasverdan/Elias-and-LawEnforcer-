"""dt4_match.py -- test T4 (RESULTS_2026-09-25_T4_testM_robustness.md): the improved matching of Test M's light-Higgs
quartic at the PS -> SM matching scale, and the declared run-time rebinding of pt_engine.down_run.

A library module (no start-up check itself; dt4_run.py does it). Uses dt2_quartics (T2's module, unchanged) for the
46 real fields, the 22 invariant tensors and the one-loop running of the quartics.

(1) Full-content running: the 22 quartics from zero at k_tr to mu_m along a trajectory (f_L = f).
(2) One-loop Coleman-Weinberg matching (MS-bar, Landau gauge) of lambda at mu_m: heavy scalars (46 x 46 Hessian),
    heavy vectors (21 x 21), the heavy Majorana neutrino; heavy radial fields minimised at each h; lambda_eff = 4 x the h^4
    coefficient of a degree-4 polynomial fit in h^2 over h/w in {0.01, ..., 0.08}.
(3) The rebinding: lambda(mu_m) = lam_h - lam_hs^2/(lam_s - c_T/2) + delta, (c_T, delta) carried in cfg.
Units inside the matching: w = 1 (w = 2 m_R / g_R(m_R)).
"""
import math, time, hashlib, pathlib
import numpy as np
from scipy.integrate import solve_ivp
import pt_engine as E
import pl_common as PLC
import dt2_quartics as QT

HERE = pathlib.Path(__file__).resolve().parent
IDX = QT.IDX
K1 = QT.K1
PI = math.pi
NF = QT.NF

# ======================================================================================================================
# 1. the machinery: tensors and beta tables (the slow scalar-loop table is cached, keyed by dt2_quartics' sha256)
# ======================================================================================================================
_M = {}


def machinery(log=print):
    if _M:
        return _M['bt']
    sha = hashlib.sha256((HERE / 'dt2_quartics.py').read_bytes()).hexdigest()
    cache = HERE.parent / 'results' / ('dt4_beta_tables_%s.npz' % sha[:12])

    class _BT:
        pass
    bt = _BT()
    t0 = time.time()
    bt.R4, bt.RL, bt.RR = QT.generators()
    bt.T = QT.invariant_tensors()
    V = np.array([T.ravel() for T in bt.T])
    bt.V = V
    bt.G = V @ V.T
    bt.Ginv = np.linalg.inv(bt.G)
    if cache.exists():
        z = np.load(cache)
        bt.box = {k[4:]: z[k] for k in z.files if k.startswith('box_')}
        bt.S = {k[2:]: z[k] for k in z.files if k.startswith('S_')}
        bt.Y = {k[2:]: z[k] for k in z.files if k.startswith('Y_')}
        bt.Q = z['Q']
        log('  beta tables loaded from %s (%.0f s)' % (cache.name, time.time() - t0))
    else:
        full = QT.Beta(log=log)
        bt.box, bt.S, bt.Y, bt.Q = full.box, full.S, full.Y, full.Q
        arrs = {('box_' + k): v for k, v in bt.box.items()}
        arrs.update({('S_' + k): v for k, v in bt.S.items()})
        arrs.update({('Y_' + k): v for k, v in bt.Y.items()})
        arrs['Q'] = bt.Q
        np.savez(cache, **arrs)
        log('  beta tables built and cached to %s (%.0f s)' % (cache.name, time.time() - t0))
    bt.beta = lambda c, g4, gL, gR, yt, yn, f, fL: QT.Beta.beta(bt, c, g4, gL, gR, yt, yn, f, fL)
    _M['bt'] = bt
    return bt


def run_quartics(tr, t_hi, t_lo, fL_mode='f'):
    """the 22 quartics from zero at t_hi down to t_lo along the PS trajectory tr (dt2_run's integrator)."""
    bt = machinery()

    def rhs(t, c):
        y = E.ps_state(tr, t)[0]
        f = y[5]
        return K1 * bt.beta(c, y[0], y[1], y[2], y[3], y[4], f, f if fL_mode == 'f' else 0.0)
    sol = solve_ivp(rhs, (t_hi, t_lo), np.zeros(22), method='DOP853', rtol=1e-10, atol=1e-13, dense_output=True)
    if sol.status < 0:
        raise RuntimeError(sol.message)
    return sol


# ======================================================================================================================
# 2. the tree potential on the 46 fields and the one-loop matching
# ======================================================================================================================
SIG = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
I_S = QT.BLK['XR'][0] + 6                     # X_R complex index 6 = X[3, 0] (x part): the nu_R-line radial field s
I_TAU = QT.TRI['TR'] + 2                      # T_R component t_3
I_TL3 = QT.TRI['TL'] + 2


class Matcher:
    """Tree potential V = sum_k c_k I_k + mu_T [tr(T_R X_R^+X_R) + tr(T_L X_L^+X_L)] + 1/2 phi.M2.phi, and its one-loop
    Coleman-Weinberg potential from the heavy states. Units w = 1."""

    def __init__(self, c, g, yuk, mu_over_w, cT=0.0, mT_over_mX=8.0, heavy_over_mR=1.0, model='M1', log=None):
        bt = machinery()
        self.bt = bt
        self.c = np.array(c, float)
        self.g4, self.gL, self.gR = g
        self.yt, self.yn, self.f = yuk
        self.mu2 = mu_over_w ** 2
        self.model = model
        self.mR = self.gR / 2.0                                   # m_R / w
        self.Mheavy = heavy_over_mR * self.mR
        self.cT = cT
        self.mT_over_mX = mT_over_mX
        # heavy/light threshold: (0.1 w)^2, lowered to (M_heavy/3)^2 when the declared heavy masses fall below 0.14 w
        # (variant W12b), so that no declared heavy state is dropped as light
        self.thr = 0.01 if self.Mheavy ** 2 >= 0.02 else self.Mheavy ** 2 / 9.0
        self.log = log or (lambda *a: None)
        # forms
        self.F_XR = QT.herm_form(np.eye(8), 'XR')
        self.F_XL = QT.herm_form(np.eye(8), 'XL')
        self.F_TR, self.F_TL = QT.tri_form('TR'), QT.tri_form('TL')
        self.F_col = [QT.herm_form(np.kron(np.eye(2), QT.unit(2, a, a)), 'Phi') for a in range(2)]
        self.F_aR = [QT.herm_form(np.kron(np.eye(4), SIG[a].T), 'XR') for a in range(3)]
        self.F_aL = [QT.herm_form(np.kron(np.eye(4), SIG[a].T), 'XL') for a in range(3)]
        # generators scaled by couplings (vector masses)
        self.Rg = [self.g4 * R for R in bt.R4] + [self.gL * R for R in bt.RL] + [self.gR * R for R in bt.RR]
        self.kappa = 0.0
        self.muT = 0.0
        self.m2 = dict(X=0.0, XL=0.0, T=0.0, up=0.0, dn=0.0)
        self._setup()

    # -------------------------------------------------------------------------------------------------------------
    def couplings(self):
        c = self.c.copy()
        if self.model == 'M1':
            for (t, q) in (('tR', 'qR'), ('tL', 'qL')):
                c[IDX[t]] += self.kappa
                c[IDX[q]] -= self.kappa
        return c

    def build_T(self):
        c = self.couplings()
        Ts = sum(ck * Tk for ck, Tk in zip(c, self.bt.T))
        self.Tmat = Ts.reshape(NF * NF, NF * NF)

    def M2(self):
        m = self.m2
        M = 2 * m['X'] * self.F_XR + 2 * m['XL'] * self.F_XL + 2 * m['T'] * (self.F_TR + self.F_TL)
        M = M + 2 * m['up'] * self.F_col[self.col_up] + 2 * m['dn'] * self.F_col[1 - self.col_up]
        return M

    def potential(self, phi, hess=True):
        """V, gradient, Hessian of the tree potential."""
        H4 = 0.5 * (self.Tmat @ np.kron(phi, phi)).reshape(NF, NF)
        V = float(phi @ H4 @ phi) / 12.0
        g = H4 @ phi / 3.0
        H = H4.copy()
        if self.muT != 0.0:
            for (Fa, off) in ((self.F_aR, QT.TRI['TR']), (self.F_aL, QT.TRI['TL'])):
                for a in range(3):
                    ta = phi[off + a]
                    Fp = Fa[a] @ phi
                    V += 0.5 * self.muT * ta * float(phi @ Fp)
                    g = g + self.muT * ta * Fp
                    g[off + a] += 0.5 * self.muT * float(phi @ Fp)
                    H = H + self.muT * ta * Fa[a]
                    H[off + a, :] += self.muT * Fp
                    H[:, off + a] += self.muT * Fp
        M2 = self.M2()
        V += 0.5 * float(phi @ M2 @ phi)
        g = g + M2 @ phi
        H = H + M2
        return V, g, (H + H.T) / 2

    def vector_m2(self, phi):
        A = np.array([R @ phi for R in self.Rg])
        Mv = A @ A.T
        return np.linalg.eigvalsh((Mv + Mv.T) / 2)

    def config(self, h, s, tau):
        phi = np.zeros(NF)
        phi[self.i_h] = h
        phi[I_S] = s
        phi[I_TAU] = tau
        return phi

    # -------------------------------------------------------------------------------------------------------------
    def _setup(self):
        """choose the light direction, the declared masses, kappa (M1) or mu_T (M3), and the tree vacuum."""
        self.build_T()
        # light direction: the neutral component of the Phi column paired with X[3, 0] (column 0): the one of
        # Phi_{00}, Phi_{10} that leaves nine massless vectors at h != 0
        self.col_up = 0
        best = None
        for i in range(2):
            cand = QT.BLK['Phi'][0] + (2 * i + 0)            # x part of complex index 2i + alpha, alpha = 0
            phi = np.zeros(NF); phi[cand] = 0.05; phi[I_S] = 1.0
            A = np.array([R @ phi for R in self.Rg]); ev = np.linalg.eigvalsh(A @ A.T)
            nz = int(np.sum(ev < 1e-12))
            if nz == 9:
                best = cand
        if best is None:
            raise RuntimeError('no neutral light direction with nine massless vectors')
        self.i_h = best
        # triplet cubic (M3): mu_T from c_T = mu_T^2 / (4 m_T^2), m_T^2 = (mT_over_mX)^2 |m_X^2| (m_X^2 at tree level)
        lam0 = self.c[IDX['tR']] + self.c[IDX['qR']]
        mX2_tree = -lam0                                    # tree: m_X^2 s + lam_s s^3 = 0 at s = 1 (V = m_X^2 s^2/2 + lam_s s^4/4)
        if self.model == 'M3':
            mT2 = (self.mT_over_mX ** 2) * abs(mX2_tree)
            self.m2['T'] = mT2
            self.muT = 2.0 * math.sqrt(mT2) * math.sqrt(self.cT)
        # declared masses from the tree Hessian at the tree vacuum: iterate the vacuum conditions and mass settings
        tau = 0.0
        for it in range(60):
            if self.model == 'M3':
                # tau from dV/dtau = 0 (1D Newton on the tree potential)
                for _ in range(30):
                    V, gr, H = self.potential(self.config(0.0, 1.0, tau))
                    step = gr[I_TAU] / H[I_TAU, I_TAU]
                    tau -= step
                    if abs(step) < 1e-15:
                        break
            V, gr, H = self.potential(self.config(0.0, 1.0, tau))
            # m_X^2 from dV/ds = 0 at s = 1 (tree)
            self.m2['X'] -= gr[I_S] / 1.0
            V, gr, H = self.potential(self.config(0.0, 1.0, tau))
            ev_changed = self._set_masses(H)
            if abs(gr[I_S]) < 1e-14 and not ev_changed:
                break
        self.tau0 = tau
        self.tree_vacuum_H = H

    def _block_eigs(self, H, sl):
        idx = np.arange(sl[0], sl[1])
        return np.linalg.eigvalsh(H[np.ix_(idx, idx)])

    def _set_masses(self, H):
        """adjust m_XL^2, m_dn^2, m_T^2 (M1), kappa (M1) and m_up^2 so that the declared states sit at M_heavy and h is
        massless at h = 0. Returns True if something moved by more than 1e-14."""
        M2d = self.Mheavy ** 2
        moved = False
        # X_L block: lightest eigenvalue = M2d
        o, n = QT.BLK['XL']
        e = self._block_eigs(H, (o, o + 2 * n)).min()
        d = M2d - e
        if abs(d) > 1e-14:
            self.m2['XL'] += d; moved = True
        # h_d: the Phi column not paired with X; its eigenvalues are the Phi-block eigenvalues on that column
        P = self._col_projector(1 - self.col_up)
        idx = np.where(np.diag(P) > 0.5)[0]
        e = np.linalg.eigvalsh(H[np.ix_(idx, idx)]).min()
        d = M2d - e
        if abs(d) > 1e-14:
            self.m2['dn'] += d; moved = True
        # h_u: the light direction massless at h = 0 (the whole up column)
        P = self._col_projector(self.col_up)
        idx = np.where(np.diag(P) > 0.5)[0]
        e = np.linalg.eigvalsh(H[np.ix_(idx, idx)]).min()
        if abs(e) > 1e-14:
            self.m2['up'] -= e; moved = True
        # triplets (M1: inert, declared mass; M3: m_T fixed by 8|m_X|)
        if self.model == 'M1':
            for off in (QT.TRI['TR'], QT.TRI['TL']):
                e = np.linalg.eigvalsh(H[off:off + 3, off:off + 3]).min()
                d = M2d - e
                if abs(d) > 1e-14:
                    self.m2['T'] += d; moved = True
                break
            # kappa: the coloured X_R states (non-Goldstone, non-radial) at M2d
            ec = self._coloured_xr(H)
            if ec is not None and abs(ec - M2d) > 1e-14:
                # the coloured eigenvalues are linear in kappa: probe the slope
                k0 = self.kappa
                self.kappa = k0 + 0.01; self.build_T()
                _, _, H1 = self.potential(self.config(0.0, 1.0, 0.0))
                e1 = self._coloured_xr(H1)
                slope = (e1 - ec) / 0.01
                self.kappa = k0 + (M2d - ec) / slope
                self.build_T()
                moved = True
        return moved

    def _col_projector(self, col):
        o, n = QT.BLK['Phi']
        P = np.zeros((NF, NF))
        for i in range(2):
            k = 2 * i + col
            P[o + k, o + k] = 1.0
            P[o + n + k, o + n + k] = 1.0
        return P

    def _coloured_xr(self, H):
        """the lightest X_R eigenvalue that is neither a Goldstone (~0) nor the radial mode."""
        o, n = QT.BLK['XR']
        idx = np.arange(o, o + 2 * n)
        ev, V = np.linalg.eigh(H[np.ix_(idx, idx)])
        cand = []
        for k in range(len(ev)):
            v = V[:, k]
            if abs(ev[k]) < 1e-9:
                continue
            if abs(v[I_S - o]) > 0.5:                        # the radial mode
                continue
            cand.append(ev[k])
        return min(cand) if cand else None

    # -------------------------------------------------------------------------------------------------------------
    def V1(self, phi):
        """one-loop CW potential of the heavy states (threshold (0.1 w)^2)."""
        thr = self.thr
        V, g, H = self.potential(phi)
        es = np.linalg.eigvalsh(H)
        ev = self.vector_m2(phi)
        s = phi[I_S]
        h = phi[self.i_h]
        MN = self.f * s
        mD = self.yn * h / math.sqrt(2.0)
        Mp = 0.5 * (MN + math.sqrt(MN * MN + 4 * mD * mD))
        tot = 0.0
        neg = 0
        for m2 in es:
            if m2 > thr:
                tot += m2 * m2 * (math.log(m2 / self.mu2) - 1.5)
            elif m2 < -thr:
                neg += 1
        for m2 in ev:
            if m2 > thr:
                tot += 3.0 * m2 * m2 * (math.log(m2 / self.mu2) - 5.0 / 6.0)
        if Mp * Mp > thr:
            tot -= 2.0 * Mp ** 4 * (math.log(Mp * Mp / self.mu2) - 1.5)
        return tot / (64 * PI * PI), neg

    def Vtot(self, h, s, tau, loop=True):
        phi = self.config(h, s, tau)
        V, g, H = self.potential(phi, hess=False)
        if loop:
            v1, neg = self.V1(phi)
            return V + v1
        return V

    def minimise(self, h, loop=True, s0=1.0, tau0=None):
        """Newton in (s[, tau]) with central differences."""
        tau = self.tau0 if tau0 is None else tau0
        s = s0
        vars_ = 2 if self.model == 'M3' else 1
        eps = 1e-4
        for it in range(40):
            f = lambda ss, tt: self.Vtot(h, ss, tt, loop)
            f0 = f(s, tau)
            gs = (f(s + eps, tau) - f(s - eps, tau)) / (2 * eps)
            hss = (f(s + eps, tau) - 2 * f0 + f(s - eps, tau)) / eps ** 2
            if vars_ == 2:
                gt = (f(s, tau + eps) - f(s, tau - eps)) / (2 * eps)
                htt = (f(s, tau + eps) - 2 * f0 + f(s, tau - eps)) / eps ** 2
                hst = (f(s + eps, tau + eps) - f(s + eps, tau - eps) - f(s - eps, tau + eps) + f(s - eps, tau - eps)) / (4 * eps * eps)
                Hm = np.array([[hss, hst], [hst, htt]])
                st = np.linalg.solve(Hm, [gs, gt])
                s -= st[0]; tau -= st[1]
                if max(abs(st[0]), abs(st[1])) < 1e-12:
                    break
            else:
                st = gs / hss
                s -= st
                if abs(st) < 1e-12:
                    break
        return self.Vtot(h, s, tau, loop), s, tau, hss

    def one_loop_vacuum(self):
        """re-solve m_X^2 so that s = 1 is the one-loop minimum at h = 0 (fixed-point iteration)."""
        for it in range(30):
            eps = 1e-5
            gs = (self.Vtot(0.0, 1.0 + eps, self.tau0) - self.Vtot(0.0, 1.0 - eps, self.tau0)) / (2 * eps)
            self.m2['X'] -= gs
            if self.model == 'M3':
                _, _, tau, _ = self.minimise(0.0, True, 1.0, self.tau0)
                self.tau0 = tau
            if abs(gs) < 1e-13:
                break

    def lambda_eff(self, loop=True, hs=None):
        hs = np.arange(1, 9) * 0.01 if hs is None else np.asarray(hs)
        if loop:
            self.one_loop_vacuum()
        V0, s0, t0_, h0 = self.minimise(0.0, loop)
        vals = []
        s, t = s0, t0_
        for h in hs:
            v, s, t, _ = self.minimise(h, loop, s, t)
            vals.append(v - V0)
        A = np.array([[h ** (2 * k) for k in range(1, 5)] for h in hs])
        coef, *_ = np.linalg.lstsq(A, np.array(vals), rcond=None)
        return 4.0 * coef[1], dict(curv_s=h0, V0=V0, s0=s0, tau0=t0_)

    def heavy_scalars_positive(self):
        """(d'): every heavy scalar mass^2 positive. Run 2: the heavy states only. (1) the tree Hessian at the tree
        vacuum (the declared-mass Hessian of _setup); (2) the Hessian after the one-loop re-tuning of m_X^2, on the
        complement of the gauge-orbit (Goldstone) directions and of the light up column. Run 1 took all eigenvalues of
        the re-tuned tree Hessian, which counts the would-be Goldstones (mass^2 = minus the one-loop tadpole there)."""
        H0 = self.tree_vacuum_H
        e_tree = np.linalg.eigvalsh(H0)
        phi = self.config(0.0, 1.0, self.tau0)
        V, g, H = self.potential(phi)
        tang = np.array([R @ phi for R in self.Rg]).T                      # NF x 21 gauge-orbit tangents
        P = self._col_projector(self.col_up)
        light = np.eye(NF)[:, np.where(np.diag(P) > 0.5)[0]]
        B = np.hstack([tang, light])
        U, S, _ = np.linalg.svd(B, full_matrices=True)
        r = int(np.sum(S > 1e-10 * max(1.0, S[0])))
        Q = U[:, r:]                                                          # orthonormal complement
        e_heavy = np.linalg.eigvalsh(Q.T @ H @ Q)
        emin = float(min(e_tree.min(), e_heavy.min()))
        return bool(e_tree.min() > -1e-9 and e_heavy.min() > -1e-9), emin


# ======================================================================================================================
# 3. delta at a solved point, and the rebinding
# ======================================================================================================================
def point_couplings(tr, cfg, fL_mode='f'):
    """PS couplings and the 22 full-running quartics at the matching scale mu_m of trajectory tr."""
    tm, tk = tr.tm, tr.t_start
    y = np.array(E.ps_state(tr, tm)[0])
    sol = run_quartics(tr, tk, tm, fL_mode)
    c = sol.y[:, -1]
    # the ratio mu_m / w: w = 2 m_R / g_R(m_R); m_R = exp(tr.x[0]); g_R at m_R from the PS trajectory (or at mu_m)
    tR = tr.x[0]
    gR_mR = float(E.ps_state(tr, tR)[0][2]) if tR >= tm - 1e-12 else float(y[2])
    w = 2.0 * math.exp(tR) / gR_mR
    return y, c, w


def delta_at(tr, cfg, model='M1', cT=0.0, heavy_over_mR=1.0, log=None, return_detail=False, mT_over_mX=8.0,
             loop=True):
    """delta = lambda_eff(one loop, full running) - (lam_h - lam_hs^2/(lam_s - c_T/2))_engine at mu_m.

    v3 branch (W4; run 2): the v3 trajectory has removed s and N above mu_m, so lambda_eff is computed on the
    trajectory of the same unknowns without v3 (all fields present down to mu_m), and the engine's tree matched quartic
    is the v3 branch's own (its Schur complement at M_s run to mu_m), so that the matched quartic is lambda_eff there."""
    tr_v3 = None
    if getattr(tr, 'v3', None) is not None:
        tr_v3 = tr
        cfg_nv = dict(cfg); cfg_nv['v3'] = False; cfg_nv['t4_delta'] = 0.0
        tr = down_run_t4(np.array(tr_v3.x, float), tr_v3.n, cfg_nv, t_end=math.log(E.INPUTS['MZ']), dense=True)
    y, c, w = point_couplings(tr, cfg)
    mu = math.exp(tr.tm)
    mt = Matcher(c, (y[0], y[1], y[2]), (y[3], y[4], y[5]), mu / w, cT=cT, heavy_over_mR=heavy_over_mR, model=model,
                 log=log, mT_over_mX=mT_over_mX)
    lam1, det1 = mt.lambda_eff(loop=loop)
    pos, emin = mt.heavy_scalars_positive()
    if tr_v3 is None:
        lam_engine = y[6] - y[7] ** 2 / (y[8] - cT / 2.0)
    else:
        lam_engine = tr_v3.lam_match - cfg.get('t4_delta', 0.0)
    out = dict(lam_1loop=lam1, lam_engine_tree=lam_engine, delta=lam1 - lam_engine, curv_s=det1['curv_s'],
               heavy_positive=pos, min_scalar_m2=emin, w=w, mu_over_w=mu / w, kappa=mt.kappa, muT=mt.muT,
               c_full=dict(lam_h=float(c[IDX['Phi1']]), lam_hs=float((c[IDX['pi1R']] + c[IDX['pi2R']]) / 2),
                           lam_s=float(c[IDX['tR']] + c[IDX['qR']])),
               y_mu=[float(v) for v in y])
    if return_detail:
        out['matcher'] = mt
    return out


_ORIG_DOWN_RUN = E.down_run


def down_run_t4(x, n, cfg, t_end=None, dense=False):
    """pt_engine.down_run with the matched quartic lam_h - lam_hs^2/(lam_s - c_T/2) + delta (declared rebinding)."""
    cT = cfg.get('t4_cT', 0.0)
    dl = cfg.get('t4_delta', 0.0)
    if cfg['v3']:
        tr = _ORIG_DOWN_RUN(x, n, cfg, t_end=t_end, dense=dense)
        if dl == 0.0:
            return tr
        lam0 = tr.lam_match + dl
        yps = tr.yps_m
        g1, g2, g3 = E.match_ps_to_sm(yps, cfg['v7'], cfg['content'])
        if t_end is None:
            t_end = math.log(cfg['Mt_in'])
        sm = E.integrate(E.sm_rhs, tr.tm, t_end, [g1, g2, g3, yps[3], lam0], args=(cfg['sm_loops'], cfg['qcd4']),
                         dense=dense)
        tr.lam_match = lam0
        tr.sm, tr.y_end = sm, sm.y[:, -1]
        return tr
    tR, u, aU = x
    mR = math.exp(tR)
    tm = tR + math.log(cfg['match_c'])
    if t_end is None:
        t_end = math.log(cfg['Mt_in'])
    t0, y0, up = E.upper_start(x, n, cfg)
    tr = E.Trajectory()
    tr.x, tr.n, tr.mR, tr.tm, tr.up, tr.t_start, tr.tL = np.array(x), n, mR, tm, up, t0, tR + u
    tr.segments = []
    tr.v3 = None
    seg = E._ps_segment(y0, t0, tm, cfg, True, True, dense)
    tr.segments.append((seg, True, True))
    yps = list(seg.y[:, -1])
    tr.yps_m = yps
    g1, g2, g3 = E.match_ps_to_sm(yps, cfg['v7'], cfg['content'])
    lam0 = yps[6] - yps[7] ** 2 / (yps[8] - cT / 2.0) + dl
    tr.lam_match = lam0
    tr.lam_h_match, tr.has_s_match = yps[6], True
    sm = E.integrate(E.sm_rhs, tm, t_end, [g1, g2, g3, yps[3], lam0], args=(cfg['sm_loops'], cfg['qcd4']), dense=dense)
    tr.sm = sm
    tr.y_end = sm.y[:, -1]
    return tr


def install():
    E.down_run = down_run_t4


def uninstall():
    E.down_run = _ORIG_DOWN_RUN
