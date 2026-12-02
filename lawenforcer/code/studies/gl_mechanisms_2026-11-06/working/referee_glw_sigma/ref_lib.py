"""Referee library for Test GL-W (the window with Sigma).  Referee's own code.

What is reused (read-only, no bytecode written):
  - GL-S's model object gls_rg.GLS('sigma'): the 83 quartic invariants (W1's Basis: val, grad, hess), the fitted
    one-loop structure constants and GL-S's OWN beta function GLS.beta_c (not GL-W's FastBeta), run_up / run_down,
    the field content (generators t_A, vector mass matrix), the Yukawa structure matrices, and W1's FastVS evaluator
    (only as a fast V_4 evaluator inside the referee's own multistart).
What is the referee's own:
  - the fits (closed form re-derived), the GW point (crossing, A, B, v, M_WR from the vector spectrum),
  - the SM embedding (su(3) = stabiliser of n_D5 inside su(4); Y = the remaining stabiliser direction, normalised on Phi),
  - the classification of the Phi+Sigma block by joint eigenspaces of (C2(SU(3)), Y on complex coordinates),
  - the light doublet, its neutral direction (null space of Q = T3L + Y), K and Lam_h from direct V_4 evaluations,
  - the two-field global minimum (exact 1-D reduction), the full-field tree multistart (own starts, own optimiser),
  - the one-loop effective potential on the (D5, doublet) plane (all 248 scalars, 21 vectors, 48 Weyl fermions;
    MS-bar, Landau gauge) with the declared mass tuned at one loop,
  - the heavy spectrum, b vectors, Hall's matching and m_R(own)."""
import sys, math, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar

HERE = pathlib.Path(__file__).resolve().parent
GLMDIR = HERE.parents[1]                                   # N/gl_mechanisms_2026-11-06
for sub in ('gls', 'glc'):
    p = str(GLMDIR / sub)
    if p not in sys.path:
        sys.path.append(p)
import gls_rg as GR                                        # noqa: E402  (GL-S, read-only)

PI = math.pi; K16 = 16 * PI * PI; K64 = 64 * PI * PI
MR = 4.518000e13
G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}
V_EW = 174.104
YT, YB, YTAU = 0.458480, 1.099884 / V_EW, 1.700188 / V_EW
KQ, KL = 1 / math.sqrt(12.0), -3 / math.sqrt(12.0)
PATS = {'S': (0.0, 0.0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}


# ------------------------------------------------------------------------------------------------ fits (own algebra)
def fit(label, yt=YT, yb=YB, ytau=YTAU):
    """'F:x' (theta_u = theta_d, sin^2 = x) or "F':x" (theta_u = 0, sin^2 theta_d = x).
    h = cos(b) h_u + sin(b) h_d, h_u = cos(th_u) phi_u + sin(th_u) sigma_u (same for d);
    y_t = cb (y cu + kq s su), y_b = sb (y cd + kq s sd), y_tau = sb (y cd + kl s sd)."""
    fam, x = label.split(':'); x = float(x)
    th = math.asin(math.sqrt(x))
    X = (yb - ytau) / (KQ - KL)                      # s sin(th_d) sin(b)
    Yv = yb - KQ * X                                 # y cos(th_d) sin(b)
    if fam == 'F':
        tanb = yb / yt; thu = thd = th
    else:
        tanb = Yv / (yt * math.cos(th)); thu, thd = 0.0, th
    b = math.atan(tanb); sb, cb = math.sin(b), math.cos(b)
    y = Yv / (math.cos(thd) * sb); s = X / (math.sin(thd) * sb)
    res = (cb * (y * math.cos(thu) + KQ * s * math.sin(thu)) - yt,
           sb * (y * math.cos(thd) + KQ * s * math.sin(thd)) - yb,
           sb * (y * math.cos(thd) + KL * s * math.sin(thd)) - ytau)
    return dict(label=label, y=y, s=s, tanb=tanb, beta=b, th_u=thu, th_d=thd, res=max(abs(r) for r in res))


def fam_of(fm, pat, ft):
    return [{'f': fm * PATS[pat][i], 'y': ft['y'] if i == 2 else 0.0, 's': ft['s'] if i == 2 else 0.0} for i in range(3)]


# ------------------------------------------------------------------------------------------------ model
class Model:
    def __init__(self):
        self.S = GR.GLS('sigma'); S = self.S
        self.C = S.C; self.n = S.C.n; self.nD5 = S.nD5; self.H_D5 = S.H_D5; self.vD5 = S.vD5
        self.B = S.M.B
        self._embed()

    # ---- running (GL-S's own beta function)
    def up(self, fm, pat, ft, Ltop, g0=None, mR=MR):
        su = self.S.run_up(g0 or G0, fam_of(fm, pat, ft), Ltop, mR=mR)
        return su

    def down(self, su, lN, Lb, mend=MR, nsave=200):
        return self.S.run_down(su, lN * self.S.cN, Lb, mR=mend, nsave=nsave)

    def couplings(self, su, t):
        return self.S.unpack(su.sol(t))

    # ---- one-loop A, B along D5 (own implementation of the standard CW sums; per unit field)
    def spectra_unit(self, c, g, fam):
        Vpp = np.tensordot(c, self.H_D5, axes=1)
        ms = np.linalg.eigvalsh(0.5 * (Vpp + Vpp.T))
        MV = np.linalg.eigvalsh(self.C.mass2(self.nD5, {0: g['4'], 1: g['L'], 2: g['R']}))
        mf = []
        for cp in fam:
            MF = sum(cp[s] * self.S.M.ys[s](self.nD5) for s in self.S.names)
            mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)
        return ms, MV, np.array(mf)

    def AB(self, c, g, fam):
        ms, MV, mf = self.spectra_unit(c, g, fam)
        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-13 * max(1.0, np.abs(m2).max())]
            return mult * np.sum(m2 ** 2), mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
        bS, aS = part(ms, 1.5, 1); bV, aV = part(MV, 5 / 6, 3); bF, aF = part(mf, 1.5, -2)
        return (aS + aV + aF) / K64, (bS + bV + bF) / K64

    def mwr(self, v, g):
        """W_R mass: the vector eigenvalue whose eigenvector lies in the SU(2)_R charged directions (A = 18, 19)."""
        M2 = self.C.mass2(v * self.nD5, {0: g['4'], 1: g['L'], 2: g['R']})
        w, U = np.linalg.eigh(M2)
        wt = np.sum(U[[18, 19], :] ** 2, axis=0)
        k = int(np.argmax(wt))
        assert wt[k] > 0.99
        return math.sqrt(w[k])

    def gw(self, su, sd, mend=MR):
        """W1's convention: first zero of lambda_D5 going down from Lambda_b (above mend), v = mu* exp(-A/2B - 1/4).
        If there is none: the extended convention (one-loop potential at mu = mend with lambda_D5(mend) > 0)."""
        ts = sd.t; lam = sd.y.T @ self.vD5
        neg = np.where(lam <= 0)[0]
        if len(neg):
            k = neg[0]
            ts_ = ts[0] if k == 0 else brentq(lambda t: sd.sol(t) @ self.vD5, ts[k], ts[k - 1], xtol=1e-13)
            c = sd.sol(ts_); g, fam = self.couplings(su, ts_)
            A, B = self.AB(c, g, fam)
            v = math.exp(ts_ - A / (2 * B) - 0.25) if B > 0 else None
            return dict(crossing=True, mu=math.exp(ts_), t=ts_, c=c, g=g, fam=fam, A=A, B=B, lam=0.0, v=v,
                        MWR=self.mwr(v, g) if v else None)
        tm = math.log(mend)
        c = sd.sol(tm); g, fam = self.couplings(su, tm)
        A, B = self.AB(c, g, fam); lam = float(c @ self.vD5)
        v = math.exp(tm - (lam + A) / (2 * B) - 0.25) if B > 0 else None
        return dict(crossing=False, mu=mend, t=tm, c=c, g=g, fam=fam, A=A, B=B, lam=lam, v=v,
                    MWR=self.mwr(v, g) if v else None)

    # ---- own SM embedding
    def _embed(self):
        C = self.C; n = self.nD5; T = C.t
        U4 = np.array([T[A] @ n for A in range(15)]).T                     # n x 15
        _, s, Vt = np.linalg.svd(U4)
        null4 = Vt[np.sum(s > 1e-10 * s.max()):]                            # rows: su(4) stabiliser (should be 8)
        self.su3_coef = null4
        self.t3 = np.einsum('aA,Aij->aij', null4, T[:15])
        Uall = np.array([T[A] @ n for A in range(21)]).T
        _, s2, Vt2 = np.linalg.svd(Uall)
        stab = Vt2[np.sum(s2 > 1e-10 * s2.max()):]                          # 12 x 21
        # remove su(3) (embedded in 21) and su(2)_L (A = 15, 16, 17)
        Rm = np.zeros((11, 21)); Rm[:8, :15] = null4; Rm[8, 15] = Rm[9, 16] = Rm[10, 17] = 1.0
        Q, _ = np.linalg.qr(Rm.T)
        rest = stab.T - Q @ (Q.T @ stab.T)
        uu, ss, _ = np.linalg.svd(rest)
        y = uu[:, 0]
        y = y / y[20]                                                        # normalise: T3R coefficient = 1
        self.y_coef = y
        self.tY = np.einsum('A,Aij->ij', y, T)
        self.tL = T[15:18]
        self.C3 = -np.einsum('aij,ajk->ik', self.t3, self.t3)
        self.CL = -np.einsum('aij,ajk->ik', self.tL, self.tL)
        self.CY = -self.tY @ self.tY
        # complex structure J on every complex field: (x, y) -> (-y, x)
        J = np.zeros((self.n, self.n))
        for name, nc in C.fields:
            o = C.off[name]
            for k in range(nc):
                J[o + k, o + nc + k] = -1.0; J[o + nc + k, o + k] = 1.0
        self.J = J
        self.QY = -J @ self.tY                                                # Y on complex coordinates
        self.QY = 0.5 * (self.QY + self.QY.T)
        self.tQ = T[17] + self.tY                                              # electric charge generator (real)
        oP, oS = C.off['P'], C.off['S']
        self.PS = list(range(oP, oP + 8)) + list(range(oS, oS + 120))
        self.checks = dict(su3_dim=int(null4.shape[0]), stab_dim=int(stab.shape[0]),
                           su3_kills_n=float(np.abs(self.t3 @ n).max()), Y_kills_n=float(np.abs(self.tY @ n).max()),
                           y_T15_coef=float(y[14]), y_T15_expected=math.sqrt(2 / 3),
                           y_other=float(np.abs(np.delete(y, [14, 20])).max()))

    def b_of(self, V):
        """(b1 GUT-normalised, b2, b3) of the real subspace spanned by orthonormal columns V: b = (1/6) tr C2 / dim G
        for real scalars (U(1): (3/5)(1/6) tr Y^2)."""
        S3 = np.trace(V.T @ self.C3 @ V) / 8; S2 = np.trace(V.T @ self.CL @ V) / 3; SY = np.trace(V.T @ self.CY @ V)
        return np.array([3 / 5 * SY, S2, S3]) / 6.0

    # ---- classification of the Phi + Sigma block at D5
    def classify_PS(self, c):
        """joint eigenspaces of (C3, QY) on the Phi+Sigma block, then the Hessian in each. Returns per class
        (casimir, Y) the sorted eigenvalues and eigenvectors (in full coordinates)."""
        Vpp = np.tensordot(c, self.H_D5, axes=1); Vpp = 0.5 * (Vpp + Vpp.T)
        PS = self.PS
        rest = [i for i in range(self.n) if i not in set(PS)]
        coupling = float(np.abs(Vpp[np.ix_(PS, rest)]).max())
        E = np.eye(self.n)[:, PS]
        # joint eigenspaces: diagonalise C3 + 0.0137 QY + 0.0071 C_L (generic combination, all commute)
        Mj = E.T @ (self.C3 + 0.0137 * self.QY + 0.0071 * self.CL) @ E
        w, U = np.linalg.eigh(0.5 * (Mj + Mj.T))
        out = {}; i = 0
        while i < len(w):
            j = i + 1
            while j < len(w) and abs(w[j] - w[i]) < 1e-9:
                j += 1
            Vsub = E @ U[:, i:j]
            cas = float(np.trace(Vsub.T @ self.C3 @ Vsub) / (j - i))
            yv = float(np.trace(Vsub.T @ self.QY @ Vsub) / (j - i))
            cl = float(np.trace(Vsub.T @ self.CL @ Vsub) / (j - i))
            H = Vsub.T @ Vpp @ Vsub
            ev, evec = np.linalg.eigh(0.5 * (H + H.T))
            key = (round(cas, 6), round(yv, 6), round(cl, 6))
            out[key] = dict(dim=j - i, ev=ev, vec=Vsub @ evec)
            i = j
        return out, coupling, Vpp

    def sectors(self, c):
        """lam_up, lam_dn (lowest colour-singlet doublet, Y = -1/2 / +1/2 on complex coordinates; GL-S's up column is
        Y = -1/2 in this sign convention), lam_col (lowest coloured state), the light doublet's real eigenspace and
        its neutral direction."""
        cls, coupling, Vpp = self.classify_PS(c)
        sing = {k: v for k, v in cls.items() if abs(k[0]) < 1e-6}
        col = {k: v for k, v in cls.items() if abs(k[0]) > 1e-6}
        up = [v for k, v in sing.items() if abs(k[1] + 0.5) < 1e-6]
        dn = [v for k, v in sing.items() if abs(k[1] - 0.5) < 1e-6]
        assert len(up) == 1 and len(dn) == 1, (list(sing.keys()))
        up, dn = up[0], dn[0]
        lam_up, lam_dn = float(up['ev'][0]), float(dn['ev'][0])
        lam_col = min(float(v['ev'][0]) for v in col.values())
        kcol = min(col, key=lambda k: col[k]['ev'][0])
        which = 'up' if lam_up <= lam_dn else 'dn'
        sec = up if which == 'up' else dn
        lam_l = min(lam_up, lam_dn)
        # the light doublet's real eigenspace: eigenvalues within 1e-9 relative of the lowest
        sel = np.abs(sec['ev'] - lam_l) <= 1e-9 * max(abs(lam_l), 1e-12)
        E = sec['vec'][:, sel]
        # neutral direction: null space of the charge generator inside E
        Qm = E.T @ (self.tQ.T @ self.tQ) @ E
        wq, uq = np.linalg.eigh(0.5 * (Qm + Qm.T))
        nh = E @ uq[:, 0]; nh /= np.linalg.norm(nh)
        oP, oS = self.C.off['P'], self.C.off['S']
        frac_phi = float(np.sum(nh[oP:oP + 8] ** 2)); frac_sig = float(np.sum(nh[oS:oS + 120] ** 2))
        return dict(lam_up=lam_up, lam_dn=lam_dn, Delta_ii=lam_up - lam_dn, lam_col=lam_col, col_class=kcol,
                    Delta_iv=lam_col - lam_l, which=which, lam_light=lam_l, E=E, dimE=int(E.shape[1]), nh=nh,
                    q_null=float(wq[0]), q_next=float(wq[1]) if len(wq) > 1 else None, frac_phi=frac_phi,
                    frac_sig=frac_sig, PS_rest_coupling=coupling,
                    classes={str(k): dict(dim=v['dim'], low=float(v['ev'][0])) for k, v in cls.items()})

    # ---- V_4 on the (n_D5, n_h) plane by direct evaluation of the 83 invariants
    def V4(self, c, phi):
        return float(c @ self.B.val(phi))

    def plane_poly(self, c, nh):
        """coefficients of V_4(a n + b h) = sum_k p_k a^(4-k) b^k from exact evaluations (quartic polynomial)."""
        n = self.nD5
        pts = [(1.0, 0.0), (0.0, 1.0), (1.0, 1.0), (1.0, -1.0), (1.0, 0.5), (1.0, -0.5), (0.5, 1.0), (1.0, 2.0)]
        Am = np.array([[a ** (4 - k) * b ** k for k in range(5)] for a, b in pts])
        rhs = np.array([self.V4(c, a * n + b * nh) for a, b in pts])
        p, res, *_ = np.linalg.lstsq(Am, rhs, rcond=None)
        resid = float(np.abs(Am @ p - rhs).max())
        return p, resid


# ------------------------------------------------------------------------------------------------ two-field (exact)
def two_field_min(B, K, L, Kd=None):
    """V(a,b) = B a^4 (ln a^2 - 1/2) + K a^2 b^2 + L b^4 - Kd b^2 (v = 1; Kd = K tunes b massless at a = 1).
    Exact reduction: for fixed a, b^2 = max(0, (Kd - K a^2)/(2L)). Returns the global minimum over a in [0, 2]."""
    Kd = K if Kd is None else Kd
    def g(a):
        base = B * (a ** 4 * math.log(a * a) - 0.5 * a ** 4) if a > 0 else 0.0
        x = Kd - K * a * a
        return base - (x * x / (4 * L) if (x > 0 and L > 0) else 0.0)
    aa = np.linspace(0.0, 2.0, 40001)
    gv = np.array([g(a) for a in aa])
    i = int(np.argmin(gv))
    lo, hi = aa[max(i - 1, 0)], aa[min(i + 1, len(aa) - 1)]
    r = minimize_scalar(g, bounds=(lo, hi), method='bounded', options=dict(xatol=1e-12))
    a_m = float(r.x); V_m = float(r.fun)
    x = Kd - K * a_m * a_m
    b_m = math.sqrt(x / (2 * L)) if (x > 0 and L > 0) else 0.0
    # D5 point: minimum of g near a = 1 with b = 0 (exists if Kd <= K a^2 there)
    rD = minimize_scalar(lambda a: B * (a ** 4 * math.log(a * a) - 0.5 * a ** 4), bounds=(0.5, 1.5), method='bounded',
                         options=dict(xatol=1e-12))
    return dict(a_min=a_m, b_min=b_m, V_min=V_m, V_D5=-B / 2, a_D5=float(rD.x),
                D5_global=bool(V_m >= -B / 2 - 1e-12 * B and abs(a_m - 1) < 1e-3 and b_m < 1e-3),
                V_axis=-(Kd * Kd) / (4 * L) if L > 0 else -np.inf, local=L - K * K / (4 * B))


# ------------------------------------------------------------------------------------------------ full-field tree check
def tree_check(M, c, E, Kd, nrand=24, seed=20261106, nmix=24):
    """min over all real fields of F = V_4(phi) - Kd |P phi|^2 (v = 1), own starts and own L-BFGS. FastVS is used only
    as the V_4 evaluator; the final minimum is re-evaluated with W1's Basis.val."""
    S = M.S; C = M.C
    fv = GR.FastVS(S, c)
    P = E @ E.T
    rng = np.random.default_rng(seed)
    starts = []
    for k in range(E.shape[1]):
        starts.append(E[:, k])
    for _ in range(nrand):
        starts.append(rng.normal(size=C.n))
    for _ in range(nmix):                                  # doublet + random admixture of everything else
        d = E @ rng.normal(size=E.shape[1]); d /= np.linalg.norm(d)
        w = rng.normal(size=C.n); w -= P @ w; w /= np.linalg.norm(w)
        th = rng.uniform(0.05, 1.2)
        starts.append(math.cos(th) * d + math.sin(th) * w)
    for nm, v in S.sp.items():                             # W1's special directions mixed with the doublet
        d = E[:, 0]
        starts.append(d + 0.5 * v)
    def obj(x):
        val, gr = fv.val_grad(x[None, :])
        Px = P @ x
        return float(val[0] - Kd * (x @ Px)), gr[0] - 2 * Kd * Px
    best = None; allv = []
    for s0 in starts:
        x0 = s0 / np.linalg.norm(s0)
        v4 = float(fv.val_grad(x0[None, :])[0][0]); q = float(x0 @ P @ x0)
        r0 = math.sqrt(Kd * q / (2 * v4)) if (q > 1e-8 and v4 > 1e-12) else 0.5
        res = minimize(obj, r0 * x0, jac=True, method='L-BFGS-B', options=dict(maxiter=30000, gtol=1e-12, ftol=1e-16))
        allv.append(float(res.fun))
        if best is None or res.fun < best[0]:
            best = (float(res.fun), res.x.copy())
    x = best[1]; r = float(np.linalg.norm(x))
    Fchk = M.V4(c, x) - Kd * float(x @ P @ x)
    del fv
    return dict(F_min=best[0], F_min_Basis=Fchk, r=r, doublet_fraction=float(x @ P @ x) / max(r * r, 1e-300),
                nD5_overlap=float(abs(x @ M.nD5)) / max(r, 1e-300), nstarts=len(starts), F_sorted=sorted(allv)[:6])


# ------------------------------------------------------------------------------------------------ one loop on the plane
class Plane1L:
    """V_eff(a, b)/v^4 = V_4(a n + b h) - Kd b'^2 + V_CW, with b' the light doublet's 4 real directions (P);
    V_CW = (1/64 pi^2) [sum_S m^4 (ln m^2 - 3/2) + 3 sum_V M^4 (ln M^2 - 5/6) - 2 sum_Weyl m^4 (ln m^2 - 3/2)],
    masses in units of v, logs ln(m^2 v^2 / mu^2) at the scale mu where c, g, fam are taken (MS-bar, Landau gauge;
    for m^2 < 0 the real part, |m^2| in the log)."""

    def __init__(self, M, c, g, fam, nh, E, v, mu):
        self.M = M; self.c = c; self.g = g; self.fam = fam; self.nh = nh; self.E = E
        self.P = E @ E.T
        self.L2 = 2 * math.log(v / mu)
        n = M.nD5; B = M.B
        Hn = np.tensordot(c, M.H_D5, axes=1)
        Hh = np.tensordot(c, np.array(B.hess(nh)), axes=1)
        Hp = np.tensordot(c, np.array(B.hess(n + nh)), axes=1)
        Hm = np.tensordot(c, np.array(B.hess(n - nh)), axes=1)
        self.Hn = 0.5 * (Hn + Hn.T); self.Hh = 0.5 * (Hh + Hh.T); self.Hx = 0.5 * (Hp - Hm); self.Hx = 0.5 * (self.Hx + self.Hx.T)
        # check: Hessian at a test point
        a_, b_ = 0.7, 0.4
        Ht = np.tensordot(c, np.array(B.hess(a_ * n + b_ * nh)), axes=1)
        self.hess_check = float(np.abs(Ht - self.hess(a_, b_)).max() / np.abs(Ht).max())
        self.poly, self.poly_res = M.plane_poly(c, nh)
        self.gv = {0: g['4'], 1: g['L'], 2: g['R']}
        self.ys = [(cp, M.S.names) for cp in fam]

    def hess(self, a, b):
        return a * a * self.Hn + b * b * self.Hh + a * b * self.Hx

    def tree(self, a, b, Kd):
        p = self.poly
        return sum(p[k] * a ** (4 - k) * b ** k for k in range(5)) - Kd * b * b

    def cw(self, a, b, Kd, parts=False):
        M = self.M
        phi = a * M.nD5 + b * self.nh
        ms = np.linalg.eigvalsh(self.hess(a, b) - 2 * Kd * self.P)
        MV = np.linalg.eigvalsh(M.C.mass2(phi, self.gv))
        mf = []
        for cp in self.fam:
            MF = sum(cp[s] * M.S.M.ys[s](phi) for s in M.S.names)
            mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)
        mf = np.array(mf)
        def f(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-15]
            return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) + self.L2 - cst))
        s_, v_, f_ = f(ms, 1.5, 1), f(MV, 5 / 6, 3), f(mf, 1.5, -2)
        if parts:
            return dict(S=s_ / K64, V=v_ / K64, F=f_ / K64, min_m2=float(ms.min()))
        return (s_ + v_ + f_) / K64

    def V(self, a, b, Kd):
        return self.tree(a, b, Kd) + self.cw(a, b, Kd)

    def d5_min(self, Kd):
        r = minimize_scalar(lambda a: self.V(a, 0.0, Kd), bounds=(0.6, 1.4), method='bounded', options=dict(xatol=1e-10))
        return float(r.x), float(r.fun)

    def curv_b(self, a, Kd, h=2e-3):
        V0 = self.V(a, 0.0, Kd)
        V1 = self.V(a, h, Kd); V2 = self.V(a, 2 * h, Kd)
        d1 = 2 * (V1 - V0) / h ** 2; d2 = 2 * (V2 - V0) / (2 * h) ** 2
        return (4 * d1 - d2) / 3                           # Richardson (V even in b)

    def tune(self, K, iters=6):
        Kd = K
        hist = []
        for _ in range(iters):
            a0, _ = self.d5_min(Kd)
            cb = self.curv_b(a0, Kd)
            hist.append((Kd, a0, cb))
            Kd = Kd + cb / 2
            if abs(cb) < 1e-9:
                break
        a0, V0 = self.d5_min(Kd)
        return Kd, a0, V0, hist

    def global_scan(self, Kd, amax=1.4, bmax=1.2, na=36, nb=31):
        A = np.linspace(0.0, amax, na); Bb = np.linspace(0.0, bmax, nb)
        G = np.array([[self.V(a, b, Kd) for b in Bb] for a in A])
        i, j = np.unravel_index(np.argmin(G), G.shape)
        x0 = np.array([A[i], Bb[j]])
        r = minimize(lambda x: self.V(abs(x[0]), abs(x[1]), Kd), x0, method='Nelder-Mead',
                     options=dict(xatol=1e-7, fatol=1e-12, maxiter=4000))
        # the best point on the b axis and near the D5 axis separately
        rb = minimize_scalar(lambda b: self.V(0.0, b, Kd), bounds=(0.01, bmax), method='bounded', options=dict(xatol=1e-9))
        return dict(a=float(abs(r.x[0])), b=float(abs(r.x[1])), V=float(r.fun), grid_min=float(G[i, j]),
                    grid_at=(float(A[i]), float(Bb[j])), b_axis_b=float(rb.x), b_axis_V=float(rb.fun))
