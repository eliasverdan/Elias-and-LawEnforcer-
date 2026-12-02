"""GL-M machinery (library; no decisive output of its own).

Built on GL-S's engine (gls/gls_rg.py, imported read-only; it imports W1's betacore/fastv2/w1_rg read-only):
  - one-loop gauge + Yukawa running up from m_R, with a one-loop boost threshold: a step Delta b = c T, T = (4, 6, 6)
    (T_real of the (6,2,2) per factor), in W1's convention 16 pi^2 dg/dt = -b g^3, switched on at M_b
    (class N: c = -5/2, Delta b = (-10, -15, -15), W5C; compact parent c = +7/2, (14, 21, 21); none: c = 0);
  - V-2L: two-loop PS gauge terms of the content (with Sigma) at all scales, from W3's Fraction formula, plus the
    two-loop Yukawa term Y4_a = (1/d(G_a)) tr[C2_a(F) Y^b Y^b+] per structure (computed here from the model's own
    Yukawa matrices; the step stays one loop);
  - one-loop quartic running down from Lambda_b with Sigma inside the norm (GL-S's 83-element basis, c0 = lambda_N c_N);
  - the GW scale by W1's method 1 (mu*) and method 2 (mu = k mu*), M_WR from the vector mass matrix;
  - the window: the Lambda_b interval with M_WR in [0.6, 1.7] m_R under W1's convention (a D5 crossing above m_R).
Also the two-loop PS running of W3/W4 for scenario A's scales, with Sigma in the content (scales_* functions)."""
import sys, math, pathlib
sys.dont_write_bytecode = True
import numpy as np
from fractions import Fraction as Fr
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
GLS_DIR = HERE.parent / 'gls'
if str(GLS_DIR) not in sys.path:
    sys.path.insert(0, str(GLS_DIR))
import gls_rg as gr                                   # noqa: E402  (GL-S, read-only)
import gls_model as gm                                # noqa: E402
from betacore import yukawa_beta_matrices             # noqa: E402  (W1, read-only)

PI = math.pi; K16 = 16 * PI * PI
MR = gr.MR; G0 = gr.G0; BAND = gr.BAND; YT = gr.YT
T_IDX = np.array([4.0, 6.0, 6.0])                     # T_real(6,2,2) for (SU(4), SU(2)_L, SU(2)_R)
C_CLASSN = -2.5; C_COMPACT = 3.5; C_RANGE = (-3.1, -1.9)
W6F = dict(full=1.357, gold=2.507, full_soft=1.919, gold_soft=3.545)   # W6 (corrected): strong scales in units of f
PATS = gr.PATS
FMAX = [1e-5, 1e-3, 0.03, 0.1, 0.2, 0.3, 0.4, 0.5, 0.5681]
CASES27 = [(fm, p) for fm in FMAX for p in ('S', 'H', 'D')]
REP5 = [(1e-5, 'H'), (0.3, 'H'), (0.5681, 'S'), (0.5681, 'H'), (0.5681, 'D')]


def fam_for(fm, pat, fit, names):
    out = []
    for i in range(3):
        d = {'f': fm * PATS[pat][i]}
        if 'y' in names:
            d['y'] = fit['y'] if i == 2 else 0.0
        if 's' in names:
            d['s'] = fit['s'] if i == 2 else 0.0
        out.append(d)
    return out


# ------------------------------------------------------------------ two-loop gauge coefficients (W3's formula)
def _rep4(r): return {'1': (1, Fr(0), Fr(0)), '4': (4, Fr(1, 2), Fr(15, 8)), '10': (10, Fr(3), Fr(9, 2)),
                      '15': (15, Fr(4), Fr(4))}[r]
def _rep2(r): return {'1': (1, Fr(0), Fr(0)), '2': (2, Fr(1, 2), Fr(3, 4)), '3': (3, Fr(2), Fr(2))}[r]
PSG = [('4', Fr(4), 15), ('L', Fr(2), 3), ('R', Fr(2), 3)]
PSWEYL = [([_rep4('4'), _rep2('2'), _rep2('1')], 3), ([_rep4('4'), _rep2('1'), _rep2('2')], 3)]
SC_W1 = [([_rep4('10'), _rep2('1'), _rep2('3')], 1), ([_rep4('10'), _rep2('3'), _rep2('1')], 1),
         ([_rep4('1'), _rep2('2'), _rep2('2')], 1)]
SC_SIG = SC_W1 + [([_rep4('15'), _rep2('2'), _rep2('2')], 1)]


def coefficients(groups, weyl, cscal):
    """W3/W4's product-group one- and two-loop gauge coefficients (copied from w3/w3_scales.py), with complex scalars."""
    def S2(rep, a):
        prod = Fr(1)
        for bb, (d, T, Cc) in enumerate(rep):
            if bb != a:
                prod *= d
        return rep[a][1] * prod
    b = {}; B = {}
    for a, (na, CG, dG) in enumerate(groups):
        b[na] = Fr(11, 3) * CG - Fr(2, 3) * sum(m * S2(r, a) for r, m in weyl) - Fr(1, 3) * sum(m * S2(r, a) for r, m in cscal)
        B[na] = {}
        for c, (nc, CGc, dGc) in enumerate(groups):
            if c == a:
                val = -Fr(34, 3) * CG * CG + sum(m * S2(r, a) * (Fr(10, 3) * CG + 2 * r[a][2]) for r, m in weyl) \
                    + sum(m * S2(r, a) * (Fr(2, 3) * CG + 4 * r[a][2]) for r, m in cscal)
            else:
                val = sum(m * S2(r, a) * 2 * r[c][2] for r, m in weyl) + sum(m * S2(r, a) * 4 * r[c][2] for r, m in cscal)
            B[na][nc] = val
    return b, B


def coeff_arrays(with_sigma):
    b, B = coefficients(PSG, PSWEYL, SC_SIG if with_sigma else SC_W1)
    bv = np.array([float(b[x]) for x in '4LR']); Bm = np.array([[float(B[x][y]) for y in '4LR'] for x in '4LR'])
    return bv, Bm, b, B


def y4_per_structure(model, names):
    """Y4_a per unit coupling^2 of each Yukawa structure, one family: (1/d(G_a)) sum_b tr[C2_a(F) Y^b Y^b+], with
    Y^b = M(e_b) in the convention L = -1/2 psi^T M(phi) psi + h.c. (2 kappa = 1 for Weyl fermions)."""
    n = model.C.n
    out = {}
    Cf = {}
    for fac in ('4', 'L', 'R'):
        Cf[fac] = sum(G @ G for f, G in model.fg if f == fac)
    dG = {'4': 15, 'L': 3, 'R': 3}
    for s in names:
        acc = np.zeros((16, 16), complex)
        for bidx in range(n):
            e = np.zeros(n); e[bidx] = 1.0
            Y = model.ys[s](e)
            acc += Y @ Y.conj().T
        out[s] = np.array([float(np.real(np.trace(Cf[fac] @ acc))) / dG[fac] for fac in ('4', 'L', 'R')])
    return out


class Piecewise:
    """dense up-run split at the threshold (the step in b is integrated exactly)"""
    def __init__(self, segs):
        self.segs = segs
        self.t = np.concatenate([s.t for s in segs]); self.y = np.concatenate([s.y for s in segs], axis=1)

    def sol(self, t):
        for s in self.segs:
            if s.t[0] - 1e-12 <= t <= s.t[-1] + 1e-12:
                return s.sol(t)
        raise ValueError(f't = {t} outside the up-run [{self.segs[0].t[0]}, {self.segs[-1].t[-1]}]')


class GLM(gr.GLS):
    def __init__(self, tag='sigma'):
        super().__init__(tag)
        self.bv = np.array([self.b['4'], self.b['L'], self.b['R']], float)
        bv2, self.B2, _, _ = coeff_arrays(self.with_sigma)
        assert np.allclose(bv2, self.bv, atol=1e-12), (bv2, self.bv)
        self.Y4u = y4_per_structure(self.M, self.names)
        # vectorised copies of GL-S's beta_c ingredients (same numbers; equality checked in glm_controls K6)
        self.Gm2 = self.Gm.reshape(self.K, -1)
        self.Tkeys = list(self.Tm.keys()); self.Tmat = np.array([self.Tm[k] for k in self.Tkeys])
        self.Fkeys = list(self.Fm.keys()); self.Fmat = np.array([self.Fm[k] for k in self.Fkeys])
        self.Y2mat = np.array([[self.Y2[(gn, s)] for s in self.names] for gn in self.groups])
        self.C2mat = np.array([[self.C2[(gn, f)] for f in ('4', 'L', 'R')] for gn in self.groups])

    def beta_c_gls(self, c, g, fam):
        """GL-S's own beta_c, unchanged (reference for K6)"""
        return gr.GLS.beta_c(self, c, g, fam)

    def beta_c(self, c, g, fam):
        """GL-S's one-loop quartic beta function, vectorised (identical terms):
        16pi^2 dc/dt = 1/2 Gm(c,c) + 3/2 sum g^2 g^2 T - sum_keys (sum_fam prod couplings) F + (deg . gamma) c."""
        bt = 0.5 * (self.Gm2 @ np.outer(c, c).ravel())
        gg = {f: float(g[f]) ** 2 for f in ('4', 'L', 'R')}
        bt += np.array([1.5 * gg[f1] * gg[f2] for (f1, f2) in self.Tkeys]) @ self.Tmat
        famf = [{s: float(cp[s]) for s in self.names} for cp in fam]
        bt -= np.array([sum(math.prod(cp[s] for s in key) for cp in famf) for key in self.Fkeys]) @ self.Fmat
        ysq = np.array([sum(cp[s] ** 2 for cp in famf) for s in self.names])
        gam = self.Y2mat @ ysq - 3.0 * (self.C2mat @ np.array([gg['4'], gg['L'], gg['R']]))
        bt += (self.deg @ gam) * c
        return bt / K16

    # ---------------- up-run with the boost step ----------------
    def run_up_thr(self, fam0, Ltop, Mb=None, db=None, loops=1, g0=None, mR=MR):
        g0 = g0 or G0
        names = self.names; nf = len(fam0)
        dbv = np.zeros(3) if db is None else np.asarray(db, float)

        def pack(g, fam):
            return np.array([g['4'], g['L'], g['R']] + [fam[i][s] for i in range(nf) for s in names])

        def unpack(v):
            g = {'4': v[0], 'L': v[1], 'R': v[2]}
            fam = [{s: v[3 + len(names) * i + j] for j, s in enumerate(names)} for i in range(nf)]
            return g, fam
        self.unpack = unpack
        self.maxres = 0.0

        def rhs(t, v, above):
            g, fam = unpack(v)
            gv = v[:3]
            dg = -(self.bv + (dbv if above else 0.0)) * gv ** 3 / K16
            if loops == 2:
                y4 = sum(self.Y4u[s] * sum(cp[s] ** 2 for cp in fam) for s in names)
                dg = dg + gv ** 3 * (self.B2 @ (gv * gv) - y4) / K16 ** 2
            by, res = yukawa_beta_matrices(self.M.Ya, fam, gm.fermion_C2(self.M, g))
            self.maxres = max(self.maxres, res)
            return pack({'4': dg[0], 'L': dg[1], 'R': dg[2]}, [{s: x / K16 for s, x in d.items()} for d in by])

        def blow(t, v, above):
            return math.sqrt(4 * PI) - np.abs(v).max()
        blow.terminal = True
        t0, t1 = math.log(mR), math.log(Ltop)
        y = pack(g0, fam0)
        segs = []
        ok = True
        if Mb is None or math.log(Mb) >= t1:
            s = solve_ivp(rhs, (t0, t1), y, args=(False,), method='RK45', rtol=1e-9, atol=1e-12, dense_output=True,
                          events=blow)
            segs.append(s); ok = s.status == 0 and len(s.t_events[0]) == 0
        else:
            tb = math.log(Mb)
            if tb > t0:
                s1 = solve_ivp(rhs, (t0, tb), y, args=(False,), method='RK45', rtol=1e-9, atol=1e-12,
                               dense_output=True, events=blow)
                segs.append(s1); ok = s1.status == 0 and len(s1.t_events[0]) == 0
                y = s1.y[:, -1]
                t0 = tb
            if ok:
                s2 = solve_ivp(rhs, (t0, t1), y, args=(True,), method='RK45', rtol=1e-9, atol=1e-12,
                               dense_output=True, events=blow)
                segs.append(s2); ok = s2.status == 0 and len(s2.t_events[0]) == 0
        su = Piecewise(segs)
        su.admissible = bool(ok and self.maxres < 1e-8)
        su.maxcoupling = float(np.abs(su.y).max())
        su.t_top = su.segs[-1].t[-1]
        return su

    def couplings(self, su, mu):
        g, fam = self.unpack(su.sol(math.log(mu)))
        return g, fam

    # ---------------- GW, methods 1 and 2 ----------------
    def MWR_at(self, phi, g):
        M2 = self.C.mass2(phi * self.nD5, {0: g['4'], 1: g['L'], 2: g['R']})
        return math.sqrt(M2[18, 18])

    def point(self, su, Lb, lN=1e4, mufacs=(1.0, 2.0), want_cs=False):
        """one run down from lambda_N c_N at Lambda_b; W1's convention: GW only if D5 crosses zero above m_R."""
        if math.log(Lb) > su.t_top + 1e-9:
            raise ValueError('Lambda_b above the up-run')
        sd = self.run_down(su, lN * self.cN, Lb)
        vals = sd.y.T @ self.vD5
        out = dict(Lb=Lb, lN=lN, lam_min=float(vals.min()), lam_mR=float(vals[-1]),
                   monotone=bool(np.all(np.diff(vals) <= 1e-12 * max(1.0, abs(vals).max()))))
        neg = np.where(vals <= 0)[0]
        if not len(neg):
            out['cross'] = False
            return out
        k = neg[0]; ts = sd.t
        tstar = ts[0] if k == 0 else brentq(lambda t: sd.sol(t) @ self.vD5, ts[k], ts[k - 1], xtol=1e-12)
        cs = sd.sol(tstar); g, fam = self.unpack(su.sol(tstar))
        A, B, _ = self.cw_AB(cs, g, fam)
        out.update(cross=True, mustar=math.exp(tstar), A=A, B=B)
        if want_cs:
            out['cs'] = cs
        if B <= 0:
            out['MWR'] = None
            return out
        M = {}
        for fac in mufacs:
            if fac == 1.0:
                v = math.exp(tstar - A / (2 * B) - 0.25); M[1.0] = self.MWR_at(v, g)
            else:
                tmu = min(max(tstar + math.log(fac), math.log(MR)), math.log(Lb))
                c = sd.sol(tmu); g2, fam2 = self.unpack(su.sol(tmu)); lam = c @ self.vD5
                A2, B2, _ = self.cw_AB(c, g2, fam2)
                phi = math.exp(tmu - (lam + A2) / (2 * B2) - 0.25); M[fac] = self.MWR_at(phi, g2)
        out['MWR'] = M
        return out

    # ---------------- the window ----------------
    def window(self, su, lN=1e4, lo=1.0e14, hi=3.0e16, ngrid=13, mufacs=(1.0, 2.0), xtol=1e-4, cache=None):
        """Lambda_b window(s) with M_WR in BAND, for each mu factor. Lower edge: the larger of the crossing edge
        (lowest Lambda_b with a D5 zero above m_R) and the 0.6 m_R edge; upper edge: M_WR = 1.7 m_R.
        Returns dict with the coarse grid, L_cross, and per mu factor L_lo, L_hi (None if absent)."""
        cache = {} if cache is None else cache
        hi = min(hi, math.exp(su.t_top))

        def P(lnL):
            key = round(lnL, 12)
            if key not in cache:
                cache[key] = self.point(su, math.exp(lnL), lN, mufacs)
            return cache[key]

        def chi(lnL):
            return P(lnL)['lam_min']

        def lnM(lnL, fac):
            r = P(lnL)
            if not r['cross'] or r['MWR'] is None:
                return None
            return math.log(r['MWR'][fac])
        xs = list(np.linspace(math.log(lo), math.log(hi), ngrid))
        recs = [P(x) for x in xs]
        step = xs[1] - xs[0]
        # extension downwards while the lowest grid point already crosses (floor 1.5 m_R)
        floor = math.log(1.5 * MR)
        while recs[0]['cross'] and xs[0] > floor + 1e-12:
            x = max(xs[0] - step, floor); xs.insert(0, x); recs.insert(0, P(x))
        # extension upwards while nothing crosses or the top point's M_WR (every mu factor) is below 1.7 m_R
        def top_needs():
            if not any(r['cross'] for r in recs):
                return True
            r = recs[-1]
            return (not r['cross']) or r['MWR'] is None or min(r['MWR'].values()) < BAND[1]
        while top_needs() and xs[-1] + step <= su.t_top - 1e-9:
            x = xs[-1] + step; xs.append(x); recs.append(P(x))
        out = dict(grid=[(math.exp(x), r['cross'], (r['MWR'][1.0] if r.get('MWR') else None)) for x, r in zip(xs, recs)],
                   lN=lN, grid_lo=math.exp(xs[0]), grid_hi=math.exp(xs[-1]))
        crossing = [r['cross'] for r in recs]
        # crossing edge
        L_cross = None
        if crossing[0]:
            L_cross = 'below_grid'
        elif any(crossing):
            i = crossing.index(True)
            if not all(crossing[i:]):
                out['crossing_not_monotone_in_Lb'] = True
            L_cross = math.exp(brentq(chi, xs[i - 1], xs[i], xtol=xtol))
        out['L_cross'] = L_cross
        out['nonmonotone_points'] = int(sum(1 for r in recs if not r['monotone']))
        out['B_min'] = min((r['B'] for r in recs if r['cross']), default=None)
        out['per_mu'] = {}
        if not isinstance(L_cross, float):
            for fac in mufacs:
                out['per_mu'][fac] = dict(L_lo=None, L_hi=None, note='no crossing edge on the grid'
                                          if L_cross is None else 'crossing below the grid')
            return out
        # a point just above the crossing edge, on the crossing side
        xc = math.log(L_cross) + 2 * xtol
        while not P(xc)['cross']:
            xc += 2 * xtol
        out['x_edge_offset'] = xc - math.log(L_cross)
        for fac in mufacs:
            res = dict()
            m_edge = lnM(xc, fac)
            res['MWR_at_cross_edge'] = math.exp(m_edge) if m_edge is not None else None
            # upper edge: first grid point above L_cross with M_WR >= 1.7 m_R
            pts = [(x, lnM(x, fac)) for x in xs if x > xc]
            pts = [(xc, m_edge)] + [(x, m) for x, m in pts if m is not None]
            L_hi = None
            lt = math.log(BAND[1])
            if m_edge is not None and m_edge >= lt:
                L_hi = 'edge_above_band'
            else:
                for (x0, m0), (x1, m1) in zip(pts, pts[1:]):
                    if m0 is not None and m1 is not None and m0 < lt <= m1:
                        L_hi = math.exp(brentq(lambda x: lnM(x, fac) - lt, x0, x1, xtol=xtol))
                        break
                if L_hi is None:
                    L_hi = 'above_grid'
            # lower edge
            l06 = math.log(BAND[0])
            if m_edge is not None and m_edge < l06:
                L06 = None
                for (x0, m0), (x1, m1) in zip(pts, pts[1:]):
                    if m0 is not None and m1 is not None and m0 < l06 <= m1:
                        L06 = math.exp(brentq(lambda x: lnM(x, fac) - l06, x0, x1, xtol=xtol))
                        break
                L_lo = L06
            else:
                L_lo = L_cross if not (isinstance(L_hi, str) and L_hi == 'edge_above_band') else None
            res.update(L_lo=L_lo, L_hi=L_hi)
            out['per_mu'][fac] = res
        return out


# ------------------------------------------------------------------ comparison words (frozen in GLM_PROTOCOL.txt)
def compare(L_lo, L_hi, f):
    """per (case, fit): window [L_lo, L_hi] against the boost sector's strong range [1.357 f, 2.507 f]
    (soft [1.919 f, 3.545 f]). L_hi = 'above_grid' counts as +infinity (the window is open upwards on the grid)."""
    if L_hi == 'above_grid':
        L_hi = float('inf')
    if not (isinstance(L_lo, float) and isinstance(L_hi, float)):
        return 'NO-WINDOW'
    a, b = W6F['full'] * f, W6F['gold'] * f
    sa, sb = W6F['full_soft'] * f, W6F['gold_soft'] * f
    if L_lo <= b and L_hi >= a:
        return 'MEETS'
    if L_hi < a:
        return 'MISS-BELOW'
    # L_lo > b
    if L_lo <= sb and L_hi >= sa:
        return 'MARGINAL'
    return 'MISS-ABOVE'


# ------------------------------------------------------------------ scenario A's scales (W3, W4 N3) with Sigma
class PSRun:
    """W3/W4's two-loop PS running from m_R (gauge two-loop with the content's B matrix; Yukawa term Y4 . coupling^2;
    Yukawas: W3's single y_t RGE (mode 'w3', term 4 y_t^2 as W3), none (mode 'none'), or a constant Y4 vector
    (mode 'fixed', y4fixed = (Y4_4, Y4_L, Y4_R)) for the sensitivity variants)."""
    def __init__(self, with_sigma, ymode='w3', y4coef=4.0, y4fixed=None):
        self.bv, self.Bm, self.bF, self.BF = coeff_arrays(with_sigma)
        self.ymode = ymode; self.y4coef = y4coef
        self.y4fixed = None if y4fixed is None else np.asarray(y4fixed, float)

    def rhs(self, t, y, loops):
        g = y[:3]; yt = y[3]; g2 = g * g
        dg = -self.bv * g ** 3 / K16
        if loops == 2:
            if self.ymode == 'w3':
                yy = np.full(3, self.y4coef * yt * yt)
            elif self.ymode == 'fixed':
                yy = self.y4fixed
            else:
                yy = np.zeros(3)
            dg = dg + g ** 3 * (self.Bm @ g2 - yy) / K16 ** 2
        dyt = yt * (4.5 * yt * yt - (45 / 4 * g2[0] + 9 / 4 * g2[1] + 9 / 4 * g2[2])) / K16
        return np.array([*dg, dyt])

    def at(self, mu, loops=2):
        s = solve_ivp(self.rhs, (math.log(MR), math.log(mu)), [G0['4'], G0['L'], G0['R'], YT], args=(loops,),
                      method='DOP853', rtol=1e-11, atol=1e-13)
        return s.y[:3, -1]

    def MU(self, loops=2):
        def ev(t, y, loops): return y[0] - y[1]
        ev.terminal = True
        s = solve_ivp(self.rhs, (math.log(MR), math.log(1e19)), [G0['4'], G0['L'], G0['R'], YT], args=(loops,),
                      method='DOP853', rtol=1e-11, atol=1e-13, events=[ev])
        return math.exp(s.t_events[0][0]), s.y_events[0][0][0]


def b_above(with_sigma, c):
    """one-loop b above M_b in W4's form: gauge fields 11/3 C2(adj) + boost step c T + fermions -4 + scalars."""
    adj = (Fr(44, 3), Fr(22, 3)); ferm = Fr(-4); scal = (Fr(-6), Fr(-7))
    sig = (Fr(-16, 3), Fr(-5)) if with_sigma else (Fr(0), Fr(0))
    cc = Fr(c).limit_denominator(1000)
    return (adj[0] + cc * 4 + ferm + scal[0] + sig[0], adj[1] + cc * 6 + ferm + scal[1] + sig[1])


def n3_mismatch(ps, lnMb, c, nda, with_sigma):
    Mb = math.exp(lnMb); g4, gL, gR = ps.at(Mb, 2)
    g = math.sqrt(0.5 * (g4 ** 2 + gL ** 2)); f = math.sqrt(2) * Mb / g
    Lam = 4 * PI * f / (math.sqrt(24) if nda else 1.0); L = math.log(Lam / Mb)
    ba = b_above(with_sigma, c)
    a4 = 4 * PI / g4 ** 2 + float(ba[0]) / (2 * PI) * L
    aL = 4 * PI / gL ** 2 + float(ba[1]) / (2 * PI) * L
    return a4 - aL, dict(M_b=Mb, g=g, g4=g4, gL=gL, f=f, Lambda=Lam)


def n3_roots(ps, c, nda, with_sigma, lo=None, hi=5e17, n=600):
    lo = lo or MR * 1.0001
    grid = np.linspace(math.log(lo), math.log(hi), n)
    v = [n3_mismatch(ps, x, c, nda, with_sigma)[0] for x in grid]
    roots = []
    for a, b, va, vb in zip(grid[:-1], grid[1:], v[:-1], v[1:]):
        if va * vb < 0:
            r = brentq(lambda x: n3_mismatch(ps, x, c, nda, with_sigma)[0], a, b, xtol=1e-12)
            roots.append(n3_mismatch(ps, r, c, nda, with_sigma)[1])
    return roots, float(min(abs(x) for x in v)), float(v[0])
