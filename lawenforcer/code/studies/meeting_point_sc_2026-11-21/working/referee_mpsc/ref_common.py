"""Referee's own pieces for Test MP-SC. glw_lib is imported read-only for the model, the running (one-loop up-run,
down-run, GW point), the spectrum and the matching (Thresholds.own). Written here, independently of mpsc_run.py:
  - the one-loop meeting point in closed form (the one-loop gauge running has no Yukawa terms: 1/g^2 is linear in t);
  - a two-loop-gauge up-run assembled here (GL-C's coefficients from glw_lib.Gauge2L, Yukawas one loop, DOP853 at
    rtol 1e-11) and a meeting finder on the solver's own steps plus bisection on the dense output;
  - the fixed-point loop (iteration with secant acceleration, tolerance 1e-7 in ln Lambda);
  - the final evaluation with the scalar sector run either on the one-loop or on the two-loop rematched trajectory."""
import os
for _k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ.setdefault(_k, '3')
import sys, math, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
GLW_DIR = NOTES / 'gl_mechanisms_2026-11-06' / 'glw'
if str(GLW_DIR) not in sys.path:
    sys.path.insert(0, str(GLW_DIR))
import numpy as np
from scipy.integrate import solve_ivp
import glw_lib as L

K16 = 16 * math.pi ** 2
LN_N = 1e4
LTOP0 = 3e16
LN125 = math.log(1.25)


class Ref:
    def __init__(self):
        t0 = time.time()
        self.W = L.GLW('sigma')
        self.TS = L.Thresholds(self.W)
        self.G2 = L.Gauge2L(self.W)
        self.sm0 = self.TS.sm
        self.build_s = time.time() - t0

    # ------------------------------------------------------------------ up-runs
    def up1(self, fm, pat, fit, Ltop, g0=None, mR=L.MR):
        return self.W.up(fm, pat, fit, Ltop, g0=g0, mR=mR)

    def up2(self, fm, pat, fit, Ltop, g0=None, mR=L.MR):
        """two-loop gauge + one-loop Yukawa up-run, assembled here (same packing as GL-S's run_up)."""
        W, G2 = self.W, self.G2
        S = W.S; names = list(S.names); nf = 3; ns = len(names)
        g0 = g0 or L.G0
        fam0 = L.fam_for(fm, pat, fit)
        y0 = np.array([g0['4'], g0['L'], g0['R']] + [fam0[i][s] for i in range(nf) for s in names], float)
        bv = np.array([S.b['4'], S.b['L'], S.b['R']])
        Y4 = np.array([G2.Y4u[s] for s in names])                     # (ns, 3)
        Bm = np.asarray(G2.Bm)

        def rhs(t, v):
            g = {'4': v[0], 'L': v[1], 'R': v[2]}
            Y = v[3:].reshape(nf, ns)
            fam = [{s: Y[i, j] for j, s in enumerate(names)} for i in range(nf)]
            _, dfam, _ = S.beta_gy(g, fam)
            gv = v[:3]
            y4 = (Y ** 2).sum(axis=0) @ Y4
            out = np.empty_like(v)
            out[:3] = -bv * gv ** 3 / K16 + gv ** 3 * (Bm @ (gv * gv) - y4) / K16 ** 2
            out[3:] = np.array([[dfam[i][s] for s in names] for i in range(nf)]).reshape(-1)
            return out
        sol = solve_ivp(rhs, (math.log(mR), math.log(Ltop)), y0, method='DOP853', rtol=1e-11, atol=1e-13,
                        dense_output=True)
        assert sol.status == 0, sol.message
        return sol

    # ------------------------------------------------------------------ meeting points
    def meet_1L_closed(self, g4, gL, mu0):
        b = self.W.S.b
        return mu0 * math.exp((1.0 / gL ** 2 - 1.0 / g4 ** 2) * K16 / (2.0 * (b['4'] - b['L'])))

    @staticmethod
    def meet_dense(sol):
        t = np.asarray(sol.t); d = np.asarray(sol.y[0]) - np.asarray(sol.y[1])
        k = np.where(np.sign(d[:-1]) != np.sign(d[1:]))[0]
        if not len(k):
            return None
        a, b = float(t[k[0]]), float(t[k[0] + 1])
        f = lambda x: float(sol.sol(x)[0] - sol.sol(x)[1])
        fa = f(a)
        for _ in range(200):
            m = 0.5 * (a + b); fm = f(m)
            if fa * fm <= 0:
                b = m
            else:
                a, fa = m, fm
            if b - a < 1e-13:
                break
        return math.exp(0.5 * (a + b))

    # ------------------------------------------------------------------ the vacuum's own matching at a trial start
    def own_at(self, su, Lam, sm=None, need_u=False):
        W, TS = self.W, self.TS
        gwp = W.point(su, Lam, LN_N)
        which, (lam, nh, uu, E) = W.light_doublet(gwp['c'])
        o = TS.own(gwp, su, E, smsol=sm)
        out = dict(gwp=gwp, E=E, which=which, o=o)
        if need_u:
            o_v = TS.own(gwp, su, E, at_v=True, smsol=sm)
            o_k = [TS.own(gwp, su, E, ln_kappa=math.log(k), smsol=sm) for k in (0.5, 2.0)]
            out['u_spec'] = abs(math.log(o_v['MWR'] / o['MWR']))
            out['u_match'] = max(abs(math.log(x['MWR'] / o['MWR'])) for x in o_k)
            out['u'] = out['u_spec'] + out['u_match']
        return out

    def rematch_run(self, fm, pat, flab, o, Lam, order):
        fit_m = L.fit_by_label(flab, yt=o['yt'])
        g0 = {'4': o['g4'], 'L': o['gL'], 'R': o['gL']}
        Ltop = max(1.5 * Lam, 5e16)
        if order == 1:
            s, info = self.W.up(fm, pat, fit_m, Ltop, g0=g0, mR=o['mu'])
            return s, info
        return self.up2(fm, pat, fit_m, Ltop, g0=g0, mR=o['mu']), None

    def mu_prime(self, fm, pat, flab, su, Lam, order, sm=None):
        r = self.own_at(su, Lam, sm=sm)
        o = r['o']
        if order == 1:
            m = self.meet_1L_closed(o['g4'], o['gL'], o['mu'])
        else:
            s, _ = self.rematch_run(fm, pat, flab, o, Lam, 2)
            m = self.meet_dense(s)
        return m, r

    def fixed_point(self, fm, pat, flab, su, order, L0, sm=None, tol=1e-7, maxit=12, log=print):
        hist = []
        Lam = L0
        for j in range(maxit):
            m, r = self.mu_prime(fm, pat, flab, su, Lam, order, sm=sm)
            hist.append((Lam, m, r['o']['MWR']))
            log(f"    step {j}: Lambda {Lam:.10e} -> mu' {m:.10e} (ln mu'/Lambda {math.log(m / Lam):+.3e}); "
                f"m_R(own) {r['o']['MWR']:.8e}")
            if abs(math.log(m / Lam)) < tol:
                return m, hist
            if len(hist) >= 2:
                (L1, m1, _), (L2, m2, _) = hist[-2], hist[-1]
                x1, x2 = math.log(L1), math.log(L2)
                g1, g2 = math.log(m1) - x1, math.log(m2) - x2
                if g2 != g1:
                    Lam = math.exp(x2 - g2 * (x2 - x1) / (g2 - g1))
                    continue
            Lam = m
        return None, hist

    def final(self, fm, pat, flab, su, Lstar, scalar_order, sm=None, need_u=True, second=True):
        """rho' = M_WR'/m_R(own) at the start Lstar, with the scalar sector run on the one-loop (1) or the two-loop (2)
        rematched gauge trajectory."""
        W, TS = self.W, self.TS
        r = self.own_at(su, Lstar, sm=sm, need_u=need_u)
        o = r['o']
        s, info = self.rematch_run(fm, pat, flab, o, Lstar, scalar_order)
        gw2 = W.point(s, Lstar, LN_N, mmatch=o['mu'])
        out = dict(Lstar=Lstar, mR_own=o['MWR'], mu_m=o['mu'], g4=o['g4'], gL=o['gL'], yt=o['yt'],
                   crossing1=r['gwp']['crossing'], MWR1=r['gwp']['MWR'], MWR_re=gw2['MWR'], crossing_re=gw2['crossing'],
                   B_re=gw2['B'], rho_re=gw2['MWR'] / o['MWR'], light=r['which'])
        if need_u:
            out.update(u_spec=r['u_spec'], u_match=r['u_match'], u=r['u'])
        # the couplings on the run at the start (do they meet there?)
        gs = s.sol(math.log(Lstar))[:3]
        out['g_at_start'] = [float(x) for x in gs]
        if scalar_order == 1:
            out['admissible_re'] = bool(W.admissible(info, Lstar))
        else:
            tt = np.asarray(s.t); yy = np.abs(np.asarray(s.y)[:, tt <= math.log(Lstar) + 1e-12])
            out['max_coupling_below_start'] = float(yy.max())
        if second and gw2['MWR']:
            w2, (l2, nh2, u2, E2) = W.light_doublet(gw2['c'])
            o2 = TS.own(gw2, s, E2, smsol=sm)
            out['mR_own_2'] = o2['MWR']; out['iter_change'] = o2['MWR'] / o['MWR'] - 1
        out['_gw2'] = gw2; out['_s'] = s; out['_o'] = o
        return out


def ckey(case):
    return (round(float(case[0]), 10), str(case[1]))


def read_records(path):
    import json
    R = {}
    for fn in sorted(pathlib.Path(path).glob('mpsc_points_w*.jsonl')):
        for l in open(fn, encoding='utf-8'):
            q = json.loads(l)
            R[(ckey(q['case']), q['fit'], q['which'])] = q
    return R


def read_mp(path):
    import json
    R = {}
    for l in open(path, encoding='utf-8'):
        q = json.loads(l)
        R[(ckey(q['case']), q['fit'], q['which'])] = q['Lb']
    return R
