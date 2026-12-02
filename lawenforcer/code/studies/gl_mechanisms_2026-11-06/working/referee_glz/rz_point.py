"""Referee's own point evaluator for GL-Z starts (no glz/ code):
  - Z-A trajectory by UPWARD shooting from m_R in u = 1/f^2 (regular at the pole), y_3, s_3 fixed at m_R by the fit;
    pattern D uses f_1 = f_2 (identical equations and boundary data), unknowns (u_12(m_R), u_3(m_R)); damped Newton;
  - Z-F trajectory: downward from Lambda_b in u-variables for (f_3, y_3, s_3);
  - quartic down-run from lambda_N c_N with DOP853 (rtol 1e-10) and two events: the runaway cap |c_k| = 1e9 (terminal)
    and lambda_D5 = c . I(n_D5) = 0 (located on the dense output, so a zero just before the stop is never missed);
  - GW point at the first D5 zero (W1 convention, B > 0) with GL-S's cw_AB and GL-M's MWR_at (record machinery)."""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '2'
import sys, math, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import rz_common as R

CAP = 1.0e9


class Ctx:
    def __init__(self):
        t0 = time.time()
        self.S, self.pnames, self.PI, self.probes = R.engine()
        self.RB = R.RBeta(self.S)
        self.gauge = R.Gauge()
        self.vD5 = self.S.vD5
        self.build = time.time() - t0


# ------------------------------------------------------------------------------------------------ trajectories
def _rhs_u(gauge, comp, sign):
    comp = list(comp)

    def from_state(z):
        Y = z.reshape(3, 3).copy()
        for ij in comp:
            Y[ij] = sign[ij] / math.sqrt(z.reshape(3, 3)[ij])
        return Y

    def rhs(t, z):
        zz = z.reshape(3, 3)
        for ij in comp:
            if zz[ij] <= 0:
                return np.full(9, np.nan)
        Y = from_state(z)
        g2 = gauge.g2(t)
        # write the composite equations directly in u (regular as u -> 0)
        loc = (Y * Y) @ R.A_ROW
        tr = (Y * Y).sum(axis=0) * R.T_X
        gg = R.E4 * g2[0] + R.ELR * (g2[1] + g2[2])
        bx = (loc[:, None] + tr[None, :] - gg) / R.K16          # beta_x / x
        dz = (Y * bx).copy()
        for ij in comp:
            dz[ij] = -2.0 * zz[ij] * bx[ij]
        return dz.ravel()
    return rhs, from_state


class Traj:
    def __init__(self, sol, from_state, tb, info):
        self.sol = sol; self.fs = from_state; self.tb = tb; self.info = info

    def Y(self, t):
        return self.fs(self.sol.sol(t))


def traj_ZA(ctx, Lb, pattern, fit, FUV, tol=1e-11, guess=None, verbose=False):
    """upward shooting. Returns Traj (dense on [ln m_R, ln Lambda_b])."""
    tb = math.log(Lb); gauge = ctx.gauge
    fams = (0, 1, 2) if pattern == 'D' else (2,)
    comp = [(i, 0) for i in fams]
    sign = {ij: 1.0 for ij in comp}
    rhs, fs = _rhs_u(gauge, comp, sign)
    target = 1.0 / FUV ** 2

    def run(u12, u3):
        z0 = np.zeros((3, 3))
        if pattern == 'D':
            z0[0, 0] = z0[1, 0] = u12
        z0[2, 0] = u3; z0[2, 1] = fit['y']; z0[2, 2] = fit['s']

        def ev(t, z):
            return min(z.reshape(3, 3)[ij] for ij in comp) - 1e-14
        ev.terminal = True; ev.direction = -1
        s = solve_ivp(rhs, (R.TR, tb), z0.ravel(), method='DOP853', rtol=1e-12, atol=1e-16, dense_output=True,
                      events=ev)
        ok = s.status == 0 and abs(s.t[-1] - tb) < 1e-12
        zt = s.y[:, -1].reshape(3, 3)
        return ok, s, zt

    # initial guess: frozen-gauge one-loop solution for f alone (no Dirac), slightly on the small-f (large-u) side
    G = R.E4 * R.G0[0] ** 2 + R.ELR * (R.G0[1] ** 2 + R.G0[2] ** 2)
    a = 5.25 if pattern == 'D' else 4.25
    eps = tb - R.TR
    u0 = (a / G) * (1 - math.exp(-2 * G * eps / R.K16)) * 1.15
    x = np.array([u0, u0 * 1.1]) if guess is None else np.array(guess, float)
    if pattern == 'S':
        # 1D: brentq on u3
        def g1(u3):
            ok, s, zt = run(0.0, u3)
            if not ok:
                return -1.0 - (tb - s.t[-1])
            return zt[2, 0] - target
        lo, hi = 1e-6, x[1]
        while g1(hi) < 0:
            hi *= 1.5
        u3 = brentq(g1, lo, hi, xtol=1e-15, rtol=1e-14, maxiter=200)
        ok, s, zt = run(0.0, u3)
        info = dict(u3_mR=u3, f3_mR=1 / math.sqrt(u3), resid=float(abs(zt[2, 0] - target) / target), ok=ok)
        return Traj(s, fs, tb, info)
    # pattern D: damped Newton in (u12, u3)
    for it in range(60):
        ok, s, zt = run(x[0], x[1])
        if not ok:
            x = x * 1.2
            continue
        r = np.array([zt[0, 0] - target, zt[2, 0] - target])
        if np.max(np.abs(r)) < max(tol * target, 1e-15):     # absolute floor: atol of the integration is 1e-16
            break
        J = np.zeros((2, 2)); h = 1e-7
        for k in range(2):
            xp = x.copy(); xp[k] *= (1 + h)
            okp, sp, ztp = run(xp[0], xp[1])
            J[:, k] = (np.array([ztp[0, 0], ztp[2, 0]]) - np.array([zt[0, 0], zt[2, 0]])) / (x[k] * h)
        dx = np.linalg.solve(J, -r)
        lam = 1.0
        for _ in range(30):
            xn = x + lam * dx
            if np.all(xn > 0):
                okn, sn, ztn = run(xn[0], xn[1])
                if okn and np.all(np.array([ztn[0, 0], ztn[2, 0]]) > 0):
                    break
            lam *= 0.5
        x = xn
        if verbose:
            print(it, x, r, flush=True)
    ok, s, zt = run(x[0], x[1])
    info = dict(u12_mR=float(x[0]), u3_mR=float(x[1]), f12_mR=1 / math.sqrt(x[0]), f3_mR=1 / math.sqrt(x[1]),
                resid=float(max(abs(zt[0, 0] - target), abs(zt[2, 0] - target)) / target), ok=ok, iters=it)
    return Traj(s, fs, tb, info)


def traj_ZF(ctx, Lb, FUV, ratios=(1.0, 1 / math.sqrt(8), 1 / math.sqrt(2)), sgn_s=-1.0):
    tb = math.log(Lb)
    comp = [(2, 0), (2, 1), (2, 2)]
    sign = {(2, 0): 1.0, (2, 1): 1.0, (2, 2): sgn_s}
    rhs, fs = _rhs_u(ctx.gauge, comp, sign)
    z0 = np.zeros((3, 3))
    for j in range(3):
        z0[2, j] = 1.0 / (FUV * ratios[j]) ** 2
    s = solve_ivp(rhs, (tb, R.TR), z0.ravel(), method='DOP853', rtol=1e-12, atol=1e-16, dense_output=True)
    return Traj(s, fs, tb, dict(ok=bool(s.status == 0)))


# ------------------------------------------------------------------------------------------------ down-run
def down(ctx, traj, Lb, lN, rtol=1e-10, atol=1e-12, method='DOP853', cap=CAP, with_terms=False):
    S = ctx.S; RB = ctx.RB; gauge = ctx.gauge; vD5 = ctx.vD5
    tb = math.log(Lb)
    c0 = lN * S.cN
    K = S.K; NP = len(ctx.pnames)

    def rhs(t, z):
        c = z[:K]
        Y = traj.Y(t); g2 = gauge.g2(t)
        tS, tG, tF, tA = RB.terms(c, g2, Y)
        dc = (tS + tG + tF + tA) / R.K16
        if not with_terms:
            return dc
        # cumulative contributions of each term to V along every probe
        cont = np.concatenate([ctx.PI @ tS, ctx.PI @ tG, ctx.PI @ tF, ctx.PI @ tA]) / R.K16
        return np.concatenate([dc, cont])

    def ev_cap(t, z):
        return cap - np.abs(z[:K]).max()
    ev_cap.terminal = True

    def ev_d5(t, z):
        return z[:K] @ vD5
    ev_d5.terminal = False; ev_d5.direction = -1
    z0 = c0 if not with_terms else np.concatenate([c0, np.zeros(4 * NP)])
    sol = solve_ivp(rhs, (tb, R.TR), z0, method=method, rtol=rtol, atol=atol, dense_output=True,
                    events=[ev_cap, ev_d5])
    return sol


def gw(ctx, traj, Lb, lN, sol=None, want=False):
    S = ctx.S; K = S.K
    if sol is None:
        sol = down(ctx, traj, Lb, lN)
    tb = math.log(Lb)
    reached = sol.status == 0
    t_stop = sol.t[-1]
    out = dict(Lb=Lb, lN=lN, reached=bool(reached), mu_stop=math.exp(t_stop), stop_over_Lb=math.exp(t_stop - tb),
               runaway=bool(len(sol.t_events[0]) > 0), nfev=int(sol.nfev), status=int(sol.status))
    zs = sol.t_events[1]
    out['n_d5_zeros'] = int(len(zs))
    if len(zs) == 0:
        out['w1'] = False
        return out, sol
    ts = float(zs[0])
    cs = sol.sol(ts)[:K]
    Y = traj.Y(ts); g2 = ctx.gauge.g2(ts)
    g = {'4': math.sqrt(g2[0]), 'L': math.sqrt(g2[1]), 'R': math.sqrt(g2[2])}
    fam = [{s: float(Y[i, j]) for j, s in enumerate(S.names)} for i in range(3)]
    A, B, parts = S.cw_AB(cs, g, fam)
    pv = ctx.PI @ cs
    nd = [j for j, nm in enumerate(ctx.pnames) if nm not in ('D5_R', 'D5_L')]
    jmin = min(nd, key=lambda j: pv[j])
    out.update(mustar=math.exp(ts), mustar_over_Lb=math.exp(ts - tb), A=float(A), B=float(B), Bparts=parts,
               f_mustar=[float(Y[i, 0]) for i in range(3)], gR_mustar=g['R'], probe_min=(ctx.pnames[jmin], float(pv[jmin])),
               lam_D5_check=float(cs @ ctx.vD5))
    out['w1'] = bool(B > 0)
    if B > 0:
        v = math.exp(ts - A / (2 * B) - 0.25)
        out.update(v=v, MWR=S.MWR_at(v, g))
    if want:
        out['_cs'] = cs; out['_ts'] = ts
    return out, sol
