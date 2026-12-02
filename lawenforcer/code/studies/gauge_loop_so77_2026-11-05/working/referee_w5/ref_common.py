"""Referee W5: own running and own GW evaluation (shared by ref_repro.py, ref_sens.py, ref_direction.py).

Own pieces:
- one-loop b from the representation data (own count);
- gauge running in closed form, 1/g^2(t) = 1/g0^2 + 2 b (t - t0)/16pi^2, with the step b -> b + Delta b at M_b;
- two-loop gauge matrix B from the general product-group formula (own code) for V-2L, integrated with DOP853;
- Yukawa running with the hand-derived betas (W1 referee's formulas, re-checked here against W1's generic engine);
- quartic flow with LSODA (or Radau) at rtol 1e-8 / atol 1e-11 and an event function for lambda_D5 = c.v_D5 = 0;
- the GW formula of the frozen W1 protocol (MS-bar constants 3/2, 5/6, 3/2; v = mu* exp(-A/2B - 1/4)), own assembly,
  M_WR both from the vector mass matrix and as g_R v |t_18 n_D5|; W1's method 2 for mu = fac mu*.
Reused from W1 (allowed by the brief, refereed in W1): the fitted beta functional w.beta_c, the norm boundary w.cN, the
basis values and Hessian at n_D5, the vector and fermion mass structures C.mass2, M.ys."""
import sys, math, pathlib
import numpy as np
from fractions import Fraction as Fr
from scipy.integrate import solve_ivp
ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'w1'))
from w1_rg import W1, special_starts
from betacore import yukawa_beta_matrices
from ps_model import fermion_C2

PI = math.pi; KK = 16 * PI * PI
MR = 4.518000e13; G0 = np.array([0.568090, 0.540755, 0.540755]); Y3 = 0.458480
BAND = (0.6 * MR, 1.7 * MR)
T0 = math.log(MR)
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
S_POINTS = {'S1': (8.6312e14, 2.761e16), 'S2': (8.6312e14, 5.636e15), 'S3': (5.0417e14, 1.614e16),
            'S4': (6.4512e14, 4.214e15)}
DB_COMPACT = np.array([14.0, 21.0, 21.0])

# ---------------------------------------------------------------- own group theory: b and two-loop B
R4 = {'1': (1, Fr(0), Fr(0)), '4': (4, Fr(1, 2), Fr(15, 8)), '10': (10, Fr(3), Fr(9, 2))}   # dim, T, C2 of SU(4)
R2 = {'1': (1, Fr(0), Fr(0)), '2': (2, Fr(1, 2), Fr(3, 4)), '3': (3, Fr(2), Fr(2))}        # of SU(2)
CG = [Fr(4), Fr(2), Fr(2)]
WEYL = [(('4', '2', '1'), 3), (('4', '1', '2'), 3)]                 # three families, (4bar,1,2) has the same T, C2
CSC = [(('10', '1', '3'), 1), (('10', '3', '1'), 1), (('1', '2', '2'), 1)]
def _data(rep):
    return [R4[rep[0]], R2[rep[1]], R2[rep[2]]]
def _S2(rep, a):
    d = _data(rep); prod = Fr(1)
    for b in range(3):
        if b != a: prod *= d[b][0]
    return d[a][1] * prod
def one_loop_b():
    return [Fr(11, 3) * CG[a] - Fr(2, 3) * sum(m * _S2(r, a) for r, m in WEYL) - Fr(1, 3) * sum(m * _S2(r, a) for r, m in CSC)
            for a in range(3)]
def two_loop_B():
    B = [[Fr(0)] * 3 for _ in range(3)]
    for a in range(3):
        for c in range(3):
            if a == c:
                v = -Fr(34, 3) * CG[a] ** 2
                v += sum(m * _S2(r, a) * (Fr(10, 3) * CG[a] + 2 * _data(r)[a][2]) for r, m in WEYL)
                v += sum(m * _S2(r, a) * (Fr(2, 3) * CG[a] + 4 * _data(r)[a][2]) for r, m in CSC)
            else:
                v = sum(m * _S2(r, a) * 2 * _data(r)[c][2] for r, m in WEYL) + sum(m * _S2(r, a) * 4 * _data(r)[c][2] for r, m in CSC)
            B[a][c] = v
    return B
BQ = one_loop_b(); B1 = np.array([float(x) for x in BQ])
B2Q = two_loop_B(); B2 = np.array([[float(x) for x in row] for row in B2Q])

# ---------------------------------------------------------------- W1 structures (reused)
w = W1(); C = w.C; nD5 = special_starts(w)['D5_R']
vD5 = w.M.B.val(nD5); HD5 = np.array(w.M.B.hess(nD5))
MF = w.M.ys['f'](nD5); MY = w.M.ys['y'](nD5)
t18 = float(np.linalg.norm(C.t[18] @ nD5))

def gdict(g): return {'4': g[0], 'L': g[1], 'R': g[2]}
def fam_list(fy): return [{'f': fy[0], 'y': 0.0}, {'f': fy[1], 'y': 0.0}, {'f': fy[2], 'y': fy[3]}]

# ---------------------------------------------------------------- running
def g_analytic(t, Mb=None, db=DB_COMPACT):
    x = 1 / G0 ** 2 + 2 * B1 * (t - T0) / KK
    if Mb is not None and t > math.log(Mb):
        x = x + 2 * np.asarray(db) * (t - math.log(Mb)) / KK
    return 1 / np.sqrt(x)

def yuk_beta(g, fy):
    g4, gL, gR = g; f = np.asarray(fy[:3]); y = fy[3]; sf2 = float(np.sum(f * f))
    df = [f[i] * (15 / 4 * f[i] ** 2 + (2 * y * y if i == 2 else 0.0) + 0.5 * sf2 - 45 / 4 * g4 ** 2 - 9 / 4 * (gL ** 2 + gR ** 2))
          for i in range(3)]
    dy = y * (6 * y * y + 15 / 4 * f[2] ** 2 - 45 / 4 * g4 ** 2 - 9 / 4 * (gL ** 2 + gR ** 2))
    return np.array(df + [dy]) / KK

def check_yukawa_formula(npts=3, seed=11):
    """hand formula vs W1's generic yukawa_beta_matrices at g_L = g_R (both times 1/16pi^2)."""
    r = np.random.default_rng(seed); worst = 0.0
    for _ in range(npts):
        g = np.array([r.uniform(0.4, 0.8), *([r.uniform(0.4, 0.8)] * 2)]); fy = np.array([*r.uniform(0, 0.7, 3), r.uniform(0.2, 0.7)])
        by, _ = yukawa_beta_matrices(w.M.Ya, fam_list(fy), fermion_C2(w.M, gdict(g)))
        eng = np.array([by[0]['f'], by[1]['f'], by[2]['f'], by[2]['y']]) / KK
        worst = max(worst, float(np.abs(eng - yuk_beta(g, fy)).max() / np.abs(eng).max()))
    return worst

class UpRun:
    """gauge + Yukawa from m_R to t_end. loops = 1: gauge analytic, Yukawas DOP853. loops = 2: all numerical
    (two-loop gauge with the -4 y^2 Dirac term as w1/v2l.py; maj2 = True adds -7.5 sum f_i^2, the term v2l.py omits)."""
    def __init__(self, f0, Mb=None, db=DB_COMPACT, loops=1, t_end=math.log(3.0e17), t_low=None, maj2=False):
        """initial values at m_R; integrated up to t_end and, if t_low < ln m_R, down to t_low (diagnostic only)."""
        self.Mb, self.db, self.loops = Mb, np.asarray(db, float), loops
        y0 = np.array([*f0, Y3])
        tb = math.log(Mb) if Mb is not None else None
        t_start = T0
        def rhs(t, v):
            if loops == 1:
                return yuk_beta(g_analytic(t, Mb, db), v)
            g = v[:3]; fy = v[3:]
            bb = B1 + (self.db if (tb is not None and t > tb) else 0.0)
            dg = -bb * g ** 3 / KK + g ** 3 * (B2 @ (g * g) - 4.0 * fy[3] ** 2 - (7.5 * np.sum(fy[:3] ** 2) if maj2 else 0.0)) / KK ** 2
            return np.concatenate([dg, yuk_beta(g, fy)])
        v0 = y0 if loops == 1 else np.concatenate([G0, y0])
        cuts = [t_start] + ([tb] if (tb is not None and t_start < tb < t_end) else []) + [t_end]
        self.segs = []
        vstart = v0.copy()
        for a, b in zip(cuts, cuts[1:]):
            s = solve_ivp(rhs, (a, b), v0, method='DOP853', rtol=1e-11, atol=1e-14, dense_output=True)
            assert s.success, s.message
            self.segs.append(s); v0 = s.y[:, -1]
        if t_low is not None and t_low < T0:
            s = solve_ivp(rhs, (T0, t_low), vstart, method='DOP853', rtol=1e-11, atol=1e-14, dense_output=True)
            assert s.success, s.message
            self.segs.append(s)
    def _v(self, t):
        for s in self.segs:
            lo, hi = min(s.t[0], s.t[-1]), max(s.t[0], s.t[-1])
            if lo - 1e-12 <= t <= hi + 1e-12:
                return s.sol(t)
        raise ValueError(t)
    def at(self, t):
        v = self._v(t)
        if self.loops == 1:
            return g_analytic(t, self.Mb, self.db), v
        return v[:3], v[3:]

# ---------------------------------------------------------------- quartic flow and GW
def AB(c, g, fy):
    ms = np.linalg.eigvalsh(np.tensordot(c, HD5, axes=1))
    MV = np.linalg.eigvalsh(C.mass2(nD5, {0: g[0], 1: g[1], 2: g[2]}))
    mf = []
    for fi, yi in ((fy[0], 0.0), (fy[1], 0.0), (fy[2], fy[3])):
        mf += list(np.linalg.svd(fi * MF + yi * MY, compute_uv=False) ** 2)
    A = Bc = 0.0
    for m2, n, cst in ((ms, 1.0, 1.5), (MV, 3.0, 5 / 6), (np.array(mf), -2.0, 1.5)):
        m2 = m2[np.abs(m2) > 1e-14]
        Bc += n * np.sum(m2 ** 2); A += n * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
    return A / (64 * PI * PI), Bc / (64 * PI * PI)

def MWR_of(phi, g):
    return math.sqrt(C.mass2(phi * nD5, {0: g[0], 1: g[1], 2: g[2]})[18, 18]), g[2] * phi * t18

def flow(up, Lb, lamN, method='LSODA', rtol=1e-8, atol=1e-11, t_end=T0, facs=(1.0, 2.0, math.e, math.exp(-0.5))):
    """quartics from Lambda_b down; first zero of lambda_D5 by event. Returns a dict."""
    tb = math.log(Lb)
    def rhs(t, c):
        g, fy = up.at(t)
        return w.beta_c(c, gdict(g), fam_list(fy))
    def ev(t, c): return float(c @ vD5)
    ev.terminal = True
    sol = solve_ivp(rhs, (tb, t_end), lamN * w.cN, method=method, rtol=rtol, atol=atol, events=ev, dense_output=True)
    assert sol.success, sol.message
    out = dict(Lb=Lb, lamN=lamN, method=method, nfev=int(sol.nfev))
    if not len(sol.t_events[0]):
        out['crossing'] = False
        lam = np.array([sol.sol(t) @ vD5 for t in np.linspace(tb, t_end, 400)])
        out['lam_end'] = float(sol.y[:, -1] @ vD5); out['lam_min'] = float(lam.min()); out['t_end'] = t_end
        return out
    ts = float(sol.t_events[0][0]); cs = sol.y_events[0][0]
    g, fy = up.at(ts); A, Bc = AB(cs, g, fy)
    out.update(crossing=True, mustar=math.exp(ts), A=A, B=Bc, g_mustar=g.tolist(), cs=cs)
    if Bc <= 0:
        out['MWR'] = None; return out
    M = {}
    for fac in facs:
        if fac == 1.0:
            v = math.exp(ts - A / (2 * Bc) - 0.25); M['mu*'] = MWR_of(v, g)[0]; M['mu*_analytic'] = MWR_of(v, g)[1]
            out['v'] = v
        else:
            tmu = min(max(ts + math.log(fac), T0), tb)
            c = sol.sol(tmu); g2, fy2 = up.at(tmu); lam = float(c @ vD5); A2, B2c = AB(c, g2, fy2)
            phi = math.exp(tmu - (lam + A2) / (2 * B2c) - 0.25); M[f'{fac:.6g}mu*'] = MWR_of(phi, g2)[0]
    out['MWR'] = M
    return out

def f0_of(fmax, pat):
    return [fmax * m for m in PATS[pat]]
