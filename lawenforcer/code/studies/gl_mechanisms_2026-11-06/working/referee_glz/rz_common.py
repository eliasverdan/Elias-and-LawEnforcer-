"""Referee of GL-Z (7 Nov 2026): common machinery, written independently of glz/glz_lib.py.

Imported read-only (sys.dont_write_bytecode = True): GL-M's glm_rg.GLM('sigma') for the model data (GL-S's 83-element
basis, Gm, Tm, Fm, deg, Y2, C2, cN, the probe directions, cw_AB, MWR_at) and W1's betacore.yukawa_beta_matrices (only to
check my Yukawa coefficients). Nothing from glz/ is imported here.

My own pieces:
  - RBeta: GL-S's one-loop quartic functional, vectorised by me, split into its four terms
        16pi^2 dc/dt = S (1/2 Gm(c,c)) + G (3/2 g^2 g^2 T) + F (- sum_fam prod(couplings) F) + A ((deg . gamma) c),
    checked against GLS.beta_c (GL-S's own loop code);
  - Yukawa beta with hard-coded rational coefficients (checked against betacore at random points);
  - closed-form one-loop gauge running with the class-N step at P_A's M_b (W1's convention);
  - trajectories in the regular variables u = 1/x^2 for composite couplings (no pole singularity).
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '2'
import sys, math, json, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp

HERE = pathlib.Path(__file__).resolve().parent
GLMECH = HERE.parents[1]                                   # N/gl_mechanisms_2026-11-06
GLM_DIR = GLMECH / 'glm'
if str(GLM_DIR) not in sys.path:
    sys.path.insert(0, str(GLM_DIR))
import glm_rg as G                                         # noqa: E402 (GL-M, read-only)
gr = G.gr; gm = G.gm
from betacore import yukawa_beta_matrices                  # noqa: E402 (W1, read-only)

PI = math.pi; K16 = 16 * PI * PI
MR = 4.518e13; TR = math.log(MR)
G0 = (0.568090, 0.540755, 0.540755)
BV = np.array([-2.0 / 3.0, -26.0 / 3.0, -26.0 / 3.0])     # W1 convention 16pi^2 dg/dt = -b g^3, with Sigma
DB = np.array([-10.0, -15.0, -15.0])                      # class-N step
SC = json.load(open(GLM_DIR / 'glm_scales_output.json'))
MB = float(SC['S1s']['M_b']); FB = float(SC['S1s']['f'])
R_LO, R_HI = 1.357 * FB, 2.507 * FB
YT, YB, YTAU = 0.458480, 1.099884 / 174.104, 1.700188 / 174.104
KQ, KL = 1 / math.sqrt(12.0), -3 / math.sqrt(12.0)
SQ4PI = math.sqrt(4 * PI)
BAND = (0.6 * MR, 1.7 * MR)

# --------------------------------------------------------------------------------------------- Yukawa (one loop)
# 16 pi^2 beta(x_i) = x_i [ 15/4 f_i^2 + 2 y_i^2 + 15/2 s_i^2 + T_x sum_j x_j^2 - 45/4 g4^2 - 9/4 (gL^2 + gR^2) ]
A_ROW = np.array([15 / 4, 2.0, 15 / 2])                   # same row for every structure x (checked against betacore)
T_X = np.array([1 / 2, 4.0, 1.0])
E4, ELR = 45 / 4, 9 / 4


def yuk_rhs_x(Y, g2):
    """Y (3 fam, 3 structures f, y, s); g2 = (g4^2, gL^2, gR^2). Returns dY/dt."""
    loc = (Y * Y) @ A_ROW                                  # [i]
    tr = (Y * Y).sum(axis=0) * T_X                         # [x]
    gg = E4 * g2[0] + ELR * (g2[1] + g2[2])
    return Y * (loc[:, None] + tr[None, :] - gg) / K16


def check_yukawa(S, npts=12, seed=5):
    """max relative deviation of my hard-coded Yukawa beta from betacore at random points."""
    rng = np.random.default_rng(seed); worst = 0.0
    for _ in range(npts):
        g = {'4': rng.uniform(0.3, 1.5), 'L': rng.uniform(0.3, 1.5)}; g['R'] = g['L']
        fam = [{s: rng.uniform(-2, 2) for s in ('f', 'y', 's')} for _ in range(3)]
        by, res = yukawa_beta_matrices(S.M.Ya, fam, gm.fermion_C2(S.M, g))
        Y = np.array([[fam[i][s] for s in ('f', 'y', 's')] for i in range(3)])
        mine = yuk_rhs_x(Y, np.array([g['4'] ** 2, g['L'] ** 2, g['R'] ** 2])) * K16
        ref = np.array([[by[i][s] for s in ('f', 'y', 's')] for i in range(3)])
        worst = max(worst, float(np.abs(mine - ref).max() / np.abs(ref).max()))
    return worst


# --------------------------------------------------------------------------------------------- gauge (one loop)
class Gauge:
    """1/g^2(t) = 1/g0^2 + 2 b (t - t_R)/16pi^2 below M_b, with b -> b + db above M_b."""

    def __init__(self, Mb=MB, db=DB):
        self.inv0 = 1.0 / np.array(G0) ** 2
        self.tM = math.log(Mb); self.db = np.asarray(db, float)
        self.invM = self.inv0 + 2 * BV * (self.tM - TR) / K16

    def inv(self, t):
        if t <= self.tM:
            return self.inv0 + 2 * BV * (t - TR) / K16
        return self.invM + 2 * (BV + self.db) * (t - self.tM) / K16

    def g2(self, t):
        return 1.0 / self.inv(t)


# --------------------------------------------------------------------------------------------- trajectories
def traj_down_u(gauge, Y_top, tb, comp, t_end=TR, rtol=1e-12, atol=1e-14, method='DOP853'):
    """integrate the Yukawas down from tb. Composite entries comp (list of (i, j)) are carried as u = 1/x^2 (regular at
    a pole; sign kept separately); the others as x. Returns a callable Y(t) (dense) and the solution."""
    comp = list(comp)
    sign = {ij: math.copysign(1.0, Y_top[ij]) for ij in comp}

    def to_state(Y):
        z = np.array(Y, float).copy()
        for ij in comp:
            z[ij] = 1.0 / Y[ij] ** 2
        return z.ravel()

    def from_state(z):
        Y = z.reshape(3, 3).copy()
        for ij in comp:
            Y[ij] = sign[ij] / math.sqrt(max(z.reshape(3, 3)[ij], 1e-300))
        return Y

    def rhs(t, z):
        Y = from_state(z)
        dY = yuk_rhs_x(Y, gauge.g2(t))
        dz = dY.copy()
        zz = z.reshape(3, 3)
        for ij in comp:
            # du/dt = -2 u (beta_x / x); beta_x/x is finite times 1/u at most -> write directly
            dz[ij] = -2.0 * zz[ij] * (dY[ij] / Y[ij])
        return dz.ravel()
    sol = solve_ivp(rhs, (tb, t_end), to_state(Y_top), method=method, rtol=rtol, atol=atol, dense_output=True)
    return (lambda t: from_state(sol.sol(t))), sol


def traj_up_u(gauge, Y_bot, t_top, comp, rtol=1e-12, atol=1e-16, method='DOP853'):
    """integrate up from m_R with u = 1/x^2 for comp entries; returns (Y(t) callable, sol, u_top dict)."""
    comp = list(comp)
    sign = {ij: math.copysign(1.0, Y_bot[ij]) for ij in comp}

    def from_state(z):
        Y = z.reshape(3, 3).copy()
        for ij in comp:
            Y[ij] = sign[ij] / math.sqrt(max(z.reshape(3, 3)[ij], 1e-300))
        return Y

    z0 = np.array(Y_bot, float).copy()
    for ij in comp:
        z0[ij] = 1.0 / Y_bot[ij] ** 2

    def rhs(t, z):
        Y = from_state(z)
        dY = yuk_rhs_x(Y, gauge.g2(t))
        dz = dY.copy(); zz = z.reshape(3, 3)
        for ij in comp:
            dz[ij] = -2.0 * zz[ij] * (dY[ij] / Y[ij])
        return dz.ravel()

    def hit(t, z):                                     # stop if a u crosses zero (pole below t_top)
        return min(z.reshape(3, 3)[ij] for ij in comp)
    hit.terminal = True; hit.direction = -1
    sol = solve_ivp(rhs, (TR, t_top), z0.ravel(), method=method, rtol=rtol, atol=atol, dense_output=True, events=hit)
    return (lambda t: from_state(sol.sol(t))), sol


# --------------------------------------------------------------------------------------------- quartic functional
class RBeta:
    """GL-S's one-loop quartic beta functional, my vectorisation, split by term."""

    def __init__(self, S):
        self.S = S; K = S.K; self.K = K
        self.Gm = np.ascontiguousarray(S.Gm)                         # [m, k, l]
        self.G2 = self.Gm.reshape(K, K * K)
        fi = {'4': 0, 'L': 1, 'R': 2}
        self.Tk = list(S.Tm.keys()); self.Ta = np.array([S.Tm[k] for k in self.Tk])
        self.Ti = np.array([[fi[k[0]], fi[k[1]]] for k in self.Tk])
        names = list(S.names); self.names = names
        self.Fk = list(S.Fm.keys()); self.Fa = np.array([S.Fm[k] for k in self.Fk])
        self.Fidx = np.array([[names.index(s) for s in k] for k in self.Fk])
        self.Y2 = np.array([[S.Y2[(gname, s)] for s in names] for gname in S.groups])
        self.C2 = np.array([[S.C2[(gname, f)] for f in ('4', 'L', 'R')] for gname in S.groups])
        self.deg = np.asarray(S.deg, float)

    def terms(self, c, g2, Y):
        """the four terms of 16pi^2 dc/dt (each a K-vector) at couplings c, gauge g2 (3), Yukawas Y (3, 3)."""
        tS = 0.5 * (self.G2 @ np.outer(c, c).ravel())
        tG = 1.5 * (g2[self.Ti[:, 0]] * g2[self.Ti[:, 1]]) @ self.Ta
        wF = np.prod(Y[:, self.Fidx], axis=2).sum(axis=0)
        tF = -(wF @ self.Fa)
        gam = self.Y2 @ (Y ** 2).sum(axis=0) - 3.0 * (self.C2 @ g2)
        tA = (self.deg @ gam) * c
        return tS, tG, tF, tA

    def beta(self, c, g2, Y):
        tS, tG, tF, tA = self.terms(c, g2, Y)
        return (tS + tG + tF + tA) / K16

    def jac(self, c, g2, Y):
        gam = self.Y2 @ (Y ** 2).sum(axis=0) - 3.0 * (self.C2 @ g2)
        J = 0.5 * (np.einsum('mkl,l->mk', self.Gm, c) + np.einsum('mkl,k->ml', self.Gm, c))
        J += np.diag(self.deg @ gam)
        return J / K16


def engine():
    S = G.GLM('sigma')
    probes = dict(S.sp); probes.update(gr.sigma_starts(S))
    names = list(probes)
    PI_ = np.array([S.M.B.val(v / np.linalg.norm(v)) for v in probes.values()])
    return S, names, PI_, probes


def pack_v(g2, Y):
    return np.concatenate([np.sqrt(g2), Y.ravel()])
