"""Test GL-Z machinery (library; no decisive output of its own).

GL-Z: the compositeness (Bardeen-Hill-Lindner) start. Composite couplings are strong at Lambda_b (F_UV), the quartic
starts at B1's strong limit lambda_N c_N at Lambda_b, elementary couplings are fixed at m_R. Every Lambda_b has its own
Yukawa trajectory.

Engine (imported read-only, sys.dont_write_bytecode; nothing is written outside glz/):
  - GL-M's glm_rg.GLM (../glm/): GL-S's model with Sigma inside the norm (83-element PQ-neutral basis, gls_fit_sigma.npz),
    cw_AB, MWR_at, the boost-step constants (C_CLASSN, T_IDX), W6's strong range (W6F) and the comparison words
    (compare); it imports GL-S's gls_rg / gls_model and W1's betacore / fastv2 / w1_rg read-only.
Copied here (not imported; glw_lib imports the record's pt_engine, which edits sys.path):
  - GL-W's FastBeta (glw/glw_lib.py): the vectorised one-loop quartic beta function (= GLS.beta_c; control K2);
  - GL-W's light-doublet pieces (doublet_sector, doublet_setup, heavy_M2, match, two_field) for K, B, Lam_h
    (information only).
New here:
  - FastYuk: W1's general one-loop Yukawa beta (betacore.yukawa_beta_matrices) projected on f, y, s, written as its
    exact polynomial  16pi^2 beta(x_i) = x_i [ sum_t A[x,t] x_{i,t}^2 + T[x] sum_j x_{j,x}^2 - sum_k E[x,k] g_k^2 ]
    (coefficients extracted from betacore by least squares; checked at random points: control K1);
  - Gauge1L: the exact one-loop gauge solution in W1's convention (16 pi^2 dg/dt = -b g^3) with GL-M's step
    Delta b = c T switched on at M_b (control K3 against GLM.run_up_thr);
  - boundary-value Yukawa trajectories (shooting downwards from Lambda_b in the unknown elementary values there);
  - the GW point on such a trajectory: W1's convention (method 1, D5 zero above m_R, B > 0), method 2 at 2 mu*, and the
    extended convention (method 2 at m_R where W1's convention has no value);
  - the window finder in Lambda_b; the top-Yukawa reach of a unit light-Higgs composition."""
import sys, math, json, pathlib, hashlib, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root

HERE = pathlib.Path(__file__).resolve().parent
GLMECH = HERE.parent                                      # N/gl_mechanisms_2026-11-06
WORK = GLMECH / 'working'
PROTO = WORK / 'GLZ_PROTOCOL.txt'
WITNESS = WORK / 'GLZ_FREEZE_WITNESS.txt'
MARKER = b'----- marker: everything above this line is frozen -----'
GLM_DIR = GLMECH / 'glm'
if str(GLM_DIR) not in sys.path:
    sys.path.insert(0, str(GLM_DIR))
import glm_rg as G                                        # noqa: E402  (GL-M, read-only)
gr = G.gr; gm = G.gm                                      # GL-S (read-only)
from betacore import yukawa_beta_matrices                 # noqa: E402  (W1, read-only)

PI = math.pi; K16 = 16 * PI * PI
MR = gr.MR; TR = math.log(MR); G0 = dict(gr.G0); BAND = gr.BAND
YT, YB, YTAU = gr.YT, gr.YB, gr.YTAU
KQ, KL = gr.KQ, gr.KL
SQ4PI = math.sqrt(4 * PI)
MPL_RED = 2.4e18                                          # the brief's reduced Planck mass (scan top)
SC = json.load(open(GLM_DIR / 'glm_scales_output.json'))
MB_PA = float(SC['S1s']['M_b']); FB_PA = float(SC['S1s']['f'])   # P_A (GL-M S1s): M_b = 1.003331e15, f_b = 2.459737e15
R_PA = (G.W6F['full'] * FB_PA, G.W6F['gold'] * FB_PA)            # [3.3379e15, 6.1666e15]
RS_PA = (G.W6F['full_soft'] * FB_PA, G.W6F['gold_soft'] * FB_PA)
DB_CLASSN = G.C_CLASSN * G.T_IDX                                 # (-10, -15, -15)


# ----------------------------------------------------------------------------------------------- freeze
def protocol_hash():
    b = PROTO.read_bytes()
    return hashlib.sha256(b[:b.index(MARKER) + len(MARKER)]).hexdigest()


def assert_frozen():
    """every decisive script calls this first: the protocol prefix must match the hash recorded in the witness."""
    h = protocol_hash()
    w = WITNESS.read_text(encoding='utf-8')
    assert h in w, 'GLZ protocol prefix does not match the freeze witness'
    return h


# ----------------------------------------------------------------------------------------------- fits (GL-S)
def fit_by_label(label):
    """'F:0.5', 'F:0.7', 'F:0.8', "F':0.5" -> GL-S's fit dict (y, s at m_R on family 3)."""
    fam, x = label.split(':')
    return gr.fit_F(float(x)) if fam == 'F' else gr.fit_Fp(float(x))


# ----------------------------------------------------------------------------------------------- model
class Engine:
    """one GL-S/GL-M model per process (GLM('sigma')) with the vectorised beta functions."""

    def __init__(self):
        t0 = time.time()
        self.S = G.GLM('sigma')
        S = self.S
        self.names = list(S.names)                         # ['f', 'y', 's']
        assert self.names == ['f', 'y', 's'], self.names
        self.ns = len(self.names)
        self.FB = FastBeta(S)
        self.FY = FastYuk(S)
        self.bv = np.array(S.bv, float)                    # (-2/3, -26/3, -26/3)
        # probe directions (W1's 11 special starts and GL-S's 9 Sigma starts): V_4(probe; c) = c . I(probe)
        pr = dict(S.sp); pr.update(gr.sigma_starts(S))
        self.probe_names = list(pr)
        self.probe_I = np.array([S.M.B.val(v / np.linalg.norm(v)) for v in pr.values()])
        self.build_time = time.time() - t0

    # packing of the up-run state, as GLS.run_up: [g4, gL, gR] + [fam[i][s] for i in 0..2 for s in names]
    def unpack(self, v):
        g = {'4': float(v[0]), 'L': float(v[1]), 'R': float(v[2])}
        fam = [{s: float(v[3 + self.ns * i + j]) for j, s in enumerate(self.names)} for i in range(3)]
        return g, fam


class FastBeta:
    """GL-W's FastBeta (glw/glw_lib.py), copied: GL-S's GLS.beta_c, vectorised, on the raw state vector
    v = [g4, gL, gR, fam_0[f,y,s], fam_1[...], fam_2[...]]:
    16pi^2 dc/dt = 1/2 Gm(c,c) + 3/2 sum g^2 g^2 T - sum_fam prod(y) F + (deg . gamma) c, gamma = Y2 - 3 C2."""

    def __init__(self, S):
        K = S.K; self.K = K
        self.G2 = np.ascontiguousarray(S.Gm.reshape(K * K, K))
        fi = {'4': 0, 'L': 1, 'R': 2}
        self.Tkeys = list(S.Tm.keys())
        self.Tarr = np.array([S.Tm[k] for k in self.Tkeys])
        self.Ti1 = np.array([fi[k[0]] for k in self.Tkeys]); self.Ti2 = np.array([fi[k[1]] for k in self.Tkeys])
        self.names = list(S.names); ns = len(self.names); self.ns = ns
        self.Fkeys = list(S.Fm.keys())
        self.Farr = np.array([S.Fm[k] for k in self.Fkeys])
        assert len(set(len(k) for k in self.Fkeys)) == 1
        self.Fidx = np.array([[self.names.index(s) for s in k] for k in self.Fkeys])
        groups = S.groups
        self.Y2m = np.array([[S.Y2[(gname, s)] for s in self.names] for gname in groups])
        self.C2m = np.array([[S.C2[(gname, f)] for f in ('4', 'L', 'R')] for gname in groups])
        self.deg = np.asarray(S.deg, float)

    def beta(self, c, v):
        K = self.K
        g2 = v[:3] ** 2
        Y = v[3:3 + 3 * self.ns].reshape(3, self.ns)
        bt = 0.5 * ((self.G2 @ c).reshape(K, K) @ c)
        bt += (1.5 * g2[self.Ti1] * g2[self.Ti2]) @ self.Tarr
        wF = np.prod(Y[:, self.Fidx], axis=2).sum(axis=0)
        bt -= wF @ self.Farr
        gam = self.Y2m @ (Y ** 2).sum(axis=0) - 3.0 * (self.C2m @ g2)
        bt += (self.deg @ gam) * c
        return bt / K16


class FastYuk:
    """the exact polynomial form of W1's one-loop Yukawa beta function projected on the structures f, y, s
    (betacore.yukawa_beta_matrices with GL-S's model matrices and gm.fermion_C2):
        16pi^2 beta(x_i) = x_i [ sum_t A[x,t] x_{i,t}^2 + T[x] sum_j x_{j,x}^2 - sum_k E[x,k] g_k^2 ].
    The coefficients are fitted by least squares on random points (seed 11) and checked elsewhere (control K1)."""

    def __init__(self, S, npts=24, seed=11):
        self.S = S
        names = list(S.names); self.names = names; ns = len(names)
        rng = np.random.default_rng(seed)
        rows = {x: [] for x in names}; rhs = {x: [] for x in names}
        self.fit_resid_betacore = 0.0
        for _ in range(npts):
            g = {'4': rng.uniform(0.3, 1.2), 'L': rng.uniform(0.3, 1.2)}; g['R'] = g['L']
            fam = [{s: rng.uniform(-1.5, 1.5) for s in names} for _ in range(3)]
            by, res = yukawa_beta_matrices(S.M.Ya, fam, gm.fermion_C2(S.M, g))
            self.fit_resid_betacore = max(self.fit_resid_betacore, res)
            for i in range(3):
                for x in names:
                    xi = fam[i][x]
                    row = [xi * fam[i][t] ** 2 for t in names] + [xi * sum(fam[j][x] ** 2 for j in range(3))] + \
                          [-xi * g['4'] ** 2, -xi * (g['L'] ** 2 + g['R'] ** 2) / 2]
                    rows[x].append(row); rhs[x].append(by[i][x])
        self.A = np.zeros((ns, ns)); self.T = np.zeros(ns); self.E = np.zeros((ns, 2)); self.lsq_resid = {}
        for a, x in enumerate(names):
            M = np.array(rows[x]); b = np.array(rhs[x])
            sol, *_ = np.linalg.lstsq(M, b, rcond=None)
            self.A[a] = sol[:ns]; self.T[a] = sol[ns]; self.E[a] = sol[ns + 1:]
            self.lsq_resid[x] = float(np.abs(M @ sol - b).max() / max(np.abs(b).max(), 1e-300))

    def beta(self, Y, g2):
        """Y: (3 families, 3 structures) array; g2: (g4^2, gL^2, gR^2). Returns d Y/dt (one loop, already / 16 pi^2)."""
        Y2 = Y * Y
        loc = Y2 @ self.A.T                                   # [i, x] = sum_t A[x,t] Y_{i,t}^2
        tr = Y2.sum(axis=0) * self.T                          # [x] = T[x] sum_j Y_{j,x}^2
        gg = self.E[:, 0] * g2[0] + self.E[:, 1] * 0.5 * (g2[1] + g2[2])
        return Y * (loc + tr[None, :] - gg[None, :]) / K16

    def beta_dicts(self, g, fam):
        Y = np.array([[cp[s] for s in self.names] for cp in fam])
        dY = self.beta(Y, np.array([g['4'] ** 2, g['L'] ** 2, g['R'] ** 2]))
        return [{s: float(dY[i, j]) * K16 for j, s in enumerate(self.names)} for i in range(3)]


class Gauge1L:
    """exact one-loop gauge running from m_R in W1's convention, 1/g^2(t) = 1/g0^2 + 2 b (t - t0)/16pi^2, with a step
    b -> b + db at t_M = ln M_b (GL-M's run_up_thr with loops=1)."""

    def __init__(self, bv, Mb=MB_PA, db=DB_CLASSN, g0=None, mR=MR):
        g0 = g0 or G0
        self.t0 = math.log(mR); self.bv = np.asarray(bv, float)
        self.db = np.zeros(3) if db is None else np.asarray(db, float)
        self.inv0 = np.array([1 / g0['4'] ** 2, 1 / g0['L'] ** 2, 1 / g0['R'] ** 2])
        self.tM = math.log(Mb) if Mb is not None else float('inf')
        self.invM = self.inv0 + 2 * self.bv * (self.tM - self.t0) / K16 if Mb is not None else None

    def inv(self, t):
        if t <= self.tM:
            return self.inv0 + 2 * self.bv * (t - self.t0) / K16
        return self.invM + 2 * (self.bv + self.db) * (t - self.tM) / K16

    def g(self, t):
        iv = self.inv(t)
        if np.any(iv <= 0):
            raise ValueError(f'gauge Landau pole below t = {t}')
        return 1.0 / np.sqrt(iv)


# ----------------------------------------------------------------------------------------------- trajectories
class Traj:
    """a Yukawa + gauge trajectory on [ln m_R, ln Lambda_b], used where GL-M uses its up-run (sol(t) -> raw vector)."""

    def __init__(self, eng, gauge, ysol, tb, meta):
        self.eng = eng; self.gauge = gauge; self.ysol = ysol; self.t_top = tb; self.t_bot = TR; self.meta = meta

    def sol(self, t):
        return np.concatenate([self.gauge.g(t), self.ysol.sol(t)])

    def Y(self, t):
        return self.ysol.sol(t).reshape(3, 3)


def _yuk_rhs(eng, gauge):
    FY = eng.FY

    def rhs(t, y):
        g2 = 1.0 / gauge.inv(t)
        return FY.beta(y.reshape(3, 3), g2).ravel()
    return rhs


def run_down_yuk(eng, gauge, Y_top, tb, t_end=TR, dense=True):
    """integrate the Yukawas down from tb (values Y_top, (3, 3)) to t_end with DOP853 (rtol 1e-12)."""
    return solve_ivp(_yuk_rhs(eng, gauge), (tb, t_end), np.asarray(Y_top, float).ravel(), method='DOP853',
                     rtol=1e-12, atol=1e-14, dense_output=dense)


def run_up_yuk(eng, gauge, Y_bot, t_end, t0=TR, cap=None):
    """integrate the Yukawas up from m_R (values Y_bot); stops where max |Y| reaches cap (if given)."""
    ev = None
    if cap is not None:
        def ev(t, y):
            return cap - np.abs(y).max()
        ev.terminal = True
    return solve_ivp(_yuk_rhs(eng, gauge), (t0, t_end), np.asarray(Y_bot, float).ravel(), method='DOP853',
                     rtol=1e-12, atol=1e-14, dense_output=True, events=ev)


PATTERN_FAMS = {'D': (0, 1, 2), 'S': (2,)}


def start_bc(variant, pattern, F_UV, fit=None, zf_sign_s=-1.0, ratios=(1.0, 1.0, 1.0)):
    """the boundary data of a start. Returns (Y_top_known (3,3) with NaN for unknowns at Lambda_b,
    targets dict {(i, j): value at m_R}). Structure index j: 0 f, 1 y, 2 s; family index i: 0, 1, 2.
    Z-A: f strong at Lambda_b on the pattern's families (D: all three; S: family 3), y_3 and s_3 = the fit's values at
         m_R (unknown at Lambda_b); everything else zero.
    Z-F: f_3, y_3, s_3 strong at Lambda_b (rank one; s with the fits' sign convention), everything else zero.
    ratios: multiplies (f_3, y_3, s_3) at Lambda_b in Z-F (ratio-independence reading)."""
    Yt = np.zeros((3, 3)); tg = {}
    if variant == 'ZA':
        for i in PATTERN_FAMS[pattern]:
            Yt[i, 0] = F_UV
        Yt[2, 1] = np.nan; Yt[2, 2] = np.nan
        tg[(2, 1)] = fit['y']; tg[(2, 2)] = fit['s']
    elif variant == 'ZF':
        assert pattern == 'S'
        Yt[2, 0] = F_UV * ratios[0]; Yt[2, 1] = F_UV * ratios[1]; Yt[2, 2] = zf_sign_s * F_UV * ratios[2]
    else:
        raise ValueError(variant)
    return Yt, tg


def solve_traj(eng, gauge, Lb, variant, pattern, F_UV, fit=None, guess=None, ratios=(1.0, 1.0, 1.0), tol=1e-12,
               maxfev=200, Y_top_override=None, fmax_fix=None):
    """the boundary-value trajectory for one start at one Lambda_b.
    Z-A: unknowns u = (ln y_3(Lambda_b), ln |s_3(Lambda_b)|); residual (ln y_3(m_R) - ln y_fit, ln |s_3(m_R)| - ln |s_fit|);
    MINPACK hybrid (scipy root 'hybr', xtol tol) from the guess (default: the fit's values + 1 in ln).
    Z-F: no unknowns (everything at Lambda_b).
    FIX (controls only): GL-M's setting, every Yukawa at m_R (f = fmax_fix x pattern, y, s from the fit), run up.
    Y_top_override (controls only): Z-A with the known Lambda_b values taken from this (3, 3) array (NaN = unknown).
    Returns (Traj or None, info)."""
    tb = math.log(Lb)
    if variant == 'FIX':
        Yb = np.zeros((3, 3))
        for i in range(3):
            Yb[i, 0] = fmax_fix * gr.PATS[pattern][i]
        Yb[2, 1] = fit['y']; Yb[2, 2] = fit['s']
        sol = run_up_yuk(eng, gauge, Yb, tb)
        info = dict(variant='FIX', pattern=pattern, fmax=fmax_fix, Lb=Lb, ok=bool(sol.status == 0))
        return (Traj(eng, gauge, sol, tb, info) if sol.status == 0 else None), info
    if Y_top_override is not None:
        Yt = np.array(Y_top_override, float); tg = {(2, 1): fit['y'], (2, 2): fit['s']}
    else:
        Yt, tg = start_bc(variant, pattern, F_UV, fit, ratios=ratios)
    info = dict(variant=variant, pattern=pattern, F_UV=F_UV, Lb=Lb)
    if variant == 'ZF':
        sol = run_down_yuk(eng, gauge, Yt, tb)
        ok = sol.status == 0
        info.update(shoot='none', ok=bool(ok))
        if not ok:
            return None, info
        return Traj(eng, gauge, sol, tb, info), info
    # Z-A: shooting in (ln y, ln|s|) at Lambda_b
    sy, ss = math.copysign(1.0, tg[(2, 1)]), math.copysign(1.0, tg[(2, 2)])
    tgt = np.array([math.log(abs(tg[(2, 1)])), math.log(abs(tg[(2, 2)]))])
    nfev = [0]

    def make_top(u):
        Y = Yt.copy(); Y[2, 1] = sy * math.exp(u[0]); Y[2, 2] = ss * math.exp(u[1])
        return Y

    def resid(u):
        nfev[0] += 1
        if np.any(np.abs(u) > 60):
            return np.array([1e3, 1e3])
        s = run_down_yuk(eng, gauge, make_top(u), tb, dense=False)
        if s.status != 0 or not np.all(np.isfinite(s.y[:, -1])):
            return np.array([1e3, 1e3])
        Yb = s.y[:, -1].reshape(3, 3)
        return np.array([math.log(abs(Yb[2, 1])), math.log(abs(Yb[2, 2]))]) - tgt
    u0 = np.asarray(guess, float) if guess is not None else tgt + 1.0
    r = root(resid, u0, method='hybr', options=dict(xtol=tol, maxfev=maxfev))
    res = resid(r.x)
    ok = bool(np.max(np.abs(res)) < 1e-9)
    info.update(shoot='hybr', ok=ok, nfev=nfev[0], resid=float(np.max(np.abs(res))), u=[float(x) for x in r.x],
                message=str(r.message))
    if not ok:
        return None, info
    sol = run_down_yuk(eng, gauge, make_top(r.x), tb)
    return Traj(eng, gauge, sol, tb, info), info


def traj_diagnostics(traj, composite):
    """values at m_R; the scale Lambda_f where the largest composite coupling falls to sqrt(4 pi) going down; the largest
    |y_3|, |s_3| (and every coupling) on [m_R, Lambda_f]; gauge couplings at Lambda_b."""
    tb = traj.t_top
    Ym = traj.Y(TR)
    ci = [(i, j) for (i, j) in composite]

    def cmax(t):
        Y = traj.Y(t)
        return max(abs(Y[i, j]) for (i, j) in ci)
    if cmax(tb) <= SQ4PI:
        tf = tb
    else:
        tf = brentq(lambda t: cmax(t) - SQ4PI, TR, tb, xtol=1e-12) if cmax(TR) < SQ4PI else TR
    ts = np.linspace(TR, tf, 400)
    Ys = np.array([np.abs(traj.Y(t)) for t in ts])
    out = dict(f_mR=[float(Ym[i, 0]) for i in range(3)], y3_mR=float(Ym[2, 1]), s3_mR=float(Ym[2, 2]),
               Y_top=[[float(x) for x in row] for row in traj.Y(tb)], Lambda_f=math.exp(tf),
               max_y3_below_Lf=float(Ys[:, 2, 1].max()), max_s3_below_Lf=float(Ys[:, 2, 2].max()),
               g_top=[float(x) for x in traj.gauge.g(tb)])
    return out


# ----------------------------------------------------------------------------------------------- GW point
RUNAWAY_CAP = 1.0e9
RUNAWAY_STEP = 1.0e8


def down(eng, traj, lN, Lb, nsave=200):
    """GL-S's run_down settings (RK45, rtol 1e-9, atol 1e-13, 200 save points) with FastBeta, from lambda_N c_N.
    A terminal event stops the run if any quartic coefficient reaches |c_k| = 1e9 (a one-loop runaway: the start's
    largest coefficient is max |lambda_N c_N| = 2 lambda_N <= 2e7 for lambda_N <= 1e7)."""
    S = eng.S; FB = eng.FB
    c0 = lN * S.cN
    ts = np.linspace(math.log(Lb), TR, nsave)

    last = None
    for cap in (RUNAWAY_CAP, 0.999 * RUNAWAY_CAP, 1.001 * RUNAWAY_CAP):
        def ev(t, c, cap=cap):
            return cap - np.abs(c).max()
        ev.terminal = True
        try:
            return solve_ivp(lambda t, c: FB.beta(c, traj.sol(t)), (math.log(Lb), TR), c0, method='RK45', rtol=1e-9,
                             atol=1e-13, t_eval=ts, dense_output=True, events=ev)
        except ValueError as e:      # protocol D4: the event fell on a step boundary (repeated time in the dense output)
            last = e
    raise last


def probe_scan(eng, sd):
    """V_4 along the probe directions over the saved down-run: the first saved scale (going down) at which some probe
    other than D5_R / D5_L is negative, and the probes' values at the last saved point."""
    vals = sd.y.T @ eng.probe_I.T                      # [k, probe]
    first = None
    for k in range(vals.shape[0]):
        neg = [eng.probe_names[j] for j in range(vals.shape[1]) if vals[k, j] < -1e-9 and
               eng.probe_names[j] not in ('D5_R', 'D5_L')]
        if neg:
            first = dict(mu=math.exp(sd.t[k]), probes=neg)
            break
    last = {eng.probe_names[j]: float(vals[-1, j]) for j in range(vals.shape[1])}
    return first, last


def gw_point(eng, traj, Lb, lN, want=False):
    """W1's convention (method 1): first zero of lambda_D5 going down from Lambda_b (above m_R), B > 0,
    v = mu* exp(-A/2B - 1/4), M_WR from the vector mass matrix; method 2 at 2 mu* (as GLM.point);
    extended convention (GL-W): where W1's convention has no value, method 2 at m_R:
    v = m_R exp(-(lambda + A)/2B - 1/4) with all couplings at m_R (needs B(m_R) > 0)."""
    S = eng.S
    sd = down(eng, traj, lN, Lb)
    first_step_stop = False
    if isinstance(sd.y, list) or np.asarray(sd.y).size == 0:
        # no save point was recorded: the run stopped within its first step (a stop before m_R, protocol P4);
        # bug fix of 7 Nov 08:37Z (glz_run REF worker 0 crashed here); the start itself is the only saved point
        first_step_stop = True
        sd.t = np.array([math.log(Lb)]); sd.y = (lN * S.cN)[:, None].copy()
    vals = sd.y.T @ S.vD5
    reached = bool(sd.status == 0 and abs(sd.t[-1] - TR) < 1e-9)
    event = bool(sd.status == 1 and len(sd.t_events[0]) > 0)
    if event:
        t_stop = float(sd.t_events[0][0]); c_stop = sd.y_events[0][0]
    elif not reached and sd.sol is not None and not first_step_stop:
        t_stop = float(min(sd.sol.ts[0], sd.sol.ts[-1])); c_stop = sd.sol(t_stop)     # the last successful step
    else:
        t_stop = float(sd.t[-1]); c_stop = sd.y[:, -1]
    runaway = bool(event or (not reached and np.abs(c_stop).max() >= RUNAWAY_STEP))
    first_probe, last_probe = probe_scan(eng, sd)
    out = dict(Lb=Lb, lN=lN, lam_end=float(vals[-1]), lam_min=float(vals.min()),
               monotone=bool(np.all(np.diff(vals) <= 1e-12 * max(1.0, abs(vals).max()))), down_ok=reached,
               runaway=runaway, runaway_by=('event' if event else ('step' if runaway else None)),
               solver_status=int(sd.status), mu_stop=math.exp(t_stop), first_neg_probe=first_probe,
               probes_end=last_probe, first_step_stop=first_step_stop)
    if not reached:
        idx = np.argsort(c_stop)[:3]
        out['mu_runaway'] = math.exp(t_stop)
        out['stop_elements'] = [(int(i), float(c_stop[i])) for i in idx]
        out['stop_maxabs'] = float(np.abs(c_stop).max())
    neg = np.where(vals <= 0)[0]
    out['cross'] = bool(len(neg))
    out['w1'] = False
    if len(neg):
        k = neg[0]; ts = sd.t
        tstar = ts[0] if k == 0 else brentq(lambda t: sd.sol(t) @ S.vD5, ts[k], ts[k - 1], xtol=1e-12)
        cs = sd.sol(tstar); g, fam = eng.unpack(traj.sol(tstar))
        A, B, parts = S.cw_AB(cs, g, fam)
        out.update(mustar=math.exp(tstar), A=float(A), B=float(B), Bparts={k_: float(v) for k_, v in parts.items()})
        pv = eng.probe_I @ cs
        nd = [j for j, nm in enumerate(eng.probe_names) if nm not in ('D5_R', 'D5_L')]
        jmin = min(nd, key=lambda j: pv[j])
        out['probe_min_at_mustar'] = (eng.probe_names[jmin], float(pv[jmin]))
        if want:
            out['_cs'] = cs; out['_g'] = g; out['_fam'] = fam; out['_tstar'] = tstar
        if B > 0:
            v = math.exp(tstar - A / (2 * B) - 0.25)
            out.update(w1=True, v=v, MWR=S.MWR_at(v, g))
            tmu = min(max(tstar + math.log(2.0), TR), math.log(Lb))
            c2 = sd.sol(tmu); g2, fam2 = eng.unpack(traj.sol(tmu)); lam2 = float(c2 @ S.vD5)
            A2, B2, _ = S.cw_AB(c2, g2, fam2)
            if B2 > 0:
                phi = math.exp(tmu - (lam2 + A2) / (2 * B2) - 0.25)
                out['MWR_2mu'] = S.MWR_at(phi, g2)
    if not out['w1'] and reached:
        cm = sd.y[:, -1]; g, fam = eng.unpack(traj.sol(TR)); lam = float(cm @ S.vD5)
        A, B, parts = S.cw_AB(cm, g, fam)
        out.update(A_mR=float(A), B_mR=float(B), Bparts_mR={k_: float(v) for k_, v in parts.items()})
        if B > 0:
            v = MR * math.exp(-(lam + A) / (2 * B) - 0.25)
            out.update(v_ext=v, MWR_ext=S.MWR_at(v, g))
    if want:
        out['_sd'] = sd
    return out


def m_conv(p, conv):
    """M_WR of a point in a convention: 'W1' (method 1 only), 'ext' (method 1, else method 2 at m_R), '2mu'."""
    if conv == 'W1':
        return p.get('MWR') if p['w1'] else None
    if conv == '2mu':
        return p.get('MWR_2mu') if p['w1'] else None
    return p.get('MWR') if p['w1'] else p.get('MWR_ext')


# ----------------------------------------------------------------------------------------------- windows
class Evaluator:
    """memoised point evaluation for one start: Lambda_b -> (trajectory diagnostics, GW point)."""

    def __init__(self, eng, gauge, variant, pattern, fit, F_UV, lN, ratios=(1.0, 1.0, 1.0), fmax_fix=None):
        self.eng = eng; self.gauge = gauge; self.variant = variant; self.pattern = pattern; self.fit = fit
        self.F_UV = F_UV; self.lN = lN; self.ratios = ratios; self.fmax_fix = fmax_fix
        self.cache = {}; self.last_u = None
        if variant in ('ZA', 'FIX'):
            self.composite = [(i, 0) for i in PATTERN_FAMS[pattern]]
        else:
            self.composite = [(2, 0), (2, 1), (2, 2)]

    def __call__(self, lnL):
        key = round(lnL, 10)
        if key in self.cache:
            return self.cache[key]
        Lb = math.exp(lnL); t0 = time.time()
        traj, info = solve_traj(self.eng, self.gauge, Lb, self.variant, self.pattern, self.F_UV, self.fit,
                                guess=self.last_u, ratios=self.ratios, fmax_fix=self.fmax_fix)
        if traj is None and self.last_u is not None and self.variant == 'ZA':
            traj, info = solve_traj(self.eng, self.gauge, Lb, self.variant, self.pattern, self.F_UV, self.fit,
                                    ratios=self.ratios)
        rec = dict(Lb=Lb, traj_ok=traj is not None, shoot=info)
        if traj is not None:
            if info.get('u') is not None:
                self.last_u = info['u']
            rec['diag'] = traj_diagnostics(traj, self.composite)
            rec['consistent'] = bool(rec['diag']['max_y3_below_Lf'] < SQ4PI and rec['diag']['max_s3_below_Lf'] < SQ4PI)
            p = gw_point(self.eng, traj, Lb, self.lN)
            rec['gw'] = p
        rec['sec'] = round(time.time() - t0, 2)
        self.cache[key] = rec
        return rec


def _M(rec, conv):
    if not rec['traj_ok']:
        return None
    return m_conv(rec['gw'], conv)


def find_windows(ev, lo=1.0e14, hi=MPL_RED, ngrid=41, conv='W1', xtol=1e-5, grid_recs=None, refine='all'):
    """Lambda_b windows with M_WR(conv) in BAND, every Lambda_b with its own trajectory.
    Coarse grid in ln Lambda_b; each maximal run of grid points where M(conv) is defined is refined at both ends by
    bisection of the 'defined' status (to xtol in ln Lambda_b); inside a run, band edges are found by brentq on
    ln M - ln(edge) between neighbours (and between a run end and its neighbour). Returns the grid records and a list
    of windows [L_lo, L_hi] with what bounds each edge ('band 0.6', 'band 1.7', 'defined edge', 'grid end')."""
    xs = list(np.linspace(math.log(lo), math.log(hi), ngrid))
    recs = grid_recs if grid_recs is not None else [ev(x) for x in xs]
    lnb = (math.log(BAND[0]), math.log(BAND[1]))

    def Mx(x):
        return _M(ev(x), conv)

    def defined(x):
        return Mx(x) is not None

    def bisect_status(a, b):
        """a defined, b not (or the reverse): the boundary to xtol; returns the defined-side end."""
        da = defined(a)
        for _ in range(80):
            if abs(b - a) < xtol:
                break
            m = 0.5 * (a + b)
            if defined(m) == da:
                a = m
            else:
                b = m
        return a
    dflags = [_M(r, conv) is not None for r in recs]
    runs = []; i = 0
    while i < len(xs):
        if dflags[i]:
            j = i
            while j + 1 < len(xs) and dflags[j + 1]:
                j += 1
            # refine='needed' (protocol D1, LAD and RD only): bisect a run end only where the band can reach it
            if refine == 'needed_b':          # protocol D1b (from 10:09Z): both bounds
                need_lo = BAND[0] <= Mx(xs[i]) <= 1.5 * BAND[1]
                need_hi = BAND[0] / 1.5 <= Mx(xs[j]) <= BAND[1]
            else:                             # 'all' (frozen) or 'needed' (D1)
                need_lo = refine == 'all' or Mx(xs[i]) <= 1.5 * BAND[1]
                need_hi = refine == 'all' or Mx(xs[j]) >= BAND[0] / 1.5
            a = bisect_status(xs[i], xs[i - 1]) if (i > 0 and need_lo) else xs[i]
            b = bisect_status(xs[j], xs[j + 1]) if (j + 1 < len(xs) and need_hi) else xs[j]
            runs.append((a, b, i, j)); i = j + 1
        else:
            i += 1
    windows = []
    for (a, b, i, j) in runs:
        pts = [a] + [x for x in xs[i:j + 1] if a < x < b] + [b]
        pts = sorted(set(pts))
        lm = [math.log(Mx(x)) for x in pts]

        def inband(v):
            return lnb[0] <= v <= lnb[1]
        # edges: band crossings between consecutive pts
        edges = []
        for (x0, m0), (x1, m1) in zip(zip(pts, lm), zip(pts[1:], lm[1:])):
            for k_, e in enumerate(lnb):
                if (m0 - e) * (m1 - e) < 0:
                    xr = brentq(lambda x: math.log(Mx(x)) - e, x0, x1, xtol=xtol)
                    edges.append((xr, 'band 0.6' if k_ == 0 else 'band 1.7'))
        edges.sort()
        # walk the run and collect in-band intervals
        cur = None
        if inband(lm[0]):
            cur = [pts[0], 'defined edge' if i > 0 else 'grid end']
        for xr, nm in edges:
            if cur is None:
                cur = [xr, nm]
            else:
                windows.append(dict(L_lo=math.exp(cur[0]), L_hi=math.exp(xr), lo_by=cur[1], hi_by=nm))
                cur = None
        if cur is not None:
            windows.append(dict(L_lo=math.exp(cur[0]), L_hi=math.exp(pts[-1]), lo_by=cur[1],
                                hi_by='defined edge' if j + 1 < len(xs) else 'grid end'))
    return dict(conv=conv, grid=[(r['Lb'], _M(r, conv)) for r in recs], runs=[(math.exp(a), math.exp(b)) for a, b, _, _
                                                                              in runs], windows=windows), recs


# ----------------------------------------------------------------------------------------------- the top Yukawa reach
def top_reach(y, s, yt=YT, yb=YB, ytau=YTAU):
    """unit light-Higgs compositions h = cos b h_u + sin b h_d, h_u = cos th_u phi_u + sin th_u sigma_u,
    h_d = cos th_d phi_d + sin th_d sigma_d (GL-S's model: y_t = cos b (y cos th_u + kq s sin th_u),
    y_b = sin b (y cos th_d + kq s sin th_d), y_tau = sin b (y cos th_d + kl s sin th_d)).
    Returns y_t^max = sqrt(y^2 + kq^2 s^2) (any unit composition), and the exact three-Yukawa solution: th_d from
    y_b/y_tau, sin b from y_b, then whether cos b sqrt(y^2 + kq^2 s^2) >= y_t (TOP-ALLOWED) and th_u if so."""
    ytmax = math.hypot(y, KQ * s)
    rho = yb / ytau
    out = dict(yt_max=ytmax, yt_needed=yt)
    if abs(s) < 1e-300:
        out.update(exact=False, reason='s = 0: y_b = y_tau forced')
        return out
    th = math.atan2(-y * (1 - rho), s * (KQ - rho * KL))
    a = y * math.cos(th) + KQ * s * math.sin(th)
    if a < 0:
        th += PI; a = -a
    sb = yb / a
    out.update(th_d=th, sin_b=sb)
    if sb > 1:
        out.update(exact=False, reason='sin b > 1')
        return out
    cb = math.sqrt(1 - sb * sb)
    reach = cb * ytmax
    out.update(cos_b=cb, yt_reach_exact=reach, exact=bool(reach >= yt))
    if reach >= yt:
        # y cos th_u + kq s sin th_u = yt/cb: amplitude ytmax, phase
        phase = math.atan2(KQ * s, y)
        out['th_u'] = phase + math.acos((yt / cb) / ytmax)
    chk_b = sb * (y * math.cos(th) + KQ * s * math.sin(th)); chk_tau = sb * (y * math.cos(th) + KL * s * math.sin(th))
    out['fit_residual_b_tau'] = max(abs(chk_b - yb), abs(chk_tau - ytau))
    return out


def top_coupling_from_model(eng, h_unit, y, s):
    """control: the top Yukawa of a unit neutral composition h (real 248-vector) from GL-S's Dirac mass matrices,
    per unit complex vev: the singular value of the u-quark block of M_y + M_s at phi = sqrt2 h (|z| = 1)."""
    M = eng.S.M
    phi = math.sqrt(2) * h_unit
    D = y * M.ys['y'](phi) + s * M.ys['s'](phi)
    return np.linalg.svd(D[:8, 8:], compute_uv=False)


# ----------------------------------------------------------------------------------------------- light doublet (GL-W, copied)
class Doublet:
    """GL-W's doublet_sector / doublet_setup / heavy_M2 / match / two_field (glw/glw_lib.py), copied for the K, B,
    Lam_h information at window points: the computed lowest colour-singlet doublet at mu*, its portal K and quartic
    Lam_h, and the two-field GW test (information only)."""

    def __init__(self, eng):
        S = eng.S; C = S.C; self.S = S; self.C = C
        oP = C.off['P']; oS = C.off['S']
        self.PSblock = list(range(oP, oP + 8)) + list(range(oS, oS + 120))

    def doublet_sector(self, c, which):
        C = self.C; S = self.S
        Vpp = np.tensordot(c, S.H_D5, axes=1)
        oP = C.off['P']; nP = C.nc['P']; oS = C.off['S']; nS = C.nc['S']
        k_neu = 0 if which == 'up' else 3
        xs = lambda k: [oP + k, oS + 56 + k]
        ys = lambda k: [oP + nP + k, oS + nS + 56 + k]
        xi, yi = xs(k_neu), ys(k_neu)
        Vxx = Vpp[np.ix_(xi, xi)]; Vyy = Vpp[np.ix_(yi, yi)]; Vxy = Vpp[np.ix_(xi, yi)]; Vyx = Vpp[np.ix_(yi, xi)]
        Mh = 0.5 * (Vxx + Vyy + 1j * (Vyx - Vxy))
        w, U = np.linalg.eigh(Mh)
        u = U[:, 0]
        u = u * np.exp(-1j * np.angle(u[np.argmax(np.abs(u))]))
        nh = np.zeros(C.n); nh[xi] = math.sqrt(2) * u.real; nh[yi] = math.sqrt(2) * u.imag
        nh /= np.linalg.norm(nh)
        return float(w[0]), nh, u

    def light(self, c):
        lu = self.doublet_sector(c, 'up'); ld = self.doublet_sector(c, 'dn')
        return ('up', lu) if lu[0] <= ld[0] else ('dn', ld)

    def evaluate(self, c, B):
        S = self.S; C = self.C; Bs = S.M.B; n = S.nD5
        which, (lam, nh, u) = self.light(c)
        Ih = Bs.val(nh)
        D3m = Bs.grad(n + nh) + Bs.grad(n - nh) - 2 * Bs.grad(n)
        U = (C.t @ n)
        _, sv, vt = np.linalg.svd(U, full_matrices=False)
        r = int((sv > 1e-10 * sv.max()).sum()); Gb = vt[:r].T
        E = np.zeros((C.n, len(self.PSblock))); E[self.PSblock, np.arange(len(self.PSblock))] = 1.0
        X = np.concatenate([Gb, E], axis=1)
        q, _ = np.linalg.qr(X)
        P_comp = np.eye(C.n) - q @ q.T
        w_, V_ = np.linalg.eigh(P_comp)
        QH = V_[:, w_ > 0.5]; nH = QH.T @ n
        Vpp = np.tensordot(c, S.H_D5, axes=1)
        M2H = QH.T @ Vpp @ QH + 8.0 * B * np.outer(nH, nH); M2H = 0.5 * (M2H + M2H.T)
        Lam_h = float(c @ Ih)
        D3 = c @ D3m
        dH = QH.T @ D3
        K = float(dH @ nH) / 4.0
        lam_loc = Lam_h - K * K / (4 * B)
        return dict(light=which, lam_light=lam, phi_sigma=[[float(z.real), float(z.imag)] for z in u], K=K,
                    Lam_h=Lam_h, B=B, lam_local=lam_loc, K2_over_4B=K * K / (4 * B), stable_2field_local=bool(lam_loc > 0))


# ----------------------------------------------------------------------------------------------- misc
def jclean(o):
    if isinstance(o, dict):
        return {str(k): jclean(v) for k, v in o.items() if not str(k).startswith('_')}
    if isinstance(o, (list, tuple)):
        return [jclean(v) for v in o]
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.ndarray):
        return jclean(o.tolist())
    if isinstance(o, float) and not math.isfinite(o):
        return str(o)
    return o
