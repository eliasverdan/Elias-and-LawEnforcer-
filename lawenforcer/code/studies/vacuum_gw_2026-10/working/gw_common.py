"""Gildener-Weinberg end-to-end test (GW_FROZEN.txt): common module.

Import-safe apart from one check: importing verifies the frozen prefix's sha256 and refuses to continue on a mismatch.
Nothing heavy is built on import; tensors are built by explicit calls.

Canonical units of the engine, mu0 = Lambda = 1; q in R^72 (H), phi = 0. Two treatments (GW_FROZEN G3):
  T1  lam(t) = lam0 + t (P + k Q + k^2 R)/16pi^2 (one engine step); loops with the matching-scale couplings (r6);
  T2  RK4 flow of (lam, Y, g) with the engine's one-loop beta; loops with the run couplings (r7).
V_eff(q; t) = V_4(q; lam(t)) + V_1(q; mu = e^t) + the e2e wall (G4). No mass terms anywhere (G2).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import gw_deps  # noqa: F401  (must come before numpy)
import sys
import os
import pathlib
import hashlib
import time
HERE = pathlib.Path(__file__).resolve().parent
E2E = HERE.parents[1] / 'vacuum_e2e_2026-10' / 'working'
if str(E2E) not in sys.path:
    sys.path.insert(0, str(E2E))
import numpy as np  # noqa: E402
import e2e_common as EC  # noqa: E402  (unchanged)
from ro_common import Engine, invariance_residual, PI16  # noqa: E402  (unchanged)

PROTOCOL = HERE / 'GW_FROZEN.txt'
PREFIX_SHA = '13cb0c2fdda7b98373e940988d52aca0a20ba2b6cc92b0c81d0bcf4d041e55dd'
MARKER = b'\n=== END OF FROZEN PREFIX ===\n'


def protocol_sha():
    b = PROTOCOL.read_bytes()
    j = b.index(MARKER) + len(MARKER)
    return hashlib.sha256(b[:j]).hexdigest()


SHA = protocol_sha()
if SHA != PREFIX_SHA:
    raise RuntimeError(f'GW_FROZEN.txt frozen prefix sha256 {SHA} != pinned {PREFIX_SHA}')

SCR = pathlib.Path(os.environ.get('GW_SCRATCH', str(_REPO / "scratch/gw_tensors")))
KAP_REF = 1.07
T_FLOOR = -12.0
FLAT_TOL = 1e-10
GLOB_TOL = 1e-9
H_STEP = -0.5
P64 = 64*np.pi**2
T_R = float(np.log(EC.W_MN))            # ln(M_N/Lambda): the record's interval (K3, K4)
CPR = EC.cfg_params('R')                 # mu2 = 1 (the wall flag in classify), a = 0
QD5 = EC.QD5
QE = EC.rank_one_q(0.25)
GRP_ACT = np.array([EC.MODEL.grp[X] for X in EC.ACT])     # 0: the 15 SU(4); 2: the 3 SU(2)_R generators on H
OPT = dict(maxiter=5000, ftol=1e-16, gtol=1e-14, maxls=50)
T1_GRID = [0.990, 0.995, 1.000, 1.002, 1.005, 1.010, 1.015, 1.020, 1.025, 1.030, 1.040, 1.050, 1.070, 1.090, 1.110,
           1.120, 1.130, 1.135, 1.140, 1.1425, 1.145]
T2_GRID = [1.000, 1.010, 1.020, 1.030, 1.050, 1.070, 1.100, 1.130, 1.1425]
T1_TOL, T2_TOL = 1e-3, 2.5e-3
LAM_GEV = EC.LAM_GEV


def make_starts():
    import e2e_run as ER   # unchanged; its STARTS are the end-to-end test's 34 starts
    starts = list(ER.STARTS)
    rng = np.random.default_rng(778)
    for i in range(20):
        z = rng.normal(size=72)
        starts.append((f'gauss{i:02d}', [0.5, 0.8, 1.0, 1.3, 2.0][i % 5], z*np.sqrt(2)/np.linalg.norm(z)))
    return starts


STARTS = make_starts()


def jsonable(x):
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return jsonable(x.tolist())
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return float(x)
    return x


# ---------------------------------------------------------------- engine and tensors
def setup_engine(seed=20261021):
    m80 = EC.MODEL
    rng = np.random.default_rng(seed)
    choice = None
    for cpj in (False, True):
        for ch in (False, True):
            r_ = invariance_residual(m80.build_Y(EC.G_COUP, EC.YM, cpj, ch), m80.theta, m80.tauF, rng)
            if r_ < 1e-9 and choice is None:
                choice = (cpj, ch)
    Y0 = m80.build_Y(EC.G_COUP, EC.YM, *choice)
    eng = Engine(m80.theta, m80.tauF, m80.grp, 3, 3, [4, 2, 2])
    g0 = np.array([EC.G_COUP]*3)
    lam_spec = Engine.three_channels(eng.fermion_tensor(Y0))/EC.GSQ
    dd = np.eye(72)
    lam_X = np.zeros_like(lam_spec)
    lam_X[:72, :72, :72, :72] = (-lam_spec[:72, :72, :72, :72]
                                 + 2*(np.einsum('ab,cd->abcd', dd, dd) + np.einsum('ac,bd->abcd', dd, dd)
                                      + np.einsum('ad,bc->abcd', dd, dd))/(8*EC.B))
    return dict(m80=m80, Y0=Y0, eng=eng, g0=g0, lam_spec=lam_spec, lam_X=lam_X, choice=choice)


def Hblock(lam):
    return np.ascontiguousarray(lam[:72, :72, :72, :72]).reshape(5184, 5184)


def Pblock(lam):
    return np.ascontiguousarray(lam[72:, 72:, :72, :72]).reshape(64, 5184)


def yM_of(Y):
    return float(np.max(np.abs(Y[:72, 8:, 8:])))*np.sqrt(2)


T1_FILES = ('LS', 'LX', 'P', 'Q', 'R')


def build_T1(E, log=print):
    """P, Q, R from three engine beta calls (e2e_q5_ll.py); K2 at kappa = 0.5. Saves the five H blocks to SCR."""
    eng, Y0, g0 = E['eng'], E['Y0'], E['g0']
    ls, lx = E['lam_spec'], E['lam_X']

    def beta_of(lam):
        dl, _, _ = eng.beta(lam, Y0, g0)
        return dl
    t0 = time.time()
    P = beta_of(ls)
    bp = beta_of(ls + lx)
    bm = beta_of(ls - lx)
    Qb = (bp - bm)/2
    Rb = (bp + bm)/2 - P
    del bp, bm
    b05 = beta_of(ls + 0.5*lx)
    k2 = float(np.max(np.abs(b05 - (P + 0.5*Qb + 0.25*Rb)))/np.max(np.abs(b05)))
    del b05
    SCR.mkdir(parents=True, exist_ok=True)
    for name, arr in (('LS', ls), ('LX', lx), ('P', P), ('Q', Qb), ('R', Rb)):
        np.save(SCR/f'T1_{name}.npy', Hblock(arr))
    log(f'T1 tensors built and saved ({round(time.time() - t0)} s)')
    return k2


def load_T1():
    return {n: np.load(SCR/f'T1_{n}.npy', mmap_mode='r') for n in T1_FILES}


# ---------------------------------------------------------------- the quartic form
def quartic(q, L):
    qq = np.kron(q, q)
    Lq = L @ qq
    return float(qq @ Lq)/24, Lq.reshape(72, 72) @ q/6


def R_of(q, L):
    return quartic(q, L)[0]/float(q @ q)**2


def R_and_grad(q, L):
    V, g = quartic(q, L)
    n2 = float(q @ q)
    return V/n2**2, g/n2**2 - 4*V*q/n2**3


# ---------------------------------------------------------------- loop pieces (G4)
def hloop(q, L, mu2, Lq=None):
    if Lq is None:
        Lq = L @ np.kron(q, q)
    x, U = np.linalg.eigh(Lq.reshape(72, 72)/2)
    V = float(np.sum(EC.fs(x, mu2)))
    W = (U*EC.dfs(x, mu2)) @ U.T
    return V, (W.reshape(-1) @ L).reshape(72, 72) @ q


def vec_piece(q, mu2, g4, gR):
    w = np.where(GRP_ACT == 0, g4, gR)
    v = np.einsum('xab,b->xa', EC.THH, q)
    wv = w[:, None]*v
    e, U = np.linalg.eigh(wv @ wv.T)
    V = float(np.sum(EC.fv(e, mu2)))
    u = ((U*EC.dfv(e, mu2)) @ U.T) @ wv
    return V, 2*np.einsum('x,xac,xa->c', w, EC.THH, u)


def ferm_piece(q, mu2, yM):
    H = EC.H_of(q)
    G = H @ H.conj().T
    e, U = np.linalg.eigh(yM**2*G)
    V = float(np.sum(EC.fF(e, mu2)))
    Fm = (U*EC.dfF(e, mu2)) @ U.conj().T
    return V, yM**2*EC.dtrX(H, Fm)


def phi_piece(q, mu2, LP):
    Kq = (LP @ np.kron(q, q)).reshape(8, 8)/2
    x, U = np.linalg.eigh(Kq)
    V = float(np.sum(EC.fs(x, mu2)))
    W = (U*EC.dfs(x, mu2)) @ U.T
    return V, (W.reshape(-1) @ LP).reshape(72, 72) @ q


class PotT1:
    """T1 at scale t: one-step tensor L; vector, fermion and bidoublet loops with the matching-scale couplings."""
    def __init__(self, L, t):
        self.L, self.t, self.mu2 = L, float(t), float(np.exp(2*t))
        self.yM = EC.YM

    def parts(self, q):
        qq = np.kron(q, q)
        Lq = self.L @ qq
        V4 = float(qq @ Lq)/24
        g4 = Lq.reshape(72, 72) @ q/6
        out = [('tree', V4, g4), ('hloop',) + hloop(q, self.L, self.mu2, Lq)]
        out += [('vec',) + EC.vec_part(q, self.mu2), ('ferm',) + EC.ferm_part(q, self.mu2),
                ('phi',) + EC.phi_part(q, self.mu2, 0.0), ('wall',) + EC.wall_part(q, 1.0)]
        return out

    def __call__(self, q):
        V, g = 0.0, np.zeros(72)
        for _, v_, g_ in self.parts(q):
            V += v_
            g = g + g_
        return V, g

    def loops(self, q):
        return sum(v_ for name, v_, _ in self.parts(q) if name not in ('tree', 'wall'))

    def spectrum(self, q):
        """(m^2, n, C) along q: H loop, vectors, Majorana fermions, bidoublet (4 real d.o.f. per eigenvalue)."""
        out = [(x, 1.0, 1.5) for x in np.linalg.eigvalsh((self.L @ np.kron(q, q)).reshape(72, 72)/2)]
        v = np.einsum('xab,b->xa', EC.THH, q)
        out += [(x, 3.0, 5/6) for x in np.linalg.eigvalsh(EC.GSQ*(v @ v.T))]
        H = EC.H_of(q)
        G = H @ H.conj().T
        out += [(x, -2.0, 1.5) for x in np.linalg.eigvalsh(EC.YM**2*G)]
        out += [(x, 4.0, 1.5) for x in np.linalg.eigvalsh(EC.Bc_of(G)/(2*EC.B))]
        return out


class PotT2:
    """T2 at scale t: resummed H tensor L and portal LP; loops with the run couplings g4, gR, yM."""
    def __init__(self, L, LP, t, g, yM):
        self.L, self.LP, self.t, self.mu2 = L, LP, float(t), float(np.exp(2*t))
        self.g4, self.gR, self.yM = float(g[0]), float(g[2]), float(yM)

    def parts(self, q):
        qq = np.kron(q, q)
        Lq = self.L @ qq
        V4 = float(qq @ Lq)/24
        g4 = Lq.reshape(72, 72) @ q/6
        out = [('tree', V4, g4), ('hloop',) + hloop(q, self.L, self.mu2, Lq)]
        out += [('vec',) + vec_piece(q, self.mu2, self.g4, self.gR), ('ferm',) + ferm_piece(q, self.mu2, self.yM),
                ('phi',) + phi_piece(q, self.mu2, self.LP), ('wall',) + EC.wall_part(q, 1.0)]
        return out

    __call__ = PotT1.__call__
    loops = PotT1.loops

    def spectrum(self, q):
        out = [(x, 1.0, 1.5) for x in np.linalg.eigvalsh((self.L @ np.kron(q, q)).reshape(72, 72)/2)]
        w = np.where(GRP_ACT == 0, self.g4, self.gR)
        wv = w[:, None]*np.einsum('xab,b->xa', EC.THH, q)
        out += [(x, 3.0, 5/6) for x in np.linalg.eigvalsh(wv @ wv.T)]
        H = EC.H_of(q)
        G = H @ H.conj().T
        out += [(x, -2.0, 1.5) for x in np.linalg.eigvalsh(self.yM**2*G)]
        out += [(x, 1.0, 1.5) for x in np.linalg.eigvalsh((self.LP @ np.kron(q, q)).reshape(8, 8)/2)]
        return out


def gw_analytic(pot, mu_star):
    """G7's analytic radius on the D5 ray: V = rho^4 [Q + B ln(rho^2/mu*^2) + D] away from the wall."""
    Q = quartic(QD5, pot.L)[0]
    sp = pot.spectrum(QD5)
    kmax = max(abs(k) for k, _, _ in sp)
    B = sum(n*k*k for k, n, _ in sp if abs(k) > 1e-14*kmax)/P64
    D = sum(n*k*k*(np.log(abs(k)) - C) for k, n, C in sp if abs(k) > 1e-14*kmax)/P64
    if B <= 0:
        return dict(B=B, D=D, Q=Q, rho=None)
    lr2 = -(Q + D)/B - 0.5
    return dict(B=B, D=D, Q=Q, ln_rho2_over_mu2=lr2, rho=float(mu_star*np.exp(lr2/2)))


# ---------------------------------------------------------------- G7, G8, G9
def radial_gw(pot, mu_star):
    from scipy.optimize import minimize_scalar, brentq
    lo, hi = np.log(1e-3*mu_star), np.log(0.98/EC.YM)
    if lo >= hi:
        return dict(GW=False, interior=False, reason='empty grid')
    xs = np.linspace(lo, hi, 200)
    vals = np.array([pot(np.exp(x)*QD5)[0] for x in xs])
    i = int(np.argmin(vals))

    def dVdr(r):
        return float(pot(r*QD5)[1] @ QD5)
    # N2: G7's refinement around the best grid point is applied also when that point is an end point; the minimum is
    # interior iff dV/drho changes sign inside the bracket (for an end point: between it and its one neighbour).
    ia, ib = max(i - 1, 0), min(i + 1, len(xs) - 1)
    a, b = float(np.exp(xs[ia])), float(np.exp(xs[ib]))
    if dVdr(a) < 0 < dVdr(b):
        rho = brentq(dVdr, a, b, xtol=1e-15*b, rtol=1e-14, maxiter=500)
        interior = True
    elif 0 < i < len(xs) - 1:
        r = minimize_scalar(lambda x: pot(np.exp(x)*QD5)[0], bounds=(xs[ia], xs[ib]), method='bounded',
                            options=dict(xatol=1e-13))
        rho = float(np.exp(r.x))
        interior = True
    else:
        rho = float(np.exp(xs[i]))
        interior = False
    V = float(pot(rho*QD5)[0])
    h = 1e-4*rho
    d2 = (dVdr(rho + h) - dVdr(rho - h))/(2*h)
    return dict(rho=rho, V=V, d2=float(d2), dVdr=dVdr(rho), grid_index=i, interior=bool(interior),
                GW=bool(interior and V < 0 and d2 > 0))


def sphere_min(L, scale, n=None):
    from scipy.optimize import minimize
    rows, best_q = [], None
    for name, rad, u in (STARTS if n is None else STARTS[:n]):
        def fun(q):
            R, g = R_and_grad(q, L)
            return R/scale, g/scale
        res = minimize(fun, u/np.linalg.norm(u), jac=True, method='L-BFGS-B', options=OPT)
        qn = res.x/np.linalg.norm(res.x)
        R = R_of(qn, L)
        rows.append(dict(start=name, R=R, nit=int(res.nit)))
        if best_q is None or R < min(r['R'] for r in rows[:-1]):
            best_q = qn
    best = min(rows, key=lambda r: r['R'])
    cls = EC.classify(best_q*np.sqrt(2)*0.01, CPR)      # classification is scale free apart from the wall flag
    return dict(Rmin=best['R'], start=best['start'], cls=cls, n=len(rows),
                R_D5=R_of(QD5, L), R_E=R_of(QE, L)), best_q


def arena(pot, rho, V_D5):
    from scipy.optimize import minimize
    scale = abs(V_D5)
    rows = []
    for name, rad, u in STARTS:
        def fun(q):
            V, g = pot(q)
            return V/scale, g/scale
        res = minimize(fun, rad*rho*u, jac=True, method='L-BFGS-B', options=OPT)
        Vf = float(res.fun*scale)
        rows.append(dict(start=name, V=Vf, dV_rel=(Vf - V_D5)/scale, nit=int(res.nit), cls=EC.classify(res.x, CPR)))
    bad = [r for r in rows if r['V'] < V_D5 - GLOB_TOL*scale and ((not r['cls']['D5_orbit']) or r['cls']['wall'])]
    nonD5 = [r for r in rows if not r['cls']['D5_orbit']]
    bn = min(nonD5, key=lambda r: r['V']) if nonD5 else None
    return dict(n=len(rows), n_D5=int(sum(r['cls']['D5_orbit'] for r in rows)), n_bad=len(bad), GLOBAL=not bad,
                best_nonD5=bn, worst_bad=(min(bad, key=lambda r: r['V']) if bad else None),
                nit_max=max(r['nit'] for r in rows))


def delta_scan(L):
    return {str(d): R_of(EC.rank_one_q(d), L) for d in (0.0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25)}


def gw_block(pot, t, out, diag=False, extra=None):
    """G7 and G8 at the crossing; fills out[] and returns the reason code (NO-GW, NOT-GLOBAL or D7)."""
    mu_star = float(np.exp(t))
    rg = radial_gw(pot, mu_star)
    an = gw_analytic(pot, mu_star)
    out['radial'] = rg
    out['analytic'] = an
    if rg.get('rho') is not None:
        out['M_N'] = pot.yM*rg['rho']
        out['M_N_GeV'] = pot.yM*rg['rho']*LAM_GEV
        out['ln_rho_over_mu'] = float(np.log(rg['rho']/mu_star))
    if not rg['GW']:
        return 'NO-GW'
    ar = arena(pot, rg['rho'], rg['V'])
    out['arena'] = ar
    if diag:
        out['diag'] = dict(delta_scan=delta_scan(pot.L), loops_E_minus_D5=pot.loops(rg['rho']*QE) - pot.loops(rg['rho']*QD5))
        if extra is not None:
            out['diag'].update(extra)
    return 'D7' if ar['GLOBAL'] else 'NOT-GLOBAL'


# ---------------------------------------------------------------- T1, T2 and Q4 tasks
def task_T1(kap, diag=False):
    t0 = time.time()
    M = load_T1()
    out = dict(kappa=kap, treatment='T1')
    R0 = R_of(QD5, M['LS']) + kap*R_of(QD5, M['LX'])
    R1 = (R_of(QD5, M['P']) + kap*R_of(QD5, M['Q']) + kap*kap*R_of(QD5, M['R']))/PI16
    out.update(R0=R0, R1=R1)
    if R0 <= 0:
        out['reason'] = 'UV'
    elif R1 <= 0 or -R0/R1 < T_FLOOR:
        out['reason'] = 'NOCROSS'
    else:
        t = -R0/R1
        out['t_D5'] = t
        out['mu_star'] = float(np.exp(t))
        L = M['LS'] + kap*M['LX'] + t*(M['P'] + kap*M['Q'] + kap*kap*M['R'])/PI16
        out['R_D5_at_t'] = R_of(QD5, L)
        first, qx = sphere_min(L, abs(R0))
        out['first'] = first
        if first['Rmin'] < -FLAT_TOL:
            a = R_of(qx, M['LS']) + kap*R_of(qx, M['LX'])
            b = (R_of(qx, M['P']) + kap*R_of(qx, M['Q']) + kap*kap*R_of(qx, M['R']))/PI16
            out['other_crossing_t'] = (-a/b if b > 0 else None)
            out['reason'] = 'OTHER-FIRST'
        else:
            extra = None
            if diag:
                extra = {}
                for dt in (0.5, -0.5):
                    Lp = M['LS'] + kap*M['LX'] + (t + dt)*(M['P'] + kap*M['Q'] + kap*kap*M['R'])/PI16
                    extra[f'scale_{dt:+.1f}'] = radial_gw(PotT1(Lp, t + dt), float(np.exp(t + dt)))
                    del Lp
            out['reason'] = gw_block(PotT1(L, t), t, out, diag, extra)
        del L
    out['D7'] = out['reason'] == 'D7'
    out['seconds'] = round(time.time() - t0, 1)
    return jsonable(out)


def task_Q4(kap):
    t0 = time.time()
    out = dict(kappa=kap, treatment='Q4')

    class FO:
        yM = EC.YM

        def __call__(self, q):
            return EC.V_and_grad(q, 0.0, kap, CPR)
    pot = FO()
    rg = radial_gw(pot, 1.0)
    out['radial'] = rg
    if rg['GW']:
        out['arena'] = arena(pot, rg['rho'], rg['V'])
        out['D7'] = bool(out['arena']['GLOBAL'])
        out['M_N_GeV'] = EC.YM*rg['rho']*LAM_GEV
        out['reason'] = 'D7' if out['D7'] else 'NOT-GLOBAL'
    else:
        out['D7'] = False
        out['reason'] = 'NO-GW'
    out['seconds'] = round(time.time() - t0, 1)
    return jsonable(out)


def rk4_step(eng, lam, Y, g, h):
    """One RK4 step of (lam, Y, g) with the engine's one-loop beta (referee r7's integrator, without the mass blocks)."""
    accL = np.zeros_like(lam)
    accY = np.zeros_like(Y)
    accg = np.zeros_like(g)
    lam_s, Y_s, g_s = lam, Y, g
    for wgt, fac in ((1, 0.5), (2, 0.5), (2, 1.0), (1, None)):
        dl, dY, dg = eng.beta(lam_s, Y_s, g_s)
        accL += wgt*dl
        accY += wgt*dY
        accg += wgt*dg
        if fac is not None:
            lam_s = lam + fac*h*dl/PI16
            Y_s = Y + fac*h*dY/PI16
            g_s = g + fac*h*dg/PI16
        del dl
    return lam + h*accL/(6*PI16), Y + h*accY/(6*PI16), g + h*accg/(6*PI16)


class Flow:
    def __init__(self, E, kap):
        self.eng = E['eng']
        self.lam = E['lam_spec'] + kap*E['lam_X']
        self.Y = E['Y0'].copy()
        self.g = E['g0'].copy()
        self.t = 0.0

    def step(self, h):
        self.lam, self.Y, self.g = rk4_step(self.eng, self.lam, self.Y, self.g, h)
        self.t += h


def illinois(eng, prev, h, R_next, qdir=None):
    """The crossing of R(qdir) inside the step (prev node, prev node + h), by an Illinois secant on partial RK4 steps
    from the previous node. prev = (lam, Y, g, t, R). Returns (lam, Y, g, t, R, iterations)."""
    qdir = QD5 if qdir is None else qdir
    ta, fa, tb, fb = 0.0, prev[4], h, R_next
    cur = None
    for it in range(60):
        tc = tb - fb*(tb - ta)/(fb - fa)
        lam_c, Y_c, g_c = rk4_step(eng, prev[0], prev[1], prev[2], tc)
        fc = R_of(qdir, Hblock(lam_c))
        cur = (lam_c, Y_c, g_c, prev[3] + tc, fc, it + 1)
        if abs(fc) < 1e-12 or abs(tb - ta) < 1e-13:
            break
        if fc*fb < 0:
            ta, fa = tb, fb
        else:
            fa = fa/2
        tb, fb = tc, fc
        del lam_c
    return cur


def plog(s):
    print(s, flush=True)


def task_T2(kap, h=H_STEP, light=16, diag=False, log=plog):
    t0 = time.time()
    E = setup_engine()
    fl = Flow(E, kap)
    eng = fl.eng
    del E
    out = dict(kappa=kap, treatment='T2', h=h, nodes=[])
    LH = Hblock(fl.lam)
    R0 = R_of(QD5, LH)
    out['R0'] = R0
    scale = abs(R0) if R0 != 0 else 1.0

    def note(s):
        if log is not None:
            log(f'  T2 k={kap}: {s} [{round(time.time() - t0)} s]')
    if R0 <= 0:
        out['reason'] = 'UV'
    else:
        state = None
        while True:
            first, _ = sphere_min(LH, scale, n=light)
            node = dict(t=fl.t, R_D5=R_of(QD5, LH), Rmin=first['Rmin'], cls=first['cls'])
            out['nodes'].append(node)
            note(f"node t={fl.t:+.2f} R_D5={node['R_D5']:+.6e} Rmin(16)={node['Rmin']:+.3e}")
            if first['Rmin'] < -FLAT_TOL:
                out['reason'] = 'OTHER-FIRST'
                out['other_bracket'] = [fl.t, fl.t - h]
                out['other_cls'] = first['cls']
                break
            prev = (fl.lam, fl.Y, fl.g, fl.t, node['R_D5'])
            fl.step(h)
            del LH
            LH = Hblock(fl.lam)
            Rn = R_of(QD5, LH)
            if Rn <= 0:
                del LH
                fl.lam = None
                state = illinois(eng, prev, h, Rn)
                del prev
                break
            if fl.t < T_FLOOR:
                out['reason'] = 'NOCROSS'
                break
        if state is not None:
            lam_c, Y_c, g_c, t, fc, nit = state
            del state, fl
            out.update(t_D5=t, mu_star=float(np.exp(t)), R_D5_at_t=fc, secant_iterations=nit,
                       g_at_t=g_c.tolist(), yM_at_t=yM_of(Y_c))
            L, LP = Hblock(lam_c), Pblock(lam_c)
            first, qx = sphere_min(L, scale)
            out['first'] = first
            note(f"t_D5={t:+.6f} ({nit} secant steps); full sphere Rmin={first['Rmin']:+.3e} ({first['start']})")
            if first['Rmin'] < -FLAT_TOL:
                out['reason'] = 'OTHER-FIRST'
                out['other_cls'] = first['cls']
            else:
                extra = None
                if diag:
                    extra = {}
                    for dt in (0.5, -0.5):
                        lam_d, Y_d, g_d = rk4_step(eng, lam_c, Y_c, g_c, dt)
                        extra[f'scale_{dt:+.1f}'] = radial_gw(PotT2(Hblock(lam_d), Pblock(lam_d), t + dt, g_d,
                                                                    yM_of(Y_d)), float(np.exp(t + dt)))
                        del lam_d
                del lam_c
                out['reason'] = gw_block(PotT2(L, LP, t, g_c, yM_of(Y_c)), t, out, diag, extra)
    out['D7'] = out['reason'] == 'D7'
    out['seconds'] = round(time.time() - t0, 1)
    note(f"done: {out['reason']}")
    return jsonable(out)


def task_T2_tD5_only(kap, h):
    """Q5's step check: t_D5 alone (no multi-starts), from fixed RK4 steps h and the same secant."""
    t0 = time.time()
    E = setup_engine()
    fl = Flow(E, kap)
    eng = fl.eng
    del E
    R_prev = R_of(QD5, Hblock(fl.lam))
    while True:
        prev = (fl.lam, fl.Y, fl.g, fl.t, R_prev)
        fl.step(h)
        Rn = R_of(QD5, Hblock(fl.lam))
        if Rn <= 0:
            fl.lam = None
            cur = illinois(eng, prev, h, Rn)
            return jsonable(dict(kappa=kap, h=h, t_D5=cur[3], R=cur[4], iterations=cur[5],
                                 seconds=round(time.time() - t0, 1)))
        R_prev = Rn
        if fl.t < T_FLOOR:
            return jsonable(dict(kappa=kap, h=h, t_D5=None, seconds=round(time.time() - t0, 1)))
