"""Referee r5: the GW case (TV part C) recomputed from the saved flow states, with my own one-loop potential.

Usage: python r5_gw_check.py <model> <kappa> [rk4] [scan]
  model in {FD, Honly}; kappa in {1.00, 1.07, 1.10}; 'rk4' adds one partial RK4 step (the record engine, fd23_common's
  rk4M_step) to the test's own scale t_phi; 'scan' adds a step-3-style self-consistent tuning scan at t*.

Independent pieces (my code): the quartic's d_u, k_u, k_d, Q and the mass-matrix blocks read off the saved tensors; the
one-loop Coleman-Weinberg potential (Landau gauge, MS-bar; scalars from M2 + lam.(xx)/2, the 21 vectors from theta and
g, the 16 Weyl fermions from x.Y); D5's radial minimum; the tuned mass; the induced H mass and whether D5's GW point
survives it; the doublet's tree depth at every node and at several scale choices (interpolated between nodes); the
SU(2)_R-rotated D5 at t*.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rcommon as R  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import minimize_scalar, brentq  # noqa: E402
from scipy.interpolate import CubicSpline  # noqa: E402
T0 = time.time()
MODEL, KAP = sys.argv[1], float(sys.argv[2])
DO_RK4 = 'rk4' in sys.argv[3:]
DO_SCAN = 'scan' in sys.argv[3:]
SCR = pathlib.Path(str(_REPO / "scratch/tv_nodes"))
NDIR = SCR/f'{MODEL}_{KAP:.6f}'
W = HERE.parent
TVJ = json.loads((W/f'tv_C_{MODEL}_{KAP:.4f}_run1.json').read_text(encoding='utf-8'))
P64 = 64*np.pi**2
iu = [i - 72 for i in R.PHI_U]
idd = [i - 72 for i in R.PHI_D]
ND5 = R.XD5/np.sqrt(2)
ND5R = R.XD5R/np.sqrt(2)
QD5 = R.XD5[:72]
QD5R = R.XD5R[:72]
OUT = dict(model=MODEL, kappa=KAP)


def log(s):
    print(f'{s} [{time.time() - T0:.0f} s]', flush=True)


def load(f):
    d = np.load(f)
    return d['lam'], d['Y'], d['g'], d['M'], float(d['t'])


def couplings(lam, M):
    """d_u (V_4 along Re Phi_00), d_d, Q = V_4(XD5), the portals at QD5 and at the rotated QD5R, the mass blocks."""
    d_u = float(lam[72, 72, 72, 72])/24
    d_d = float(lam[74, 74, 74, 74])/24
    LH = np.ascontiguousarray(lam[:72, :72, :72, :72]).reshape(5184, 5184)
    qq = np.kron(QD5, QD5)
    Q = float(qq @ (LH @ qq))/24
    del LH
    Pb = np.ascontiguousarray(lam[72:, 72:, :72, :72]).reshape(64, 5184)
    K = (Pb @ qq).reshape(8, 8)/2
    Kr = (Pb @ np.kron(QD5R, QD5R)).reshape(8, 8)/2
    ev = lambda A, ix: float(np.mean(np.linalg.eigvalsh(A[np.ix_(ix, ix)])))  # noqa: E731
    Mp = M[72:, 72:]
    return dict(d_u=d_u, d_d=d_d, Q=Q, k_u=ev(K, iu), k_d=ev(K, idd), k_u_rot=ev(Kr, iu), mix=float(np.max(np.abs(
        K[np.ix_(iu, idd)]))), U_uu=float(np.mean(np.diag(Mp)[iu])), U_dd=float(np.mean(np.diag(Mp)[idd])),
        U_D5=float(ND5 @ M @ ND5), U_D5R=float(ND5R @ M @ ND5R))


class CW:
    """My one-loop potential at mu = e^t: tree (1/2) x.M2.x + lam(xxxx)/24 plus the CW sum (no wall)."""

    def __init__(self, lam, Y, g, t, M2=None):
        self.L = np.ascontiguousarray(lam).reshape(6400, 6400)
        self.Y = Y
        self.w = np.asarray(g)[R.GRP]
        self.mu2 = float(np.exp(2*t))
        self.M2 = np.zeros((80, 80)) if M2 is None else M2
        self.V0 = self.f_s(np.linalg.eigvalsh(self.M2))

    def f_s(self, m2):
        m2 = m2[np.abs(m2) > 1e-300]
        return float(np.sum(m2*m2*(np.log(np.abs(m2)/self.mu2) - 1.5)))/P64

    def __call__(self, x, parts=False):
        xx = np.kron(x, x)
        Lx = (self.L @ xx).reshape(80, 80)
        tree = float(xx @ Lx.reshape(-1))/24 + 0.5*float(x @ self.M2 @ x)
        s = self.f_s(np.linalg.eigvalsh(self.M2 + Lx/2))
        wv = self.w[:, None]*np.einsum('xab,b->xa', R.THETA, x)
        mv = np.clip(np.linalg.eigvalsh(wv @ wv.T), 0, None)
        mv = mv[mv > 1e-300]
        v = 3*float(np.sum(mv*mv*(np.log(mv/self.mu2) - 5/6)))/P64
        M = np.tensordot(x, self.Y, axes=(0, 0))
        mf = np.clip(np.linalg.eigvalsh(M @ M.conj().T), 0, None)
        mf = mf[mf > 1e-300]
        f = -2*float(np.sum(mf*mf*(np.log(mf/self.mu2) - 1.5)))/P64
        if parts:
            return dict(tree=tree, scal=s, vec=v, ferm=f)
        return tree + s + v + f


def radial(pot, nhat, mu, Y0):
    """The minimum of pot along x = s nhat on [sqrt2 1e-3 mu, 0.98/sigma_max(nhat.Y0)] (my grid and refinement)."""
    nhat = nhat/np.linalg.norm(nhat)
    smax = 0.98/np.linalg.svd(np.tensordot(nhat, Y0, axes=(0, 0)), compute_uv=False)[0]
    ls = np.linspace(np.log(np.sqrt(2)*1e-3*mu), np.log(smax), 240)
    vals = np.array([pot(np.exp(u)*nhat) for u in ls])
    i = int(np.argmin(vals))
    interior = 0 < i < len(ls) - 1
    if interior:
        r = minimize_scalar(lambda u: pot(np.exp(u)*nhat), bounds=(ls[i - 1], ls[i + 1]), method='bounded',
                            options=dict(xatol=1e-12))
        s = float(np.exp(r.x))
    else:
        s = float(np.exp(ls[i]))
    V = pot(s*nhat)
    h = 1e-3*s
    d2 = (pot((s + h)*nhat) - 2*V + pot((s - h)*nhat))/h**2
    return dict(s=s, rho=s/np.sqrt(2), V=V, depth=V - pot.V0, d2_s=d2, d2_rho=2*d2, interior=bool(interior),
                GW=bool(interior and V - pot.V0 < 0 and d2 > 0), grid_min_index=i)


# ---------------------------------------------------------------- 1. every saved node: couplings and the doublet's depth
nodes = sorted(NDIR.glob('node_*.npz'))
rows = []
for f in nodes + [NDIR/'tstar.npz']:
    lam, Y, g, M, t = load(f)
    c = couplings(lam, M)
    c['t'] = t
    c['file'] = f.name
    rows.append(c)
    del lam
rows.sort(key=lambda r: -r['t'])
ts = [r for r in rows if r['file'] == 'tstar.npz'][0]          # (run 1 assumed t* was the lowest state: it is not)
OUT['nodes'] = rows
log(f'{MODEL} kappa {KAP}: {len(rows)} states; t* = {ts["t"]:.6f} (test {TVJ["t_star"]:.6f})')
for r in rows:
    log(f'   t {r["t"]:+8.4f}: d_u {r["d_u"]:+.6e} d_d {r["d_d"]:+.6e} Q {r["Q"]:+.4e} k_u {r["k_u"]:+.5f} k_d '
        f'{r["k_d"]:+.5f} k_u(rot) {r["k_u_rot"]:+.5f} U_uu {r["U_uu"]:.5f} U_dd {r["U_dd"]:+.5f} U_D5 {r["U_D5"]:+.5f} '
        f'U_D5rot {r["U_D5R"]:+.5f}')

# ---------------------------------------------------------------- 2. at t*: D5's GW point, the tuning, the induced mass
lam, Y, g, M, t = load(NDIR/'tstar.npz')
Y0 = R.Y0
mu = float(np.exp(t))
pot0 = CW(lam, Y, g, t)
rd = radial(pot0, ND5, mu, Y0)
tv = TVJ['D5']['radial']
log(f'2. D5 GW point at mu* (mine): rho {rd["rho"]:.8e} V {rd["V"]:+.8e} V_rhorho {rd["d2_rho"]:.6e} GW {rd["GW"]}; '
    f'test: rho {tv["rho_eq"]:.8e} V {tv["V"]:+.8e} V_rhorho {tv["d2_rho"]:.6e}; rel diff rho '
    f'{abs(rd["rho"] - tv["rho_eq"])/tv["rho_eq"]:.1e}, V {abs(rd["V"] - tv["V"])/abs(tv["V"]):.1e}')
rho, VD5 = rd['rho'], rd['V']
m0 = -ts['k_u']*rho*rho/ts['U_uu']
mD5 = m0*ts['U_D5']
mD5r = m0*ts['U_D5R']
deff = ts['d_u'] - (ts['k_u']*rho)**2/(2*rd['d2_rho'])
log(f'   tuning m_u^2(mu0) = {m0:+.6e} (test {TVJ["m_u2_mu0"]:+.6e}); induced m_D5^2 = {mD5:+.6e} (test '
    f'{TVJ["D5_with_tuned_masses"]["induced_m_D5"]:+.6e}); rotated D5: {mD5r:+.6e}; d_eff(t*) {deff:+.5f} (test '
    f'{TVJ["d_eff_tstar"]:+.5f})')
term = mD5*rho*rho/abs(VD5)
log(f'   induced term m_D5^2 rho*^2 / |V*| = {term:.3f}  (a pure log-quartic GW well keeps a V < 0 minimum only below '
    f'2 e^-1/2 = {2*np.exp(-0.5):.3f}); vs the record tolerance 5.0e-4: ratio {mD5/5e-4:.3f}')
M2 = m0*M
pot1 = CW(lam, Y, g, t, M2=M2)
r1 = radial(pot1, ND5, mu, Y0)
log(f'   with the tuned masses on: D5 radial minimum at rho {r1["rho"]:.4e} (grid index {r1["grid_min_index"]}), '
    f'depth {r1["depth"]:+.4e}, interior {r1["interior"]}, GW {r1["GW"]} (test: GW {TVJ["D5_with_tuned_masses"]["GW"]})')
# the SU(2)_R-rotated D5 at t*: the up-type mass there with the tuned mass
mu_rot = m0*ts['U_uu'] + ts['k_u_rot']*rho*rho
log(f'   rotated D5 at rho*: phi_u tree mass^2 = m_u^2(mu*) + k_u(rot) rho*^2 = {mu_rot:+.4e} (vs 0 at D5): '
    f'tachyonic {mu_rot < 0}')
OUT['tstar'] = dict(D5=rd, m0=m0, induced_m_D5=mD5, induced_m_D5_rot=mD5r, d_eff=deff, term_over_depth=term,
                    with_masses=r1, phi_u_mass_rotated=mu_rot)
# the one-scale doublet at mu*: tree and my one loop along E_U
mu_s = m0*ts['U_uu']
one = dict(d_u=ts['d_u'], m_u2=mu_s)
if ts['d_u'] > 0:
    one['depth_tree'] = -mu_s*mu_s/(16*ts['d_u'])
rdbl = radial(pot1, R.E_U, mu, Y0)
one['one_loop'] = rdbl
tvo = TVJ['doublet_one_scale']
log(f'   one-scale doublet at mu*: tree depth {one.get("depth_tree")}, my one loop {rdbl["depth"]:+.6e} at s '
    f'{rdbl["s"]:.5f} (test: tree {tvo.get("depth_tree")}, one loop {tvo["one_loop"]["depth"]:+.6e} at s '
    f'{tvo["one_loop"]["radial"]["s"]:.5f})')
OUT['one_scale'] = one


# ---------------------------------------------------------------- 3. step-3-style self-consistent tuning scan (optional)
def phi_u_curv(pot, x):
    """d^2 V / d x_72^2 at x (central difference; V is even in phi)."""
    h = 1e-3*float(np.linalg.norm(x))
    e = R.E_U*h
    return 2*(pot(x + e) - pot(x))/h**2


if DO_SCAN:
    scan = []
    for fac in (1/16, 1/8, 1/4, 3/8, 1/2, 5/8, 3/4, 7/8, 1.0, 1.25):
        m = fac*m0
        pm = CW(lam, Y, g, t, M2=m*M)
        rr = radial(pm, ND5, mu, Y0)
        f_ = phi_u_curv(pm, rr['s']*ND5) if rr['GW'] else None
        scan.append(dict(fac=fac, m=m, GW=rr['GW'], rho=rr['rho'], depth=rr['depth'], phi_u_curv=f_))
        log(f'3. scan m = {fac:.4f} m_tree: D5 GW {rr["GW"]} rho {rr["rho"]:.4e} depth {rr["depth"]:+.3e}; '
            f'phi_u curvature at D5 {f_}')
    OUT['scan'] = scan
del pot0, pot1, lam

# ---------------------------------------------------------------- 4. the doublet's tree depth across scales
tt = np.array([r['t'] for r in rows])[::-1]                    # increasing t
du = np.array([r['d_u'] for r in rows])[::-1]
uu = np.array([r['U_uu'] for r in rows])[::-1]
sd, su = CubicSpline(tt, du), CubicSpline(tt, uu)
xD5 = np.sqrt(2)*rho


def depth_at(tq):
    d_, m_ = float(sd(tq)), m0*float(su(tq))
    if d_ <= 0 or m_ >= 0:
        return None, d_, m_, None
    return -m_*m_/(16*d_), d_, m_, np.sqrt(-m_/(4*d_))


tab = []
for r in rows:
    m_ = m0*r['U_uu']
    dep = (-m_*m_/(16*r['d_u'])) if r['d_u'] > 0 else None
    tab.append((r['t'], r['d_u'], m_, dep, (abs(dep)/abs(VD5) if dep else None)))
log('4. node | d_u | m_u^2 | doublet tree depth | ratio to |V*|')
for z in tab:
    log(f'   {z[0]:+8.4f} | {z[1]:+.5e} | {z[2]:+.5e} | {z[3] if z[3] is None else f"{z[3]:+.5e}"} | '
        f'{z[4] if z[4] is None else f"{z[4]:.4g}"}')
pos = [z for z in tab if z[3] is not None and z[0] >= t - 1e-12]
OUT['node_ratios'] = tab
lo = min(z[4] for z in pos)
log(f'   over every saved state in [t*, 0] with a tree doublet vacuum: ratio in [{lo:.4g}, '
    f'{max(z[4] for z in pos):.4g}]')
# the zero of d_u (if any) between t* and 0
t0z = None
if du[0] <= 0 < du[-1]:
    t0z = brentq(lambda z: float(sd(z)), tt[0], tt[-1])
    log(f'   d_u crosses zero at t = {t0z:.5f} (mu = {np.exp(t0z):.4e}); D5 crosses at t* = {t:.5f}')
OUT['d_u_zero'] = t0z


def solve(fun, a, b_):
    """the root of fun on [a, b_] scanning a fine grid first (fun may be undefined: None)."""
    grid = np.linspace(a, b_, 4001)
    vals = [fun(z) for z in grid]
    for i in range(len(grid) - 1, 0, -1):
        if vals[i] is not None and vals[i - 1] is not None and vals[i]*vals[i - 1] <= 0:
            return brentq(lambda z: fun(z), grid[i - 1], grid[i])
    return None


tlow = (t0z + 1e-9) if t0z is not None else t
choices = {}


def g_own(z):
    dep, d_, m_, ph = depth_at(z)
    return None if ph is None else z - t - np.log(ph/xD5)


def g_phi(z):
    dep, d_, m_, ph = depth_at(z)
    return None if ph is None else z - np.log(ph)


def g_mphys(z):
    dep, d_, m_, ph = depth_at(z)
    return None if ph is None else z - 0.5*np.log(-2*m_)


for nm, fun in (('own scale (field/scale of D5, the test)', g_own), ('mu = phi*', g_phi),
                ('mu = m_phys = sqrt(-2 m_u^2)', g_mphys)):
    z = solve(fun, tlow, 0.0)
    if z is None:
        choices[nm] = dict(t=None)
        log(f'   {nm}: no root in [{tlow:.3f}, 0]')
        continue
    dep, d_, m_, ph = depth_at(z)
    choices[nm] = dict(t=z, d_u=d_, depth=dep, ratio=abs(dep)/abs(VD5), phi=ph)
    log(f'   {nm}: t = {z:+.5f} (mu = {np.exp(z):.4e}), d_u {d_:.4e}, depth {dep:+.5e}, ratio {abs(dep)/abs(VD5):.4g}')
for nm, z in (('mu0', 0.0), ('mu*', t)):
    dep, d_, m_, ph = depth_at(z)
    choices[nm] = dict(t=z, d_u=d_, depth=dep, ratio=(abs(dep)/abs(VD5) if dep else None))
    log(f'   {nm}: t = {z:+.5f}, d_u {d_:.4e}, depth {dep}, ratio {choices[nm]["ratio"]}')
tvs = TVJ['own_scale']
log(f'   the test: own scale t = {tvs["t"]:+.5f}, depth {tvs["point"]["depth_tree"]:+.5e}, ratio {TVJ["ratio_tree_own"]:.4g}')
OUT['scale_choices'] = choices

# ---------------------------------------------------------------- 5. one partial RK4 step to the test's t_phi (optional)
if DO_RK4:
    sys.path.insert(0, str(W))
    import fd23_common as F23  # noqa: E402  (the record engine's flow step; verifies the frozen prefixes)
    eng = R.RC.Engine(R.MODEL.theta, R.MODEL.tauF, R.MODEL.grp, 3, 3, [4, 2, 2])
    tph = float(tvs['t'])
    above = [n for n in nodes if float(np.load(n)['t']) >= tph - 1e-15]
    nd = min(above, key=lambda n: float(np.load(n)['t']))
    lam, Y, g, M, tn = load(nd)
    log(f'5. one partial RK4 step from the node at t = {tn} by h = {tph - tn:+.6f} ...')
    lam, Y, g, M = F23.rk4M_step(eng, lam, Y, g, M, tph - tn)
    c = couplings(lam, M)
    del lam
    m_ = m0*c['U_uu']
    dep = -m_*m_/(16*c['d_u'])
    ph = np.sqrt(-m_/(4*c['d_u']))
    gval = tph - t - np.log(ph/xD5)
    log(f'   at t_phi = {tph:+.6f}: d_u {c["d_u"]:.6e} (spline {float(sd(tph)):.6e}; test {tvs["point"]["d_u"]:.6e}); '
        f'm_u^2 {m_:+.6e} (test {tvs["point"]["m_u2"]:+.6e}); depth {dep:+.6e} (test {tvs["point"]["depth_tree"]:+.6e}); '
        f'g(t_phi) = {gval:+.2e}; ratio {abs(dep)/abs(VD5):.4g}')
    OUT['rk4_at_tphi'] = dict(t=tph, couplings=c, depth=dep, g=gval, ratio=abs(dep)/abs(VD5))
(HERE/f'r5_gw_{MODEL}_{KAP:.2f}.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
