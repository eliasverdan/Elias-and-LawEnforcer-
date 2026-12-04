"""Referee check r12 (second pass): the fixed-T competitor search of r6 for A3's Test BAU textures, whose kappa_ref
multi-starts (e3f_multistart_run6) have only 1-2 of 54 starts on D5's orbit.

The N1 potential of a BAU texture is assembled here from the STORED ENGINE TENSORS of P-H, B(0), A(1) and A(0.5) with
the referee's own (rho_M, c) weights (as r4; not from A3's basis files), and compared with A3's multi-start input
(MS_A3_<name>_H.npy, its portal and u). Then: own tuning on the D5 ray and the sphere search (r6's starts and radii).
Usage: python r12_a3_sphere_search.py <run_id> <BAU texture name> [...]
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r_common as R  # noqa: E402
import r_full as RF  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

T0 = time.time()
RUN = sys.argv[1]
NAMES = sys.argv[2:]
KAP = 1.07
JS = HERE/f'r12_a3_sphere_search_run{RUN}.json'
OUT = dict(numpy=np.__version__, textures={})
A3 = json.loads((R.WORK/'e3f_a3_reduction_scan_run1.json').read_text(encoding='utf-8'))['textures']
TASKS = {t['texture']: t for t in json.loads((R.WORK/'e3f_a3_tasks_run1.json').read_text(encoding='utf-8'))}
BASIS = ['P-H', 'B(0)', 'A(1)', 'A(0.5)']
mu0, w = R.CFG['R']
t = float(np.log(w/mu0))
s_ = t/R.P16


def log(s):
    print(f'{s}  [{time.time() - T0:.0f} s]', flush=True)


def load(n, fn):
    return np.load(R.E3F/R.SUB[n]/fn)


rcb = {n: R.own_texture(n)[1:] for n in BASIS}
Minv = np.linalg.inv(np.array([[rcb[n][0]**2, rcb[n][1]**2, 1.0, rcb[n][0]] for n in BASIS]))
M2inv = np.linalg.inv(np.array([[1.0, 1.0], [rcb['A(1)'][0]**2, rcb['A(1)'][0]]]))


def own_LH(rho, c):
    wP = np.array([rho**2, c**2, 1.0, rho]) @ Minv
    wQ = np.array([rho**2, rho]) @ M2inv
    LH = rho*load('P-H', 'spec_H.npy')
    LH += KAP*rho*load('P-H', 'X_H.npy')
    for wk, n in zip(wP, BASIS):
        LH += s_*wk*load(n, 'P_H.npy')
    LH += s_*KAP*wQ[0]*load('P-H', 'Q_H.npy')
    LH += s_*KAP*wQ[1]*load('A(1)', 'Q_H.npy')
    LH += s_*KAP*KAP*rho**2*load('P-H', 'R_H.npy')
    return LH


def own_u(rho):
    B0h, dBh = R.engine_B('P-H')
    B0a, dBa = R.engine_B('A(1)')
    ra = rcb['A(1)'][0]
    Bk = np.zeros((3, 3))
    for Bh, Ba, wt in ((B0h, B0a, 1.0), (dBh, dBa, KAP)):
        X = (Bh[:2, :2] - Ba[:2, :2])/(1.0 - ra)
        Y = Bh[:2, :2] - X
        Bk[:2, :2] += wt*(rho*X + Y)
    u = (np.eye(3) + t*Bk/R.P16) @ np.array([1.0, 1.0, 0.0])
    return float(u[0]), float(u[1])


class Pot:
    def __init__(self, LH, u10, u6, portal, fhat):
        self.LH, self.Pf = LH, portal.reshape(64, 5184)
        self.M = u10*R.P10 + u6*R.P6
        self.yh2 = 8*R.g2*np.asarray(fhat, float)**2
        self.mu2, self.mu02 = w*w, mu0*mu0
        self.gg = np.array([R.g]*18)

    def V_grad(self, q, m0):
        qq = np.kron(q, q)
        Lq = self.LH @ qq
        L2 = Lq.reshape(72, 72)
        Mq = self.M @ q
        V = 0.5*m0*float(q @ Mq) + float(qq @ Lq)/24
        gr = m0*Mq + L2 @ q/6
        x, U = np.linalg.eigh(m0*self.M + L2/2)
        V += float(np.sum(R.cw(x, self.mu2, *R.SC)))
        Wm = (U*R.cwd(x, self.mu2, *R.SC)) @ U.T
        gr = gr + (Wm.reshape(-1) @ self.LH).reshape(72, 72) @ q
        Vv = np.einsum('xab,b->xa', RF.AX, q)
        e, Uv = np.linalg.eigh(np.outer(self.gg, self.gg)*(Vv @ Vv.T))
        V += float(np.sum(R.cw(e, self.mu2, *R.VE)))
        Fm = (Uv*R.cwd(e, self.mu2, *R.VE)) @ Uv.T
        gr = gr + 2*np.einsum('xab,xa->b', RF.AX, (self.gg[:, None]*Fm*self.gg[None, :]) @ Vv)
        H = R.H_of(q)
        G = H @ H.conj().T
        eg, Ug = np.linalg.eigh(G)
        X = self.yh2[:, None]*eg[None, :]
        V += float(np.sum(R.cw(X, self.mu2, *R.FE)))
        dF = np.sum(self.yh2[:, None]*R.cwd(X, self.mu2, *R.FE), axis=0)
        gr = gr + RF.dtr(H, (Ug*dF) @ Ug.conj().T)
        X0 = np.clip(X - self.mu02, 0, None)
        V += R.KW*float(np.sum(X0**2))
        dW = np.sum(2*R.KW*X0*self.yh2[:, None], axis=0)
        gr = gr + RF.dtr(H, (Ug*dW) @ Ug.conj().T)
        Kp = (self.Pf @ qq).reshape(8, 8)/2
        ep, Up = np.linalg.eigh(Kp)
        V += float(np.sum(R.cw(ep, self.mu2, *R.SC)))
        Fp = (Up*R.cwd(ep, self.mu2, *R.SC)) @ Up.T
        gr = gr + (Fp.reshape(64) @ self.Pf).reshape(72, 72) @ q
        return V, gr

    def radial(self, m0, r):
        qh = R.q_of(R.DIRS['D5'])
        return self.V_grad(r*qh, m0)[1] @ qh


for name in NAMES:
    a3 = A3[name]
    task = TASKS[name]
    rho, c, fhat = a3['rho_M'], a3['c'], np.array(a3['fhat'])
    LH = own_LH(rho, c)
    LHt = np.load(task['LH'])
    dLH = float(np.max(np.abs(LH - LHt))/np.max(np.abs(LHt)))
    del LHt
    portal = c*load('P-H', 'portal.npy')
    dP = float(np.max(np.abs(portal - np.load(task['portal'])))/np.max(np.abs(portal)))
    u10, u6 = own_u(rho)
    du = max(abs(u10 - task['u'][0]), abs(u6 - task['u'][1]))
    pot = Pot(LH, u10, u6, portal, fhat)
    r_w = w/np.sqrt(pot.yh2.max())
    from scipy.optimize import brentq
    qh = R.q_of(R.DIRS['D5'])
    Q = float(np.kron(qh, qh) @ (LH @ np.kron(qh, qh)))/24
    A2 = 0.5*float(qh @ pot.M @ qh)
    mLL = -2*Q*r_w**2/A2
    D = max(abs(mLL), 1e-3)
    grid = np.linspace(mLL - 4*D, mLL + 4*D, 41)
    f = [pot.radial(m, r_w) for m in grid]
    roots = [brentq(lambda m: pot.radial(m, r_w), grid[i], grid[i + 1], xtol=1e-18, rtol=1e-15)
             for i in range(len(grid) - 1) if f[i]*f[i + 1] < 0]
    m0 = min(roots, key=lambda x: abs(x - mLL))
    VD = pot.V_grad(r_w*qh, m0)[0]
    log(f"{name} (rho {rho:.4f}, c {c:.4f}): own LH vs A3's {dLH:.1e}, portal {dP:.1e}, u {du:.1e}; own m0^2 {m0:+.6e} "
        f"(A3 {a3['kref']['m0sq']:+.6e}; roots {len(roots)}), V_D5 {VD:+.6e}")
    rng = np.random.default_rng(4242)
    scale = abs(VD)
    named = [k for k in R.DIRS if k != 'D5']
    best_off, spheres = None, []
    for rr in (0.5, 0.75, 0.9, 1.0, 1.1, 1.3, 1.6):
        sR = np.sqrt(2)*rr*r_w
        starts = [('gauss%d' % i, rng.normal(size=72)) for i in range(8)]
        for k in named:
            x = R.q_of(R.DIRS[k])
            starts.append((k, x/np.linalg.norm(x) + 0.1*rng.normal(size=72)/np.sqrt(72)))
        starts.append(('D5', qh/np.linalg.norm(qh) + 0.05*rng.normal(size=72)/np.sqrt(72)))
        rows = []
        for nm, x0 in starts:
            def fun(x):
                nx = np.linalg.norm(x)
                xh = x/nx
                V, gq = pot.V_grad(sR*xh, m0)
                return V/scale, (sR/nx)*(gq - xh*(xh @ gq))/scale
            res = minimize(fun, x0, jac=True, method='L-BFGS-B',
                           options=dict(maxiter=3000, ftol=1e-15, gtol=1e-12, maxls=50))
            cl = RF.classify(sR*res.x/np.linalg.norm(res.x), pot.yh2.max(), pot.mu02)
            rows.append(dict(start=nm, V=float(res.fun*scale), dV_rel=float(res.fun - VD/scale), **cl))
        rows.sort(key=lambda x: x['V'])
        off = [x for x in rows if not x['D5_orbit']]
        if off and (best_off is None or off[0]['V'] < best_off['V']):
            best_off = dict(off[0], r_over_rw=rr)
        spheres.append(dict(r_over_rw=rr, n_on_D5=sum(1 for x in rows if x['D5_orbit']), best=rows[0]))
        log(f"  r = {rr:.2f} r_w: {spheres[-1]['n_on_D5']}/{len(rows)} on D5's orbit; lowest dV/|V_D5| "
            f"{rows[0]['dV_rel']:+.4e}; lowest off D5: " + (f"{off[0]['dV_rel']:+.4e}" if off else 'none'))
    OUT['textures'][name] = dict(rho_M=rho, c=c, LH_dev=dLH, portal_dev=dP, u_dev=du, m0sq=m0, V_D5=VD, spheres=spheres,
                                 best_off_D5=best_off, D7_on_sampled_spheres=bool(best_off is None or best_off['V'] > VD))
    log(f"{name}: D7 on the sampled spheres {OUT['textures'][name]['D7_on_sampled_spheres']}")
    JS.write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
    del LH, pot
log('done')
