"""Referee's own N2 potential for E3F (F6, N2 branch), on rays and on the full arena, built on r_common's conventions.

From the test it takes only the stored N2 flow output: the run H block N2_<key>_H.npy, the run portal
N2_<key>_portal.npy, and from e3f_engine_n2_run*.json the block-mass factors u = (u10, u6, uphi), g(w) and the run
Majorana singular values yhat(w). Everything else is re-derived (F6):
  V_N2(q) = (m0/2) q.M q + LH q^4/24 + sum f_s(eig(m0 M + K(q))) + vectors(g4(w), gR(w)) + fermions(yhat(w))
            + bidoublet(m_phi^2 = uphi m0 + eig K_phi(q)) + wall(yhat at the matching scale, mu0),
  M = u10 P10 + u6 P6; r_w = w/yhat_max(matching scale) (F5), or w/(sqrt8 g) (Q8's scale).
"""
import json
import numpy as np
import r_common as R


def flows():
    out = {}
    for p in sorted(R.WORK.glob('e3f_engine_n2_run*.json')):
        if 'STOPPED' in p.name or 'FAILED' in p.name:
            continue
        d = json.loads(p.read_text(encoding='utf-8'))
        for nm, rec in d.get('textures', {}).items():
            for key, fl in rec.get('flows', {}).items():
                out.setdefault(nm, {})[key] = dict(fl, source=p.name)
    return out


def vec_m2_2(H, g4, gR):
    gg = np.array([g4]*15 + [gR]*3)
    X = np.array([T @ H + H @ T.T for T in R.GENS]).reshape(18, 64)
    return np.linalg.eigvalsh(2*np.outer(gg, gg)*np.real(np.conj(X) @ X.T))


def contract_n2(tex, key, dirs=None):
    dirs = dirs or (['D5'] + R.RAYS)
    cache = R.REFD/f'contrN2_{R.SUB[tex]}_{key}.npz'
    if cache.exists():
        return np.load(cache, allow_pickle=True)['data'][()]
    d = R.E3F/R.SUB[tex]
    A = np.load(d/f'N2_{key}_H.npy')
    out = {'H': {}, 'portal_mu': {}}
    for k in dirs:
        qh = R.q_of(R.DIRS[k])
        qq = np.kron(qh, qh)
        Aq = A @ qq
        out['H'][k] = (float(qq @ Aq)/24, Aq.reshape(72, 72)/2)
    del A
    P = np.load(d/f'N2_{key}_portal.npy').reshape(64, 5184)
    for k in dirs:
        qh = R.q_of(R.DIRS[k])
        out['portal_mu'][k] = np.linalg.eigvalsh((P @ np.kron(qh, qh)).reshape(8, 8)/2)
    np.savez(cache, data=np.array(out, dtype=object))
    return out


class N2Ray(R.N1Ray):
    """Same evaluation as R.N1Ray (V, dV, d2V, V0), with N2's inputs."""

    def __init__(self, tex, direction, contr, fl, r_w=None, pieces=('hloop', 'vec', 'ferm', 'phi', 'wall')):
        mu0, w = R.CFG['R']
        self.mu2, self.mu02, self.t = w*w, mu0*mu0, float(np.log(w/mu0))
        f0, rho, c = R.own_texture(tex)
        self.fhat, self.rho, self.c = f0, rho, c
        yh2_0 = 8*R.g2*f0**2                                   # matching-scale yhat^2 (wall, r_w)
        self.r_w = w/np.sqrt(yh2_0.max()) if r_w is None else r_w
        self.Q, self.K = contr['H'][direction]
        u = fl['u']
        self.u10, self.u6, self.uphi = float(u[0]), float(u[1]), float(u[2])
        self.M = self.u10*R.P10 + self.u6*R.P6
        Hh = R.DIRS[direction]
        qh = R.q_of(Hh)
        self.A2 = 0.5*float(qh @ self.M @ qh)
        g4, gR = float(fl['g_w'][0]), float(fl['g_w'][2])
        ev = vec_m2_2(Hh, g4, gR)
        ev[np.abs(ev) < 1e-12*max(1.0, np.max(np.abs(ev)))] = 0.0
        self.v = ev
        eg = np.linalg.eigvalsh(Hh @ Hh.conj().T)
        eg[np.abs(eg) < 1e-12] = 0.0
        yw = np.asarray(fl['yhat_w'], float)
        self.f = ((yw**2)[:, None]*eg[None, :]).ravel()          # loop: run Yukawas
        self.f_wall = (yh2_0[:, None]*eg[None, :]).ravel()       # wall: matching-scale Yukawas
        mu = np.array(contr['portal_mu'][direction])
        mu[np.abs(mu) < 1e-12*max(1.0, np.max(np.abs(mu)))] = 0.0
        self.mu = mu
        self.pieces = set(pieces)
        self.mphi = self.uphi

    # the wall uses the matching-scale Yukawas (F6)
    def V(self, m0, r):
        V = super().V(m0, r)
        if 'wall' in self.pieces:
            x_loop = np.clip(self.f*r*r - self.mu02, 0, None)
            x_wall = np.clip(self.f_wall*r*r - self.mu02, 0, None)
            V += R.KW*float(np.sum(x_wall**2)) - R.KW*float(np.sum(x_loop**2))
        return V

    def dV(self, m0, r):
        d = super().dV(m0, r)
        if 'wall' in self.pieces:
            x_loop = np.clip(self.f*r*r - self.mu02, 0, None)
            x_wall = np.clip(self.f_wall*r*r - self.mu02, 0, None)
            d += R.KW*float(np.sum(2*x_wall*2*self.f_wall*r)) - R.KW*float(np.sum(2*x_loop*2*self.f*r))
        return d


def rc_n2(tex, key, fl, r_w=None, rays=None):
    rays = R.RAYS if rays is None else rays
    contr = contract_n2(tex, key)
    D5 = N2Ray(tex, 'D5', contr, fl, r_w=r_w)
    rw = D5.r_w
    m0, roots = R.tune(D5, rw, n=161)
    out = dict(key=key, tuned=m0 is not None, roots=[float(x) for x in roots], r_w=float(rw))
    if m0 is None:
        out.update(RC=False, fail='no root')
        return out
    VD, d2, V0 = D5.V(m0, rw), D5.d2V(m0, rw), D5.V0(m0)
    mins = {}
    for k in rays:
        Vm, rm = R.ray_min(N2Ray(tex, k, contr, fl, r_w=rw), m0, rw, n=400)
        mins[k] = (Vm, rm/rw)
    fails = []
    if not d2 > 0:
        fails.append('D5 not a vacuum')
    if not VD < V0:
        fails.append('symmetric point below D5')
    for k, (Vm, _) in mins.items():
        if not Vm > VD:
            fails.append(f'{k} below D5')
    out.update(m0sq=float(m0), V_D5=float(VD), d2=float(d2), V0=float(V0), dV0=float(VD - V0), mins=mins, RC=not fails,
               fail='; '.join(fails), uphi=D5.uphi, mphi2=float(D5.uphi*m0), Q_D5=float(D5.Q))
    return out


class FullPotN2:
    """Full-arena N2 potential with analytic gradient (as r_full.FullPot, N2 inputs)."""

    def __init__(self, tex, key, fl):
        import r_full as RF
        self.RF = RF
        mu0, w = R.CFG['R']
        self.mu2, self.mu02 = w*w, mu0*mu0
        f0, _, _ = R.own_texture(tex)
        self.yh2_0 = 8*R.g2*f0**2
        self.yh2 = np.asarray(fl['yhat_w'], float)**2
        self.r_w = w/np.sqrt(self.yh2_0.max())
        self.LH = np.load(R.E3F/R.SUB[tex]/f'N2_{key}_H.npy')
        self.Pf = np.load(R.E3F/R.SUB[tex]/f'N2_{key}_portal.npy').reshape(64, 5184)
        u = fl['u']
        self.uphi = float(u[2])
        self.M = float(u[0])*R.P10 + float(u[1])*R.P6
        self.gg = np.array([float(fl['g_w'][0])]*15 + [float(fl['g_w'][2])]*3)

    def V_grad(self, q, m0):
        RF = self.RF
        qq = np.kron(q, q)
        Lq = self.LH @ qq
        L2 = Lq.reshape(72, 72)
        Mq = self.M @ q
        V = 0.5*m0*float(q @ Mq) + float(qq @ Lq)/24
        gr = m0*Mq + L2 @ q/6
        x, U = np.linalg.eigh(m0*self.M + L2/2)
        V += float(np.sum(R.cw(x, self.mu2, *R.SC)))
        W = (U*R.cwd(x, self.mu2, *R.SC)) @ U.T
        gr = gr + (W.reshape(-1) @ self.LH).reshape(72, 72) @ q
        Vv = np.einsum('xab,b->xa', RF.AX, q)
        M2 = np.outer(self.gg, self.gg)*(Vv @ Vv.T)
        e, Uv = np.linalg.eigh(M2)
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
        X0 = np.clip(self.yh2_0[:, None]*eg[None, :] - self.mu02, 0, None)
        V += R.KW*float(np.sum(X0**2))
        dW = np.sum(2*R.KW*X0*self.yh2_0[:, None], axis=0)
        gr = gr + RF.dtr(H, (Ug*dW) @ Ug.conj().T)
        Kp = (self.Pf @ qq).reshape(8, 8)/2
        ep, Up = np.linalg.eigh(self.uphi*m0*np.eye(8) + Kp)
        V += float(np.sum(R.cw(ep, self.mu2, *R.SC)))
        Fp = (Up*R.cwd(ep, self.mu2, *R.SC)) @ Up.T
        gr = gr + (Fp.reshape(64) @ self.Pf).reshape(72, 72) @ q
        return V, gr
