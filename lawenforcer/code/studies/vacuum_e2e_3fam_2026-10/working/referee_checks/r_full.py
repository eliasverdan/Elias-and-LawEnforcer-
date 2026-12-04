"""Referee's own full-arena N1 potential with analytic gradient (E3F F6), built on r_common's conventions.

V(q) = (m0/2) q.M q + LH q^4/24 + sum f_s(eig(m0 M + K(q))) + vectors + fermions + bidoublet + wall, M = u10 P10 + u6 P6,
K(q) = (LH qq)/2, bidoublet masses^2 eig(K_phi(q)) (m_phi^2 = 0), LH = spec + kappa X + t (P + kappa Q + kappa^2 R)/16pi^2
accumulated here from the stored tensors (one 5184 x 5184 array in memory).
"""
import numpy as np
import r_common as R


def accumulate_LH(tex, kap, cfgname='R'):
    mu0, w = R.CFG[cfgname]
    t = float(np.log(w/mu0))
    s = t/R.P16
    d = R.E3F/R.SUB[tex]
    LH = None
    for fn, wt in (('spec_H', 1.0), ('X_H', kap), ('P_H', s), ('Q_H', s*kap), ('R_H', s*kap*kap)):
        A = np.load(d/f'{fn}.npy')
        if LH is None:
            LH = wt*A
        else:
            LH += wt*A
        del A
    return LH


# generator matrices in q coordinates: A_X q = q-coords of T_X H + H T_X^T
AX = np.zeros((18, 72, 72))
for X, T in enumerate(R.GENS):
    for b_ in range(72):
        AX[X, :, b_] = R.q_of(T @ R.HB[b_] + R.HB[b_] @ T.T)


def dtr(H, W):
    """d/dq_a tr(W G), G = H H^dag, W Hermitian fixed: 2 Re tr(H^dag W B_a)."""
    M = H.conj().T @ W
    return 2*np.real(np.einsum('ij,aji->a', M, R.HB))


class FullPot:
    def __init__(self, tex, kap, cfgname='R', LH=None):
        mu0, w = R.CFG[cfgname]
        self.mu2, self.mu02, self.t = w*w, mu0*mu0, float(np.log(w/mu0))
        f, rho, c = R.own_texture(tex)
        self.yh2 = 8*R.g2*f**2
        self.r_w = w/np.sqrt(self.yh2.max())
        self.LH = accumulate_LH(tex, kap, cfgname) if LH is None else LH
        B0, dB = R.engine_B(tex)
        u = (np.eye(3) + self.t*(B0 + kap*dB)/R.P16) @ np.array([1.0, 1.0, 0.0])
        self.M = u[0]*R.P10 + u[1]*R.P6
        self.u10, self.u6 = float(u[0]), float(u[1])
        self.Pf = np.load(R.E3F/R.SUB[tex]/'portal.npy').reshape(64, 5184)

    def V_grad(self, q, m0):
        qq = np.kron(q, q)
        Lq = self.LH @ qq
        L2 = Lq.reshape(72, 72)
        Mq = self.M @ q
        V = 0.5*m0*float(q @ Mq) + float(qq @ Lq)/24
        gr = m0*Mq + L2 @ q/6
        # H loop
        x, U = np.linalg.eigh(m0*self.M + L2/2)
        V += float(np.sum(R.cw(x, self.mu2, *R.SC)))
        W = (U*R.cwd(x, self.mu2, *R.SC)) @ U.T
        gr = gr + (W.reshape(-1) @ self.LH).reshape(72, 72) @ q
        # vectors
        Vv = np.einsum('xab,b->xa', AX, q)
        M2 = R.g2*(Vv @ Vv.T)
        e, Uv = np.linalg.eigh(M2)
        V += float(np.sum(R.cw(e, self.mu2, *R.VE)))
        Fm = (Uv*R.cwd(e, self.mu2, *R.VE)) @ Uv.T
        gr = gr + 2*R.g2*np.einsum('xab,xa->b', AX, Fm @ Vv)
        # fermions and wall
        H = R.H_of(q)
        G = H @ H.conj().T
        eg, Ug = np.linalg.eigh(G)
        X = self.yh2[:, None]*eg[None, :]
        V += float(np.sum(R.cw(X, self.mu2, *R.FE)))
        dF = np.sum(self.yh2[:, None]*R.cwd(X, self.mu2, *R.FE), axis=0)
        gr = gr + dtr(H, (Ug*dF) @ Ug.conj().T)
        X0 = np.clip(X - self.mu02, 0, None)
        V += R.KW*float(np.sum(X0**2))
        dW = np.sum(2*R.KW*X0*self.yh2[:, None], axis=0)
        gr = gr + dtr(H, (Ug*dW) @ Ug.conj().T)
        # bidoublet (m_phi^2 = 0)
        Kp = (self.Pf @ qq).reshape(8, 8)/2
        ep, Up = np.linalg.eigh(Kp)
        V += float(np.sum(R.cw(ep, self.mu2, *R.SC)))
        Fp = (Up*R.cwd(ep, self.mu2, *R.SC)) @ Up.T
        gr = gr + (Fp.reshape(64) @ self.Pf).reshape(72, 72) @ q
        return V, gr


def classify(q, yh2max, mu02):
    H = R.H_of(q)
    s = np.linalg.svd(H, compute_uv=False)
    Uu = np.linalg.svd(H)[0]
    sw = np.linalg.svd(Uu[:, 0].reshape(4, 2), compute_uv=False)**2
    sw = sw/np.sum(sw)
    delta = float(sw[0]*sw[1])
    rank1 = bool(s[1]/s[0] < 1e-4) if s[0] > 0 else False
    G = H @ H.conj().T
    T = float(np.real(np.trace(G)))
    G4 = G.reshape(4, 2, 4, 2)
    col = np.sort(np.linalg.eigvalsh(np.einsum('iaja->ij', G4))/T)[::-1] if T > 0 else np.zeros(4)
    return dict(rank_one=rank1, D5_orbit=bool(rank1 and delta < 1e-6), sigma=(s/s[0]).round(4).tolist()[:4],
                colour=col.round(4).tolist(), wall=bool(yh2max*s[0]**2 > 0.98*mu02), T=T)
