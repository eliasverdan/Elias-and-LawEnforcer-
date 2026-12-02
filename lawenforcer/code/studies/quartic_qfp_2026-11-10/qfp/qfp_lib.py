"""Test QFP common code (protocol working/QFP_PROTOCOL.txt, frozen prefix sha256 f27f964a...31b4).
W1's engine and Test IRU's library are imported read-only."""
import sys, pathlib, hashlib, math
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'working' / 'QFP_PROTOCOL.txt'
FROZEN = 'f27f964a0fa7be109f5e764b45768da6eaeab340b77383aacb7007f0b42831b4'
MARK = b'----- marker: everything above this line is frozen -----'
_b = PROTO.read_bytes()
assert hashlib.sha256(_b[:_b.index(MARK) + len(MARK)]).hexdigest() == FROZEN, 'protocol prefix changed'

IRUDIR = HERE.parents[1] / 'ir_universality_2026-11-09' / 'iru'
sys.path.insert(0, str(IRUDIR))
from iru_lib import IRU, fmin                                     # noqa: E402
from w1_rg import K16                                             # noqa: E402

MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
POINTS = ['P1', 'P2', 'P3', 'P4', 'P0']            # point index = position in this list


def fam_of(fm, pat, y3=Y3):
    return [{'f': fm * PATS[pat][i], 'y': (y3 if i == 2 else 0.0)} for i in range(3)]


class QFP:
    def __init__(self):
        self.u = IRU(); self.w = self.u.w; self.K = self.u.K
        self.Gm = self.u.Gm; self.cN = self.u.cN; self.nN = float(np.linalg.norm(self.cN)); self.Q = self.u.Q
        self._up = None

    def up(self):
        if self._up is None:
            self._up = self.w.run_up(MR, G0, fam_of(0.5, 'D'), 1.0e16)
        return self._up

    def couplings(self, name):
        """(g, fam) at a reference point, or for 'scan:<fmax>'."""
        if name == 'P1': return dict(G0), fam_of(0.5, 'D')
        if name == 'P2': return dict(G0), fam_of(0.3, 'H')
        if name == 'P3': return dict(G0), fam_of(0.9, 'D')
        if name == 'P0': return dict(G0), fam_of(0.0, 'D', 0.0)
        if name == 'P4': return self.at_mu(1.0e16)
        if name.startswith('scan:'): return dict(G0), fam_of(float(name[5:]), 'D')
        raise KeyError(name)

    def at_mu(self, mu):
        su = self.up(); g, fam = self.w.unpack(su.sol(math.log(mu))); return g, fam

    def Feng(self, c, g, fam):
        return K16 * self.w.beta_c(np.asarray(c, float), g, fam)

    def system(self, g, fam):
        """(s, d): F(c) = 0.5 Gm(c,c) + d*c + s, read off the engine. Asserts the linear part is diagonal."""
        K = self.K; s = self.Feng(np.zeros(K), g, fam)
        I = np.eye(K); Lin = np.array([(self.Feng(I[k], g, fam) - self.Feng(-I[k], g, fam)) / 2 for k in range(K)]).T
        d = np.diag(Lin).copy()
        assert np.abs(Lin - np.diag(d)).max() < 1e-9 * max(1.0, np.abs(d).max()), 'linear part not diagonal'
        return s, d

    def F(self, c, s, d):
        return 0.5 * np.einsum('mkl,k,l->m', self.Gm, c, c) + d * c + s

    def J(self, c, d):
        return np.einsum('mkl,l->mk', self.Gm, c) + np.diag(d)

    def reduced(self, W, s, d):
        """closures in W-coordinates: FW(x), JW(x); and the invariance residuals (K-inv)."""
        Q = self.Q[W]; GW = np.einsum('mkl,mi,kj,lh->ijh', self.Gm, Q, Q, Q, optimize=True)
        DW = Q.T @ (d[:, None] * Q); sW = Q.T @ s
        FW = lambda x: 0.5 * np.einsum('ijh,j,h->i', GW, x, x) + DW @ x + sW
        JW = lambda x: np.einsum('ijh,j->ih', GW, x) + DW
        res_s = float(np.linalg.norm(s - Q @ sW) / max(np.linalg.norm(s), 1e-300))
        X = d[:, None] * Q
        res_d = float(np.linalg.norm(X - Q @ (Q.T @ X)) / max(np.linalg.norm(X), 1e-300))
        return FW, JW, res_s, res_d

    def stability(self, c, d, W):
        Q = self.Q[W]; ev = np.linalg.eigvals(Q.T @ self.J(c, d) @ Q)
        tol = 1e-8 * np.abs(ev).max()
        return dict(n_unstable=int((ev.real <= tol).sum()), min_re=float(ev.real.min()), max_abs=float(np.abs(ev).max()),
                    stable=bool((ev.real > tol).all()), ev_re=sorted(float(z) for z in ev.real))
