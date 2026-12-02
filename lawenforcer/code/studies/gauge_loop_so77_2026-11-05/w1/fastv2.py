"""Faster evaluator of V = c.I(phi) with identical slot pairs compressed to Sym^2 coordinates, and an L-BFGS multistart
on the unit sphere (deviation D1 of the W1 protocol)."""
import numpy as np
from scipy.optimize import minimize

def sym_iso(d):
    """isometry S: Sym^2(C^d) coordinates -> C^d (x) C^d, columns (e_i e_j + e_j e_i)/sqrt2 (i<j), e_i e_i."""
    cols = []
    for i in range(d):
        for j in range(i, d):
            v = np.zeros((d, d))
            if i == j: v[i, i] = 1.0
            else: v[i, j] = v[j, i] = 1 / np.sqrt(2)
            cols.append(v.reshape(-1))
    return np.array(cols).T

class FastV2:
    def __init__(self, w1, c):
        self.C = w1.C
        types = {}
        for (slots, T, part), cm in zip(w1.dense, c):
            w = cm if part == 're' else -1j * cm
            types[slots] = types.get(slots, 0) + w * T
        self.items = []
        cache = {}
        for slots, T in types.items():
            if np.abs(T).max() == 0:
                continue
            same12 = slots[0] == slots[1]; same34 = slots[2] == slots[3]
            if same12: T = 0.5 * (T + T.transpose(1, 0, 2, 3))
            if same34: T = 0.5 * (T + T.transpose(0, 1, 3, 2))
            d = T.shape
            S12 = cache.setdefault(d[0], sym_iso(d[0])) if same12 else None
            S34 = cache.setdefault(d[2], sym_iso(d[2])) if same34 else None
            Tm = T.reshape(d[0] * d[1], d[2] * d[3])
            if same12: Tm = S12.T @ Tm
            if same34: Tm = Tm @ S34
            self.items.append((slots, d, same12, same34, S12, S34, Tm))

    def _z(self, Phi):
        out = {}
        for name, nc in self.C.fields:
            o = self.C.off[name]
            out[name] = (Phi[:, o:o + nc] + 1j * Phi[:, o + nc:o + 2 * nc]) / np.sqrt(2)
        return out

    @staticmethod
    def _pack(u1, u2, same):
        if not same:
            return (u1[:, :, None] * u2[:, None, :]).reshape(u1.shape[0], -1)
        d = u1.shape[1]
        iu, ju = np.triu_indices(d)
        wgt = np.where(iu == ju, 1.0, np.sqrt(2.0))
        return u1[:, iu] * u1[:, ju] * wgt

    @staticmethod
    def _unpack(Ar, d1, d2, same):
        """Ar: (B, n_r) in Sym^2 coords (dual side) -> full (B, d1, d2) symmetric matrix with the isometry S."""
        B = Ar.shape[0]
        if not same:
            return Ar.reshape(B, d1, d2)
        iu, ju = np.triu_indices(d1)
        wgt = np.where(iu == ju, 1.0, 1 / np.sqrt(2.0))
        M = np.zeros((B, d1, d1), dtype=Ar.dtype)
        M[:, iu, ju] = Ar * wgt
        M[:, ju, iu] = Ar * wgt
        return M

    def val_grad(self, Phi):
        Z = self._z(Phi); B = Phi.shape[0]
        V = np.zeros(B); G = np.zeros_like(Phi)
        for slots, d, s12, s34, S12, S34, Tm in self.items:
            u = [Z[f].conj() if cj else Z[f] for f, cj in slots]
            W12 = self._pack(u[0], u[1], s12); W34 = self._pack(u[2], u[3], s34)
            A = W12 @ Tm
            V += np.real(np.sum(A * W34, axis=1))
            Bm = W34 @ Tm.T
            Af = self._unpack(A, d[2], d[3], s34); Bf = self._unpack(Bm, d[0], d[1], s12)
            gs = [np.einsum('bij,bj->bi', Bf, u[1]), np.einsum('bij,bi->bj', Bf, u[0]),
                  np.einsum('bkl,bl->bk', Af, u[3]), np.einsum('bkl,bk->bl', Af, u[2])]
            for s, (f, cj) in enumerate(slots):
                o = self.C.off[f]; nc = self.C.nc[f]
                g = gs[s] / np.sqrt(2)
                G[:, o:o + nc] += g.real
                G[:, o + nc:o + 2 * nc] += (g.imag if cj else -g.imag)
        return V, G

def sphere_min_lbfgs(fv, starts, keepP=None, gtol=1e-13, ftol=1e-16):
    """L-BFGS-B from every start on f(p) = V(p/|p|) + (|p|^2 - 1)^2. keepP: boolean mask of coordinates frozen at
    zero (P2 reading). Returns list of (value, unit vector) sorted ascending."""
    out = []
    for s in starts:
        x0 = s / np.linalg.norm(s)
        def obj(p):
            r = np.sqrt(p @ p); q = p / r
            v, gr = fv.val_grad(q[None, :]); v = v[0]; gr = gr[0]
            gp = (gr - (gr @ q) * q) / r
            g = gp + 4 * (r * r - 1) * p
            if keepP is not None:
                g = g.copy(); g[keepP] = 0.0
            return v + (r * r - 1)**2, g
        res = minimize(obj, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=20000, gtol=gtol, ftol=ftol))
        q = res.x / np.linalg.norm(res.x)
        out.append((fv.val_grad(q[None, :])[0][0], q))
    out.sort(key=lambda z: z[0])
    return out
