"""Scoping LGV: a batched re-implementation of Check VC's V_F (convention F) and its gradient on X.

Exactly the same formula as vc_common.Sub.V_and_grad(y, 'F') (tree quartic + m_t^2 doublet term + one-loop CW over all
248 scalars, 21 vectors, 48 fermions), rearranged for speed:
 - the 248 x 248 scalar mass matrix on X is block diagonal (18 blocks, sizes 28 x4, 12 x6, 8 x8: the union support of
   the G bilinears after dropping round-off entries |G| <= 1e-13 max|G|, which otherwise glue the blocks together);
   each block is built from its own slice of G and diagonalised in a batched eigh;
 - the vector matrix uses only the rows of Ua that are non-zero;
 - everything is vectorised over a batch of W field points.
Not an approximation: agreement with the exact engine is a control (C0) at random points, to round-off.
"""
import math
import numpy as np

K64 = 1.0 / (64 * math.pi ** 2)
G_CUT = 1e-13


class Fast:
    def __init__(self, P, VC):
        self.P = P; D = VC.DIM; self.D = D; N = VC.N
        self.mu2 = P.mu2; self.mt2 = float(P.mt2)
        G = P.G.copy()
        self.g_cut = G_CUT * float(np.abs(G).max())
        self.g_dropped_max = float(np.abs(G[np.abs(G) <= self.g_cut]).max())
        G[np.abs(G) <= self.g_cut] = 0.0         # round-off entries (|G| <= 1e-13 max|G|) dropped: they only glue blocks
        S = np.zeros((N, N), bool)
        for a in range(D):
            for b in range(D):
                S |= np.abs(G[a, b]) > 0.0
        S |= np.diag(VC.PDN > 0)
        from scipy.sparse.csgraph import connected_components
        nc, lab = connected_components(S.astype(int), directed=False)
        self.groups = []                     # (size, blocks, G pair slices, diag mt2 mask, pair a, pair b, weights)
        sizes = np.bincount(lab)
        for n in sorted(set(sizes.tolist()), reverse=True):
            blks = [np.where(lab == k)[0] for k in range(nc) if sizes[k] == n]
            Gs = np.stack([G[:, :, I][:, :, :, I] for I in blks], axis=2)        # (D, D, nblk, n, n)
            Gs = Gs.reshape(D * D, len(blks) * n * n)
            dm = np.stack([VC.PDN[I] for I in blks])                               # (nblk, n)
            # keep only the pairs a <= b whose slice is non-zero (G_ab = G_ba); weight 2 for a < b in the mass matrix
            pr = [(a, b) for a in range(D) for b in range(a, D) if np.any(Gs[a * D + b] != 0.0)]
            ia = np.array([a for a, b in pr]); ib = np.array([b for a, b in pr])
            Gp = np.ascontiguousarray(Gs[ia * D + ib])
            cw = np.where(ia == ib, 1.0, 2.0)
            self.groups.append((n, blks, Gp, dm, ia, ib, cw))
        self.block_sizes = sorted(sizes.tolist(), reverse=True)
        self.T4 = np.ascontiguousarray(P.T4.reshape(D * D, D * D))
        self.dmask = VC.DMASK.copy()
        rows = np.where(np.abs(P.Ua).sum(axis=(0, 2)) > 0)[0]
        self.Ua = np.ascontiguousarray(P.Ua[:, rows, :])                           # (D, nr, 21)
        self.Fa = [np.ascontiguousarray(F) for F in P.Fa]                          # per family (D, 16, 16) complex

    def _cw(self, m2, cst):
        a = np.abs(m2); ok = a > 1e-30
        L = np.log(np.where(ok, a, 1.0) / self.mu2)
        v = np.where(ok, m2 * m2 * (L - cst), 0.0)
        d = np.where(ok, m2 * (2 * L - 2 * cst + 1), 0.0)
        return v, d

    def VG(self, Y):
        """Y (W, D) -> V (W,), grad (W, D)."""
        Y = np.atleast_2d(Y); W, D = Y.shape
        yy = (Y[:, :, None] * Y[:, None, :]).reshape(W, D * D)
        Z = yy @ self.T4                                                           # (W, D*D)
        V = (Z * yy).sum(1) / 12.0 + 0.5 * self.mt2 * ((Y * Y) @ self.dmask)
        g = np.einsum('wcd,wd->wc', Z.reshape(W, D, D), Y) / 3.0 + self.mt2 * self.dmask * Y
        Tg = np.zeros((W, D * D))
        for n, blks, Gp, dm, ia, ib, cw in self.groups:
            nb = len(blks)
            M = ((Y[:, ia] * Y[:, ib] * cw) @ Gp).reshape(W, nb, n, n)
            idx = np.arange(n)
            M[:, :, idx, idx] += self.mt2 * dm[None]
            M = 0.5 * (M + M.transpose(0, 1, 3, 2))
            w, U = np.linalg.eigh(M)
            v, f = self._cw(w, 1.5)
            V += K64 * v.sum(axis=(1, 2))
            Wm = (U * (K64 * f)[:, :, None, :]) @ U.transpose(0, 1, 3, 2)
            Tp = Wm.reshape(W, nb * n * n) @ Gp.T                                 # (W, npairs)
            Tg[:, ia * D + ib] += Tp                                               # (indices unique)
            off = ia != ib
            Tg[:, ib[off] * D + ia[off]] += Tp[:, off]
        g += 2.0 * np.einsum('wab,wb->wa', Tg.reshape(W, D, D), Y)
        Uv = np.einsum('wa,aig->wig', Y, self.Ua, optimize=True)                  # (W, nr, 21)
        Mv = np.einsum('wig,wih->wgh', Uv, Uv, optimize=True)
        Mv = 0.5 * (Mv + Mv.transpose(0, 2, 1))
        wv, Vv = np.linalg.eigh(Mv)
        v, f = self._cw(wv, 5.0 / 6.0)
        V += 3 * K64 * v.sum(1)
        Wv = (Vv * (3 * K64 * f)[:, None, :]) @ Vv.transpose(0, 2, 1)
        g += 2.0 * np.einsum('aig,wig->wa', self.Ua, Uv @ Wv, optimize=True)
        for Fa in self.Fa:
            F = np.einsum('wa,aij->wij', Y.astype(complex), Fa, optimize=True)
            A = F @ np.conj(F.transpose(0, 2, 1))
            A = 0.5 * (A + np.conj(A.transpose(0, 2, 1)))
            wf, Vf = np.linalg.eigh(A)
            v, f = self._cw(wf, 1.5)
            V += -2 * K64 * v.sum(1)
            Wf = (Vf * (-2 * K64 * f)[:, None, :]) @ np.conj(Vf.transpose(0, 2, 1))
            X = np.conj(F.transpose(0, 2, 1)) @ Wf
            g += 2.0 * np.real(np.einsum('wij,aji->wa', X, Fa, optimize=True))
        return V, g
