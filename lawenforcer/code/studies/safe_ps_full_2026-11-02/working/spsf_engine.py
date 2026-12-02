"""spsf_engine.py -- explicit Machacek-Vaughn engine for a semisimple gauge group (Test SPS-F, PROTOCOL 2.1).

Weyl fermions psi_i, real scalars phi_a, L = -1/2 Y^a_ij psi_i psi_j phi_a + h.c., kappa = 1/2, couplings in units
alpha_f = g_f^2/16pi^2 and Yh = Y/4pi. Gauge factors are given by Hermitian generators on the full fermion space and
imaginary-antisymmetric generators on the full real scalar space. Yukawas are lists of scipy.sparse matrices.
  b0_f  = 11/3 CA - 2/3 Tr_F C2/d - 1/6 Tr_S C2/d
  b1_ff = 34/3 CA^2 - Tr_F[2 C2^2 + 10/3 CA C2]/d - Tr_S[2 C2^2 + 1/3 CA C2]/d,  b1_fg = -2 Tr_F[C2_f C2_g]/d_f - 2 Tr_S[..]/d_f
  S_f   = Tr_F[C2_f Yh2]/d_f
  dYh^a/dt = 1/2 (Yh2^T Yh^a + Yh^a Yh2) + 2 Yh^b Yh^a+ Yh^b + Y2S_ab Yh^b - 3 (Ch^T Yh^a + Yh^a Ch)
"""
import numpy as np
from scipy import sparse

import spsf_groups as G


class Gauge:
    """factors: list of (name, CA, dG, TF list (nF x nF), TS list (nS x nS))."""

    def __init__(self, factors):
        self.names = [f[0] for f in factors]
        self.CA = {f[0]: float(f[1]) for f in factors}
        self.dG = {f[0]: float(f[2]) for f in factors}
        self.C2F = {f[0]: np.real(sum(t @ t for t in f[3])) for f in factors}
        self.C2S = {f[0]: np.real(sum(t @ t for t in f[4])) for f in factors}

    def b_coefficients(self):
        b0, b1 = {}, {}
        for f in self.names:
            CA, d = self.CA[f], self.dG[f]
            CF, CS = self.C2F[f], self.C2S[f]
            b0[f] = 11 / 3 * CA - 2 / 3 * np.trace(CF) / d - 1 / 6 * np.trace(CS) / d
            for g in self.names:
                v = -2 * np.trace(CF @ self.C2F[g]) / d - 2 * np.trace(CS @ self.C2S[g]) / d
                if g == f:
                    v += 34 / 3 * CA ** 2 - 10 / 3 * CA * np.trace(CF) / d - 1 / 3 * CA * np.trace(CS) / d
                b1[(f, g)] = v
        return b0, b1


def yukawa_pieces(Y):
    Yd = [y.conj().T.tocsr() for y in Y]
    nF = Y[0].shape[0]
    Y2F = np.zeros((nF, nF), complex)
    for a in range(len(Y)):
        Y2F += (Yd[a] @ Y[a]).toarray()
    flat = sparse.vstack([y.reshape(1, -1) for y in Y]).tocsr()
    Y2S = np.real((flat.conj() @ flat.T).toarray())
    return Yd, Y2F, Y2S, flat


def beta_Y(Y, alpha, gauge):
    """One-loop beta of each Yh^a (dense arrays)."""
    Yd, Y2F, Y2S, flat = yukawa_pieces(Y)
    nF = Y[0].shape[0]
    Ch = sum(alpha[f] * gauge.C2F[f] for f in gauge.names)
    sc = (sparse.csr_matrix(Y2S) @ flat).toarray().reshape(len(Y), nF, nF)
    nz = [b for b in range(len(Y)) if Y[b].nnz]
    out = []
    for a in range(len(Y)):
        Ya = Y[a]
        t1 = 0.5 * (Y2F.T @ Ya.toarray() + (Ya @ Y2F))
        rows, cols, vals = [], [], []
        if Ya.nnz:
            for b in nz:
                P = (Y[b] @ Yd[a] @ Y[b]).tocoo()
                rows.append(P.row)
                cols.append(P.col)
                vals.append(P.data)
        if vals:
            v = sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                                  shape=(nF, nF)).toarray()
        else:
            v = np.zeros((nF, nF), complex)
        g = -3 * (Ch.T @ Ya.toarray() + Ya.toarray() @ Ch)
        out.append(t1 + 2 * v + sc[a] + g)
    return out


def S_shift(Y2F, gauge):
    return {f: float(np.real(np.trace(gauge.C2F[f] @ Y2F)) / gauge.dG[f]) for f in gauge.names}


# ----------------------------------------------------------------------------------------------- Pati-Salam contents
class Explicit:
    """Explicit fermion and scalar spaces of a Content, with copies Ncop[r] (default the content's N_r)."""

    def __init__(self, content, Ncop=None):
        self.c = content
        self.Ncop = {k: (Ncop[k] if Ncop and k in Ncop else content.N[k]) for k in content.keys}
        self.off, o = {}, 0
        for k in content.keys:
            self.off[k] = o
            o += self.Ncop[k] * content.types[k].d
        self.nF = o
        self.soff, o = [], 0
        for m in content.mults:
            self.soff.append(o)
            o += m.nreal
        self.nS = o
        factors = []
        for f in G.FACTORS:
            ngen = len(G.T4) if f == '4' else 3
            TF, TS = [], []
            for A in range(ngen):
                blocks = [sparse.kron(sparse.eye(self.Ncop[k]), sparse.csr_matrix(content.types[k].gens[f][A]))
                          for k in content.keys]
                TF.append(sparse.block_diag(blocks).toarray())
                TS.append(sparse.block_diag([sparse.csr_matrix(m.theta[f][A]) for m in content.mults]).toarray())
            factors.append((f, G.CA[f], G.DG[f], TF, TS))
        self.gauge = Gauge(factors)

    def assemble(self, structs, F):
        """Full Yukawa list (nS sparse nF x nF) from structures and flavour matrices F[k] (Ncop[r] x Ncop[s])."""
        rows = [[] for _ in range(self.nS)]
        cols = [[] for _ in range(self.nS)]
        vals = [[] for _ in range(self.nS)]
        for k, st in enumerate(structs):
            Fk = F[k]
            if Fk is None or not np.any(Fk):
                continue
            r, s = st['r'], st['s']
            dr, ds = self.c.types[r].d, self.c.types[s].d
            o_r, o_s = self.off[r], self.off[s]
            base = self.soff[st['mi']]
            for a in range(st['C'].shape[0]):
                blk = np.kron(Fk, st['C'][a])
                ii, jj = np.nonzero(np.abs(blk) > 0)
                if ii.size == 0:
                    continue
                v = blk[ii, jj]
                rows[base + a] += list(o_r + ii)
                cols[base + a] += list(o_s + jj)
                vals[base + a] += list(v)
                if r != s:
                    rows[base + a] += list(o_s + jj)
                    cols[base + a] += list(o_r + ii)
                    vals[base + a] += list(v)
        return [sparse.csr_matrix((vals[a], (rows[a], cols[a])), shape=(self.nF, self.nF)) for a in range(self.nS)]

    def type_slice(self, k):
        return slice(self.off[k], self.off[k] + self.Ncop[k] * self.c.types[k].d)

    def sigma_range(self, mi):
        return range(self.soff[mi], self.soff[mi] + self.c.mults[mi].nreal)

    def project(self, Bfull, structs):
        """Project dense full beta matrices onto the structures: returns flavour matrices dF_k."""
        out = []
        for st in structs:
            r, s = st['r'], st['s']
            Nr, Ns = self.Ncop[r], self.Ncop[s]
            dr, ds = self.c.types[r].d, self.c.types[s].d
            acc = np.zeros((Nr, Ns), complex)
            base = self.soff[st['mi']]
            for a in range(st['C'].shape[0]):
                blk = Bfull[base + a][self.type_slice(r), self.type_slice(s)].reshape(Nr, dr, Ns, ds)
                acc += np.einsum('figj,ij->fg', blk, st['C'][a].conj())
            out.append(acc)
        return out

    def lemma_pieces(self, Y, alpha):
        """Per multiplet: contraction sum_{a in sigma} Tr(Yh^a+ beta^a), and Tr(Yh2 Yh2^s), V_s,t, ||Y2S|_s||^2,
        6 Tr(Ch Yh2^s), t_r^s, T_s, Tr(Yh2^t Yh2^s)."""
        B = beta_Y(Y, alpha, self.gauge)
        Yd, Y2F, Y2S, _ = yukawa_pieces(Y)
        Ch = sum(alpha[f] * self.gauge.C2F[f] for f in self.gauge.names)
        M = len(self.c.mults)
        Y2s = []
        for mi in range(M):
            acc = np.zeros_like(Y2F)
            for a in self.sigma_range(mi):
                acc += (Yd[a] @ Y[a]).toarray()
            Y2s.append(acc)
        res = []
        for mi in range(M):
            rng_s = list(self.sigma_range(mi))
            contr = sum(np.trace((Yd[a] @ sparse.csr_matrix(B[a])).toarray()) for a in rng_s)
            V = {}
            for mj in range(M):
                v = 0.0
                for a in rng_s:
                    for b in self.sigma_range(mj):
                        if Y[b].nnz and Y[a].nnz:
                            v += (Yd[a] @ Y[b] @ Yd[a] @ Y[b]).diagonal().sum()
                V[mj] = 2 * v
            blk = Y2S[np.ix_(rng_s, rng_s)]
            t = {k: float(np.real(np.trace(Y2s[mi][self.type_slice(k), self.type_slice(k)]))) for k in self.c.keys}
            res.append({'contraction': contr, 'TrY2Y2s': np.trace(Y2F @ Y2s[mi]), 'V': V,
                        'Y2Snorm2': float(np.sum(blk ** 2)), 'gauge6': 6 * np.trace(Ch @ Y2s[mi]), 't': t,
                        'T': float(np.real(np.trace(Y2s[mi]))), 'cross': {mj: np.trace(Y2s[mj] @ Y2s[mi])
                                                                          for mj in range(M)},
                        'Y2s': Y2s[mi]})
        return res, Y2F
