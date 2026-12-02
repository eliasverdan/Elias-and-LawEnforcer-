"""Referee library for GL-S (independent implementation; imports nothing from GL-S or W1 code).

Own constructions:
- field content (Delta_R (10,1,3), Delta_L (10,3,1) [same SU(4) transformation as Delta_R], Phi (1,2,2),
  Sigma (15,2,2), all complex) with OWN orthonormal bases: decuplet = Sym^2(C^4) (x) Sym^2(C^2), su(4) and su(2)
  generators by Gram-Schmidt from random Hermitian matrices, and a random unitary mixing inside every field;
  real coordinates INTERLEAVED (x_k, y_k), z_k = (x_k + i y_k)/sqrt2 (canonical);
- gauge generators on the real coordinates from the tensor transformation laws
  (H -> W H W^T; Phi -> U_L Phi U_R^dag; Sigma -> m Sigma m^dag in colour, U_L ... U_R^dag in the weak indices);
- fermions per family in OWN order (psi^c first, then psi_L), Yukawa structures f, y, s written from the protocol text;
- invariants: GL-S's 83 contraction specs (data, read from basis_sigma_pq.pkl) evaluated on OWN tensors; own value,
  gradient and Hessian code;
- one-loop beta functional 16pi^2 dV/dt = 1/2 tr V''^2 + 3/2 tr M_V^4 - sum_fam tr(M M^dag)^2 + sum_X gamma_X phi_X.grad V,
  structure constants fitted on own random points; own general Yukawa beta function and projection; own gauge b;
- own RG integration (DOP853), GW step, sector analysis from the unbroken generators (stabiliser of n_D5)."""
import math, pickle, pathlib, string
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
GLSDIR = HERE.parents[1] / 'gls'
PI = math.pi
K16 = 16 * PI * PI
EPS2 = np.array([[0.0, 1.0], [-1.0, 0.0]])
MR = 4.518000e13
G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}
BAND = (0.6 * MR, 1.7 * MR)
PATS = {'S': (0.0, 0.0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}


def herm_basis(n, seed):
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < n * n - 1:
        A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        H = (A + A.conj().T) / 2
        H -= np.trace(H) / n * np.eye(n)
        for T in out:
            H -= 2 * np.trace(T @ H).real * T
        nrm = math.sqrt(2 * np.trace(H @ H).real)
        if nrm < 1e-6:
            continue
        out.append(H / nrm)
    out = np.array(out)
    assert np.allclose(np.einsum('aij,bji->ab', out, out), 0.5 * np.eye(len(out)))
    return out


def random_unitary(n, seed):
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, R = np.linalg.qr(A)
    return Q * (np.diag(R) / np.abs(np.diag(R)))


def sym_basis(n):
    out = []
    for i in range(n):
        for j in range(i, n):
            m = np.zeros((n, n), complex)
            if i == j:
                m[i, i] = 1.0
            else:
                m[i, j] = m[j, i] = 1 / np.sqrt(2)
            out.append(m)
    return out


class Content:
    def __init__(self, with_sigma=True, seed=2024):
        self.T4 = herm_basis(4, seed + 1)
        self.T2L = herm_basis(2, seed + 2)
        self.T2R = herm_basis(2, seed + 3)
        B10 = np.array([np.einsum('ij,ab->iajb', c, w) for c in sym_basis(4) for w in sym_basis(2)])   # (30,4,2,4,2)
        self.B = {}
        self.B['R'] = np.einsum('kl,l...->k...', random_unitary(30, seed + 4), B10)
        self.B['L'] = np.einsum('kl,l...->k...', random_unitary(30, seed + 5), B10)
        E = np.eye(4).reshape(4, 2, 2).astype(complex)
        self.B['P'] = np.einsum('kl,l...->k...', random_unitary(4, seed + 6), E)
        self.fields = [('R', 30), ('L', 30), ('P', 4)]
        if with_sigma:
            BS0 = np.array([np.sqrt(2) * np.einsum('ij,ab->ijab', T, e) for T in self.T4 for e in E])
            self.B['S'] = np.einsum('kl,l...->k...', random_unitary(60, seed + 7), BS0)
            self.fields.append(('S', 60))
        self.nc = dict(self.fields)
        self.off = {}
        o = 0
        for f, nc in self.fields:
            self.off[f] = o
            o += 2 * nc
        self.n = o
        for f, nc in self.fields:      # orthonormality
            Bf = self.B[f].reshape(nc, -1)
            assert np.allclose(Bf.conj() @ Bf.T, np.eye(nc), atol=1e-12)
        self._gens()

    def sl(self, f):
        return slice(self.off[f], self.off[f] + 2 * self.nc[f])

    def z(self, phi, f):
        seg = phi[..., self.sl(f)]
        return (seg[..., 0::2] + 1j * seg[..., 1::2]) / np.sqrt(2)

    def tensor(self, phi, f):
        return np.tensordot(self.z(phi, f), self.B[f], axes=1)

    def dtensor(self, f):
        Bf = self.B[f]
        D = np.zeros((2 * len(Bf),) + Bf.shape[1:], complex)
        D[0::2] = Bf / np.sqrt(2)
        D[1::2] = 1j * Bf / np.sqrt(2)
        return D

    def coords(self, f, T):
        Bf = self.B[f].reshape(self.nc[f], -1)
        zc = Bf.conj() @ np.asarray(T).reshape(-1)
        out = np.zeros(2 * self.nc[f])
        out[0::2] = np.sqrt(2) * zc.real
        out[1::2] = np.sqrt(2) * zc.imag
        return out

    def assemble(self, parts):
        phi = np.zeros(self.n)
        for f, T in parts.items():
            phi[self.sl(f)] = self.coords(f, T)
        return phi

    def _act(self, kind, T, f, F):
        I2 = np.eye(2); I4 = np.eye(4)
        if f in ('R', 'L'):
            H = F.reshape(8, 8)
            if kind == '4':
                G = np.kron(T, I2)
            elif (kind == 'R' and f == 'R') or (kind == 'L' and f == 'L'):
                G = np.kron(I4, T)
            else:
                return np.zeros_like(F)
            return (1j * (G @ H + H @ G.T)).reshape(F.shape)
        if f == 'P':
            if kind == 'L':
                return 1j * T @ F
            if kind == 'R':
                return -1j * F @ T
            return np.zeros_like(F)
        if f == 'S':
            if kind == '4':
                return 1j * (np.einsum('ik,kjab->ijab', T, F) - np.einsum('ikab,kj->ijab', F, T))
            if kind == 'L':
                return 1j * np.einsum('ac,ijcb->ijab', T, F)
            return -1j * np.einsum('ijac,cb->ijab', F, T)

    def _gens(self):
        self.gen_list = [('4', T) for T in self.T4] + [('L', T) for T in self.T2L] + [('R', T) for T in self.T2R]
        self.factor = np.array([k for k, _ in self.gen_list])
        t = np.zeros((len(self.gen_list), self.n, self.n))
        for A, (kind, T) in enumerate(self.gen_list):
            for f, nc in self.fields:
                o = self.off[f]
                for col in range(2 * nc):
                    e = np.zeros(self.n)
                    e[o + col] = 1.0
                    dF = self._act(kind, T, f, self.tensor(e, f))
                    t[A, o:o + 2 * nc, o + col] = self.coords(f, dF)
        assert np.allclose(t, -t.transpose(0, 2, 1), atol=1e-12)
        self.t = t

    def mass2(self, phi, g):
        gv = np.array([g[f] for f in self.factor])
        U = (self.t @ phi).T * gv
        return U.T @ U


# ---------------------------------------------------------------- fermions (own order: psi^c (j,a) 0..7, psi_L (i,al) 8..15)
class Fermions:
    def __init__(self, C):
        self.C = C
        self.with_sigma = 'S' in C.nc
        I2 = np.eye(2); I4 = np.eye(4)
        gens = []
        for kind, T in C.gen_list:
            G = np.zeros((16, 16), complex)
            if kind == '4':
                G[:8, :8] = -np.kron(T.conj(), I2); G[8:, 8:] = np.kron(T, I2)
            elif kind == 'L':
                G[8:, 8:] = np.kron(I4, T)
            else:
                G[:8, :8] = -np.kron(I4, T.conj())
            gens.append((kind, G))
        self.gens = gens
        self.names = ['f', 'y'] + (['s'] if self.with_sigma else [])
        self.Ya = {s: np.array([self.M(s, e) for e in np.eye(C.n)]) for s in self.names}

    def M(self, s, phi):
        C = self.C
        M = np.zeros((16, 16), complex)
        if s == 'f':
            M[:8, :8] = C.tensor(phi, 'R').reshape(8, 8)
            M[8:, 8:] = C.tensor(phi, 'L').reshape(8, 8).conj()
        elif s == 'y':
            D = np.kron(np.eye(4), C.tensor(phi, 'P').conj())        # rows psi_L (i,al), cols psi^c (j,a)
            M[8:, :8] = D; M[:8, 8:] = D.T
        else:
            S = C.tensor(phi, 'S')
            D = S.conj().transpose(0, 2, 1, 3).reshape(8, 8)          # [(i,al),(j,a)] = conj Sigma[i,j,al,a]
            M[8:, :8] = D; M[:8, 8:] = D.T
        return M

    def gauge_check(self, seed=3):
        rng = np.random.default_rng(seed)
        phi = rng.normal(size=self.C.n)
        worst = {}
        for s in self.names:
            M0 = self.M(s, phi)
            w = 0.0
            for A, (kind, G) in enumerate(self.gens):
                dM = self.M(s, self.C.t[A] @ phi)
                r = dM + 1j * (G.T @ M0 + M0 @ G)
                w = max(w, np.abs(r).max())
            worst[s] = w / np.abs(M0).max()
        return worst

    def C2F(self, g):
        out = np.zeros((16, 16), complex)
        for kind, G in self.gens:
            out += g[kind] ** 2 * G @ G
        return out


# ---------------------------------------------------------------- invariants (GL-S's specs evaluated on own tensors)
def load_terms(fn):
    return pickle.load(open(fn, 'rb'))


class Invariants:
    def __init__(self, C, terms):
        self.C = C; self.terms = terms; self.K = len(terms)
        self.groups = [f for f, _ in C.fields]
        self.deg = np.zeros((self.K, len(self.groups)), int)
        for m, (slots, spec, neps, part) in enumerate(terms):
            for f, cj in slots:
                self.deg[m, self.groups.index(f)] += 1
        self.D = {f: C.dtensor(f) for f in self.groups}
        self._paths = {}

    def _free(self, spec, k):
        used = set(spec)
        return [c for c in string.ascii_letters[::-1] if c not in used][:k]

    def _ops(self, phi, slots, neps):
        return [self.C.tensor(phi, f).conj() if cj else self.C.tensor(phi, f) for f, cj in slots] + [EPS2] * neps

    def val(self, phi):
        out = np.zeros(self.K)
        for m, (slots, spec, neps, part) in enumerate(self.terms):
            v = np.einsum(spec, *self._ops(phi, slots, neps), optimize=True)
            out[m] = v.real if part == 're' else v.imag
        return out

    def val_batch(self, X):
        """X: (P, n) -> (P, K)."""
        out = np.zeros((X.shape[0], self.K))
        T = {f: self.C.tensor(X, f) for f in self.groups}
        for m, (slots, spec, neps, part) in enumerate(self.terms):
            b, = self._free(spec, 1)
            lhs = spec.split('->')[0].split(',')
            ns = len(slots)
            sub = [b + lhs[k] if k < ns else lhs[k] for k in range(len(lhs))]
            ops = [T[f].conj() if cj else T[f] for f, cj in slots] + [EPS2] * neps
            v = np.einsum(','.join(sub) + '->' + b, *ops, optimize=True)
            out[:, m] = v.real if part == 're' else v.imag
        return out

    def grad(self, phi):
        G = np.zeros((self.K, self.C.n))
        for m, (slots, spec, neps, part) in enumerate(self.terms):
            lhs = spec.split('->')[0].split(',')
            ops = self._ops(phi, slots, neps)
            a, = self._free(spec, 1)
            for s, (f, cj) in enumerate(slots):
                l2 = list(lhs); l2[s] = a + l2[s]
                o2 = list(ops); o2[s] = self.D[f].conj() if cj else self.D[f]
                v = np.einsum(','.join(l2) + '->' + a, *o2, optimize=True)
                G[m, self.C.sl(f)] += v.real if part == 're' else v.imag
        return G

    def hess(self, phi):
        n = self.C.n
        H = np.zeros((self.K, n, n))
        for m, (slots, spec, neps, part) in enumerate(self.terms):
            lhs = spec.split('->')[0].split(',')
            ops = self._ops(phi, slots, neps)
            a, b = self._free(spec, 2)
            for s in range(len(slots)):
                for s2 in range(s + 1, len(slots)):
                    f1, c1 = slots[s]; f2, c2 = slots[s2]
                    l2 = list(lhs); l2[s] = a + l2[s]; l2[s2] = b + l2[s2]
                    o2 = list(ops)
                    o2[s] = self.D[f1].conj() if c1 else self.D[f1]
                    o2[s2] = self.D[f2].conj() if c2 else self.D[f2]
                    key = (m, s, s2)
                    sp = ','.join(l2) + '->' + a + b
                    if key not in self._paths:
                        self._paths[key] = np.einsum_path(sp, *o2, optimize='greedy')[0]
                    v = np.einsum(sp, *o2, optimize=self._paths[key])
                    v = v.real if part == 're' else v.imag
                    H[m, self.C.sl(f1), self.C.sl(f2)] += v
                    H[m, self.C.sl(f2), self.C.sl(f1)] += v.T
        return H


# ---------------------------------------------------------------- beta functional structure constants
class Beta:
    def __init__(self, C, inv, ferm):
        self.C = C; self.inv = inv; self.fe = ferm; self.K = inv.K

    def fit(self, npts=200, seed=12345, verbose=True):
        C, inv, fe = self.C, self.inv, self.fe
        rng = np.random.default_rng(seed)
        X = rng.normal(size=(npts, C.n))
        V = inv.val_batch(X)
        self.Vmat = V
        K = self.K
        G = np.zeros((npts, K, K))
        for p in range(npts):
            H = inv.hess(X[p]).reshape(K, -1)
            G[p] = H @ H.T
            if verbose and p % 40 == 0:
                print(f'  hessians {p}/{npts}', flush=True)
        sol, *_ = np.linalg.lstsq(V, G.reshape(npts, K * K), rcond=None)
        self.res = {'scalar': float(np.linalg.norm(V @ sol - G.reshape(npts, -1)) / np.linalg.norm(G))}
        self.Gm = sol.reshape(K, K, K)
        facs = ['4', 'L', 'R']
        self.Tm = {}
        for f1 in facs:
            for f2 in facs:
                vals = []
                for p in range(npts):
                    U = C.t @ X[p]
                    M = U @ U.T
                    s1 = C.factor == f1; s2 = C.factor == f2
                    vals.append(np.sum(M[np.ix_(s1, s2)] ** 2))
                vals = np.array(vals)
                c, *_ = np.linalg.lstsq(V, vals, rcond=None)
                self.Tm[(f1, f2)] = c
                self.res[f'gauge {f1}{f2}'] = float(np.linalg.norm(V @ c - vals) / np.linalg.norm(vals))
        self.Fm = {}
        names = fe.names
        Ms = [{s: fe.M(s, X[p]) for s in names} for p in range(npts)]
        for s1 in names:
            for s2 in names:
                for s3 in names:
                    for s4 in names:
                        vals = np.array([np.real(np.trace(M[s1] @ M[s2].conj().T @ M[s3] @ M[s4].conj().T)) for M in Ms])
                        if np.abs(vals).max() < 1e-12:
                            continue
                        c, *_ = np.linalg.lstsq(V, vals, rcond=None)
                        self.Fm[(s1, s2, s3, s4)] = c
                        self.res[f'ferm {s1}{s2}{s3}{s4}'] = float(np.linalg.norm(V @ c - vals) / np.linalg.norm(vals))
        self.Y2 = {}; self.C2 = {}
        for g in inv.groups:
            sl = C.sl(g)
            for s in names:
                Ys = fe.Ya[s][sl]
                Y2ab = np.real(np.einsum('aij,bij->ab', Ys.conj(), Ys))
                Y2ab = 0.5 * (Y2ab + Y2ab.T)
                d = np.diag(Y2ab).mean()
                assert np.allclose(Y2ab, d * np.eye(len(Y2ab)), atol=1e-10), (g, s)
                self.Y2[(g, s)] = float(d)
            for f in facs:
                sel = C.factor == f
                tt = C.t[sel][:, sl, :][:, :, sl]
                Cab = -np.einsum('Aab,Abc->ac', tt, tt)
                d = np.diag(Cab).mean()
                assert np.allclose(Cab, d * np.eye(len(Cab)), atol=1e-10), (g, f)
                self.C2[(g, f)] = float(d)
        return self

    def expand(self, fn, npts=None, seed=777):
        rng = np.random.default_rng(seed)
        X = rng.normal(size=(npts or 2 * self.K + 20, self.C.n))
        V = self.inv.val_batch(X)
        y = np.array([fn(x) for x in X])
        c, *_ = np.linalg.lstsq(V, y, rcond=None)
        return c, float(np.linalg.norm(V @ c - y) / np.linalg.norm(y))

    def parts(self, c, g, fam):
        """the four parts of 16pi^2 dc/dt: scalar loop, gauge box, fermion box, anomalous dimensions."""
        sc = 0.5 * np.einsum('mkl,k,l->m', self.Gm, c, c, optimize=True)
        ga = np.zeros(self.K)
        for (f1, f2), T in self.Tm.items():
            ga += 1.5 * g[f1] ** 2 * g[f2] ** 2 * T
        fe = np.zeros(self.K)
        for key, F in self.Fm.items():
            fe -= sum(np.prod([cp[s] for s in key]) for cp in fam) * F
        gam = self.gamma(g, fam)
        an = (self.inv.deg @ gam) * c
        return sc, ga, fe, an

    def gamma(self, g, fam):
        gam = np.zeros(len(self.inv.groups))
        for i, gn in enumerate(self.inv.groups):
            y2 = sum(self.Y2[(gn, s)] * sum(cp[s] ** 2 for cp in fam) for s in self.fe.names)
            c2 = sum(self.C2[(gn, f)] * g[f] ** 2 for f in ('4', 'L', 'R'))
            gam[i] = y2 - 3.0 * c2
        return gam

    def beta_c(self, c, g, fam):
        sc, ga, fe, an = self.parts(c, g, fam)
        return (sc + ga + fe + an) / K16


# ---------------------------------------------------------------- gauge b and Yukawa beta (own)
def gauge_b(C):
    b = {}
    for f, CG in (('4', 4.0), ('L', 2.0), ('R', 2.0)):
        sel = C.factor == f
        A = np.where(sel)[0][0]
        S2S = -np.trace(C.t[A] @ C.t[A])          # real scalars, one generator
        S2F = 3 * 2.0                              # three families: T = 1 + 1 per factor (4: psi_L, psi^c; 2_L, 2_R: 2 each)
        b[f] = 11 / 3 * CG - 2 / 3 * S2F - 1 / 6 * S2S
    return b


def yukawa_beta(fe, fam, g):
    """16pi^2 beta of the family couplings (list of dicts) by the general two-component formula, projected on fe.names.
    Returns (list of dicts, max relative projection residual)."""
    names = fe.names
    n = fe.C.n
    Yf = [sum(cp[s] * fe.Ya[s] for s in names) for cp in fam]          # each (n,16,16)
    Tall = sum(np.real(Y.reshape(n, -1).conj() @ Y.reshape(n, -1).T) for Y in Yf)   # [b, a] = Re Tr(Y^b dag Y^a)
    Tall = 0.5 * (Tall + Tall.T)
    C2 = fe.C2F(g)
    out = []; worst = 0.0
    S = {s: fe.Ya[s] for s in names}
    if not hasattr(fe, '_gram'):
        fe._gram = np.array([[np.real(np.vdot(S[a], S[b])) for b in names] for a in names])
        fe._Sflat = np.array([S[s].reshape(-1) for s in names])
    Gram = fe._gram
    for Y in Yf:
        Ym = Y.reshape(n, 256)
        Y2F = np.tensordot(Y.conj(), Y, axes=([0, 1], [0, 1]))                     # [i,k] = sum_b (Y^b dag Y^b)_ik
        t1 = 0.5 * (np.matmul(Y2F.T, Y) + np.matmul(Y, Y2F))
        # t2[a] = 2 sum_b Y^b Y^{a dag} Y^b:  Q[i,j,k,l] = sum_b Y^b_ij Y^b_kl;  t2[a,i,l] = 2 sum_jk Q[i,j,k,l] conj(Y^a_kj)
        Q = (Ym.T @ Ym).reshape(16, 16, 16, 16)
        Qp = Q.transpose(0, 3, 2, 1).reshape(256, 256)                              # [(i,l),(k,j)]
        t2 = 2.0 * (Qp @ Y.conj().reshape(n, 256).T).T.reshape(n, 16, 16)
        t3 = (Tall @ Ym).reshape(n, 16, 16)
        t4 = -3.0 * (np.matmul(C2.T, Y) + np.matmul(Y, C2))
        beta = t1 + t2 + t3 + t4
        rhs = np.real(fe._Sflat.conj() @ beta.reshape(-1))
        coef = np.linalg.solve(Gram, rhs)
        rec = (coef @ fe._Sflat).reshape(beta.shape)
        nb = np.linalg.norm(beta)
        worst = max(worst, float(np.linalg.norm(beta - rec) / nb) if nb > 0 else 0.0)
        out.append(dict(zip(names, coef)))
    return out, worst


# ---------------------------------------------------------------- the model: running, GW, sectors
class Model:
    def __init__(self, with_sigma=True, beta_cache=None, seed=2024, verbose=True, basis_file=None):
        self.C = Content(with_sigma=with_sigma, seed=seed)
        self.fe = Fermions(self.C)
        bf = basis_file or (GLSDIR / ('basis_sigma_pq.pkl' if with_sigma else 'basis_rlp_pq.pkl'))
        self.inv = Invariants(self.C, load_terms(bf))
        self.K = self.inv.K
        self.beta = Beta(self.C, self.inv, self.fe)
        if beta_cache and pathlib.Path(beta_cache).exists():
            d = pickle.load(open(beta_cache, 'rb'))
            assert d['seed'] == seed and d['K'] == self.K
            for k in ('Gm', 'Tm', 'Fm', 'Y2', 'C2', 'res'):
                setattr(self.beta, k, d[k])
        else:
            self.beta.fit(verbose=verbose)
            if beta_cache:
                pickle.dump(dict(seed=seed, K=self.K, Gm=self.beta.Gm, Tm=self.beta.Tm, Fm=self.beta.Fm, Y2=self.beta.Y2,
                                 C2=self.beta.C2, res=self.beta.res), open(beta_cache, 'wb'))
        self.b = gauge_b(self.C)
        C = self.C
        self.cN, self.cN_res = self.beta.expand(lambda x: (x @ x) ** 2 / 4.0)
        if with_sigma:
            m = np.ones(C.n, bool); m[C.sl('S')] = False
            self.cN_RLP, _ = self.beta.expand(lambda x: (x[m] @ x[m]) ** 2 / 4.0)
        # D5: Delta_R = e_(3,a=0) e_(3,a=0)^T (lepton colour, T3R = +1/2 slot of the fundamental)
        e = np.zeros(8); e[2 * 3 + 0] = 1.0
        self.nD5 = C.assemble({'R': np.outer(e, e).reshape(4, 2, 4, 2)})
        self.nD5 /= np.linalg.norm(self.nD5)
        self.I_D5 = self.inv.val(self.nD5)
        self.H_D5 = self.inv.hess(self.nD5)
        self.G_D5 = self.inv.grad(self.nD5)
        self.fnames = self.fe.names

    # ---- running
    def run_up(self, fam0, Lb, mR=MR, g0=G0):
        nf = len(fam0); names = self.fnames
        def pack(g, fam):
            return np.array([g['4'], g['L'], g['R']] + [fam[i][s] for i in range(nf) for s in names])
        def unpack(v):
            g = {'4': v[0], 'L': v[1], 'R': v[2]}
            fam = [{s: v[3 + len(names) * i + j] for j, s in enumerate(names)} for i in range(nf)]
            return g, fam
        self.unpack = unpack
        self.maxres = 0.0
        def rhs(t, v):
            g, fam = unpack(v)
            dfam, res = yukawa_beta(self.fe, fam, g)
            self.maxres = max(self.maxres, res)
            dg = {f: -self.b[f] * g[f] ** 3 for f in g}
            return pack(dg, dfam) / K16
        def blow(t, v):
            return math.sqrt(4 * PI) - np.abs(v).max()
        blow.terminal = True
        sol = solve_ivp(rhs, (math.log(mR), math.log(Lb)), pack(g0, fam0), method='DOP853', rtol=1e-10, atol=1e-13,
                        dense_output=True, events=blow)
        sol.admissible = (sol.status == 0) and len(sol.t_events[0]) == 0 and self.maxres < 1e-8
        sol.maxc = float(np.abs(sol.y).max())
        return sol

    def run_down(self, su, c0, Lb, mR=MR):
        def rhs(t, c):
            g, fam = self.unpack(su.sol(t))
            return self.beta.beta_c(c, g, fam)
        return solve_ivp(rhs, (math.log(Lb), math.log(mR)), c0, method='DOP853', rtol=1e-10, atol=1e-14,
                         dense_output=True)

    # ---- GW
    def gw(self, sd, su, Lb, mR=MR, nscan=2000):
        tb, tr = math.log(Lb), math.log(mR)
        ts = np.linspace(tb, tr, nscan)
        vals = np.array([sd.sol(t) @ self.I_D5 for t in ts])
        neg = np.where(vals <= 0)[0]
        if not len(neg):
            return None
        k = neg[0]
        ts_ = ts[0] if k == 0 else brentq(lambda t: sd.sol(t) @ self.I_D5, ts[k], ts[k - 1], xtol=1e-13)
        cs = sd.sol(ts_)
        g, fam = self.unpack(su.sol(ts_))
        A, B, parts = self.cw_AB(cs, g, fam)
        out = dict(tstar=ts_, mustar=math.exp(ts_), A=A, B=B, Bparts=parts, cs=cs, g=g, fam=fam)
        if B > 0:
            v = math.exp(ts_) * math.exp(-A / (2 * B) - 0.25)
            out['v'] = v
            out['MWR'] = self.mwr(v, g)
        return out

    def mwr(self, v, g):
        C = self.C
        M2 = C.mass2(v * self.nD5, g)
        w, U = np.linalg.eigh(M2)
        selR = np.array([k == 'R' for k in C.factor])
        # W_R^+-: eigenvectors inside the span of the SU(2)_R generators that are charged (not the T3R-like neutral one)
        best = []
        for i in range(len(w)):
            u = U[:, i]
            if w[i] > 1e-12 * w.max() and np.linalg.norm(u[selR]) > 0.999999:
                best.append(w[i])
        assert len(best) >= 2, best
        return math.sqrt(best[0])

    def cw_AB(self, c, g, fam):
        Vpp = np.tensordot(c, self.H_D5, axes=1)
        ms = np.linalg.eigvalsh(Vpp)
        mv = np.linalg.eigvalsh(self.C.mass2(self.nD5, g))
        mf = []
        for cp in fam:
            MF = sum(cp[s] * self.fe.M(s, self.nD5) for s in self.fnames)
            mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)
        mf = np.array(mf)
        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-14]
            return mult * np.sum(m2 ** 2), mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
        bS, aS = part(ms, 1.5, 1); bV, aV = part(mv, 5 / 6, 3); bF, aF = part(mf, 1.5, -2)
        k = 1 / (64 * PI * PI)
        return k * (aS + aV + aF), k * (bS + bV + bF), dict(S=k * bS, V=k * bV, F=k * bF)

    # ---- sectors (own, from the unbroken generators)
    def setup_sectors(self):
        C = self.C; n = self.nD5
        U = np.array([C.t[A] @ n for A in range(len(C.gen_list))]).T      # n x 21
        _, sv, Vt = np.linalg.svd(U)
        null = Vt[np.sum(sv > 1e-10 * sv.max()):]                           # stabiliser coefficient vectors
        self.stab_dim = null.shape[0]
        # su(3): stabiliser inside su(4); su(2)_L inside the L generators; Y: orthogonal complement
        def inside(mask):
            # intersection of span(null) with span(e_A, A in mask)
            P = null.T @ null
            Q = np.diag(mask.astype(float))
            w, V = np.linalg.eigh(Q @ P @ Q)
            return V[:, w > 1 - 1e-8].T
        s3 = inside(C.factor == '4'); s2 = inside(C.factor == 'L')
        both = np.vstack([s3, s2])
        P = null.T @ null - both.T @ np.linalg.pinv(both @ both.T) @ both
        w, V = np.linalg.eigh(P)
        yv = V[:, np.argmax(w)]
        self.s3, self.s2L, self.yvec = s3, s2, yv
        # complex coordinates of Phi + Sigma
        xi = []; yi = []
        for f in ('P', 'S'):
            o = C.off[f]
            for k in range(C.nc[f]):
                xi.append(o + 2 * k); yi.append(o + 2 * k + 1)
        self.xi, self.yi = xi, yi
        def zmat(T):
            Txx = T[np.ix_(xi, xi)]; Tyx = T[np.ix_(yi, xi)]
            assert np.allclose(Txx, T[np.ix_(yi, yi)], atol=1e-12) and np.allclose(T[np.ix_(xi, yi)], -Tyx, atol=1e-12)
            return -1j * (Txx + 1j * Tyx)                                    # Hermitian charge matrix
        def gen(coef):
            return np.tensordot(coef, C.t, axes=1)
        # su(3) Casimir: orthonormalise the su(3) elements in the coefficient metric (= Tr_fund metric x 2)
        Q3 = [zmat(gen(v / np.linalg.norm(v))) for v in np.linalg.qr(s3.T)[0].T]
        self.C3 = sum(q @ q for q in Q3)
        Q2 = [zmat(gen(v / np.linalg.norm(v))) for v in np.linalg.qr(s2.T)[0].T]
        self.C2L = sum(q @ q for q in Q2)
        QY = zmat(gen(yv))
        # normalise Y: colour-singlet doublets of Phi have |Y| = 1/2
        nP = C.nc['P']
        yP = np.linalg.eigvalsh(QY[:nP, :nP])
        QY = QY * (0.5 / np.abs(yP).max())
        self.QY = QY
        # the up-type doublet: the Phi direction that gives nu^c (the heavy Majorana state at D5) a Dirac mass
        MfD5 = self.fe.M('f', self.nD5)
        w_, U_ = np.linalg.eigh(MfD5.conj().T @ MfD5)
        unu = U_[:, -1]
        assert w_[-2] < 1e-12 * w_[-1]
        cpl = []
        for k in range(nP):
            ez = np.zeros(C.n); ez[xi[k]] = 1.0                                  # x-coordinate of complex Phi coord k
            Md = self.fe.M('y', ez)
            cpl.append(np.linalg.norm(Md @ unu))
        cpl = np.array(cpl)
        # up-type hypercharge = the Y of the Phi coordinates that couple nu^c (Phi coords are mixed, so use the projector)
        wY, UY = np.linalg.eigh(QY[:nP, :nP])
        self.nu_coupling_by_Y = {}
        for val in sorted(set(np.round(wY, 8))):
            Pv = UY[:, np.isclose(wY, val)]
            # coupling of that eigenspace to nu^c (both phases of each complex direction)
            tot = 0.0
            for j in range(Pv.shape[1]):
                for ph in (1.0, 1j):
                    zdir = ph * Pv[:, j]
                    phi = np.zeros(C.n)
                    for k in range(nP):
                        phi[xi[k]] += np.sqrt(2) * zdir[k].real; phi[yi[k]] += np.sqrt(2) * zdir[k].imag
                    tot += np.linalg.norm(self.fe.M('y', phi) @ unu)
            self.nu_coupling_by_Y[float(val)] = float(tot)
        ups = [v for v, t in self.nu_coupling_by_Y.items() if t > 1e-8]
        assert len(ups) == 1, self.nu_coupling_by_Y
        self.Yup = ups[0]
        # joint eigenspaces of (Y, C3, C2L)
        Mjoint = QY * 1.0 + self.C3 * 10.0 + self.C2L * 100.0
        assert np.allclose(QY @ self.C3, self.C3 @ QY, atol=1e-10)
        w, V = np.linalg.eigh(Mjoint)
        secs = {}
        for i in range(len(w)):
            v = V[:, i]
            key = (round(float(np.real(v.conj() @ QY @ v)), 6), round(float(np.real(v.conj() @ self.C3 @ v)), 6),
                   round(float(np.real(v.conj() @ self.C2L @ v)), 6))
            secs.setdefault(key, []).append(v)
        self.secs = {k: np.array(v).T for k, v in secs.items()}
        return self

    def herm_block(self, c):
        Vpp = np.tensordot(c, self.H_D5, axes=1)
        xi, yi = self.xi, self.yi
        Vxx = Vpp[np.ix_(xi, xi)]; Vyy = Vpp[np.ix_(yi, yi)]; Vxy = Vpp[np.ix_(xi, yi)]; Vyx = Vpp[np.ix_(yi, xi)]
        Mh = 0.5 * (Vxx + Vyy + 1j * (Vyx - Vxy))
        Mhol = 0.5 * (Vxx - Vyy - 1j * (Vxy + Vyx))
        return Mh, Mhol, Vpp

    def analyze(self, c):
        Mh, Mhol, Vpp = self.herm_block(c)
        out = dict(hol=float(np.abs(Mhol).max()), comm_Y=float(np.abs(Mh @ self.QY - self.QY @ Mh).max()),
                   comm_C3=float(np.abs(Mh @ self.C3 - self.C3 @ Mh).max()))
        # couplings between Phi+Sigma and the rest
        PS = self.xi + self.yi
        rest = [i for i in range(self.C.n) if i not in set(PS)]
        out['PS_rest'] = float(np.abs(Vpp[np.ix_(PS, rest)]).max())
        sec = {}
        for key, Q in self.secs.items():
            w, U = np.linalg.eigh(Q.conj().T @ Mh @ Q)
            sec[key] = (w, Q @ U)
        out['sectors'] = {str(k): float(v[0][0]) for k, v in sec.items()}
        Yup = self.Yup
        up = [k for k in sec if abs(k[1]) < 1e-6 and abs(k[0] - Yup) < 1e-6]
        dn = [k for k in sec if abs(k[1]) < 1e-6 and abs(k[0] + Yup) < 1e-6]
        assert len(up) == 1 and len(dn) == 1
        lu = float(sec[up[0]][0][0]); ld = float(sec[dn[0]][0][0])
        col = {k: float(v[0][0]) for k, v in sec.items() if abs(k[1]) > 1e-6}
        kc = min(col, key=col.get)
        light = min(lu, ld)
        nP = self.C.nc['P']
        def sfrac(k):
            u = sec[k][1][:, 0]
            return float(np.sum(np.abs(u[nP:]) ** 2))
        out.update(lam_up=lu, lam_dn=ld, Delta_ii=lu - ld, lam_col=col[kc], col_key=kc,
                   Delta_iv=col[kc] - light, sfrac_up=sfrac(up[0]), sfrac_dn=sfrac(dn[0]),
                   col_all={str(k): v for k, v in sorted(col.items(), key=lambda kv: kv[1])})
        # spherical Hessian outside the colour-singlet doublets (16 real directions of Phi and of Sigma's singlet)
        n = self.nD5
        g = c @ self.G_D5
        Pp = np.eye(self.C.n) - np.outer(n, n)
        Hs = Pp @ (Vpp - (g @ n) * np.eye(self.C.n)) @ Pp
        # doublet real directions: from the colour-singlet sectors
        dirs = []
        for k in (up[0], dn[0]):
            Q = self.secs[k]
            for j in range(Q.shape[1]):
                zv = Q[:, j]
                for ph in (1.0, 1j):
                    phi = np.zeros(self.C.n)
                    for kk in range(len(self.xi)):
                        phi[self.xi[kk]] += np.sqrt(2) * (ph * zv[kk]).real
                        phi[self.yi[kk]] += np.sqrt(2) * (ph * zv[kk]).imag
                    dirs.append(phi)
        Dm = np.array(dirs).T
        Qd, _ = np.linalg.qr(Dm)
        Pnd = np.eye(self.C.n) - Qd @ Qd.T - np.outer(n, n)
        evs = np.linalg.eigvalsh(Pnd @ Hs @ Pnd)
        evs = evs[np.abs(evs) > 1e-12 * max(1.0, np.abs(evs).max())]
        out['sph_nd_min'] = float(evs.min()) if len(evs) else 0.0
        out['n_doublet_dirs'] = int(np.linalg.matrix_rank(Dm))
        return out


# ---------------------------------------------------------------- Yukawa fits (own closed form)
V_EW = 174.104
YT = 0.458480
YB = 1.099884 / V_EW
YTAU = 1.700188 / V_EW
KQ = 1 / math.sqrt(12.0)
KL = -3 / math.sqrt(12.0)


def fit_general(sin2u, sin2d, branch=+1):
    """solve y_t = cb (y cu + kq s su), y_b = sb (y cd + kq s sd), branch * y_tau = sb (y cd + kl s sd) for (y, s, b);
    branch = -1 is the opposite relative sign of the b and tau masses."""
    cu, su = math.sqrt(1 - sin2u), math.sqrt(sin2u)
    cd, sd = math.sqrt(1 - sin2d), math.sqrt(sin2d)
    # down equations: (A, B) = (y cd sb, s sd sb)
    B = (YB - branch * YTAU) / (KQ - KL)
    A = YB - KQ * B
    # ratio r = s/y = (B/sd)/(A/cd)
    r = (B / sd) * cd / A if sd > 0 else 0.0
    # top: y_t = cb y (cu + kq r su); bottom: y_b = sb y cd (1 + kq r sd/cd) = sb * A / sb...
    # y cd sb = A  ->  y = A / (cd sb);  y_t = cb (A/(cd sb)) (cu + kq r su)  ->  cot b = y_t cd / (A (cu + kq r su))
    cotb = YT * cd / (A * (cu + KQ * r * su))
    sb = 1 / math.sqrt(1 + cotb ** 2); cb = cotb * sb
    y = A / (cd * sb); s = r * y
    chk = (cb * (y * cu + KQ * s * su) - YT, sb * (y * cd + KQ * s * sd) - YB, sb * (y * cd + KL * s * sd) - branch * YTAU)
    return dict(y=y, s=s, tanb=1 / cotb, res=max(abs(x) for x in chk), ynu=cb * (y * cu + KL * s * su))
