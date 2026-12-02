"""Referee's own library for Test QFP (10 Nov 2026). Independent of qfp_lib and iru_lib.
Uses W1's engine read-only: the class W1 is instantiated WITHOUT its __init__ (so the 223 MB dense pickle is not
loaded); the attributes beta_c / beta_gy / run_up need are set here from w1_fit.npz and w1_fit_meta.json.
Also gives a direct evaluation of the one-loop beta functional at a field point phi, with no use of the fitted
tensors Gm, Tm, Fm (Hessians, gauge generators and Yukawa matrices straight from the model)."""
import sys, os, json, math, pathlib
sys.dont_write_bytecode = True
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(k, '1')
import numpy as np

N = pathlib.Path(__file__).resolve().parents[3]
W1DIR = N / 'gauge_loop_so77_2026-11-05' / 'w1'
IRUDIR = N / 'ir_universality_2026-11-09' / 'iru'
sys.path.insert(0, str(W1DIR)); sys.path.insert(0, str(W1DIR.parent / 'phase0'))
import w1_rg                                              # noqa: E402
from ps_model import build                                # noqa: E402

K16 = 16 * math.pi ** 2
MR = 4.518e13
G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}
Y3 = 0.458480
PATS = {'D': (1.0, 1.0, 1.0), 'H': (0.01, 0.1, 1.0), 'S': (0.0, 0.0, 1.0)}


def fam_of(fm, pat='D', y3=Y3):
    return [{'f': fm * PATS[pat][i], 'y': (y3 if i == 2 else 0.0)} for i in range(3)]


def light_w1():
    w = object.__new__(w1_rg.W1)
    w.M = build(); w.C = w.M.C
    d = np.load(W1DIR / 'w1_fit.npz', allow_pickle=True)
    w.Gm = d['Gm']; w.Pm = d['Pm']; w.pq = d['pq']; w.deg = d['deg']
    w.Tm = {(k[0], k[1]): v for k, v in zip(d['Tkeys'], d['Tvals'])}
    w.Fm = {tuple(k): v for k, v in zip(d['Fkeys'], d['Fvals'])}
    meta = json.load(open(W1DIR / 'w1_fit_meta.json'))
    w.Y2 = {tuple(k.split('|')): v for k, v in meta['Y2'].items()}
    w.C2 = {tuple(k.split('|')): v for k, v in meta['C2'].items()}
    w.K = w.Gm.shape[0]; w.groups = ['R', 'L', 'P']
    w.M.Ya = {}
    for s in w.M.ys:
        Y = []
        for a in range(w.C.n):
            e = np.zeros(w.C.n); e[a] = 1.0; Y.append(w.M.ys[s](e))
        w.M.Ya[s] = np.array(Y)
    w.b = w.gauge_b()
    return w


class Ref:
    def __init__(self):
        self.w = light_w1(); self.M = self.w.M; self.C = self.w.C; self.B = self.M.B
        self.K = self.w.K; self.n = self.C.n
        self.Gm = np.array(self.w.Gm)
        self.Gs = 0.5 * (self.Gm + self.Gm.transpose(0, 2, 1))
        self.deg = np.array(self.w.deg, float)

    # ---- the engine ----
    def F(self, c, g, fam):
        return K16 * self.w.beta_c(np.asarray(c, float), g, fam)

    def sd(self, g, fam):
        """source s = F(0) and the linear part (checked diagonal) read off the engine."""
        K = self.K; s = self.F(np.zeros(K), g, fam); I = np.eye(K)
        Lin = np.array([(self.F(I[k], g, fam) - self.F(-I[k], g, fam)) / 2 for k in range(K)]).T
        d = np.diag(Lin).copy()
        assert np.abs(Lin - np.diag(d)).max() < 1e-10 * max(1.0, np.abs(d).max())
        return s, d

    def Fq(self, c, s, d):
        return 0.5 * np.einsum('mkl,k,l->m', self.Gm, c, c) + d * c + s

    def Jq(self, c, d):
        return np.einsum('mkl,l->mk', self.Gs, c) * 1.0 + np.einsum('mkl,k->ml', self.Gs, c) * 0.0 + np.diag(d) \
            if False else np.einsum('mkl,l->mk', self.Gs, c) + np.diag(d)

    # ---- invariants at phi ----
    def p(self, phi):
        return self.B.val(phi)

    def A_fit(self, p):
        A = np.einsum('m,mkl->kl', p, self.Gm); return 0.5 * (A + A.T)

    def A_direct(self, phi):
        H = self.B.hess(phi).reshape(self.K, -1)
        return H @ H.T

    # ---- the functional, straight from the model at phi ----
    def gauge_src(self, phi, g):
        fl = {0: '4', 1: 'L', 2: 'R'}
        gv = np.array([g[fl[f]] for f in self.C.factor])
        U = (self.C.t @ phi) * gv[:, None]
        MV = U @ U.T
        return 1.5 * float(np.sum(MV * MV))

    def yuk_src(self, phi, fam):
        tot = 0.0
        Mf = self.M.ys['f'](phi); My = self.M.ys['y'](phi)
        for cp in fam:
            Mm = cp['f'] * Mf + cp['y'] * My
            X = Mm @ Mm.conj().T
            tot += float(np.real(np.trace(X @ X)))
        return -tot

    def gamma(self, g, fam):
        """field anomalous dimensions (x 16 pi^2), recomputed from the generators and the Yukawa structures."""
        gam = {}
        fl = np.array([{0: '4', 1: 'L', 2: 'R'}[f] for f in self.C.factor])
        for name, nc in self.C.fields:
            o = self.C.off[name]; sl = slice(o, o + 2 * nc)
            c2 = 0.0
            for f in ('4', 'L', 'R'):
                t = self.C.t[fl == f][:, sl, sl]
                Cab = -np.einsum('Aab,Abc->ac', t, t)
                assert np.allclose(Cab, Cab[0, 0] * np.eye(2 * nc), atol=1e-10)
                c2 += g[f] ** 2 * Cab[0, 0]
            y2 = 0.0
            for cp in fam:
                Y = cp['f'] * self.M.Ya['f'][sl] + cp['y'] * self.M.Ya['y'][sl]
                Y2ab = np.real(np.einsum('aij,bij->ab', Y.conj(), Y))
                assert np.allclose(Y2ab, Y2ab[0, 0] * np.eye(2 * nc), atol=1e-10)
                y2 += Y2ab[0, 0]
            gam[name] = y2 - 3.0 * c2
        return np.array([gam[x] for x in ('R', 'L', 'P')])

    def quad_direct(self, phi, g, fam):
        """(A, b, s0) of p.F(c) = 1/2 c A c + b.c + s0 at phi, with no fitted tensor."""
        p = self.p(phi); A = self.A_direct(phi)
        b = p * (self.deg @ self.gamma(g, fam))
        s0 = self.gauge_src(phi, g) + self.yuk_src(phi, fam)
        return p, A, b, s0

    def quad_engine(self, p, g, fam):
        s, d = self.sd(g, fam)
        return self.A_fit(p), p * d, float(p @ s)


def margin(A, b, s0):
    """m = s0 - 1/2 b A^-1 b, the minimiser, the lowest eigenvalue; None if A is not positive definite."""
    lam = np.linalg.eigvalsh(A)
    if lam[0] <= 1e-10 * lam[-1]:
        return None, None, lam
    cmin = -np.linalg.solve(A, b)
    return float(s0 + 0.5 * b @ cmin), cmin, lam
