"""W1 running and fast vacuum search.

Gauge (one loop, PS content, 3 families): 16pi^2 dg_a/dt = -b_a g_a^3 with b computed from the content.
Yukawas (one loop, general formula, projected): f_i (Majorana, family-diagonal, real), y (Dirac, family 3 only).
Quartics: 16pi^2 dc/dt = 1/2 Gm(c,c) + 3/2 sum g^2 g^2 T - sum y^4 F + (deg . gamma) c, from w1_fit.npz.
Matching at m_R: g4 = g3(m_R), gL = gR = g2(m_R), y = y_t(m_R), from two-loop SM running (P0.4, inputs B).
"""
import sys, math, pickle, json, pathlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'phase0'))
from ps_model import build, fermion_C2
from betacore import yukawa_beta_matrices

PI = math.pi; K16 = 16 * PI * PI

class W1:
    def __init__(self):
        self.M = build(); self.C = self.M.C
        d = np.load(HERE / 'w1_fit.npz', allow_pickle=True)
        self.Gm = d['Gm']; self.Pm = d['Pm']; self.pq = d['pq']; self.deg = d['deg']
        self.Tm = {(k[0], k[1]): v for k, v in zip(d['Tkeys'], d['Tvals'])}
        self.Fm = {tuple(k): v for k, v in zip(d['Fkeys'], d['Fvals'])}
        meta = json.load(open(HERE / 'w1_fit_meta.json'))
        self.Y2 = {tuple(k.split('|')): v for k, v in meta['Y2'].items()}
        self.C2 = {tuple(k.split('|')): v for k, v in meta['C2'].items()}
        self.K = self.Gm.shape[0]
        self.groups = ['R', 'L', 'P']
        self.dense = pickle.load(open(HERE / 'w1_dense.pkl', 'rb'))
        # Yukawa unit structures for the general Yukawa beta (needs the model's derivative tensors)
        self.M.Ya = {}
        for s in self.M.ys:
            Y = []
            for a in range(self.C.n):
                e = np.zeros(self.C.n); e[a] = 1.0; Y.append(self.M.ys[s](e))
            self.M.Ya[s] = np.array(Y)
        # basis values at sample points, for expansions of boundary functionals
        rng = np.random.default_rng(3)
        self._pts = [rng.normal(size=self.C.n) for _ in range(2 * self.K + 10)]
        self._V = np.array([self.M.B.val(p) for p in self._pts])
        self.cN = self.expand(lambda p: (p @ p)**2 / 4.0)      # (Tr R^dag R + Tr L^dag L + Tr Phi^dag Phi)^2
        self.b = self.gauge_b()

    def expand(self, fn):
        c, *_ = np.linalg.lstsq(self._V, np.array([fn(p) for p in self._pts]), rcond=None)
        return c

    def gauge_b(self, with_sigma=False):
        """b_a = 11/3 C2(G) - 2/3 S2(Weyl) - 1/6 S2(real scalars); fermions: 3 families of 16 Weyl."""
        b = {}
        for f, CG in (('4', 4.0), ('L', 2.0), ('R', 2.0)):
            # fermions: S2 = sum over Weyl of T(R): per family (4,2,1): T4 = 1/2 x 2 = 1, (4bar,1,2): 1 -> 2 for su4;
            # su2: (4,2,1) -> 4 x 1/2 = 2 for L; (4bar,1,2) -> 2 for R.
            S2F = 3 * 2.0
            sel = np.array([{0: '4', 1: 'L', 2: 'R'}[x] for x in self.C.factor]) == f
            S2S = -np.trace(np.einsum('Aab,Abc->ac', self.C.t[sel], self.C.t[sel])) / sel.sum()
            b[f] = 11 / 3 * CG - 2 / 3 * S2F - 1 / 6 * S2S
        return b

    # ---------------- beta functions ----------------
    def beta_c(self, c, g, fam):
        """fam: list over families of dict {'f': f_i, 'y': y_i}."""
        bt = 0.5 * np.einsum('mkl,k,l->m', self.Gm, c, c)
        for (f1, f2), T in self.Tm.items():
            bt += 1.5 * g[f1]**2 * g[f2]**2 * T
        for key, F in self.Fm.items():
            bt -= sum(np.prod([cp[s] for s in key]) for cp in fam) * F
        gam = np.zeros(3)
        for i, gname in enumerate(self.groups):
            y2 = sum(self.Y2[(gname, s)] * sum(cp[s]**2 for cp in fam) for s in ('f', 'y'))
            c2 = sum(self.C2[(gname, f)] * g[f]**2 for f in ('4', 'L', 'R'))
            gam[i] = y2 - 3.0 * c2
        bt += (self.deg @ gam) * c
        return bt / K16

    def beta_gy(self, g, fam):
        dg = {f: -self.b[f] * g[f]**3 / K16 for f in g}
        C2F = fermion_C2(self.M, g)
        by, res = yukawa_beta_matrices(self.M.Ya, fam, C2F)
        dfam = [{s: v / K16 for s, v in d.items()} for d in by]
        return dg, dfam, res

    def run_up(self, mR, g0, fam0, Lb, npts=60):
        """one-loop gauge + Yukawa from m_R to Lambda_b; returns dense interpolants."""
        nf = len(fam0)
        def pack(g, fam): return np.array([g['4'], g['L'], g['R']] + [fam[i][s] for i in range(nf) for s in ('f', 'y')])
        def unpack(v):
            g = {'4': v[0], 'L': v[1], 'R': v[2]}
            fam = [{'f': v[3 + 2 * i], 'y': v[4 + 2 * i]} for i in range(nf)]
            return g, fam
        self.maxres = 0.0
        def rhs(t, v):
            g, fam = unpack(v)
            dg, dfam, res = self.beta_gy(g, fam)
            self.maxres = max(self.maxres, res)
            return pack(dg, dfam)
        sol = solve_ivp(rhs, (math.log(mR), math.log(Lb)), pack(g0, fam0), method='RK45', rtol=1e-9, atol=1e-12,
                        dense_output=True)
        self.unpack = unpack
        return sol

    def run_down(self, sol_up, c0, Lb, mR, nsave=200):
        def rhs(t, c):
            g, fam = self.unpack(sol_up.sol(t))
            return self.beta_c(c, g, fam)
        ts = np.linspace(math.log(Lb), math.log(mR), nsave)
        return solve_ivp(rhs, (math.log(Lb), math.log(mR)), c0, method='RK45', rtol=1e-9, atol=1e-13, t_eval=ts,
                         dense_output=True)

# ---------------- fast evaluator ----------------
class FastV:
    """V(phi) = Re sum_types T_type(u1,u2,u3,u4) for a coefficient vector c; batched value and real gradient."""
    def __init__(self, w1, c):
        self.C = w1.C
        types = {}
        for (slots, T, part), cm in zip(w1.dense, c):
            w = cm if part == 're' else -1j * cm
            types[slots] = types.get(slots, 0) + w * T
        self.types = [(slots, T) for slots, T in types.items() if np.abs(T).max() > 0]

    def _z(self, Phi):
        out = {}
        for name, nc in self.C.fields:
            o = self.C.off[name]
            out[name] = (Phi[:, o:o + nc] + 1j * Phi[:, o + nc:o + 2 * nc]) / np.sqrt(2)
        return out

    def val_grad(self, Phi):
        """Phi: (B, n). Returns V (B,), grad (B, n)."""
        Z = self._z(Phi); B = Phi.shape[0]
        V = np.zeros(B); G = np.zeros_like(Phi)
        for slots, T in self.types:
            u = [Z[f].conj() if cj else Z[f] for f, cj in slots]
            dims = T.shape
            W12 = (u[0][:, :, None] * u[1][:, None, :]).reshape(B, -1)
            W34 = (u[2][:, :, None] * u[3][:, None, :]).reshape(B, -1)
            Tm = T.reshape(dims[0] * dims[1], dims[2] * dims[3])
            A = W12 @ Tm                                     # B x (n3 n4)
            V += np.real(np.sum(A * W34, axis=1))
            Bm = W34 @ Tm.T                                  # B x (n1 n2)
            # slot gradients (complex), contraction of T with the other three slot vectors
            gs = [None] * 4
            Bm3 = Bm.reshape(B, dims[0], dims[1])
            gs[0] = np.einsum('bij,bj->bi', Bm3, u[1]); gs[1] = np.einsum('bij,bi->bj', Bm3, u[0])
            A3 = A.reshape(B, dims[2], dims[3])
            gs[2] = np.einsum('bkl,bl->bk', A3, u[3]); gs[3] = np.einsum('bkl,bk->bl', A3, u[2])
            for s, (f, cj) in enumerate(slots):
                o = self.C.off[f]; nc = self.C.nc[f]
                g = gs[s] / np.sqrt(2)
                G[:, o:o + nc] += g.real
                G[:, o + nc:o + 2 * nc] += (g.imag if cj else -g.imag)
        return V, G

def sphere_min(fv, n, starts, iters=3000, seed=0):
    """batched Riemannian gradient descent with per-start step control, then L-BFGS polish of the best few."""
    X = starts / np.linalg.norm(starts, axis=1, keepdims=True)
    eta = np.full(len(X), 0.05)
    f, g = fv.val_grad(X)
    for it in range(iters):
        rg = g - np.sum(g * X, axis=1, keepdims=True) * X
        Y = X - eta[:, None] * rg
        Y /= np.linalg.norm(Y, axis=1, keepdims=True)
        fy, gy = fv.val_grad(Y)
        ok = fy <= f
        X[ok] = Y[ok]; f[ok] = fy[ok]; g[ok] = gy[ok]
        eta[ok] = np.minimum(eta[ok] * 1.2, 0.5); eta[~ok] *= 0.5
        eta = np.maximum(eta, 1e-12)
        if it % 200 == 199 and np.max(np.linalg.norm(rg, axis=1)) < 1e-9:
            break
    order = np.argsort(f)
    polished = []
    for i in order[:6]:
        def obj(p):
            r = np.sqrt(p @ p); q = p / r
            v, gr = fv.val_grad(q[None, :]); v = v[0]; gr = gr[0]
            gp = (gr - (gr @ q) * q) / r
            return v + (r * r - 1)**2, gp + 4 * (r * r - 1) * p
        res = minimize(obj, X[i], jac=True, method='L-BFGS-B', options=dict(maxiter=20000, gtol=1e-13, ftol=1e-16))
        q = res.x / np.linalg.norm(res.x)
        polished.append((fv.val_grad(q[None, :])[0][0], q))
    polished.sort(key=lambda z: z[0])
    return polished, f

def orbit_info(w1, phi, tol=1e-6):
    C = w1.C
    HR = C.tensor(phi, 'R').reshape(8, 8); HL = C.tensor(phi, 'L').reshape(8, 8); P = C.tensor(phi, 'P')
    nR, nL, nP = np.linalg.norm(HR), np.linalg.norm(HL), np.linalg.norm(P)
    U = (C.t @ phi)                                   # 21 x n
    s = np.linalg.svd(U, compute_uv=False)
    stab = int((s < tol * max(1.0, s.max())).sum())
    tR = np.linalg.svd(HR, compute_uv=False); tL = np.linalg.svd(HL, compute_uv=False)
    rankR = int((tR > 1e-4 * max(tR.max(), 1e-300)).sum()); rankL = int((tL > 1e-4 * max(tL.max(), 1e-300)).sum())
    return dict(normR=nR, normL=nL, normP=nP, stab=stab, rankR=rankR, rankL=rankL, takagiR=tR[:3].tolist(),
                takagiL=tL[:3].tolist())

def is_D5(info, tol=1e-5):
    big, small = (info['normR'], info['normL']) if info['normR'] >= info['normL'] else (info['normL'], info['normR'])
    rank = info['rankR'] if info['normR'] >= info['normL'] else info['rankL']
    return small < tol * big and info['normP'] < tol * big and rank == 1 and info['stab'] == 12

def special_starts(w1):
    C = w1.C; out = {}
    e = lambda i, a: np.eye(8)[2 * i + a]
    def H(m): return m.reshape(4, 2, 4, 2)
    D5 = np.outer(e(3, 0), e(3, 0)); out['D5_R'] = C.assemble({'R': H(D5)}); out['D5_L'] = C.assemble({'L': H(D5)})
    out['D5_R+D5_L'] = (out['D5_R'] + out['D5_L']) / np.sqrt(2)
    c3 = np.zeros(4); c3[3] = 1
    out['Sinv_R'] = C.assemble({'R': H(np.kron(np.outer(c3, c3), np.eye(2)))})
    c0 = np.zeros(4); c0[0] = 1; c1 = np.zeros(4); c1[1] = 1; u0 = np.array([1.0, 0])
    out['rank2colour_R'] = C.assemble({'R': H(np.kron(np.outer(c0, c0) + np.outer(c1, c1), np.outer(u0, u0)))})
    out['S8_R'] = C.assemble({'R': H(np.eye(8))})
    out['Phi_diag'] = C.assemble({'P': np.eye(2, dtype=complex)})
    out['Phi_up'] = C.assemble({'P': np.array([[1, 0], [0, 0]], complex)})
    out['Phi_dn'] = C.assemble({'P': np.array([[0, 0], [0, 1]], complex)})
    out['D5_R+Phi_up'] = out['D5_R'] / np.linalg.norm(out['D5_R']) + 0.3 * out['Phi_up'] / np.linalg.norm(out['Phi_up'])
    out['D5_R+Phi_dn'] = out['D5_R'] / np.linalg.norm(out['D5_R']) + 0.3 * out['Phi_dn'] / np.linalg.norm(out['Phi_dn'])
    return {k: v / np.linalg.norm(v) for k, v in out.items()}
