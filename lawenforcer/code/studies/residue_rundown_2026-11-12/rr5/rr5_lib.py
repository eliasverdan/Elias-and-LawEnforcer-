"""RR5 library: Test B1T's outcome test carried to the content with Sigma (15,2,2) (GL-S's 83-coupling engine through
GL-W's library). Everything of the record is imported read-only (no bytecode is written; nothing is written outside
this folder). Structure follows b1_tolerance_2026-11-10/b1t/b1t_lib.py (class B1T) line by line where it can.
Decisive scripts call assert_frozen() first."""
import sys, pathlib, hashlib, math, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.linalg import eigh, null_space
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
GLWDIR = NOTES / 'gl_mechanisms_2026-11-06' / 'glw'
sys.path.insert(0, str(GLWDIR))
import glw_lib as GL                                              # noqa: E402  (GL-W, read-only)
GR = GL.GR                                                        # GL-S's gls_rg
from invariants import eval_pattern_batch                         # noqa: E402  (W1, read-only)

PROTO = HERE / 'PROTOCOL_RR5.txt'
WITNESS = HERE / 'FREEZE_WITNESS.txt'
CACHE = HERE / 'rr5_cache.npz'
MR = GL.MR; STOP = -1e-6
FM, PAT, FIT = 0.5, 'D', 'F:0.5'                                  # B1T's Majorana pattern at W; GL-W's central fit
LTOP = 3e16                                                       # GL-W's up-run top
NLIB = 20000; LIBSEED = 20261112


def assert_frozen():
    h = hashlib.sha256(PROTO.read_bytes()).hexdigest()
    assert h in WITNESS.read_text(encoding='utf-8'), 'PROTOCOL_RR5.txt differs from the witness'
    return h


def metric_sub(G):
    """symmetric M (n x n) with M G[:, :, l] symmetric for every l (B1T's condition: T[m,k,l] = sum_n M[m,n] G[n,k,l]
    symmetric in (m,k)), by the null space of the conditions' normal matrix. Returns M (trace > 0) and the square
    roots of the three smallest eigenvalues of the normal matrix."""
    n = G.shape[0]; pairs = [(a, b) for a in range(n) for b in range(a, n)]
    Bp = np.zeros((len(pairs), n, n))
    for p, (a, b) in enumerate(pairs):
        Bp[p, a, b] = 1.0; Bp[p, b, a] = 1.0
    AtA = np.zeros((len(pairs), len(pairs)))
    for l in range(n):
        T = Bp @ G[:, :, l]
        D = (T - T.transpose(0, 2, 1)).reshape(len(pairs), n * n)
        AtA += D @ D.T
    AtA *= 0.5                                                    # each condition (m<k) once, as B1T's rows
    w, V = np.linalg.eigh(AtA)
    M = np.einsum('p,pab->ab', V[:, 0], Bp)
    if np.trace(M) < 0:
        M = -M
    return M, np.sqrt(np.abs(w[:3]))


def build_library(S, nlib=NLIB, seed=LIBSEED, chunk=1000):
    """W1's 11 special directions, GL-S's 9 Sigma directions, nlib random unit vectors; the 83 invariants on each."""
    C = S.C
    names = list(S.sp) + list(GR.sigma_starts(S))
    spX = np.array(list(S.sp.values()) + list(GR.sigma_starts(S).values()))
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(nlib, C.n)); X /= np.linalg.norm(X, axis=1, keepdims=True)
    LibX = np.vstack([spX, X]); LibI = np.zeros((len(LibX), S.K))
    fields = [name for name, _ in C.fields]
    for i0 in range(0, len(LibX), chunk):
        pts = LibX[i0:i0 + chunk]; stacks = {}
        for f in fields:
            T = np.array([C.tensor(p, f) for p in pts]); stacks[(f, False)] = T; stacks[(f, True)] = T.conj()
        for m, (slots, spec, neps, part) in enumerate(S.M.B.terms):
            v = eval_pattern_batch(stacks, tuple(slots), spec, neps)
            LibI[i0:i0 + len(pts), m] = v.real if part == 're' else v.imag
    return names, LibX, LibI


class _Neg(Exception):
    pass


def _lbfgs_one(fv, x0, gtol, ftol, stop_below):                   # Test IRU's iru_lib._lbfgs_one, unchanged
    best = [np.inf, None]

    def obj(p):
        r = np.sqrt(p @ p); q = p / r
        v, gr = fv.val_grad(q[None, :]); v = v[0]; gr = gr[0]
        if v < best[0]:
            best[0] = float(v); best[1] = q.copy()
        if stop_below is not None and v < stop_below:
            raise _Neg
        gp = (gr - (gr @ q) * q) / r
        return v + (r * r - 1)**2, gp + 4 * (r * r - 1) * p
    try:
        minimize(obj, x0 / np.linalg.norm(x0), jac=True, method='L-BFGS-B', options=dict(maxiter=5000, gtol=gtol, ftol=ftol))
    except _Neg:
        pass
    return best[0], best[1]


class RR5:
    def __init__(self, need_cache=True):
        t0 = time.time()
        self.glw = GL.GLW('sigma'); self.S = self.glw.S; S = self.S; self.C = S.C; self.n = S.C.n; self.K = S.K
        assert self.n == 248 and self.K == 83
        self.Gm = S.Gm; self.cN = np.array(S.cN); self.PT = np.array(S.Pm).T
        self.Q = null_space(self.PT - np.eye(self.K), rcond=1e-9); self.nE = self.Q.shape[1]
        assert np.linalg.norm(self.cN - self.Q @ (self.Q.T @ self.cN)) < 1e-9 * np.linalg.norm(self.cN)
        self.fit = GL.fit_by_label(FIT)
        self._up = None
        if need_cache:
            d = np.load(CACHE, allow_pickle=True)
            self.LibX = d['LibX']; self.LibI = d['LibI']; self.spnames = [str(x) for x in d['spnames']]
            self.nsp = len(self.spnames)
            self.iD5 = [self.spnames.index('D5_R'), self.spnames.index('D5_L')]
            self.ID5 = self.LibI[self.iD5]
        self.t_load = time.time() - t0

    # ---- metric and directions (B1T.setup_metric, on E) ----
    def setup_metric(self):
        Q = self.Q
        GE = np.einsum('ma,mkl,kb,lc->abc', Q, self.Gm, Q, Q, optimize=True)
        closure = np.einsum('mkl,kb,lc->mbc', self.Gm, Q, Q, optimize=True)
        self.closure_res = float(np.abs(closure - np.einsum('ma,abc->mbc', Q, GE)).max() / np.abs(closure).max())
        ME, sv = metric_sub(GE); self.ME = ME; self.sv = sv
        self.M = Q @ ME @ Q.T                                     # acts on E; zero on the parity-odd complement
        T = np.einsum('mn,nkl->mkl', ME, GE)
        self.sym_res = float(np.abs(T - T.transpose(1, 0, 2)).max() / np.abs(T).max())
        self.M_eigs = np.linalg.eigvalsh(ME)
        LE = Q.T @ np.einsum('mkl,l->mk', self.Gm, self.cN) @ Q
        Sm = ME @ LE; self.S_asym = float(np.abs(Sm - Sm.T).max() / np.abs(Sm).max())
        lam, V = eigh(0.5 * (Sm + Sm.T), ME)
        self.a0 = float(lam.max() / 2.0)                          # 2 (n + 8) = 512 expected
        self.lam = lam / self.a0
        self.nNM = float(np.sqrt(self.cN @ self.M @ self.cN))
        un = [i for i in range(len(lam)) if abs(self.lam[i] - 24 / 512) < 1e-6]
        st = [i for i in range(len(lam)) if abs(self.lam[i] - 528 / 512) < 1e-6]
        self.basis_un = np.array([Q @ V[:, i] for i in un]); self.basis_st = np.array([Q @ V[:, i] for i in st])
        self.n_un = len(un); self.n_st = len(st)
        return self

    def mnorm(self, c):
        return float(np.sqrt(c @ self.M @ c))

    def dual_un(self, I):
        """the M-unit vector e of the unstable eigenspace that maximises I.e; also max I.e (the dual norm of I)."""
        a = self.basis_un @ I; s = float(np.linalg.norm(a))
        return (a / s) @ self.basis_un, s

    def named_directions(self):
        """protocol s.4: face-normal directions of the special field directions, ordered by the linear sensitivity."""
        out = []
        for j, nm in enumerate(self.spnames):
            I = self.LibI[j]
            if nm in ('D5_R', 'D5_L'):
                continue
            e, s = self.dual_un(I)
            out.append(('dn:' + nm, -e, s / float(I @ self.cN)))
        I = 0.5 * (self.LibI[self.iD5[0]] + self.LibI[self.iD5[1]]); e, s = self.dual_un(I)
        out.append(('up:D5', e, s / float(I @ self.cN)))
        out.sort(key=lambda z: -z[2])
        keep = []                                                 # drop a direction that repeats an earlier one
        for nm, e, s in out:
            if all(abs(e @ self.M @ e2) < 0.999 for _, e2, _ in keep):
                keep.append((nm, e, s))
        return keep

    def random_directions(self, k=24):
        rng = np.random.default_rng(20261110 + 77); out = []
        for j in range(k):
            a = rng.normal(size=self.n_un); a /= np.linalg.norm(a)
            out.append((f'r{j + 1}', a @ self.basis_un))
        return out

    # ---- flow (B1T.up / start / flow with GL-W's FastBeta) ----
    def up(self):
        if self._up is None:
            su, info = self.glw.up(FM, PAT, self.fit, LTOP)
            assert self.glw.admissible(info, LTOP * 0.999), info
            self._up = su
        return self._up

    def start(self, lamN, e, eps):
        return lamN * (self.cN + eps * self.nNM * e)

    def flow(self, c0, Lb):
        su = self.up(); tL = math.log(Lb); L = tL - math.log(MR); FB = self.glw.FB
        rhs = lambda x, c: -FB.beta(c, su.sol(tL - x))
        cap = lambda x, c: np.linalg.norm(c) - 1e9 * max(1.0, np.linalg.norm(c0))
        cap.terminal = True
        sol = solve_ivp(rhs, (0.0, L), c0, method='LSODA', rtol=1e-9, atol=1e-12 * np.linalg.norm(c0), dense_output=True, events=cap)
        return sol, L

    # ---- search (B1T.neg_search with GL-S's FastVS; IRU's fmin) ----
    def fmin(self, c, starts, gtol=1e-7, ftol=1e-11, stop_below=None):
        c = c / np.abs(self.LibI @ c).mean()
        fv = GR.FastVS(self.S, c); out = []
        for s in np.atleast_2d(starts):
            v, x = _lbfgs_one(fv, s, gtol, ftol, stop_below)
            out.append((v, x))
            if stop_below is not None and v < stop_below:
                break
        del fv
        out.sort(key=lambda z: z[0])
        return out

    def neg_search(self, c, carried, rng):
        v = self.LibI @ c; sc = np.abs(v).mean()
        j = int(np.argmin(v))
        if v[j] < -1e-9 * sc:
            return float(v[j] / sc), self.LibX[j]
        starts = [self.LibX[i] for i in np.argsort(v)[:8]] + list(rng.normal(size=(8, self.n))) + list(carried[-12:])   # B1T D1 (c)
        val, x = self.fmin(c, np.array(starts), stop_below=STOP)[0]
        return (float(val), x) if val < STOP else (float(val), None)

    def label(self, x):
        info = GR.orbit_info_S(self.S, x)
        nmax = max(info['normR'], info['normL'], info['normP'], info['normS'])
        z = lambda k: info[k] < 1e-5 * nmax
        if GR.is_D5_S(info):
            lab = 'D5'
        elif z('normR') and z('normL') and z('normS'):
            lab = 'PHI'
        elif z('normR') and z('normL') and z('normP'):
            lab = 'SIG'
        elif z('normR') and z('normL'):
            lab = 'PHI+SIG'
        elif z('normP') and z('normS'):
            lab = 'DELTA'
        else:
            lab = 'OTHER'
        sig = 'R%d%s_L%d%s_P%d_S%d_s%d' % (info['rankR'], 'z' if z('normR') else '', info['rankL'], 'z' if z('normL') else '',
                                           int(not z('normP')), int(not z('normS')), info['stab'])
        return lab, sig, {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in info.items()}

    def outcome(self, lamN, Lb, e, eps, carried, rng):
        """B1T's O1-O4 (b1t_lib.B1T.outcome) with this content's objects."""
        c0 = self.start(lamN, e, eps); v0 = self.LibI @ c0
        if v0.min() <= 0:
            j = int(np.argmin(v0)); lab, sig, _ = self.label(self.LibX[j])
            return dict(out='UNBOUNDED-START', label=lab, sig=sig, lib=(self.spnames[j] if j < self.nsp else 'random'))
        sol, L = self.flow(c0, Lb); xend = float(sol.t[-1]); capped = sol.status == 1
        grid = np.unique(np.concatenate([[0.0], np.geomspace(1e-9, xend, 400)]))
        vD = lambda x: float((self.ID5 @ sol.sol(x)).min())
        vals = np.array([vD(x) for x in grid]); k = np.nonzero(vals <= 0)[0]
        if not len(k):
            ce = sol.sol(xend); ve = self.LibI @ ce
            if capped or ve.min() < 0:
                j = int(np.argmin(ve)); lab, sig, _ = self.label(self.LibX[j])
                return dict(out='NOT-D5', why='D5 never flat', label=lab, sig=sig, capped=bool(capped), xend=xend,
                            lib=(self.spnames[j] if j < self.nsp else 'random'), cert=[float(z) for z in self.LibX[j]])
            return dict(out='NO-EXIT', xend=xend, vD5_end=float(vals[-1]))
        k = k[0]
        if k == 0:
            return dict(out='UNBOUNDED-START', label='D5', sig='D5 at x=0')
        xD = brentq(vD, grid[k - 1], grid[k], xtol=1e-14, rtol=1e-12)
        for frac in (0.999, 0.9):
            val, x = self.neg_search(sol.sol(frac * xD), carried, rng)
            if x is not None:
                lab, sig, _ = self.label(x); carried.append(x)
                return dict(out='NOT-D5', why=f'negative direction at {frac} x_D5', value=val, label=lab, sig=sig, xD5=float(xD),
                            cert=[float(z) for z in x])
        return dict(out='D5-FIRST', xD5=float(xD), mustar=Lb * math.exp(-xD), cnorm_exit=float(np.linalg.norm(sol.sol(xD))))

    # ---- GL-W's own GW point (for the definition of the sets and for K-0) ----
    def glw_point(self, Lb, lamN):
        return self.glw.point(self.up(), Lb, lamN)
