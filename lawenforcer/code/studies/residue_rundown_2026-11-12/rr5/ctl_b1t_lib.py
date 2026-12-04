"""Test B1T common code (protocol working/B1T_PROTOCOL.txt, frozen prefix sha256 acb7e82b...5605).
W1's engine and Test IRU's library are imported read-only."""
import sys, pathlib, hashlib, math
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parents[1] / 'b1_tolerance_2026-11-10' / 'working' / 'B1T_PROTOCOL.txt'   # RR5 copy: path only
FROZEN = 'acb7e82bcaf2ce6ecda077a712323c361ab43fc014b2511ea9fa93da14dd5605'
MARK = b'----- marker: everything above this line is frozen -----'
_b = PROTO.read_bytes()
assert hashlib.sha256(_b[:_b.index(MARK) + len(MARK)]).hexdigest() == FROZEN, 'protocol prefix changed'

IRUDIR = HERE.parents[1] / 'ir_universality_2026-11-09' / 'iru'
sys.path.insert(0, str(IRUDIR))
from iru_lib import IRU, fmin                                     # noqa: E402

MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480; LB = 1.0e16
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
STOP = -1e-6
SETS = {'W': (1.0, 0.5, 'D'), 'L0.1': (0.1, 0.5, 'D'), 'L0.3': (0.3, 0.5, 'D'), 'L3': (3.0, 0.5, 'D'), 'L30': (30.0, 0.5, 'D'),
        'L1e4': (1.0e4, 0.5, 'D'), 'V': (1.0, 0.3, 'H')}


def metric(Gm):
    """symmetric M with T[m,k,l] = sum_n M[m,n] Gm[n,k,l] symmetric in (m,k). Returns M (positive), singular values."""
    K = Gm.shape[0]; pairs = [(a, b) for a in range(K) for b in range(a, K)]
    iu = [(m, k) for m in range(K) for k in range(m + 1, K)]
    A = np.zeros((len(iu) * K, len(pairs)))
    for p, (a, b) in enumerate(pairs):
        T = np.zeros((K, K, K)); T[a] += Gm[b]
        if a != b:
            T[b] += Gm[a]
        D = T - T.transpose(1, 0, 2)
        A[:, p] = np.array([D[m, k] for (m, k) in iu]).ravel()
    AtA = A.T @ A; w, V = np.linalg.eigh(AtA)
    x = V[:, 0]; M = np.zeros((K, K))
    for p, (a, b) in enumerate(pairs):
        M[a, b] = x[p]; M[b, a] = x[p]
    if np.trace(M) < 0:
        M = -M
    return M, np.sqrt(np.abs(w[:3]))


class B1T:
    def __init__(self):
        self.u = IRU(); u = self.u; self.w = u.w; self.K = u.K
        self.Gm = u.Gm; self.cN = u.cN; self.Q = u.Q['E']
        self.names = list(u.sp); self.iD5 = [self.names.index('D5_R'), self.names.index('D5_L')]
        self.ID5 = u.LibI[self.iD5]
        self._up = {}

    # ---- metric and directions ----
    def setup_metric(self):
        M, sv = metric(self.Gm); self.M = M; self.sv = sv
        T = np.einsum('mn,nkl->mkl', M, self.Gm)
        self.sym_res = float(np.abs(T - T.transpose(1, 0, 2)).max() / np.abs(T).max())
        self.M_eigs = np.linalg.eigvalsh(M)
        Q = self.Q; ME = Q.T @ M @ Q; L = np.einsum('mkl,l->mk', self.Gm, self.cN); LE = Q.T @ L @ Q
        S = ME @ LE; self.S_asym = float(np.abs(S - S.T).max() / np.abs(S).max())
        lam, V = eigh(0.5 * (S + S.T), ME)
        self.lam = lam / 272.0
        self.nNM = float(np.sqrt(self.cN @ M @ self.cN))
        un = [i for i in range(len(lam)) if abs(self.lam[i] - 24 / 272) < 1e-6]
        st = [i for i in range(len(lam)) if abs(self.lam[i] - 288 / 272) < 1e-6]
        self.basis = [Q @ V[:, i] for i in un + st]; self.n_un = len(un); self.n_st = len(st)
        return self

    def directions(self):
        """64 directions: +-e_i (40), then 24 random M-unit vectors in the unstable space."""
        out = []
        for i, e in enumerate(self.basis):
            out.append((f'+e{i + 1}', e)); out.append((f'-e{i + 1}', -e))
        rng = np.random.default_rng(20261110 + 77)
        for j in range(24):
            a = rng.normal(size=self.n_un); a /= np.linalg.norm(a)
            out.append((f'r{j + 1}', sum(a[i] * self.basis[i] for i in range(self.n_un))))
        return out

    # ---- flow ----
    def up(self, fm, pat):
        if (fm, pat) not in self._up:
            fam0 = [{'f': fm * PATS[pat][i], 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]
            self._up[(fm, pat)] = self.w.run_up(MR, G0, fam0, LB)
        return self._up[(fm, pat)]

    def start(self, lamN, e, eps):
        return lamN * (self.cN + eps * self.nNM * e)

    def flow(self, c0, fm, pat):
        su = self.up(fm, pat); tL = math.log(LB); L = tL - math.log(MR); w = self.w
        def rhs(x, c):
            g, fam = w.unpack(su.sol(tL - x)); return -w.beta_c(c, g, fam)
        cap = lambda x, c: np.linalg.norm(c) - 1e9 * max(1.0, np.linalg.norm(c0))
        cap.terminal = True
        sol = solve_ivp(rhs, (0.0, L), c0, method='LSODA', rtol=1e-9, atol=1e-12 * np.linalg.norm(c0), dense_output=True, events=cap)
        return sol, L

    def neg_search(self, c, carried, rng):
        """a unit vector with V_c < STOP (relative), or None. Returns (value, x)."""
        u = self.u; v = u.LibI @ c; sc = np.abs(v).mean()
        j = int(np.argmin(v))
        if v[j] < -1e-9 * sc:
            return float(v[j] / sc), u.LibX[j]
        starts = [u.LibX[i] for i in np.argsort(v)[:8]] + list(rng.normal(size=(8, u.n))) + list(carried[-12:])   # D1 (c)
        val, x = fmin(u, c, np.array(starts), stop_below=STOP)[0]
        return (float(val), x) if val < STOP else (float(val), None)

    def outcome(self, lamN, e, eps, fm, pat, carried, rng):
        u = self.u; c0 = self.start(lamN, e, eps); v0 = u.LibI @ c0
        if v0.min() <= 0:
            j = int(np.argmin(v0)); lab, sig, _ = u.label(u.LibX[j])
            return dict(out='UNBOUNDED-START', label=lab, sig=sig)
        sol, L = self.flow(c0, fm, pat); xend = float(sol.t[-1]); capped = sol.status == 1
        grid = np.unique(np.concatenate([[0.0], np.geomspace(1e-9, xend, 400)]))
        vD = lambda x: float((self.ID5 @ sol.sol(x)).min())
        vals = np.array([vD(x) for x in grid]); k = np.nonzero(vals <= 0)[0]
        if not len(k):
            ce = sol.sol(xend); ve = u.LibI @ ce
            if capped or ve.min() < 0:
                j = int(np.argmin(ve)); lab, sig, _ = u.label(u.LibX[j])
                return dict(out='NOT-D5', why='D5 never flat', label=lab, sig=sig, capped=bool(capped), xend=xend)
            return dict(out='NO-EXIT', xend=xend)
        k = k[0]; xD = brentq(vD, grid[k - 1], grid[k], xtol=1e-14, rtol=1e-12)
        for frac in (0.999, 0.9):
            val, x = self.neg_search(sol.sol(frac * xD), carried, rng)
            if x is not None:
                lab, sig, _ = u.label(x); carried.append(x)
                return dict(out='NOT-D5', why=f'negative direction at {frac} x_D5', value=val, label=lab, sig=sig, xD5=float(xD),
                            cert=[float(z) for z in x])
        return dict(out='D5-FIRST', xD5=float(xD), mustar=LB * math.exp(-xD), cnorm_exit=float(np.linalg.norm(sol.sol(xD))))
