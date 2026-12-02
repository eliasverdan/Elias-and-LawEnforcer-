"""Check VC: shared machinery (PROTOCOL_VC.txt, frozen 2026-11-23T13:51:53Z, prefix sha256 b78dec9e...fb95).

The benchmark K1 and its couplings at any scale come from Check RI's ri_common (read-only import: the 191 engine, K1's
runs, run_below to 0.2 m_R). On top of it, the potential on the 18-dimensional subspace X = span(n, n_L) + the 16
doublet components (n the D5 direction, n_L its mirror D5_L; the doublet block is the one that carries the tuned mass
m_t^2), with fields in units of m_R and the couplings at mu = x m_R:

  V0(y) = (couplings . quartic)(E y) + m_t^2 / 2 |doublet part|^2        (E: the 248 x 18 orthonormal basis of X)
  V1(y) = (1/64 pi^2) [ sum_scalars m^4 (ln m^2/mu^2 - 3/2) + 3 sum_vectors m^4 (ln m^2/mu^2 - 5/6)
                        - 2 sum_fermions m^4 (ln m^2/mu^2 - 3/2) ]        (log |m^2|: the real part)
  conv 'H': the record's heavy-only convention (computation CB / Check BV / Check RI): scalars projected on the
            complement of {n, r(x), the Goldstones of n, the electroweak Goldstones of r(x)}, vectors and fermions on
            the states massive at D5; conv 'F': all 248 scalars, 21 vectors and 48 fermion eigenvalues.
  VT(y, T) = V0 + V1(F) + (T^4 / 2 pi^2) [ sum_s J_B + 3 sum_v J_B - 2 sum_f J_F ](m^2/T^2), J at max(m^2, 0).

The scalar mass matrix on X is built from the quartic's Hessian bilinears G_ab (B.hess by polarisation, contracted
with the couplings), cached per x in $VC_CACHE if that is set. Analytic gradients (Hellmann-Feynman traces).
"""
import hashlib
import json
import math
import os
import pathlib
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
MARK = b'----- marker: everything above this line is frozen -----'
OWN_PREFIX = 'b78dec9e6afb28d86f8d0216dd70872227bbbcec761c69034a9b1cbf657afb95'   # PROTOCOL_VC, frozen 13:51:53Z
if OWN_PREFIX is not None:
    _b = (HERE.parent / 'PROTOCOL_VC.txt').read_bytes()
    assert hashlib.sha256(_b[:_b.index(MARK)]).hexdigest() == OWN_PREFIX, 'PROTOCOL_VC prefix changed'
    assert OWN_PREFIX in (HERE.parent / 'FREEZE_WITNESS_VC.txt').read_text(encoding='utf-8')

RIW = NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working'
if str(RIW) not in sys.path:
    sys.path.insert(0, str(RIW))
import numpy as np   # noqa: E402
from scipy.integrate import quad, solve_ivp   # noqa: E402
from scipy.interpolate import CubicSpline   # noqa: E402
from scipy.optimize import brentq   # noqa: E402

_t0 = time.time()
import ri_common as RC   # noqa: E402  (read-only)

R, S, C, hs, EN, RF = RC.R, RC.S, RC.C, RC.hs, RC.EN, RC.RF
B = S.M.B
N = C.n
MR = RC.MR
DOUB = list(hs.H.DOUB)
K64 = 1.0 / (64 * math.pi ** 2)
TAU_U = 6.62e41                       # the record's age of the Universe in GeV^-1 (GL-JN4's needed_at_mR)
S_CRIT = 4 * math.log(TAU_U * MR)     # 4 ln(tau_U m_R)
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
CACHE = pathlib.Path(os.environ['VC_CACHE']) if os.environ.get('VC_CACHE') else None


def unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


n_D5 = unit(S.nD5)
n_L = unit(S.sp['D5_L'])
DIM = 2 + len(DOUB)
E = np.zeros((N, DIM)); E[:, 0] = n_D5; E[:, 1] = n_L
for _k, _i in enumerate(DOUB):
    E[_i, 2 + _k] = 1.0
assert np.allclose(E.T @ E, np.eye(DIM), atol=1e-12)
DMASK = np.zeros(DIM); DMASK[2:] = 1.0
PDN = np.zeros(N); PDN[DOUB] = 1.0

_bv = json.loads((RC.BVW / 'out' / 'bv_run_K1.json').read_text(encoding='utf-8'))
BV = {}
for _row in _bv['scales']:
    _o = _row['one']
    BV[float(_row['x'])] = dict(s0=_o['s0'] * _row['x'], mt2=_o['mt2'] * _row['x'] ** 2, lam=_o['lam'], Mh=_o['Mh'],
                                B_eff=_o['B_eff'])
SETUP_SEC = round(time.time() - _t0, 1)


def coords(phi):
    return E.T @ phi


def eigh_robust(M):
    """numpy's eigh, falling back to LAPACK's MRRR driver (scipy, 'evr') and then 'ev' when the divide-and-conquer
    driver fails to converge (DEVIATIONS_VC D5: seen once on a finite, highly degenerate 248 x 248 matrix)."""
    try:
        return np.linalg.eigh(M)
    except np.linalg.LinAlgError:
        import scipy.linalg as _sl
        try:
            return _sl.eigh(M, driver='evr')
        except Exception:
            return _sl.eigh(M, driver='ev')


def file_sha(path):
    """sha256 of a driver as it is run (DISPOSITIONS_BV F12 (b))."""
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def rdir_at(x):
    """the light direction at mu = x m_R (own_matching's rdir, as Check BV used at each matching scale)."""
    t = math.log(MR * x)
    om = RF.own_matching(R, RC.RUN, t=t, below=RC.BELOW if x < 1 else None, modes=('proj',), do_dk1=False)
    return np.asarray(om['_rdir'], float)


# ---------------------------------------------------------------- thermal functions
def _jb(y):
    f = lambda u: u * u * math.log1p(-math.exp(-math.sqrt(u * u + y))) if u * u + y > 0 else 0.0
    return quad(f, 0, 60, limit=400, epsabs=1e-13, epsrel=1e-12)[0]


def _jf(y):
    f = lambda u: u * u * math.log1p(math.exp(-math.sqrt(u * u + y)))
    return quad(f, 0, 60, limit=400, epsabs=1e-13, epsrel=1e-12)[0]


_Y = np.concatenate([np.linspace(0, 1, 201) ** 2, 1 + np.linspace(0, 1, 400)[1:] ** 2 * 899])   # y in [0, 900]
_JB = CubicSpline(_Y, [_jb(y) for y in _Y]); _JF = CubicSpline(_Y, [_jf(y) for y in _Y])
_dJB = _JB.derivative(); _dJF = _JF.derivative()


def JB(y):
    y = np.clip(np.asarray(y, float), 0.0, None)
    return np.where(y < 900, _JB(np.minimum(y, 900)), 0.0)


def JF(y):
    y = np.clip(np.asarray(y, float), 0.0, None)
    return np.where(y < 900, _JF(np.minimum(y, 900)), 0.0)


def dJB(y):
    y = np.asarray(y, float)
    return np.where((y > 0) & (y < 900), _dJB(np.clip(y, 0, 900)), 0.0)


def dJF(y):
    y = np.asarray(y, float)
    return np.where((y > 0) & (y < 900), _dJF(np.clip(y, 0, 900)), 0.0)


# ---------------------------------------------------------------- the subspace potential
class Sub:
    """V on X at mu = x m_R, with K1's couplings there and Check BV's tuned m_t^2 at that x (one loop, heavy-only)."""

    def __init__(self, x, log=print):
        self.x = float(x); self.mu2 = self.x ** 2
        tau = math.log(self.x)
        self.c, self.g, self.fam = RC.couplings(tau)
        self.gg = {0: self.g['4'], 1: self.g['L'], 2: self.g['R']}
        bv = BV[self.x]
        self.s0 = bv['s0']; self.mt2 = bv['mt2']
        self.y_fv = np.zeros(DIM); self.y_fv[0] = self.s0
        self.y_mirror = np.zeros(DIM); self.y_mirror[1] = self.s0
        t0 = time.time()
        self.G = self._hessian_bilinears(log)
        self.T4 = np.einsum('abij,ic,jd->abcd', self.G, E, E, optimize=True)
        gv = np.array([self.gg[f] for f in C.factor])
        self.Ua = np.array([(C.t @ E[:, a]).T * gv for a in range(DIM)])            # (DIM, N, 21)
        self.Fa = [np.array([sum(cpf[k] * S.M.ys[k](E[:, a]) for k in S.names) for a in range(DIM)])
                   for cpf in self.fam]                                               # per family (DIM, 16, 16)
        self.r = rdir_at(self.x)
        self.y_r = coords(self.r)
        self._projections()
        log(f'Sub(x = {self.x}): s0 {self.s0:.8f} m_R, m_t^2 {self.mt2:+.8f} m_R^2, |r(x) in X| {np.linalg.norm(self.y_r):.12f} '
            f'({time.time() - t0:.0f} s)')

    # -- set-up
    def _hessian_bilinears(self, log):
        key = None
        if CACHE is not None:
            CACHE.mkdir(parents=True, exist_ok=True)
            h = hashlib.sha256(np.ascontiguousarray(self.c).tobytes() + E.tobytes()).hexdigest()[:16]
            key = CACHE / f'G_x{self.x:g}_{h}.npy'
            if key.exists():
                return np.load(key)
        Hs = {}
        for a in range(DIM):
            Hs[(a, a)] = np.tensordot(self.c, np.array(B.hess(E[:, a])), axes=1)
        G = np.zeros((DIM, DIM, N, N))
        for a in range(DIM):
            G[a, a] = Hs[(a, a)]
            for b in range(a + 1, DIM):
                Hab = np.tensordot(self.c, np.array(B.hess(E[:, a] + E[:, b])), axes=1)
                G[a, b] = G[b, a] = 0.5 * (Hab - Hs[(a, a)] - Hs[(b, b)])
        G = 0.5 * (G + G.transpose(0, 1, 3, 2))
        if key is not None:
            np.save(key, G)
        return G

    def _projections(self):
        n = n_D5; r = self.r
        Tn = C.t @ n
        U, sv, _ = np.linalg.svd(Tn, full_matrices=True)
        rank = int((sv > 1e-9 * sv.max()).sum())
        Tu = np.einsum('ga,gij->aij', U[:, rank:], C.t)
        ew = np.array([Tu[a] @ r for a in range(Tu.shape[0])])
        L = np.concatenate([Tn.T, n[:, None], r[:, None], ew.T], axis=1)
        UL, sL, _ = np.linalg.svd(L, full_matrices=False)
        UL = UL[:, sL > 1e-9 * sL.max()]
        w, V = np.linalg.eigh(np.eye(N) - UL @ UL.T)
        self.Qs = V[:, w > 0.5]
        wv, Uv = np.linalg.eigh(C.mass2(n, self.gg)); self.Qv = Uv[:, wv > 1e-8 * wv.max()]
        self.Qf = []
        for cpf in self.fam:
            F = sum(cpf[k] * S.M.ys[k](n) for k in S.names)
            wf, Uf = np.linalg.eigh(F @ F.conj().T)
            self.Qf.append(Uf[:, wf > 1e-8 * max(wf.max(), 1e-300)])

    # -- mass matrices on X
    def Ms(self, y):
        M = np.tensordot(y, np.tensordot(y, self.G, axes=(0, 0)), axes=(0, 0))
        M[np.diag_indices(N)] += self.mt2 * PDN
        return M

    def Uv(self, y):
        return np.tensordot(y, self.Ua, axes=(0, 0))

    def MF(self, y):
        return [np.tensordot(y, Fa, axes=(0, 0)) for Fa in self.Fa]

    # -- potentials
    def V0(self, y):
        q = np.einsum('abcd,a,b,c,d->', self.T4, y, y, y, y, optimize=True) / 12.0
        return float(q + 0.5 * self.mt2 * float(DMASK @ (y * y)))

    def grad0(self, y):
        return np.einsum('abcd,a,b,d->c', self.T4, y, y, y, optimize=True) / 3.0 + self.mt2 * DMASK * y

    def _spectra(self, y, conv, vecs):
        Ms = self.Ms(y); U = self.Uv(y); Mv = U.T @ U; MFs = self.MF(y)
        out = []
        if conv == 'H':
            Ms_ = self.Qs.T @ Ms @ self.Qs; Mv_ = self.Qv.T @ Mv @ self.Qv
            As = [Q.conj().T @ (F @ F.conj().T) @ Q for F, Q in zip(MFs, self.Qf)]
        else:
            Ms_ = Ms; Mv_ = Mv; As = [F @ F.conj().T for F in MFs]
        if vecs:
            ws, Vs = eigh_robust(0.5 * (Ms_ + Ms_.T)); wv, Vv = eigh_robust(0.5 * (Mv_ + Mv_.T))
            fl = [eigh_robust(0.5 * (A + A.conj().T)) for A in As]
        else:
            ws = np.linalg.eigvalsh(0.5 * (Ms_ + Ms_.T)); wv = np.linalg.eigvalsh(0.5 * (Mv_ + Mv_.T))
            fl = [(np.linalg.eigvalsh(0.5 * (A + A.conj().T)), None) for A in As]
            Vs = Vv = None
        return dict(ws=ws, Vs=Vs, wv=wv, Vv=Vv, fl=fl, U=U, MFs=MFs)

    def _cw(self, m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-30]
        return mult * K64 * float(np.sum(m2 * m2 * (np.log(np.abs(m2) / self.mu2) - cst)))

    def _dcw(self, m2, cst, mult):
        out = np.zeros_like(m2)
        k = np.abs(m2) > 1e-30
        out[k] = mult * K64 * m2[k] * (2 * np.log(np.abs(m2[k]) / self.mu2) - 2 * cst + 1)
        return out

    def V1(self, y, conv='H', sp=None):
        sp = sp or self._spectra(y, conv, False)
        v = self._cw(sp['ws'], 1.5, 1) + self._cw(sp['wv'], 5 / 6, 3)
        for wf, _ in sp['fl']:
            v += self._cw(wf, 1.5, -2)
        return v

    def V(self, y, conv='H'):
        return self.V0(y) + self.V1(y, conv)

    def _grad_from(self, y, conv, sp, fs, fv, ff):
        """sum over states of f(m^2) d m^2 / dy_a, with f the given derivative weights per eigenvalue."""
        Ws = (sp['Vs'] * fs) @ sp['Vs'].T
        Wv = (sp['Vv'] * fv) @ sp['Vv'].T
        if conv == 'H':
            Ws = self.Qs @ Ws @ self.Qs.T; Wv = self.Qv @ Wv @ self.Qv.T
        Gw = np.tensordot(self.G, Ws, axes=([2, 3], [0, 1]))
        g = 2.0 * Gw @ y
        g += 2.0 * np.tensordot(self.Ua, sp['U'] @ Wv, axes=([1, 2], [0, 1]))
        for (wf, Vf), F, Fa, Q, f in zip(sp['fl'], sp['MFs'], self.Fa, self.Qf, ff):
            Wf = (Vf * f) @ Vf.conj().T
            if conv == 'H':
                Wf = Q @ Wf @ Q.conj().T
            X = F.conj().T @ Wf
            g += 2.0 * np.real(np.einsum('ij,aji->a', X, Fa))
        return g

    def grad(self, y, conv='H'):
        sp = self._spectra(y, conv, True)
        fs = self._dcw(sp['ws'], 1.5, 1); fv = self._dcw(sp['wv'], 5 / 6, 3)
        ff = [self._dcw(wf, 1.5, -2) for wf, _ in sp['fl']]
        return self.grad0(y) + self._grad_from(y, conv, sp, fs, fv, ff)

    def V_and_grad(self, y, conv='H'):
        sp = self._spectra(y, conv, True)
        v = self.V0(y) + self.V1(y, conv, sp)
        fs = self._dcw(sp['ws'], 1.5, 1); fv = self._dcw(sp['wv'], 5 / 6, 3)
        ff = [self._dcw(wf, 1.5, -2) for wf, _ in sp['fl']]
        return v, self.grad0(y) + self._grad_from(y, conv, sp, fs, fv, ff)

    # -- the false vacuum (DEVIATIONS_VC D2)
    def set_fv(self, conv):
        """convention H: Check BV's s0 (stationary there). Convention F: the stationary point of V_F over (s, s_L) at
        d = 0 started from s0 (D2); the mirror point follows."""
        from scipy.optimize import minimize as _min
        if conv != 'F':
            return dict(s=float(self.y_fv[0]), sL=float(self.y_fv[1]), moved=False)

        def f2(z):
            y = np.zeros(DIM); y[0], y[1] = z
            v, g = self.V_and_grad(y, 'F')
            return v, g[:2]
        res = _min(f2, np.array([self.s0, 0.0]), jac=True, method='L-BFGS-B', options=dict(gtol=1e-13, ftol=1e-16))
        self.y_fv = np.zeros(DIM); self.y_fv[:2] = res.x
        self.y_mirror = np.zeros(DIM); self.y_mirror[0] = res.x[1]; self.y_mirror[1] = res.x[0]
        return dict(s=float(res.x[0]), sL=float(res.x[1]), moved=True, s_bv=self.s0,
                    grad=float(np.abs(self.grad(self.y_fv, 'F')).max()))

    def retune_joint(self, conv, iters=25):
        """DEVIATIONS_VC D6: the false vacuum and m_t^2 found together, as Check BV's joint vacuum and tuning did, in
        either convention: minimise V over (s, s_L) at d = 0, then shift m_t^2 so that the lowest doublet-block
        eigenvalue of the X-Hessian there is zero; repeat until |grad| <= 1e-11 and |w| <= 1e-12."""
        from scipy.optimize import minimize as _min
        m_bv = self.mt2; s_bv = self.s0
        z = np.array([self.y_fv[0], self.y_fv[1]])
        hist = []
        for it in range(iters):
            def f2(zz):
                y = np.zeros(DIM); y[0], y[1] = zz
                v, g = self.V_and_grad(y, conv)
                return v, g[:2]
            res = _min(f2, z, jac=True, method='L-BFGS-B', options=dict(gtol=1e-14, ftol=1e-17, maxiter=500))
            z = res.x
            self.y_fv = np.zeros(DIM); self.y_fv[:2] = z
            w, U = np.linalg.eigh(self.doublet_hessian(conv))
            self.mt2 -= w[0]
            g = float(np.abs(self.grad(self.y_fv, conv)).max())
            hist.append(dict(it=it, s=float(z[0]), sL=float(z[1]), w0=float(w[0]), mt2=self.mt2, grad=g))
            if abs(w[0]) <= 1e-12 and g <= 1e-11:
                break
        self.y_mirror = np.zeros(DIM); self.y_mirror[0] = self.y_fv[1]; self.y_mirror[1] = self.y_fv[0]
        w, U = np.linalg.eigh(self.doublet_hessian(conv))
        yl = np.zeros(DIM); yl[2:] = U[:, 0]
        if yl @ self.y_r < 0:
            yl = -yl
        self.y_light = yl
        k = [i for i in range(len(w)) if abs(w[i] - w[0]) <= 1e-7 * max(1.0, abs(w[0]))]
        yr = self.y_r[2:] / np.linalg.norm(self.y_r[2:])
        wgt = float(np.sum((U[:, k].T @ yr) ** 2))
        return dict(mt2_bv=m_bv, mt2=self.mt2, shift=self.mt2 - m_bv, s_bv=s_bv, s=float(self.y_fv[0]),
                    sL=float(self.y_fv[1]), ds=float(self.y_fv[0] - s_bv), residual=float(w[0]), next=float(w[len(k)]),
                    multiplicity=len(k), r_weight_lowest=wgt, overlap_multiplet=math.sqrt(wgt),
                    grad=float(np.abs(self.grad(self.y_fv, conv)).max()), iterations=len(hist), history=hist)

    def multiplet_weight(self, conv, tol=1e-7):
        """r(x)'s weight in the lowest multiplet of the doublet block at y_fv (DEVIATIONS_VC D1)."""
        w, U = np.linalg.eigh(self.doublet_hessian(conv))
        k = [i for i in range(len(w)) if abs(w[i] - w[0]) <= tol * max(1.0, abs(w[0]))]
        yr = self.y_r[2:] / np.linalg.norm(self.y_r[2:])
        return float(np.sum((U[:, k].T @ yr) ** 2)), len(k)

    # -- the tuning on X
    def doublet_hessian(self, conv, h=1e-4):
        Hd = np.zeros((DIM - 2, DIM - 2))
        for a in range(2, DIM):
            e = np.zeros(DIM); e[a] = h
            Hd[:, a - 2] = ((self.grad(self.y_fv + e, conv) - self.grad(self.y_fv - e, conv)) / (2 * h))[2:]
        return 0.5 * (Hd + Hd.T)

    def retune(self, conv, iters=4):
        """m_t^2 shifted so that the lowest eigenvalue of the doublet block of the X-Hessian at y_fv is zero (the light
        direction exactly massless in this convention); returns the shift from Check BV's value, the residual, and the
        light eigenvector (in X coordinates) with its overlap with r(x)."""
        m_bv = self.mt2
        for _ in range(iters):
            w, U = np.linalg.eigh(self.doublet_hessian(conv))
            self.mt2 -= w[0]
        w, U = np.linalg.eigh(self.doublet_hessian(conv))
        yl = np.zeros(DIM); yl[2:] = U[:, 0]
        if yl @ self.y_r < 0:
            yl = -yl
        self.y_light = yl
        return dict(mt2_bv=m_bv, mt2=self.mt2, shift=self.mt2 - m_bv, residual=float(w[0]), next=float(w[1]),
                    overlap_r=float(abs(yl @ self.y_r) / np.linalg.norm(self.y_r)))

    # -- finite temperature (conv 'F' only)
    def VT_and_grad(self, y, T):
        sp = self._spectra(y, 'F', True)
        v = self.V0(y) + self.V1(y, 'F', sp)
        fs = self._dcw(sp['ws'], 1.5, 1); fv = self._dcw(sp['wv'], 5 / 6, 3)
        ff = [self._dcw(wf, 1.5, -2) for wf, _ in sp['fl']]
        if T > 0:
            T2 = T * T; pref = T2 * T2 / (2 * math.pi ** 2)
            v += pref * (float(np.sum(JB(sp['ws'] / T2))) + 3 * float(np.sum(JB(sp['wv'] / T2)))
                         - 2 * sum(float(np.sum(JF(wf / T2))) for wf, _ in sp['fl']))
            fs = fs + pref / T2 * dJB(sp['ws'] / T2)
            fv = fv + 3 * pref / T2 * dJB(sp['wv'] / T2)
            ff = [f - 2 * pref / T2 * dJF(wf / T2) for f, (wf, _) in zip(ff, sp['fl'])]
        return v, self.grad0(y) + self._grad_from(y, 'F', sp, fs, fv, ff)


# ---------------------------------------------------------------- T3's trial configurations (DEVIATIONS_VC D4)
S_FIT = 0.02; S_FIT_HI = 0.12; S_TAIL = 1e-4
TRAP = getattr(np, 'trapezoid', None) or np.trapz


def make_profile(dV_of_sigma, L, n=800, nfit=21):
    """Delta V along an arc-length path of length L: a cubic spline on [S_FIT, L] (n points, spaced quadratically from
    S_FIT) and below S_FIT a least-squares fit c2 s^2 + c3 s^3 + c4 s^4 to nfit computed values on [S_FIT, S_FIT_HI]."""
    from scipy.interpolate import CubicSpline as _CS
    if L <= S_FIT_HI:
        raise ValueError('path too short for the profile')
    sg = S_FIT + (L - S_FIT) * np.linspace(0, 1, n) ** 2
    dv = np.array([dV_of_sigma(s) for s in sg])
    sf = np.linspace(S_FIT, S_FIT_HI, nfit)
    dvf = np.array([dV_of_sigma(s) for s in sf])
    Amat = np.stack([sf ** 2, sf ** 3, sf ** 4], axis=1)
    coef, *_ = np.linalg.lstsq(Amat, dvf, rcond=None)
    fit_resid = float(np.abs(Amat @ coef - dvf).max())
    return dict(L=float(L), sigma=sg, dV=dv, spline=_CS(sg, dv), poly=coef.tolist(), fit_resid=fit_resid,
                dV_min=float(dv.min()))


def profile_dV(prof, s):
    s = np.asarray(s, float)
    c2, c3, c4 = prof['poly']
    low = c2 * s ** 2 + c3 * s ** 3 + c4 * s ** 4
    mid = prof['spline'](np.clip(s, S_FIT, prof['L']))
    return np.where(s < S_FIT, low, np.where(s > prof['L'], prof['dV'][-1], mid))


def I_q(q):
    from scipy.special import gamma as _G
    return 4 * q * q * _G(2 * q - 1) / _G(2 * q + 2)


def S_trial(prof, A, q, npts=4001):
    """the CGM value pi^2 A^4 I_q^2 / (8 |U|) of phi(r) = Gamma(A (1 + (r/R)^2)^-q) (infinite if U >= 0)."""
    umax = max((A / S_TAIL) ** (1 / (2 * q)), 1e-3)
    lnu = np.linspace(math.log(1e-4), math.log(umax), npts)
    uu = np.exp(lnu)
    U = TRAP(uu ** 4 * profile_dV(prof, A * (1 + uu * uu) ** (-q)), lnu)
    if U >= 0:
        return math.inf
    return math.pi ** 2 * A ** 4 * I_q(q) ** 2 / (8 * abs(U))


# ---------------------------------------------------------------- SM side
def lambda_sm_trajectory(lam_mR, Mt=172.57, als=0.1180):
    """lambda(mu) of the SM's two-loop running (GL-W's, via glh_lib) from M_t to m_R, matched to lam_mR at m_R."""
    p = str(NOTES / 'gl_mechanisms_2026-11-06' / 'glh')
    if p not in sys.path:
        sys.path.append(p)
    import glh_lib as GH   # noqa: E402
    run = lambda l: solve_ivp(GH.beta_sm, (math.log(Mt), math.log(MR)), GH.sm_init(l, Mt=Mt, als=als), method='DOP853',
                              rtol=1e-11, atol=1e-14, dense_output=True)
    l0 = brentq(lambda l: run(l).y[4, -1] - lam_mR, 1e-4, 0.4, xtol=1e-12)
    sol = run(l0)
    return l0, sol


def clean(x):
    return RF.clean(x)
