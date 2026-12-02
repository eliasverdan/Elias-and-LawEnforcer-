"""Common machinery of the two-loop direction audit (24 Nov 2026).
- Poly: the two-loop quartic beta function on the 13-dim PQ-neutral parity-even subspace as an explicit polynomial
  (poly13.npz from precompute_poly.py; validated against GL-C's Model.beta2 in validate_poly.py).
- GY: gauge (one or two loops, GL-C's coefficients) + Yukawa (one loop, W1's general formula) running from m_R, in
  both directions.
- Flow: quartic running (one loop: W1's engine w.beta_c; two loops: + Poly), first-flat scale, global search on the
  unit sphere (W1's FastV2 + L-BFGS), tangent Hessian.
- direction library in W1's coordinates.
Nothing outside this folder is written."""
import sys, math, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize
import tl_paths
import glc_common as G
import twoloop as TL
from w1_rg import orbit_info
from fastv2 import FastV2
from ps_model import fermion_C2
from betacore import yukawa_beta_matrices

K16 = G.K16; MR = G.MR; G0 = dict(G.G0); Y3 = G.Y3
PATS = {'S': (0.0, 0.0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
KAPPA = 0.5


def fam0_of(fmax, pat, y3=Y3):
    return [{'f': fmax * PATS[pat][i], 'y': (y3 if i == 2 else 0.0)} for i in range(3)]


# ----------------------------------------------------------------------------------------------------- polynomial
class Poly:
    def __init__(self, path=None):
        d = np.load(path or (tl_paths.HERE / 'poly13.npz'), allow_pickle=True)
        self.d = {k: d[k] for k in d.files}
        self.U = d['U']; self.deg = d['deg']; self.cN = d['cN']
        self.T3 = d['T3']; self.L2 = d['L2']; self.S2 = d['S2']; self.G2 = d['G2']
        self.Qc = d['Qc']; self.y2S = d['y2S']; self.c2S = d['c2S']
        self.UdegU = np.einsum('mj,mx,mk->xjk', self.U, self.deg.astype(float), self.U)     # [X, j, k]

    @staticmethod
    def _mon(G4, G2, f, y):
        F = f * f; Y = y * y
        return dict(
            g2=np.array([G4 * G4, G4 * G2, G2 * G2]),
            g3=np.array([G4 ** 3, G4 * G4 * G2, G4 * G2 * G2, G2 ** 3]),
            y2=np.array([F * F, F * Y, Y * Y]),
            y3=np.array([F ** 3, F * F * Y, F * Y * Y, Y ** 3]),
            g1y2=np.array([G4 * F * F, G4 * F * Y, G4 * Y * Y, G2 * F * F, G2 * F * Y, G2 * Y * Y]),
            g2y1=np.array([G4 * G4 * F, G4 * G4 * Y, G4 * G2 * F, G4 * G2 * Y, G2 * G2 * F, G2 * G2 * Y]),
            qg=np.array([G4 * G4, G4 * G2, G2 * G2, 0, 0, 0, 0, 0, 0, 0]),
            qy4=np.array([0, 0, 0, F * F, F * Y, Y * Y, 0, 0, 0, 0]),
            qgy=np.array([0, 0, 0, 0, 0, 0, G4 * F, G4 * Y, G2 * F, G2 * Y]))

    def pieces_a(self, a, g, fam):
        """two-loop da/dt x (16 pi^2)^2 split by coupling order; a: 13-vector; g: dict with g_L = g_R; fam: list of
        dict f, y. Returns dict piece -> 13-vector."""
        assert abs(g['L'] - g['R']) < 1e-12
        d = self.d
        G4 = g['4'] ** 2; G2 = g['R'] ** 2
        Gf = np.array([G4, G2, G2])
        m0 = self._mon(G4, G2, 0.0, 0.0)
        mf = [self._mon(G4, G2, cp['f'], cp['y']) for cp in fam]
        aa = np.outer(a, a)
        lam2 = np.einsum('xkl,kl->x', self.L2, aa)                                   # Lambda^2 per group
        S2aa = np.einsum('jxkl,kl->jx', self.S2, aa); G2aa = np.einsum('jfkl,kl->jf', self.G2, aa)
        y2 = sum(cp['f'] ** 2 * self.y2S[0] + cp['y'] ** 2 * self.y2S[1] for cp in fam)
        c2 = Gf @ self.c2S
        wf = lambda Qg: np.einsum('x,xjk,k->j', Qg, self.UdegU, a)
        out = {}
        out['l3'] = np.einsum('jklm,k,l,m->j', self.T3, a, a, a) + wf(0.5 * lam2)
        out['l2g2'] = S2aa @ c2 - 3.0 * (G2aa @ Gf)
        out['l2y2'] = -2 * KAPPA * (S2aa @ y2)
        out['l1g4'] = np.einsum('jmk,m,k->j', d['Alam'] + d['Abarlam'], m0['g2'], a) + wf(m0['qg'] @ self.Qc)
        out['l1y4'] = sum(np.einsum('jmk,m,k->j', d['Hlam'], mm['y2'], a) + wf(mm['qy4'] @ self.Qc) for mm in mf)
        out['l1g2y2'] = sum(wf(mm['qgy'] @ self.Qc) for mm in mf)
        out['g6'] = (d['A6'] + d['AS'] + d['Ag']) @ m0['g3']
        out['y6'] = sum(d['H6'] @ mm['y3'] for mm in mf)
        out['g2y4'] = sum(d['HSF'] @ mm['g1y2'] for mm in mf)
        out['g4y2'] = sum(d['BY'] @ mm['g2y1'] for mm in mf)
        return out

    def beta2_a(self, a, g, fam):
        return sum(self.pieces_a(a, g, fam).values()) / K16 ** 2

    def beta2_c(self, c, g, fam):
        return self.U @ self.beta2_a(self.U.T @ c, g, fam)


# ----------------------------------------------------------------------------------------------------- model
_M = {}
def model(npts=20):
    if 'm' not in _M:
        _M['m'] = G.Model(npts=npts, verbose=False)
    return _M['m']


# ----------------------------------------------------------------------------------------------------- gauge + Yukawa
class GY:
    """gauge (loops = 1 or 2) + one-loop Yukawa, from m_R up to t_hi and (if t_lo < ln m_R) down to t_lo."""
    def __init__(self, m, fam0, loops=1, t_hi=None, t_lo=None, g0=None, mR=MR):
        self.m = m; w = m.w; g0 = g0 or G0
        if loops == 2 and m.gauge2 is None:
            m.gauge_coeffs()
        nf = len(fam0); self.nf = nf
        bv = np.array([w.b['4'], w.b['L'], w.b['R']])
        def pack(g, fam): return np.array([g['4'], g['L'], g['R']] + [fam[i][s] for i in range(nf) for s in ('f', 'y')])
        self.pack = pack
        def rhs(t, v):
            g, fam = self.unpack_v(v)
            gv = v[:3]
            dg = -bv * gv ** 3 / K16
            if loops == 2:
                b1, Bm, Y4u = m.gauge2
                y4 = sum(Y4u[s] * sum(cp[s] ** 2 for cp in fam) for s in ('f', 'y'))
                dg = dg + gv ** 3 * (Bm @ (gv * gv) - y4) / K16 ** 2
            by, res = yukawa_beta_matrices(w.M.Ya, fam, fermion_C2(w.M, g))
            return pack(dict(zip(['4', 'L', 'R'], dg)), [{s: vv / K16 for s, vv in d.items()} for d in by])
        t0 = math.log(mR); self.t0 = t0
        t_hi = t_hi if t_hi is not None else math.log(2.435e18)
        ev = lambda t, v: 12.0 - np.max(np.abs(v)); ev.terminal = True
        self.up = solve_ivp(rhs, (t0, t_hi), pack(g0, fam0), method='RK45', rtol=1e-9, atol=1e-12, dense_output=True, events=ev)
        self.ok = self.up.status == 0
        self.dn = None
        if t_lo is not None and t_lo < t0:
            self.dn = solve_ivp(rhs, (t0, t_lo), pack(g0, fam0), method='RK45', rtol=1e-9, atol=1e-12, dense_output=True, events=ev)
            self.ok = self.ok and self.dn.status == 0

    def unpack_v(self, v):
        return {'4': v[0], 'L': v[1], 'R': v[2]}, [{'f': v[3 + 2 * i], 'y': v[4 + 2 * i]} for i in range(self.nf)]

    def at(self, t):
        v = self.up.sol(t) if (t >= self.t0 or self.dn is None) else self.dn.sol(t)
        return self.unpack_v(v)


# ----------------------------------------------------------------------------------------------------- directions
def _H(colour, su2):
    return np.kron(np.asarray(colour, complex), np.asarray(su2, complex)).reshape(4, 2, 4, 2)

def ec(k):
    v = np.zeros(4); v[k] = 1.0; return v

P_UP = np.array([[1, 0], [0, 0.0]]); P_DN = np.array([[0, 0], [0, 1.0]]); S_X = np.array([[0, 1], [1, 0.0]]); I2 = np.eye(2)
LL = np.outer(ec(3), ec(3)); QQ = np.outer(ec(0), ec(0))

def unit(x):
    return x / np.linalg.norm(x)

def dirvec(C, HR=None, HL=None, Phi=None):
    parts = {}
    if HR is not None: parts['R'] = HR
    if HL is not None: parts['L'] = HL
    if Phi is not None: parts['P'] = np.asarray(Phi, complex)
    return unit(C.assemble(parts))

def library(C):
    d = {}
    d['D5 (R rank-1)'] = dirvec(C, HR=_H(LL, P_UP))
    d['D5-parity (L rank-1)'] = dirvec(C, HL=_H(LL, P_UP))
    d['R colour-rank1 x su2 identity'] = dirvec(C, HR=_H(LL, I2))
    d['R colour-rank1 x su2 sigma_x'] = dirvec(C, HR=_H(LL, S_X))
    d['R colour-rank2 x up'] = dirvec(C, HR=_H(LL + QQ, P_UP))
    d['R colour-identity x up'] = dirvec(C, HR=_H(np.eye(4), P_UP))
    d['R colour-identity x identity (max rank)'] = dirvec(C, HR=_H(np.eye(4), I2))
    d['R colour-identity x sigma_x'] = dirvec(C, HR=_H(np.eye(4), S_X))
    d['R ll-up + qq-dn (Takagi rank 2)'] = dirvec(C, HR=_H(LL, P_UP) + _H(QQ, P_DN))
    d['R=L rank-1 same vector'] = dirvec(C, HR=_H(LL, P_UP), HL=_H(LL, P_UP))
    d['R+L rank-1 orth colour'] = dirvec(C, HR=_H(LL, P_UP), HL=_H(QQ, P_UP))
    d['R=L colour-rank1 x identity'] = dirvec(C, HR=_H(LL, I2), HL=_H(LL, I2))
    d['R=L colour-identity x identity'] = dirvec(C, HR=_H(np.eye(4), I2), HL=_H(np.eye(4), I2))
    d['Phi diag(1,0)'] = dirvec(C, Phi=np.diag([1.0, 0]))
    d['Phi identity (unitary)'] = dirvec(C, Phi=np.eye(2))
    for nm, ph in [('diag(1,0)', np.diag([1.0, 0])), ('diag(0,1)', np.diag([0, 1.0])), ('identity', np.eye(2) / math.sqrt(2))]:
        d['D5 + Phi ' + nm] = dirvec(C, HR=_H(LL, P_UP), Phi=ph)
    d['R=L same + Phi identity'] = dirvec(C, HR=_H(LL, P_UP), HL=_H(LL, P_UP), Phi=np.eye(2))
    d['R=L same + Phi diag(1,0)'] = dirvec(C, HR=_H(LL, P_UP), HL=_H(LL, P_UP), Phi=np.diag([1.0, 0]))
    return d

def structured_starts(C, rng, n_each=3):
    S = []
    def rc(shape): return rng.normal(size=shape) + 1j * rng.normal(size=shape)
    def rsym(k): a = rc((k, k)); return a + a.T
    for _ in range(n_each):
        c1 = rc(4); s1 = rc(2); c2 = rc(4); s2 = rc(2)
        HRr = _H(np.outer(c1, c1), np.outer(s1, s1)); HLr = _H(np.outer(c2, c2), np.outer(s2, s2))
        HRr = HRr / np.linalg.norm(HRr); HLr = HLr / np.linalg.norm(HLr)
        S.append(('rank-1 R', dirvec(C, HR=HRr)))
        S.append(('rank-1 L', dirvec(C, HL=HLr)))
        S.append(('colour-rank1 x invertible su2 (R)', dirvec(C, HR=_H(np.outer(c1, c1), rsym(2)))))
        S.append(('generic colour x rank1 su2 (R)', dirvec(C, HR=_H(rsym(4), np.outer(s1, s1)))))
        for k in (2, 3, 4):
            Hk = sum(_H(np.outer(a, a), np.outer(b, b)) for a, b in [(rc(4), rc(2)) for _ in range(k)])
            S.append((f'Takagi-rank-{k} R', dirvec(C, HR=Hk)))
        wgt = rng.uniform(0.2, 1.0)
        S.append(('R+L rank-1 mix', dirvec(C, HR=HRr, HL=wgt * HLr)))
        S.append(('R+L same colour mix', dirvec(C, HR=HRr, HL=wgt * _H(np.outer(c1, c1), np.outer(s2, s2)) / np.linalg.norm(_H(np.outer(c1, c1), np.outer(s2, s2))))))
        S.append(('pure Phi', dirvec(C, Phi=rc((2, 2)))))
        S.append(('Phi + rank-1 R', dirvec(C, HR=HRr, Phi=rng.uniform(0.2, 1.5) * rc((2, 2)) / 2)))
        S.append(('Phi + R + L', dirvec(C, HR=HRr, HL=HLr, Phi=rc((2, 2)) / 2)))
        S.append(('Phi + generic R', dirvec(C, HR=_H(rsym(4), rsym(2)), Phi=rc((2, 2)))))
    return S

def describe(C, x):
    x = unit(x)
    HR = C.tensor(x, 'R').reshape(8, 8); HL = C.tensor(x, 'L').reshape(8, 8); P = C.tensor(x, 'P')
    nR = 2 * np.sum(np.abs(HR) ** 2); nL = 2 * np.sum(np.abs(HL) ** 2); nP = 2 * np.sum(np.abs(P) ** 2)
    sR = np.linalg.svd(HR, compute_uv=False); sL = np.linalg.svd(HL, compute_uv=False); sP = np.linalg.svd(P, compute_uv=False)
    U = C.t @ x
    s = np.linalg.svd(U, compute_uv=False)
    nbroken = int((s > 1e-6 * max(1.0, s.max())).sum())
    return dict(frac=(nR, nL, nP), svR=sR, svL=sL, svP=sP, nbroken=nbroken)

def is_D5(C, x, tol=1e-3):
    d = describe(C, x)
    for fr, sv in [(d['frac'][0], d['svR']), (d['frac'][1], d['svL'])]:
        if fr > 1 - tol and sv[1] < 10 * tol * sv[0]:
            return True
    return False

def fmt(C, x):
    d = describe(C, x)
    return 'frac(R,L,Phi)=(%.3f,%.3f,%.3f) svR=%s svL=%s svPhi=%s broken=%d' % (
        *d['frac'], np.round(d['svR'][:4], 3).tolist(), np.round(d['svL'][:4], 3).tolist(), np.round(d['svP'], 3).tolist(), d['nbroken'])


# ----------------------------------------------------------------------------------------------------- flows
class Flow:
    """quartic flow from c0 at t_start down to t_end; two = False: one-loop quartics (W1 engine); True: + two-loop."""
    def __init__(self, m, gy, c0, t_start, t_end, two=False, poly=None, rtol=1e-9, extra_src=None, blow_at=1e3):
        self.m = m; self.gy = gy; w = m.w; self.two = two
        def rhs(t, c):
            g, fam = gy.at(t)
            b = w.beta_c(c, g, fam)
            if two:
                b = b + poly.beta2_c(c, g, fam)
            if extra_src is not None:
                b = b + extra_src(t, c)
            return b
        self.rhs = rhs
        blow = lambda t, c: blow_at - np.max(np.abs(c)); blow.terminal = True
        self.sol = solve_ivp(rhs, (t_start, t_end), np.array(c0, float), method='DOP853', rtol=rtol, atol=1e-13, dense_output=True, events=blow)
        self.t_start = t_start; self.t_end = self.sol.t[-1]
        self.blew = self.sol.status == 1

    def c(self, t):
        return self.sol.sol(t)


def first_flat(flow, IV, names, ngrid=600):
    """largest t <= t_start at which min over the library of V4 reaches zero; returns (t*, name) or (None, None)."""
    ts = np.linspace(flow.t_start, flow.t_end, ngrid)
    for i, t in enumerate(ts):
        vals = IV @ flow.c(t)
        j = int(np.argmin(vals))
        if vals[j] <= 0:
            if i == 0:
                return t, names[j]
            best = (-np.inf, None)
            for jj in range(len(names)):
                fa = IV[jj] @ flow.c(ts[i - 1]); fb = IV[jj] @ flow.c(t)
                if fa > 0 and fb <= 0:
                    tz = brentq(lambda tt: IV[jj] @ flow.c(tt), t, ts[i - 1], xtol=1e-12)
                    if tz > best[0]:
                        best = (tz, names[jj])
            return best
    return None, None


def minimise_from(fv, x0, maxiter=3000, mask=None):
    """L-BFGS on f(x) = V(x)/|x|^4 (scale invariant). mask: boolean array of coordinates frozen at zero."""
    def fg(x):
        r2 = x @ x
        v, g = fv.val_grad(x[None, :]); v = v[0]; g = g[0]
        gr = g / r2 ** 2 - 4 * v * x / r2 ** 3
        if mask is not None:
            gr = gr.copy(); gr[mask] = 0.0
        return v / r2 ** 2, gr
    r = minimize(fg, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=maxiter, gtol=1e-11, ftol=1e-16))
    x = unit(r.x)
    gn = np.linalg.norm(fg(x)[1])
    return r.fun, x, gn


def global_search(m, c, lib, n_random=40, n_each=3, seed=0, extra=(), jitter=0.02):
    """multistart on S^127. Returns list of (V, start name, x, grad norm) sorted ascending."""
    C = m.C; rng = np.random.default_rng(seed)
    fv = FastV2(m.w, c)
    starts = [('lib:' + k, v) for k, v in lib.items()] + structured_starts(C, rng, n_each)
    starts += [('random', unit(rng.normal(size=C.n))) for _ in range(n_random)]
    for _ in range(max(4, n_random // 6)):
        x = np.zeros(C.n); x[:60] = rng.normal(size=60); starts.append(('random R-only', unit(x)))
        x = np.zeros(C.n); x[120:] = rng.normal(size=8); x[:60] = 0.3 * rng.normal(size=60); starts.append(('random Phi+R', unit(x)))
    starts += list(extra)
    res = []
    for nm, x0 in starts:
        x0 = unit(x0 + jitter * rng.normal(size=C.n) / math.sqrt(C.n))
        v, x, gn = minimise_from(fv, x0)
        res.append((v, nm, x, gn))
    res.sort(key=lambda z: z[0])
    return res


def tangent_hessian(m, c, x):
    """eigenvalues of the Hessian of V4 restricted to the unit sphere at x (ascending)."""
    x = unit(x); B = m.w.M.B
    Vpp = np.tensordot(c, np.array(B.hess(x)), axes=1)
    v = c @ B.val(x)
    Pt = np.eye(m.C.n) - np.outer(x, x)
    Hs = Pt @ Vpp @ Pt - 4 * v * Pt
    return np.sort(np.linalg.eigvalsh(0.5 * (Hs + Hs.T))), v


def hess_summary(wt):
    sc = max(1.0, np.abs(wt).max())
    nz = int(np.sum(np.abs(wt) < 1e-8 * sc)) - 1          # minus the radial zero of the projector
    pos = wt[wt > 1e-8 * sc]; neg = wt[wt < -1e-8 * sc]
    return dict(min=float(wt[0]), nzero=nz, smallest_pos=float(pos[0]) if len(pos) else float('nan'), nneg=int(len(neg)))


def cluster_minima(m, res, vtol=2e-5, gtol=1e-6):
    """distinct local minima among converged multistart results: list of dict(V, count, D5, desc, x)."""
    C = m.C; out = []
    for v, nm, x, gn in res:
        if gn > gtol:
            continue
        d5 = is_D5(C, x)
        for o in out:
            if abs(o['V'] - v) < vtol * max(1.0, abs(v) / 1e-2) and o['D5'] == d5:
                o['count'] += 1
                break
        else:
            out.append(dict(V=float(v), count=1, D5=bool(d5), desc=fmt(C, x), x=x, start=nm))
    return out
