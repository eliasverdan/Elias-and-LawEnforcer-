"""Referee's own N1 potential for E3F (imports neither e3f_common, e2e_common nor ro_common).

What is taken from the test: the stored N1 tensors (spec_H, X_H, P_H, Q_H, R_H, portal; scratchpad) and B0, dB
(e3f_engine_n1_run1.json), i.e. the engine's beta functions, which are the object under test only through E3F's own Q1
and the one-family referee's r3 identity.  Everything else is re-derived here from E3F_FROZEN F1-F7:
  - coordinates: the record's natural real basis of Sym^2(C^8) (re-typed; orthonormal for 2 Re tr X^dag Y);
  - P10 / P6: colour-symmetric / colour-antisymmetric parts of H (index 2c + alpha);
  - named directions (unit T): D5 = e6 e6^T, E, S_decuplet, T_colour2, C4_decuplet, E_decuplet, spread = 1/sqrt8, sextet;
  - vectors: own su(4), su(2)_R generators (generalised Gell-Mann, tr T^a T^b = delta/2), M^2_ab = 2 g^2 Re tr(X_a^dag X_b),
    X_a = T_a H + H T_a^T;
  - fermions: 24 Majorana masses^2 8 g^2 fhat_j^2 eig(H H^dag);  bidoublet: eig(K_phi(q)), K_phi from the stored portal
    (r1 checks it against an own contraction of tr((M^dag M)^2)), m_phi^2 = 0 in N1;
  - H loop: eig(m0^2 (u10 P10 + u6 P6) + K_LL(q)), real part for negative eigenvalues;
  - CW (MS-bar, Landau), mu = w: scalar x^2(ln|x|/mu^2 - 3/2), vector 3 x^2(ln x/mu^2 - 5/6), Weyl -2 x^2(ln x/mu^2 - 3/2),
    all /64 pi^2;  wall K sum (8 g^2 fhat^2 g_k - mu0^2)_+^2, K = 1e4.
Radial derivatives: analytic first derivative (tr f'(A) dA/dr for the H loop), second by central differences of it.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
import json
import pathlib


def _no_power_throttling():
    """This process only: opt out of Windows execution-speed throttling (as scripts/bau_common.py does)."""
    try:
        import ctypes

        class _PPTS(ctypes.Structure):
            _fields_ = [('Version', ctypes.c_ulong), ('ControlMask', ctypes.c_ulong), ('StateMask', ctypes.c_ulong)]
        k = ctypes.windll.kernel32
        k.GetCurrentProcess.restype = ctypes.c_void_p
        k.SetProcessInformation.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, ctypes.c_ulong]
        k.SetProcessInformation.restype = ctypes.c_int
        st = _PPTS(1, 0x1, 0x0)
        return bool(k.SetProcessInformation(k.GetCurrentProcess(), 4, ctypes.byref(st), ctypes.sizeof(st)))
    except Exception:
        return False


POWER_THROTTLING_OFF = _no_power_throttling()
DEPS = str(_REPO / "code/scripts/_deps")
if DEPS not in sys.path:
    sys.path.insert(0, DEPS)
import numpy as np  # noqa: E402

assert np.__file__.lower().startswith(DEPS.lower()), np.__file__
HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE.parent
SCR = pathlib.Path(str(_REPO / "scratch"))
E3F = SCR/'e3f'
REFD = SCR/'referee'
REFD.mkdir(parents=True, exist_ok=True)
g = 0.53513
g2 = g*g
P16 = 16*np.pi**2
P64 = 64*np.pi**2
KW = 1e4
LAM, MN, MR = 9.766e14, 1.479e14, 4.431e13
CFG = {'R': (1.0, MN/LAM), 'M1': (0.5, MN/LAM), 'M2': (2.0, MN/LAM), 'W': (1.0, MR/LAM)}
SUB = {'P-H': 'P-H', 'P-U': 'P-U', 'T2(0)': 'T2_0', 'B(0)': 'B_0', 'A(0.5)': 'A_0p5', 'A(1)': 'A_1', 'B(0.5)': 'B_0p5',
       'T2(0.023)': 'T2_0p023', 'A(0.375)': 'A_0p375', 'A(0.1)': 'A_0p1', 'A(0.25)': 'A_0p25',
       'A(0.296875)': 'A_0p296875', 'A(0.3125)': 'A_0p3125', 'A(0.28125)': 'A_0p28125'}


def E(n, i, j):
    M = np.zeros((n, n), complex)
    M[i, j] = 1
    return M


HB = []
for i in range(8):
    for j in range(i, 8):
        Bm = E(8, i, j) + (E(8, j, i) if j != i else 0)
        cc = 1/np.sqrt(2) if i == j else 0.5
        for ph in (1, 1j):
            HB.append(ph*cc*Bm)
HB = np.array(HB)
HBc = np.conj(HB)


def H_of(q):
    return np.tensordot(q, HB, axes=(0, 0))


def q_of(H):
    return 2*np.real(np.einsum('aij,ij->a', HBc, H))


def _proj(kind):
    P = np.zeros((72, 72))
    for b_ in range(72):
        Hm = HB[b_].reshape(4, 2, 4, 2)
        Hs = (Hm - Hm.transpose(2, 1, 0, 3))/2          # colour-antisymmetric part
        img = Hs if kind == '6' else Hm - Hs
        P[:, b_] = q_of(img.reshape(8, 8))
    return P


P10, P6 = _proj('10'), _proj('6')


def gellmann(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            out.append((E(n, i, j) + E(n, j, i))/2)
            out.append((-1j*E(n, i, j) + 1j*E(n, j, i))/2)
    for k in range(1, n):
        d = np.zeros(n)
        d[:k] = 1
        d[k] = -k
        out.append(np.diag(d).astype(complex)/np.sqrt(2*k*(k + 1)))
    return out


GENS = [np.kron(T, np.eye(2)) for T in gellmann(4)] + [np.kron(np.eye(4), T) for T in gellmann(2)]


def vec_m2(H):
    X = np.array([T @ H + H @ T.T for T in GENS]).reshape(18, 64)
    return np.linalg.eigvalsh(2*g2*np.real(np.conj(X) @ X.T))


def e_(i):
    v = np.zeros(8, complex)
    v[i] = 1
    return v


def unitT(H):
    return H/np.sqrt(np.real(np.trace(H @ H.conj().T)))


def directions():
    hE = (e_(0) + e_(3))/np.sqrt(2)
    v1 = (e_(0) + e_(3))/np.sqrt(2)
    v2 = (e_(4) + e_(7))/np.sqrt(2)
    Sx = np.zeros((8, 8), complex)
    Sx[0, 3] = Sx[3, 0] = 1.0
    Sx[1, 2] = Sx[2, 1] = -1.0
    pts = {'D5': np.outer(e_(6), e_(6)), 'E': np.outer(hE, hE),
           'S_decuplet': np.outer(e_(6), e_(6)) + np.outer(e_(7), e_(7)),
           'T_colour2': np.outer(e_(0), e_(0)) + np.outer(e_(2), e_(2)),
           'C4_decuplet': sum(np.outer(e_(2*c), e_(2*c)) for c in range(4)),
           'E_decuplet': np.outer(v1, v1) + np.outer(v2, v2), 'spread': np.eye(8, dtype=complex), 'sextet': Sx}
    return {k: unitT(v) for k, v in pts.items()}


DIRS = directions()
RAYS = ['E', 'S_decuplet', 'T_colour2', 'C4_decuplet', 'E_decuplet', 'spread', 'sextet']


def cw(x, mu2, c, n, clip):
    x = np.asarray(x, float)
    if clip:
        x = np.clip(x, 0, None)
    out = np.zeros_like(x)
    m = np.abs(x) > 1e-300
    out[m] = x[m]**2*(np.log(np.abs(x[m])/mu2) - c)
    return n*out/P64


def cwd(x, mu2, c, n, clip):
    x = np.asarray(x, float)
    if clip:
        x = np.clip(x, 0, None)
    out = np.zeros_like(x)
    m = np.abs(x) > 1e-300
    out[m] = x[m]*(2*np.log(np.abs(x[m])/mu2) - 2*c + 1)
    return n*out/P64


SC, VE, FE = (1.5, 1.0, False), (5/6, 3.0, True), (1.5, -2.0, True)


def own_texture(name):
    """Own F, D (Frobenius norm 1) for the textures used here; returns fhat (descending), rho, c."""
    I3 = np.eye(3, dtype=complex)
    e3 = np.diag([0, 0, 1]).astype(complex)
    univ = I3/np.sqrt(3)
    if name == 'P-H':
        F, D = e3, e3
    elif name == 'P-U':
        F, D = univ, univ
    elif name[0] in 'AB':
        s = float(name[2:-1])
        F = np.diag([s, s, 1.0]).astype(complex)/np.sqrt(1 + 2*s*s)
        D = e3 if name[0] == 'A' else univ
    elif name.startswith('T2('):
        m1 = float(name[3:-1])
        s12, s13, s23 = np.sqrt(0.308), np.sqrt(0.02215), np.sqrt(0.470)
        c12, c13, c23 = np.sqrt(1 - 0.308), np.sqrt(1 - 0.02215), np.sqrt(1 - 0.470)
        d = np.deg2rad(212.0)
        U = (np.array([[1, 0, 0], [0, c23, s23], [0, -s23, c23]], complex)
             @ np.array([[c13, 0, s13*np.exp(-1j*d)], [0, 1, 0], [-s13*np.exp(1j*d), 0, c13]], complex)
             @ np.array([[c12, s12, 0], [-s12, c12, 0], [0, 0, 1]], complex))
        m = np.array([m1, np.sqrt(m1**2 + 7.49e-5), np.sqrt(m1**2 + 2.513e-3)])
        F = np.conj(U) @ np.diag(m) @ U.conj().T
        F = F/np.linalg.norm(F)
        D = e3
    else:
        raise ValueError(name)
    f = np.linalg.svd(F, compute_uv=False)
    return f, float(np.sum(f**4)), float(np.real(np.trace(F.conj().T @ F @ D.conj().T @ D)))


def contractions(name, dirs=None):
    """Ray contractions of the stored N1 tensors: {tensor: {dir: (Q, K)}} and the portal masses per unit r^2.
    Cached in the referee scratch folder."""
    dirs = dirs or (['D5'] + RAYS)
    cache = REFD/f'contr_{SUB[name]}.npz'
    if cache.exists():
        z = np.load(cache, allow_pickle=True)
        return z['data'][()]
    d = E3F/SUB[name]
    out = {}
    for tn in ('spec_H', 'X_H', 'P_H', 'Q_H', 'R_H'):
        A = np.load(d/f'{tn}.npy')
        out[tn] = {}
        for k in dirs:
            qh = q_of(DIRS[k])
            qq = np.kron(qh, qh)
            Aq = A @ qq
            out[tn][k] = (float(qq @ Aq)/24, Aq.reshape(72, 72)/2)
        del A
    P = np.load(d/'portal.npy').reshape(64, 5184)
    out['portal_mu'] = {}
    for k in dirs:
        qh = q_of(DIRS[k])
        out['portal_mu'][k] = np.linalg.eigvalsh((P @ np.kron(qh, qh)).reshape(8, 8)/2)
    np.savez(cache, data=np.array(out, dtype=object))
    return out


def engine_B(name):
    for p in sorted((WORK).glob('e3f_engine_n1_run*.json')):
        if not p.stem.split('run')[1].isdigit():
            continue
        dd = json.loads(p.read_text(encoding='utf-8'))['textures']
        if name in dd and 'B0' in dd[name]:
            return np.array(dd[name]['B0']), np.array(dd[name]['dB'])
    raise KeyError(name)


class N1Ray:
    """The N1 potential along q = r qhat for one direction, at one kappa. pieces: which V_1(w) pieces to include."""

    def __init__(self, tex, cfgname, kap, direction, contr, B0, dB, pieces=('hloop', 'vec', 'ferm', 'phi', 'wall'),
                 mphi=0.0, r_w=None):
        mu0, w = CFG[cfgname]
        self.mu2, self.mu02, self.t = w*w, mu0*mu0, float(np.log(w/mu0))
        f, rho, c = own_texture(tex)
        self.fhat, self.rho, self.c = f, rho, c
        self.yh2 = 8*g2*f**2
        self.r_w = w/np.sqrt(self.yh2.max()) if r_w is None else r_w
        s = self.t/P16
        co = dict(spec_H=1.0, X_H=kap, P_H=s, Q_H=s*kap, R_H=s*kap*kap)
        self.Q = sum(w_*contr[k][direction][0] for k, w_ in co.items())
        self.K = sum(w_*contr[k][direction][1] for k, w_ in co.items())
        u = (np.eye(3) + self.t*(B0 + kap*dB)/P16) @ np.array([1.0, 1.0, 0.0])
        self.u10, self.u6 = float(u[0]), float(u[1])
        self.M = self.u10*P10 + self.u6*P6
        Hh = DIRS[direction]
        qh = q_of(Hh)
        self.A2 = 0.5*float(qh @ self.M @ qh)
        ev = vec_m2(Hh)
        ev[np.abs(ev) < 1e-12*max(1.0, np.max(np.abs(ev)))] = 0.0
        self.v = ev
        eg = np.linalg.eigvalsh(Hh @ Hh.conj().T)
        eg[np.abs(eg) < 1e-12] = 0.0
        self.f = (self.yh2[:, None]*eg[None, :]).ravel()
        mu = np.array(contr['portal_mu'][direction])
        mu[np.abs(mu) < 1e-12*max(1.0, np.max(np.abs(mu)))] = 0.0
        self.mu = mu
        self.pieces = set(pieces)
        self.mphi = mphi

    def V(self, m0, r):
        V = m0*self.A2*r*r + self.Q*r**4
        if 'hloop' in self.pieces:
            V += float(np.sum(cw(np.linalg.eigvalsh(m0*self.M + r*r*self.K), self.mu2, *SC)))
        if 'vec' in self.pieces:
            V += float(np.sum(cw(r*r*self.v, self.mu2, *VE)))
        if 'ferm' in self.pieces:
            V += float(np.sum(cw(r*r*self.f, self.mu2, *FE)))
        if 'phi' in self.pieces:
            V += float(np.sum(cw(self.mphi*m0 + r*r*self.mu, self.mu2, *SC)))
        if 'wall' in self.pieces:
            x0 = np.clip(self.f*r*r - self.mu02, 0, None)
            V += KW*float(np.sum(x0**2))
        return V

    def dV(self, m0, r):
        d = 2*m0*self.A2*r + 4*self.Q*r**3
        if 'hloop' in self.pieces:
            x, Uh = np.linalg.eigh(m0*self.M + r*r*self.K)
            d += float(np.sum(cwd(x, self.mu2, *SC)*np.einsum('ai,ab,bi->i', Uh, 2*r*self.K, Uh)))
        if 'vec' in self.pieces:
            d += float(np.sum(cwd(r*r*self.v, self.mu2, *VE)*2*r*self.v))
        if 'ferm' in self.pieces:
            d += float(np.sum(cwd(r*r*self.f, self.mu2, *FE)*2*r*self.f))
        if 'phi' in self.pieces:
            d += float(np.sum(cwd(self.mphi*m0 + r*r*self.mu, self.mu2, *SC)*2*r*self.mu))
        if 'wall' in self.pieces:
            x0 = np.clip(self.f*r*r - self.mu02, 0, None)
            d += KW*float(np.sum(2*x0*2*self.f*r))
        return d

    def d2V(self, m0, r, h=1e-5):
        hh = h*r
        return (self.dV(m0, r + hh) - self.dV(m0, r - hh))/(2*hh)

    def V0(self, m0):
        V = 0.0
        if 'hloop' in self.pieces:
            V += float(60*cw([m0*self.u10], self.mu2, *SC)[0] + 12*cw([m0*self.u6], self.mu2, *SC)[0])
        if 'phi' in self.pieces:
            V += float(8*cw([self.mphi*m0], self.mu2, *SC)[0])
        return V


def tune(ray, r_w, n=41):
    """m0^2 with dV/dr = 0 at r_w (scan for sign changes around the tree value, then brentq); all roots in the scan.
    (r2 run 1 used n = 161.)"""
    from scipy.optimize import brentq
    mLL = -2*ray.Q*r_w*r_w/max(ray.A2, 1e-300)
    D = max(abs(mLL), 1e-3)
    grid = np.linspace(mLL - 4*D, mLL + 4*D, n)
    f = np.array([ray.dV(m, r_w) for m in grid])
    roots = []
    for i in range(len(grid) - 1):
        if f[i] == 0:
            roots.append(grid[i])
        elif f[i]*f[i + 1] < 0:
            roots.append(brentq(lambda m: ray.dV(m, r_w), grid[i], grid[i + 1], xtol=1e-18, rtol=1e-15, maxiter=500))
    if not roots:
        return None, []
    m0 = min(roots, key=lambda x: abs(x - mLL))
    return m0, roots


RAY_N = 400          # r2 run 1: 400 points per ray; r3 sets 200


def ray_min(ray, m0, r_w, n=400):
    from scipy.optimize import minimize_scalar
    rs = r_w*np.geomspace(0.02, 3.0, n)
    Vs = np.array([ray.V(m0, r) for r in rs])
    i = int(np.argmin(Vs))
    a, b_ = rs[max(i - 1, 0)], rs[min(i + 1, n - 1)]
    best = (float(Vs[i]), float(rs[i]))
    res = minimize_scalar(lambda r: ray.V(m0, r), bounds=(a, b_), method='bounded', options=dict(xatol=1e-12*r_w))
    if res.fun < best[0]:
        best = (float(res.fun), float(res.x))
    return best


def rc(tex, cfgname, kap, contr, B0, dB, pieces=('hloop', 'vec', 'ferm', 'phi', 'wall'), rays=None, r_w=None):
    rays = RAYS if rays is None else rays
    D5 = N1Ray(tex, cfgname, kap, 'D5', contr, B0, dB, pieces, r_w=r_w)
    rw = D5.r_w
    m0, roots = tune(D5, rw)
    out = dict(kappa=kap, tuned=m0 is not None, roots=[float(x) for x in roots])
    if m0 is None:
        out.update(RC=False, fail='no root')
        return out
    VD = D5.V(m0, rw)
    d2 = D5.d2V(m0, rw)
    V0 = D5.V0(m0)
    mins = {}
    for k in rays:
        Vm, rm = ray_min(N1Ray(tex, cfgname, kap, k, contr, B0, dB, pieces, r_w=rw), m0, rw, n=RAY_N)
        mins[k] = (Vm, rm/rw)
    fails = []
    if not d2 > 0:
        fails.append('D5 not a vacuum')
    if not VD < V0:
        fails.append('symmetric point below D5')
    for k, (Vm, _) in mins.items():
        if not Vm > VD:
            fails.append(f'{k} below D5')
    out.update(m0sq=float(m0), V_D5=float(VD), d2=float(d2), V0=float(V0), dV0=float(VD - V0), mins=mins,
               RC=not fails, fail='; '.join(fails), r_w=float(rw), u10=D5.u10, u6=D5.u6, Q_D5=float(D5.Q))
    return out


def band(tex, cfgname, contr, B0, dB, pieces=('hloop', 'vec', 'ferm', 'phi', 'wall'), lo=0.95, hi=1.20, step=0.005,
         tol=1e-4, rays=None, r_w=None):
    ks = [round(lo + step*i, 6) for i in range(int(round((hi - lo)/step)) + 1)]
    res = {k: rc(tex, cfgname, k, contr, B0, dB, pieces, rays, r_w) for k in ks}
    for _ in range(20):
        kk = sorted(res)
        pend = [(kk[i] + kk[i + 1])/2 for i in range(len(kk) - 1) if res[kk[i]]['RC'] != res[kk[i + 1]]['RC']
                and kk[i + 1] - kk[i] > tol]
        if not pend:
            break
        for k in pend:
            res[k] = rc(tex, cfgname, k, contr, B0, dB, pieces, rays, r_w)
    kk = sorted(res)
    isl, i = [], 0
    while i < len(kk):
        if res[kk[i]]['RC']:
            j = i
            while j + 1 < len(kk) and res[kk[j + 1]]['RC']:
                j += 1
            isl.append(dict(low=kk[i], high=kk[j], why_below=res[kk[i - 1]]['fail'] if i > 0 else None,
                            why_above=res[kk[j + 1]]['fail'] if j + 1 < len(kk) else None))
            i = j + 1
        else:
            i += 1
    return isl, res
