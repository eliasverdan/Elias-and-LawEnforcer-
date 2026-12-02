"""two_region_galerkin_engine.py -- engines for the FROZEN protocol
spectral_route_2026-09/RESULTS_2026-09-23_two_region_boundary.md  (agent tag: galerkin).

Nothing heavy runs on import.  Run with the -B flag (no __pycache__ may be written into the repository).

Operator (protocol sec. 2):  D = -i sigma_x d_x (x) 1_nf + sigma_y (x) D_F(x),  x in [-L, L],
D_F(x) = D_in (x < 0), D_out (x > 0), psi continuous at x = 0.

Identity used by both engines (derived in the report, sec. 1):
  ||D psi||^2 = sum_{s=+-1} [ int |psi_s'|^2 + psi_s^dag D_F^2 psi_s  +  s psi_s(0)^dag (D_out - D_in) psi_s(0)
                               + s psi_s(-L)^dag D_in psi_s(-L) - s psi_s(L)^dag D_out psi_s(L) ],
  psi_s = sigma_z = s component.  So D^2 = H_+ (+) H_-,  H_s = -d^2 + D_F(x)^2 + s (D_out - D_in) delta(x)
  (+ end terms).  For gamma_F-odd D_in, D_out:  gamma_F H_+ gamma_F = H_-  (so I_+ = I_-).

ENGINE G (Galerkin, validated reference): p-version, multi-element C0 integrated-Legendre (Lobatto) basis,
  quadratic form of D (full 2 nf components) OR of one sigma_z sector (nf channels); essential BCs only:
  'dirichlet' (psi(+-L) = 0, all components) or 'bag' (chiral bag Pi_- psi = 0, chi(-L) = -sz(x)chiF,
  chi(+L) = +sz(x)chiF, as in the referee engine r1_galerkin_boundary.py).
ENGINE J (Jost determinant + Talbot contour, exact for piecewise-constant D_F):
  Delta Tr (H_s + s)^-1 = d/ds log det(K1 + K2 + s_z dD) - 1/2 d/ds log det K1 - 1/2 d/ds log det K2,
  K_i = (D_i^2 + s)^(1/2), dD = D_out - D_in;   reference = 1/2 (uniform in) + 1/2 (uniform out) on R.
  Tr_interface F(H) = (1/2 pi i) int_Br F(-s) Delta Tr(H + s)^-1 ds, evaluated on the Weideman-Trefethen
  optimised cotangent (Talbot) contour.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from numpy.polynomial import legendre as Lg
from scipy.linalg import eigh
from math import gamma as Gam, pi, factorial, comb, erfc, exp, sqrt

# ----------------------------------------------------------------------------------------------------------
# finite space: copied verbatim in content from notes/.../stage3/b_common.py (equality checked in controls)
# ----------------------------------------------------------------------------------------------------------
def kron(*a):
    out = np.array([[1.0 + 0j]])
    for x in a:
        out = np.kron(out, x)
    return out

def dag(A):
    return A.conj().T

T = np.zeros((16, 8), complex)
for _i in range(4):
    for _a in range(2):
        T[4*_i + 2 + _a, 2*_i + _a] = 1

def composite(X):
    H = np.zeros((8, 8), complex)
    for i in range(4):
        for a in range(2):
            for j in range(4):
                for b in range(2):
                    H[2*i + a, 2*j + b] = X[j, a]*X[i, b]
    return H

def DE(phi, H):
    phi = np.asarray(phi, dtype=complex)
    if phi.ndim == 0:
        phi = phi*np.eye(2)
    H = np.asarray(H, dtype=complex)
    if H.ndim == 0:
        H = H*np.eye(8)
    h = np.block([[np.zeros((2, 2)), phi], [dag(phi), np.zeros((2, 2))]])
    A = kron(np.eye(4), h)
    M = T @ H @ T.T
    return np.block([[A, M], [dag(M), A.conj()]])

def sector_diag(w):
    v = np.zeros(32)
    for blk in range(2):
        for i in range(4):
            for wk in range(4):
                s = ('p' if blk == 0 else 'a') + ('L' if wk < 2 else 'R')
                v[blk*16 + 4*i + wk] = w[['pL', 'pR', 'aL', 'aR'].index(s)]
    return np.diag(v).astype(complex)

ONE32 = np.eye(32, dtype=complex)
GAMMA_F = sector_diag((1, -1, -1, 1))
PSWAP = np.block([[np.zeros((16, 16)), np.eye(16)], [np.eye(16), np.zeros((16, 16))]]).astype(complex)

def JF_conj(Op):
    return PSWAP @ Op.conj() @ PSWAP

def cone_X(x, y):
    X = np.zeros((4, 2), complex); X[3, 0] = x; X[0, 1] = y; return X

def legit(D):
    """(hermiticity error, gamma_F-odd error, J_F-commutation error)"""
    return (np.abs(D - dag(D)).max(), np.abs(GAMMA_F @ D + D @ GAMMA_F).max(), np.abs(JF_conj(D) - D).max())

# outside units (protocol table)
I8 = np.eye(8, dtype=complex)
def P_a():
    return DE(np.zeros((2, 2)), I8)
def P_aU(U):
    return DE(np.zeros((2, 2)), U @ U.T)
def P_b():
    return DE(np.eye(2), np.zeros((8, 8)))
def P_c():
    return P_a() + P_b()
def P_even():
    """Gamma-even control (chiral-bag parent); NOT a legitimate finite Dirac operator"""
    return ONE32.copy()

def haar_unitary(n, rng):
    Z = (rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)))/np.sqrt(2)
    Q, R = np.linalg.qr(Z)
    return Q*(np.diag(R)/np.abs(np.diag(R)))

def normH(H):
    """normalise the Majorana matrix to Tr H H^dag = 1  (<=> Tr D_in^2 = 2)"""
    return H/np.sqrt(np.trace(H @ dag(H)).real)

def cone_point(theta, phi=0.0, beta=0.0):
    """X = cos(theta) e4 e0^T + sin(theta) e^{i phi} e1 e1^T, overall phase e^{i beta};  ||X||_F = 1 => Tr HH^dag = 1.
    delta = x^2 y^2/(x^2+y^2)^2 = sin^2(2 theta)/4 in [0, 1/4]"""
    X = cone_X(np.cos(theta), np.sin(theta)*np.exp(1j*phi))*np.exp(1j*beta)
    return composite(X)

def delta_of_X(X):
    G = dag(X) @ X
    return (np.linalg.det(G).real)/(np.trace(G).real**2)

# ----------------------------------------------------------------------------------------------------------
# cutoffs: 4D-reduced interface weight F3(m) = (1/Gamma(3/2)) int_0^inf u^(1/2) f(u+m) du, bulk G(m) = int u f(u+m) du
# heat kernel f = e^-x:  F3 = G = e^-m.
# smooth step f_n(x) = Q(n+1, a x) = e^{-a x} sum_{k<=n} (a x)^k/k!,  a = n+1  (n = 3):  flat to O(x^4) at 0,
#   f -> sharp step at x = 1 as n -> inf.  Heat-kernel (Laplace) representation:
#   f_n(D^2/Lam^2) = sum_k (a^k/k!) (t D^2)^k e^{-a t D^2} = sum_k (a^k/k!) (-d/dtau)^k e^{-tau D^2}|_{tau = a t},  t = 1/Lam^2
# ----------------------------------------------------------------------------------------------------------
class Cutoff:
    def __init__(self, name, a, coeffs3, coeffsG):
        self.name, self.a, self.c3, self.cG = name, a, np.array(coeffs3), np.array(coeffsG)
    def F3(self, m):
        m = np.asarray(m)
        return np.exp(-self.a*m)*np.polyval(self.c3[::-1], m)
    def G(self, m):
        m = np.asarray(m)
        return np.exp(-self.a*m)*np.polyval(self.cG[::-1], m)

def make_smooth_step(n=3):
    a = n + 1
    c3 = np.zeros(n + 1); cG = np.zeros(n + 1)
    for k in range(n + 1):
        for j in range(k + 1):
            p = k - j  # power of m
            c3[p] += (a**k/factorial(k))*comb(k, j)*Gam(1.5 + j)/(Gam(1.5)*a**(1.5 + j))
            cG[p] += (a**k/factorial(k))*comb(k, j)*Gam(2 + j)/(a**(2 + j))
    return Cutoff(f"smooth step Q({n+1},{a}x)", a, c3, cG)

HEAT = Cutoff("heat e^-x", 1.0, [1.0], [1.0])
SSTEP = make_smooth_step(3)

def f_smooth(x, n=3):
    a = n + 1
    return np.exp(-a*x)*sum((a*x)**k/factorial(k) for k in range(n + 1))

# ----------------------------------------------------------------------------------------------------------
# ENGINE J: Jost determinant + optimised Talbot contour
# ----------------------------------------------------------------------------------------------------------
def talbot_nodes(tau, N):
    """Weideman-Trefethen (2007) optimised cotangent contour for e^{tau s}: s(th) = (N/tau)(0.5017 th cot(0.6407 th)
    - 0.6122 + 0.2645 i th), midpoint rule with N points on (-pi, pi); returns the N/2 nodes with th > 0 and weights
    such that  (1/2 pi i) int F(s) e^{tau s} ds  ~=  sum_k Im( wgt_k * e^{tau s_k} F(s_k) )."""
    assert N % 2 == 0
    th = (np.arange(N//2) + 0.5)*2*pi/N
    c = 0.6407
    s = (N/tau)*(0.5017*th/np.tan(c*th) - 0.6122 + 0.2645j*th)
    ds = (N/tau)*(0.5017*(1/np.tan(c*th) - c*th/np.sin(c*th)**2) + 0.2645j)
    wgt = (2.0/N)*ds
    return s, wgt

def _sqrtm_family(w, U, s):
    """K(s) = U diag(sqrt(w + s)) U^dag and K^{-1}, batched over nodes s"""
    sq = np.sqrt(w[None, :] + s[:, None])          # principal branch, Re > 0 off the negative axis
    Ud = dag(U)
    K = (U[None, :, :]*sq[:, None, :]) @ Ud[None, :, :]
    Ki = (U[None, :, :]/sq[:, None, :]) @ Ud[None, :, :]
    return K, Ki, sq

def jost_resolvent(Din, Dout, s, sectors=(1, -1), Minf_sign=None):
    """Delta Tr (H + s)^-1 summed over the sigma_z sectors in `sectors`.
    If Minf_sign is given (the involution S = sgn(P) of the outside unit), return instead the M -> infinity limit
    (inside half-line with the induced boundary condition psi(0) in E_-(sigma_z (x) S)); then Dout is ignored."""
    w1, U1 = np.linalg.eigh(Din @ Din)
    w1 = np.clip(w1, 0.0, None)
    K1, K1i, sq1 = _sqrtm_family(w1, U1, s)
    norm1 = -0.25*np.sum(1.0/(w1[None, :] + s[:, None]), axis=1)
    out = np.zeros(len(s), complex)
    if Minf_sign is None:
        w2, U2 = np.linalg.eigh(Dout @ Dout)
        w2 = np.clip(w2, 0.0, None)
        K2, K2i, sq2 = _sqrtm_family(w2, U2, s)
        norm2 = -0.25*np.sum(1.0/(w2[None, :] + s[:, None]), axis=1)
        dD = Dout - Din
        dK = 0.5*(K1i + K2i)
        for sz in sectors:
            A = K1 + K2 + sz*dD[None, :, :]
            X = np.linalg.solve(A, dK)
            out += np.trace(X, axis1=1, axis2=2) + norm1 + norm2
        return out
    S = Minf_sign
    e, V = np.linalg.eigh(S)
    Qr = V[:, np.abs(e) > 0.5]; Qk = V[:, np.abs(e) <= 0.5]
    if Qk.shape[1] > 0:
        # modes in ker S must decouple from D_in and carry no inside mass (true for P_a: the L sector)
        assert np.abs(dag(Qk) @ Din @ Qr).max() < 1e-12 and np.abs(dag(Qk) @ Din @ Qk).max() < 1e-12
    Dr = dag(Qr) @ Din @ Qr; Sr = dag(Qr) @ S @ Qr
    w1, U1 = np.linalg.eigh(Dr @ Dr)
    w1 = np.clip(w1, 0.0, None)
    K1, K1i, sq1 = _sqrtm_family(w1, U1, s)
    norm1 = -0.25*np.sum(1.0/(w1[None, :] + s[:, None]), axis=1)
    er, Vr = np.linalg.eigh(Sr)
    for sz in sectors:
        # sector +: Dirichlet on E_+(S), Robin block Pi_-(K1 - Din)Pi_- on E_-(S); sector -: Pi_+(K1 + Din)Pi_+
        Q = Vr[:, er < 0] if sz == 1 else Vr[:, er > 0]
        sgn = -1.0 if sz == 1 else 1.0
        if Q.shape[1] > 0:
            Qd = dag(Q)
            A = Qd[None] @ (K1 + sgn*Dr[None]) @ Q[None]
            B = Qd[None] @ (0.5*K1i) @ Q[None]
            X = np.linalg.solve(A, B)
            out += np.trace(X, axis1=1, axis2=2)
        out += norm1   # -1/2 dlog det K1 per sector; -1/2 dlog det K2 -> 0 (K2 = M|P| + O(1/M))
    return out

def sgn_matrix(P, tol=1e-9):
    e, V = np.linalg.eigh(P)
    sg = np.where(e > tol, 1.0, np.where(e < -tol, -1.0, 0.0))
    return (V*sg[None, :]) @ dag(V)

def jost_trace(Din, Dout, tau_list, cutoffs=(HEAT,), N=48, sectors=(1, -1), Minf_sign=None):
    """interface trace I_F3(t) = Tr_int F3(t H) for each t in tau_list (t = 1/Lambda^2) and each cutoff.
    returns dict {(cutoff.name, t): value}"""
    res = {}
    for cut in cutoffs:
        for t in tau_list:
            tau = cut.a*t
            s, wgt = talbot_nodes(tau, N)
            R = jost_resolvent(Din, Dout, s, sectors=sectors, Minf_sign=Minf_sign)
            # weight F3(-t s) = e^{a t s} poly(-t s)
            wfun = np.exp(tau*s)*np.polyval(cut.c3[::-1], -t*s)
            res[(cut.name, t)] = float(np.sum((wgt*wfun*R).imag))
    return res

# ----------------------------------------------------------------------------------------------------------
# exact scalar (commuting) evaluation for C2: H = -d^2 + m1^2 th(-x) + m2^2 th(x) + g delta(x), relative to
# 1/2 uniform(m1) + 1/2 uniform(m2).  Real-axis scattering phase + bound states (independent of the Talbot code):
#   I_s[w] = sum_b w(E_b) - 1/4 [w(m1^2) + w(m2^2)] + (1/pi) w(a) Th(a) + (1/pi) int_a^inf w'(E) Th(E) dE,
#   Th(E) = arg(k1 + k2 + g)|_{E + i0} in (-pi, 0],  k_i = (m_i^2 - E)^(1/2),  a = min(m1^2, m2^2).
# ----------------------------------------------------------------------------------------------------------
def scalar_exact(m1, m2, g, wfun, wprime, Emax=np.inf):
    """Emax: the integrand w'(E) Th(E) is dropped above Emax (use a2 + 80/(a t): e^-80 weight)."""
    from scipy.integrate import quad
    from scipy.optimize import brentq
    a2, b2 = sorted([m1*m1, m2*m2])
    def Th(E):
        k1 = np.sqrt(complex(m1*m1 - E)) if E <= m1*m1 else -1j*np.sqrt(E - m1*m1)
        k2 = np.sqrt(complex(m2*m2 - E)) if E <= m2*m2 else -1j*np.sqrt(E - m2*m2)
        z = k1 + k2 + g
        ang = np.angle(z)
        if ang > 1e-15:   # branch (-pi, 0]
            ang -= 2*pi
        return ang
    fa = np.sqrt(b2 - a2) + g
    bound = []
    if fa < 0:
        f = lambda E: np.sqrt(m1*m1 - E) + np.sqrt(m2*m2 - E) + g
        lo = -1.0
        while f(lo) < 0:
            lo *= 2
        Eb = brentq(f, lo, a2, xtol=1e-15, rtol=1e-15)
        bound.append(Eb)
        Tha = -pi
    else:
        Tha = 0.0
    val = sum(wfun(E) for E in bound) - 0.25*(wfun(m1*m1) + wfun(m2*m2)) + wfun(a2)*Tha/pi
    # break points: thresholds, then geometric subdivision up to Emax
    top = Emax
    pts = [a2]
    if a2 < b2 < top:
        pts.append(b2)
    if np.isfinite(top):
        x = pts[-1]
        step = max(1e-3, (top - a2)/200.0)
        while x + step < top:
            x += step; pts.append(x); step *= 1.5
        pts.append(top)
        segs = list(zip(pts[:-1], pts[1:]))
    else:
        segs = list(zip(pts[:-1], pts[1:])) + [(pts[-1], np.inf)]
    for (lo_, hi_) in segs:
        v, _ = quad(lambda E: wprime(E)*Th(E), lo_, hi_, limit=400, epsabs=1e-15, epsrel=1e-13)
        val += v/pi
    return val, bound

def dirac2x2_exact(m1, m2, t, cut=HEAT):
    """commuting 2x2 finite step D_F = m(x) tau_x, 1D Dirac (4 components):  I = 2 [I_s(g=dm) + I_s(g=-dm)]"""
    a = cut.a
    wfun = lambda E: float(cut.F3(t*E))
    # derivative of F3(tE) = e^{-a t E} poly(tE)
    def wprime(E):
        m = t*E
        p = np.polyval(cut.c3[::-1], m); dp = np.polyval(np.polyder(cut.c3[::-1]), m) if len(cut.c3) > 1 else 0.0
        return float(t*np.exp(-a*m)*(dp - a*p))
    dm = m2 - m1
    Emax = min(m1*m1, m2*m2) + 80.0/(a*t)
    v1, b1 = scalar_exact(m1, m2, dm, wfun, wprime, Emax=Emax)
    v2, b2_ = scalar_exact(m1, m2, -dm, wfun, wprime, Emax=Emax)
    return 2*(v1 + v2), b1 + b2_

# ----------------------------------------------------------------------------------------------------------
# ENGINE G: multi-element p-version Galerkin (C0 integrated-Legendre basis)
# ----------------------------------------------------------------------------------------------------------
_tab_cache = {}
def lobatto_tables(p):
    if p in _tab_cache:
        return _tab_cache[p]
    nq = p + 6
    xq, wq = Lg.leggauss(nq)
    nb = p + 1
    V = np.zeros((nq, nb)); Vd = np.zeros((nq, nb))
    V[:, 0] = (1 - xq)/2; Vd[:, 0] = -0.5
    V[:, 1] = (1 + xq)/2; Vd[:, 1] = 0.5
    for k in range(2, p + 1):
        ck = np.zeros(k + 1); ck[k] = 1; ck[k - 2] = -1
        sc = 1/np.sqrt(2*(2*k - 1))
        V[:, k] = sc*Lg.legval(xq, ck); Vd[:, k] = sc*Lg.legval(xq, Lg.legder(ck))
    G00 = V.T @ (wq[:, None]*V); Gd0 = Vd.T @ (wq[:, None]*V); Gdd = Vd.T @ (wq[:, None]*Vd)
    _tab_cache[p] = (G00, Gd0, Gdd)
    return _tab_cache[p]

class Mesh:
    def __init__(self, nodes, degrees):
        self.x = np.array(nodes, float); self.p = list(degrees)
        assert len(self.p) == len(self.x) - 1
        self.ne = len(self.p)
        # global numbering: vertices 0..ne, then bubbles element by element
        self.loc = []
        nxt = self.ne + 1
        for e in range(self.ne):
            idx = [e, e + 1] + list(range(nxt, nxt + self.p[e] - 1))
            nxt += self.p[e] - 1
            self.loc.append(np.array(idx))
        self.nglob = nxt
    def elem_matrices(self, e):
        G00, Gd0, Gdd = lobatto_tables(self.p[e])
        ell = self.x[e + 1] - self.x[e]
        return (2/ell)*Gdd, Gd0, (ell/2)*G00

def make_mesh(L, Mout, kmax=11.0, fine=1.0, x0_inside=None):
    """graded mesh: inside elements of length <= 4; outside: geometric layer near 0+ resolving exp(-kap x),
    kap = Mout + 2, then elements of length <= 4.  fine > 1 raises all degrees."""
    nodes = [-L]
    n_in = int(np.ceil(L/4.0))
    for k in range(1, n_in):
        nodes.append(-L + k*L/n_in)
    nodes.append(0.0)
    kap = max(Mout, 1.0) + 2.0
    h = 0.6/kap
    xg = 0.0
    while xg + h < min(1.5, L) and h < 1.2:
        xg += h; nodes.append(xg); h *= 3.0
    rest = L - xg
    n_out = max(1, int(np.ceil(rest/4.0)))
    for k in range(1, n_out):
        nodes.append(xg + k*rest/n_out)
    nodes.append(L)
    degs = []
    for e in range(len(nodes) - 1):
        ell = nodes[e + 1] - nodes[e]
        p = int(np.ceil(fine*(1.25*kmax*ell/2 + 10)))
        if nodes[e] >= 0 and ell < 1.3:
            p = max(p, int(np.ceil(fine*16)))
        degs.append(max(p, 8))
    return Mesh(nodes, degs)

def _scatter(Kglob, Ke, idx, nc):
    full = (idx[:, None]*nc + np.arange(nc)[None, :]).ravel()
    Kglob[np.ix_(full, full)] += Ke

def galerkin_sector(mesh, Dlist, sz=1, Emax2=None):
    """one sigma_z sector with Dirichlet ends: H_s = -d^2 + D_e^2 + s * sum_vertices (D_right - D_left) delta.
    Dlist[e] = constant finite matrix on element e.  Returns eigenvalues of H_s (ascending)."""
    nc = Dlist[0].shape[0]
    N = mesh.nglob*nc
    K = np.zeros((N, N), complex); Mm = np.zeros((N, N), complex)
    I = np.eye(nc)
    for e in range(mesh.ne):
        S, C, M0 = mesh.elem_matrices(e)
        V = Dlist[e] @ Dlist[e]
        _scatter(K, np.kron(S, I) + np.kron(M0, V), mesh.loc[e], nc)
        _scatter(Mm, np.kron(M0, I), mesh.loc[e], nc)
    for v in range(1, mesh.ne):
        jump = Dlist[v] - Dlist[v - 1]
        if np.abs(jump).max() > 0:
            sl = slice(v*nc, (v + 1)*nc)
            K[sl, sl] += sz*jump
    keep = np.ones(N, bool)
    keep[0:nc] = False; keep[mesh.ne*nc:(mesh.ne + 1)*nc] = False   # Dirichlet at both ends
    Kr = K[np.ix_(keep, keep)]; Mr = Mm[np.ix_(keep, keep)]
    Kr = 0.5*(Kr + dag(Kr)); Mr = 0.5*(Mr + dag(Mr))
    if Emax2 is None:
        return eigh(Kr, Mr, eigvals_only=True)
    return eigh(Kr, Mr, eigvals_only=True, subset_by_value=(-np.inf, Emax2), driver='gvx')

def galerkin_dirac(mesh, Dlist, bc='dirichlet', chiF=None, Emax2=None):
    """full 2 nf-component quadratic form ||D psi||^2 with D = -i sx d + sy (x) D_F.  bc: 'dirichlet' or 'bag'."""
    nf = Dlist[0].shape[0]; nc = 2*nf
    sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1.0]).astype(complex)
    A = np.kron(-1j*sx, np.eye(nf))
    N = mesh.nglob*nc
    K = np.zeros((N, N), complex); Mm = np.zeros((N, N), complex)
    for e in range(mesh.ne):
        S, C, M0 = mesh.elem_matrices(e)
        B = np.kron(sy, Dlist[e])
        Ke = np.kron(S, dag(A) @ A) + np.kron(C, dag(A) @ B) + np.kron(C.T, dag(B) @ A) + np.kron(M0, dag(B) @ B)
        _scatter(K, Ke, mesh.loc[e], nc)
        _scatter(Mm, np.kron(M0, np.eye(nc)), mesh.loc[e], nc)
    # reduction matrix Z for the essential end conditions
    cols = []
    blocks = []
    if bc == 'dirichlet':
        QL = np.zeros((nc, 0)); QR = np.zeros((nc, 0))
    else:
        chiF = np.eye(nf) if chiF is None else chiF
        chi0 = -np.kron(sz, chiF); chiL = np.kron(sz, chiF)
        e0, U0 = np.linalg.eigh(chi0); QL = U0[:, e0 > 0]
        eL, UL = np.linalg.eigh(chiL); QR = UL[:, eL > 0]
    nred = N - 2*nc + QL.shape[1] + QR.shape[1]
    Z = np.zeros((N, nred), complex)
    c = 0
    Z[0:nc, c:c + QL.shape[1]] = QL; c += QL.shape[1]
    Z[mesh.ne*nc:(mesh.ne + 1)*nc, c:c + QR.shape[1]] = QR; c += QR.shape[1]
    for g in range(mesh.nglob):
        if g == 0 or g == mesh.ne:
            continue
        Z[g*nc:(g + 1)*nc, c:c + nc] = np.eye(nc); c += nc
    assert c == nred
    Kr = dag(Z) @ K @ Z; Mr = dag(Z) @ Mm @ Z
    Kr = 0.5*(Kr + dag(Kr)); Mr = 0.5*(Mr + dag(Mr))
    if Emax2 is None:
        return eigh(Kr, Mr, eigvals_only=True)
    return eigh(Kr, Mr, eigvals_only=True, subset_by_value=(-np.inf, Emax2), driver='gvx')

def scalar_dirichlet_spectrum(mesh):
    """eigenvalues of -d^2 with Dirichlet ends on the same mesh (for the uniform runs, which decouple exactly)"""
    one = [np.zeros((1, 1), complex)]*mesh.ne
    return galerkin_sector(mesh, one, sz=1)

def dirichlet_exact_levels(L, nmax=4000):
    n = np.arange(1, nmax + 1)
    return (n*pi/(2*L))**2

def trace_from_levels(levels, t, cut=HEAT):
    return float(np.sum(cut.F3(t*np.asarray(levels))))

def galerkin_interface(Din, Dout, L, t_list, cutoffs=(HEAT,), fine=1.0, kmax=11.0, both_sectors=None,
                       uniform='mesh', Emax2=None, Mout_hint=None, return_levels=False):
    """I(t) = Tr e^{-tD^2}(step) - 1/2 Tr(uniform in) - 1/2 Tr(uniform out) on [-L, L], Dirichlet outer BC,
    both sigma_z sectors (or sector + doubled when D_in, D_out are gamma_F-odd and both_sectors is False).
    uniform='mesh': uniform runs on the same mesh (exactly decoupled); 'exact': analytic Dirichlet levels."""
    nf = Din.shape[0]
    if Mout_hint is None:
        Mout_hint = np.sqrt(max(np.linalg.eigvalsh(Dout @ Dout).max(), 0.0))
    mesh = make_mesh(L, Mout_hint, kmax=kmax, fine=fine)
    Dlist = [Din if mesh.x[e + 1] <= 0 else Dout for e in range(mesh.ne)]
    odd = (np.abs(GAMMA_F @ Din + Din @ GAMMA_F).max() < 1e-12 and np.abs(GAMMA_F @ Dout + Dout @ GAMMA_F).max() < 1e-12) if nf == 32 else False
    if both_sectors is None:
        both_sectors = not odd
    secs = (1, -1) if both_sectors else (1,)
    lev = {sz: galerkin_sector(mesh, Dlist, sz=sz, Emax2=Emax2) for sz in secs}
    if uniform == 'mesh':
        eps = scalar_dirichlet_spectrum(mesh)
    else:
        eps = dirichlet_exact_levels(L)
    l_in = np.clip(np.linalg.eigvalsh(Din @ Din), 0, None); l_out = np.clip(np.linalg.eigvalsh(Dout @ Dout), 0, None)
    res = {}
    for cut in cutoffs:
        for t in t_list:
            tot = 0.0
            for sz in secs:
                tr_step = trace_from_levels(lev[sz], t, cut)
                tr_in = sum(trace_from_levels(eps + l, t, cut) for l in l_in)
                tr_out = sum(trace_from_levels(eps + l, t, cut) for l in l_out)
                tot += tr_step - 0.5*tr_in - 0.5*tr_out
            if not both_sectors:
                tot *= 2
            res[(cut.name, t)] = tot
    if return_levels:
        return res, mesh, lev
    return res

# ----------------------------------------------------------------------------------------------------------
# block reduction: simultaneous invariant subspaces of (D_in, D_out) via a random element of the commutant
# ----------------------------------------------------------------------------------------------------------
def common_blocks(mats, rng=None, tol=1e-9):
    rng = np.random.default_rng(12345) if rng is None else rng
    n = mats[0].shape[0]
    I = np.eye(n)
    rows = [np.kron(I, A) - np.kron(A.T, I) for A in mats]
    Big = np.vstack(rows)
    u, sv, vh = np.linalg.svd(Big)
    # null space of Big (vec(X) with column-major vec convention)
    rank = np.sum(sv > tol*max(1.0, sv.max()))
    Nsp = vh[rank:, :].conj().T
    coef = rng.normal(size=Nsp.shape[1]) + 1j*rng.normal(size=Nsp.shape[1])
    X = (Nsp @ coef).reshape(n, n, order='F')
    X = X + dag(X)
    ev, U = np.linalg.eigh(X)
    groups = []
    start = 0
    for k in range(1, n + 1):
        if k == n or abs(ev[k] - ev[k - 1]) > 1e-7*max(1.0, abs(ev).max()):
            groups.append(U[:, start:k]); start = k
    return groups

def galerkin_interface_blocked(Din, Dout, L, t_list, cutoffs=(HEAT,), fine=1.0, kmax=11.0, uniform='mesh', verbose=False):
    """same as galerkin_interface but split into common invariant blocks of (D_in, D_out);
    blocks with D_in = D_out contribute exactly 0 and are skipped.  Both sigma_z sectors per block (exact)."""
    groups = common_blocks([Din, Dout])
    Mh = np.sqrt(max(np.linalg.eigvalsh(Dout @ Dout).max(), 0.0))
    res = {}
    info = []
    for Q in groups:
        di = dag(Q) @ Din @ Q; do = dag(Q) @ Dout @ Q
        if np.abs(di - do).max() < 1e-13:
            info.append((Q.shape[1], 'skip'))
            continue
        r = galerkin_interface(di, do, L, t_list, cutoffs=cutoffs, fine=fine, kmax=kmax, both_sectors=True,
                               uniform=uniform, Mout_hint=Mh)
        info.append((Q.shape[1], 'run'))
        for k, v in r.items():
            res[k] = res.get(k, 0.0) + v
    for cut in cutoffs:
        for t in t_list:
            res.setdefault((cut.name, t), 0.0)
    if verbose:
        return res, info
    return res

# ----------------------------------------------------------------------------------------------------------
# bulk finite potential (per unit volume) and normalisations
# ----------------------------------------------------------------------------------------------------------
def bulk_sum(D, t, cut=HEAT):
    """sum_j G(t lambda_j^2) over all 32 eigenvalues (the finite factor of the bulk potential)"""
    lam2 = np.clip(np.linalg.eigvalsh(D @ D), 0, None)
    return float(np.sum(cut.G(t*lam2)))

def W_norm(t):
    """per-area prefactor: W = 2 Lambda^3 (4 pi)^(-3/2) I,  Lambda = t^(-1/2)  (2 = 4-spinor / 2-component multiplicity)"""
    return 2*t**-1.5*(4*pi)**-1.5

def V_norm(t):
    """per-volume prefactor: V = 4 Lambda^4 (4 pi)^-2 sum_j G"""
    return 4*t**-2*(4*pi)**-2
