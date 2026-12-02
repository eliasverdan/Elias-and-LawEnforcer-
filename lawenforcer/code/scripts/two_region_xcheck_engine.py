"""Two-region boundary calculation -- xcheck engine (independent of the p-Galerkin engine).

METHOD: exact full-line resolvent for a piecewise-constant matrix mass (no box, no basis).

    D = -i sigma_x d_x (x) 1_n + sigma_y (x) D_F(x),  D_F = D_in (x<0), D_out (x>0)       [protocol sec. 2]
    D^2 = -d_x^2 + D_F(x)^2 + sigma_z (x) D_F'(x)  =  H_+ (+) H_-   (sigma_z = +-1 blocks),
    H_s = -d^2 + V_-(x<0) + V_+(x>0) + s Delta delta(x),  V_- = D_in^2, V_+ = D_out^2, Delta = D_out - D_in.

For each block the Green's function is closed form (K_+- = sqrt(V_+- - z), principal branch):
    G(x,y) = (2K_-)^-1 e^{-K_-|x-y|} + e^{K_- x} R_- e^{K_- y}   (x,y<0),   R_+- = W^-1 - (2K_+-)^-1,
    W(z)  = K_+ + K_- + s Delta          (bound states: det W = 0).
The full-line interface trace (= L -> infinity limit of the protocol's I(t) with symmetric outer BCs) is
    T_Omega(z) = tr[Y_-(Omega) R_-] + tr[Y_+(Omega) R_+],   K Y + Y K = Omega  (finite weight Omega),
    T_1(z) = -d/dz log[ det W / sqrt(det 2K_+ det 2K_-) ].
Then Tr_interface g(D^2) = (1/2 pi i) Int_{C_cw} g(z) T(z) dz over a clockwise contour around [0, inf).

Cutoffs.  per unit area the 4D interface term is (4 pi t)^-3/2 * 2 * I_f(t) (4-spinor = 2 copies of the 2-component
1D spinor; tangential momenta give the factor), with  I_f = interface part of sum_n Phi_f(t E_n),
    Phi_f(y) = Gamma(3/2)^-1 Int_0^inf u^(1/2) f(u + y) du        (heat kernel f = e^-x:  Phi = e^-y).
Smooth step f(x) = 1/(1 + e^{(x-1)/eps}), eps = 0.1 (as in stage3/b3):  Phi_f(y) = -eps^1.5 Li_{3/2}(-e^{(1-y)/eps}).

M -> infinity (derived, see report): the outside becomes the bag condition with chi_F = sign(P) on range(P):
    T_inf(z) = sum_{s=+-} tr[(Pi_s (K + s D_in) Pi_s)^-1 Pi_s (2K)^-1 Pi_s] - (1/2) tr K^-2,   K = sqrt(D_in^2 - z).

This file only defines functions (no work on import).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from math import gamma, pi, sqrt

# ----------------------------------------------------------------------------------------------------------
# finite space (re-implemented from the stage-3 conventions; checked against b_common in the validation script)
# ----------------------------------------------------------------------------------------------------------
def dag(A):
    return A.conj().T

T8 = np.zeros((16, 8), complex)          # R-slot embedding: 8-index 2i+a  ->  16-index 4i+2+a
for _i in range(4):
    for _a in range(2):
        T8[4*_i + 2 + _a, 2*_i + _a] = 1.0

def composite(X):
    """H_{(ia),(jb)} = X_{j a} X_{i b}  (stage-3 composite cone map)."""
    X = np.asarray(X, complex)
    H = np.zeros((8, 8), complex)
    for i in range(4):
        for a in range(2):
            for j in range(4):
                for b in range(2):
                    H[2*i + a, 2*j + b] = X[j, a]*X[i, b]
    return H

def DE(phi, H):
    phi = np.asarray(phi, complex); H = np.asarray(H, complex)
    h = np.block([[np.zeros((2, 2)), phi], [dag(phi), np.zeros((2, 2))]])
    A = np.kron(np.eye(4), h)
    Mj = T8 @ H @ T8.T
    return np.block([[A, Mj], [dag(Mj), A.conj()]])

def sector_diag(w):
    v = np.zeros(32)
    names = ['pL', 'pR', 'aL', 'aR']
    for blk in range(2):
        for i in range(4):
            for wk in range(4):
                s = ('p' if blk == 0 else 'a') + ('L' if wk < 2 else 'R')
                v[blk*16 + 4*i + wk] = w[names.index(s)]
    return np.diag(v).astype(complex)

GAMMA_F = sector_diag((1, -1, -1, 1))
PSWAP = np.block([[np.zeros((16, 16)), np.eye(16)], [np.eye(16), np.zeros((16, 16))]]).astype(complex)

def JF_conj(Op):
    return PSWAP @ Op.conj() @ PSWAP

def cone_X(x, y):
    X = np.zeros((4, 2), complex); X[3, 0] = x; X[0, 1] = y; return X

def cone_delta(delta):
    """cone point X = x e4 e0^T + y e1 e1^T with x^2 + y^2 = 1 (tr H H^dag = 1, Tr D_in^2 = 2) and x^2 y^2 = delta."""
    s = sqrt(max(0.0, 1.0 - 4.0*delta))
    x = sqrt((1 + s)/2); y = sqrt((1 - s)/2)
    return cone_X(x, y)

def e8(k):
    v = np.zeros(8, complex); v[k] = 1.0; return v

P_A = DE(np.zeros((2, 2)), np.eye(8))                     # full-rank Majorana unit
P_B = DE(np.eye(2), np.zeros((8, 8)))                     # custodial bidoublet unit
P_C = P_A + P_B

def P_A_of(U):
    return DE(np.zeros((2, 2)), U @ U.T)

def is_legit(D, tol=1e-12):
    """self-adjoint, gamma_F-odd, J_F-real"""
    return (np.abs(D - dag(D)).max() < tol, np.abs(GAMMA_F @ D + D @ GAMMA_F).max() < tol,
            np.abs(JF_conj(D) - D).max() < tol)

def norm2(D):
    return np.trace(D @ D).real

# ----------------------------------------------------------------------------------------------------------
# exact interface resolvent
# ----------------------------------------------------------------------------------------------------------
class Interface:
    """Full-line matrix step D_in -> D_out.  weights: list of finite matrices Omega (default [1])."""
    def __init__(self, Din, Dout, weights=None):
        Din = np.asarray(Din, complex); Dout = np.asarray(Dout, complex)
        self.n = Din.shape[0]
        self.Delta = Dout - Din
        self.wm, self.Um = np.linalg.eigh(Din @ Din)
        self.wp, self.Up = np.linalg.eigh(Dout @ Dout)
        self.wm = np.clip(self.wm, 0.0, None); self.wp = np.clip(self.wp, 0.0, None)
        if weights is None:
            weights = [np.eye(self.n, dtype=complex)]
        self.weights = weights
        self.Om_m = [dag(self.Um) @ O @ self.Um for O in weights]      # Omega in the V_- eigenbasis
        self.Om_p = [dag(self.Up) @ O @ self.Up for O in weights]

    def T(self, z):
        """returns array over weights of T_Omega(z) summed over both sigma_z blocks."""
        km = np.sqrt(self.wm - z + 0j); kp = np.sqrt(self.wp - z + 0j)
        Km = (self.Um * km) @ dag(self.Um); Kp = (self.Up * kp) @ dag(self.Up)
        out = np.zeros(len(self.weights), complex)
        inv2m = (self.Um * (0.5/km)) @ dag(self.Um); inv2p = (self.Up * (0.5/kp)) @ dag(self.Up)
        Sm = 1.0/(km[:, None] + km[None, :]); Sp = 1.0/(kp[:, None] + kp[None, :])
        for s in (+1, -1):
            W = Kp + Km + s*self.Delta
            Winv = np.linalg.inv(W)
            Rm = Winv - inv2m; Rp = Winv - inv2p
            Gm = (dag(self.Um) @ Rm @ self.Um).T * Sm          # G_ij = (U^dag R U)_ji / (k_i + k_j)
            Gp = (dag(self.Up) @ Rp @ self.Up).T * Sp
            for q in range(len(self.weights)):
                out[q] += np.sum(self.Om_m[q]*Gm) + np.sum(self.Om_p[q]*Gp)
        return out

    def T1_logdet(self, z):
        """unweighted T via the log-derivative formula (independent algebraic route, for checks)."""
        km = np.sqrt(self.wm - z + 0j); kp = np.sqrt(self.wp - z + 0j)
        Km = (self.Um * km) @ dag(self.Um); Kp = (self.Up * kp) @ dag(self.Up)
        dK = -((self.Um * (0.5/km)) @ dag(self.Um)) - ((self.Up * (0.5/kp)) @ dag(self.Up))
        tot = 0.0
        for s in (+1, -1):
            W = Kp + Km + s*self.Delta
            tot += -np.trace(np.linalg.solve(W, dK))
        tot += 0.5*(np.sum(-0.5/kp**2) + np.sum(-0.5/km**2))*2   # +(1/2) d/dz log det 2K_+-  for both blocks
        return tot


class InterfaceInf:
    """M -> infinity limit: bag condition chi_F = sign(P) on range(P); ker(P) must carry no inside mass."""
    def __init__(self, Din, P, weights=None, tol=1e-9):
        Din = np.asarray(Din, complex); P = np.asarray(P, complex)
        e, U = np.linalg.eigh(P)
        rng_ = np.abs(e) > tol
        ker = ~rng_
        if ker.any():
            Q = U[:, ker]
            if np.abs(Din @ Q).max() > 1e-9:
                raise ValueError("inside mass acts on ker(P): not a pure bag limit")
        Ur = U[:, rng_]; sg = np.sign(e[rng_])
        self.Ur = Ur
        self.D = dag(Ur) @ Din @ Ur                 # inside operator on range(P), P -> diag(sg)
        self.sg = sg
        self.w, self.V = np.linalg.eigh(self.D @ self.D)
        self.w = np.clip(self.w, 0.0, None)
        if weights is None:
            weights = [np.eye(Din.shape[0], dtype=complex)]
        self.weights = [dag(Ur) @ O @ Ur for O in weights]
        self.Om = [dag(self.V) @ O @ self.V for O in self.weights]
        self.idx = {+1: np.where(sg > 0)[0], -1: np.where(sg < 0)[0]}

    def T(self, z):
        k = np.sqrt(self.w - z + 0j)
        K = (self.V * k) @ dag(self.V)
        inv2 = (self.V * (0.5/k)) @ dag(self.V)
        S = 1.0/(k[:, None] + k[None, :])
        # resolvent: G(x,x) - (2K)^-1 = e^{Kx} R e^{Kx},  R = Pi (Pi(K + s D)Pi)^-1 Pi summed ... - (2K)^-1
        # (derived from the bag condition sigma_z P psi(0) = -psi(0); see report)
        R = -inv2.copy()
        for s in (+1, -1):
            ii = self.idx[s]
            if len(ii) == 0:
                continue
            B = (K + s*self.D)[np.ix_(ii, ii)]
            Rs = np.zeros_like(K); Rs[np.ix_(ii, ii)] = np.linalg.inv(B)
            R = R + Rs
        # R here already counts both sigma_z blocks through the two projections; the free part is subtracted once
        # per block, hence -2 * inv2 in total: add the second -inv2
        R = R - inv2
        G = (dag(self.V) @ R @ self.V).T * S
        return np.array([np.sum(O*G) for O in self.Om])

    def T_logdet(self, z):
        k = np.sqrt(self.w - z + 0j)
        K = (self.V * k) @ dag(self.V)
        inv2 = (self.V * (0.5/k)) @ dag(self.V)
        tot = -0.5*np.sum(1.0/k**2)
        for s in (+1, -1):
            ii = self.idx[s]
            if len(ii) == 0:
                continue
            B = (K + s*self.D)[np.ix_(ii, ii)]
            tot += np.trace(np.linalg.solve(B, inv2[np.ix_(ii, ii)]))
        return tot

# ----------------------------------------------------------------------------------------------------------
# contours
# ----------------------------------------------------------------------------------------------------------
def heat_parabola(obj, t, b=1.0, nb=10, tail=40.0, fun='T'):
    """I(t) = (1/2 pi i) Int e^{-tz} T(z) dz on the clockwise parabola z = -beta^2 + u^2 + 2 i beta u, beta = b/sqrt t.
    All singularities of T (real z >= 0) map to Im u = -beta, so the trapezoid rule converges like exp(-2 pi nb)."""
    beta = b/np.sqrt(t)
    U = np.sqrt((tail + b*b)/t)
    hu = beta/nb
    us = np.arange(-U, U + hu/2, hu)
    acc = None
    f = getattr(obj, fun)
    for u in us:
        z = -beta*beta + u*u + 2j*beta*u
        dz = 2*u + 2j*beta
        val = np.atleast_1d(f(z))*np.exp(-t*z)*dz
        acc = val if acc is None else acc + val
    return (acc*hu/(2j*pi)).real, (acc*hu/(2j*pi)).imag

# ---- smooth-step cutoff Phi_f at complex y (Gauss-Legendre in v, u = v^2)
EPS_SS = 0.1
_gl_x, _gl_w = np.polynomial.legendre.leggauss(400)

def phi_smooth(y, eps=EPS_SS, mu=1.0):
    y = complex(y)
    Vmax = np.sqrt(max(mu - y.real, 0.0) + 60*eps) + 0.5
    v = 0.5*Vmax*(_gl_x + 1.0); wv = 0.5*Vmax*_gl_w
    arg = (v*v + y - mu)/eps
    fv = np.where(arg.real > 700, 0.0, 1.0/(1.0 + np.exp(np.clip(arg.real, -700, 700))*np.exp(1j*arg.imag)))
    return (2.0/gamma(1.5))*np.sum(wv*v*v*fv)

def phi_heat(y):
    return np.exp(-y)

def strip_contour(obj, t, phi, h=0.15, c=0.5, S=6.0, panel=0.05, ng=16, fun='T'):
    """clockwise rectangle-like contour in y = t z:  lower arm y = s - i h (s: S -> -c),
    left side y = -c + i eta (eta: -h -> h), upper arm y = s + i h (s: -c -> S).
    Tr_int g = (1/2 pi i) Int_cw Phi(y) T(y/t) dy/t.  Requires Phi analytic for |Im y| <= h, Re y >= -c."""
    xg, wg = np.polynomial.legendre.leggauss(ng)
    f = getattr(obj, fun)
    def seg(y0, y1):
        L = abs(y1 - y0); npan = max(1, int(np.ceil(L/panel)))
        acc = None
        for p in range(npan):
            a = y0 + (y1 - y0)*p/npan; bnd = y0 + (y1 - y0)*(p + 1)/npan
            for xx, ww in zip(xg, wg):
                y = 0.5*(a + bnd) + 0.5*(bnd - a)*xx
                val = np.atleast_1d(f(y/t))*phi(y)*ww*0.5*(bnd - a)/t
                acc = val if acc is None else acc + val
        return acc
    tot = seg(S - 1j*h, -c - 1j*h) + seg(-c - 1j*h, -c + 1j*h) + seg(-c + 1j*h, S + 1j*h)
    r = tot/(2j*pi)
    return r.real, r.imag

def W_area(I, t):
    """interface potential per unit area from the 1D interface trace (4-spinor multiplicity 2)."""
    return (4*pi*t)**-1.5*2.0*I

# ----------------------------------------------------------------------------------------------------------
# scalar-channel exact evaluation (commuting steps): bound states + real-axis spectral density
# ----------------------------------------------------------------------------------------------------------
def scalar_T1(z, m1, m2, s):
    k1 = np.sqrt(m1*m1 - z + 0j); k2 = np.sqrt(m2*m2 - z + 0j)
    return (1/(2*k1) + 1/(2*k2))/(k1 + k2 + s*(m2 - m1))

def scalar_exact_heat(m1, m2, t, g=None):
    """exact 1D interface trace (2-component Dirac, both sigma_z blocks) for a scalar mass step m1 -> m2:
    bound states (Jackiw-Rebbi zero mode iff m1 m2 < 0) + threshold poles (-1/4 each, per block) +
    (1/pi) Int Im T_1(E + i0) g(E) dE on the cuts (tanh-sinh quadrature, mpmath)."""
    import mpmath as mpm
    mpm.mp.dps = 30
    if g is None:
        g = lambda E: mpm.e**(-t*E)
    a2, b2 = sorted([m1*m1, m2*m2])
    total = mpm.mpf(0)
    for s in (+1, -1):
        def ImT(E):
            E = mpm.mpf(E)
            k1 = mpm.sqrt(mpm.mpc(m1*m1 - E, -mpm.mpf(10)**-40)); k2 = mpm.sqrt(mpm.mpc(m2*m2 - E, -mpm.mpf(10)**-40))
            val = (1/(2*k1) + 1/(2*k2))/(k1 + k2 + s*(m2 - m1))
            return mpm.im(val)*g(E)/mpm.pi
        pts = [a2, b2] if b2 > a2 else [a2]
        cut = mpm.quad(ImT, pts + [mpm.inf])
        total += cut
        total += -mpm.mpf(1)/4*(g(m1*m1) + g(m2*m2))
    if m1*m2 < 0:
        total += g(0)             # one Jackiw-Rebbi zero mode (in the s = -sign(m2 - m1) block)
    elif m1*m2 == 0 and m1 != m2:
        total += g(0)/2           # half-bound state at the massless threshold (k_1 + k_2 + s Delta = 0 at z = 0)
    return float(total)
