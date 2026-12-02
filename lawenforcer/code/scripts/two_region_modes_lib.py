"""Two-region boundary calculation -- tag 'modes': exact per-mode engine, M -> infinity limit, gauge form factor.

Protocol: RESULTS_2026-09-23_two_region_boundary.md (frozen).  This module only DEFINES functions (no work on import).

1D reduction (protocol sec. 2):  D = -i sigma_x d_x (x) 1_n + sigma_y (x) D_F(x),   D_F = D1 (x<0), D2 (x>0).
    D^2 = -d_x^2 + D_F(x)^2 + sigma_z (x) (D2 - D1) delta(x)          (exact; sigma_z = +-1 sectors)
Interface trace  I_B = Tr B(D^2)_step - 1/2 Tr B(D^2)_{D1 uniform} - 1/2 Tr B(D^2)_{D2 uniform}   (line, L -> inf).
Per unit area the 4D term is Lambda^3 (4 pi)^(-3/2) * 2 * I_B  with B(E) = B_f(E/Lambda^2),
    B_f(e) = Gamma(3/2)^-1 int_0^inf u^(1/2) f(u+e) du            (heat kernel f = e^-x: B_f(e) = e^-e, i.e. I(t)),
and the multiplicity 2 = (4D Dirac spinor) / (2-component 1D Clifford module {gamma^n, gamma5} -> {sigma_x, sigma_y}).

(A) PER MODE (commuting case, scalar masses m1 -> m2), exact [derived by scattering theory, see report]:
    resolvent:  R(s) = Tr[(D^2+s)^-1 - ref] = d/ds log[ (k1+k2+g)(k1+k2-g) / (k1 k2) ],  k_j = sqrt(s+m_j^2), g = m2-m1
              = (s - m1 m2)(k1 k2 - s - m1 m2) / (2 s k1^2 k2^2)
    heat:       I(t) = 1/2[1 - e^{-t m1^2} - e^{-t m2^2} + phi(t)] - (m1 m2/2) int_0^t phi,
                phi(tau) = e^{-(m1^2+m2^2) tau/2} I0((m2^2-m1^2) tau/2)
    measure:    rho(E) = 1/2(1 - sgn(m1 m2)) delta(E) - 1/2 delta(E-m1^2) - 1/2 delta(E-m2^2)
                         + (E + m1 m2) / (2 pi E sqrt((E-a)(b-E)))  on (a,b) = (min, max)(m1^2, m2^2)
    (the delta(E) term is the Jackiw-Rebbi zero mode for m1 m2 < 0).
(B) M -> infinity, outside mass M P (P invertible on the sector it gaps):  bag condition psi(0) in {sigma_z (x) P = -1}
    R_inf(s) = d/ds log[ det(Pi_+ (K + D1) Pi_+) det(Pi_- (K - D1) Pi_-) / det K ],  K = sqrt(D1^2 + s),
    Pi_+- = spectral projectors of P.  Per mode (D1 = lam, P = p): I_inf(t) = 1/2[erfc(p lam sqrt t) - e^{-t lam^2}].
(C) GENERAL matrices (non-commuting), exact (Krein/Dirichlet-decoupling identity):
    log det_rel(s) = log det(K1+K2+Delta) + log det(K1+K2-Delta) - log det K1 - log det K2,  Delta = D2 - D1.
    Weighted traces Tr[Q (.)] (Q finite, x-independent) from the eps-derivative with D_j^2 -> D_j^2 + eps Q.
    Moments int rho B are done on a hairpin contour around [0, inf) (B analytic in a strip).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/studies/missing_ingredients_2026-09-22/working/stage3"))
import numpy as np
from math import gamma, pi, sqrt
from scipy.special import erfc, erf, ive
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss

import b_common as bc      # stage-3 finite-space conventions (DE, T, composite, gradings, J_F); defines only
import hashlib, os

def provenance(*paths):
    """sha256 (first 12 hex) of this library and of the given script files, printed at the top of every log."""
    out = []
    for q in (os.path.abspath(__file__),) + tuple(paths):
        with open(q, 'rb') as fh:
            out.append(f"{os.path.basename(q)}:{hashlib.sha256(fh.read()).hexdigest()[:12]}")
    return "provenance " + " ".join(out)

# ---------------------------------------------------------------------------------------------------------------
# cutoffs:  B_f (potential moment) and G_f = B_f'' (gauge F^2 moment, tangential 3D a_2 factor)
# ---------------------------------------------------------------------------------------------------------------
STEP_W = 0.1                                  # smooth step f(x) = 1/(1+exp((x-1)/0.1)), as in stage3/b3
_VQ, _WQ = leggauss(1200)
_VMAX = 3.2
_V = 0.5*_VMAX*(_VQ + 1.0); _W = 0.5*_VMAX*_WQ

def f_step(x):
    with np.errstate(over='ignore'):
        return 1.0/(1.0 + np.exp((x - 1.0)/STEP_W))

def B_heat(e):
    return np.exp(-np.asarray(e))

def G_heat(e):
    return np.exp(-np.asarray(e))

def B_step(e):
    """B_f(e) = (2/Gamma(3/2)) int_0^inf v^2 f(v^2+e) dv ; e real or complex with |Im e| < pi*STEP_W."""
    e = np.asarray(e)
    x = _V[None, :]**2 + e.reshape(-1, 1)
    val = (2.0/gamma(1.5))*((_V[None, :]**2)*f_step(x)) @ _W
    return val.reshape(e.shape)

def G_step(e):
    """G_f(e) = B_f''(e) = -(2/sqrt(pi)) int_0^inf f'(v^2+e) dv,  f' = -f(1-f)/w  (>= 0 for real e)."""
    e = np.asarray(e)
    x = _V[None, :]**2 + e.reshape(-1, 1)
    ff = f_step(x)
    val = (2.0/sqrt(pi))*((ff*(1.0 - ff)/STEP_W) @ _W)
    return val.reshape(e.shape)

CUTOFFS = {'heat': (B_heat, G_heat), 'step': (B_step, G_step)}

# ---------------------------------------------------------------------------------------------------------------
# (A) exact per-mode interface functions
# ---------------------------------------------------------------------------------------------------------------
def _ive0(x):
    """e^-x I0(x) for x >= 0, with the asymptotic series where scipy's ive overflows (x > 1e8)."""
    x = np.asarray(x, float)
    big = x > 1e8
    out = np.empty_like(x)
    out[~big] = ive(0, x[~big])
    xb = x[big]
    out[big] = (1.0 + 1.0/(8*xb) + 9.0/(128*xb*xb))/np.sqrt(2*pi*xb)
    return out

def h_mode(t, m1, m2):
    """Exact per-mode interface heat trace I(t; m1, m2), closed (Laplace-inverted) form with Bessel I0:
       I = 1/2[1 - e^{-t m1^2} - e^{-t m2^2} + phi(t)] - (m1 m2/2) Phi(t),  Phi(t) = int_0^t phi
       evaluated as int_0^sqrt(t) 2u phi(u^2) du (removes the 1/sqrt(tau) behaviour of phi at large (m2^2-m1^2) tau)."""
    a, b = m1*m1, m2*m2
    p = m1*m2
    if b < a:
        a, b = b, a
    d = 0.5*(b - a)
    phi = lambda tau: np.exp(-a*np.asarray(tau, float))*_ive0(d*np.asarray(tau, float))
    if p == 0.0:
        Phi = 0.0
    else:
        g = lambda u: float(2*u*phi(u*u))
        rt = np.sqrt(t)
        brk = 1.0/np.sqrt(d) if d > 0 else None
        if brk is not None and brk < 0.5*rt:
            Phi = (quad(g, 0.0, brk, limit=400, epsabs=1e-16, epsrel=1e-13)[0]
                   + quad(g, brk, rt, limit=400, epsabs=1e-16, epsrel=1e-13)[0])
        else:
            Phi = quad(g, 0.0, rt, limit=400, epsabs=1e-16, epsrel=1e-13)[0]
    return float(0.5*(1.0 - np.exp(-t*m1*m1) - np.exp(-t*m2*m2) + phi(t)) - 0.5*p*Phi)

# energies (in units of 1/t) where the cutoff moments vary; used as quadrature breakpoints
def _feature_energies(t):
    ks = np.concatenate([np.linspace(0.02, 1.0, 12), 1.0 + STEP_W*np.arange(-8, 25), np.linspace(2.0, 45.0, 30)])
    return ks/t

def W_mode(Bfun, m1, m2, t=None):
    """Exact per-mode moment int rho(E) B(E) dE from the spectral measure (B: callable of E, real).
       The arcsine part is integrated in theta, E = (a+b)/2 - (b-a)/2 cos(theta), with breakpoints at the cutoff
       features (pass t = 1/Lambda^2 so that they can be placed) and at the 1/E peak."""
    a, b = m1*m1, m2*m2
    p = m1*m2
    if b < a:
        a, b = b, a
    val = 0.5*(1.0 - np.sign(p))*float(Bfun(0.0)) - 0.5*float(Bfun(a)) - 0.5*float(Bfun(b))
    if b - a < 1e-14:
        val += 0.5*(1.0 + (p/a if a > 0 else 0.0))*float(Bfun(a))
        return val
    c0, c1 = 0.5*(a + b), 0.5*(b - a)
    Eth = lambda th: c0 - c1*np.cos(th)
    g = lambda th: (1.0 + (p/Eth(th) if p != 0.0 else 0.0))*float(Bfun(Eth(th)))
    feats = list(_feature_energies(t if t is not None else 1.0))
    if p != 0.0:
        feats += [a*k for k in (1.5, 3.0, 10.0, 30.0, 100.0)]
    ths = sorted({float(np.arccos(np.clip((c0 - E)/c1, -1, 1))) for E in feats if a < E < b})
    ths = [th for th in ths if 1e-12 < th < pi - 1e-12]
    I = quad(g, 0.0, pi, points=ths if ths else None, limit=2000, epsabs=1e-15, epsrel=1e-12)[0]
    return val + I/(2*pi)

def h_inf_mode(t, lam, p):
    """M -> infinity per-mode limit (outside mass M*p, p = +-1):  1/2 [erfc(p lam sqrt t) - e^{-t lam^2}]."""
    return 0.5*(erfc(np.sign(p)*lam*np.sqrt(t)) - np.exp(-t*lam*lam))

def W_inf_mode(Bfun, lam, p, t=None):
    """M -> infinity per-mode moment: 1/2(1-sgn(p lam)) B(0) - 1/2 B(lam^2) + (p lam/pi) int_0^inf B(lam^2+v^2)/(lam^2+v^2) dv."""
    q = np.sign(p)*lam
    if lam == 0.0:
        return 0.0
    val = 0.5*(1.0 - np.sign(q))*float(Bfun(0.0)) - 0.5*float(Bfun(lam*lam))
    feats = _feature_energies(t if t is not None else 1.0)
    vs = sorted({float(np.sqrt(E - lam*lam)) for E in feats if E > lam*lam})
    vmax = max(vs[-1] if vs else 1.0, 5.0*abs(lam), 1.0)*1.5
    f = lambda v: float(Bfun(lam*lam + v*v))/(lam*lam + v*v)
    I = quad(f, 0.0, vmax, points=vs if vs else None, limit=2000, epsabs=1e-15, epsrel=1e-12)[0]
    I += quad(f, vmax, np.inf, limit=400, epsabs=1e-15, epsrel=1e-12)[0]
    return val + q*I/pi

# ---------------------------------------------------------------------------------------------------------------
# (C) general-matrix exact engine: operator-valued interface resolvent X(s) with Tr[Q X(s)] = Tr[Q (R_step - ref)](s)
# ---------------------------------------------------------------------------------------------------------------
def _eig_sq(D):
    e, V = np.linalg.eigh(D @ D)
    return np.clip(e, 0.0, None), V

def _grad_logdet_sqrt(Ainv, e, V, s):
    """X such that d/d eps log det(Y + sqrt(D^2 + eps Q + s)) = Tr[Q X], Ainv = (Y + sqrt(.))^-1 at eps=0."""
    k = np.sqrt(e + s)                       # principal branch
    Gam = 1.0/(k[:, None] + k[None, :])
    Wm = V.conj().T @ Ainv @ V
    return V @ (Wm*Gam) @ V.conj().T

def X_two_region(s, D1, D2, e1V1=None, e2V2=None):
    """Operator-valued interface resolvent (n x n; the sigma_z sectors summed, the 1D 2-spinor traced)."""
    e1, V1 = e1V1 if e1V1 is not None else _eig_sq(D1)
    e2, V2 = e2V2 if e2V2 is not None else _eig_sq(D2)
    k1 = np.sqrt(e1 + s); k2 = np.sqrt(e2 + s)
    K1 = (V1*k1) @ V1.conj().T; K2 = (V2*k2) @ V2.conj().T
    Dl = D2 - D1
    X = np.zeros(D1.shape, complex)
    for sg in (+1.0, -1.0):
        Ainv = np.linalg.inv(K1 + K2 + sg*Dl)
        X += _grad_logdet_sqrt(Ainv, e1, V1, s) + _grad_logdet_sqrt(Ainv, e2, V2, s)
    X -= (V1*(1.0/(2.0*(e1 + s)))) @ V1.conj().T
    X -= (V2*(1.0/(2.0*(e2 + s)))) @ V2.conj().T
    return X

def X_bag(s, D1, P, e1V1=None, proj=None):
    """M -> infinity limit: operator-valued boundary resolvent of the inside half-line x<0 with psi(0) in {sz (x) P = -1}."""
    e1, V1 = e1V1 if e1V1 is not None else _eig_sq(D1)
    if proj is None:
        ep, Up = np.linalg.eigh(P)
        if np.min(np.abs(ep)) < 1e-9:
            raise ValueError("P must be invertible on the sector passed")
        Qp = Up[:, ep > 0]; Qm = Up[:, ep < 0]
    else:
        Qp, Qm = proj
    k1 = np.sqrt(e1 + s)
    K1 = (V1*k1) @ V1.conj().T
    Y = np.zeros(D1.shape, complex)
    if Qp.shape[1]:
        Y += Qp @ np.linalg.inv(Qp.conj().T @ (K1 + D1) @ Qp) @ Qp.conj().T
    if Qm.shape[1]:
        Y += Qm @ np.linalg.inv(Qm.conj().T @ (K1 - D1) @ Qm) @ Qm.conj().T
    X = _grad_logdet_sqrt(Y, e1, V1, s)
    X -= (V1*(1.0/(2.0*(e1 + s)))) @ V1.conj().T
    return X

def _panels(a, b, h, nodes=10):
    n = max(1, int(np.ceil((b - a)/h)))
    xg, wg = leggauss(nodes)
    edges = np.linspace(a, b, n + 1)
    mid = 0.5*(edges[1:] + edges[:-1]); half = 0.5*(edges[1:] - edges[:-1])
    x = (mid[:, None] + half[:, None]*xg[None, :]).ravel()
    w = (half[:, None]*wg[None, :]).ravel()
    return x, w

def contour_moments(Xfun, Bfuns, eta, Xmax, n):
    """int rho(E) B(E) dE (operator-valued) for each B in Bfuns, via the hairpin contour around [0, inf):
       (1/pi) [ int_{-delta}^{Xmax} AH((X B)(x + i eta)) dx + int_0^eta H((X B)(-delta + i y)) dy ],  X(E) = Xfun(s=-E),
       AH(Y) = (Y - Y^dag)/2i, H(Y) = (Y + Y^dag)/2, delta = eta.  Returns list of n x n Hermitian matrices."""
    delta = eta
    xs, wx = _panels(-delta, Xmax, 0.5*eta)
    ys, wy = _panels(0.0, eta, 0.5*eta)
    out = [np.zeros((n, n), complex) for _ in Bfuns]
    Eu = xs + 1j*eta
    Bu = [np.asarray(B(Eu)) for B in Bfuns]
    for i, E in enumerate(Eu):
        Xm = Xfun(-E)
        for j in range(len(Bfuns)):
            Y = Xm*Bu[j][i]
            out[j] += wx[i]*(Y - Y.conj().T)/(2j)
    El = -delta + 1j*ys
    Bl = [np.asarray(B(El)) for B in Bfuns]
    for i, E in enumerate(El):
        Xm = Xfun(-E)
        for j in range(len(Bfuns)):
            Y = Xm*Bl[j][i]
            out[j] += wy[i]*(Y + Y.conj().T)/2
    return [o/pi for o in out]

def contour_params(cut, t, Emax_scale=1.0):
    """contour half-width eta (E units) and truncation for cutoff 'heat' or 'step' at t = 1/Lambda^2."""
    if cut == 'heat':
        return 1.0/t, 40.0/t
    return 0.2/t, 8.0/t

def interface_moments(D1, D2, t, cut, bag_P=None):
    """Returns (Iop_B, Iop_G): operator-valued interface moments with B_f(tE) and G_f(tE) (n x n Hermitian).
       W = Tr Iop_B ; T3 kinetic matrix C_AB ~ Tr[T_A T_B Iop_G].  bag_P given -> M = infinity bag with sign(P)."""
    Bf, Gf = CUTOFFS[cut]
    eta, Xmax = contour_params(cut, t)
    n = D1.shape[0]
    e1V1 = _eig_sq(D1)
    if bag_P is None:
        e2V2 = _eig_sq(D2)
        Xfun = lambda s: X_two_region(s, D1, D2, e1V1, e2V2)
    else:
        ep, Up = np.linalg.eigh(bag_P)
        if np.min(np.abs(ep)) < 1e-9:
            raise ValueError("bag P must be invertible")
        proj = (Up[:, ep > 0], Up[:, ep < 0])
        Xfun = lambda s: X_bag(s, D1, bag_P, e1V1, proj)
    Bs = [lambda E: Bf(t*E), lambda E: Gf(t*E)]
    return contour_moments(Xfun, Bs, eta, Xmax, n)

# ---------------------------------------------------------------------------------------------------------------
# finite-space configurations (stage-3 conventions via b_common)
# ---------------------------------------------------------------------------------------------------------------
Z2 = np.zeros((2, 2), complex)
P_a = bc.DE(Z2, np.eye(8))
P_b = bc.DE(np.eye(2), np.zeros((8, 8)))
P_c = P_a + P_b

def P_aU(U):
    return bc.DE(Z2, U @ U.T)

def D_in_of(H):
    return bc.DE(Z2, H)

def tr_norm(H):
    D = D_in_of(H); return np.trace(D @ D).real

def normalise(H, N):
    return H*np.sqrt(N/tr_norm(H))

# R-slot indices of the 32-space (particle 16 then antiparticle 16), particle index 4i+wk, wk = (L1,L2,R1,R2)
R_IDX = [4*i + 2 + a for i in range(4) for a in range(2)]
R_IDX32 = R_IDX + [16 + r for r in R_IDX]

# ---------------------------------------------------------------------------------------------------------------
# Pati-Salam generators on H_F: pi(T) = T (+) (-T^*)   (particle, antiparticle)
# ---------------------------------------------------------------------------------------------------------------
def su_n_basis(n):
    """Hermitian generators with tr(T_A T_B) = delta_AB / 2."""
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            S = np.zeros((n, n), complex); S[i, j] = S[j, i] = 0.5; out.append(('S%d%d' % (i, j), S))
            A = np.zeros((n, n), complex); A[i, j] = -0.5j; A[j, i] = 0.5j; out.append(('A%d%d' % (i, j), A))
    for k in range(1, n):
        D = np.zeros((n, n), complex)
        D[:k, :k] = np.eye(k); D[k, k] = -k
        D *= 1.0/np.sqrt(2*k*(k + 1))
        out.append(('D%d' % k, D))
    return out

def ps_generators():
    """list of (name, 32x32 pi(T)) for SU(4) x SU(2)_L x SU(2)_R; particle basis colour(4) (x) weak(L1 L2 R1 R2)."""
    gens = []
    PL = np.zeros((4, 4), complex); PL[0, 0] = PL[1, 1] = 1
    for nm, T4 in su_n_basis(4):
        gens.append(('su4_' + nm, np.kron(T4, np.eye(4))))
    for nm, s in su_n_basis(2):
        wL = np.zeros((4, 4), complex); wL[:2, :2] = s
        gens.append(('su2L_' + nm, np.kron(np.eye(4), wL)))
    for nm, s in su_n_basis(2):
        wR = np.zeros((4, 4), complex); wR[2:, 2:] = s
        gens.append(('su2R_' + nm, np.kron(np.eye(4), wR)))
    out = []
    for nm, T16 in gens:
        T32 = np.block([[T16, np.zeros((16, 16))], [np.zeros((16, 16)), -T16.conj()]])
        out.append((nm, T32))
    return out

def adapted_basis(D_in, gens=None):
    """Split the PS Lie algebra into the stabiliser of D_in (unbroken: [pi(T), D_in] = 0) and its orthogonal
       complement (broken), as orthonormal combinations (w.r.t. tr_16(T_A T_B) = delta/2 normalisation)."""
    if gens is None:
        gens = ps_generators()
    Ts = np.array([g[1] for g in gens])
    n = len(gens)
    Cm = np.array([(T @ D_in - D_in @ T).ravel() for T in Ts]).T           # (32*32, n)
    Mm = (Cm.conj().T @ Cm)
    Mm = 0.5*(Mm + Mm.conj().T).real
    ev, U = np.linalg.eigh(Mm)
    unb = [U[:, i] for i in range(n) if ev[i] < 1e-10*max(1.0, ev.max())]
    brk = [U[:, i] for i in range(n) if ev[i] >= 1e-10*max(1.0, ev.max())]
    mk = lambda c: np.tensordot(c, Ts, axes=(0, 0))
    return [mk(c) for c in unb], [mk(c) for c in brk], ev
