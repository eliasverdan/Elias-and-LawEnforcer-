"""Referee check r6: adversarial physics checks of the fixed-order tilt.
 (a) R_xi gauges: the full one-loop MS-bar potential at D5 and E (scalars with the R_xi mass xi M_V^2 on the eaten
     directions, vectors 3 M^4 (ln - 5/6) plus the longitudinal (xi M^2)^2 (ln - 3/2), ghosts -2 (xi M^2)^2 (ln - 3/2)),
     for the declared window quartic (rank-one points are minima) and the spectral quartic: is eta(xi) xi-independent?
     Also the split of the total between the gauge sector and the Goldstones in each gauge.
 (b) Count of pseudo-Goldstones (U(8) zero modes not eaten): 6 at D5, 3 at E; they stay massless in every xi.
 (c) Declared heavy adjoint fields (the window's (15,1,1)+(1,1,3)+(15,1,3) = su(8) adjoint X, <X> ~ G_0): if their VEVs
     were not suppressed, how do they change the vector-box tilt?  M_V^2 -> M_V^2(H) + eps^2 M_V^2(<X>), eps^2 a knob
     ~ (w/M_X)^2 for heavy X.
 (d) H-dependent kinetic normalisation at O(w^2/Lambda^2): a toy K(G) = 1 - k G/Lambda^2 in b tr[(DH)^dag K (DH)];
     the shift of eta_vec at Test M for |k| <= 1.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, pathlib
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from r0_ps import *

def say(*a): print(*a, flush=True)
g = 0.53513; g2 = g*g; b = 1/(8*g2)
w = 1.479/9.766; mu0 = 1.0; mu2 = mu0**2
cdec = 1.07*b

def V_tree(H, m2, a1, a2):
    G = H @ H.conj().T
    return float(np.real(m2*np.trace(G) + a1*np.trace(G@G) + a2*np.trace(G)**2))
def hess_u(H, m2, a1, a2, h=1e-3):
    """Hessian in the orthonormal u-coordinates, exact for the quartic polynomial (4th-order stencil on the gradient)"""
    def grad(Hh):
        G = Hh @ Hh.conj().T
        return u_of_H(2*m2*Hh + 4*a1*(G@Hh) + 4*a2*float(np.real(np.trace(G)))*Hh)
    u0 = u_of_H(H); Hs = np.zeros((72, 72))
    for k in range(72):
        e = np.zeros(72); e[k] = h
        Hs[:, k] = (-grad(H_of_u(u0 + 2*e)) + 8*grad(H_of_u(u0 + e)) - 8*grad(H_of_u(u0 - e)) + grad(H_of_u(u0 - 2*e)))/(12*h)
    return 0.5*(Hs + Hs.T)

def one_loop(delta, quart, xi):
    a1, a2 = quart
    Q = a1 + a2                                   # V4 at unit rank-one H
    m2 = -2*Q*w*w                                 # radial stationarity at Takagi value w: V = m2 r^2 + Q r^4
    H = rank_one(delta, w)
    # canonical real fields phi = sqrt(2b) u  (kinetic b tr|dH|^2 = (1/2) sum (d phi)^2)
    Ms = hess_u(H, m2, a1, a2)/(2*b)
    MV = vector_mass2(H, b, (g, g, g))            # 18 x 18
    # eaten directions: g theta_X phi = g sqrt(2b) theta_X u
    u = u_of_H(H); Gd = np.array([g*np.sqrt(2*b)*(THETA[x] @ u) for x in range(18)])     # 18 x 72
    Ms_xi = Ms + xi*(Gd.T @ Gd)
    es = np.linalg.eigvalsh(Ms_xi); ev = np.linalg.eigvalsh(MV)
    Vs = cw(es, mu2, 1.5)
    # R_xi vector operator (k^2 + M^2) g - (1 - 1/xi) k k: d-1 transverse modes with M^2 and one longitudinal mode with
    # xi M^2, entering with the bosonic sign (run 1 had this sign wrong; see the renamed run-1 output)
    Vv = 3*cw(ev, mu2, 5/6) + cw(xi*ev, mu2, 1.5)
    Vg = -2*cw(xi*ev, mu2, 1.5)
    return dict(s=Vs/(64*PI2), v=Vv/(64*PI2), gh=Vg/(64*PI2), tot=(Vs + Vv + Vg)/(64*PI2), es=es, ev=ev, Ms=Ms)
for qname, quart in (('window c = 1.07b', (b - cdec, cdec/8)), ('spectral', (b, 0.0))):
    say(f'(a) [{qname}] mu0 = Lambda, w = M_N:')
    base = None
    for xi in (0.0, 0.5, 1.0, 3.0, 10.0):
        D = one_loop(0.0, quart, xi); E_ = one_loop(0.25, quart, xi)
        eta = {k: 4*(E_[k] - D[k])/w**4 for k in ('s', 'v', 'gh', 'tot')}
        if base is None: base = eta['tot']
        say(f'    xi = {xi:5.1f}: eta_total = {eta["tot"]:+.10f} (scalars {eta["s"]:+.6f}, vectors {eta["v"]:+.6f}, ghosts {eta["gh"]:+.6f}); '
            f'|eta - eta(Landau)| = {abs(eta["tot"] - base):.1e}')
    if qname.startswith('window'):
        D = one_loop(0.0, quart, 0.0); E_ = one_loop(0.25, quart, 0.0)
        zD = int(np.sum(np.abs(D['es']) < 1e-9*np.max(np.abs(D['es'])))); zE = int(np.sum(np.abs(E_['es']) < 1e-9*np.max(np.abs(E_['es']))))
        nD = int(np.sum(D['ev'] > 1e-12)); nE = int(np.sum(E_['ev'] > 1e-12))
        say(f'(b) Landau-gauge H zero modes: D5 {zD}, E {zE}; massive vectors D5 {nD}, E {nE}; pseudo-Goldstones D5 {zD - nD}, E {zE - nE}')
        # pseudo-Goldstones in R_xi (xi = 3): zero modes remaining
        D3 = one_loop(0.0, quart, 3.0); E3 = one_loop(0.25, quart, 3.0)
        say(f'    xi = 3: remaining zero modes D5 {int(np.sum(np.abs(D3["es"]) < 1e-9*np.max(np.abs(D3["es"]))))}, '
            f'E {int(np.sum(np.abs(E3["es"]) < 1e-9*np.max(np.abs(E3["es"]))))}')
        say(f'    H-sector spectra (Landau) equal at D5 and E: max dev {np.max(np.abs(np.sort(D["es"]) - np.sort(E_["es"])))/np.max(np.abs(D["es"])):.1e}')

# ---------------- (c) declared adjoint VEVs ----------------
def adj_mass2(H):
    """(1/4) Re tr([d_X G0]^dag [d_Y G0]) / w^2 with G0 the traceless part of G = H H^dag / w^2 (same prefactor as H's)"""
    G = H @ H.conj().T/(w*w); G0 = G - np.trace(G)/8*np.eye(8)
    dG = [1j*(X@G0 - G0@X) for X in GENS]
    return np.array([[0.25*ip(dG[i], dG[j]) for j in range(18)] for i in range(18)])*w*w
def eta_vec_eps(eps2):
    out = {}
    for d in (0.0, 0.25):
        H = rank_one(d, w)
        M = vector_mass2(H, b, (g, g, g)) + eps2*adj_mass2(H)
        ev = np.linalg.eigvalsh(M); out[d] = 3*cw(ev, mu2, 5/6)/(64*PI2)
    return 4*(out[0.25] - out[0.0])/w**4
mXD = np.linalg.eigvalsh(adj_mass2(rank_one(0.0, w)))/w**2; mXE = np.linalg.eigvalsh(adj_mass2(rank_one(0.25, w)))/w**2
say(f'(c) adjoint-VEV vector masses (per eps^2, units w^2): D5 tr {mXD.sum():.4f}, tr^2 {np.sum(mXD**2):.4f}, massive {int(np.sum(mXD > 1e-12))}; '
    f'E tr {mXE.sum():.4f}, tr^2 {np.sum(mXE**2):.4f}, massive {int(np.sum(mXE > 1e-12))}')
for e2 in (0.0, 0.01, 0.03, 0.1, 0.3, 1.0):
    say(f'    eps^2 = {e2:5.2f}: eta_vec(Lambda, M_N) = {eta_vec_eps(e2):+.5f}')

# ---------------- (d) O(w^2/Lambda^2) kinetic dressing ----------------
def eta_vec_K(k):
    out = {}
    for d in (0.0, 0.25):
        H = rank_one(d, w); G = H @ H.conj().T
        K = np.eye(8) - k*G                      # Lambda = 1
        dH = [act(X, H) for X in GENS]
        M = np.array([[2*b*g2*float(np.real(np.trace(dH[i].conj().T @ K @ dH[j]))) for j in range(18)] for i in range(18)])
        ev = np.linalg.eigvalsh(0.5*(M + M.T)); out[d] = 3*cw(ev, mu2, 5/6)/(64*PI2)
    return 4*(out[0.25] - out[0.0])/w**4
e0 = eta_vec_K(0.0)
for k in (-1.0, -0.5, 0.5, 1.0):
    ek = eta_vec_K(k)
    say(f'(d) K = 1 - k G/Lambda^2, k = {k:+.1f}: eta_vec(Lambda, M_N) = {ek:+.5f} ({100*(ek/e0 - 1):+.2f}% vs a4)')
print('DONE')
