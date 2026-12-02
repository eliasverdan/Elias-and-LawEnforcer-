"""Referee r3b: what the one-step leading log leaves out, on R's D5 and C4 rays (independent code, r0_indep only).

1. Field-normalisation ambiguity of one RG step: Q_X(t) with the legs (renormalised fields, the record's engine
   default) vs without (mu0-normalised fields, Q_0 + t beta_noleg/16pi^2).  Both are O(t) truncations of the same
   resummed flow (the legs are a field rescaling), so their difference is an O(t^2) truncation error.
2. NLL on the D5 ray: V_NLL = V_LL(t) + V_1(mu = w), with V_1's H-loop masses from the LL potential
   (Hess V_LL = m0^2 (u10 P10 + u6 P6) + r^2 K_LL, K_LL = K_0 + t Hess[(1/2) STr4 + legs]/16pi^2 by the RG identity,
   Hessian by finite differences of a quartic polynomial) and the vector, fermion and bidoublet loops at mu = w with
   the matching-scale couplings.  m0^2 is re-tuned so D5 stays stationary at r_w; the radial curvature decides whether
   D5 is a vacuum.  Variant T: the H-loop masses from the tree potential (then V_LL + V_1(w) equals the fixed order up
   to the field rescaling and O(t^2), by the identity).
3. NLL lower edge: V at the C4 critical point (minimised along its ray) against V_D5, same potential.
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import r0_indep as I  # noqa: E402
from scipy.optimize import brentq, minimize_scalar  # noqa: E402

T0 = time.time()
c = I.cfg('R')
r_w, t, w2, a = c['r_w'], c['t'], c['w']**2, c['a']
g2 = I.GSQ
GAM10, GAM6 = I.YM2/2 - 3*g2*6.5, I.YM2/2 - 3*g2*2.5
OUT = {}


def swap_colour(H):
    Hm = H.reshape(4, 2, 4, 2)
    return Hm.transpose(2, 1, 0, 3).reshape(8, 8)


def P6H(H):
    return (H - swap_colour(H))/2


P6 = np.array([I.q_of(P6H(I.EB[A])) for A in range(72)]).T      # matrix of the 6-projector in the own basis
P10 = np.eye(72) - P6
assert np.allclose(P6 @ P6, P6) and abs(np.trace(P6) - 12) < 1e-9


def F_quartic(q, kap, legs=True):
    """(1/2) STr4(q) + legs term, a quartic polynomial in q (the RG identity's one-loop beta of the quartic)."""
    H = I.H_of(q)
    T, S, G = I.TS(H)
    HS, HT2 = I.hess_quartic_parts(H)
    K = ((1 - kap)*HS + kap*HT2/8)/I.B
    Bc = sum(G[2*cc:2*cc + 2, 2*cc:2*cc + 2] for cc in range(4))/(2*I.B)
    X = np.array([Tg @ H + H @ Tg.T for Tg in I.GEN]).reshape(18, 64)
    M2 = 2*g2*np.real(np.conj(X) @ X.T)
    s4 = np.sum(K*K) + 4*np.real(np.trace(Bc @ Bc)) + 3*np.sum(M2*M2) - 2*I.YM2**2*S
    out = 0.5*s4
    if legs:
        Xg = GAM10*(H - P6H(H)) + GAM6*P6H(H)
        out += (4*(1 - kap)*np.real(np.trace(G @ Xg @ H.conj().T)) + (kap/2)*T*np.real(np.trace(Xg @ H.conj().T)))/I.B
    return float(out)


def fd_hess(f, q0, h=2e-3):
    n = len(q0)
    M = np.zeros((n, n))
    f0 = f(q0)
    E = np.eye(n)*h
    fp = np.array([f(q0 + E[i]) for i in range(n)])
    fm = np.array([f(q0 - E[i]) for i in range(n)])
    for i in range(n):
        M[i, i] = (fp[i] - 2*f0 + fm[i])/h**2
        for j in range(i):
            M[i, j] = M[j, i] = (f(q0 + E[i] + E[j]) - f(q0 + E[i] - E[j]) - f(q0 - E[i] + E[j]) + f(q0 - E[i] - E[j]))/(4*h*h)
    return M


def K0(X, kap):
    HS, HT2 = I.hess_quartic_parts(X)
    return ((1 - kap)*HS + kap*HT2/8)/I.B


# --- K_LL at unit-T D5 and C4: Hess F is quadratic in kappa -> three finite-difference Hessians per direction
KAPS3 = (1.00, 1.05, 1.10)
HF = {}
for name, X in (('D5', I.D5), ('C4', I.C4)):
    q0 = I.q_of(X)
    mats = [fd_hess(lambda q: F_quartic(q, k_), q0) for k_ in KAPS3]
    HF[name] = mats
    print(f'Hess F at {name} for kappa in {KAPS3} ({round(time.time() - T0)} s)', flush=True)


def hessF(name, kap):
    (k0, k1, k2), (A0, A1, A2) = KAPS3, HF[name]
    L0 = (kap - k1)*(kap - k2)/((k0 - k1)*(k0 - k2))
    L1 = (kap - k0)*(kap - k2)/((k1 - k0)*(k1 - k2))
    L2 = (kap - k0)*(kap - k1)/((k2 - k0)*(k2 - k1))
    return L0*A0 + L1*A1 + L2*A2


# check: q.HessF.q = 12 F(q) (Euler, quartic) at D5 for kappa = 1.07
q5 = I.q_of(I.D5)
chk = abs(q5 @ hessF('D5', 1.07) @ q5 - 12*F_quartic(q5, 1.07))/abs(12*F_quartic(q5, 1.07))
print(f'Euler check q.HessF.q = 12 F at D5, kappa 1.07: rel {chk:.1e}', flush=True)
OUT['euler_check'] = chk


def u_factors(kap, phi_mass_convention=True):
    spD = I.ray_spectrum(I.D5, kap)
    S6 = np.zeros((8, 8), complex); S6[0, 3] = S6[3, 0] = 1; S6[1, 2] = S6[2, 1] = -1
    spS = I.ray_spectrum(I.unitT(S6), kap)
    ph = float(np.sum(spD['mu'])) if phi_mass_convention else 0.0
    return (1 + t*(np.sum(spD['k']) + 2*GAM10 + ph)/I.P16, 1 + t*(np.sum(spS['k']) + 2*GAM6 + ph)/I.P16)


def Qtree(X, kap):
    T, S, _ = I.TS(X)
    return ((1 - kap)*S + kap*T*T/8)/I.B


def Q_LL(X, kap, legs=True):
    qX = I.q_of(X)
    return Qtree(X, kap) + t*F_quartic(qX, kap, legs)/I.P16


# 1. field-normalisation ambiguity of the one step
up_with = brentq(lambda k: Q_LL(I.D5, k, True), 1.0, 1.15, xtol=1e-12)
up_without = brentq(lambda k: Q_LL(I.D5, k, False), 1.0, 1.15, xtol=1e-12)
lo_with = brentq(lambda k: Q_LL(I.D5, k, True) - Q_LL(I.C4, k, True), 0.95, 1.1, xtol=1e-12)
lo_without = brentq(lambda k: Q_LL(I.D5, k, False) - Q_LL(I.C4, k, False), 0.95, 1.1, xtol=1e-12)
print(f'1. one-step LL edges, renormalised fields (as run): [{lo_with:.5f}, {up_with:.5f}]; mu0-normalised fields: '
      f'[{lo_without:.5f}, {up_without:.5f}];  Q_D5(1.07) = {Q_LL(I.D5, 1.07, True):+.5f} vs {Q_LL(I.D5, 1.07, False):+.5f}', flush=True)
OUT['one_step_edges'] = dict(renormalised=[lo_with, up_with], mu0_normalised=[lo_without, up_without],
                             Q_D5_107=[Q_LL(I.D5, 1.07, True), Q_LL(I.D5, 1.07, False)])


# 2. NLL on the D5 ray
def hloop_derivs(A, K, r, mu2):
    """V, dV/dr, d2V/dr2 of sum fs(eig(A + r^2 K)) (Daleckii-Krein; exact)."""
    x, U = np.linalg.eigh(A + r*r*K)
    D = U.T @ (2*r*K) @ U
    D2 = U.T @ (2*K) @ U
    f1 = I.d1(x, mu2, 1.5, 1.0)
    f2 = I.d2(x, mu2, 1.5, 1.0)
    dx = x[:, None] - x[None, :]
    with np.errstate(divide='ignore', invalid='ignore'):
        Dl = (f1[:, None] - f1[None, :])/dx
    close = np.abs(dx) < 1e-10*max(1e-30, np.max(np.abs(x)))
    Dl[close] = ((f2[:, None] + f2[None, :])/2)[close]
    V = float(np.sum(I.fs(x, mu2)))
    return V, float(np.sum(f1*np.diag(D))), float(np.sum(Dl*D*D) + np.sum(f1*np.diag(D2))), x


def nll_d5(kap, variant='LL', phi_conv=True, mu2=w2, selfconsistent=True):
    """Tune m0^2 at r_w on the D5 ray of V_LL + V_1(mu); returns m0^2, V, d2 and the spectrum min."""
    spD = I.ray_spectrum(I.D5, kap)
    u10, u6 = u_factors(kap, phi_conv)
    QL = Q_LL(I.D5, kap)
    if variant == 'LL':
        K = K0(I.D5, kap) + t*hessF('D5', kap)/I.P16
        Mu = u10*P10 + u6*P6
    else:                        # 'T': tree masses in V_1
        K = K0(I.D5, kap)
        Mu = np.eye(72)
    other = ('vec', 'ferm', 'phi')
    po = I.ray_pieces(spD, r_w, 0.0, c, mu2=mu2, which=other)
    Fo = sum(po[k][1] for k in other)
    Do = sum(po[k][2] for k in other)
    Vo = sum(po[k][0] for k in other)

    def total(m):
        Vh, d1h, d2h, x = hloop_derivs(m*Mu, K, r_w, mu2)
        V = u10*m*r_w**2 + QL*r_w**4 + Vh + Vo
        d1 = 2*u10*m*r_w + 4*QL*r_w**3 + d1h + Fo
        d2 = 2*u10*m + 12*QL*r_w**2 + d2h + Do
        return V, d1, d2, x
    m_LL = -2*QL*r_w**2/u10
    if selfconsistent:
        D = max(abs(m_LL), 1e-3)
        lo, hi = m_LL - D, m_LL + D
        k = 0
        while total(lo)[1]*total(hi)[1] > 0 and k < 40:
            D *= 2; lo, hi = m_LL - D, m_LL + D; k += 1
        m = brentq(lambda m_: total(m_)[1], lo, hi, xtol=1e-16, rtol=1e-14)
        V, d1, d2, x = total(m)
    else:                         # first order: loops evaluated at the LL-tuned mass
        _, d1L, d2L, xL = hloop_derivs(m_LL*Mu, K, r_w, mu2)
        dm = -(d1L + Fo)/(2*u10*r_w)
        m = m_LL + dm
        V = None
        d2 = 2*u10*m + 12*QL*r_w**2 + d2L + Do
        x = xL
    return dict(kappa=kap, m0sq=m, m_LL=m_LL, d2=d2, d2_LL=8*QL*r_w**2, V=V, xmin=float(np.min(x)), u10=u10, u6=u6, Q_LL=QL)


rows = []
for kap in (1.01, 1.02, 1.03, 1.04, 1.05, 1.06, 1.07, 1.075):
    rL = nll_d5(kap, 'LL')
    rL1 = nll_d5(kap, 'LL', selfconsistent=False)
    rLa = nll_d5(kap, 'LL', phi_conv=False)
    rT = nll_d5(kap, 'T', phi_conv=False)
    rows.append(dict(LL_selfconsistent=rL, LL_first_order=rL1, LL_a0=rLa, tree_masses=rT))
    print(f"2. k={kap}: LL tree curvature {rL['d2_LL']:+.3e} | NLL (LL masses, self-consistent) d2 {rL['d2']:+.3e} "
          f"(m0^2 {rL['m_LL']:+.3e} -> {rL['m0sq']:+.3e}, min H mass^2 {rL['xmin']:+.2e}); first-order {rL1['d2']:+.3e}; "
          f"bidoublet mass a = 0 {rLa['d2']:+.3e}; tree masses {rT['d2']:+.3e}  ({round(time.time() - T0)} s)", flush=True)
OUT['nll_d5'] = rows


def edge_from(rows_, key):
    ks = [r_['LL_selfconsistent']['kappa'] for r_ in rows_]
    ds = [r_[key]['d2'] for r_ in rows_]
    for i in range(len(ks) - 1):
        if ds[i] > 0 >= ds[i + 1]:
            return ks[i] + (ks[i + 1] - ks[i])*ds[i]/(ds[i] - ds[i + 1])
    return None


for key in ('LL_selfconsistent', 'LL_first_order', 'LL_a0', 'tree_masses'):
    print(f'   NLL D5-vacuum upper edge ({key}): {edge_from(rows, key)}', flush=True)
    OUT[f'nll_upper_edge|{key}'] = edge_from(rows, key)


# 3. NLL lower edge: C4 critical point vs D5 (same potential, self-consistent m0^2 from D5)
def nll_c4_vs_d5(kap):
    rD = nll_d5(kap, 'LL')
    m = rD['m0sq']
    u10 = rD['u10']
    spC = I.ray_spectrum(I.C4, kap)
    QC = Q_LL(I.C4, kap)
    KC = K0(I.C4, kap) + t*hessF('C4', kap)/I.P16
    Mu = rD['u10']*P10 + rD['u6']*P6
    other = ('vec', 'ferm', 'phi')

    def Vc(rr):
        po = I.ray_pieces(spC, rr, 0.0, c, mu2=w2, which=other)
        Vh = hloop_derivs(m*Mu, KC, rr, w2)[0]
        return u10*m*rr*rr + QC*rr**4 + Vh + sum(po[k][0] for k in other)
    res = minimize_scalar(Vc, bounds=(0.2*r_w, 3*r_w), method='bounded', options=dict(xatol=1e-12))
    return dict(kappa=kap, V_D5=rD['V'], V_C4=float(res.fun), r_C4=float(res.x)/r_w, D5_d2=rD['d2'])


low_rows = []
for kap in (1.005, 1.01, 1.015, 1.02, 1.025, 1.03):
    z = nll_c4_vs_d5(kap)
    low_rows.append(z)
    print(f"3. k={kap}: NLL V_D5 {z['V_D5']:+.5e} (d2 {z['D5_d2']:+.2e}), V_C4 {z['V_C4']:+.5e} at r = {z['r_C4']:.3f} r_w -> "
          f"{'D5 lower' if z['V_D5'] < z['V_C4'] else 'C4 lower'}", flush=True)
OUT['nll_c4'] = low_rows
(HERE/'r3b_nll_d5_ray_run1.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
print(f'done ({round(time.time() - T0)} s)', flush=True)
