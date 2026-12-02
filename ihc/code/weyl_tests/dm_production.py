"""
D2  Gravitational + inflaton-induced production of the Weyl vector, mode by mode, on the paper-3 background.

Background (M_P = 1): canonical inflaton phi, U = U0 (1 - 6 eta sinh^2(phi/sqrt6))^2, Phi = sqrt6 sinh(phi/sqrt6).
Weyl-vector mass (canonical omega_c): m(t)^2 = q^2 (3/2 + Phi(t)^2/4).  It follows Phi(t) through inflation and the
oscillations, so this one calculation contains gravitational production (through a(t)) AND production by the
oscillating inflaton (the q^2 Phi^2 omega^2 / 8 coupling, i.e. phi phi -> omega omega and its harmonics).

Polarisations (conformal time tau, chi_k'' + W_k^2 chi_k = 0):
  transverse (x2):  W^2 = k^2 + a^2 m^2                                   (exact: the gradient current does not
                                                                            touch transverse modes)
  longitudinal (x1): W^2 = k^2 + a^2 m^2 - z''/z,  z = a m / sqrt(k^2 + a^2 m^2)
                    (Proca longitudinal mode; its O(1) mixing with delta-Phi through omega.d(Phi^2) is NOT
                     included -> treat L as an estimate, T as exact)
Modes start relativistic and sub-horizon (k > 20 a m, k > 200 a H) in the adiabatic vacuum and are evolved through
~40 inflaton oscillations; |beta_k|^2 from the adiabatic invariant at the end (averaged over the last oscillation).

Abundance: rho_omega/rho_phi is frozen during the matter-like reheating phase, so
  Omega h^2 = 2.744e8 GeV^-1 * (3/4) T_rh * rho_omega/rho_phi,   T_rh = 5.06e9 GeV  (derived, Prop. 6).
"""
import numpy as np, json, sys, time
from scipy.integrate import solve_ivp
from multiprocessing import get_context

import os
RTOL = float(os.environ.get('RTOL', '1e-11'))
U0, ETA = 1.30e-10, float(os.environ.get('ETA', '1e-4'))
S6 = np.sqrt(6)
MP_GEV, TRH = 2.435e18, 5.06e9

def U(p):   return U0*(1 - 6*ETA*np.sinh(p/S6)**2)**2
def dU(p):  return U0*2*(1 - 6*ETA*np.sinh(p/S6)**2)*(-12*ETA*np.sinh(p/S6)*np.cosh(p/S6)/S6)

# ---------- background: find phi at N_start e-folds before the end (slow roll), then integrate exactly
from scipy.optimize import brentq
from scipy.integrate import quad
pv = S6*np.arcsinh(1/np.sqrt(6*ETA))
eps_sr = lambda p: 0.5*(dU(p)/U(p))**2
p_end_sr = brentq(lambda p: eps_sr(p) - 1, 0.5, pv - 1e-6)
def phi_N(N): return brentq(lambda p0: quad(lambda p: -U(p)/dU(p), p0, p_end_sr, limit=500)[0] - N, 1e-3, p_end_sr - 1e-6)

N_START = 6.5
p0 = phi_N(N_START + 0.3)
H0 = np.sqrt(U(p0)/3); v0 = -dU(p0)/(3*H0)

def bg_rhs(t, y):
    p, v, lna = y
    H = np.sqrt((0.5*v*v + U(p))/3)
    return [v, -3*H*v - dU(p), H]

# end of inflation (eps_H = 1) and the background to t_final
def end_evt(t, y):
    p, v, lna = y; H2 = (0.5*v*v + U(p))/3
    return 0.5*v*v/H2 - 1.0
end_evt.terminal = True; end_evt.direction = 1
sol = solve_ivp(bg_rhs, [0, 5e7], [p0, v0, 0.0], events=end_evt, rtol=1e-11, atol=1e-14, method='DOP853')
t_end = sol.t_events[0][0]; lna_end = sol.y_events[0][0][2]; p_end = sol.y_events[0][0][0]
m_phi = np.sqrt((dU(pv + 1e-4) - dU(pv - 1e-4))/2e-4)          # inflaton mass at the vacuum
T_OSC = 2*np.pi/m_phi
N_OSC = int(os.environ.get('NOSC', '40'))
t_final = t_end + N_OSC*T_OSC

def mass_parts(p, v, q):
    """m, d ln m/dt, d^2 ln m/dt^2 along the background (analytic chain rule)."""
    sh, ch = np.sinh(p/S6), np.cosh(p/S6)
    Phi = S6*sh; Phid = ch*v
    a_ = -3*np.sqrt((0.5*v*v + U(p))/3)*v - dU(p)                # phi-ddot
    Phidd = ch*a_ + sh*v*v/S6
    s = 1.5 + Phi**2/4; sd = Phi*Phid/2; sdd = (Phid**2 + Phi*Phidd)/2
    m = q*np.sqrt(s)
    return m, sd/(2*s), sdd/(2*s) - sd**2/(2*s*s)

def run(q, ks, pol):
    """Integrate background + all modes jointly in cosmic time. ks: comoving k in units of a_end * m_end."""
    # m at the end of inflation (for the k grid)
    m_e, _, _ = mass_parts(p_end, sol.y_events[0][0][1], q)
    a_e = np.exp(lna_end)
    K = np.asarray(ks)*a_e*m_e
    nk = len(K)
    def W2(t, p, v, lna):
        a = np.exp(lna); H = np.sqrt((0.5*v*v + U(p))/3); Hd = -0.5*v*v
        m, Lm1, Lm2 = mass_parts(p, v, q)
        base = K**2 + (a*m)**2
        if pol == 'T':
            return base, a
        # longitudinal: z''/z with z = a m / sqrt(k^2 + a^2 m^2);  g = ln z
        e2L = (a*m)**2
        Ld = H + Lm1; Ldd = Hd + Lm2
        f = K**2/(K**2 + e2L)
        gd = Ld*f
        gdd = Ldd*f - Ld*K**2*2*e2L*Ld/(K**2 + e2L)**2
        zz = a*a*(gd**2 + H*gd + gdd)          # (g')^2 + g'' with ' = a d/dt
        return base - zz, a
    # start: when all modes are relativistic & sub-horizon. Use the background from t=0 (N_START+0.3 before end)
    p, v, lna = p0, v0, 0.0
    W2_0, a0 = W2(0, p, v, lna)
    a0 = 1.0
    W0 = np.sqrt(W2_0)
    chk = np.min(K/(a0*mass_parts(p, v, q)[0])), np.min(K/(a0*np.sqrt((0.5*v*v + U(p))/3)))
    # adiabatic initial condition: chi = e^{-i Theta}/sqrt(2W), chi' = -i W chi  (+ small W'/W term ignored: start deep UV)
    chi = 1/np.sqrt(2*W0) + 0j
    chid_tau = -1j*W0*chi
    y0 = np.concatenate([[p, v, lna], chi.real, chi.imag, (chid_tau/a0).real, (chid_tau/a0).imag])
    def rhs(t, y):
        p, v, lna = y[0], y[1], y[2]
        H = np.sqrt((0.5*v*v + U(p))/3)
        xr, xi_, yr, yi = y[3:3+nk], y[3+nk:3+2*nk], y[3+2*nk:3+3*nk], y[3+3*nk:]
        w2, a = W2(t, p, v, lna)
        f = w2/a**2
        return np.concatenate([[v, -3*H*v - dU(p), H], yr, yi, -H*yr - f*xr, -H*yi - f*xi_])
    # record |beta|^2 over the last oscillation
    t_rec = np.linspace(t_final - T_OSC, t_final, 201)
    s2 = solve_ivp(rhs, [0, t_final], y0, method='DOP853', rtol=RTOL, atol=1e-16*RTOL/1e-11, t_eval=t_rec)
    # first-order adiabatic estimator: |beta|^2 = |chi' + (i W + W'/2W) chi|^2 / (2W), W' = dW/dtau = a dW/dt
    Ws, chis, chids, As = [], [], [], []
    for j in range(len(s2.t)):
        y = s2.y[:, j]; p, v, lna = y[0], y[1], y[2]
        w2, a = W2(s2.t[j], p, v, lna)
        Ws.append(np.sqrt(w2)); As.append(a)
        chis.append(y[3:3+nk] + 1j*y[3+nk:3+2*nk]); chids.append((y[3+2*nk:3+3*nk] + 1j*y[3+3*nk:])*a)
    Ws, As = np.array(Ws), np.array(As)
    Wdot = np.gradient(Ws, s2.t, axis=0, edge_order=2)
    Wp = As[:, None]*Wdot
    betas = [np.abs(chids[j] + (1j*Ws[j] + Wp[j]/(2*Ws[j]))*chis[j])**2/(2*Ws[j]) for j in range(len(s2.t))]
    betas0 = [(np.abs(chids[j])**2 + Ws[j]**2*np.abs(chis[j])**2)/(2*Ws[j]) - 0.5 for j in range(len(s2.t))]
    b2 = np.mean(betas[5:-5], axis=0); b2_0 = np.mean(betas0, axis=0)
    yF = s2.y[:, -1]; aF = np.exp(yF[2]); rho_phi = 0.5*yF[1]**2 + U(yF[0])
    m_vac = q*np.sqrt(1.5 + 1/(4*ETA))
    lnK = np.log(K)
    floor = np.median(b2[-6:])                     # residual 'virtual' floor from the decaying mass modulation (flat in k)
    b2p = np.clip(b2 - floor, 0, None)
    n_com = np.trapezoid(K**3*b2p/(2*np.pi**2), lnK)      # comoving number density per polarisation
    rho_ratio = m_vac*n_com/aF**3/rho_phi
    return dict(q=q, pol=pol, ks=list(ks), floor=float(floor), b2=list(b2), b2_zeroth=list(b2_0), rho_ratio=rho_ratio, start_check=[float(c) for c in chk],
                m_infl_over_H=float(mass_parts(p0, v0, q)[0]/H0), m_vac_GeV=float(m_vac*MP_GEV),
                m_vac_over_mphi=float(m_vac/m_phi))

def job(args):
    q, pol = args
    ks = np.logspace(-2.5, np.log10(3), 30)
    t0 = time.time(); r = run(q, ks, pol); r['secs'] = time.time() - t0
    return r

if __name__ == '__main__':
    qs = [float(x) for x in sys.argv[1:]] or [1e-6]
    print(f"background: N_start = {N_START+0.3}, H_infl = {H0*MP_GEV:.2e} GeV, m_phi = {m_phi*MP_GEV:.2e} GeV, "
          f"H_end = {np.sqrt((0.5*sol.y_events[0][0][1]**2 + U(p_end))/3)*MP_GEV:.2e} GeV, {N_OSC} oscillations")
    jobs = [(q, pol) for q in qs for pol in ('T', 'L')]
    with get_context('fork').Pool(2) as pool:
        res = pool.map(job, jobs)
    out = []
    for r in res:
        fac = 2 if r['pol'] == 'T' else 1
        Oh2 = 2.744e8*0.75*TRH*fac*r['rho_ratio']
        r['Omega_h2'] = Oh2; out.append(r)
        print(f"q = {r['q']:.2e} {r['pol']} floor {r['floor']:.0e}: m_vac = {r['m_vac_GeV']:.2e} GeV (= {r['m_vac_over_mphi']:.2f} m_phi), "
              f"m_infl/H = {r['m_infl_over_H']:.2f}; start k/am >= {r['start_check'][0]:.0f}, k/aH >= {r['start_check'][1]:.0f}; "
              f"max|b|^2 = {max(r['b2']):.2e}; Omega h^2 = {Oh2:.3e}  ({r['secs']:.0f} s)")
    fn = 'dm_production_' + '_'.join(f'{q:.0e}' for q in qs) + '.json'
    json.dump(out, open(fn, 'w'), indent=1)
