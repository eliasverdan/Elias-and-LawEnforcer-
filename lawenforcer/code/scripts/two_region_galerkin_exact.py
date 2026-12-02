"""two_region_galerkin_exact.py -- closed forms derived for the report, checked against the Jost/Talbot engine.

(1) P_b (custodial bidoublet outside), variant O2, ANY M, and M = infinity (heat kernel):
      W(H) - W(0) = sum_j phi(t sigma_j^2),   phi(m) = e^{-m/2} I_0(m/2) - e^{-m},   sigma_j = Takagi (singular) values of H.
    Derivation: U(8)_diag reduces to 2-dim blocks (L_+-, R_+-) with D_in = diag(0, +-sigma), D_out = M tau_x;
    det(K1 + K2 +- dD) = (sqrt(M^2+s) + sqrt s)(sqrt s + q -+ sigma), q = (sigma^2 + s)^(1/2)  (factorises: M drops out);
    summing blocks and sectors, Delta Tr (H+s)^-1 (sigma-part) = 1/(sqrt(s) q) - 1/q^2, whose inverse Laplace transform is
    e^{-sigma^2 t/2} I_0(sigma^2 t/2) - e^{-sigma^2 t}.   Smooth step: apply sum_p c_p t^p (-d/dtau)^p at tau = a t.
(2) P_a, M = infinity, real symmetric H with eigenvalues h_j (sign relative to the outside unit):
      W(H) - W(0) = sum_j g(h_j),   g(h) = erfc(h sqrt t) - e^{-t h^2}   (h > 0 aligned: no bound state; h < 0: Jackiw-Rebbi).
Agent tag galerkin.  Run with python -B.  Log: results/two_region_galerkin_exact_runN_output.txt
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
import mpmath as mp
from math import erfc
from two_region_galerkin_engine import *

TS = (0.3, 1.0, 3.0)
mp.mp.dps = 40

def psi_tau(sig2, tau):
    u = mp.mpf(sig2)/2
    return mp.e**(-u*tau)*mp.besseli(0, u*tau) - mp.e**(-2*u*tau)

def phi_cut(sig, t, cut):
    """closed form for the P_b O2 single-value function under cutoff `cut` (F3 = e^{-a m} sum c_p m^p)"""
    a = cut.a
    tau0 = mp.mpf(a)*t
    val = mp.mpf(0)
    for p, c in enumerate(cut.c3):
        if p == 0:
            d = psi_tau(sig*sig, tau0)
        else:
            d = mp.diff(lambda tau: psi_tau(sig*sig, tau), tau0, p)
        val += mp.mpf(c)*(mp.mpf(t)**p)*((-1)**p)*d
    return float(val)

def W_pb(H, M, var, t_list, cut):
    Din = DE(np.zeros((2, 2)), H)
    if var == 'inf':
        r = jost_trace(Din, None, t_list, cutoffs=(cut,), N=48, Minf_sign=sgn_matrix(P_b()))
    else:
        Dout = M*P_b() if var == 'O2' else Din + M*P_b()
        r = jost_trace(Din, Dout, t_list, cutoffs=(cut,), N=48)
    return np.array([r[(cut.name, t)] for t in t_list])

if __name__ == '__main__':
    rng = np.random.default_rng(42)
    print('(1) P_b single-value closed form phi(m) = e^{-m/2} I_0(m/2) - e^{-m}  (heat), smooth step by the heat-kernel representation')
    for cut in (HEAT, SSTEP):
        for sig in (0.25, 0.5, 1.0, 1.7):
            H = np.zeros((8, 8), complex); H[6, 6] = sig
            cf = [phi_cut(sig, t, cut) for t in TS]
            for var, M in (('O2', 3.0), ('O2', 10.0), ('O2', 30.0), ('inf', None), ('O1', 10.0)):
                num = W_pb(H, M, var, TS, cut) - W_pb(0*H, M, var, TS, cut)
                print(f'  {cut.name[:11]:11s} sigma={sig:4.2f} {var:3s} M={str(M):5s}: engine {np.round(num, 10)}  closed form {np.round(cf, 10)}  |diff| {np.abs(num - np.array(cf)).max():.1e}')
    print('\n    separability for random complex symmetric H (Tr HH^dag = 1): W(H) - W(0) vs sum_j phi(t sigma_j^2), O2 M = 10 and M = inf')
    for k in range(3):
        H = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); H = normH(H + H.T)
        sv = np.linalg.svd(H, compute_uv=False)
        for cut in (HEAT, SSTEP):
            cf = np.array([sum(phi_cut(s_, t, cut) for s_ in sv) for t in TS])
            for var, M in (('O2', 10.0), ('inf', None)):
                num = W_pb(H, M, var, TS, cut) - W_pb(0*H, M, var, TS, cut)
                print(f'  random H {k+1} {cut.name[:11]:11s} {var:3s}: engine {np.round(num, 10)}  sum phi {np.round(cf, 10)}  |diff| {np.abs(num - cf).max():.1e}')
    print('\n    shape of phi (heat): phi(m) = m/2 - 5 m^2/16 + O(m^3) (concave near 0), maximum at m* then phi ~ (pi m)^(-1/2) (convex tail)')
    ms = np.linspace(0.01, 12, 1200)
    ph = np.array([float(mp.e**(-m/2)*mp.besseli(0, m/2) - mp.e**(-m)) for m in ms])
    im = np.argmax(ph)
    d2 = np.gradient(np.gradient(ph, ms), ms)
    infl = ms[np.where(np.diff(np.sign(d2)))[0]]
    print(f'    m* = {ms[im]:.3f}, phi(m*) = {ph[im]:.5f}; inflection points (m) = {np.round(infl, 3)}')
    # subadditivity check phi(a+b) <= phi(a) + phi(b) on a grid (=> rank one minimises at fixed norm)
    worst = -1e9
    for a_ in np.linspace(0.0, 10, 201):
        for b_ in np.linspace(0.0, 10, 201):
            fa = float(mp.e**(-a_/2)*mp.besseli(0, a_/2) - mp.e**(-a_)); fb = float(mp.e**(-b_/2)*mp.besseli(0, b_/2) - mp.e**(-b_))
            fab = float(mp.e**(-(a_+b_)/2)*mp.besseli(0, (a_+b_)/2) - mp.e**(-(a_+b_)))
            worst = max(worst, fab - fa - fb)
    print(f'    max over a,b in [0,10] of phi(a+b) - phi(a) - phi(b) = {worst:.2e}  (<= 0: subadditive => rank one is the fixed-norm minimum of sum_j phi)')

    print('\n(2) P_a, M = infinity, real symmetric H: W(H) - W(0) = sum_j g(h_j), g(h) = erfc(h sqrt t) - e^{-t h^2}  (heat)')
    for k in range(3):
        A = rng.normal(size=(8, 8)); A = A + A.T; A = A/np.linalg.norm(A)
        h = np.linalg.eigvalsh(A)
        Din = DE(np.zeros((2, 2)), A.astype(complex))
        r = jost_trace(Din, None, TS, cutoffs=(HEAT,), N=48, Minf_sign=sgn_matrix(P_a()))
        num = np.array([r[(HEAT.name, t)] for t in TS])
        cf = np.array([sum(erfc(x*np.sqrt(t)) - np.exp(-t*x*x) for x in h) for t in TS])
        print(f'  real H {k+1}: eigenvalues {np.round(h, 3)}  engine {np.round(num, 10)}  sum g {np.round(cf, 10)}  |diff| {np.abs(num - cf).max():.1e}')
    print('  => at fixed sum h_j^2 = 1 the real-aligned minimum is the full-rank H = 1_8/sqrt8 (all h_j = 8^-1/2):')
    for t in TS:
        g = lambda x: erfc(x*np.sqrt(t)) - np.exp(-t*x*x)
        print(f'    t={t}: rank one g(1) = {g(1.0):+.6f};  k equal eigenvalues k g(k^-1/2): ' + ', '.join(f'k={k}: {k*g(k**-0.5):+.6f}' for k in range(1, 9)))
