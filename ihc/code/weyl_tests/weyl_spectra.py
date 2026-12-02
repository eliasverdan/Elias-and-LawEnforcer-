"""Exact Mukhanov-Sasaki spectra for the Weyl version: U = U0 (1 - 6 eta sinh^2(phi/sqrt6))^2 (M_P = 1),
phi canonical, rolling from the hilltop phi = 0 to the vacuum. Uses the background/MS solver of
branch_b_inflation_test.py (the same code that produced paper 3's Table 1)."""
import os
import numpy as np
from scipy.interpolate import CubicSpline
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'twisted_inflaton_tests', 'branch_b_inflation_test.py')).read().split('# ----')[0])
def model(eta, U0=1.0):
    xv = np.sqrt(6)*np.arcsinh(1/np.sqrt(6*eta))
    chi = np.linspace(0, xv, 400001)
    U = U0*(1 - 6*eta*np.sinh(chi/np.sqrt(6))**2)**2
    Uc = CubicSpline(chi, U)
    return dict(chi=chi, Uc=Uc, dUc=Uc.derivative(), d2Uc=Uc.derivative(2))
rows = []
print(f"{'eta':>8}{'N*':>5}{'n_s':>9}{'r':>11}{'alpha_s':>12}{'P_R/U0':>10}")
for eta in (1e-4, 1e-3, 3e-3):
    m = model(eta)
    Ns = [49, 50, 51, 54, 55, 56, 59, 60, 61]
    out, Nend = ms_spectrum(m, Ns)
    d = {o[0]: o for o in out}
    for N in (50, 55, 60):
        lk = lambda n: np.log(d[n][1])
        ns = lambda n: 1 + (np.log(d[n+1][2]) - np.log(d[n-1][2]))/(lk(n+1) - lk(n-1))
        r = d[N][3]/d[N][2]
        # running from the three-point n_s at N-1, N+1 (centred): use second difference of ln P
        lp = [np.log(d[n][2]) for n in (N-1, N, N+1)]; lks = [lk(n) for n in (N-1, N, N+1)]
        c = np.polyfit(lks, lp, 2); alpha = 2*c[0]
        print(f"{eta:>8.0e}{N:>5}{ns(N):>9.4f}{r:>11.3e}{alpha:>12.1e}{d[N][2]:>10.2f}")
        rows.append((eta, N, ns(N), r, alpha, d[N][2]))
eta, N, ns, r, al, P = [x for x in rows if x[0] == 1e-4 and x[1] == 55][0]
U0 = 2.1e-9/P
print(f"\nNormalisation (eta = 1e-4, N* = 55): U0 = A_s/(P_R/U0) = {U0:.3e} M_P^4 -> a = 1/(16 U0) = {1/(16*U0):.2e};"
      f" H_inf = {np.sqrt(U0/3)*2.435e18:.2e} GeV; m_chi = {np.sqrt(4*U0/3)*2.435e18:.2e} GeV")
np.save('weyl_spectra.npy', np.array(rows))
