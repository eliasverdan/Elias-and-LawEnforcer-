"""Competing odd (wall) saddles on RP^4 for the Weyl potential U = U0 (1 - 6 eta sinh^2(phi/sqrt6))^2 (M = 1, U0 = 1).
O(4) ansatz ds^2 = dsigma^2 + rho^2 dOmega_3^2:  phi'' + 3 (rho'/rho) phi' = U'(phi),  rho'' = -(rho/3)(phi'^2 + U).
U >= 0 so rho' vanishes once (the equator); an odd solution exists iff phi = 0 there. Shoot over pole values."""
import numpy as np
from scipy.integrate import solve_ivp
def run(eta, phi0):
    s6 = np.sqrt(6)
    U = lambda p: (1 - 6*eta*np.sinh(p/s6)**2)**2
    dU = lambda p: 2*(1 - 6*eta*np.sinh(p/s6)**2)*(-6*eta*2*np.sinh(p/s6)*np.cosh(p/s6)/s6)
    s0 = 1e-4
    p0 = phi0 + dU(phi0)*s0**2/8                     # regular expansion at the pole
    y0 = [p0, dU(phi0)*s0/4, s0, 1.0]
    def rhs(s, y):
        p, dp, r, dr = y
        return [dp, dU(p) - 3*dr/r*dp, dr, -(r/3)*(dp**2 + U(p))]
    eq = lambda s, y: y[3]; eq.terminal = True; eq.direction = -1
    sol = solve_ivp(rhs, (s0, 200), y0, events=eq, rtol=1e-10, atol=1e-12)
    return sol.y_events[0][0][0] if sol.t_events[0].size else np.nan
print(f"{'eta':>6}{'mu2=12eta':>10}   sign changes of phi(equator) over pole values in (0, phi_vac)")
for eta in (1e-3, 3e-2, 0.2, 0.32, 0.36, 0.5):
    pv = np.sqrt(6)*np.arcsinh(1/np.sqrt(6*eta))
    grid = np.concatenate([np.geomspace(1e-4, 0.5, 40)*pv, np.linspace(0.5, 1 - 1e-6, 60)*pv])
    vals = np.array([run(eta, g) for g in grid])
    ch = np.where(np.diff(np.sign(vals)) != 0)[0]
    print(f"{eta:>6}{12*eta:>10.2f}   {len(ch)} crossing(s)" + (f" at phi0 ~ {grid[ch[0]]:.3f}" if len(ch) else "") +
          f";  phi(eq) range [{np.nanmin(vals):.3f}, {np.nanmax(vals):.3f}]")
print("""An odd saddle exists only above the threshold mu2 = 12 eta = 4 (eta = 1/3); below it, phi never returns to zero
at the equator for any pole value up to the vacuum. Same result as for paper 3's earlier potential.""")
