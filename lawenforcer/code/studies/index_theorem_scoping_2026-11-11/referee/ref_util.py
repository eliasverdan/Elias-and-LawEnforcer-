"""Referee helper: integrate a complex ODE with a real implicit solver (Radau) by splitting real and imaginary parts."""
import numpy as np
from scipy.integrate import solve_ivp


def csolve(F, span, y0, method='DOP853', rtol=1e-10, atol=1e-13):
    y0 = np.asarray(y0, dtype=complex)
    n = len(y0)
    if method in ('DOP853', 'RK45'):          # explicit Runge-Kutta, complex arithmetic directly
        sol = solve_ivp(lambda x, y: np.asarray(F(x, y), dtype=complex), span, y0, method=method, rtol=rtol, atol=atol)
        assert sol.success, sol.message
        return sol.y[:, -1]

    def G(x, z):
        w = np.asarray(F(x, z[:n] + 1j * z[n:]), dtype=complex)
        return np.concatenate([w.real, w.imag])
    sol = solve_ivp(G, span, np.concatenate([y0.real, y0.imag]), method=method, rtol=rtol, atol=atol)
    assert sol.success, sol.message
    return sol.y[:n, -1] + 1j * sol.y[n:, -1]
