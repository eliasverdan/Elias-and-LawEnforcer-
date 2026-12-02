# Effect of the CP-scalar term (Paper 4, Prop. walls (v)) on n_s at fixed N, Starobinsky limit of the plateau.
# With x = exp(-sqrt(2/3) phi) (the plateau variable, x = eta*Phi^2/M^2), U = U0[(1-x)^2 - c x^2],
# c = (lambda v_CP^4/4)/U0 >= 0 (the window requires c << 1). Exact slow-roll, N from the end of inflation (eps = 1).
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
a = np.sqrt(2/3)
def derivs(phi, c):
    x = np.exp(-a*phi)
    V = (1-x)**2 - c*x**2
    dV = 2*a*x*(1-x) + 2*a*c*x**2            # dV/dphi
    d2V = -2*a**2*x*(1-x) + 2*a**2*x**2 - 4*a**2*c*x**2
    return V, dV, d2V
def ns_at(N, c):
    eps = lambda p: 0.5*(derivs(p, c)[1]/derivs(p, c)[0])**2
    pend = brentq(lambda p: eps(p) - 1, 0.3, 5)
    Nof = lambda p: quad(lambda q: derivs(q, c)[0]/derivs(q, c)[1], pend, p)[0]
    ps = brentq(lambda p: Nof(p) - N, pend + 0.01, 15)
    V, dV, d2V = derivs(ps, c)
    e, h = 0.5*(dV/V)**2, d2V/V
    return 1 - 6*e + 2*h, 16*e
for c in [0, 0.01, 0.1, 0.5, 0.9]:
    ns, r = ns_at(51.2, c)
    print(f'c = {c:5.2f}: n_s = {ns:.5f}, r = {r:.5f}')
