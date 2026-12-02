"""Referee check: Lemma 6.1's bubble via Daletskii-Krein (no proper time, no admissibility).
Second-order W1 W1 term per unit volume = 4 p^2 tr(OO+) * int d^4k/(2pi)^4 f^[1](k^2,(k+p)^2),
f^[1](a,b) = (f'(a)-f'(b))/(a-b).  Claim: (1/pi^2) int d^4k f^[1] = pi_H(q) = int_0^1 f(xi(1-xi) q) dxi.
Tested for a non-admissible C^2 cutoff of compact support, f = (1-u)_+^3, and for a power law."""
import numpy as np
from scipy import integrate

cases = {
    "(1-u)_+^3": (lambda u: np.where(u < 1, (1-u)**3, 0.0), lambda u: np.where(u < 1, -3*(1-u)**2, 0.0)),
    "(1+u)^-4":  (lambda u: (1+u)**-4.0, lambda u: -4*(1+u)**-5.0),
}
for name, (f, fp) in cases.items():
    for q in (0.3, 1.0, 3.0):
        p = np.sqrt(q)
        def integrand(th, k):
            a = k*k; b = k*k + 2*k*p*np.cos(th) + q
            d = a - b
            if abs(d) < 1e-12:
                h = 1e-6; val = (fp(a+h) - fp(a-h))/(2*h)
            else:
                val = (fp(a) - fp(b))/d
            return 4*np.pi*k**3*np.sin(th)**2*val
        I, err = integrate.dblquad(integrand, 0, 6, 0, np.pi, epsabs=1e-11, epsrel=1e-9)
        piH = integrate.quad(lambda x: f(x*(1-x)*q), 0, 1, epsabs=1e-13)[0]
        print(f"{name:10s} q={q:4.1f}: (1/pi^2) int d^4k f^[1] = {I/np.pi**2:+.9f}   pi_H = {piH:+.9f}   rel {abs(I/np.pi**2-piH)/abs(piH):.1e}")
    tad = integrate.quad(lambda u: u*fp(u), 0, 50, limit=200)[0]
    f2 = integrate.quad(f, 0, 50, limit=200)[0]
    print(f"{name:10s} tadpole int u f'(u) du = {tad:+.9f} against -int f = {-f2:+.9f}")
