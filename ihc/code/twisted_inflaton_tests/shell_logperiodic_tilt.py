"""
Could a phi-shell ladder in the primordial spectrum mimic a higher n_s?
A ladder of scales with ratio phi (discrete scale invariance) imprints a log-periodic modulation
    P(k) = A_s (k/k*)^(n_s-1) [1 + A cos(omega ln(k/k*) + phase)],  omega = 2 pi / ln(phi) = 13.06.
We fit a pure power law to it over the CMB range k = 0.002-0.2 /Mpc (uniform weight in ln k, and a
weight peaked near k ~ 0.02-0.1 as a crude stand-in for the CMB sensitivity) and report the apparent
tilt shift per unit amplitude, maximised over the phase. Planck finds no log-periodic features; the
amplitude at omega ~ 10-15 is limited to a few per cent.
"""
import numpy as np
omega = 2*np.pi/np.log((1+5**0.5)/2)
lnk = np.linspace(np.log(0.002/0.05), np.log(0.2/0.05), 4000)
weights = {'uniform in ln k': np.ones_like(lnk),
           'peaked (l ~ 300-2000)': np.exp(-0.5*((lnk - np.log(0.05/0.05))/0.8)**2)}
print(f"omega = 2 pi / ln(phi) = {omega:.2f}  (one period = {np.log((1+5**0.5)/2):.3f} in ln k)")
for name, w in weights.items():
    worst = 0
    for ph in np.linspace(0, 2*np.pi, 721):
        y = np.log1p(1e-3*np.cos(omega*lnk + ph))             # small amplitude A = 1e-3, linear regime
        X = np.vstack([np.ones_like(lnk), lnk]).T
        W = np.diag(w)
        beta = np.linalg.solve(X.T @ (w[:, None]*X), X.T @ (w*y))
        worst = max(worst, abs(beta[1])/1e-3)
    print(f"  {name:24s}: max |delta n_s| / A = {worst:.4f}  ->  A = 0.03 gives |delta n_s| <= {0.03*worst:.4f}")
print("Needed: delta n_s ~ +0.009 (0.9624 -> 0.971).")
