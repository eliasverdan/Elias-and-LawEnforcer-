"""Referee check: non-SUSY auxiliary fields with structurally fixed couplings from first-order gravity.
(1) Palatini R + alpha R^2 with non-minimal xi_i phi_i^2 R: the scalaron chi is auxiliary (no kinetic term).
    Einstein frame U(chi) = (V + alpha chi^2) / F^2, F = Omega^2 + 4 alpha chi / M^2, Omega^2 = 1 + X / M^2,
    X = sum_i xi_i phi_i^2. Eliminate chi; check whether a quartic in X survives when V = 0 (scale-invariant start
    with the boundary square switched off).
(2) Metric formalism (propagating scalaron sigma): U = (3/4) m^2 M^2 (1 - e^{-k sigma} Omega^2)^2 (with V = 0); its
    minimum over sigma.
Run: py -3.11 ref_palatini.py > ref_palatini_output.txt
"""
import sympy as sp
V, a, chi, M, X, lam = sp.symbols('V alpha chi M X lambda', real=True)
Om2 = 1 + X / M**2
F = Om2 + 4 * a * chi / M**2
U = (V + a * chi**2) / F**2
sol = sp.solve(sp.diff(U, chi), chi)
print('(1) Palatini: stationary chi =', sol)
for s in sol:
    Us = sp.simplify(U.subs(chi, s))
    print('    U_E =', Us, ';  at V = 0:', sp.simplify(Us.subs(V, 0)))
    Vq = lam * X**2
    print('    with V = lam X^2: U_E =', sp.simplify(Us.subs(V, Vq)), '(a rescaling of the declared square, no new one)')
sig, k, m = sp.symbols('sigma k m', positive=True)
Um = sp.Rational(3, 4) * m**2 * M**2 * (1 - sp.exp(-k * sig) * Om2)**2
print('(2) metric: U(sigma) =', Um, '; dU/dsigma = 0 at exp(k sigma) = Omega^2 ->', sp.simplify(Um.subs(sp.exp(-k * sig), 1 / Om2)))
print('    at fixed sigma = 0 (scalaron frozen / light): U =', sp.expand(Um.subs(sig, 0)), '= (3/4) m^2 X^2 / M^2 rank one in X')
