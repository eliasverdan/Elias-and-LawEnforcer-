"""Referee: numerical confirmation of the two identities that sympy left unsimplified in cone_ref_sym_log.txt."""
import numpy as np
import cone_ref_lib as L
rng = np.random.default_rng(0)
w1 = w2 = 0.0
for (s, rh, R) in [(0, 1.0, 1.2), (1, 0.3, 1.0), (1, 1.0, 4.0), (0.37, 0.8, 2.3)]:
    g = L.Geom(s, rh, R, nq=40)
    x = g.x
    f = g.f(x)
    fp = 2 * s * x + g.m / x ** 2
    K = g.Kx                                              # jets order: A, B, B1, C, C1, C2 ; quadratic form v K v
    # coefficient of A in L2 = 2 K[0, j] v_j ; claim (1/4) r^2 Constraint
    con = np.zeros((len(x), 6))
    con[:, 1] = -(f + x * fp)
    con[:, 2] = -x * f
    con[:, 3] = 1.0
    con[:, 4] = 3 * x * f + x ** 2 * fp / 2
    con[:, 5] = x ** 2 * f
    w1 = max(w1, np.max(np.abs(2 * K[:, 0, :] - con / 4)) / np.max(np.abs(con)))
    # pure-b: K[1,1] - d/dr(K[1,2]) = -(1 + 3 s r^2)/8 ; d/dr by finite difference of the lambdified matrix
    h = 1e-5
    Kp = np.array([np.array(L.K_num(xx + h, g.s, g.m), float) for xx in x])
    Km = np.array([np.array(L.K_num(xx - h, g.s, g.m), float) for xx in x])
    d = ((Kp[:, 1, 2] + Kp[:, 2, 1]) - (Km[:, 1, 2] + Km[:, 2, 1])) / (2 * h)      # d/dr of the full B*B1 coefficient
    w2 = max(w2, np.max(np.abs(K[:, 1, 1] - d / 2 + (1 + 3 * s * x ** 2) / 8)))
    print('s=%.2f rh=%.1f R=%.1f: wall b^2 coefficient + (B B1 coefficient)/2 at R = %.2e' % (s, rh, R, g.WR[0, 0] + (K[-1, 1, 2] + K[-1, 2, 1]) / 2 * 0 + np.array(L.K_num(R, g.s, g.m), float)[1, 2]))
print('max |coefficient of a - (1/4) r^2 C| relative: %.1e ; max |pure-b bulk coefficient + (1+3 s r^2)/8|: %.1e' % (w1, w2))
