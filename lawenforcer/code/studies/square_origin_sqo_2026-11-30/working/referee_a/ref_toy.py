"""Referee A, item 2 and parts of item 1 (no engine, nothing of the author's imported).
(a) One-loop scalar beta function of V = sum_kl g_kl n_k n_l for O(N1) x O(N2) x O(N3), from 16 pi^2 dV/dt =
    (1/2) Tr (V'')^2 with the Hessian taken by finite differences of V itself (independent of the author's analytic
    Hessian), then fitted on the six norm monomials.  Compared with the author's (*) and with my own closed form.
(b) The portal rate on a rank-one g, the normalisation, and the 1/N statement.
(c) A1/A5 with a split block: the exact sphere average (Dirichlet moments) of a wave-function deformation of a square
    whose block A is made of sub-blocks with different anomalous dimensions.  Portal rates of the projected form.
(d) A6: the three-norm copositivity criterion against the pairwise statement, by brute force.
py -3.11 -B ref_toy.py > ref_toy_output.txt"""
import math, itertools
import numpy as np

K16 = 16 * math.pi ** 2
rng = np.random.default_rng(5)


# ------------------------------------------------------------------ (a)
def my_beta(g, N):
    """derived by hand (see REFEREE_SQO_A.txt): Hessian H = 4 (g n)_i delta_ab + 8 g_ij phi_a phi_b,
    (1/2) Tr H^2 = 8 sum_i N_i (g n)_i^2 + 32 sum_i g_ii n_i (g n)_i + 32 sum_ij g_ij^2 n_i n_j."""
    g = np.asarray(g, float); N = np.asarray(N, float); k = len(N)
    out = np.zeros((k, k))
    for a in range(k):
        for b in range(k):
            out[a, b] = 8 * sum(N[i] * g[i, a] * g[i, b] for i in range(k)) + 16 * (g[a, a] + g[b, b]) * g[a, b] \
                + 32 * g[a, b] ** 2
    return out / K16


def fd_beta(g, N, npts=60, h=1e-3):
    """(1/2) Tr H^2 with H from central second differences of V (exact for a quartic up to rounding), then a
    least-squares fit on n_k n_l."""
    off = np.concatenate([[0], np.cumsum(N)]); n = int(off[-1]); k = len(N)

    def norms(p):
        return np.array([p[off[i]:off[i + 1]] @ p[off[i]:off[i + 1]] for i in range(k)])

    def V(p):
        q = norms(p); return q @ g @ q
    E = np.eye(n) * h
    rows = []; ys = []
    for _ in range(npts):
        p = rng.normal(size=n)
        H = np.zeros((n, n))
        for a in range(n):
            for b in range(a, n):
                H[a, b] = H[b, a] = (V(p + E[a] + E[b]) - V(p + E[a] - E[b]) - V(p - E[a] + E[b]) + V(p - E[a] - E[b])) / (4 * h * h)
        q = norms(p)
        rows.append([q[a] * q[b] * (1 if a == b else 2) for a in range(k) for b in range(a, k)])
        ys.append(0.5 * np.trace(H @ H))
    co, *_ = np.linalg.lstsq(np.array(rows), np.array(ys), rcond=None)
    out = np.zeros((k, k)); it = iter(co)
    for a in range(k):
        for b in range(a, k):
            out[a, b] = out[b, a] = next(it)
    res = np.abs(np.array(rows) @ co - np.array(ys)).max() / np.abs(ys).max()
    return out / K16, res


N = (3, 2, 4)
g = rng.normal(size=(3, 3)); g = g + g.T
bf, res = fd_beta(g, N)
print('(a) finite-difference (1/2) Tr H^2 fitted on the norms: fit residual %.1e; max |fd - formula| / max |formula| = %.1e'
      % (res, np.abs(bf - my_beta(g, N)).max() / np.abs(my_beta(g, N)).max()))
# normalisation: V = lam (phi.phi)^2 / 4 for one O(N) block -> d lam/dt = (N + 8) lam^2 / (8 pi^2)
for NN in (1, 4, 260):
    lam = 0.7
    b = my_beta(np.array([[lam / 4]]), (NN,))[0, 0] * 4
    print('    O(%d): d lam/dt = %.6f; (N + 8) lam^2 / (8 pi^2) = %.6f' % (NN, b, (NN + 8) * lam ** 2 / (8 * math.pi ** 2)))
print('    (N = 1: V = lam phi^4 / 4 = (6 lam) phi^4 / 4!, so d(6 lam)/dt = 3 (6 lam)^2 / 16 pi^2: the textbook value)')


# ------------------------------------------------------------------ (b)
def rates(g, N):
    b = my_beta(g, N); d = np.diag(g); out = {}
    for (k, l) in ((0, 1), (0, 2), (1, 2)):
        s = g[k, l] / math.sqrt(d[k] * d[l])
        out[(k, l)] = s * (b[k, l] / g[k, l] - 0.5 * b[k, k] / d[k] - 0.5 * b[l, l] / d[l])
    return out, b


print('\n(b) rank-one g = (lam/4) w w^T: portal rate against -(lam / 4 pi^2)(w_k - w_l)^2')
for (NNN, lam, w) in (((132, 8, 120), 1.0, (1.0, math.sqrt(0.3), math.sqrt(0.9))), ((132, 8, 120), 0.4, (1.0, 0.4, 1.7)),
                      ((5, 9, 2), 2.0, (0.3, 1.0, 2.0))):
    gg = (lam / 4) * np.outer(w, w); r, b = rates(gg, NNN)
    Neff = sum(n * x * x for n, x in zip(NNN, w))
    # the general statement (any normalisation of w): rate = -(lam / 4 pi^2) (w_k - w_l)^2
    print('   N %s lam %.2f w %s' % (NNN, lam, tuple(round(x, 4) for x in w)))
    for (k, l), v in r.items():
        print('      pair %d%d: %+.6e   closed form %+.6e' % (k, l, v, -(lam / (4 * math.pi ** 2)) * (w[k] - w[l]) ** 2))
    dlnl = b[0, 0] / gg[0, 0]
    print('      d ln g_00/dt = %.5f = lam (N_eff + 8 w_0^2) / (8 pi^2) = %.5f ; N_eff = %.1f' %
          (dlnl, lam * (Neff + 8 * w[0] ** 2) / (8 * math.pi ** 2), Neff))
    print('      portal drift per unit of ln lambda_N: %s ; -2 (w_k - w_l)^2 / (N_eff + 8 w_0^2): %s' %
          ([round(v / dlnl, 6) for v in r.values()],
           [round(-2 * (w[k] - w[l]) ** 2 / (Neff + 8 * w[0] ** 2), 6) for (k, l) in r]))
lam = 1.0; Neff = 132 + 8 * 0.3 + 120 * 0.9
print('   H_b: pole of the scalar term alone at %.4f e-fold above the start (8 pi^2 / ((N_eff + 8) lam))' %
      (8 * math.pi ** 2 / ((Neff + 8) * lam)))

# ------------------------------------------------------------------ (c)
print('\n(c) exact sphere average of a wave-function deformation when block A = T (120) + X (12) with different gamma')
dT, dX, dF, dS = 120, 12, 8, 120; NA = dT + dX
wF, wS = math.sqrt(0.3), math.sqrt(0.9)
# Q = n_T + n_X + wF n_F + wS n_S ; dQ = eT n_T + eX n_X + eF wF n_F + eS wS n_S ; dV = (lam/4) 2 Q dQ
# Dirichlet moments on the 132-sphere: E[f_T] = dT/NA, E[f_X] = dX/NA  (first moments are all that enter dV)
for (eT, eX, eF, eS) in ((-0.0809, -0.0311, -0.0187, -0.0685), (0.3, -0.2, 0.1, 0.05)):
    eA = (dT * eT + dX * eX) / NA
    # coefficients of n_A^2, n_F^2, n_S^2, 2 n_A n_F, 2 n_A n_S, 2 n_F n_S in units of lam/4
    lA, pF, pS, kAF, kAS, kFS = 1.0, wF ** 2, wS ** 2, wF, wS, wF * wS
    bA, bF, bS = 2 * eA, 2 * eF * wF ** 2, 2 * eS * wS ** 2
    bAF, bAS, bFS = wF * (eA + eF), wS * (eA + eS), wF * wS * (eF + eS)
    r = (bAF / kAF - 0.5 * bA / lA - 0.5 * bF / pF, bAS / kAS - 0.5 * bA / lA - 0.5 * bS / pS, bFS / kFS - 0.5 * bF / pF - 0.5 * bS / pS)
    print('   e = (T %+.4f, X %+.4f, F %+.4f, S %+.4f): projected portal rates %s  (exactly zero: Q depends on the'
          % (eT, eX, eF, eS, ['%+.1e' % x for x in r]))
print('    norms only, so E[Q dQ | norms] = Q E[dQ | norms], a tangent vector of the square manifold)')
# Monte Carlo of the same thing with the AUTHOR's kind of fit, to show the size of the sampling noise
eT, eX, eF, eS = -0.0809, -0.0311, -0.0187, -0.0685        # = 2 gamma_i / 16 pi^2 at H_b's gauge couplings (per e-fold)
print('   Monte Carlo of the same deformation, least squares on six monomials, M points, A one sphere (author\'s design):')
for M in (1707, 1707, 1707, 20000, 200000):
    nA = rng.uniform(0.2, 1.8, M); nF = rng.uniform(0.2, 1.8, M); nS = rng.uniform(0.2, 1.8, M)
    fX = rng.beta(dX / 2, dT / 2, M); nX = fX * nA; nT = nA - nX
    Q = nA + wF * nF + wS * nS
    y = 0.25 * 2 * Q * (eT * nT + eX * nX + eF * wF * nF + eS * wS * nS)
    X6 = np.stack([nA * nA, nF * nF, nS * nS, 2 * nA * nF, 2 * nA * nS, 2 * nF * nS], axis=1) / 4
    co, *_ = np.linalg.lstsq(X6, y, rcond=None)
    bA, bF, bS, bAF, bAS, bFS = co
    r = (bAF / wF - 0.5 * bA - 0.5 * bF / wF ** 2, bAS / wS - 0.5 * bA - 0.5 * bS / wS ** 2,
         bFS / (wF * wS) - 0.5 * bF / wF ** 2 - 0.5 * bS / wS ** 2)
    resid = y - X6 @ co
    print('     M = %6d: portal "rates" %s ; rms remainder / rms V = %.2e' %
          (M, ['%+.2e' % x for x in r], math.sqrt((resid ** 2).mean()) / math.sqrt(((0.25 * Q * Q) ** 2).mean())))

# ------------------------------------------------------------------ (d)
print('\n(d) copositivity of the normalised 3 x 3 form [[1, s12, s13], [s12, 1, s23], [s13, s23, 1]] on n >= 0')


def copos_brute(s12, s13, s23, m=400):
    best = np.inf
    for a in np.linspace(0, 1, m + 1):
        bs = np.linspace(0, 1 - a, m + 1); c = 1 - a - bs
        v = a * a + bs * bs + c * c + 2 * s12 * a * bs + 2 * s13 * a * c + 2 * s23 * bs * c
        best = min(best, v.min())
    return best


def copos_crit(s12, s13, s23):
    if min(s12, s13, s23) <= -1:
        return False
    return 1 + s12 + s13 + s23 + math.sqrt(2 * (1 + s12) * (1 + s13) * (1 + s23)) > 0


for s in ((-0.9, -0.9, -0.9), (-0.6, -0.6, -0.6), (-0.5, -0.5, -0.5), (-0.4, -0.4, -0.4), (-0.95, -0.95, 0.9), (1, 1, 1),
          (1.2, 1.0, 1.0), (3.0, 1.0, 1.0)):
    print('   s = %s: all pairs > -1: %s ; min on the simplex %+.4f ; three-norm criterion: %s' %
          (s, min(s) > -1, copos_brute(*s), copos_crit(*s)))
print('   (the pairwise condition s_kl > -1 is necessary but not sufficient for three norms; s = (1, 1, 1) is interior)')
