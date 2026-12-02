"""W5C convention check (deviation D1): which kappa of w5c_vacpol's Lagrangian is Yang-Mills?

Independent of any loop: derive the cubic W^dag W A vertex of SU(2) Yang-Mills, L = -(1/4) F^a F^a with
F^a = dA^a - dA^a + g eps^{abc} A^b A^c, W = (A^1 - i A^2)/sqrt2, A = A^3, on random numeric plane waves, and compare
it with w5c_vacpol's L_1 = e[(k+k').a (e'*.e) - (k'.e)(e'*.a) - (a.e)(e'*.k)] - e kappa[(p.e'*)(a.e) - (p.e)(a.e'*)]
for kappa = +1, -1 and e = +g, -g. The minimal (kappa-independent) part fixes the sign of e; the magnetic part then
fixes kappa_YM. Plane waves: W ~ eps e^{-ikx}, W^dag ~ eps'* e^{+ik'x}, A ~ a e^{-ipx}, k' = k + p."""
import sys, itertools
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
rng = np.random.default_rng(5)
eta = np.diag([1.0, -1.0, -1.0, -1.0])
def dot(x, y): return x @ eta @ y
gc = 0.7
k = rng.normal(size=4); p = rng.normal(size=4); kp = k + p
epsW = rng.normal(size=4) + 1j * rng.normal(size=4)        # W polarisation
epsWd = rng.normal(size=4) + 1j * rng.normal(size=4)       # W^dag polarisation (already conjugated: eps'*)
aA = rng.normal(size=4)                                     # A^3 polarisation
# the three plane-wave "fields": (polarisation, incoming momentum q with e^{-iqx}), derivative -> -i q
fields = {'W': (epsW, k), 'Wd': (epsWd, -kp), 'A': (aA, p)}
# A^a = sum over fields of c^a_X X: A^1 = (W + W^dag)/sqrt2, A^2 = i (W - W^dag)/sqrt2, A^3 = A
coef = {1: {'W': 1 / np.sqrt(2), 'Wd': 1 / np.sqrt(2)}, 2: {'W': 1j / np.sqrt(2), 'Wd': -1j / np.sqrt(2)}, 3: {'A': 1.0}}
def levi(a, b, c):
    return {(1, 2, 3): 1, (2, 3, 1): 1, (3, 1, 2): 1, (3, 2, 1): -1, (2, 1, 3): -1, (1, 3, 2): -1}.get((a, b, c), 0)
# cubic part of -(1/4) F^a F^a: -(1/2) (d_mu A^a_nu - d_nu A^a_mu) g eps^{abc} A^{b mu} A^{c nu}
def cubic_ym():
    tot = 0.0 + 0.0j
    for a, b, c in itertools.permutations((1, 2, 3)):
        s = levi(a, b, c)
        for X, Y, Z in itertools.permutations(('W', 'Wd', 'A')):      # assign one field to each slot
            cx, cy, cz = coef[a].get(X, 0), coef[b].get(Y, 0), coef[c].get(Z, 0)
            if cx == 0 or cy == 0 or cz == 0:
                continue
            (ex, qx), (ey, qy), (ez, qz) = fields[X], fields[Y], fields[Z]
            # (d_mu A_nu - d_nu A_mu) A^mu A^nu with d -> -i q_X on the first slot
            dA = -1j * (np.outer(qx, ex) - np.outer(ex, qx))           # [mu, nu], lower indices via eta below
            tot += -0.5 * gc * s * cx * cy * cz * np.einsum('mn,m,n->', eta @ dA @ eta, ey, ez)
    return tot
def L1_model(e, kappa):
    return (e * (dot(k + kp, aA) * dot(epsWd, epsW) - dot(kp, epsW) * dot(epsWd, aA) - dot(aA, epsW) * dot(epsWd, k))
            - e * kappa * (dot(p, epsWd) * dot(aA, epsW) - dot(p, epsW) * dot(aA, epsWd)))
ym = cubic_ym()
print(f'SU(2) Yang-Mills cubic W^dag W A^3 coefficient on random plane waves: {ym:.10f}')
best = None
for e in (gc, -gc):
    for kappa in (1.0, -1.0, 0.0):
        m = L1_model(e, kappa); r = abs(m - ym) / abs(ym)
        print(f'  model e = {e:+.1f}, kappa = {kappa:+.0f}: {m:.10f}   relative difference {r:.2e}')
        if r < 1e-10:
            best = (e, kappa)
# a second random configuration, to rule out coincidence
k = rng.normal(size=4); p = rng.normal(size=4); kp = k + p
epsW = rng.normal(size=4) + 1j * rng.normal(size=4); epsWd = rng.normal(size=4) + 1j * rng.normal(size=4)
aA = rng.normal(size=4); fields = {'W': (epsW, k), 'Wd': (epsWd, -kp), 'A': (aA, p)}
ym2 = cubic_ym()
ok2 = best is not None and abs(L1_model(*best) - ym2) / abs(ym2) < 1e-10
print(f'match: e = {best[0] if best else None}, kappa_YM = {best[1] if best else None}; second configuration agrees: {ok2}')
