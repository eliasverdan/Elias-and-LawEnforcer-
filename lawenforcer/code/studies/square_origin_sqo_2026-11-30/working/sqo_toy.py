"""Scoping SQO, computation 1 (no engine): is a weighted perfect square preserved by the one-loop scalar beta
functions?  Toy: real multiplets of dimensions N_i with O(N_1) x O(N_2) x O(N_3) symmetry, canonical kinetic terms,
V = sum_kl g_kl n_k n_l, n_k = phi_k . phi_k (real components).  The record's boundary is this with
g_kl = (lambda_N / 4) w_k w_l  (glhr_lib.py l.69-74: A2 = (p_A.p_A)^2 / 4), w = (1, sqrt(pF/lN), sqrt(pS/lN)).

One loop (fields fixed): 16 pi^2 dV/dt = (1/2) Tr (V'')^2, which gives
    16 pi^2 beta(g_kl) = 8 sum_i N_i g_ik g_il + 16 (g_kk + g_ll) g_kl + 32 g_kl^2.            (*)
(*) is checked below against a brute-force Hessian trace at random points.
On a rank-one g the portal s_kl = g_kl / sqrt(g_kk g_ll) then obeys
    ds_kl/dt = -(lambda_N / 4 pi^2) (w_k - w_l)^2      (exact at s = 1),
so the square is RG-invariant iff the weights are equal (or the multiplets decouple).
py -3.11 working/sqo_toy.py > working/sqo_toy_output.txt"""
import math
import numpy as np

K16 = 16 * math.pi ** 2


def beta_g(g, N):
    g = np.asarray(g, float); N = np.asarray(N, float)
    out = 8 * np.einsum('i,ik,il->kl', N, g, g)
    d = np.diag(g)
    out += 16 * (d[:, None] + d[None, :]) * g + 32 * g * g
    return out / K16


def brute_check(N=(3, 2, 4), seed=1):
    """(1/2) Tr (V'')^2 by finite differences against (*)."""
    rng = np.random.default_rng(seed)
    g = rng.normal(size=(3, 3)); g = g + g.T
    off = np.concatenate([[0], np.cumsum(N)]); n = int(off[-1])

    def norms(p):
        return np.array([p[off[i]:off[i + 1]] @ p[off[i]:off[i + 1]] for i in range(3)])

    def V(p):
        q = norms(p); return q @ g @ q

    def hess(p):
        H = np.zeros((n, n)); q = norms(p); gq = g @ q
        for i in range(3):
            sl = slice(off[i], off[i + 1])
            H[sl, sl] += 4 * gq[i] * np.eye(N[i])
            for j in range(3):
                sj = slice(off[j], off[j + 1])
                H[sl, sj] += 8 * g[i, j] * np.outer(p[sl], p[sj])
        return H
    # the analytic Hessian itself against finite differences of V
    p = rng.normal(size=n); h = 1e-4; Hfd = np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            ea = np.zeros(n); eb = np.zeros(n); ea[a] = h; eb[b] = h
            Hfd[a, b] = (V(p + ea + eb) - V(p + ea - eb) - V(p - ea + eb) + V(p - ea - eb)) / (4 * h * h)
    e1 = np.abs(Hfd - hess(p)).max() / np.abs(hess(p)).max()
    bg = beta_g(g, N) * K16
    errs = []
    for _ in range(40):
        p = rng.normal(size=n); H = hess(p); q = norms(p)
        errs.append(abs(0.5 * np.trace(H @ H) - q @ bg @ q) / abs(q @ bg @ q))
    return e1, max(errs)


def rank_one(lN, w):
    w = np.asarray(w, float); return (lN / 4) * np.outer(w, w)


def portal_rates(g, N):
    b = beta_g(g, N); d = np.diag(g); out = {}
    for (k, l, nm) in ((0, 1, 'sAF'), (0, 2, 'sAS'), (1, 2, 'sFS')):
        s = g[k, l] / math.sqrt(d[k] * d[l])
        out[nm] = s * (b[k, l] / g[k, l] - 0.5 * b[k, k] / d[k] - 0.5 * b[l, l] / d[l])
    out['dln_lN'] = b[0, 0] / d[0]
    out['dln_pF_over_lN'] = b[1, 1] / d[1] - b[0, 0] / d[0]
    out['dln_pS_over_lN'] = b[2, 2] / d[2] - b[0, 0] / d[0]
    return out


def integrate(g0, N, t_end, nstep=20000):
    """RK4 from t = 0 to t_end (e-folds, t = ln mu / Lambda_b); stops if the couplings blow up."""
    g = np.array(g0, float); h = t_end / nstep; t = 0.0
    for _ in range(nstep):
        k1 = beta_g(g, N); k2 = beta_g(g + 0.5 * h * k1, N); k3 = beta_g(g + 0.5 * h * k2, N); k4 = beta_g(g + h * k3, N)
        g = g + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6; t += h
        if not np.isfinite(g).all() or np.abs(g).max() > 1e6:
            return None, t
    return g, t


def portals(g):
    d = np.diag(g)
    return (g[0, 1] / math.sqrt(d[0] * d[1]), g[0, 2] / math.sqrt(d[0] * d[2]), g[1, 2] / math.sqrt(d[1] * d[2]))


if __name__ == '__main__':
    e1, e2 = brute_check()
    print(f'control: analytic Hessian vs finite differences {e1:.1e}; (1/2) Tr H^2 vs formula (*) {e2:.1e}')
    print('control: O(N) limit, all g equal: 16 pi^2 beta_g / g^2 =', beta_g(np.ones((3, 3)), (5, 6, 7))[0, 0] * K16,
          '= 8 (N + 8) with N = 18:', 8 * 26)

    N = (132, 8, 120)        # H_b: A = Delta_R + Delta_L + sextet (60 + 60 + 12 real), F = Phi (8), S = Sigma (120)
    lN, pF, pS = 1.0, 0.3, 0.9
    w = (1.0, math.sqrt(pF / lN), math.sqrt(pS / lN))
    g = rank_one(lN, w)
    r = portal_rates(g, N)
    print('\nH_b boundary, scalar self-couplings only (norm-only toy), per e-fold towards the ultraviolet:')
    for k, v in r.items():
        print(f'  {k:16s} {v:+.5e}')
    pred = {nm: -(lN / (4 * math.pi ** 2)) * (w[k] - w[l]) ** 2 for (k, l, nm) in ((0, 1, 'sAF'), (0, 2, 'sAS'), (1, 2, 'sFS'))}
    print('  closed form -(lambda_N / 4 pi^2)(w_k - w_l)^2:', {k: f'{v:+.5e}' for k, v in pred.items()})
    Neff = sum(n * x * x for n, x in zip(N, w))
    print(f'  N_eff = sum N_i w_i^2 = {Neff:.1f}; one-loop pole of the toy about {2 * math.pi ** 2 / ((Neff + 8) * lN / 4):.3f} '
          f'e-fold above the start (record: 0.295-0.308 with gauge and Yukawa terms)')

    print('\nintegrated (toy), from the exact square at t = 0:')
    print('   t (e-folds)   lambda_N(t)    sAF        sAS        sFS       pF/lN     pS/lN')
    for t_end in (-3.3, -2.0, -1.0, -0.5, -0.3, -0.1, 0.1, 0.2, 0.25, 0.29):
        gt, t = integrate(g, N, t_end)
        if gt is None:
            print(f'   {t_end:+.2f}   pole reached at {t:+.3f}'); continue
        s = portals(gt); d = np.diag(gt)
        print(f'   {t_end:+.2f}        {4 * d[0]:9.4f}   {s[0]:.6f}   {s[1]:.6f}   {s[2]:.6f}   {d[1] / d[0]:.5f}   {d[2] / d[0]:.5f}')
    print('  (drift of a portal from 1 is about -2 (w_k - w_l)^2 / (N_eff + 8) per unit of ln lambda_N: 1/N-suppressed)')

    print('\nwhich weights keep the square under (*)?  d s_kl/dt = 0 at s = 1 needs w_k = w_l for every coupled pair:')
    for ww in ((1, 1, 1), (1, 0.548, 0.949), (1, 0.5, 1.0), (1, 0.48, 0.92), (1, 0.0, 1.0)):
        gg = rank_one(1.0, ww)
        with np.errstate(divide='ignore', invalid='ignore'):
            b = beta_g(gg, N)
        # rank-one test of the beta function itself: is beta tangent to the rank-one manifold?  Tangent vectors are
        # u w^T + w u^T; the normal part is what remains after removing them.
        wv = np.array(ww, float)
        P = np.eye(3) - np.outer(wv, wv) / (wv @ wv)
        normal = P @ b @ P
        print(f'  w = {ww}: normal part of beta (max abs) {np.abs(normal).max():.3e}, relative to beta {np.abs(normal).max() / np.abs(b).max():.3e}')

    print('\ngauge wave-function term (record FastBeta: (deg . gamma) c, gamma = Y2 - 3 C2 g^2): it multiplies each norm')
    print('  by its own factor, so it keeps a square a square and only moves the weights:')
    print('  d ln w_i / dt = -6 g^2 C2_i / 16 pi^2 per gauge factor (two legs per norm).')
    C2 = {'A (10,1,3)': 4.5 + 2.0, 'F (1,2,2)': 0.75 + 0.75, 'S (15,2,2)': 4.0 + 0.75 + 0.75}
    for g2 in (0.25, 0.30, 0.35):
        ra = -6 * g2 * C2['A (10,1,3)'] / K16
        print(f'  equal g^2 = {g2}: d ln(w_F/w_A)/dt = {-6 * g2 * C2["F (1,2,2)"] / K16 - ra:+.4f}, '
              f'd ln(w_S/w_A)/dt = {-6 * g2 * C2["S (15,2,2)"] / K16 - ra:+.4f} per e-fold (towards the ultraviolet)')
    print('  (illustration with equal couplings; the engine run sqo_beta.py uses the real g4, gL, gR and Yukawas)')
