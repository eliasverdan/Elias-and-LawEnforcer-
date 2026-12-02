"""SO(10) 126: closed form  F = 13 + 32 tr rho^2 + |T|^2  (S = 16x16 symmetric matrix of the 126, rho = S S^dag,
T_ab = tr(S G_a^dag S G_b^dag) with G_a = 4 E_a the ten 'gamma' matrices normalised to tr G_a G_b^dag = 16 delta_ab),
checks of the equivalent inequality |T|^2 <= 32 (1 - tr rho^2), and the Hessian of F at the highest-weight vector."""
import sys
import numpy as np
sys.path.insert(0, '.')
sys.path.insert(0, '..')
import c5_126_matrix as m
from engine import F_and_grad, maximise

rng = np.random.default_rng(12)
np.set_printoptions(precision=5, suppress=True, linewidth=160)
Ts = m.T126
hw = m.P126.conj().T @ (m.B.conj().T @ np.kron(m.hw16, m.hw16)); hw /= np.linalg.norm(hw)


def closed(H):
    trr2, T2, Tm, rho = m.invariants(H)
    return 13 + 32 * trr2 + 256 * T2, trr2, 256 * T2          # T2 is in the E-normalisation; G = 4 E gives 256


print('Clifford check on the ten matrices G_a = 4 E_a:  G_a G_b^dag + G_b G_a^dag = 2 delta_ab  ->',
      max(np.abs(16 * (m.E[a] @ m.E[b].conj().T + m.E[b] @ m.E[a].conj().T) - 2 * (a == b) * np.eye(16)).max()
          for a in range(10) for b in range(10)))
worst = 0
for i in range(40):
    H = rng.normal(size=126) + 1j * rng.normal(size=126)
    if i % 3 == 1:
        H = H * (rng.random(126) < 0.08); H[rng.integers(126)] += 1
    if i % 3 == 2:
        H = hw + rng.choice([0.05, 0.3, 1.0]) * H / np.linalg.norm(H)
    H /= np.linalg.norm(H)
    Fd = F_and_grad(H, Ts)[0]
    Fc, trr2, T2 = closed(H)
    worst = max(worst, abs(Fd - Fc))
print('closed form F = 13 + 32 tr rho^2 + |T|^2 against the direct sum over generators: max |diff| on 40 points =', worst)
Fc, trr2, T2 = closed(hw)
print('highest weight: F =', Fc, ' tr rho^2 =', trr2, ' |T|^2 =', T2)

# the equivalent inequality: maximise R(H) = |T|^2 / (32 (1 - tr rho^2)); theorem <=> sup R <= 1
# F = 45 - 32 (1 - tr rho^2) (1 - R): maximise G_c = |T|^2 - c * 32 (1 - tr rho^2) = (F - 45) + (1 - c) 32 (1 - tr rho^2)
# through F and tr rho^2 (both have cheap gradients): sup R <= c  <=>  max G_c = 0.
Sbasis = (m.B @ m.P126)                                              # 256 x 126: H -> vec(S)


def trrho2_and_grad(H):
    S = (Sbasis @ H).reshape(16, 16)
    rho = S @ S.conj().T
    val = np.real(np.trace(rho @ rho))
    gS = 2 * rho @ S                                                 # d/d conj(S) of tr (S S^dag)^2
    return val, Sbasis.conj().T @ gS.ravel()


from scipy.optimize import minimize


def max_Gc(c, nstart=12, seeds=()):
    def f(v):
        H = v[:126] + 1j * v[126:]
        nrm = np.linalg.norm(H); Hn = H / nrm
        F, g, _ = F_and_grad(Hn, Ts)
        t, gt = trrho2_and_grad(Hn)
        val = (F - 45) + (1 - c) * 32 * (1 - t)
        gg = g - (1 - c) * 32 * 2 * gt                               # engine's g is 2 dF/dconj(H): match factor
        gg = gg - np.real(np.vdot(Hn, gg)) * Hn
        gg = gg / nrm
        return -val, -np.concatenate([gg.real, gg.imag])
    out = []
    for s in range(nstart):
        H0 = rng.normal(size=126) + 1j * rng.normal(size=126)
        if s < len(seeds):
            H0 = seeds[s] + 0.2 * H0 / np.linalg.norm(H0)
        r = minimize(f, np.concatenate([H0.real, H0.imag]), jac=True, method='L-BFGS-B',
                     options={'maxiter': 4000, 'gtol': 1e-10, 'ftol': 1e-15})
        H = r.x[:126] + 1j * r.x[126:]
        out.append((-r.fun, H / np.linalg.norm(H)))
    out.sort(key=lambda z: -z[0])
    return out


# gradient check
H = rng.normal(size=126) + 1j * rng.normal(size=126); H /= np.linalg.norm(H)
dH = rng.normal(size=126) + 1j * rng.normal(size=126); eps = 1e-6
t0, gt = trrho2_and_grad(H); t1, _ = trrho2_and_grad(H + eps * dH)
print('gradient check tr rho^2:', (t1 - t0) / eps, 2 * np.real(np.vdot(dH, gt)))
F0, g, _ = F_and_grad(H, Ts); F1, _, _ = F_and_grad(H + eps * dH, Ts)
print('gradient check F       :', (F1 - F0) / eps, np.real(np.vdot(dH, g)))

for c in [1.0, 0.8, 0.6, 0.55, 0.54, 0.5385, 0.53, 0.5, 0.4]:
    res = max_Gc(c, nstart=10, seeds=[hw])
    vals = np.round([r[0] for r in res], 6)
    Hb = res[0][1]
    Fc, trr2, T2 = closed(Hb)
    R = T2 / (32 * (1 - trr2)) if trr2 < 1 - 1e-9 else float('nan')
    print(f'c = {c}: max of |T|^2 - c 32(1 - tr rho^2) = {res[0][0]:+.6f}   distinct ends {np.unique(vals)}   '
          f'at the maximiser: F = {Fc:.4f}, tr rho^2 = {trr2:.5f}, |T|^2 = {T2:.5f}, R = {R:.5f}', flush=True)
print('7/13 =', 7 / 13)

# Hessian of F on the unit sphere at hw (real coordinates), by differences of the projected gradient
def proj_grad(H):
    F, g, _ = F_and_grad(H, Ts)
    return g - np.real(np.vdot(H, g)) * H, F


g0, F0 = proj_grad(hw)
print('\nhw: F =', F0, ' |projected gradient| =', np.linalg.norm(g0))
n = 252
Hess = np.zeros((n, n))
h = 1e-5
for k in range(n):
    e = np.zeros(126, complex)
    if k < 126:
        e[k] = 1
    else:
        e[k - 126] = 1j
    e = e - np.real(np.vdot(hw, e)) * hw
    Hp = hw + h * e; Hp /= np.linalg.norm(Hp)
    Hm = hw - h * e; Hm /= np.linalg.norm(Hm)
    dg = (proj_grad(Hp)[0] - proj_grad(Hm)[0]) / (2 * h)
    Hess[:, k] = np.concatenate([dg.real, dg.imag])
Hess = 0.5 * (Hess + Hess.T)
ev = np.sort(np.linalg.eigvalsh(Hess))
vals, counts = np.unique(np.round(ev, 2), return_counts=True)
print('Hessian eigenvalues at hw (value x multiplicity):', ', '.join(f'{v:g} x {c}' for v, c in zip(vals, counts)))
print('zero modes expected: 21 (orbit) + 1 (radial) = 22; number of |ev| < 1e-3:', int(np.sum(np.abs(ev) < 1e-3)))
