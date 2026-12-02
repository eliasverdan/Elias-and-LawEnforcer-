# Referee check 2 of section 9. (a) With the six masses held at their central values (0.1 per cent), what is the
# smallest |V_ub| the complex ring texture can reach, with and without |V_us|, |V_cb| also held?  This tests the
# analytic bound |V_ub| >~ delta_d - delta_u - theta_u |V_cb|.  (b) The fit of the note repeated with the
# uncertainties of the source table (Xing-Zhang-Zhou 2008, symmetrised) instead of the note's tolerances, and
# with PDG 2024 mixing values at M_Z.
import sys, numpy as np
from scipy.optimize import least_squares
NST = int(sys.argv[1]) if len(sys.argv) > 1 else 300
def tex(y2, y1, y0): return np.array([[y2, y1, y0], [y1, y0, 0], [y0, 0, 0]], dtype=complex)
def obs(x):
    x = np.clip(x, -40, 40); a = np.exp(x[:6]); ph = x[6:9]
    Yu = tex(a[0], a[1], a[2] * np.exp(1j * ph[0])); Yd = tex(a[3], a[4] * np.exp(1j * ph[1]), a[5] * np.exp(1j * ph[2]))
    su, Uu = np.linalg.eigh(Yu @ Yu.conj().T); sd, Ud = np.linalg.eigh(Yd @ Yd.conj().T); V = Uu.conj().T @ Ud
    J = np.imag(V[0, 1] * V[1, 2] * np.conj(V[0, 2]) * np.conj(V[1, 1]))
    return np.sqrt(np.abs(np.concatenate([su, sd])) + 1e-300), np.abs([V[0, 1], V[1, 2], V[0, 2]]) + 1e-300, J
def starts(d, nst, seed):
    rng = np.random.default_rng(seed); mu, md = d['m'][:3], d['m'][3:]
    base = np.log([mu[2], np.sqrt(mu[1] * mu[2]), (mu[0] * mu[1] * mu[2]) ** (1 / 3), md[2], np.sqrt(md[1] * md[2]), (md[0] * md[1] * md[2]) ** (1 / 3)])
    for t in range(nst):
        yield np.concatenate([base + rng.normal(scale=0.8, size=6), rng.uniform(0, 2 * np.pi, size=3)])
def best_of(fun, d, nst, seed):
    best = None
    for x0 in starts(d, nst, seed):
        r = least_squares(fun, x0, method='trf', x_scale='jac', xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=3000)
        if best is None or r.cost < best.cost: best = r
    return best
M = {'M_Z': [1.27e-3, 0.619, 171.7, 2.9e-3, 0.055, 2.89], '2e16GeV': [0.48e-3, 0.235, 74.0, 1.14e-3, 0.022, 1.0]}
Vn = {'M_Z': [0.2250, 0.0411, 0.00370], '2e16GeV': [0.2250, 0.0360, 0.00325]}
print('(a) masses held at central values (0.1%): smallest reachable |V_ub|')
for name in M:
    d = dict(m=M[name], V=Vn[name])
    def f1(x):       # masses fixed, minimise |V_ub| alone
        m, V, J = obs(x); return np.concatenate([np.log(m / np.array(d['m'])) / 1e-3, [V[2] / 1e-4]])
    def f2(x):       # masses, |V_us|, |V_cb| fixed (1%), minimise |V_ub|
        m, V, J = obs(x); return np.concatenate([np.log(m / np.array(d['m'])) / 1e-3, np.log(V[:2] / np.array(d['V'][:2])) / 1e-2, [V[2] / 1e-4]])
    r = best_of(f1, d, NST, 21); m, V, J = obs(r.x)
    print(f'  {name}: masses only:           min |V_ub| = {V[2]:.5f}  (then |V_us| {V[0]:.4f}, |V_cb| {V[1]:.4f}); mass residual max {abs(np.log(m / np.array(d["m"]))).max():.1e}')
    r = best_of(f2, d, NST, 22); m, V, J = obs(r.x)
    print(f'  {name}: masses, V_us, V_cb:   min |V_ub| = {V[2]:.5f}  (|V_us| {V[0]:.4f}, |V_cb| {V[1]:.4f}; observed |V_ub| {d["V"][2]}); mass residual max {abs(np.log(m / np.array(d["m"]))).max():.1e}')
    mu, md = d['m'][:3], d['m'][3:]; du = (mu[0] * mu[1] / mu[2] ** 2) ** (1 / 3); dd = (md[0] * md[1] / md[2] ** 2) ** (1 / 3)
    eu = np.sqrt(mu[1] / mu[2] + du); th = eu * du / (mu[1] / mu[2])
    print(f'        analytic: delta_d {dd:.4f}, delta_u {du:.4f}, max |theta_u| {th:.3f}: |V_ub| >~ {dd - du - th * d["V"][1]:.4f}')
print('(b) fit with the uncertainties of the source table (XZZ 2008, symmetrised relative errors) and the note observables')
relX = np.array([0.36, 0.14, 0.017, 0.42, 0.28, 0.031]); relV = np.array([0.01, 0.04, 0.08]); relJ = 0.08
cases = {'M_Z, note mixing values': dict(m=M['M_Z'], V=[0.2250, 0.0411, 0.00370], J=3.1e-5),
         'M_Z, PDG 2024 mixing values': dict(m=M['M_Z'], V=[0.22501, 0.04183, 0.003732], J=3.12e-5),
         '2e16 GeV, note mixing values': dict(m=M['2e16GeV'], V=[0.2250, 0.0360, 0.00325], J=2.4e-5)}
for name, d in cases.items():
    def f(x):
        m, V, J = obs(x)
        return np.concatenate([np.log(m / np.array(d['m'])) / relX, np.log(V / np.array(d['V'])) / relV, [(abs(J) - d['J']) / (relJ * d['J'])]])
    r = best_of(f, d, NST, 31); m, V, J = obs(r.x)
    print(f'  {name}: chi^2 = {2 * r.cost:.2f}; masses fitted/observed {np.round(m / np.array(d["m"]), 3)}; |V_us| {V[0]:.4f} |V_cb| {V[1]:.4f} |V_ub| {V[2]:.5f} J {J:.2e}')
    print(f'        pulls: {np.round(f(r.x), 2)}')
