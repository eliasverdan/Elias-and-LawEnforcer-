"""Referee check R4 (CB): the size of the light-heavy mixing that the projected heavy blocks drop (deviation D3, and the
record's V1_heavy_E convention it extends).

D3 says the light-heavy tree mixing is O(one loop). That holds at h = 0. Along h, Ms(s, h) mixes light and heavy states
through 2 s h Hx and h^2 Hr, which are tree-sized. In the hard region a mixing block X between a heavy state a (m^2 M_a)
and a massless light state l adds, at one loop (MS-bar, units of mu; derived from the second-order eigenvalue shift,
or from int 1/(k^2 (k^2 + M^2)) = -J(M)/M):
    scalars: V1_mix = (1/32 pi^2) sum_al X_al^2 (ln M_a - 1);   vectors: (3/32 pi^2) sum_al X_al^2 (ln M_a - 1/3).
The record's V1 (heavy only) and CB's V2 (D3) both leave these out. This script evaluates V1_mix on the plane, with the
heavy bases of the projected blocks at (s, h), and applies cb_run's formula-(b) stencils to it alone (m_t^2 fixed at the
one-loop tuning). It reports dB, dK, dLam and the first-order shift of lambda = 4 [Lam - K^2/(4 B)]:
    dlambda = 4 dLam - 2 (K/B) dK + (K/B)^2 dB.
Also the h = 0 mixing (the size D3 calls O(one loop)).
Usage: py -3.11 ref_cb_mix.py <k> <fac>    (stdout only)

EXPECTED OUTCOME (written before the first run): no prior; if |dlambda| < 0.003 (the protocol's method-control
tolerance) the projection is harmless at one loop; otherwise it is a limitation of the record's convention that D3
inherits, of the size printed.
"""
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import cb_run as RUN   # noqa: E402

L = RUN.L
K16 = 16 * math.pi ** 2
t0 = time.time()
k = int(sys.argv[1]); fac = float(sys.argv[2])
sol = RUN.pick(k); rec = sol['rec']; st, lN = RUN.setting_of(sol)
rr = RUN.ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
mu, c, g, fam, r, E, v_ext, dl_mf = RUN.scale_setup(rr, rec, st, fac)
P = L.PlanePotential(RUN.cp, c, g, fam, r, E, 0.0, two_loop=False)
P.state = 0
one = RUN.one_loop(P, v_ext / mu, mu, dl_mf)
s1 = one['s0']
print(f'R4 point {k}, mu {fac:g} mend: s1 {s1:.8f}, m_t^2 {P.mt2:+.6e}; one loop B {one["B_eff"]:.6f} K {one["K_eff"]:.6f}'
      f' Lam {one["Lam_eff"]:.6f} lambda {one["lam"]:+.6f}  ({time.time() - t0:.0f} s)', flush=True)
UL, Qs, ULv, Qv = P.UL, P.Qs, P.ULv, P.Qv
print(f'  light scalars {UL.shape[1]}, heavy scalars {Qs.shape[1]}, light vectors {ULv.shape[1]}, heavy vectors {Qv.shape[1]}')


def mix_parts(s, h):
    Ms = P.Ms(s, h)
    wh, Vh = np.linalg.eigh(Qs.T @ Ms @ Qs)
    X = (Qs @ Vh).T @ Ms @ UL
    Mv = P.Mv(s, h)
    wv, Wv = np.linalg.eigh(Qv.T @ Mv @ Qv)
    XV = (Qv @ Wv).T @ Mv @ ULv
    return wh, X, wv, XV


def Vmix(s, h):
    wh, X, wv, XV = mix_parts(s, h)
    vs = float(np.sum((X ** 2).sum(axis=1) * (np.log(np.abs(wh)) - 1.0))) / (2 * K16)
    vv = 3.0 * float(np.sum((XV ** 2).sum(axis=1) * (np.log(np.abs(wv)) - 1.0 / 3.0))) / (2 * K16)
    return vs + vv, vs, vv


wh, X0, wv, XV0 = mix_parts(s1, 0.0)
i = np.unravel_index(np.argmax(np.abs(X0)), X0.shape)
print(f'  h = 0 mixing: max |X0| {np.abs(X0).max():.3e} s.t. heavy m^2 there {wh[i[0]]:.4e} (units mu^2; s1^2 = {s1 * s1:.4f});'
      f' sum X0^2/M^2 over heavy {float(np.sum((X0 ** 2).sum(axis=1) / np.abs(wh))):.3e}; vectors max |XV0| {np.abs(XV0).max():.2e}')
X1 = (Qs @ np.linalg.eigh(Qs.T @ P.Ms(s1, 0.0) @ Qs)[1]).T @ (2 * P.Hx) @ UL
X2 = (Qs @ np.linalg.eigh(Qs.T @ P.Ms(s1, 0.0) @ Qs)[1]).T @ P.Hr @ UL
print(f'  O(s h) block 2 Hx: max |X1| {np.abs(X1).max():.3e}; O(h^2) block Hr: max |X2| {np.abs(X2).max():.3e};'
      f' heavy m^2/s1^2 range {wh.min() / s1 ** 2:.4f} .. {wh.max() / s1 ** 2:.4f}')
dK_an = float(np.sum((X1 ** 2).sum(axis=1) * np.log(wh))) / (2 * K16)
dL_an = float(np.sum((X2 ** 2).sum(axis=1) * (np.log(wh) - 1.0))) / (2 * K16)
print(f'  analytic leading pieces (scalars): dK = {dK_an:+.4e}, dLam = {dL_an:+.4e}')
# per light direction: which light states carry the O(s h) mixing
contrib = (X1 ** 2 * np.log(wh)[:, None]).sum(axis=0) / (2 * K16)
print('  dK by light basis column (UL from svd; not labelled): ' + ' '.join(f'{x_:+.1e}' for x_ in contrib))

# formula-(b) stencils on Vmix alone (cb_run.formula_b), m_t^2 fixed
x0 = s1 * s1; dx = 2e-3 * x0


def Vx(x):
    return Vmix(math.sqrt(x), 0.0)[0]


def m2h(x):
    s = math.sqrt(x); f0 = Vmix(s, 0.0)[0]
    def sd(e):
        return (Vmix(s, e)[0] - 2 * f0 + Vmix(s, -e)[0]) / (e * e)
    dh = 1e-3 * s1
    return (4 * sd(dh) - sd(2 * dh)) / 3


dB = 0.5 * (Vx(x0 + dx) - 2 * Vx(x0) + Vx(x0 - dx)) / dx ** 2
dK = 0.5 * (m2h(x0 + dx) - m2h(x0 - dx)) / (2 * dx)
ts = np.array([0.01, 0.015, 0.02, 0.025, 0.03, 0.035]) * s1
f0 = Vmix(s1, 0.0)[0]
yy = np.array([Vmix(s1, t)[0] - f0 for t in ts])
Xf = np.vstack([ts ** 2, ts ** 4, ts ** 6]).T
co, *_ = np.linalg.lstsq(Xf, yy, rcond=None)
dLam = float(co[1])
Kb, Bb = one['K_eff'], one['B_eff']
dlam = 4 * dLam - 2 * (Kb / Bb) * dK + (Kb / Bb) ** 2 * dB
_, vs0, vv0 = Vmix(s1, 0.0)
print(f'  stencils on V1_mix: dB {dB:+.4e} (B {Bb:.5f}), dK {dK:+.4e} (K {Kb:.5f}), dLam {dLam:+.4e} (Lam {one["Lam_eff"]:.5f});'
      f' V1_mix(s1, 0) scalars {vs0:+.3e} vectors {vv0:+.3e}')
print(f'  first-order shift of lambda: {dlam:+.5f}  (4 dLam {4 * dLam:+.5f}; -2 K/B dK {-2 * Kb / Bb * dK:+.5f};'
      f' (K/B)^2 dB {(Kb / Bb) ** 2 * dB:+.5f})  ({time.time() - t0:.0f} s)', flush=True)
