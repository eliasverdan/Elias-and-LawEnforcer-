"""Computation CB, diagnostic: V2's dependence on h at the one-loop vacuum, at point k and scale fac x mend. Written after
run 1 gave wild two-loop Lam_eff (-15 to -126) and an unconverged tuning at points 1, 3, 5. Prints the low scalar spectrum
with each state's light weight (overlap with the light subspace UL), and V2's parts, the light count and the tachyon flag
at a ladder of h. No physics claim of its own.

RUN 2 (after deviation D3): EXPECTED OUTCOME (written before it): the light count stays 14 at every h; V2's change is
smooth: (V2(h) - V2(0))/h^2 tends to a constant as h -> 0 (corrections ~ h^2), with no jump.

Usage: py -3.11 cb_hprofile.py <k> <fac>    Output: stdout (cb_hprofile_<k>_<fac>_run<N>_output.txt).
"""
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cb_run as RUN   # noqa: E402

L = RUN.L
k = int(sys.argv[1]); fac = float(sys.argv[2])
sol = RUN.pick(k); rec = sol['rec']; st, lN = RUN.setting_of(sol)
rr = RUN.ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
mu, c, g, fam, r, E, v_ext, dl_mf = RUN.scale_setup(rr, rec, st, fac)
P = L.PlanePotential(RUN.cp, c, g, fam, r, E, 0.0, two_loop=True)
P.state = 0
one = RUN.one_loop(P, v_ext / mu, mu, dl_mf)
s0 = one['s0']
print(f'point {k}, mu {fac:g} mend: one-loop s0 {s0:.8f}, m_t^2 {P.mt2:+.6e} (m_t^2/s0^2 {P.mt2 / s0 ** 2:+.4f})', flush=True)
for h in (0.0, 0.005 * s0):
    m2, O = np.linalg.eigh(P.Ms(s0, h))
    wL = np.sum((P.UL.T @ O) ** 2, axis=0)
    idx = np.argsort(np.abs(m2))[:26]
    print(f' h/s0 = {h / s0:.3f}: the 26 scalar m^2 nearest zero (m^2/s0^2, light weight):', flush=True)
    print('   ' + '  '.join(f'{m2[i] / s0 ** 2:+.3e}({wL[i]:.2f})' for i in sorted(idx, key=lambda i: m2[i])), flush=True)
    mv2, Nv = np.linalg.eigh(P.Mv(s0, h))
    print(f'   vector m^2/s0^2: ' + ' '.join(f'{x / s0 ** 2:.3e}' for x in mv2), flush=True)
base = None
for e in (0.0, 5e-4, 1e-3, 2e-3, 5e-3, 1e-2, 2e-2, 3.5e-2):
    h = e * s0
    v2, p = P.V2g(s0, h, parts=True)
    v2s = P.V2(s0, h)
    v1 = P.V1(s0, h); v0 = P.V0(s0, h)
    if base is None:
        base = (v0, v1, v2)
    d0, d1, d2 = v0 - base[0], v1 - base[1], v2 - base[2]
    extra = f'  dV2/h^2 {d2 / h ** 2:+.4e}  dV2/h^4 {d2 / h ** 4:+.4e}  d(V0+V1)/h^4 {(d0 + d1) / h ** 4:+.4e}' if h > 0 else ''
    print(f' h/s0 {e:.4f}: V2g {v2:+.12e} (per-state V2 {v2s:+.12e})  light S {p["n_light_S"]} V {p["n_light_V"]}'
          f'  tachyon {p["tachyon_min_m2"]:+.3e}  levels {p["n_levels_S"]}/{p["n_levels_V"]}{extra}', flush=True)
    print('    parts: ' + '  '.join(f'{kk} {p[kk] / L.K16 ** 2:+.8e}' for kk in ('SSS', 'SS', 'VS', 'SSV', 'VVS', 'gauge', 'FFS', 'FFbarS', 'FFV', 'FFbarV')),
          flush=True)
