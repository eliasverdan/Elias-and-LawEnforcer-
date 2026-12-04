"""Referee check: at kappa = 1.04 (a GW-LOST point), the radial profile V(s) - V0 along the canonical D5 ray at t*, with
the common mass M2 = m U(t*), for m around the reported loss point (0.530 m_tree). Question: does D5's radial minimum
disappear there, or does it rise above the origin's value (V - V0 >= 0) and persist? Uses the stored t* state only
(no flow is rerun). Imports the frozen modules unchanged (they verify their own prefixes)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os, sys, json, pathlib, time
os.environ['OPENBLAS_NUM_THREADS'] = '4'
os.environ['OMP_NUM_THREADS'] = '4'
os.environ['GW_SCRATCH'] = str(_REPO / "scratch/referee_scr")
NOTES = pathlib.Path(str(_REPO / "code/studies"))
sys.path.insert(0, str(NOTES/'vacuum_su16_gw_race_2026-10'/'working'))
import race_common as RC  # noqa: E402
import numpy as np  # noqa: E402
BC = RC.BC
T0 = time.time()
E = BC.setup()
Y0 = E['Y0']
del E
kap = '1.040000'
d = json.loads((NOTES/'q9_gw_2026-11-15'/'working'/f'tvr_C_{kap}_run1.json').read_text(encoding='utf-8'))
m_tree = d['tuning']['m_tree']
st = np.load(str(_REPO / "scratch/tvr_nodes") + kap + '/tstar.npz')
lam, Y, g, M, t = st['lam'], st['Y'], st['g'], st['M'], float(st['t'])
print('t*', t, 'stored', d['t_star'], 'loaded in', round(time.time() - T0), 's', flush=True)
L = BC.Lsparse(lam)
del lam
mu = float(np.exp(t))
rho_s = d['D5']['radial']['rho_eq']
s_s = np.sqrt(2)*rho_s
ND5 = BC.ND5
ss = s_s*np.exp(np.linspace(np.log(0.3), np.log(1.3), 401))
for frac in (0.0, 0.50, 0.5300, 0.5301, 0.54, 0.56, 0.58, 0.60, 0.62, 0.64, 0.66, 0.70):
    pot = BC.Pot80(L, Y, g, t, Y0, M2=frac*m_tree*M)
    V = pot.batch(ss[None, :]*ND5[:, None])[0] - pot.V0
    i = np.where((V[1:-1] < V[:-2]) & (V[1:-1] < V[2:]))[0] + 1
    r = BC.radial80(pot, ND5, mu)
    mins = [(round(ss[j]/s_s, 4), float(V[j])) for j in i]
    print(f"m = {frac:.4f} m_tree: local minima on [0.3, 1.3] s* (s/s*, V - V0): {mins}; radial80 GW {r['GW']} interior "
          f"{r['interior']} s/s* {r['s']/s_s:.4f} dV0 {r['dV0']:+.3e}", flush=True)
print('done in', round(time.time() - T0), 's')
