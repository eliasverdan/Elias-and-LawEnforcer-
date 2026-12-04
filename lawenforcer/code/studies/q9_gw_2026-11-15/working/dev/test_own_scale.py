"""Dev test (not cited): tvr_check.own_scale on dev run 2's saved node states at kappa = 1.053 (the below_00 file is
moved aside so that the extension path runs again). Usage: TVR_DEV=1 python dev/test_own_scale.py"""
import sys
import json
import pathlib
import shutil
HERE = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
import tvr_check as T  # noqa: E402
import numpy as np  # noqa: E402
nd = T.SCR/'tvr_nodes'/'1.053000'
b = nd/'below_00.npz'
if b.exists():
    shutil.move(str(b), str(nd/'below_00_dev2.npz'))
d = json.loads((HERE/'tvr_C_1.053000_rundev2.json').read_text(encoding='utf-8'))
nodes = []
for f in sorted(nd.glob('node_*.npz')) + [nd/'tstar.npz']:
    nodes.append(dict(t=float(np.load(f)['t']), file=str(f)))
E = T.BC.setup()
m0 = d['tuning']['m_tune']
rho = d['D5']['radial']['rho_eq']
t_s = d['t_star']
own, res = T.own_scale(E['eng'], nodes, nd, t_s, rho, m0, E['Y0'], print)
print('own', own, {k: v for k, v in res.items() if k in ('label', 't', 'below_tstar', 'clamped_tv', 'extension_below_tstar', 'bisections')})
print('dev2 had', d['own_scale']['t'])
