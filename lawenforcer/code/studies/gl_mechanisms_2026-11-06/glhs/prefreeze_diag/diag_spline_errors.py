_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, time, math, pathlib, pickle
sys.dont_write_bytecode = True
GLM = pathlib.Path(str(_REPO / "code/studies/gl_mechanisms_2026-11-06"))
sys.path.insert(0, str(GLM / 'glhs'))
import numpy as np
import glhs_lib as G
hs = G.HS(); ev = G.Evaluator(hs); st = G.Setting(0.2, 'H')
LB = 3e15
cfg = tuple(float(x) for x in sys.argv[1:3])
fn = f'ne_map_{cfg[0]}_{cfg[1]}.pkl'
if pathlib.Path(fn).exists():
    mp = pickle.load(open(fn, 'rb'))
else:
    t0 = time.time(); mp = G.build_map(ev, st, [(LB, cfg)]); print('map', time.time() - t0, flush=True)
    pickle.dump(mp, open(fn, 'wb'))
adm = mp['adm'][:, :, 0]
print('admissible grid (rows y, cols s):')
for i, y in enumerate(mp['yg']):
    print(f'  y {y:4.2f} ' + ''.join('#' if a else '.' for a in adm[i]), flush=True)
print('t_ok - lnLb per grid point (first 6 cols):')
ip = G.Interp(mp, 0)
rng = np.random.default_rng(5)
rows = []
for _ in range(70):
    y = float(rng.uniform(0.1, 1.95)); s = float(10 ** rng.uniform(math.log10(0.004), math.log10(2.0)))
    tk = float(ip.t_ok(np.array([y]), np.array([s]))[0]) - math.log(LB)
    if tk < 0.05: continue
    r = ev.at(st, LB, cfg, y, s, want_gw=False)
    if not r['adm']: continue
    Mu_i, Md_i = ip.blocks(np.array([y]), np.array([s]))
    e = np.abs(np.array([x[0] for x in Mu_i + Md_i]) - np.array(list(r['Mu']) + list(r['Md'])))
    scale = np.abs(np.array(list(r['Mu']) + list(r['Md']))).max()
    rows.append((float(e.max() / scale), y, s, tk, int(np.argmax(e)), r['t_ok'] - math.log(LB)))
rows.sort(reverse=True)
for rr in rows[:15]:
    print('  relerr %.2e at y %.3f s %.4f  t_ok-lnLb interp %.3f exact %.3f  worst entry %d' % (rr[0], rr[1], rr[2], rr[3], rr[5], rr[4]), flush=True)
print('median relerr', np.median([r[0] for r in rows]), 'n', len(rows))
