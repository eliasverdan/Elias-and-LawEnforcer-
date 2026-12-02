_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, time, math, pathlib, pickle
sys.dont_write_bytecode = True
GLM = pathlib.Path(str(_REPO / "code/studies/gl_mechanisms_2026-11-06"))
sys.path.insert(0, str(GLM / 'glhs'))
import numpy as np
import glhs_lib as G
hs = G.HS(); ev = G.Evaluator(hs); st = G.Setting(0.2, 'H')
LB = 3e15
cfg = tuple(float(x) for x in sys.argv[1:3]); fn = sys.argv[3]
mp = pickle.load(open(fn, 'rb'))
ips = {'spline': G.Interp(mp, 0), 'local': G.InterpLocal(mp, 0)}
rng = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 else 5)
res = {k: [] for k in ips}
for _ in range(int(sys.argv[5]) if len(sys.argv) > 5 else 60):
    y = float(rng.uniform(0.1, 1.95)); s = float(10 ** rng.uniform(math.log10(0.004), math.log10(2.0)))
    r = ev.at(st, LB, cfg, y, s, want_gw=False)
    if not r['adm']: continue
    ex = np.array(list(r['Mu']) + list(r['Md']))
    Mu_e = tuple(np.array([x]) for x in r['Mu']); Md_e = tuple(np.array([x]) for x in r['Md'])
    for k, ip in ips.items():
        if ip.t_ok(np.array([y]), np.array([s]))[0] < math.log(LB) + 0.02: continue
        Mu_i, Md_i = ip.blocks(np.array([y]), np.array([s]))
        iv = np.array([x[0] for x in Mu_i + Md_i])
        if not np.isfinite(iv).all(): continue
        e = np.abs(iv - ex)
        d = {}
        for sig in (1, -1):
            ci = G.conditions(Mu_i, Md_i, np.array([y]), np.array([s]), sig)
            ce = G.conditions(Mu_e, Md_e, np.array([y]), np.array([s]), sig)
            if not ce['ok'][0]: continue
            d[sig] = (abs(ci['RG'][0] - ce['RG'][0]), abs(ci['S1_margin'][0] - ce['S1_margin'][0]), abs(ci['Enorm'][0] - ce['Enorm'][0]))
        res[k].append((float(e.max()), float(e.max() / np.abs(ex).max()), y, s, r['t_ok'] - math.log(LB), d))
for k in ips:
    R = res[k]
    if not R: print(k, 'no points'); continue
    R.sort(key=lambda t: -t[0])
    print(f'{k}: n {len(R)}; max abs entry err {R[0][0]:.2e} (rel {R[0][1]:.2e}) at y {R[0][2]:.3f} s {R[0][3]:.4f} dist {R[0][4]:.3f}; median abs {np.median([t[0] for t in R]):.2e}')
    rg = max([max(v[0] for v in t[5].values()) for t in R if t[5]] or [0]); s1 = max([max(v[1] for v in t[5].values()) for t in R if t[5]] or [0]); ee = max([max(v[2] for v in t[5].values()) for t in R if t[5]] or [0])
    print(f'   derived: max |dR_G| {rg:.2e}, |dS1 margin| {s1:.2e}, |d|E|| {ee:.2e}')
    for t in R[:6]:
        print(f'   abs {t[0]:.2e} rel {t[1]:.2e} y {t[2]:.3f} s {t[3]:.4f} dist {t[4]:.3f}')
