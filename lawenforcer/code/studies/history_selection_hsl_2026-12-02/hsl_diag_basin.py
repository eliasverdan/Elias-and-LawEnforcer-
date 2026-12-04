"""HSL post-run diagnostic (NOT frozen, NOT scored; disclosed in REPORT_HSL.txt): how wide is the D5 basin along the
light doublet at x = 1 and x = 2 under the frozen quench (L-BFGS on V_F at H = 0)? Start y_fv + a y_light (the tuned
massless doublet direction at D5), and y_fv + a u for a random doublet direction u, for a few amplitudes a."""
import os, sys, pathlib, math, time, json, hashlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.argv = [sys.argv[0]]
import importlib.util
spec = importlib.util.spec_from_file_location('hsl', HERE / 'hsl.py'); H = importlib.util.module_from_spec(spec)
spec.loader.exec_module(H)
out = {}
xs = [float(v) for v in os.environ.get('HSL_DIAG_X', '1,2').split(',')]
for x in xs:
    P, tun = H.physics_setup(x)
    M = H.Model(P)
    np = H.np
    rng = np.random.default_rng(7)
    u = np.zeros(M.D); u[2:] = rng.normal(size=M.D - 2); u /= np.linalg.norm(u)
    rows = []
    for name, dvec in (('light', P.y_light), ('random_doublet', u)):
        for a in (0.003, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2):
            c = M.classify(M.y_fv + a * dvec)
            rows.append(dict(dir=name, a=a, cls=c['cls'], ratio=c['ratio']))
            H.log(f'x {x} {name} a {a}: {c["cls"]} (V/Vfv {c["ratio"]:+.4f})')
    out[str(x)] = rows
    (HERE / 'hsl_diag_basin.json').write_text(json.dumps(out, indent=1), encoding='utf-8', newline='\n')
