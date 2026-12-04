"""Patch e3f_bands.py: the N2 --direct=<k1,k2,...> mode (E3F N9): RC at each kappa on its direct flow (n_RK4 = 2), and,
when the five interpolation nodes exist, the interpolated RC at the same kappa for comparison."""
import pathlib
W = pathlib.Path(__file__).resolve().parents[1]
p = W / 'e3f_bands.py'
s = p.read_bytes().decode('utf-8')
reps = [
    ("KREF_ONLY = '--kref-only' in sys.argv\n",
     "KREF_ONLY = '--kref-only' in sys.argv\n"
     "DIRECT = [float(x) for a in sys.argv if a.startswith('--direct=') for x in a.split('=', 1)[1].split(',')]\n"),
    ("TAG = f'{TREAT}_{CFG}' + ('_alt' if ALT else '') + ('_kref' if KREF_ONLY else '')",
     "TAG = f'{TREAT}_{CFG}' + ('_alt' if ALT else '') + ('_kref' if KREF_ONLY else '') + ('_direct' if DIRECT else '')"),
    ("    def __init__(self, name):\n        self.name = name\n",
     "    def __init__(self, name, nodes=None):\n        self.name = name\n"),
    ("            self.nodes = [C.KAP_REF] if KREF_ONLY else NODES\n",
     "            self.nodes = nodes if nodes is not None else ([C.KAP_REF] if KREF_ONLY else (DIRECT or NODES))\n"),
    ("        if KREF_ONLY:\n            assert abs(k - C.KAP_REF) < 1e-12\n            return np.array([1.0])\n        return lagrange(k)\n",
     "        if self.nodes != NODES:                       # kappa_ref-only or direct flows: no interpolation\n"
     "            v = np.array([1.0 if abs(kk - k) < 1e-12 else 0.0 for kk in self.nodes])\n"
     "            assert v.sum() == 1.0, (k, self.nodes)\n"
     "            return v\n"
     "        return lagrange(k)\n"),
    ("def run(name):\n    if KREF_ONLY:\n        return run_kref(name)\n",
     "def run_direct(name):\n"
     "    S = Setup(name)\n"
     "    rec = dict(family=S.fd, r_w=S.r_w, points={}, interpolated={})\n"
     "    OUT['textures'][name] = rec\n"
     "    Si = None\n"
     "    if all((S.d / f'N2_k{k:.4f}_n2_H.npy').exists() for k in NODES):\n"
     "        Si = Setup(name, nodes=NODES)\n"
     "    for k in DIRECT:\n"
     "        r = S.rc(k)\n"
     "        rec['points'][f'{k:.7f}'] = r\n"
     "        line = f'{name} {TAG} direct ' + summary(r)\n"
     "        if Si is not None:\n"
     "            ri = Si.rc(k)\n"
     "            rec['interpolated'][f'{k:.7f}'] = ri\n"
     "            line += f\" | interpolated: RC {ri['RC']}, V_D5-V(0) {ri.get('dV0', float('nan')):+.3e}\"\n"
     "        log(line)\n"
     "        dump()\n"
     "\n"
     "\n"
     "def run(name):\n"
     "    if KREF_ONLY:\n"
     "        return run_kref(name)\n"
     "    if DIRECT:\n"
     "        return run_direct(name)\n"),
]
for o, n in reps:
    assert s.count(o) == 1, o[:70]
    s = s.replace(o, n)
p.write_bytes(s.encode('utf-8'))
print('ok')
