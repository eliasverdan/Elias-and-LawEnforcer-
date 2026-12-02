"""Development smoke test after the author's decisions (synthetic only)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import os
import sys
import py_compile
os.environ['BAUL_DRY'] = '1'
SC = str(_REPO / "code/scripts")
sys.path.insert(0, SC)
for f in ('baul_common.py', 'baul_controls.py', 'baul_run.py'):
    compile(open(os.path.join(SC, f), encoding='utf-8').read(), f, 'exec')
import baul_controls as C
L, B, np = C.L, C.B, C.np
print('VT_CEIL %.16e VT_HI_L %.16f SIN2_PERT %.16f' % (L.VT_CEIL, L.VT_HI_L, L.SIN2_PERT))
print('doublet at ceiling', L.doublet_of(L.VT_CEIL))
mine, other = L.scan_seed_sets()
print('seeds', len(mine), 'overlap', len(mine & other))
print('jobs', [(s[0], s[1], s[2], s[5]) for s in L.job_specs()])
print('V6-L seeds', min(L.expected_seeds(5, 0, 'H1')), max(L.expected_seeds(5, 0, 'H2')))
L.install('L', 'f1')
card = B.Card('probe', 'C', history='H2', **L.synth_kw())
print('V6-L classes', card.classes)
u = np.random.default_rng(1).uniform(size=(4, card.dim))
p = card.point(u, card.classes[3])
print('V6-L chart |vt|', np.abs(p['vt']), 'arg/pi', np.angle(p['vt']) / np.pi, 'window', p['window'])
L.restore()
print('restored', L.is_restored())
r2 = C.c2()
print('C2', r2['pass_'])
