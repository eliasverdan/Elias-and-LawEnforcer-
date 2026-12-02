"""Dev unit test (not a DIP run): dip_structure S5 (heavy scalars), plus a check that the batched I_MM equals
dip_common.imm.  Nothing is written outside this folder."""
import sys, pathlib, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'scripts'))
import dip_structure as S  # noqa: E402
import dip_common as C  # noqa: E402
import numpy as np  # noqa: E402

t00 = time.time()
rng = np.random.default_rng(3)
Hs = np.array([S.rand_103(rng) + np.tensordot(S.cn(rng, 6), S.B61A, axes=1) for _ in range(5)])
b = S.imm_batch(Hs)
ref = np.array([C.imm(H) for H in Hs])
print('batched I_MM vs dip_common.imm: max rel %.1e' % np.max(np.abs(b - ref) / np.abs(ref)))
# exactness of the stencil on a known quartic: Tr H^dag H = s/2 with s = x.x over the 72 H coordinates, so
# f = (Tr H^dag H)^2 = s^2/4 has Hessian s I + 2 x x^T
lay = S.S5Layout(True, True)
x0 = rng.standard_normal(lay.n) * 0.7
T = S.exact_hessians(lay, {'test': lambda f: S._tr_dag(f['H'], f['H']) ** 2}, x0)
xs = x0[:72]
Hex = np.zeros((lay.n, lay.n))
Hex[:72, :72] = (xs @ xs) * np.eye(72) + 2 * np.outer(xs, xs)
print('stencil Hessian of (Tr H^dag H)^2 vs analytic: max |diff| %.1e' % np.max(np.abs(T['test']['H'].real - Hex)))
r = S.run_s5(S._Ctx())
print('S5 label:', r['label'], ' [%.0f s]' % (time.time() - t00))
