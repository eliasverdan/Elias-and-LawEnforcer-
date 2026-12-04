"""Development smoke test of e3f_common (no engine beta calls; not a cited run)."""
import sys, pathlib, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import numpy as np
import e3f_common as C
import e2e_common as EC
import ro_common as RC
t0 = time.time()
print('protocol sha', C.protocol_sha())
for n in ['P-H', 'P-U', 'A(0.1)', 'A(0.25)', 'A(0.5)', 'A(1)', 'B(0)', 'B(0.5)', 'T2(0)', 'T2(0.023)', 'X3']:
    fd = C.family_data(n)
    print(n, 'fhat', np.round(fd['fhat'], 5).tolist(), 'rho %.5f c %.5f trYM2/g2 %.4f lam_S %.5f' % (fd['rho_M'], fd['c'], fd['trYM2_over_g2'], fd['lam_S']))
Y16 = C.yukawa16()
print('convention', C.CONV)
Y = C.yukawa48(C.E3, C.E3)
Yb = Y.reshape(80, 2, 8, 3, 2, 8, 3)
print('P-H Y48 family-3 block == Y16:', np.max(np.abs(Yb[:, :, :, 2, :, :, 2] - Y16.reshape(80, 2, 8, 2, 8))))
rng = np.random.default_rng(5)
F, D, _ = C.texture('T2(0)')
Y = C.yukawa48(F, D)
print('T2(0) invariance', RC.invariance_residual(Y, C.MODEL.theta, C.tauF48(), rng))
Gam = np.real(np.einsum('aij,bij->ab', np.conj(Y), Y))
print('T2(0) Gamma dev', np.max(np.abs(Gam - 4*C.GSQ*np.eye(80))))
YM, res = C.majorana_family_matrix(Y)
print('T2(0) YM read back vs sqrt8 g F:', np.max(np.abs(YM - np.sqrt(8)*C.G_COUP*F)), 'resid', res)
print('symmetric', np.max(np.abs(Y - np.transpose(Y, (0, 2, 1)))))
print(f'{time.time()-t0:.1f} s')
