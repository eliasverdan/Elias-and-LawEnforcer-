"""Dev unit test (not a DIP run): dip_structure field model, S1(h) tables (N_f = 1), S2, S3(b), S3(c), S7, S8, S10.
fst_check2 is imported with its cwd in this folder's scratch/.  Nothing is written outside this folder."""
import sys, pathlib, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'scripts'))
import dip_structure as S  # noqa: E402
import dip_common as C  # noqa: E402
import numpy as np  # noqa: E402

t00 = time.time()
C.import_fst_check2(scratch=HERE / 'scratch', log=lambda *a: None)
ctx = S._Ctx()
g1 = C.make_geometry('abstract', 1)
rows = S.s1h_irrep_table(g1)
S.s1h_print_irrep_table(rows, 'abstract', 1)
charges, agree, notes = S.s1h_field_charges(rows, g1)
gf = C.make_geometry('fst', 1)
rows_f = S.s1h_irrep_table(gf)
S.s1h_print_irrep_table(rows_f, 'fst', 1)
S.s1h_field_charges(rows_f, gf)
rng = np.random.default_rng(11)
S.s1h_operator_table(charges, rng)
# vev neutrality in the LR field model
c = S.doublet_config(np.zeros((4, 2)))
for k in ('BL', 'T3R'):
    c2 = S.fm_u1(c, k, 0.3, charges)
    print('D5 vev under %s: phase %.6f' % (k, np.angle(np.vdot(c['DR'].ravel(), c2['DR'].ravel())) / 0.3))
# the D5 vev is annihilated by Y = T3R + (B-L)/2
cY = S.fm_gauge(c, np.diag(np.exp(1j * 0.15 * S.BL_ANTI)), np.eye(2), np.diag(np.exp(1j * 0.3 * np.array([0.5, -0.5]))))
print('D5 vev under Y (T3R + (B-L)/2): |change| %.1e' % np.linalg.norm(cY['DR'] - c['DR']))
t0 = time.time()
s2 = S.run_s2(ctx, charges)
print('S2 labels:', {k: (v['A4p'], v['A4n']) for k, v in s2['labels'].items()}, '[%.1f s]' % (time.time() - t0))
print('K13(b)-type F charges via s2_f_charge: S_L S_R^dag %.2e, I_SS %.6f' % (S.s2_f_charge(S.op_SLSR, charges),
                                                                          S.s2_f_charge(S.op_ISS, charges)))
rng3 = ctx.rng('S3')
t0 = time.time()
b = S.s3b(rng3)
print('[S3(b) %.1f s]' % (time.time() - t0))
cc = S.s3c(rng3, charges)
print('S3(c) struct:', cc['struct'])
print('S3(c) matches the dip_common expected structure:', {k: cc['struct'][k] == C.S3D_EXPECTED_PQ[k]
                                                             for k in ('e12', 'e13', 'e24', 'alpha2', 'yukawa')})
S.run_s7(ctx)
S.run_s8(ctx)
S.run_s10(ctx)
print('done in %.0f s' % (time.time() - t00))
