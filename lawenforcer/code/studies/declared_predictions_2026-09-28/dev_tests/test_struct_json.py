"""Dev unit test (not a DIP run): s1_geometry at N_f = 3 (timing), the s3d wrapper (with a NON-frozen seed, so the
frozen S3(d) draw is not repeated), S1 operator table, and JSON-serialisability (dip_common._jsonable + json.dumps)
of every dip_structure record type.  Nothing is written outside this folder."""
import sys, pathlib, time, json
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'scripts'))
import dip_structure as S  # noqa: E402
import dip_common as C  # noqa: E402
import numpy as np  # noqa: E402

t00 = time.time()
C.import_fst_check2(scratch=HERE / 'scratch', log=lambda *a: None)
ctx = S._Ctx()
rng = np.random.default_rng(7)
bs, gs = rng.uniform(0, 2 * np.pi, 3), rng.uniform(0, 2 * np.pi, 3)
t0 = time.time()
g3 = C.make_geometry('abstract', 3, log=print)
r1 = S.s1_geometry(g3, rng, bs, gs)
print('[s1_geometry abstract N_f = 3: %.0f s]' % (time.time() - t0))
charges = S.D1_FIELD_CHARGES
recs = {'s1_geometry': r1, 'op_table': S.s1h_operator_table(charges, rng), 'S2': S.run_s2(ctx, charges)}
c3 = S.s3c(np.random.default_rng(8), charges)
recs['S3c'] = c3
C.SEED_S3D = 424242          # test only: keep the frozen S3(d) seed 20260931 untouched
recs['S3d'] = S.s3d(c3['struct'], 'PQ-OPEN')
recs['S7'] = S.run_s7(ctx)
recs['S8'] = S.run_s8(ctx)
recs['S10'] = S.run_s10(ctx)
recs['S5'] = S.run_s5(ctx)
for k, v in recs.items():
    txt = json.dumps(C._jsonable(v))
    print('JSON %-12s ok, %d characters' % (k, len(txt)))
print('done in %.0f s' % (time.time() - t00))
