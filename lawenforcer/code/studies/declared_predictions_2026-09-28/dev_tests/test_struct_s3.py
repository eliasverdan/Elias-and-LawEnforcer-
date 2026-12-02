"""Dev unit test (not a DIP run): dip_structure S3(b), S3(c), S3(d) (reduced sample count), S7, S8, S10, S4.
Nothing is written outside this folder."""
import sys, pathlib, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'scripts'))
import dip_structure as S  # noqa: E402
import dip_common as C  # noqa: E402
import numpy as np  # noqa: E402

t00 = time.time()
C.import_fst_check2(scratch=HERE / 'scratch', log=lambda *a: None)
ctx = S._Ctx()
charges = S.D1_FIELD_CHARGES
t0 = time.time()
C.make_geometry('abstract', 3, log=print)
print('[abstract N_f = 3 menu %.1f s]' % (time.time() - t0))
rng3 = ctx.rng('S3')
b = S.s3b(rng3)
cc = S.s3c(rng3, charges)
print('S3(c) struct:', cc['struct'])
print('S3(c) equals the dip_common expected structure:', all(cc['struct'][k] == C.S3D_EXPECTED_PQ[k]
                                                             for k in ('e12', 'e13', 'e24', 'alpha2', 'yukawa')))
# S3(d) machinery with 200 samples only (the frozen 2000-sample run at seed 20260931 is not repeated here)
r = C.s3d_run(cc['struct'], np.random.default_rng(5), 200, log=print)
S.run_s7(ctx)
S.run_s8(ctx)
S.run_s10(ctx)
S.run_s4(ctx)
print('done in %.0f s' % (time.time() - t00))
