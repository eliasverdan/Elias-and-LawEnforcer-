"""Dev unit test (not a DIP run): dip_structure S3(a) (N_f = 3, both bases) and S6 (all N_f, both bases, K4)."""
import sys, pathlib, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'scripts'))
import dip_structure as S  # noqa: E402
import dip_common as C  # noqa: E402
import numpy as np  # noqa: E402

t00 = time.time()
C.import_fst_check2(scratch=HERE / 'scratch', log=lambda *a: None)
gs = np.random.default_rng(1).uniform(0, 2 * np.pi, 3)
a = S.s3a(gs)
print('[%.0f s]' % (time.time() - t00))
r6 = S.run_s6(S._Ctx())
print('S3(a):', a['label'], ' S6:', r6['label'], ' done in %.0f s' % (time.time() - t00))
