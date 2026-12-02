"""Dev unit test (not a DIP run): dip_structure S1(i) (both data, PS decomposition) and its internal controls.
Note (blindness): this repeats the S1(i) computation at the frozen seed 20260928, whose PQ outcome the dip_common
author already recorded (PQ-OPEN for (P) and (noP))."""
import sys, pathlib, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'scripts'))
import dip_structure as S  # noqa: E402
import dip_common as C  # noqa: E402
import numpy as np  # noqa: E402

t00 = time.time()
rng = np.random.default_rng(20260928 + 14)
bs, gs = rng.uniform(0, 2 * np.pi, 3), rng.uniform(0, 2 * np.pi, 3)
out, g3 = S.s1_i(bs, gs)
ctrl = S.s1i_controls(rng, gs, g3)
print('PQ records:', out['P']['PQ_record'], out['noP']['PQ_record'], '; U_F residuals %.2e %.2e' %
      (out['P']['UF_residual'], out['noP']['UF_residual']), '; controls passed:', ctrl['all_passed'])
print('done in %.0f s' % (time.time() - t00))
