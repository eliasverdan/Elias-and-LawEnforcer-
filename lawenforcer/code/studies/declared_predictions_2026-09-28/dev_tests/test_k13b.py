"""Dev unit test (not a DIP run): dip_controls.k13b, the K13(b) control of S2's F-charge routine
(dip_structure.s2_f_charge), with a non-frozen test seed; and a negative check that a wrong field charge is caught."""
import sys, pathlib, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'scripts'))
import dip_controls as K  # noqa: E402
C = K.C
import numpy as np  # noqa: E402


class FakeCtx:
    def rng(self, label=None, seed=None):
        s = (C.default_seed(label) if label else seed) + 7_000_000
        print('  TEST seed %d (frozen would be %d)' % (s, s - 7_000_000))
        return np.random.default_rng(s)


t0 = time.time()
ok, rec = K.k13b(FakeCtx())
print('k13b pass = %s ; S2-routine results: %s ; dip_structure sha256 %s' % (
    ok, {k: rec[k] for k in ('S_L S_R^dag', 'I_SS')}, rec.get('dip_structure_sha256')))
# negative check: a wrong F charge for S_R must make the S2 routine return a wrong I_SS charge
import dip_structure as DS  # noqa: E402
bad = {'F': dict(DS.D1_FIELD_CHARGES['F'], SR=-1.0), 'PQ': dict(DS.D1_FIELD_CHARGES['PQ'])}
print('negative check: with F(S_R) = -1 the routine gives F(I_SS) = %+.6f (would fail the -4 test)'
      % DS.s2_f_charge(DS.op_ISS, bad, np.random.default_rng(1)))
print('done in %.1f s' % (time.time() - t0))
