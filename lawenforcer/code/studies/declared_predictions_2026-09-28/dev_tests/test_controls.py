"""Dev unit test (not a DIP run): the control functions of dip_controls.py, called one by one on a fake run context,
with test seeds different from the frozen ones (K5, K10, K11, K13(b)); K13(a) uses the S1(i) seed inside dip_common
(already seen by the dip_common unit test).  fst_check2 is imported with its cwd in this folder's scratch/.  The main()
plumbing is tested separately in test_controls_main.py."""
import sys, pathlib, time, json, shutil
HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = HERE.parents[2] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import dip_controls as K  # noqa: E402  (imports pt_engine first, then dip_common)
C = K.C
import numpy as np  # noqa: E402


class FakeCtx:
    def __init__(self, k0):
        self.k0, self.run = k0, 99

    def rng(self, label=None, seed=None):
        s = (C.default_seed(label) if label else seed) + 7_000_000       # NOT the frozen seed
        print('  TEST seed %d (frozen would be %d)' % (s, s - 7_000_000))
        return np.random.default_rng(s)


t00 = time.time()
k0 = C.k0_check(lambda *a: None)
ctx = FakeCtx(k0)
C.import_fst_check2(scratch=HERE / 'scratch', log=lambda *a: None)
summary = {}
SEL = sys.argv[1:] or [n for n, _ in K.CONTROLS]          # optional subset (keeps each invocation under 5 min)
for name, fn in K.CONTROLS:
    if name not in SEL:
        continue
    print('=== %s' % name)
    t0 = time.time()
    r = fn(ctx)
    summary[name] = (r['pass'], time.time() - t0)
    print('=== %s pass = %s [%.1f s]' % (name, r['pass'], time.time() - t0))
print('\nSUMMARY:', {k: ('PASS' if v[0] else 'FAIL', '%.1f s' % v[1]) for k, v in summary.items()})

print('done in %.0f s' % (time.time() - t00))
