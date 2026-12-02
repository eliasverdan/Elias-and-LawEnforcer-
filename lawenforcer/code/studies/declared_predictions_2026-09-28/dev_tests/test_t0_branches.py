"""Dev unit test (not a DIP run) of the T0 code paths of dip_run.py that the fake main() run did not reach: the IO
re-run over U with its own favourable corner (forced by making IO fail D2' under the both-orderings reading), the
D2'-ORDERING flag, the T0 FRAGILE flag, and the corner with r_u / r_c / M_t choices.  BLINDNESS: FAKE U set (primary
M_t = 174 GeV), 40-point m_lightest grid, 16 x 16 phases, 1 cheap polish, 2 Haar draws with a non-frozen seed.
Nothing is written outside this folder."""
import sys, pathlib, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'scripts'))
import dip_run as R  # noqa: E402
C = R.C
import numpy as np  # noqa: E402

t00 = time.time()
FAKE_U = (('primary', dict(Mt=174.0)), ('SM loops 1', dict(Mt=174.0, loops=1)),
          ('M_t +1 sigma', dict(Mt=174.29)), ('V7', dict(Mt=174.0, v7=True)))
C.SM_U_POINTS = FAKE_U
R.U_LABELS = [l for l, _ in FAKE_U]
R.SM_KW = {l: k for l, k in FAKE_U}
C.T0_GRID = np.logspace(-6, -1, 40)
C.T0_NM = dict(xatol=1e-4, fatol=1e-2, maxiter=200)
_build = R.T0Builder.build
R.T0Builder.build = lambda self, label, order='NO', P=None, ngrid=90, npol=5, **over: \
    _build(self, label, order, P, 16, 1, **over)


class Ctx:
    def rng(self, label=None, seed=None):
        print('  TEST seed 99 (frozen would be %s)' % seed)
        return np.random.default_rng(99)


quiet = open(HERE / 'scratch' / 'test_t0_branches_quiet.txt', 'w', encoding='utf-8')
orig = sys.stdout
sys.stdout = quiet
pts = R.sm_points()
B2, ps_menu, ps_m3 = R.b2_all(pts)
B3 = R.b3_all(pts, ps_menu, ps_m3)
_op = R.order_passes
FORCE = {'on': True}


def forced(order, rec, reading):
    if FORCE['on'] and order == 'IO' and reading == 'both':
        return False
    return _op(order, rec, reading)


R.order_passes = forced
T = R.t0_all(Ctx(), pts, B3, n_haar=2)
T0s = R.t0_summary(T)
sys.stdout = orig
quiet.close()
print('IO re-run triggered: %s ; U_IO settings: %s' % (T['IO_rerun'], list(T['U_IO'])))
print('IO favourable corner chosen: %s ; IO most favourable: %s' % (T['U_IO']['IO favourable corner']['chosen'],
                                                                   T['IO_most_favourable']))
print('NO corner chosen: %s ; NO most favourable: %s' % (T['U_NO']['favourable corner']['chosen'],
                                                        T['NO_most_favourable']))
print('T0 readings: %s' % {r: (v['label'], v['flags']) for r, v in T0s['readings'].items()})
print('T0 label and flags (expect D2\'-ORDERING, NO-ONLY under "both" only): %s %s' % (T0s['label'], T0s['flags']))
print('variant labels: %s' % T0s['variant_labels'])
# FRAGILE path: flip one variant label by hand
T2 = dict(T)
T2['C'] = dict(T['C'])
T2['C']['eta = 1'] = dict(T['C']['eta = 1'], label='T0-EXCLUDED')
sys.stdout = open(HERE / 'scratch' / 'test_t0_branches_quiet2.txt', 'w', encoding='utf-8')
s2 = R.t0_summary(T2)
sys.stdout.close()
sys.stdout = orig
print('with eta = 1 flipped by hand: %s %s fragile_from %s' % (s2['label'], s2['flags'], s2['fragile_from']))
print('done in %.0f s' % (time.time() - t00))
