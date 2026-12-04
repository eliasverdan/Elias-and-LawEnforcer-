"""Referee scratch: Sigma m_nu (NuFIT 6.0 NO best-fit splittings, bau_common.light_masses) at the m_1 values the
report quotes; Sobol density per decade of m_1 in each cell (2^16 samples per class and seed)."""
import math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3] / 'scripts'))
import bau_common as B
for m in (0.0, 1e-7, 1e-3, 1.5006e-3, 2e-3, 2.815e-3, 3e-3, 4e-3, 4.249e-3, 5e-3, 6.5e-3):
    s = float(B.np.sum(B.light_masses('NO', B.np.array([m]), B.OSC['NO'])))
    print('m_1 = %.4e eV -> Sigma = %.3f meV' % (m, s * 1e3))
BINS = ((1e-7, 1e-3), (1e-3, 2e-3), (2e-3, 3e-3), (3e-3, 4e-3), (4e-3, 4.249e-3), (4.249e-3, 5e-3), (5e-3, 6.5e-3))
for k, (a, b) in enumerate(BINS):
    dec = math.log10(b / a)
    print('M%d: %.3f decades -> %.0f samples per decade (per class and seed)' % (k, dec, 2 ** 16 / dec))
