"""Referee check R5: OA's own form of the variant (kt = k3, one SU(4)_K broken by the twist). Uses r4_sols.npy from
r4_rge.py (columns k3, k, kt, mR, mu, aL, gs, mism, strict, noR). Run: python -B r5_ktk3.py"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'
import pathlib
import numpy as np
S = np.load(pathlib.Path(__file__).resolve().parent / 'r4_sols.npy')
eq = np.isclose(S[:, 2], S[:, 0])
print('two-loop solutions with kt = k3:', int(eq.sum()))
for name, sel in (('strict', S[:, 8] > 0), ('noR', S[:, 9] > 0), ('noQR', np.ones(len(S), bool))):
    w = eq & sel & (np.abs(S[:, 7]) <= 0.3) & (S[:, 6] <= 1.5) & (S[:, 3] >= 1e4)
    print('  window (kt = k3), reading %-6s: %d' % (name, w.sum()))
near = S[eq & (np.abs(S[:, 7]) <= 0.5) & (S[:, 6] <= 2.0)]
for r in near[np.argsort(near[:, 6])][:8]:
    print('  (%d;%d,%d; kt %g) mism %+.3f g_s %.3f m_R %.2e strict %d noR %d' % (r[0], r[1], r[1], r[2], r[7], r[6], r[3], r[8], r[9]))
# strict reading: (K) with kt = k3 needs k3 odd; (R) is automatic (k3/3 + 2k3/3 = k3), so noR = strict at kt = k3
print('  kt = k3 rows where noR but not strict:', int((eq & (S[:, 9] > 0) & (S[:, 8] == 0)).sum()))
