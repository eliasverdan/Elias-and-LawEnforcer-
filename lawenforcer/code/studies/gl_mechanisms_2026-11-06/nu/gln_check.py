"""Check GL-N (protocol working/GLN_PROTOCOL.txt, frozen 6 Nov 2026 13:48:14 UTC).

Do W1's in-band Majorana couplings give heavy-neutrino masses that overlap the record's passing neutrino and
leptogenesis spectra (M_3 in [4.8e13, 1.88e14] GeV)?

Uses W1's field content read-only (N/gauge_loop_so77_2026-11-05/w1/fields.py): at phi = v n_D5 it computes
  - the nu_R Majorana mass per unit f: the largest singular value of H_R (W1's Majorana term is -1/2 f psi^cT H_R psi^c);
  - the vector masses M_V^2_AB = g_A g_B (t_A phi).(t_B phi), with W1's couplings at m_R.
Then r_N = M_N/(f M_WR), and the in-band M_3 = f_max r_N M_WR for f_max in {0.4, 0.5, 0.5681} and
M_WR in [5.1e13, 7.681e13] GeV.
"""
import hashlib
import math
import pathlib
import sys

import numpy as np

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'working' / 'GLN_PROTOCOL.txt'
b = PROTO.read_bytes()
mk = b'----- marker: everything above this line is frozen -----'
assert hashlib.sha256(b[:b.index(mk) + len(mk)]).hexdigest() == \
    '917f05c9abafc5281bdc2ec12e9fae313275fe23db3886d1e44938bce5eb1e56', 'protocol prefix changed'

W1 = HERE.parents[1] / 'gauge_loop_so77_2026-11-05' / 'w1'
sys.path.insert(0, str(W1))
sys.path.insert(0, str(W1.parent / 'phase0'))
from fields import Content  # noqa: E402  (W1, read-only)

G = {0: 0.568090, 1: 0.540755, 2: 0.540755}     # g4, gL, gR at m_R (W1)
Y3 = 0.458480                                    # top-family Dirac Yukawa at m_R (W1)
MR = 4.518000e13
PASS_M3 = (4.8e13, 1.88e14)                     # record's passing M_3 range (Test BAU run 1); BAU-S: (7.1e13, 1.88e14)
PASS_M3_BAUS = (7.1e13, 1.88e14)
FMAX = (0.4, 0.5, 0.5681)
MWR_RANGE = (5.1e13, 7.681e13)                  # strong-coupling end (W1 R5, lambda_N = 30) to the band entry (W1 R5, S6)

C = Content(with_sigma=False)
e = lambda i, a: np.eye(8)[2 * i + a]
nD5 = C.assemble({'R': np.outer(e(3, 0), e(3, 0)).reshape(4, 2, 4, 2)})
nD5 = nD5 / np.linalg.norm(nD5)

# Majorana mass per unit f at unit field
HR = C.tensor(nD5, 'R').reshape(8, 8)
sv = np.linalg.svd(HR, compute_uv=False)
print('H_R singular values at the unit D5 point:', np.round(sv, 12))
mN_unit = sv.max()
print('rank of H_R:', int((sv > 1e-9 * sv.max()).sum()), '(D5 must be rank one)')

# vector masses at unit field
gv = np.array([G[f] for f in C.factor])
U = (C.t @ nD5) * gv[:, None]
M2 = U @ U.T
ev, vecs = np.linalg.eigh(M2)
ev = np.clip(ev, 0, None)
mass = np.sqrt(ev)
print('number of gauge generators:', len(ev))
print('massless vectors (stabiliser dimension):', int((mass < 1e-9 * mass.max()).sum()), '(SM algebra: 12)')
# group the massive eigenvalues and identify them by their weight on the SU(2)_R generators
fac = np.array(C.factor)
groups = []
for k in np.argsort(mass):
    if mass[k] < 1e-9 * mass.max():
        continue
    wR = float(np.sum(vecs[fac == 2, k] ** 2))
    w4 = float(np.sum(vecs[fac == 0, k] ** 2))
    if groups and abs(groups[-1][0] - mass[k]) < 1e-9 * mass.max():
        groups[-1][1] += 1
        groups[-1][2] += wR
        groups[-1][3] += w4
    else:
        groups.append([mass[k], 1, wR, w4])
print('massive vector levels (mass per unit field, multiplicity, SU(2)_R weight, SU(4) weight):')
for m, n, wR, w4 in groups:
    print('   %.6f  x%d   wR %.3f  w4 %.3f' % (m, n, wR / n, w4 / n))
# W_R: the pure SU(2)_R level of multiplicity 2; leptoquarks: the pure SU(4) level of multiplicity 6; Z': multiplicity 1
mWR = [m for m, n, wR, w4 in groups if n == 2 and wR / n > 0.99]
mX = [m for m, n, wR, w4 in groups if n == 6 and w4 / n > 0.99]
mZp = [m for m, n, wR, w4 in groups if n == 1]
assert len(mWR) == 1 and len(mX) == 1 and len(mZp) == 1, 'unexpected vector spectrum'
mWR, mX, mZp = mWR[0], mX[0], mZp[0]
print('control: M_X/M_WR = %.4f (record, package B: 4.75/4.52 = %.4f)' % (mX / mWR, 4.75 / 4.52))
print('control: M_Z\'/M_WR = %.4f (record, package B: 10.4/4.52 = %.4f)' % (mZp / mWR, 10.4 / 4.52))

rN = mN_unit / mWR
print('\nr_N = M_N/(f M_WR) at D5 = %.6f  (gR = %.6f; r_N gR = %.6f)' % (rN, G[2], rN * G[2]))

print('\nIn-band heaviest neutrino mass M_3 = f_max r_N M_WR, M_WR in [%.3g, %.4g] GeV:' % MWR_RANGE)
overlap = {}
for f in FMAX:
    lo, hi = f * rN * MWR_RANGE[0], f * rN * MWR_RANGE[1]
    ov = (min(hi, PASS_M3[1]) >= max(lo, PASS_M3[0]))
    ovS = (min(hi, PASS_M3_BAUS[1]) >= max(lo, PASS_M3_BAUS[0]))
    overlap[f] = ov
    mt = Y3 * 174.1
    print('  f_max %.4f: M_3 in [%.3e, %.3e] GeV; overlaps BAU run 1 [4.8e13, 1.88e14]: %s; overlaps BAU-S [7.1e13, 1.88e14]: %s'
          % (f, lo, hi, ov, ovS))
    print('              information: diagonal type-I scale m_t(m_R)^2/M_3 = %.3f-%.3f eV (m_t(m_R) = %.1f GeV)'
          % (mt ** 2 / hi * 1e9, mt ** 2 / lo * 1e9, mt))

n_ov = sum(overlap.values())
verdict = 'COMPATIBLE' if n_ov == len(FMAX) else ('PARTIAL' if n_ov > 0 else 'TENSION')
print('\nVerdict under the frozen rule: %s (%d of %d f_max values overlap)' % (verdict, n_ov, len(FMAX)))
