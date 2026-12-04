"""Debug A3 (development; not cited): which tensor breaks the (rho, c) reduction."""
import sys, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import e3f_deps
import numpy as np
import e3f_common as C
BD = C.SCRATCH / 'A3_basis'
R1 = np.load(C.tdir('P-H') / 'R_H.npy')
for n in ('A(1)', 'P-U', 'B(0)', 'A(0.5)'):
    fd = C.family_data(n); rho, c = fd['rho_M'], fd['c']
    R = np.load(C.tdir(n) / 'R_H.npy')
    print(n, 'R vs rho^2 R1: max rel', np.max(np.abs(R - rho**2*R1))/np.max(np.abs(R)), ' ratio of norms', np.linalg.norm(R)/np.linalg.norm(R1), 'rho^2', rho**2)
    del R
Q1 = np.load(C.tdir('P-H') / 'Q_H.npy'); QB = np.load(C.tdir('B(0)') / 'Q_H.npy')
print('Q(B(0)) vs Q(P-H) (same rho): max rel', np.max(np.abs(QB - Q1))/np.max(np.abs(Q1)))
P1 = np.load(C.tdir('P-H') / 'P_H.npy'); PU = np.load(C.tdir('P-U') / 'P_H.npy'); PA = np.load(C.tdir('A(1)') / 'P_H.npy')
print('P(P-U) vs P(A(1)) (same rho, c): max rel', np.max(np.abs(PU - PA))/np.max(np.abs(PA)))
QU = np.load(C.tdir('P-U') / 'Q_H.npy'); QA = np.load(C.tdir('A(1)') / 'Q_H.npy')
print('Q(P-U) vs Q(A(1)):', np.max(np.abs(QU - QA))/np.max(np.abs(QA)))
RU = np.load(C.tdir('P-U') / 'R_H.npy'); RA = np.load(C.tdir('A(1)') / 'R_H.npy')
print('R(P-U) vs R(A(1)):', np.max(np.abs(RU - RA))/np.max(np.abs(RA)))
