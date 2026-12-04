"""lsa_finite_signs_check.py -- exploratory check (26 Sep 2026; not a frozen protocol).

Question: in reading A, where do the finite masses sit in the *Lorentzian* square D_L^2, compared with the Euclidean
D_E^2 = (chi_- D_L)^2 = D_L^+ D_L >= 0?  For each block of the reading-A finite Dirac operator (the up- and down-type
Dirac blocks and the nu_R Majorana block, built by scripts/dt_fin.py, which imports jl_common.finite_objects()
unchanged), report:
  - whether the block commutes or anticommutes with the Krein form chi_- (beta);
  - the spectrum of the block's D_L^2 against that of D_E^2;
  - the same for the sum (Dirac + Majorana), where cross terms can appear.
If a block anticommutes with chi_-, then D_E^2 = chi_- D chi_- D = -D_L^2 on it: its masses sit on the negative side of
the Lorentzian square.

Run from spectral_route_2026-09/scripts with the Codex 3.12 runtime (it imports dt_fin from there).
"""
import sys, pathlib, time
HERE = pathlib.Path(__file__).resolve()
SCRIPTS = HERE.parents[3] / 'scripts'
sys.path.insert(0, str(SCRIPTS / '_deps'))
sys.path.insert(0, str(SCRIPTS))
import numpy as np

T0 = time.time()
import dt_fin as FN
print('loaded, %.0f s' % (time.time() - T0), flush=True)
beta = FN.beta
N = FN.N
print('beta (chi_-) involution: beta^2 = 1: %s, Hermitian: %s' % (np.allclose(beta @ beta, np.eye(N)),
                                                                 np.allclose(beta, beta.conj().T)))

blocks = {
    'Dirac up (1,2,2)': FN.dirac(np.eye(4), 0, 0),
    'Dirac down (1,2,2)': FN.dirac(np.eye(4), 1, 1),
    'Dirac up (15,2,2)_{B-L}': FN.dirac(np.diag([1, 1, 1, -3.0]), 0, 0),
    'Majorana nu_R (Segre)': FN.D_MAJ,
}


def report(name, X):
    comm = np.linalg.norm(beta @ X - X @ beta)
    anti = np.linalg.norm(beta @ X + X @ beta)
    XL2 = X @ X
    XE = beta @ X
    XE2 = XE @ XE
    evL = np.linalg.eigvals(XL2)
    evE = np.linalg.eigvalsh((XE2 + XE2.conj().T) / 2)
    nz = lambda ev: sorted({(round(float(np.real(e)), 6), round(float(np.imag(e)), 6)) for e in ev if abs(e) > 1e-9})
    print('\n%s: |X| = %.3f ; |[chi_-, X]| = %.3e ; |{chi_-, X}| = %.3e ; X Hermitian %s ; chi_- X Hermitian %s'
          % (name, np.linalg.norm(X), comm, anti, np.allclose(X, X.conj().T), np.allclose(XE, XE.conj().T)))
    print('   nonzero eigenvalues of D_L^2 = X^2 (re, im): %s' % nz(evL))
    print('   nonzero eigenvalues of D_E^2 = (chi_- X)^2: %s' % [v for v in sorted(set(np.round(evE, 6))) if abs(v) > 1e-9])
    print('   D_E^2 = +D_L^2: %s ; D_E^2 = -D_L^2: %s' % (np.allclose(XE2, XL2), np.allclose(XE2, -XL2)))


for name, X in blocks.items():
    report(name, X)
yu, yd, f = 1.0, 0.37, 0.7
report('Dirac up + down + Majorana (y_u 1, y_d 0.37, f 0.7)', yu * blocks['Dirac up (1,2,2)'] + yd * blocks['Dirac down (1,2,2)']
       + f * blocks['Majorana nu_R (Segre)'])
print('\ndone, %.0f s' % (time.time() - T0))
