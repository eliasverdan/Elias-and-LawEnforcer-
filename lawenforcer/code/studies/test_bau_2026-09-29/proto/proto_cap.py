"""Derivation-stage check: reproduce DIP's T0 accepted-set boundary m_1,min (NO primary, 2.864e-3 eV) in the
DIP-literal mapping (V_L = V_CKM^*) with the barred-convention type-I inversion M = m_D^T mhat^{-1} m_D, and record
the boundary in the physical mapping (V_L = V_CKM) and for V_L = 1.  Computes no baryon asymmetry."""
import sys
import math
import pathlib

HERE = pathlib.Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3] / 'scripts' / '_deps'))
sys.path.insert(0, str(HERE.parent))
import numpy as np  # noqa: E402
from scipy.optimize import minimize, brentq  # noqa: E402
from proto_boltzmann import pdg, with_phases  # noqa: E402

ETA = 0.7674424660487358
CAP = 187654734694429.4
MD = np.array([0.000534035622776648, 0.26028980354231895, 79.82319316226037])
OSC = dict(s12=0.308, s13=0.02215, s23=0.47, delta_deg=212.0, dm21=7.49e-5, dm31=2.513e-3)
CKM = pdg(math.asin(0.2250), math.asin(0.00369), math.asin(0.0418), 1.14)


def light(m1):
    return np.array([m1, math.sqrt(m1 ** 2 + OSC['dm21']), math.sqrt(m1 ** 2 + OSC['dm31'])]) * 1e-9 / ETA


def smax_grid(m1, VL, n=90):
    U0 = pdg(math.asin(math.sqrt(OSC['s12'])), math.asin(math.sqrt(OSC['s13'])), math.asin(math.sqrt(OSC['s23'])),
             math.radians(OSC['delta_deg']))
    a = np.linspace(0, 2 * np.pi, n, endpoint=False)
    A, B = np.meshgrid(a, a, indexing='ij')
    ph = np.stack([np.exp(1j * A.ravel()), np.ones(A.size), np.exp(1j * B.ravel())], axis=-1)   # rho, 1, sigma
    U = U0[None] * ph[:, None, :]
    m = light(m1)
    minv = np.einsum('nij,j,nkj->nik', U.conj(), 1.0 / m, U.conj())       # mhat^{-1} = U^* D^{-1} U^dag
    mD = VL.conj().T @ np.diag(MD) @ VL
    M = np.einsum('ji,njk,kl->nil', mD, minv, mD)                           # m_D^T mhat^{-1} m_D
    sv = np.linalg.svd(M, compute_uv=False)[:, 0]
    return sv, A.ravel(), B.ravel(), U0, m, mD


def min_smax(m1, VL):
    sv, A, B, U0, m, mD = smax_grid(m1, VL)
    best = np.argsort(sv)[:5]

    def f(x):
        U = U0 @ np.diag([np.exp(1j * x[0]), 1.0, np.exp(1j * x[1])])
        Mm = mD.T @ (U.conj() @ np.diag(1 / m) @ U.conj().T) @ mD
        return np.linalg.svd(Mm, compute_uv=False)[0]
    out = sv[best[0]]
    for i in best:
        r = minimize(f, [A[i], B[i]], method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-3, maxiter=2000))
        out = min(out, r.fun)
    return out


def m1min(VL):
    lo, hi = math.log10(1e-3), math.log10(1e-2)
    g = lambda lx: math.log(min_smax(10 ** lx, VL) / CAP)
    print('   bracket g(1e-3) = %.4f , g(1e-2) = %.4f' % (g(lo), g(hi)), flush=True)
    return brentq(g, lo, hi, xtol=1e-5)


for label, VL in (('DIP-literal (V_L = V_CKM^*)', CKM.conj()), ('physical (V_L = V_CKM)', CKM), ('V_L = 1', np.eye(3))):
    x = 10 ** m1min(VL)
    print('%-30s m_1,min = %.4e eV' % (label, x), flush=True)
print('DIP record: primary 2.864e-3 eV (K8 refined 3.66009e-3 on its coarse grid); V_L = 1: 2.686e-3 eV')
