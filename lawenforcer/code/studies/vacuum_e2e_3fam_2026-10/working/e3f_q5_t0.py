"""E3F Q5 (reported): the family data (rho_M, c, fhat) of DIP's T0 texture. No engine.

F proportional to M_D^T m_nu^{-1} M_D (type I, M_D = M_u), M_D = V^dag diag(M_D) V with V the CKM matrix (PDG 2024
Wolfenstein central values), m_nu = U^* diag(m) U^dag at D1 central (NO, Majorana phases 0); the overall scale and the
flavour-universal running drop out of the normalised shape. Dhat = M_D/||M_D|| (the Dirac shape itself).
Usage: python e3f_q5_t0.py <run_id>
"""
import sys
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e3f_deps  # noqa: E402,F401  (numpy 2.5.3, scipy 1.18.1 from scripts/_deps; before numpy)
import numpy as np  # noqa: E402
import e3f_common as C  # noqa: E402

RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
MD = np.array([5.34035622776648e-4, 0.26028980354231895, 79.82319316226037])


def ckm(lam=0.22501, A=0.826, rb=0.1591, eb=0.3523):
    s12 = lam
    s23 = A*lam**2
    z = A*lam**3*(rb + 1j*eb)*np.sqrt(1 - A**2*lam**4)/(np.sqrt(1 - lam**2)*(1 - A**2*lam**4*(rb + 1j*eb)))
    s13, de = abs(z), np.angle(z)
    c12, c23, c13 = np.sqrt(1 - s12**2), np.sqrt(1 - s23**2), np.sqrt(1 - s13**2)
    e = np.exp(1j*de)
    return np.array([[c12*c13, s12*c13, s13/e],
                     [-s12*c23 - c12*s23*s13*e, c12*c23 - s12*s23*s13*e, s23*c13],
                     [s12*s23 - c12*c23*s13*e, -c12*s23 - s12*c23*s13*e, c23*c13]])


out = dict(protocol_sha256=C.protocol_sha(), rows=[])
V = ckm()
print(f'protocol sha256 {out["protocol_sha256"]}; |V_tb| = {abs(V[2, 2]):.6f}; unitarity {np.max(np.abs(V @ V.conj().T - np.eye(3))):.1e}')
MDm = V.conj().T @ np.diag(MD) @ V
U = C.pmns()
for m1 in (2.86e-3, 1e-2):
    m = np.array([m1, np.sqrt(m1**2 + C.LEPTON_D1['dm21']), np.sqrt(m1**2 + C.LEPTON_D1['dm31'])])
    mnu = np.conj(U) @ np.diag(m) @ U.conj().T
    F = MDm.T @ np.linalg.inv(mnu) @ MDm
    F = (F + F.T)/2
    Fh = F/np.linalg.norm(F)
    Dh = MDm/np.linalg.norm(MDm)
    f = np.linalg.svd(Fh, compute_uv=False)
    rho = float(np.sum(f**4))
    c = float(np.real(np.trace(Fh.conj().T @ Fh @ Dh.conj().T @ Dh)))
    row = dict(m1=m1, fhat=f.tolist(), M_ratios=(f/f[0]).tolist(), rho_M=rho, one_minus_rho=1 - rho, c=c, one_minus_c=1 - c)
    out['rows'].append(row)
    print(f'T0 at m1 = {m1:.2e} eV: fhat {f.tolist()} (M2/M3 {f[1]/f[0]:.3e}, M1/M3 {f[2]/f[0]:.3e}); '
          f'rho_M = 1 - {1 - rho:.3e}; c = 1 - {1 - c:.3e}', flush=True)
C.jdump(HERE / f'e3f_q5_t0_run{RUN}.json', out)
