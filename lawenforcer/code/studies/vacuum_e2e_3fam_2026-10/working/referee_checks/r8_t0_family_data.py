"""Referee check r8 (E3F Q5): rho_M and c of DIP's T0 texture, own code (own CKM and PMNS; no e3f import).

F proportional to M_D^T m_nu^-1 M_D (type I, M_D = M_u at m_R), m_nu = U^* diag(m) U^dag (NO, D1 central, Majorana phases
0, delta = 212 deg), the T0 Dirac masses at m_R (Test BAU l.102). Both left-rotation conventions M_D = V^dag diag V and
V diag V^dag (V = CKM, PDG standard parametrisation from the Wolfenstein central values used by Q5), and V = 1.
Usage: python r8_t0_family_data.py <run_id>
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
import json
import pathlib
DEPS = str(_REPO / "code/scripts/_deps")
sys.path.insert(0, DEPS)
import numpy as np  # noqa: E402

RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
HERE = pathlib.Path(__file__).resolve().parent
MD = np.array([5.34035622776648e-4, 0.26028980354231895, 79.82319316226037])


def pdg(s12, s13, s23, d):
    c12, c13, c23 = np.sqrt(1 - s12**2), np.sqrt(1 - s13**2), np.sqrt(1 - s23**2)
    return (np.array([[1, 0, 0], [0, c23, s23], [0, -s23, c23]], complex)
            @ np.array([[c13, 0, s13*np.exp(-1j*d)], [0, 1, 0], [-s13*np.exp(1j*d), 0, c13]], complex)
            @ np.array([[c12, s12, 0], [-s12, c12, 0], [0, 0, 1]], complex))


lam, A, rb, eb = 0.22501, 0.826, 0.1591, 0.3523            # as E3F Q5 (PDG Wolfenstein central values)
s12, s23 = lam, A*lam**2
z = A*lam**3*(rb + 1j*eb)*np.sqrt(1 - A**2*lam**4)/(np.sqrt(1 - lam**2)*(1 - A**2*lam**4*(rb + 1j*eb)))
V = pdg(s12, abs(z), s23, np.angle(z))
U = pdg(np.sqrt(0.308), np.sqrt(0.02215), np.sqrt(0.470), np.deg2rad(212.0))
out = dict(rows=[])
for m1 in (2.86e-3, 1e-2):
    m = np.array([m1, np.sqrt(m1**2 + 7.49e-5), np.sqrt(m1**2 + 2.513e-3)])
    mnu = np.conj(U) @ np.diag(m) @ U.conj().T
    for lab, Mx in (('Vdag D V', V.conj().T @ np.diag(MD) @ V), ('V D Vdag', V @ np.diag(MD) @ V.conj().T),
                    ('V = 1', np.diag(MD).astype(complex))):
        F = Mx.T @ np.linalg.inv(mnu) @ Mx
        F = (F + F.T)/2
        Fh = F/np.linalg.norm(F)
        Dh = Mx/np.linalg.norm(Mx)
        f = np.linalg.svd(Fh, compute_uv=False)
        rho = float(np.sum(f**4))
        c = float(np.real(np.trace(Fh.conj().T @ Fh @ Dh.conj().T @ Dh)))
        out['rows'].append(dict(m1=m1, convention=lab, one_minus_rho=1 - rho, one_minus_c=1 - c, M2_over_M3=float(f[1]/f[0]),
                                M1_over_M3=float(f[2]/f[0])))
        print(f'T0 m1 = {m1:.2e} eV, M_D = {lab}: rho_M = 1 - {1 - rho:.3e}, c = 1 - {1 - c:.3e}, M2/M3 {f[1]/f[0]:.3e}, '
              f'M1/M3 {f[2]/f[0]:.3e}', flush=True)
# Y_+ against Y_- for an SM-like hierarchy (ESTIMATE: down-type masses at m_R assumed, not record values)
Md = np.array([1.1e-3, 0.022, 0.95])                        # GeV, illustrative SM running to ~1e13 GeV
Yu = np.diag(MD).astype(complex)
Yd = V @ np.diag(Md) @ V.conj().T                         # up-quark basis
Yp, Ym = (Yu + Yd)/2, (Yu - Yd)/2
Yp, Ym = Yp/np.linalg.norm(Yp), Ym/np.linalg.norm(Ym)
e3 = np.diag([0, 0, 1.0]).astype(complex)
rng = np.random.default_rng(5)
Fs = {'e3e3': e3, 'universal': np.eye(3)/np.sqrt(3)}
v = rng.normal(size=3) + 1j*rng.normal(size=3)
v /= np.linalg.norm(v)
Fs['random rank one'] = np.outer(v, v)/np.linalg.norm(np.outer(v, v))
est = dict(Md_assumed=Md.tolist(), norm_Yp_minus_Ym=float(np.linalg.norm(Yp - Ym)),
           norm_Yp_minus_e3=float(np.linalg.norm(Yp - e3)), dc={})
for k, F in Fs.items():
    cp = float(np.real(np.trace(F.conj().T @ F @ Yp.conj().T @ Yp)))
    cm = float(np.real(np.trace(F.conj().T @ F @ Ym.conj().T @ Ym)))
    est['dc'][k] = dict(c_plus=cp, c_minus=cm, diff=cp - cm)
out['Ypm_estimate'] = est
print(f"Y_+ vs Y_- (SM-like estimate, assumed m_d,s,b(m_R) = {Md.tolist()} GeV): ||Yhat_+ - Yhat_-|| = "
      f"{est['norm_Yp_minus_Ym']:.2e}, ||Yhat_+ - e3e3^T|| = {est['norm_Yp_minus_e3']:.2e}; c_+ - c_-: "
      + ', '.join(f"{k} {v['diff']:+.1e}" for k, v in est['dc'].items()), flush=True)
(HERE/f'r8_t0_family_data_run{RUN}.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
