"""Scoping CPS, numerical control. At K1's boundary (real couplings, tied partners): the neutral doublet block at D5
(Mu, Md, E at m_R), its imaginary parts, the light doublet h and theta_tree's phase content. Then the same with one
CP-odd boundary coupling switched on (element 87, the 'im' partner of b84, or element 88; without their parity
images), as a positive control that the read-out sees CP violation when it is there.
Read-only imports of GL-JN4's engine. Writes working/cps_control_output.json. py -3.11 cps_control.py"""
import json, pathlib, sys
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
J1 = NOTES / 'gl_joint_nt_2026-11-10'; J2 = NOTES / 'gl_joint_nt2_2026-11-11'
J3 = NOTES / 'gl_joint_nt3_2026-11-11'; J4 = NOTES / 'gl_joint_nt4_2026-11-11'
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
for p in (J1 / 'working' / 'referee_gljn', J1 / 'gljn', J2 / 'gljn2', J2 / 'working' / 'referee_gljn2',
          J3 / 'working' / 'referee_gljn3', GLMF / 'glhe', J4 / 'gljn4'):
    sys.path.insert(0, str(p))
import numpy as np
import glhe_lib as HE
R = HE.make_HR('191')
import gljn4_common as C4
import gljn4_eng as E4
EN = E4.EN
K1 = C4.load(J4 / 'gljn4' / 'out' / 'S2_c1_it1.json')
FIN = E4._base_of(K1['final_boundary']); F_IN = [float(x) for x in K1['f_in']]
EN.restore_setting(); EN.set_majorana(F_IN); HE.LN = 1.0
fb = dict(FIN); fb['p'] = dict(FIN['p'])
c0 = np.array(E4.c0_of(R, fb), dtype=float)


def block(c):
    r = HE.evaluate(R, c, fb['y'], fb['s'], want_gw=False)
    Mu = np.asarray(r['Mu']); Md = np.asarray(r['Md']); E = np.asarray(r['E'])
    out = dict(adm=bool(r.get('adm')), dtypes=[str(Mu.dtype), str(Md.dtype), str(E.dtype)],
               E_real=np.real(E).tolist(), E_imag_max=float(np.abs(np.imag(E)).max()),
               Mu_imag_max=float(np.abs(np.imag(Mu)).max()), Md_imag_max=float(np.abs(np.imag(Md)).max()),
               keys=sorted(k for k in r.keys())[:40])
    # the scoping's block [[Mu, E^*], [E^T, Md^T]] and its lowest eigenvector
    M4 = np.block([[Mu, np.conj(E)], [E.T, Md.T]]).astype(complex)
    M4 = (M4 + M4.conj().T) / 2
    w, v = np.linalg.eigh(M4)
    h = v[:, 0]; h = h * np.exp(-1j * np.angle(h[0]))
    out.update(M4_eig=w.tolist(), h_real=np.real(h).tolist(), h_imag=np.imag(h).tolist(),
               h_imag_max=float(np.abs(np.imag(h)).max()))
    return out


res = dict(K1=block(c0))
print('K1: dtypes', res['K1']['dtypes'], '| max |Im E|', res['K1']['E_imag_max'], '| max |Im h|', res['K1']['h_imag_max'])
print('    h', np.round(res['K1']['h_real'], 6).tolist())
for k in (87, 88):
    for eps in (1e-6, 1e-4):
        c = c0.copy(); c[k] += eps
        b = block(c); res[f'el{k}_eps{eps:g}'] = b
        print(f'element {k} + {eps:g}: max |Im E| {b["E_imag_max"]:.3e} | max |Im h| {b["h_imag_max"]:.3e} | '
              f'arg(h2/h3)-pi {np.angle(complex(b["h_real"][2], b["h_imag"][2]) / complex(b["h_real"][3], b["h_imag"][3])) - np.pi:+.3e}')
(HERE / 'cps_control_output.json').write_text(json.dumps(res, indent=1), encoding='utf-8', newline='\n')
