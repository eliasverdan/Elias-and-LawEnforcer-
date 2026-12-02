"""P2: numerical check of the invariant-hyperplane statement. Start from a pure double-trace H quartic (a = 0) plus the
spectral phi sector; one-loop beta with (i) gauge off, Yukawa off; (ii) gauge off, spectral Majorana Yukawa on; (iii) gauge on.
Report the generated single-trace coefficient a' (cone fit: eta-dot = -4 a')."""
import sys, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
from p2_common import *
G0SQ = 0.28; g0 = np.sqrt(G0SQ)
Y0 = build_Y_PS(g0/np.sqrt(2), np.sqrt(8)*g0, True, False)
eng = Engine(ps_theta, ps_tauF, ps_grp, 3, 3, [4, 2, 2])
d = np.zeros((nS, nS)); d[:72, :72] = np.eye(72)
lamDT = 8*G0SQ*(np.einsum('ab,cd->abcd', d, d) + np.einsum('ac,bd->abcd', d, d) + np.einsum('ad,bc->abcd', d, d))/3   # (q_H^2)^2 x const
c, r = cone_fit(lamDT); out = {'start: cone fit of pure double trace (alpha, eta, kappa)': [float(v) for v in c]}
for name, Y, g in (('gauge off, Yukawa off', 0*Y0, np.zeros(3)), ('gauge off, Majorana+Dirac Yukawa on', Y0, np.zeros(3)), ('gauge on, Yukawa on', Y0, np.array([g0]*3))):
    pcs, _, _ = eng.beta(lamDT, Y, g, pieces=True)
    row = {}
    for k, T in pcs.items():
        cf, res = cone_fit(T); row[k] = [round(float(v), 6) for v in cf] + [float(res)]
    out[name] = row
for k, v in out.items(): print(k, '=', v)
(HERE/'p2_invariant_plane.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
