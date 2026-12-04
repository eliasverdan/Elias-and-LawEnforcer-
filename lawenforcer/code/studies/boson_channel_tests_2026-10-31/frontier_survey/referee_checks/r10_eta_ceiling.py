"""Referee check (31 Oct 2026): eta_eff ceiling of the flavour-universal family vs the corrected cutoff tilt.
For each eps: the passing set in a at the most favourable admissible c_Sm (gamma unrestricted), the gamma needed,
and the largest eta_eff. Also the gamma <= 1/16 (PREREG) and sigma >= 0 (chi_minus suppressed, not reversed) cases.
Output: r10_eta_ceiling_output.txt"""
import os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
def pr(*a):
    s = ' '.join(str(x) for x in a); OUT.append(s); print(s, flush=True)
a = np.linspace(0.9, 6.0, 510001)
def cmax(a, e):
    g4, g2, g6 = 1/(1+4*e), 1/(1+2*e), 1/(1+6*e)
    c1, c3, c13, x = a*g4, a*g2, a*g6, a*g6
    Q0 = 1 - 3/8*c1 - c3/8 - 3/8*c13; Ku = 0.5 - c3/8 - x/4; Kd = c3/8
    dmin = np.minimum(1/8 - 2*c3/32, 1/16)
    ok = (2*c1 + c3 > 3*c13) & (c3 + 3*c13 > 4) & (c1 + c13 > 2) & (Ku > 0) & (Kd > Ku) & (dmin > 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(ok, 16*(Q0 - Ku**2/(4*dmin)), -np.inf), a*(g4 + g2/2 - 1.5*g6)
pr('eps    | sigma>=0: max eta   | gamma<=1/16: max eta | gamma free: max eta (gamma needed = (a - cSm_max)/16 at that a)')
best = {}
for e in (0.1, 0.15, 0.2, 0.24, 0.3, 0.4, 0.5, 0.7, 1.0, 1.5):
    cm, eta = cmax(a, e)
    row = [f'{e:5.2f}']
    for lab, m in (('s0', cm > 0), ('g16', cm > a - 1), ('free', np.isfinite(cm))):
        if m.any():
            i = np.argmax(np.where(m, eta, -np.inf))
            row.append(f'{eta[i]:.4f} (a={a[i]:.3f}, gamma>={(a[i]-cm[i])/16:.4f})')
            best[lab] = max(best.get(lab, (0,)), (eta[i], e, a[i], (a[i]-cm[i])/16))
        else:
            row.append('none')
    pr(' | '.join(row))
pr('maxima: ' + str({k: tuple(round(float(x), 4) for x in v) for k, v in best.items()}))
pr('corrected cutoff tilt: -0.864 b (w = M_N), -10.4 b (w = m_R); mass-independent +0.062..+0.172 b')
open(os.path.join(HERE, 'r10_eta_ceiling_output.txt'), 'w', newline='\n').write('\n'.join(OUT) + '\n')
