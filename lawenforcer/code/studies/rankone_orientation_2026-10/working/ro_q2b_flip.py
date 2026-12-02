"""RO Q2b (added after Q2 run 1; reported only, not deciding; see RO_FROZEN.txt 'after Q2 run 1'):
the matching scale mu0/w at which the fixed-order vector term, and the total, change sign.

Usage: python ro_q2b_flip.py <run_id>
"""
import sys, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ro_common import *
import mpmath as mp

RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
OUT = {}
m80 = PSModel('complex'); gM = 0.53513; GSQ = gM**2; bM = 1/(8*GSQ)
def mhat2(delta):
    q = m80.rank_one_q(s2_of_delta(delta)); ev = np.linalg.eigvalsh(vector_mass2(m80, [gM]*3, q))
    ev = np.clip(ev, 0, None)/(4*GSQ); return ev[ev > 1e-12]
D5, E_ = mhat2(0.0), mhat2(0.25)
def eta_vec(x, cV=5/6):
    """x = mu0/w; scale-free in mass units."""
    S = lambda m: sum(v*v*(np.log(v/x**2) - cV) for v in m)
    return 3*(S(E_) - S(D5))/(16*np.pi**2)
def eta_phi(x, aos):
    s = 0.5; a = aos*s                      # sigma = w^2/2, w = 1
    return eta_phi_ms(1.0, s, a, x)
def root(f, lo, hi):
    mp.mp.dps = 30
    return float(mp.findroot(lambda z: f(float(z)), (lo, hi), solver='bisect'))
x_vec = root(lambda x: eta_vec(x), 0.05, 5.0)
x_vec_DR = root(lambda x: eta_vec(x, 1.5), 0.05, 5.0)
x_tot0 = root(lambda x: eta_vec(x) + eta_phi(x, 0.0), 0.05, 5.0)
x_tot1 = root(lambda x: eta_vec(x) + eta_phi(x, 1.0), 0.05, 5.0)
OUT['vector m^2/w^2'] = dict(D5=D5.round(12).tolist(), E=E_.round(12).tolist())
OUT['eta_vec = 0 at mu0/w (MS-bar)'] = x_vec
OUT['eta_vec = 0 at mu0/w (DR-bar constant)'] = x_vec_DR
OUT['eta_total = 0 at mu0/w, a = 0'] = x_tot0
OUT['eta_total = 0 at mu0/w, a = sigma'] = x_tot1
OUT['heaviest vector mass/w (D5, E)'] = [float(np.sqrt(D5.max())), float(np.sqrt(E_.max()))]
OUT['Test M Lambda/M_N, Lambda/m_R'] = [9.766/1.479, 9.766/0.4431]
OUT['eta_vec(x) = A ln x^2 + B: A, B'] = [3*((E_**2).sum() - (D5**2).sum())*(-1)/(16*np.pi**2),
                                         eta_vec(1.0)]
JS = HERE/f'ro_q2b_flip_run{RUN}.json'
JS.write_text(json.dumps(OUT, indent=1), encoding='utf-8')
for k, v in OUT.items(): print(k, '=', v, flush=True)
print('DONE', flush=True)
