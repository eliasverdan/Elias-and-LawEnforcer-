"""Referee THM2: insert the actual four-loop QCD pole-MSbar term (MSSS 1502.01030) into y_t(M_t).
MSSS eq.(mt), mu = m_t, n_l = 5, alpha_s^(5)(MZ)=0.1185, M_t=173.34:
  M_t = m_t (1 + 0.4244 a + 0.8345 a^2 + 2.375 a^3 + (8.49+-0.25) a^4) = 163.643 + 7.557 + 1.617 + 0.501 + 0.195 GeV.
Relative shift of m_t (hence y_t) from adding the a^4 term: -(0.195/163.643)/(1 + (7.557+1.617+0.501)/163.643).
Rescale a^4 to alpha_s(MZ)=0.1180 via (0.1180/0.1185)^4 (leading-order scaling; residual << 3% coefficient error).
"""
import sys, pathlib, json, math
R = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(R.parent))
import thm2_budget as B
import nnlo_lib as N

rel4 = -(0.195 / 163.643) / (1 + (7.557 + 1.617 + 0.501) / 163.643)
rel4 *= (0.1180 / 0.1185) ** 4
yt_c = N.init(172.45, 125.20, 0.1180)  # inspect state vector
print('init vector', yt_c)
out = {'rel4': rel4}
res = {}
for lab, f in [('c', 1.0), ('lo', 0.97), ('hi', 1.03), ('kataev', None), ('none', 0.0)]:
    if f is None:
        dyt = -0.00244
    else:
        # y_t at the relevant M_t ~ 172.5: take y_t value from Buttazzo fit
        yt = 0.93690 + 0.00556 * (172.45 - 173.34) - 0.00042 * (0.1180 - 0.1184) / 0.0007
        dyt = f * rel4 * yt
    m = B.mt_star(dyt=dyt)
    res[lab] = dict(dyt=dyt, Mt_star=m)
    print(lab, dyt, m, flush=True)
# monotonicity of lnB in M_t (central, with actual 4-loop term)
d = res['c']['dyt']
grid = [170.0 + 0.5 * i for i in range(11)]
lnb = [B.lnB(B.prof(1.0, mt, dyt=d)) for mt in grid]
out['grid'] = list(zip(grid, lnb))
out['monotone'] = all(lnb[i + 1] < lnb[i] for i in range(len(lnb) - 1)) or all(lnb[i + 1] > lnb[i] for i in range(len(lnb) - 1))
print('grid', out['grid'], 'monotone', out['monotone'])
# alpha_s slope with actual term
for a in (0.1171, 0.1189):
    m = B.mt_star(als=a, dyt=d * (a / 0.1180) ** 4)
    res['als_%s' % a] = dict(Mt_star=m); print('als', a, m, flush=True)
out['res'] = res
json.dump(out, open(R / 'ref_4loop.json', 'w'), indent=1)
