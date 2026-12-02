"""Main-session checks of the referee's main claims on Test GL-JN2 (11 Nov 2026). Standard library; stored numbers."""
import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent.parent / 'gljn2' / 'out'
J1 = HERE.parent.parent.parent / 'gl_joint_nt_2026-11-10' / 'gljn' / 'out'


def load(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


print('S2: the trend line in f_3^2 through X5 and K2 at iteration 0')
x5 = load(J1 / 'S2_c5_it0.json')
k1 = load(OUT / 'S2_c1_it0.json')
k2 = load(OUT / 'S2_c2_it0.json')
pts = []
for name, d in (('X5', x5), ('K2', k2), ('K1', k1)):
    f3 = d['f_in'][2] if 'f_in' in d else d['final']['setting'][-1]
    mh = d['final']['Mh_dK1']
    pts.append((name, f3, mh))
    print('  %s  f_3(m_R) %.6f  M_h with dK1 %.6f GeV' % (name, f3, mh))
(_, fa, ma), (_, fb, mb), (_, fc, mc) = pts
slope = (ma - mb) / (fa * fa - fb * fb)
pred = mb + slope * (fc * fc - fb * fb)
print('  slope %.3f GeV per unit f_3^2 ; line at K1 %.4f ; record %.4f ; difference %+.4f GeV'
      % (slope, pred, mc, mc - pred))

print('S3: the lifetime comparison')
tauU = 6.62e41
for name, mu in (('100 GeV', 100.0), ('m_R = 4.518e13 GeV', 4.518e13)):
    print('  4 ln(tau_U mu) at mu = %s: %.1f' % (name, 4.0 * math.log(tauU * mu)))
for c in (1, 2):
    m = load(OUT / ('M_c%d_it1.json' % c))
    dp = m['doublet_point']
    fub = 8.0 * math.pi ** 2 / (3.0 * abs(dp['lam_mR']))
    need = 4.0 * math.log(tauU * 4.518e13)
    print('  K%d: Fubini %.0f ; ratio to 511: %.2f ; lambda bound -2 pi^2/(3 ln(tau_U m_R)) = %.5f ; margin %.4f'
          % (c, fub, fub / need, -2.0 * math.pi ** 2 / (3.0 * math.log(tauU * 4.518e13)),
             dp['lam_mR'] + 2.0 * math.pi ** 2 / (3.0 * math.log(tauU * 4.518e13))))
    K, Lh, B = dp['K'], dp['Lam_h'], dp['B']
    dK1 = m['V']['V0_own']['dK1']
    print('  K%d: doublet depth / D5 with tree K %.3f ; with K + dK1 %.3f'
          % (c, K * K / (4 * Lh) / (B / 2), (K + dK1) ** 2 / (4 * Lh) / (B / 2)))
    V = dict((k, m['V'][k]['Mh']) for k in ('V0', 'V4', 'V5', 'V6', 'V7'))
    dmt = V['V5'] - V['V0']
    das = V['V6'] - V['V0']
    print('  K%d: both unfavourable: linear %.3f, quadrature %.3f GeV ; one sigma: M_t %+.3f / %+.3f, alpha_s %+.3f / %+.3f'
          % (c, V['V0'] + dmt + das, V['V0'] - math.hypot(dmt, das), V['V4'] - V['V0'], dmt, das, V['V7'] - V['V0']))
    rows = m['scale']
    top = [r for r in rows if abs(r['x'] - 2.0) < 1e-9][0]['Mh_B_mu']
    bot = [r for r in rows if abs(r['x'] - 0.5) < 1e-9][0]['Mh_B_mu']
    print('  K%d: B recomputed: %.3f (0.5 m_R) to %.3f (2 m_R): %.3f above 122.2, %.3f below 128.2 ; with alpha_s low'
          ' as well the upper corner is %.2f' % (c, bot, top, bot - 122.2, 128.2 - top, top + V['V7'] - V['V0']))
print('S4: the type-II coefficient K1 uses against the allowance (referee: 0.00909 in [0.00843, 0.04955])')
print('  ln(0.00909/0.00843) = %.4f ; 0.00909/0.0217205 = %.3f' % (math.log(0.00909 / 0.00843), 0.00909 / 0.0217205))
