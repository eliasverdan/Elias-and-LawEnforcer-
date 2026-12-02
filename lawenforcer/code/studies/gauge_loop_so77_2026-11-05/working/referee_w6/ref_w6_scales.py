"""Referee of W6, part 2: how robust is W5-EXCLUDED to the reading of 'where the completion appears'?

Inputs (not recomputed here): W4 N3's two self-consistent scenario-A points with the W1 scalars,
  S3: relation kappa_6 = kappa_4 imposed at c f with c = 4 pi        -> M_b = 5.0417e14 GeV, f = 1.284e15 GeV;
  S4: relation imposed at c f with c = 4 pi/sqrt24 = 2.565           -> M_b = 6.4512e14 GeV, f = 1.643e15 GeV;
  M_U = 8.6312e14 GeV (relation at M_b); f = sqrt2 M_b/g, g = 0.5553 at both points.
Near M_U the one-loop structure makes the self-consistency condition linear in logs:
  (b4 - bL)_PS ln(M_b/M_U) + (b4 - bL)_above ln(c f/M_b) = 0  ->  ln(M_b/M_U) = -kappa ln(c sqrt2/g),
  with kappa = 4/3 / (25/3) = 0.16 at one loop. kappa is fitted to S3 and S4 (two-loop) and checked for constancy.
W5's window map at S3's M_b (w5_window_output.json, C3): no D5 crossing above m_R at Lambda_b <= 9.49e15; first
crossing at 1.265e16 for all five representative cases. At M_b = 8.6312e14: no crossing at <= 7.11e15.
Partial-wave coefficients from ref_w6_pw.py (units s/f^2): strongest |a_0| = 1/(4 pi) (singlet, repulsive);
strongest attractive a_0 = 1/(16 pi) ((20';3,3)); NDA-type estimates for comparison.
"""
import math, json, sys
sys.stdout.reconfigure(encoding='utf-8')
PI = math.pi
MU, g = 8.6312e14, 0.5553
S3 = (5.0417e14, 1.284e15, 4 * PI); S4 = (6.4512e14, 1.643e15, 4 * PI / math.sqrt(24))
k3 = -math.log(S3[0] / MU) / math.log(S3[2] * math.sqrt(2) / g)
k4 = -math.log(S4[0] / MU) / math.log(S4[2] * math.sqrt(2) / g)
kap = 0.5 * (k3 + k4)
print(f'kappa from S3 = {k3:.5f}, from S4 = {k4:.5f} (one-loop estimate (4/3)/(25/3) = {4 / 25:.5f}); using {kap:.5f}')
def point(c):
    Mb = MU * (c * math.sqrt(2) / g) ** (-kap)
    f = math.sqrt(2) * Mb / g
    return Mb, f, c * f
# check: reproduce S3 and S4
for nm, (Mb0, f0, c0) in (('S3', S3), ('S4', S4)):
    Mb, f, L = point(c0)
    print(f'   control {nm}: M_b = {Mb:.4e} (W4 {Mb0:.4e}), f = {f:.4e} (W4 {f0:.4e})')
readings = [
    ('frozen primary: strongest channel, |Re a| <= 1/2 (sqrt(2 pi))', math.sqrt(2 * PI)),
    ('frozen soft: strongest channel, |a| <= 1 (sqrt(4 pi))', math.sqrt(4 * PI)),
    ('NDA with the coset\'s effective N = Ric + 1 = 9 (4 pi/3)', 4 * PI / 3),
    ('attractive channel only, |Re a| <= 1/2 (sqrt(8 pi))', math.sqrt(8 * PI)),
    ('attractive channel only, |a| <= 1 (sqrt(16 pi))', math.sqrt(16 * PI)),
    ('W3 NDA 4 pi f/sqrt24', 4 * PI / math.sqrt(24)),
    ('naive NDA 4 pi f (S3 itself)', 4 * PI),
    # run 2 addition: the scales with class N's transverse-vector J = 0 channels (ref_w6_amom.py, c_max = 0.271441;
    # strongest attractive eigenvalue +0.086718)
    ('all J=0 channels incl. transverse vectors, |Re a| <= 1/2', 1 / math.sqrt(2 * 0.271441)),
    ('all J=0 channels incl. transverse vectors, |a| <= 1', 1 / math.sqrt(0.271441)),
    ('attractive only, incl. transverse vectors, |Re a| <= 1/2', 1 / math.sqrt(2 * 0.086718)),
    ('attractive only, incl. transverse vectors, |a| <= 1', 1 / math.sqrt(0.086718)),
]
out = {'kappa': kap, 'rows': {}}
print('\nCompletion scale c f under each reading: (a) at the frozen S3 (f fixed), (b) self-consistently re-matched '
      '(relation imposed at c f, as S3 itself requires)')
for nm, c in readings:
    La = c * S3[1]
    Mb, f, Lb = point(c)
    out['rows'][nm] = dict(c=c, at_S3=La, sc_Mb=Mb, sc_f=f, sc_Lambda=Lb, gap_sc=2.435e18 / Lb)
    print(f'   {nm:62s} c = {c:6.3f}: (a) {La:.3e} GeV; (b) M_b = {Mb:.3e}, f = {f:.3e}, Lambda = {Lb:.3e} GeV, Mbar/Lambda = {2.435e18 / Lb:.0f}')
# EXCLUDED holds at any scenario-A point whose M_b satisfies sqrt(8 pi) M_b/g < 1.0e16 (soft) or sqrt(4 pi) M_b/g < 1e16 (primary)
print(f'\nFrozen rule as a condition on M_b alone (Lambda_U = sqrt(4 pi) M_b/g, soft sqrt(8 pi) M_b/g, g = {g}):')
print(f'   primary below 1.0e16 iff M_b < {1e16 * g / math.sqrt(4 * PI):.3e} GeV; soft below 1.0e16 iff M_b < {1e16 * g / math.sqrt(8 * PI):.3e} GeV; '
      f'every scenario-A point in the record has M_b <= M_U = {MU:.4e}')
# the most generous stacked reading: attractive channel, soft, plus the Coulomb log of compact-vector exchange (m_V = m_R)
mR = 4.518e13
def I_tu(eps): return (4 + eps) * math.log((2 + eps) / eps) - 2
def attractive_with_gauge(f, target):
    # channel (20';3,3): Q = -1; contact +s/(16 pi f^2); gauge (g^2 Q/(32 pi)) I(2 m^2/s) (repulsive there)
    lo, hi = 1.0, 2000.0
    for _ in range(200):
        mid = 0.5 * (lo + hi); s = mid * f * f
        a = mid / (16 * PI) - g * g / (32 * PI) * I_tu(2 * mR * mR / s)
        if a < target: lo = mid
        else: hi = mid
    return math.sqrt(lo)
for nm, f in (('at S3 (f = 1.284e15)', S3[1]),):
    r1, r2 = attractive_with_gauge(f, 0.5), attractive_with_gauge(f, 1.0)
    print(f'\nStacked generous reading {nm}: attractive channel with the full Coulomb log (m_V = m_R): {r1:.3f} f = {r1 * f:.3e} GeV '
          f'(soft {r2:.3f} f = {r2 * f:.3e} GeV)')
    out['stacked'] = dict(primary=r1 * f, soft=r2 * f)
# self-consistent version of the stacked soft reading
c = r2
Mb, f, L = point(c)
r2b = attractive_with_gauge(f, 1.0)
Mb, f, L = point(r2b)
print(f'   self-consistently re-matched (iterated once): c = {r2b:.3f}, M_b = {Mb:.3e}, f = {f:.3e}, Lambda = {L:.3e} GeV')
out['stacked_sc'] = dict(c=r2b, Mb=Mb, f=f, Lambda=L)
print('\nW5 window lower edge from W5\'s own map: at M_b = 5.04e14 in (9.49e15, 1.265e16]; at M_b = 8.63e14 in (7.11e15, 9.49e15] '
      '(f small) or (9.49e15, 1.265e16] (f = 0.5681). W5\'s rounded summary: 1.0e16.')
json.dump(out, open('ref_w6_scales_output.json', 'w'), indent=1)
print('done')
