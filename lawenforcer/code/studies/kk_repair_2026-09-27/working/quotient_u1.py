"""quotient_u1.py -- exploratory (27 Sep 2026): U(1) quotients N/U(1)_{p,q} (Witten M^{pq}-type 7-manifolds).

U(1)_{p,q}: (z, u) -> (e^{i p th} z, e^{i q th} u) on S^5 x S^3, z in C^3 (Hopf of S^5, generator J5 = (3/2)(B-L)),
u in C^2 with the right U(1) of SU(2)_R (generator J3 = 2 T3R). Free iff gcd(p, q) = 1.
Z = p J5 + q J3 = (3p/2)(B-L) + 2q T3R.  Surviving U(1)' = hypercharge iff <Y, Z> = 0 in the KK metric
<T15,T15> = 1/g~^2, <T3R,T3R> = 1/gR^2  <=>  q/p = -gR^2/g~^2 = -(2/3)(a/b)^2 (flux relations).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import math
from fractions import Fraction as F

out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)

SM = {  # (B-L, T3R) of the LR components of one family (left-handed Weyl) and of the Higgs / Majorana components
    'Q (u_L,d_L)': (F(1, 3), F(0)), 'u^c': (F(-1, 3), F(-1, 2)), 'd^c': (F(-1, 3), F(1, 2)),
    'L (nu,e)': (F(-1), F(0)), 'nu^c': (F(1), F(-1, 2)), 'e^c': (F(1), F(1, 2)),
    'H_u (bidoublet, T3R=+1/2)': (F(0), F(1, 2)), 'H_d (bidoublet, T3R=-1/2)': (F(0), F(-1, 2)),
    'Delta_R^0 (nu^c nu^c partner)': (F(-2), F(1)),
}
def Zc(p, q, bl, t3r): return F(3 * p, 2) * bl + 2 * q * t3r
def Yc(bl, t3r): return t3r + bl / 2

say('orthogonality to Y:  <Y,Z> = 2p/g~^2 + 2q/gR^2 = 0  ->  q/p = -(2/3)(a/b)^2 with the flux KK relations')
for name, ab in (('equal radii', 1.0), ('Einstein product sqrt2', math.sqrt(2)), ('N data 1.32716', 1.32716), ('N3 (LR-Delta) 1.2992', 1.2992)):
    x = -(2 / 3) * ab * ab
    fr = F(x).limit_denominator(12)
    say('  %-24s q/p = %+.5f  ~ %s  (p, q) = (%d, %d), mismatch %.2f %%' % (name, x, fr, fr.denominator, fr.numerator,
        100 * (float(fr) / x - 1)))

for (p, q) in ((3, -4), (3, -2), (6, -7), (1, 0), (0, 1), (2, 3)):
    say('\n(p, q) = (%d, %d): Z = %s (B-L) + %s T3R' % (p, q, F(3 * p, 2), 2 * q))
    for name, (bl, t3) in SM.items():
        z = Zc(p, q, bl, t3)
        say('   %-32s Y = %+5s  Z = %+6s  -> %s' % (name, Yc(bl, t3), z, 'untwisted survivor' if z == 0 else 'needs a charge-%s line bundle' % z))
say('\n(2,3): Z = 3(B-L) + 6 T3R = 6Y: quotienting by hypercharge itself (kills every Y != 0 state): excluded.')
say('No (p,q) keeps Q (needs p = 0) and the Higgs (needs q = 0) untwisted simultaneously; every family needs')
say('per-multiplet monopole bundles (spin^c charges), i.e. the family is an input multiplet by multiplet.')

open(str(_REPO / "code/studies/kk_repair_2026-09-27/working/quotient_u1_output.txt"),
     'w', encoding='utf-8').write('\n'.join(out) + '\n')
