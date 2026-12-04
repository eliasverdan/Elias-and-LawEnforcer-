"""Referee check r3: the note's arithmetic, redone independently (nothing imported from snc_checks.py).

  N1  SO(10) Dynkin indices from highest weights (Weyl dimension formula, C2 = <l, l+2rho>/2 in the T(10) = 1
      normalisation), reality types, and b0 for the soldered contents (NC convention: b0 > 0 is AF).
  N2  The PS-phase b-vector of K2 from SU(4) x SU(2) x SU(2) indices (14D convention b = -b0).
  N3  Planck anchoring: 1/alpha_L - 1/alpha_4 at Mbar_Pl, the b_L - b_4 needed, and the c' that would absorb the gap
      (the C1 term), with tau_p at that M_X.
  N4  The (Phi, T) numbers.
  N5  The f_X lever: required f_X/fbar before and after the audit's correction, and |gamma|/alpha versus a/b.
  N6  C2's loop-fixed remnants against the audit's corrected M_*.
"""
import math, itertools
from fractions import Fraction as Fr
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent / 'r3_numbers_output.txt'
log = []
def p(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); log.append(s)

# ---------------- N1: SO(10) = D5
rho = [Fr(4), Fr(3), Fr(2), Fr(1), Fr(0)]
pos_roots = []
for i in range(5):
    for j in range(i+1, 5):
        r1 = [0]*5; r1[i] = 1; r1[j] = -1; pos_roots.append(r1)
        r2 = [0]*5; r2[i] = 1; r2[j] = 1; pos_roots.append(r2)
def ip(u, v): return sum(Fr(a)*Fr(b) for a, b in zip(u, v))
def dim(lam):
    lr = [Fr(a) + b for a, b in zip(lam, rho)]
    num = 1; den = 1
    for r in pos_roots:
        num *= ip(lr, r); den *= ip(rho, r)
    return Fr(num, 1)/den
def C2(lam):
    return ip(lam, [Fr(a) + 2*b for a, b in zip(lam, rho)])/2
h = Fr(1, 2)
irreps = {'10': [1, 0, 0, 0, 0], '16': [h]*5, '45': [1, 1, 0, 0, 0], '54': [2, 0, 0, 0, 0],
          '120': [1, 1, 1, 0, 0], '126': [1, 1, 1, 1, 1], '210': [1, 1, 1, 1, 0]}
Tind = {}
for k, lam in irreps.items():
    d = dim([Fr(x) for x in lam]); c = C2([Fr(x) for x in lam]); T = d*c/45
    Tind[k] = T
    p(f'N1 SO(10) {k:>4s}: dim {d}, C2 {c}, T {T}')
lam144 = [Fr(3, 2)] + [h]*4
Tind['144'] = dim(lam144)*C2(lam144)/45
p(f'N1 SO(10)  144: dim {dim(lam144)}, C2 {C2(lam144)}, T {Tind["144"]} (16x16 = 10+120+126 and 16x16bar = 1+45+210 hold no 54, so a 54 Yukawa needs a spinor-type fermion beyond the 16s; the next one is the 144)')
CA = Tind['45']
p(f'N1 C_A = T(45) = {CA}; reality: 10, 45, 54, 120, 210 real; 16 and 126 complex (D5, rank odd)')
def b0(weyl, cplx, real):
    return Fr(11, 3)*CA - Fr(2, 3)*sum(Tind[r] for r in weyl) - Fr(1, 3)*sum(Tind[r] for r in cplx) - Fr(1, 6)*sum(Tind[r] for r in real)
base = (['16']*3, ['126', '10'], ['54'])
cases = [('soldered: 3x16 + 54(+1) real + 126 + 10 complex', base),
         ('  + T (real 10)', (base[0], base[1], base[2] + ['10'])),
         ('  + 120 complex', (base[0], base[1] + ['120'], base[2])),
         ('  + 120 real', (base[0], base[1], base[2] + ['120'])),
         ('  + 210 real', (base[0], base[1], base[2] + ['210'])),
         ('  + 120 complex + 210', (base[0], base[1] + ['120'], base[2] + ['210'])),
         ('  + 120 real + 210', (base[0], base[1], base[2] + ['120', '210'])),
         ('  10 taken real instead of complex', (base[0], ['126'], ['54', '10'])),
         ('  + one Weyl 144', (base[0] + ['144'], base[1], base[2]))]
for lab, (w, c, r) in cases:
    v = b0(w, c, r)
    p(f'N1 b0 {lab:48s} = {v} = {float(v):+.3f}')

# ---------------- N2: PS b-vector of K2 (14D convention: 1/alpha(mu) = 1/alpha(mR) - b/(2 pi) ln(mu/mR))
T4 = {'1': Fr(0), '4': Fr(1, 2), '6': Fr(1), '10': Fr(3), '15': Fr(4)}
T2 = {'1': Fr(0), '2': Fr(1, 2), '3': Fr(2)}
d4 = {'1': 1, '4': 4, '6': 6, '10': 10, '15': 15}; d2 = {'1': 1, '2': 2, '3': 3}
def ps_b(scal_cplx):
    fam = [('4', '2', '1'), ('4', '1', '2')]
    b4 = -Fr(44, 3) + Fr(2, 3)*3*sum(T4[a]*d2[bL]*d2[bR] for a, bL, bR in fam) \
         + Fr(1, 3)*sum(T4[a]*d2[bL]*d2[bR] for a, bL, bR in scal_cplx)
    bL = -Fr(22, 3) + Fr(2, 3)*3*sum(d4[a]*T2[bL]*d2[bR] for a, bL, bR in fam) \
         + Fr(1, 3)*sum(d4[a]*T2[bL]*d2[bR] for a, bL, bR in scal_cplx)
    bR = -Fr(22, 3) + Fr(2, 3)*3*sum(d4[a]*d2[bL]*T2[bR] for a, bL, bR in fam) \
         + Fr(1, 3)*sum(d4[a]*d2[bL]*T2[bR] for a, bL, bR in scal_cplx)
    return b4, bL, bR
K2 = [('1', '2', '2'), ('15', '2', '2'), ('10', '1', '3'), ('10', '3', '1'), ('6', '1', '1'), ('6', '1', '1')]
b4, bL, bR = ps_b(K2)
p(f'N2 K2 PS b = ({b4}, {bL}, {bR})  (14D: 4/3, 26/3, 26/3); b_L - b_4 = {bL - b4}')

# ---------------- N3: Planck anchoring
mR = 4.517990e13; ai2, ai3 = 42.97, 38.94
MbarPl = 2.435e18
d0 = ai2 - ai3
def inv_alphas(mu):
    t = math.log(mu/mR)
    return ai3 - float(b4)*t/(2*math.pi), ai2 - float(bL)*t/(2*math.pi)
a4P, aLP = inv_alphas(MbarPl)
p(f'N3 at Mbar_Pl: 1/alpha_4 = {a4P:.3f}, 1/alpha_L = {aLP:.3f}, 1/alpha_L - 1/alpha_4 = {aLP - a4P:+.3f} (note: -8.69)')
p(f'N3 unification at Mbar_Pl needs b_L - b_4 = {2*math.pi*d0/math.log(MbarPl/mR):.3f} (note: 2.32; K2 has {float(bL-b4):.3f})')
tU = 2*math.pi*d0/float(bL - b4)
p(f'N3 one-loop crossing (K2): {mR*math.exp(tU):.3e} GeV (note: 1.43e15)')
for MX, lab in ((MbarPl, 'Mbar_Pl'), (0.8*MbarPl, '0.8 Mbar_Pl (M_X = sqrt2 g (a+b) with a+b ~ Mbar_Pl)'), (1e17, '1e17')):
    i4, iL = inv_alphas(MX)
    cp = (i4 - iL)/(i4 + iL)        # f6 = 1 + c', f4 = 1 - c' => c' = (1/a4 - 1/aL)/(1/a4 + 1/aL)
    p(f'N3 c\' that absorbs the gap with M_X = {lab}: c\' = {cp:+.4f} (healthy |c\'| < 1)')
# tau_p at M_X ~ Mbar_Pl relative to the bound: tau ~ M_X^4/alpha_U^2
MstarK2 = 5.65e15; aU_star = 1/37.9
i4, iL = inv_alphas(MbarPl); aU_P = 2/(i4 + iL)
tau = 2.4e34*(MbarPl/MstarK2)**4*(aU_star/aU_P)**2
p(f'N3 tau_p with M_X = Mbar_Pl and c\' fitted: ~ {tau:.1e} yr (bound 2.4e34; Hyper-K reach ~ 1e35)')

# ---------------- N4: (Phi, T)
gU = math.sqrt(4*math.pi/(ai3 - float(b4)*tU/(2*math.pi)))
MU1 = mR*math.exp(tU)
apb = MU1/(math.sqrt(2)*gU); b_ = apb/2
v = 246.22
mu_max = v**2/(4*b_)
p(f'N4 (a+b) = M_U/(sqrt2 g_U) = {apb:.3e}; b = (a+b)/2 = {b_:.3e} GeV; mu <= v^2/(4b) = {mu_max:.3e} GeV; mu/b <= {mu_max/b_:.2e}')
p(f'N4 with v_T^2/v^2 <= 0.1: mu <= {0.1*mu_max:.2e} GeV')
for mu, lab in ((b_, 'mu = b'), (MbarPl, 'mu = Mbar_Pl')):
    p(f'N4 natural {lab}: v_T = sqrt(4 mu b) = {math.sqrt(4*mu*b_):.3e} GeV')

# ---------------- N5: f_X lever
ratios = {'record (0.276)': 0.276, 'audit 2022 W0 (0.240)': 0.240, 'audit 2017 W0 (0.222)': 0.222}
for lab, r in ratios.items():
    F = (1/r)**4
    p(f'N5 K2 M_U/M_* = {lab}: tau_p factor needed {F:.0f}, f_X/fbar = {math.sqrt(F):.1f}')
for f in (1.14, 1.28):
    p(f'N5 note recipe 170 x {f}^4: f_X/fbar = {math.sqrt(170*f**4):.1f}')
for ab in (1.0, 1.3/0.7, 3.0):
    c = (ab + 1/ab)/2
    ks = [(F - 1)/(F + c) for F in (13, 17, 21)]
    p(f'N5 a/b = {ab:.2f} (c = {c:.3f}): |gamma|/alpha for f_X/fbar = 13, 17, 21: ' + ', '.join(f'{k:.3f}' for k in ks)
      + f'; X magnetic-moment coefficient kappa_X = fbar/f_X = {1/13:.3f}-{1/21:.3f} (gauge value 1)')

# ---------------- N6: C2 remnants against the corrected M_*
r20, r133 = 0.2757, 0.3376
t = tU
for _ in range(80):
    g = math.sqrt(4*math.pi/(ai3 - float(b4)*t/(2*math.pi)))
    t = (d0 + (4/3)*(-math.log(r20*g))/(2*math.pi) - 1.0*(-math.log(r133*g))/(2*math.pi))*2*math.pi/float(bL - b4)
fac = math.exp(t - tU)
p(f'N6 remnant factor on M_U = {fac:.4f}; one-loop M_U = {mR*math.exp(t):.3e}; two-loop base 1.353e15 x factor = {1.353e15*fac:.3e}')
for Ms, lab in ((4.7e15, 'superseded 4.7e15'), (5.65e15, 'audit 2022 (K2) 5.65e15'), (1.353e15/0.222, 'audit 2017 (K2) 6.09e15')):
    p(f'N6 M_U/M_* with M_* = {lab}: one-loop {mR*math.exp(t)/Ms:.3f}, two-loop base {1.353e15*fac/Ms:.3f}')
OUT.write_text('\n'.join(log) + '\n', encoding='utf-8')
