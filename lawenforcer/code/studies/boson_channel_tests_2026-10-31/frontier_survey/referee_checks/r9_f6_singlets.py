"""Referee check (31 Oct 2026): does the PS-singlet treatment decide the two-sector family F6?
F6 (screens.py): LL channels l g_C, RR channels a g_C, LR xi sqrt(a l) g_C (xi <= 1), g_C = 1/(1 + eps C2);
here the chi_minus channel is put at FULL RR strength, c_Sm = a (and c_Sp = 0 or a). Own closed forms (r1).
Output: r9_f6_singlets_output.txt"""
import os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(606)
OUT = []
def pr(*a):
    s = ' '.join(str(x) for x in a); OUT.append(s); print(s, flush=True)
N = 4_000_000
a = rng.uniform(0.9, 2.2, N); l = a*10**rng.uniform(-0.2, 0.5, N); xi = rng.uniform(0.7, 1.0, N); e = rng.uniform(0, 0.25, N)
g4, g2, g6 = 1/(1 + 4*e), 1/(1 + 2*e), 1/(1 + 6*e)
x10 = xi*np.sqrt(a*l)*g6
for lab, cm, cp in (('c_Sm = a, c_Sp = 0', a, 0*a), ('c_Sm = a, c_Sp = a', a, a), ('c_Sm = c_Sp = 0', 0*a, 0*a)):
    c1, c3, c13, cL3 = a*g4, a*g2, a*g6, l*g2
    Q = 1 - 3/8*c1 - c3/8 - 3/8*c13 - (cm + cp)/16
    Ku = 0.5 - c3/8 - x10/4 - cp/8; Kd = (c3 - cp)/8
    du = 1/8 - (cL3 + c3)/32 - cp/16; dun = (1 - cp)/16; dmin = np.minimum(du, dun)
    W = (2*c1 + c3 > 3*c13) & (c3 + 3*c13 > 4) & (c1 + c13 > 2) & (Q > 0)
    O = (Ku > 0) & (Kd > Ku)
    Rr = (dmin > 0) & (Ku**2 < 4*Q*dmin)
    m = W & O & Rr
    t = x10/((c1 + c3 + c13)/3) - 1
    msg = f'  {lab}: N = {N}, W&O = {int((W & O).sum())}, W&O&R = {int(m.sum())}'
    if m.any():
        msg += (f'; passers: t in [{t[m].min():+.3f}, {t[m].max():+.3f}], l/a in [{(l/a)[m].min():.3f}, {(l/a)[m].max():.3f}],'
                f' eps in [{e[m].min():.3f}, {e[m].max():.3f}]; example (a, l, xi, eps) = '
                f'{np.round([a[m][0], l[m][0], xi[m][0], e[m][0]], 4).tolist()}')
    pr(msg)
open(os.path.join(HERE, 'r9_f6_singlets_output.txt'), 'w', newline='\n').write('\n'.join(OUT) + '\n')
