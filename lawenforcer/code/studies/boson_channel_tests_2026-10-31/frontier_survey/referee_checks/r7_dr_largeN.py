"""Referee check (31 Oct 2026): DR sec. 5 row 'large-N adjoint-only (Sm=Sp=0)': uniform non-singlet exchange s with
both singlets unexchanged. Exact: V_E - Q = (2c1 + c3 - 3c13)/8 = 0 (eta_eff = 0), so the strict window W is EMPTY;
on the weak window 1 < s < 8/7 the depth ratio is (4 - 3s)^2/(2(8 - 7s)(2 - s)) (own closed forms), = 0.5 at s -> 1,
= 1 at s = 2 - 2/sqrt(5) = 1.1056. DR's 'W in [1.1252, 1.142], min ratio 1.80' is then a floating-point artifact.
Output: r7_dr_largeN_output.txt"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'depth'))
from fast_scan import conds, CH
OUT = []
def pr(*a):
    s = ' '.join(str(x) for x in a); OUT.append(s); print(s, flush=True)
pr('DR largeN_adj_only (uniform non-singlet s, Sm = Sp = 0)')
for s in (1.001, 1.02, 1.05, 1.08, 1.10, 1.1056, 1.12, 1.1252, 1.13, 1.142):
    C = np.array([[s if k not in ('Sm', 'Sp') else 0.0 for k in CH]])
    W, O, R, ratio, q = conds(C)
    Q, Ku, Kd, du, VE, VS, VT, dun = q[0]
    exact = (4 - 3*s)**2/(2*(8 - 7*s)*(2 - s))
    pr(f'  s = {s:7.4f}: fast_scan V_E - Q = {VE - Q:+.2e} (exact 0); W(fast) {bool(W[0])}; O {bool(O[0])}; '
       f'ratio(fast) {ratio[0]:.4f}; exact ratio {exact:.4f}')
pr(f'  ratio = 1 at s = {2 - 2/np.sqrt(5):.5f}; uniform su(16) WITH chi_minus (Sm = s): 2(4-3s)^2/((16-15s)(4-2s)) = 1 at s = 1')
open(os.path.join(HERE, 'r7_dr_largeN_output.txt'), 'w', newline='\n').write('\n'.join(OUT) + '\n')
