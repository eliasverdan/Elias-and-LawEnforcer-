"""nge_lp_check.py -- post-referee check of finding F1 (NG-V5-dagger scoping, 15 Oct 2026).
Linear programmes over the 16 sectors: tree level -D r(s)^2 (r = arena rank; ratio V2/V1 as given) plus a one-loop
functional linear in the twist counts with a free coefficient in [-1, 1] per field (either statistics). Maximal margin
E(s) - E(B-I-I) over the other 15 sectors (positive: a strict window for B-I-I). Self-contained; X_R in the model's
convention (4,1,2) for the arena ranks; twist counts as in the door note's h22_twist_identity.py.
Output: nge_lp_check_output.txt (stdout, captured at the run)."""
import os
import sys
sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "scripts", "_deps")))
import itertools
import numpy as np
from scipy.optimize import linprog
SU4 = {'A': (0,0,0,0), 'B': (1,1,1,0), 'C': (0,0,1,2), 'D': (1,1,2,2)}
SU2 = {'I': (0,0), 'w': (1,2)}
SECT = [(a,b,c) for a in SU4 for b in SU2 for c in SU2]
def w4(rep, e):
    if rep == '1': return [0]
    if rep == '4': return [x % 3 for x in e]
    if rep == '4b': return [(-x) % 3 for x in e]
    if rep == '6': return [(e[i]+e[j]) % 3 for i in range(4) for j in range(i+1,4)]
    if rep == '10': return [(e[i]+e[j]) % 3 for i in range(4) for j in range(i,4)]
    if rep == '15': return [(e[i]-e[j]) % 3 for i in range(4) for j in range(4) if i != j] + [0,0,0]
def w2(rep, f):
    if rep == '1': return [0]
    if rep == '2': return [f[0] % 3, f[1] % 3]
    if rep == '3': return [(f[0]-f[1]) % 3, 0, (f[1]-f[0]) % 3]
def tw(field, s):
    r4, rl, rr = field
    return sum(1 for a in w4(r4, SU4[s[0]]) for b in w2(rl, SU2[s[1]]) for c in w2(rr, SU2[s[2]]) if (a+b+c) % 3)
RANK = {}
for s in SECT:
    e, fR = SU4[s[0]], SU2[s[2]]
    ok = [[(e[I] + fR[a]) % 3 == 0 for a in range(2)] for I in range(4)]   # X_R as (4,1,2) in the model convention
    r = 0
    for I1 in range(4):
        for a1 in range(2):
            if ok[I1][a1]:
                r = max(r, 1)
                for I2 in range(4):
                    if I2 != I1 and ok[I2][1-a1]: r = 2
    RANK[s] = r
CONE = [('15','1','1'), ('1','3','1'), ('1','1','3'), ('4b','1','2'), ('4','2','1')]
contents = {
  'cone': CONE,
  'cone + (1,2,2)': CONE + [('1','2','2')],
  'cone + (1,2,2) + bulk 16': CONE + [('1','2','2'), ('4','2','1'), ('4b','1','2')],
  'cone + (1,2,2) + (15,2,2) + bulk 16': CONE + [('1','2','2'), ('15','2','2'), ('4','2','1'), ('4b','1','2')],
  'cone + (6,1,1)': CONE + [('6','1','1')],
  'cone + (10,1,3)': CONE + [('10','1','3')],
}
B = ('B','I','I')
def best_margin(content, ratio):
    # variables: c_f in [-1,1] per field, D in [0,1], m ; maximise m s.t. E(s) - E(B) >= m, E = -D*tree(rank) + sum c_f t_f
    nf = len(content)
    tree = {0: 0.0, 1: 1.0, 2: ratio}
    nv = nf + 2
    A, b = [], []
    for s in SECT:
        if s == B: continue
        row = np.zeros(nv)
        for i, f in enumerate(content):
            row[i] = -(tw(f, s) - tw(f, B))
        row[nf] = (tree[RANK[s]] - tree[RANK[B]])      # -( -D t(s) + D t(B) )
        row[nf+1] = 1.0
        A.append(row); b.append(0.0)
    c = np.zeros(nv); c[-1] = -1.0
    bounds = [(-1,1)]*nf + [(0,1), (None, 1.0)]
    res = linprog(c, A_ub=np.array(A), b_ub=np.array(b), bounds=bounds, method='highs')
    return res.x[-1] if res.status == 0 else None
for name, cont in contents.items():
    print('%-38s' % name, '  '.join('V2/V1=%-4g margin %+.4f' % (r, best_margin(cont, r)) for r in (4.0, 2.0, 1.2)))
# R1 at tree level: B tree = 1/4 A + 3/4 D at ratio 4
print('ranks A,B,D:', RANK[('A','I','I')], RANK[B], RANK[('D','I','I')], ' tree identity at 4: -1 == 1/4*(-4) + 3/4*0 ->', -1 == 0.25*(-4) + 0.75*0)
