import pickle, numpy as np
import scanfull as S
outs = pickle.load(open('scan_subset.pkl', 'rb'))
base = {}
for w in range(3):
    for o in pickle.load(open('scan_A_w%d.pkl' % w, 'rb')): base[o['key']] = o
print("enlarged library (72 directions) versus base library (59) on %d points; first-flat D5 at %d" % (len(outs), sum(o['first_D5'] for o in outs)))
for lam in sorted(set(o['key'][1] for o in outs)):
    L = [o for o in outs if o['key'][1] == lam]
    s_ = "  lamN=%-6g (%d pts):" % (lam, len(L))
    for sch in S.SCHEMES:
        r1 = [o['rg'][(sch, 'R1')] for o in L]; b1 = [base[o['key']]['rg'][(sch, 'R1')] for o in L]
        r3 = [o['rg'][(sch, 'R3')]['imin'] for o in L]; b3 = [base[o['key']]['rg'][(sch, 'R3')]['imin'] for o in L]
        gain = [r['V_win']/r['V_D5']-1 for r in r1 if not r['win_D5']]
        s_ += " c=%s: R1 lowest D5 %d (base %d)%s, deepest interior<=3Lb D5 %d (base %d) |" % (sch, sum(r['win_D5'] for r in r1), sum(r['win_D5'] for r in b1),
              (" [non-D5 lower by %.1e..%.1e rel.]" % (min(gain), max(gain))) if gain else '', sum(r['win_D5'] for r in r3), sum(r['win_D5'] for r in b3))
    print(s_)
