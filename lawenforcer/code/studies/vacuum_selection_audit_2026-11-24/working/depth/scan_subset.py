# Re-run of the library analysis with the enlarged library (base + found.pkl) on a stratified subset; compare with the base scan.
import sys, pickle, numpy as np
import scanfull as S
extra = pickle.load(open('found.pkl', 'rb'))
lib = S.Library(extra); print("enlarged library: %d directions" % len(lib.names), flush=True)
base = {}
for w in range(3):
    for o in pickle.load(open('scan_A_w%d.pkl' % w, 'rb')): base[o['key']] = o
pts = [(Lb, lam, pat, fm) for Lb in S.LBS for lam in [0.003, 0.01, 0.03, 0.1, 1.0] for pat, fm in [('D', 0.3), ('S', 0.5681), ('H', 1e-3)]]
outs = []
for key in pts:
    o = S.analyse(*key, lib); b = base.get(key); outs.append(o)
    s = "%s first=%s |" % (key, 'D5' if o['first_D5'] else o['first'])
    for sch in S.SCHEMES:
        r1 = o['rg'][(sch, 'R1')]; r3 = o['rg'][(sch, 'R3')]['imin']
        s += " c=%s R1:%s%s R3int:%s(%.3f)" % (sch, 'D5' if r1['win_D5'] else r1['win'][:26], '(int)' if r1['int_win'] else '(bdry)', 'D5' if r3['win_D5'] else str(r3['win'])[:26], r3['V_win']/r3['V_D5'] if np.isfinite(r3['V_D5']) else np.nan)
        if b is not None:
            ch = (b['rg'][(sch, 'R1')]['win_D5'] != r1['win_D5']) or (b['rg'][(sch, 'R3')]['imin']['win_D5'] != r3['win_D5'])
            if ch: s += " [CHANGED vs base library]"
        s += " |"
    print(s, flush=True)
pickle.dump(outs, open('scan_subset.pkl', 'wb'))
print("DONE")
