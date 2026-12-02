# Range R2 (heaviest vector mass <= Lambda_b) statistics from the full-grid scan.
import pickle, numpy as np
from collections import Counter
outs = []
for w in range(3): outs += pickle.load(open('scan_A_w%d.pkl' % w, 'rb'))
SCH = ['0.5', '1', '2', 'auto']
print("R2: field range limited by (heaviest vector mass) <= Lambda_b, direction by direction. Per lamN (162 points): D5 lowest / D5 lowest and interior ; winners when not D5 ; range of V_win/V_D5 ; phi_win/Lb ; interior?")
for lam in sorted(set(o['key'][1] for o in outs)):
    L = [o for o in outs if o['key'][1] == lam]
    for s in SCH:
        rs = [o['rg'][(s, 'R2')] for o in L]
        nD = sum(r['win_D5'] for r in rs); nDi = sum(r['win_D5'] and r['int_win'] for r in rs)
        non = [r for r in rs if not r['win_D5']]
        s_ = "  lamN=%-6g c=%-4s D5 lowest %3d, interior %3d" % (lam, s, nD, nDi)
        if non:
            w = Counter(r['win'].replace('colour', 'col').replace('identity', 'id')[:28] for r in non)
            rat = [r['V_win']/r['V_D5'] for r in non]; ph = [np.exp(r['lnphi_win']) for r in non]
            s_ += " | not D5: %s ; V_win/V_D5 %.2f-%.2f ; phi_win/Lb %.2f-%.2f ; interior %d of %d ; heaviest vector at winner/Lb %.2f-%.2f" % (dict(w), min(rat), max(rat), min(ph), max(ph), sum(r['int_win'] for r in non), len(non),
                    min(np.sqrt(r['m2max_win'])*np.exp(r['lnphi_win']) for r in non), max(np.sqrt(r['m2max_win'])*np.exp(r['lnphi_win']) for r in non))
        print(s_)
