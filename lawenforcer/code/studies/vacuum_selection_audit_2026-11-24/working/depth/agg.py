# Aggregate the full-grid library scan.  usage: py -3.11 agg.py <tag> <nworkers>
import sys, pickle, numpy as np
from collections import Counter, defaultdict
tag, nw = sys.argv[1], int(sys.argv[2])
outs = []
for w in range(nw): outs += pickle.load(open('scan_%s_w%d.pkl' % (tag, w), 'rb'))
SCH = ['0.5', '1', '2', 'auto']
print("points read: %d ; failed: %d" % (len(outs), sum('rg' not in o for o in outs)))
for o in outs:
    if 'rg' not in o: print("  FAIL", o['key'], o.get('fail'))
outs = [o for o in outs if 'rg' in o]
by = defaultdict(list)
for o in outs: by[(o['key'][0], o['key'][1])].append(o)
tot = Counter()
def short(nm): return nm.replace('colour', 'col').replace('identity', 'id').replace('(R rank-1)', '').replace('-parity (L rank-1)', "'")[:30]
hdr = "%-9s %-6s %3s | %5s | %5s %5s | %5s %5s | %5s %5s | %5s %5s %5s | %5s %5s | %-17s | %s" % ('Lambda_b', 'lamN', 'N', '(1)', '(2)', "(2')", '(3)', '(3i)', '(4)', '(4i)', '(3p)', '(4p)', '(4pi)', '(6)', '(6a)', 'phiD5/Lb c=1 [auto]', 'deepest when not D5: (2) | (6) c=1 | (3)/(4) R1')
print(hdr)
rows = []
for key in sorted(by):
    L = by[key]; n = len(L)
    c1 = sum(o['first_D5'] for o in L)
    c2 = sum(o['fo']['win_D5'] for o in L); c2p = sum(o['fo']['winR1_D5'] for o in L)
    c3 = sum(o['rg'][('1', 'R1')]['win_D5'] for o in L); c3i = sum(o['rg'][('1', 'R1')]['win_D5'] and o['rg'][('1', 'R1')]['int_D5'] for o in L)
    c4 = sum(all(o['rg'][(s, 'R1')]['win_D5'] for s in SCH) for o in L)
    c4i = sum(all(o['rg'][(s, 'R1')]['win_D5'] and o['rg'][(s, 'R1')]['int_D5'] for s in SCH) for o in L)
    c3p = sum(o['rg'][('1', 'R1p')]['win_D5'] for o in L)
    c4p = sum(all(o['rg'][(s, 'R1p')]['win_D5'] for s in SCH) for o in L)
    c4pi = sum(all(o['rg'][(s, 'R1p')]['win_D5'] and o['rg'][(s, 'R1p')]['int_D5'] for s in SCH) for o in L)
    c6 = sum(o['rg'][('1', 'R3')]['imin']['win_D5'] for o in L); c6a = sum(all(o['rg'][(s, 'R3')]['imin']['win_D5'] for s in SCH) for o in L)
    ph = [np.exp(o['rg'][('1', 'R3')]['imin']['lnphi_D5']) for o in L if np.isfinite(o['rg'][('1', 'R3')]['imin']['V_D5'])]
    pha = [np.exp(o['rg'][('auto', 'R3')]['imin']['lnphi_D5']) for o in L if np.isfinite(o['rg'][('auto', 'R3')]['imin']['V_D5'])]
    w2 = Counter(short(o['fo']['win']) for o in L if not o['fo']['win_D5'])
    w6 = Counter(short(str(o['rg'][('1', 'R3')]['imin']['win'])) for o in L if not o['rg'][('1', 'R3')]['imin']['win_D5'])
    w3 = Counter(s+':'+short(o['rg'][(s, 'R1')]['win']) for o in L for s in SCH if not o['rg'][(s, 'R1')]['win_D5'])
    phs = ("%.3g-%.3g" % (min(ph), max(ph)) if ph else 'none<3Lb')+(" [%.3g-%.3g]" % (min(pha), max(pha)) if pha else ' [none]')
    print("%-9.3e %-6g %3d | %5d | %5d %5d | %5d %5d | %5d %5d | %5d %5d %5d | %5d %5d | %-17s | %s | %s | %s" % (key[0], key[1], n, c1, c2, c2p, c3, c3i, c4, c4i, c3p, c4p, c4pi, c6, c6a, phs, dict(w2) or '-', dict(w6) or '-', dict(w3) or '-'))
    for k, v in [('n', n), ('1', c1), ('2', c2), ("2'", c2p), ('3', c3), ('3i', c3i), ('4', c4), ('4i', c4i), ('3p', c3p), ('4p', c4p), ('4pi', c4pi), ('6', c6), ('6a', c6a)]: tot[k] += v
print("TOTAL: " + "  ".join("(%s)=%d" % (k, tot[k]) for k in ['n', '1', '2', "2'", '3', '3i', '4', '4i', '3p', '4p', '4pi', '6', '6a']))
print("""columns: N points (Majorana patterns) ; (1) D5 first-flat on the library ; (2) D5 deepest radial minimum at fixed order mu=mu*, phi unrestricted ;
 (2') same with phi<=Lambda_b (boundary value if the minimum lies outside) ; (3) D5 lowest RG-improved (c=1) within phi<=Lambda_b ; (3i) and that lowest point is an
 interior minimum (not the boundary phi=Lambda_b) ; (4)/(4i) same for all of c=0.5,1,2,auto ; (3p),(4p),(4pi) same within the scheme's perturbative window ;
 (6)/(6a) D5 is the deepest INTERIOR minimum for phi<=3 Lambda_b, c=1 / all c.   All on the direction library (59 + found directions).""")
# per-scheme breakdown of R1 and R3 results by lamN
print("\nPer scheme, summed over Lambda_b and patterns (162 points per lamN): D5 lowest in R1 / of which interior / D5 deepest interior min in R3 / D5 interior min exists in R1")
for lam in sorted(set(k[1] for k in by)):
    L = [o for k in by if k[1] == lam for o in by[k]]
    s_ = "lamN=%-6g" % lam
    for s in SCH:
        s_ += " | c=%-4s %3d / %3d / %3d / %3d" % (s, sum(o['rg'][(s, 'R1')]['win_D5'] for o in L), sum(o['rg'][(s, 'R1')]['win_D5'] and o['rg'][(s, 'R1')]['int_D5'] for o in L),
                                                 sum(o['rg'][(s, 'R3')]['imin']['win_D5'] for o in L), sum(bool(np.isfinite(o['rg'][(s, 'R1')]['imin']['V_D5'])) for o in L))
    print(s_)
# depth ratios and D5 position spread over c
print("\nSpread over schemes of the D5 interior minimum (R3): phi_D5/Lb and depth, per (Lambda_b, lamN), pattern D 0.3")
for key in sorted(by):
    for o in by[key]:
        if o['key'][2] == 'D' and o['key'][3] == 0.3:
            s_ = "%-9.3e %-6g mu*/Lb=%.4f FO: phi=%.4f V=%.3e |" % (key[0], key[1], np.exp(o['t_star']-o['tb']), np.exp(o['fo']['lnphi_D5']), o['fo']['V_D5'])
            for s in SCH:
                r = o['rg'][(s, 'R3')]['imin']
                s_ += " c=%s: phi=%.4f V=%.3e Mmax/Lb=%.3f non/D5=%.3f(%s) |" % (s, np.exp(r['lnphi_D5']), r['V_D5'], np.sqrt(r['m2max_D5'])*np.exp(r['lnphi_D5']), r['V_non']/r['V_D5'] if np.isfinite(r['V_D5']) else np.nan, short(str(r['non']))[:16])
            print(s_)
