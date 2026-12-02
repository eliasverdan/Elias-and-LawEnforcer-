"""r2c_channels.py - Scoping CB route R2: channels, most attractive channel (HEURISTIC), necessary condition for W1.
Reads cands_pass{1,2}.pkl from r2b_enumerate.py. 20 Nov 2026.

PER CANDIDATE
 b0, b1 of H_C (two-loop, Weyl: b1 = (34/3) C_G^2 - sum (10/3 C_G + 2 C_R) T_R), alpha* = -4 pi b0/b1 when b1 < 0,
   ladder critical coupling alpha_c = 2 pi / (3 DeltaC2_MAC); flag IRFP when alpha* < alpha_c (HEURISTIC: the theory
   probably flows to a fixed point and forms no condensate). Simple H_C only.
 HCV: the hyperfermions are vector-like under H_C alone (every one can sit in a hypercolour-singlet bilinear).
 Channels: all Lorentz-scalar bilinears. For two different fields, or a field with multiplicity >= 2, every
   (H_C irreducible) x (PS irreducible) of the product; for a single field Sym^2 x Sym^2 and Lambda^2 x Lambda^2.
   MAC = largest Delta C2 of H_C. Tie-break among PS irreducibles of the MAC channel: Delta C2 of SU(4), SU(2)_L,
   SU(2)_R summed with EQUAL couplings (CHOICE; the three numbers are printed).
 W: the wanted singlet (SM singlet, B-L != 0) occurs in the PS content of some hypercolour-singlet bilinear
   (either orientation L<->R); WM: it occurs in the MAC channel; WT: it is the PS tie-break winner of the MAC channel.
 LA (Lemma A, necessary for W1 when a hypercolour-singlet condensate gives mass to all hyperfermions and leaves
   exactly G_SM): for every hypercolour irreducible R, V_Rbar restricted to G_SM is the conjugate of V_R restricted,
   and for self-conjugate R the form has the right symmetry (SM-real constituents of the wrong type even).
   Tested in both orientations.
 Class: V = HCV and MAC is a hypercolour singlet; T = MAC is hypercolour-charged (tumbling); M = MAC is a singlet
   but some hyperfermions have no hypercolour-singlet partner.

EXPECTED OUTCOME (written before the first run):
 PASS 1: no candidate satisfies LA (Lemma A with Lemma B: within the box SM-vector-like implies a PS mass term, and
   the kernel found by r2e has 128 dimensions a side). The wanted singlet is absent from every hypercolour-singlet
   bilinear of pseudo-real hyper-families, present (W) for (16;V) of SO(n) and for (16;F)+(16;Fb), but never the
   tie-break winner (WT = 0): the winner is the bidoublet (1,2,2) or the sextet (6,1,1). Tumbling candidates: a few
   (two-index representations), outcome unknown to me.
 PASS 2: LA can hold only for pseudo-real R with multiplicity-free real PS content; I expect zero or very few LA
   candidates and none with W and LA together inside the box (the hand candidate Sp(8) with (6,1,3)+(15,1,1)+
   (20',1,1)+(1,1,1) has T4 = 120 > 70.6).
"""
import sys, pickle, math
from fractions import Fraction as Fr
from cb_lib import *

which = sys.argv[1]
cands = pickle.load(open('cands_pass%s.pkl' % which, 'rb'))
out = open('out_r2c_pass%s.txt' % which, 'w')
SHOWMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 60


def log(s=''):
    out.write(s + '\n')


def fname(f):
    (r, Rn), k = f
    return '%s%s;%s)' % ('' if k == 1 else '%d x ' % k, ps_name(r)[:-1], Rn)


def lemmaA(fields, G, reps, mir):
    inv = {v: k for k, v in reps.items()}
    sec = {}
    for (r, Rn), k in fields:
        rr = mirror(r) if mir else r
        d = sec.setdefault(Rn, {})
        for s, m in ps_to_sm(rr).items():
            d[s] = d.get(s, 0) + m * k
    for Rn, d in sec.items():
        Rc = inv[G.conj(reps[Rn])]
        dc = sec.get(Rc, {})
        if {sm_conj(s): m for s, m in d.items()} != dc:
            return False
        if Rc == Rn:
            eps = G.FS(reps[Rn])
            for s, m in d.items():
                if sm_FS(s) == -eps and m % 2:
                    return False
    return True


def analyse(cd):
    gname = cd['group']
    G = hc_group(gname)
    reps = HC[gname]['reps']
    inv = {v: k for k, v in reps.items()}
    fields = cd['fields']
    res = dict(cd)
    # hypercolour vector-likeness
    hd = {}
    for (r, Rn), k in fields:
        hd[Rn] = hd.get(Rn, 0) + k * PS.dim(r)
    hcv = True
    for Rn, n in hd.items():
        Rc = inv[G.conj(reps[Rn])]
        if Rc != Rn and hd.get(Rc, 0) != n:
            hcv = False
        if Rc == Rn and G.FS(reps[Rn]) == -1 and n % 2:
            hcv = False
    res['HCV'] = hcv
    # channels
    ch = []
    for i in range(len(fields)):
        for j in range(i, len(fields)):
            (r1, R1n), k1 = fields[i]
            (r2, R2n), k2 = fields[j]
            R1, R2 = reps[R1n], reps[R2n]
            if i < j or k1 >= 2:
                pscont = PS.tensor(r1, r2)
                for X in G.tensor(R1, R2):
                    ch.append((G.C2(R1) + G.C2(R2) - G.C2(X), i, j, X, 'any', pscont))
            else:
                hs, ha = G.symalt(R1)
                ps_s, ps_a = PS.symalt(r1)
                for X in hs:
                    ch.append((G.C2(R1) + G.C2(R1) - G.C2(X), i, j, X, 'sym', ps_s))
                for X in ha:
                    if ps_a:
                        ch.append((G.C2(R1) + G.C2(R1) - G.C2(X), i, j, X, 'alt', ps_a))
    ch = [c for c in ch if c[5]]
    mac = max(c[0] for c in ch)
    res['mac'] = mac
    macs = [c for c in ch if c[0] == mac]
    triv = G.trivial()
    res['mac_singlet'] = all(c[3] == triv for c in macs)
    res['mac_any_singlet'] = any(c[3] == triv for c in macs)

    def has_w(psd):
        return any(wanted(p) or wanted(mirror(p)) for p in psd)
    res['W'] = any(c[3] == triv and has_w(c[5]) for c in ch)
    res['WM'] = any(has_w(c[5]) for c in macs)
    # tie-break
    lines = []
    wt = False
    best_names = set()
    for c in macs:
        (r1, R1n), _ = fields[c[1]]
        (r2, R2n), _ = fields[c[2]]
        sc = []
        for p in c[5]:
            d = [x + y - z for x, y, z in zip(PS.C2f(r1), PS.C2f(r2), PS.C2f(p))]
            sc.append((sum(d), d, p))
        sc.sort(key=lambda x: (-x[0], x[2]))
        top = [s for s in sc if s[0] == sc[0][0]]
        if any(wanted(s[2]) or wanted(mirror(s[2])) for s in top):
            wt = True
        best_names |= {ps_name(s[2]) for s in top}
        lines.append('      MAC %s x %s -> H_C irreducible of dim %d (%s), Delta C2 = %s; PS content by tie-break:' % (
            fname(fields[c[1]]), fname(fields[c[2]]), G.dim(c[3]), c[4], mac))
        lines.append('         ' + '  '.join('%s[%s|%s,%s,%s]%s' % (ps_name(p), s, d[0], d[1], d[2],
                                                                  '*W' if (wanted(p) or wanted(mirror(p))) else '')
                                             for s, d, p in sc[:7]))
    res['WT'] = wt
    # CHOICE after run 1: global tie-break. All MAC channels are degenerate under H_C, so the PS forces compare
    # them all: gscore = best PS score over every PS irreducible of every MAC channel; WTG = a wanted irreducible
    # attains it; wscore = best score of a wanted irreducible in a MAC channel (None if absent).
    allsc = []
    for c in macs:
        (r1, _), _ = fields[c[1]]
        (r2, _), _ = fields[c[2]]
        for p in c[5]:
            allsc.append((sum(x + y - z for x, y, z in zip(PS.C2f(r1), PS.C2f(r2), PS.C2f(p))), p))
    res['gscore'] = max(x[0] for x in allsc)
    res['gbest'] = sorted({ps_name(p) for sc_, p in allsc if sc_ == res['gscore']})
    ws = [sc_ for sc_, p in allsc if wanted(p) or wanted(mirror(p))]
    res['wscore'] = max(ws) if ws else None
    res['WTG'] = bool(ws) and max(ws) == res['gscore']
    res['best'] = sorted(best_names)
    res['maclines'] = lines
    res['LA'] = lemmaA(fields, G, reps, False) or lemmaA(fields, G, reps, True)
    res['cls'] = 'T' if not res['mac_any_singlet'] else ('V' if hcv else 'M')
    # beta functions (simple groups)
    if G.k == 1:
        a = G.f[0]
        cg = a.C2(max(a.posD, key=a.height))
        b0 = Fr(11, 3) * cg
        b1 = Fr(34, 3) * cg * cg
        for (r, Rn), k in fields:
            T = G.Tf(reps[Rn])[0]
            n = k * PS.dim(r)
            b0 -= Fr(2, 3) * n * T
            b1 -= n * (Fr(10, 3) * cg + 2 * G.C2(reps[Rn])) * T
        res['b0'], res['b1'] = b0, b1
        if b1 < 0:
            ast = -4 * math.pi * float(b0) / float(b1)
            ac = 2 * math.pi / (3 * float(mac))
            res['astar'], res['ac'] = ast, ac
            res['IRFP'] = ast < ac
        else:
            res['IRFP'] = False
    else:
        res['b0'] = res['b1'] = None
        res['IRFP'] = None
    return res


R = [analyse(c) for c in cands]
pickle.dump(R, open('analysed_pass%s.pkl' % which, 'wb'))
tiers = ('AF3', 'AF1', 'LP')
log('PASS %s: %d candidates passing conditions 1-3 (up to conjugation and L<->R)' % (which, len(R)))
log('counts by tier (exclusive: AF3 / AF1 but not AF3 / LP but not AF1)')
log('%-6s %6s | %5s %5s %5s | %5s %5s %5s %5s | %5s %5s' % ('tier', 'all', 'V', 'T', 'M', 'W', 'WM', 'WT', 'LA', 'W&LA', 'IRFP'))
for t in tiers:
    S = [r for r in R if r['tier'] == t]
    log('%-6s %6d | %5d %5d %5d | %5d %5d %5d %5d | %5d %5d' % (
        t, len(S), sum(r['cls'] == 'V' for r in S), sum(r['cls'] == 'T' for r in S), sum(r['cls'] == 'M' for r in S),
        sum(r['W'] for r in S), sum(r['WM'] for r in S), sum(r['WT'] for r in S), sum(r['LA'] for r in S),
        sum(r['W'] and r['LA'] for r in S), sum(bool(r['IRFP']) for r in S)))
log('tie-break winners of the MAC channel (all tiers), by frequency:')
freq = {}
for r in R:
    for b in r['best']:
        freq[b] = freq.get(b, 0) + 1
log('   ' + ', '.join('%s: %d' % kv for kv in sorted(freq.items(), key=lambda kv: -kv[1])[:16]))
log('by group: ' + ', '.join('%s %d' % (g, sum(1 for r in R if r['group'] == g)) for g in HC if any(r['group'] == g for r in R)))
log()


def show(r):
    log('  [%s, %s%s] %s' % (r['group'], r['tier'], '' if not r['z'] else ', ' + r['z'], ' + '.join(fname(f) for f in r['fields'])))
    bs = ''
    if r['b0'] is not None:
        bs = 'b_HC = %s, two-loop b1 = %s' % (r['b0'], r['b1'])
        if 'astar' in r:
            bs += ', alpha* = %.2f vs alpha_c = %.2f%s' % (r['astar'], r['ac'], ' -> IRFP (no condensate expected)' if r['IRFP'] else '')
    T = r['T']
    log('      hyper (T4,TL,TR) = (%s,%s,%s); N=3: b = (%s, %s, %s); %s' % (
        T[0], T[1], T[2], Fr(44, 3) - Fr(2, 3) * (6 + T[0]), Fr(22, 3) - Fr(2, 3) * (6 + T[1]),
        Fr(22, 3) - Fr(2, 3) * (6 + T[2]), bs))
    log('      class %s; HCV %s; W %s; WM %s; WT %s; LA %s' % (r['cls'], r['HCV'], r['W'], r['WM'], r['WT'], r['LA']))
    for l in r['maclines'][:4]:
        log(l)


for t in tiers:
    S = [r for r in R if r['tier'] == t]
    log('=' * 30 + ' tier %s: %d candidates%s' % (t, len(S), '' if len(S) <= SHOWMAX else ' (first %d and all notable shown)' % SHOWMAX))
    n = 0
    for r in S:
        notable = r['LA'] or r['WT'] or (r['cls'] == 'T' and r['W'])
        if n < SHOWMAX or notable:
            show(r)
            n += 1
out.close()
