"""r2b_enumerate.py - Scoping CB route R2: enumerate hyperfermion sets passing conditions 1-3. 20 Nov 2026.

SEARCH BOX. H_C in SU(2..6), SO(3..10), Sp(4,6,8) (Sp(2) = SU(2)); hypercolour representations as in cb_lib.HC
(fundamental/vector, two-index symmetric and antisymmetric, adjoint, spinors). Three families (16; 1) are present.
Hyperfermion = left-handed Weyl (R_PS ; R_HC), R_HC non-trivial, R_PS an irreducible of the quotient G_PS with SU(4)
Dynkin labels summing to <= 4 and m, n <= 8.
 PASS 1 (field form): every hyperfermion has c = -1.
 PASS 2 (state form): for an order-2 character z of the centre of H_C, a hyperfermion has c = -z(R_HC), and at least
        one hyperfermion has c = +1. (c z = -1 on every fermion field; families have c = -1, z = +1.)
CONDITIONS. (1) SU(4)^3 = 0, H_C^3 = 0, Witten: even 2T for SU(2)_L, SU(2)_R and every SU(2)/Sp factor of H_C.
 (2) every simple factor of H_C asymptotically free at one loop. PS tier: AF3 (hyper T4 < 16, TL < 5, TR < 5);
     AF1 (T4 < 20, TL, TR < 9); LP = no one-loop pole below 10^3 x the PS scale from 1/alpha = 40 with N = 3:
     b > -2 pi 40 / ln(10^3) = -36.38, i.e. hyper T4 < 70.57, TL, TR < 59.57.
 (3) no gauge-invariant fermion mass term: no pair (r;R), (rbar;Rbar); a self-conjugate (r;R) only once and only if
     its invariant bilinear is antisymmetric (FS(r) FS(R) = -1).
Candidates are listed up to overall conjugation and L <-> R.

EXPECTED OUTCOME (written before the first run; hand analysis):
 PASS 1: at AF3 exactly one set, SU(2): (16; 2) [= (4,2,1;2)+(4b,1,2;2)]. At AF1 additionally sets with total
   hypercolour dimension <= 4 per chirality, e.g. SU(3): (4,2,1;3)+(4b,1,2;3b) and SU(4)/Sp(4) analogues; no real-
   representation hyper-family ((16; vector of SO(n)) needs n >= 5 for H_C freedom and then TL = 2n >= 10 > 9).
   At LP: a few dozen to a few hundred sets, among them (16; V) of SO(5..10), (16;F)+(16;Fb) of SU(3..6).
 PASS 2: at AF3 a handful, among them SU(2): (1,1,3;2)+(1,1,1;2) and (6,1,1;2); the LP count may be large
   (10^4 or more) because PS-singlet hyperfermions cost nothing on the PS side.
 I do not know in advance whether the enumeration finishes inside the node guard for every group in PASS 2.
"""
import sys, time, pickle, math
from fractions import Fraction as Fr
from cb_lib import *

LIM = {'AF3': (16, 5, 5), 'AF1': (20, 9, 9)}
BLP = 2 * math.pi * 40 / math.log(1e3)
LIM['LP'] = (22 + 1.5 * BLP - 6, 11 + 1.5 * BLP - 6, 11 + 1.5 * BLP - 6)
NODE_GUARD = 40_000_000

PSIRR = []
for a in range(5):
    for b in range(5 - a):
        for c in range(5 - a - b):
            for m in range(1, 9):
                for n in range(1, 9):
                    r = ps((a, b, c), m, n)
                    if in_quotient(r) and PS.dim(r) <= 132:
                        PSIRR.append(r)
PSDATA = {r: (PS.dim(r), ps_T(r), ps_A(r), PS.conj(r), PS.FS(r), c_of(r)) for r in PSIRR}


def c2adj(alg):
    th = max(alg.posD, key=alg.height)
    return alg.C2(th)


def build_types(gname, zfun):
    G = hc_group(gname)
    reps = HC[gname]['reps']
    inv = {v: k for k, v in reps.items()}
    cadj = [c2adj(a) for a in G.f]
    types = []
    for Rn, R in reps.items():
        dR = G.dim(R)
        Tf = G.Tf(R)
        want_c = -1 if zfun is None else -zfun(R)
        Rc = inv[G.conj(R)]
        fsR = G.FS(R)
        for r in PSIRR:
            d, T, A, rc, fs, c = PSDATA[r]
            if c != want_c:
                continue
            cost = (T[0] * dR, T[1] * dR, T[2] * dR)
            if any(cost[i] >= LIM['LP'][i] for i in range(3)):
                continue
            hcost = [d * t for t in Tf]
            if any(hcost[i] >= Fr(11, 2) * cadj[i] for i in range(G.k)):
                continue
            types.append(dict(key=(r, Rn), ckey=(rc, Rc), cost=cost, hcost=hcost, a4=A * dR,
                              ah=[x * d for x in G.anomf(R)], fs=fs * fsR, c=c, dimtot=d * dR))
    return types, cadj


def canon(cand):
    def img(f, mir, cj):
        (r, Rn), k = f
        if cj:
            r, Rn = ckey[(r, Rn)]
        if mir:
            r = mirror(r)
        return ((r, Rn), k)
    best = None
    for mir in (0, 1):
        for cj in (0, 1):
            t = tuple(sorted(img(f, mir, cj) for f in cand))
            if best is None or t < best[0]:
                best = (t, mir)
    return best


ckey = {}


def enumerate_group(gname, zname, zfun, log):
    global ckey
    G = hc_group(gname)
    types, cadj = build_types(gname, zfun)
    ckey = {t['key']: t['ckey'] for t in types}
    # also conj keys of types that might be outside the list
    reps = HC[gname]['reps']
    inv = {v: k for k, v in reps.items()}
    for Rn, R in reps.items():
        for r in PSIRR:
            ckey.setdefault((r, Rn), (PSDATA[r][3], inv[G.conj(R)]))
    symp = hc_symplectic(gname)
    hl = [Fr(11, 2) * c for c in cadj]
    lp = LIM['LP']
    # put PS-singlet types last, cheap types later
    types.sort(key=lambda t: (t['cost'] == (0, 0, 0), -sum(t['hcost'])))
    nT = len(types)
    found = {}
    nodes = [0]
    chosen = []
    aborted = [False]

    def leaf(s4, sL, sR, sh, a4, ah):
        if not chosen:
            return
        if a4 != 0 or any(x != 0 for x in ah):
            return
        if (2 * sL) % 2 or (2 * sR) % 2:
            return
        for i in symp:
            if (2 * sh[i]) % 2:
                return
        if zfun is not None and not any(types[i]['c'] == 1 for i, k in chosen):
            return
        # CHOICE after run 1: sets whose hyperfermions are all PS singlets are dropped (they do not couple to PS);
        # T is stored in the listed (canonical) orientation.
        if all(types[i]['key'][0] == PS.trivial() for i, k in chosen):
            return
        cand = tuple((types[i]['key'], k) for i, k in chosen)
        cn, mir = canon(cand)
        if cn in found:
            return
        if mir:
            sL, sR = sR, sL
        tier = 'LP'
        for nm in ('AF1', 'AF3'):
            if s4 < LIM[nm][0] and sL < LIM[nm][1] and sR < LIM[nm][2]:
                tier = nm
        found[cn] = dict(group=gname, z=zname, fields=cn, tier=tier, T=(s4, sL, sR), Th=tuple(sh))

    def rec(i, s4, sL, sR, sh, a4, ah):
        nodes[0] += 1
        if nodes[0] > NODE_GUARD:
            aborted[0] = True
            return
        if i == nT:
            leaf(s4, sL, sR, sh, a4, ah)
            return
        t = types[i]
        rec(i + 1, s4, sL, sR, sh, a4, ah)
        if aborted[0]:
            return
        # chirality
        present = {types[j]['key'] for j, _ in chosen}
        if t['ckey'] in present:
            return
        selfc = t['ckey'] == t['key']
        if selfc and t['fs'] != -1:
            return
        k = 0
        while True:
            k += 1
            if selfc and k > 1:
                break
            s4 += t['cost'][0]
            sL += t['cost'][1]
            sR += t['cost'][2]
            sh = [x + y for x, y in zip(sh, t['hcost'])]
            if s4 >= lp[0] or sL >= lp[1] or sR >= lp[2] or any(sh[j] >= hl[j] for j in range(G.k)):
                break
            a4 += t['a4']
            ah = [x + y for x, y in zip(ah, t['ah'])]
            chosen.append((i, k))
            rec(i + 1, s4, sL, sR, sh, a4, ah)
            chosen.pop()
            if aborted[0]:
                return

    t0 = time.time()
    rec(0, Fr(0), Fr(0), Fr(0), [Fr(0)] * G.k, 0, [0] * G.k)
    cnt = {nm: sum(1 for v in found.values() if v['tier'] == nm) for nm in ('AF3', 'AF1', 'LP')}
    log('%-5s %-32s types %3d  nodes %9d  %s  found: AF3 %d, AF1-only %d, LP-only %d   [%.1f s]' % (
        gname, zname or 'pass 1', nT, nodes[0], 'ABORTED (guard)' if aborted[0] else 'complete', cnt['AF3'], cnt['AF1'],
        cnt['LP'], time.time() - t0))
    return list(found.values()), aborted[0]


if __name__ == '__main__':
    which = sys.argv[1]        # '1' or '2'
    out = open('out_r2b_pass%s.txt' % which, 'w')

    def log(s):
        out.write(s + '\n')
        out.flush()
    log('LP limits on hyper (T4, TL, TR): %.3f %.3f %.3f' % LIM['LP'])
    allc = []
    for gname in HC:
        zl = [(None, None)] if which == '1' else HC[gname]['z']
        for zname, zfun in zl:
            if which == '2':
                G = hc_group(gname)
                if not any(zfun(R) == -1 for R in HC[gname]['reps'].values()):
                    log('%-5s %-32s no catalogue representation with z = -1: nothing new in pass 2' % (gname, zname))
                    continue
            c, ab = enumerate_group(gname, zname, zfun, log)
            allc += c
    pickle.dump(allc, open('cands_pass%s.pkl' % which, 'wb'))
    log('TOTAL %d candidates (up to conjugation and L<->R)' % len(allc))
    out.close()
