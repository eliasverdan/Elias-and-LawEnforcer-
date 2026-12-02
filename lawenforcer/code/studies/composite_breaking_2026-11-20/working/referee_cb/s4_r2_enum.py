"""s4_r2_enum.py - referee, item 6: field-form (pass 1) hyperfermion sets, own enumeration and own group data.
Hyperfermion = left-handed Weyl (R_PS; R_HC), R_PS an irreducible of the quotient G_PS with c = -1 (odd quadrality),
Dynkin sum <= 4, m, n <= 8. Conditions: SU(4)^3 = 0; H_C^3 = 0; Witten for SU(2)_L, SU(2)_R and SU(2)/Sp(2n)
hypercolour; H_C free at one loop; no conjugate pair (all R_PS are complex, so that is the whole mass-term condition).
Tiers on the hyper indices: AF3 (16,5,5), AF1 (20,9,9), LP (70.575, 59.575, 59.575). Counted up to overall
conjugation and L <-> R.
EXPECTATION (before running), if the report is right:  SU2 1/0/0, SU3 0/2/4, SU4 0/2/5, SU5 0/0/14, SU6 0/0/22,
Sp4 0/1/2, Sp6 0/0/2, Sp8 0/0/3, SO7 0/0/2, SO8 0/0/69, SO9 0/0/3, SO10 0/0/5 (AF3 / AF1-only / LP-only); only the four
octets occur. My own addition: Spin(4) = SU(2)a x SU(2)b with SPINORS (2,1), (1,2), which the box leaves out; I expect
(4,2,1;2a) + (4b,1,2;2b) to pass at AF3.
"""
import math
from fractions import Fraction as Fr
from ref_lib import *

LIM = {'AF3': (16, 5, 5), 'AF1': (20, 9, 9)}
BLP = 2 * math.pi * 40 / math.log(1e3)
LIM['LP'] = tuple(Fr(x).limit_denominator(10**6) for x in (16 + 1.5 * BLP, 5 + 1.5 * BLP, 5 + 1.5 * BLP))


def su(n):
    reps = {'F': (n, Fr(1, 2), 1, 'Fb'), 'Fb': (n, Fr(1, 2), -1, 'F'), 'Adj': (n * n - 1, Fr(n), 0, 'Adj')}
    if n == 2:
        reps = {'F': (2, Fr(1, 2), 0, 'F'), 'Adj': (3, Fr(2), 0, 'Adj')}
    else:
        reps['S'] = (n * (n + 1) // 2, Fr(n + 2, 2), n + 4, 'Sb')
        reps['Sb'] = (n * (n + 1) // 2, Fr(n + 2, 2), -(n + 4), 'S')
        if n == 4:
            reps['A'] = (6, Fr(1), 0, 'A')
        elif n > 4:
            reps['A'] = (n * (n - 1) // 2, Fr(n - 2, 2), n - 4, 'Ab')
            reps['Ab'] = (n * (n - 1) // 2, Fr(n - 2, 2), -(n - 4), 'A')
    return dict(c2=Fr(n), reps=reps, witten=(n == 2))


def so(n):
    reps = {'V': (n, Fr(1), 0, 'V'), 'Adj': (n * (n - 1) // 2, Fr(n - 2), 0, 'Adj'),
            'S2': (n * (n + 1) // 2 - 1, Fr(n + 2), 0, 'S2')}
    if n == 7:
        reps['Sp'] = (8, Fr(1), 0, 'Sp')
    if n == 8:
        reps['Sp'] = (8, Fr(1), 0, 'Sp')
        reps['Spc'] = (8, Fr(1), 0, 'Spc')
    if n == 9:
        reps['Sp'] = (16, Fr(2), 0, 'Sp')
    if n == 10:
        reps['Sp'] = (16, Fr(2), 0, 'Spb')
        reps['Spb'] = (16, Fr(2), 0, 'Sp')
    return dict(c2=Fr(n - 2), reps=reps, witten=False)


def sp(n):        # Sp(2n)
    reps = {'F': (2 * n, Fr(1, 2), 0, 'F'), 'A': (n * (2 * n - 1) - 1, Fr(n - 1), 0, 'A'),
            'Adj': (n * (2 * n + 1), Fr(n + 1), 0, 'Adj')}
    return dict(c2=Fr(n + 1), reps=reps, witten=True)


PSIRR = []
for a in range(5):
    for b in range(5 - a):
        for c in range(5 - a - b):
            for m in range(1, 9):
                for n in range(1, 9):
                    r = (a, b, c, m, n)
                    if ps_allowed(r) and ps_c(r) == -1:
                        PSIRR.append(r)


def enumerate_group(name, G):
    lim = LIM['LP']
    afb = Fr(11, 2) * G['c2']           # sum T_HC < (11/2) C2
    types = []
    for r in PSIRR:
        T = ps_T(r)
        d = ps_dim(r)
        for rn, (dR, TR, AR, cj) in G['reps'].items():
            if any(T[i] * dR >= lim[i] for i in range(3)) or TR * d >= afb:
                continue
            types.append((r, rn))
    idx = {t: i for i, t in enumerate(types)}
    n = len(types)
    data = []
    for (r, rn) in types:
        dR, TR, AR, cj = G['reps'][rn]
        T = ps_T(r)
        data.append(((T[0] * dR, T[1] * dR, T[2] * dR), TR * ps_dim(r), ps_A(r) * dR, AR * ps_dim(r),
                     idx.get((ps_conj(r), cj), -1)))
    found = []
    mult = [0] * n

    def go(i, t, th, a4, ah):
        if i == n:
            if any(mult) and a4 == 0 and ah == 0 and t[1].denominator == 1 and t[2].denominator == 1 \
                    and (not G['witten'] or th.denominator == 1):
                found.append((tuple(mult), t))
            return
        T, TH, A4, AH, cj = data[i]
        k = 0
        while True:
            tt = tuple(t[j] + k * T[j] for j in range(3))
            if any(tt[j] >= lim[j] for j in range(3)) or th + k * TH >= afb:
                break
            if k > 0 and 0 <= cj < i and mult[cj] > 0:
                break
            if k > 0 and cj == i:
                break
            mult[i] = k
            go(i + 1, tt, th + k * TH, a4 + k * A4, ah + k * AH)
            k += 1
        mult[i] = 0

    go(0, (Fr(0),) * 3, Fr(0), Fr(0), Fr(0))

    def canon(ms):
        d = {types[i]: ms[i] for i in range(n) if ms[i]}
        forms = []
        for cjg in (0, 1):
            for lr in (0, 1):
                e = {}
                for (r, rn), v in d.items():
                    rr = r
                    rnn = rn
                    if cjg:
                        rr = ps_conj(rr)
                        rnn = G['reps'][rn][3]
                    if lr:
                        rr = (rr[0], rr[1], rr[2], rr[4], rr[3])
                    e[(rr, rnn)] = v
                forms.append(tuple(sorted(e.items())))
        return min(forms)

    classes = {}
    for ms, t in found:
        classes.setdefault(canon(ms), t)
    tiers = {'AF3': 0, 'AF1': 0, 'LP': 0}
    nonoct = 0
    listing = []
    for cf, t in classes.items():
        tier = 'AF3' if all(t[j] < LIM['AF3'][j] for j in range(3)) else \
            ('AF1' if all(t[j] < LIM['AF1'][j] for j in range(3)) else 'LP')
        tiers[tier] += 1
        if any(ps_dim(r) != 8 for (r, rn), v in cf):
            nonoct += 1
        if tier != 'LP':
            thc = sum(v * G['reps'][rn][1] * ps_dim(r) for (r, rn), v in cf)
            listing.append('   %s  %s  hyper T = %s  b_HC = %s  b_PS(N=3) = %s' % (
                tier, ' + '.join(('%d ' % v if v > 1 else '') + nm(r)[:-1] + ';' + rn + ')' for (r, rn), v in cf),
                tuple(str(x) for x in t), Fr(11, 3) * G['c2'] - Fr(2, 3) * thc,
                tuple(str(Fr(bb) - Fr(2, 3) * (6 + x)) for bb, x in zip((Fr(44, 3), Fr(22, 3), Fr(22, 3)), t))))
    print('%-5s types %3d  raw sets %5d  classes: AF3 %d, AF1-only %d, LP-only %d   with a non-octet R_PS: %d' % (
        name, n, len(found), tiers['AF3'], tiers['AF1'], tiers['LP'], nonoct))
    for s in listing:
        print(s)


for name, G in [('SU2', su(2)), ('SU3', su(3)), ('SU4', su(4)), ('SU5', su(5)), ('SU6', su(6)), ('Sp4', sp(2)),
                ('Sp6', sp(3)), ('Sp8', sp(4)), ('SO7', so(7)), ('SO8', so(8)), ('SO9', so(9)), ('SO10', so(10))]:
    enumerate_group(name, G)

# Spin(4) = SU(2)a x SU(2)b with spinors (2,1) and (1,2): outside the report's box
print('Spin(4) spinors (own addition): octet types x {2a, 2b}, multiplicities 0..2 each')
octs = [(1, 0, 0, 2, 1), (1, 0, 0, 1, 2), (0, 0, 1, 2, 1), (0, 0, 1, 1, 2)]
from itertools import product as iprod
seen = set()
for ms in iprod(range(3), repeat=8):
    if not any(ms):
        continue
    d = {(octs[i % 4], 'ab'[i // 4]): ms[i] for i in range(8) if ms[i]}
    if sum(v for (r, f), v in d.items() if f == 'a') == 0 or sum(v for (r, f), v in d.items() if f == 'b') == 0:
        continue                       # both factors must act (else it is SU(2) alone)
    a4 = sum(v * ps_A(r) * 2 for (r, f), v in d.items())
    if a4 != 0:
        continue
    if any((ps_conj(r), f) in d for (r, f) in d):
        continue
    t = [sum(v * ps_T(r)[j] * 2 for (r, f), v in d.items()) for j in range(3)]
    if t[1].denominator != 1 or t[2].denominator != 1:
        continue
    bh = [Fr(22, 3) - Fr(2, 3) * sum(v * 8 * Fr(1, 2) for (r, f), v in d.items() if f == ff) for ff in 'ab']
    if min(bh) <= 0:
        continue
    forms = []
    for cjg in (0, 1):
        for lr in (0, 1):
            for sw in (0, 1):
                e = {}
                for (r, f), v in d.items():
                    rr = ps_conj(r) if cjg else r
                    if lr:
                        rr = (rr[0], rr[1], rr[2], rr[4], rr[3])
                    ff = ('b' if f == 'a' else 'a') if sw else f
                    e[(rr, ff)] = v
                forms.append(tuple(sorted(e.items())))
    cf = min(forms)
    if cf in seen:
        continue
    seen.add(cf)
    tier = 'AF3' if all(t[j] < LIM['AF3'][j] for j in range(3)) else ('AF1' if all(t[j] < LIM['AF1'][j] for j in range(3)) else 'LP')
    print('   %s  %s   hyper T = %s  b_HC = %s' % (tier, ' + '.join(('%d ' % v if v > 1 else '') + nm(r)[:-1] + ';2' + f + ')' for (r, f), v in cf),
                                                 tuple(str(x) for x in t), tuple(str(x) for x in bh)))
