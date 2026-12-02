# k3a_classify.py  (Scoping CF2, question K3(a)); written 20 Nov 2026 BEFORE the first run.
#
# WHAT IT DOES
#   For G = su(n) (n <= 18), so(n) (n <= 19), sp(2k) (2k <= 20) and every non-trivial su(2) embedding (labelled by
#   the branching of the defining representation = a partition of n; so: even parts with even multiplicity;
#   sp: odd parts with even multiplicity) it computes
#     - the centraliser H (type),
#     - the decomposition g = sum_J V_J (x) R_J under su(2) x H (R_J as constructions on the multiplicity spaces),
#     - two checks: sum (2J+1) dim R_J = dim G, and the spin multiplicities against an independent su(2) weight count.
#   Classification labels (H as an abstract Lie algebra):
#     PS_exact   H = A3+A1+A1, no u(1)            PS_plus_u1  H = A3+A1+A1 + k u(1), k >= 1
#     PS_cont    H contains A3+A1+A1 by block (regular) subalgebras, rank H <= 6, not the above   (RULE, sufficient only)
#     SM_exact   H = A2+A1+u(1)                   SM_min      H contains A2+A1+u(1) by blocks, rank H <= 5, not exact
#     EM_exact   H = A2+u(1)   (colour x electromagnetism only)
#   Building blocks for products G1+G2(+G3): entries (trivial embedding included: a spectator Yang-Mills factor)
#   whose H is a sub-multiset of {A3,A1,A1} or of {A2,A1,u1}.
#
# EXPECTED OUTCOME (stated before the run; by hand)
#   E1  No SIMPLE G in the range so(n<=16), su(n<=10), sp small has H exactly Pati-Salam. The smallest simple
#       orthogonal cases are so(18): [3^4,1^6] (so(6)+so(4)) and [4^2,2^2,1^6] (so(6)+sp(2)+sp(2)). Unitary G never
#       gives PS exactly (u(1) factors); symplectic first at sp(20) [3^2,2^6,1^2].
#   E2  Products: so(7)[3,1^4]+so(6) and so(9)[3,1^6]+so(4) give PS exactly (record G7).
#   E3  H exactly the Standard Model algebra: su(7)[2^2,1^3], su(8)[2^3,1^2], su(9)[3^2,1^3] only (in su(n<=10));
#       never for orthogonal or symplectic G. As products: su(5)[2,1^3]+su(2), su(4)[2,1^2]+su(3).
#   E4  In every orthogonal/symplectic case the su(4) content is in {1,6,15,20'}; in every unitary case in {1,4,4bar,15}.
#   E5  Both checks pass for every entry.
# CHOICES are recorded at the end of this header if definitions change after the first output.
# CHOICES: (none at first run)

import sys
from fractions import Fraction as Fr
from collections import Counter, defaultdict
from itertools import combinations_with_replacement

OUT_TABLE = "out_k3a_table.txt"
OUT_HITS = "out_k3a_hits.txt"

def partitions(n, maxpart=None):
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield []
        return
    for p in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - p, p):
            yield [p] + rest

def valid(kind, mult):
    if kind == 'su':
        return True
    if kind == 'so':
        return all(m % 2 == 0 for d, m in mult.items() if d % 2 == 0)
    if kind == 'sp':
        return all(m % 2 == 0 for d, m in mult.items() if d % 2 == 1)

def dimG(kind, n):
    return {'su': n * n - 1, 'so': n * (n - 1) // 2, 'sp': n * (n + 1) // 2}[kind]

def so_type(m):
    if m <= 1: return []
    if m == 2: return ['u1']
    if m == 3: return ['A1']
    if m == 4: return ['A1', 'A1']
    if m == 5: return ['B2']
    if m == 6: return ['A3']
    return ['%s%d' % ('B' if m % 2 else 'D', m // 2)]

def sp_type(m):
    if m == 0: return []
    if m == 2: return ['A1']
    if m == 4: return ['B2']
    return ['C%d' % (m // 2)]

def su_type(m):
    return [] if m <= 1 else ['A%d' % (m - 1)]

def block_kind(kind, d):
    if kind == 'su': return 'U'
    if kind == 'so': return 'O' if d % 2 else 'Sp'
    if kind == 'sp': return 'Sp' if d % 2 else 'O'

def centraliser(kind, mult):
    H = []
    for d, m in sorted(mult.items()):
        bk = block_kind(kind, d)
        H += {'U': su_type, 'O': so_type, 'Sp': sp_type}[bk](m)
    if kind == 'su':
        H += ['u1'] * (len(mult) - 1)
    return sorted(H)

def simple_dim(t):
    if t == 'u1': return 1
    L, r = t[0], int(t[1:])
    return {'A': r * (r + 2), 'B': r * (2 * r + 1), 'C': r * (2 * r + 1), 'D': r * (2 * r - 1)}[L]

def simple_rank(t):
    return 1 if t == 'u1' else int(t[1:])

def bname(bk, m, d):
    base = {('O', 6): '6', ('O', 4): '(2,2)', ('O', 3): '3v', ('O', 2): '2v', ('O', 1): '1', ('O', 5): '5v',
            ('Sp', 2): '2', ('Sp', 4): '4s', ('U', 1): '1'}.get((bk, m))
    if base is None:
        base = ('%d' % m) if bk == 'U' else ('%d%s' % (m, 'v' if bk == 'O' else 's'))
    return '%s[d%d]' % (base, d)

def s2l2_names(bk, m, d):
    nm = bname(bk, m, d)
    tab = {('O', 6): ("20'+1", '15'), ('O', 4): ('(3,3)+1', '(3,1)+(1,3)'), ('O', 3): ('5+1', '3'),
           ('O', 2): ('2+1', '1'), ('O', 1): ('1', '0'), ('Sp', 2): ('3', '1'), ('O', 5): ('14+1', '10'),
           ('Sp', 4): ('10', '5+1')}
    if (bk, m) in tab:
        a, b = tab[(bk, m)]
        return a + '[d%d]' % d, b + '[d%d]' % d
    return 'S2(%s)' % nm, 'L2(%s)' % nm

def content(kind, mult):
    """returns dict J -> list of (label, real dimension)"""
    C = defaultdict(list)
    ds = sorted(mult)
    for d in ds:
        m = mult[d]
        bk = block_kind(kind, d)
        if kind == 'su':
            for J in range(0, d):
                C[Fr(J)].append(('adj+1(%s)' % bname(bk, m, d), m * m))
        else:
            s2n, l2n = s2l2_names(bk, m, d)
            dS2, dL2 = m * (m + 1) // 2, m * (m - 1) // 2
            S2S = list(range(d - 1, -1, -2))       # spins in S^2 S_d
            L2S = list(range(d - 2, -1, -2))       # spins in L^2 S_d
            if kind == 'so':
                pairs = [(L2S, s2n, dS2), (S2S, l2n, dL2)]
            else:
                pairs = [(S2S, s2n, dS2), (L2S, l2n, dL2)]
            for spins, nm, dm in pairs:
                if dm == 0: continue
                for J in spins:
                    C[Fr(J)].append((nm, dm))
    for i, d in enumerate(ds):
        for e in ds[i + 1:]:
            md, me = mult[d], mult[e]
            J = Fr(e - d, 2)
            while J <= Fr(d + e - 2, 2):
                if kind == 'su':
                    C[J].append(('(%s x %s*)+cc' % (bname('U', md, d), bname('U', me, e)), 2 * md * me))
                else:
                    C[J].append(('%s x %s' % (bname(block_kind(kind, d), md, d), bname(block_kind(kind, e), me, e)), md * me))
                J += 1
    if kind == 'su':
        C[Fr(0)].append(('-1 (trace)', -1))
    return C

def weight_spin_mults(kind, mult):
    """independent: su(2) weights (doubled) of the adjoint from the defining representation"""
    w = []
    for d, m in mult.items():
        for _ in range(m):
            w += list(range(-(d - 1), d, 2))
    cnt = Counter()
    n = len(w)
    if kind == 'su':
        for a in w:
            for b in w:
                cnt[a - b] += 1
        cnt[0] -= 1
    elif kind == 'so':
        for i in range(n):
            for j in range(i + 1, n):
                cnt[w[i] + w[j]] += 1
    else:
        for i in range(n):
            for j in range(i, n):
                cnt[w[i] + w[j]] += 1
    res = {}
    top = max(cnt)
    for k in range(top, -1, -1):
        mlt = cnt[k] - cnt[k + 2]
        if mlt:
            res[Fr(k, 2)] = mlt
    return res

# ---- containment rule (block / regular subalgebras; sufficient, not necessary) ----
COST = {'A': {'A3': 4, 'A2': 3, 'A1': 2},      # host su(N): fundamentals
        'BD': {'A3': 6, 'A2': 6, 'A1': 3, 'A1A1': 4, 'u1': 2},
        'C': {'A3': 8, 'A2': 6, 'A1': 2, 'u1': 2}}

def host_ok(t, items):
    """can the simple algebra t host the multiset 'items' (subset of A3,A2,A1,A1,u1) by blocks?"""
    if not items: return True
    if t == 'u1':
        return items == ['u1']
    L, r = t[0], int(t[1:])
    nu = items.count('u1')
    nonab = [x for x in items if x != 'u1']
    if L == 'A':
        N = r + 1
        need = sum(COST['A'][x] for x in nonab)
        if need > N: return False
        return nu <= r - sum(simple_rank(x) for x in nonab)
    if L in 'BD':
        N = 2 * r + (1 if L == 'B' else 0)
        na1 = nonab.count('A1')
        need = sum(COST['BD'][x] for x in nonab if x != 'A1') + (na1 // 2) * 4 + (na1 % 2) * 3 + 2 * nu
        return need <= N
    if L == 'C':
        need = sum(COST['C'][x] for x in nonab) + 2 * nu
        return need <= 2 * r
    return False

def contains(H, target):
    """assign each target item to one factor of H"""
    H = list(H)
    def rec(i, assign):
        if i == len(target):
            return all(host_ok(H[k], sorted(v)) for k, v in assign.items())
        for k in range(len(H)):
            assign.setdefault(k, []).append(target[i])
            if host_ok(H[k], sorted(assign[k])) and rec(i + 1, assign):
                return True
            assign[k].pop()
        return False
    return rec(0, {})

PS = ['A1', 'A1', 'A3']
SM = ['A1', 'A2', 'u1']
EM = ['A2', 'u1']

def classify(H):
    nonab = sorted(x for x in H if x != 'u1')
    nu = H.count('u1')
    rk = sum(simple_rank(x) for x in H)
    labs = []
    if nonab == PS:
        labs.append('PS_exact' if nu == 0 else 'PS_plus_u1')
    elif rk <= 6 and contains(H, PS):
        labs.append('PS_cont')
    if sorted(H) == sorted(SM):
        labs.append('SM_exact')
    elif rk <= 5 and contains(H, SM):
        labs.append('SM_min')
    if sorted(H) == sorted(EM):
        labs.append('EM_exact')
    return labs

def submultiset(H, T):
    c, t = Counter(H), Counter(T)
    return all(c[k] <= t[k] for k in c)

def pstr(mult):
    return '[' + ','.join(('%d^%d' % (d, m)) if m > 1 else '%d' % d for d, m in sorted(mult.items(), reverse=True)) + ']'

def cstr(C):
    out = []
    for J in sorted(C):
        terms = ['%s{%d}' % (nm, dm) for nm, dm in C[J]]
        out.append('J=%s: %s' % (J, ' ; '.join(terms)))
    return ' | '.join(out)

def flags(kind, mult, C):
    f = []
    if any(J.denominator == 2 for J in C):
        f.append('HALF-INTEGER J (bosons of half-integer spin)')
    if kind == 'su' and 4 in mult.values():
        for d, m in mult.items():
            if m != 4: continue
            for e in mult:
                if e == d: continue
                f.append('odd quadrality (c=-1) boson: 4[d%d] x block d%d at %s J' % (d, e, 'INTEGER' if (d - e) % 2 == 0 else 'half-integer'))
    return f

def main():
    ranges = [('su', range(2, 19)), ('so', range(5, 20)), ('sp', range(4, 21, 2))]
    nent = 0; nfail = 0
    hits = defaultdict(list)
    blocksPS = []; blocksSM = []
    with open(OUT_TABLE, 'w', encoding='utf-8') as ft:
        for kind, rng in ranges:
            for n in rng:
                for p in partitions(n):
                    mult = dict(Counter(p))
                    if not valid(kind, mult): continue
                    H = centraliser(kind, mult)
                    trivial = (set(mult) == {1})
                    name = '%s(%d)%s' % (kind, n, pstr(mult))
                    if trivial:
                        # spectator factor: H = G itself
                        Hs = {'su': su_type(n), 'so': so_type(n), 'sp': sp_type(n)}[kind]
                        if submultiset(Hs, PS): blocksPS.append((name + ' (spectator)', Hs))
                        if submultiset(Hs, SM): blocksSM.append((name + ' (spectator)', Hs))
                        continue
                    C = content(kind, mult)
                    nent += 1
                    tot = sum((2 * J + 1) * dm for J in C for nm, dm in C[J])
                    ok1 = (tot == dimG(kind, n))
                    mine = {J: sum(dm for nm, dm in C[J]) for J in C}
                    mine = {J: v for J, v in mine.items() if v}
                    ok2 = (mine == weight_spin_mults(kind, mult))
                    dimH = sum(simple_dim(x) for x in H)
                    ok3 = (mine.get(Fr(0), 0) == dimH)
                    if not (ok1 and ok2 and ok3): nfail += 1
                    labs = classify(H)
                    fl = flags(kind, mult, C)
                    line = '%-34s H=%-22s dimH=%-3d checks=%s%s%s labels=%s\n    %s\n    flags: %s\n' % (
                        name, '+'.join(H) if H else '0', dimH, 'Y' if ok1 else 'N', 'Y' if ok2 else 'N', 'Y' if ok3 else 'N',
                        ','.join(labs) if labs else '-', cstr(C), '; '.join(fl) if fl else '-')
                    ft.write(line)
                    for l in labs:
                        hits[l].append((kind, n, name, H, line))
                    if submultiset(H, PS): blocksPS.append((name, H))
                    if submultiset(H, SM): blocksSM.append((name, H))
    with open(OUT_HITS, 'w', encoding='utf-8') as fh:
        fh.write('k3a_classify.py: entries (non-trivial embeddings) = %d ; entries failing a check = %d\n' % (nent, nfail))
        fh.write('ranges: su(2..18), so(5..19), sp(4..20)\n\n')
        for lab in ['PS_exact', 'PS_plus_u1', 'SM_exact', 'EM_exact']:
            fh.write('=' * 100 + '\n%s : %d entries\n' % (lab, len(hits[lab])))
            for kind, n, name, H, line in hits[lab]:
                fh.write(line)
            fh.write('\n')
        for lab in ['PS_cont', 'SM_min']:
            fh.write('=' * 100 + '\n%s : %d entries (names and H only; content in %s)\n' % (lab, len(hits[lab]), OUT_TABLE))
            # restricted to the task's "modest" range for the listing
            for kind, n, name, H, line in hits[lab]:
                inr = (kind == 'su' and n <= 10) or (kind == 'so' and n <= 16) or (kind == 'sp' and n <= 12)
                if inr:
                    fh.write('  %-30s H=%s\n' % (name, '+'.join(H)))
            fh.write('  (entries outside su<=10, so<=16, sp<=12: %d)\n\n' % sum(
                1 for kind, n, name, H, line in hits[lab]
                if not ((kind == 'su' and n <= 10) or (kind == 'so' and n <= 16) or (kind == 'sp' and n <= 12))))
        fh.write('=' * 100 + '\nBUILDING BLOCKS for products with H exactly Pati-Salam (H_i a sub-multiset of A3+A1+A1; H=0 allowed)\n')
        for name, H in blocksPS:
            fh.write('  %-34s H=%s\n' % (name, '+'.join(H) if H else '0'))
        fh.write('\nBUILDING BLOCKS for products with H exactly the Standard Model (H_i a sub-multiset of A2+A1+u1)\n')
        for name, H in blocksSM:
            fh.write('  %-34s H=%s\n' % (name, '+'.join(H) if H else '0'))
    print('entries', nent, 'failed', nfail, {k: len(v) for k, v in hits.items()}, 'blocksPS', len(blocksPS), 'blocksSM', len(blocksSM))

if __name__ == '__main__':
    main()
