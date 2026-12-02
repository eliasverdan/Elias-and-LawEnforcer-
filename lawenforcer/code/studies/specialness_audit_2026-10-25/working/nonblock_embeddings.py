"""NOTE section 4(a): non-block embeddings (29 Oct 2026).

Question: in a 10-dimensional quadratic space of signature (7,3), (8,2), (9,1) (or (5,5)), does ANY embedding of
Pati-Salam, or of the Standard Model algebra su(3)+su(2)+u(1), into a compact subalgebra give one chiral SM family
with no mirrors on the half-spinor S+?

Method.  A compact subalgebra g of so(p,q) lies in a maximal compact so(p)+so(q) (Cartan), so an embedding is a real
orthogonal representation V = V+ (+) V- of g of dimension 10, with V+ and V- g-invariant.  We enumerate ALL
faithful 10-dimensional real representations of g (as multisets of real irreducibles), list the signatures their
invariant forms allow, and compute the restriction of S+ from explicit weights:
  weights of S+ = 1/2 (e_1 w_1 + ... + e_5 w_5), prod e_i = +1, where {+-w_i} are the weights of V (x) C.
Every real irreducible summand of a compact algebra carries a unique (definite) invariant symmetric form; an
isotypic component W^k carries forms of every signature dim(W)*(r, k - r).
Also: the self-conjugacy lemma (S of so(N) is self-conjugate unless N = 2 mod 4), checked on weights.
Run: python nonblock_embeddings.py > nonblock_embeddings_output.txt
"""
from fractions import Fraction as Fr
import itertools
from collections import Counter

OUT = []


def check(name, cond):
    OUT.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name)


# ------------------------------------------------------------------------------------------------- weights
# su(3): orthonormal coordinates on the plane sum = 0, as tuples of Fractions (x1,x2,x3) with x1+x2+x3 = 0.
third = Fr(1, 3)
W3 = [(1 - third, -third, -third), (-third, 1 - third, -third), (-third, -third, 1 - third)]


def neg(w):
    return tuple(-x for x in w)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def su3_weights(rep):
    if rep == '1':
        return [(Fr(0),) * 3]
    if rep == '3':
        return list(W3)
    if rep == '3b':
        return [neg(w) for w in W3]
    if rep == '6':
        return [add(W3[i], W3[j]) for i in range(3) for j in range(i, 3)]
    if rep == '6b':
        return [neg(w) for w in su3_weights('6')]
    if rep == '8':
        return [add(W3[i], neg(W3[j])) for i in range(3) for j in range(3) if i != j] + [(Fr(0),) * 3] * 2
    raise ValueError(rep)


def su2_weights(dim):
    j = Fr(dim - 1, 2)
    return [(j - k,) for k in range(dim)]


su3_type = {'1': 'R', '3': 'C', '3b': 'C', '6': 'C', '6b': 'C', '8': 'R'}
su3_dim = {'1': 1, '3': 3, '3b': 3, '6': 6, '6b': 6, '8': 8}


def su2_type(d):
    return 'R' if d % 2 == 1 else 'Q'


def prod_type(a, b):
    if 'C' in (a, b):
        return 'C'
    return 'R' if a == b else 'Q'


# real irreducible representations of su(3)+su(2) of real dimension <= 10 (one representative per conjugate pair)
def real_irreps_su3su2(maxdim=10):
    out = []
    for r3 in ('1', '3', '6', '8'):           # 3b, 6b give the same real irreducible as 3, 6
        for d2 in range(1, 11):
            t = prod_type(su3_type[r3], su2_type(d2))
            cdim = su3_dim[r3] * d2
            rdim = cdim if t == 'R' else 2 * cdim
            if rdim <= maxdim:
                out.append(((r3, d2), t, rdim))
    return out


def complex_weights_su3su2(irrep, t):
    """Weights of (real irreducible) (x) C."""
    r3, d2 = irrep
    base = [a + b for a in su3_weights(r3) for b in su2_weights(d2)]
    if t == 'R':
        return base
    if t == 'C':
        return base + [neg(w) for w in base]
    return base + base                         # quaternionic: rho + rho


def pair_up(weights):
    """Split a negation-symmetric multiset of weights into representatives w_i of the pairs {w, -w}."""
    c = Counter(weights)
    reps = []
    zero = tuple(Fr(0) for _ in weights[0])
    nz = c.pop(zero, 0)
    assert nz % 2 == 0, 'odd number of zero weights'
    reps += [zero] * (nz // 2)
    for w in sorted(list(c.keys())):
        if c[w] == 0:
            continue
        m = c[w]
        assert c[neg(w)] == m, 'not symmetric'
        reps += [w] * m
        c[w] = 0
        c[neg(w)] = 0
    return reps


def half_spinor(reps, chir=+1):
    out = []
    for signs in itertools.product((1, -1), repeat=len(reps)):
        p = 1
        for s in signs:
            p *= s
        if p != chir:
            continue
        w = tuple(Fr(0) for _ in reps[0])
        for s, r in zip(signs, reps):
            w = tuple(x + Fr(s, 2) * y for x, y in zip(w, r))
        out.append(w)
    return out


def rep_weights_su3su2(lst):
    out = []
    for (r3, d2), mult in lst:
        out += [a + b for a in su3_weights(r3) for b in su2_weights(d2)] * mult
    return Counter(out)


FAMILY = [(('3', 2), 1), (('3b', 1), 2), (('1', 2), 1), (('1', 1), 2)]
FAMILY_BAR = [(('3b', 2), 1), (('3', 1), 2), (('1', 2), 1), (('1', 1), 2)]
CANDIDATES = [(r3, d2) for r3 in ('1', '3', '3b', '6', '6b', '8') for d2 in range(1, 6)]


def decompose(weights):
    """Greedy highest-weight peeling under a generic functional; returns Counter of irreps (r3, d2)."""
    c = Counter(weights)
    f = lambda w: float(w[0]) * 1.0 + float(w[1]) * 0.37 + float(w[3]) * 0.011 if len(w) > 3 else 0
    hw = {}
    for cand in CANDIDATES:
        ws = [a + b for a in su3_weights(cand[0]) for b in su2_weights(cand[1])]
        hw[max(ws, key=lambda w: (float(w[0]) + 0.37 * float(w[1]) + 0.011 * float(w[3])))] = (cand, ws)
    res = Counter()
    while sum(c.values()):
        top = max((w for w in c if c[w] > 0), key=lambda w: (float(w[0]) + 0.37 * float(w[1]) + 0.011 * float(w[3])))
        cand, ws = hw[top]
        for w in ws:
            c[w] -= 1
            assert c[w] >= 0
        res[cand] += 1
    return res


def fmt(cnt):
    return ' + '.join(('%d' % m if m > 1 else '') + '(%s,%d)' % k for k, m in sorted(cnt.items()))


# ------------------------------------------------------------------------------------------------- part 1: SM algebra
print('=' * 100)
print('1. su(3)+su(2): all faithful 10-dimensional real representations (any embedding, block or not)')
print('=' * 100)
irr = real_irreps_su3su2(10)
print('real irreducibles of real dim <= 10:', ', '.join('(%s,%d)[%s,%d]' % (i[0][0], i[0][1], i[1], i[2]) for i in irr))
found = []


def multisets(items, target, start=0):
    if target == 0:
        yield []
        return
    for k in range(start, len(items)):
        d = items[k][2]
        if d <= target:
            for rest in multisets(items, target - d, k):
                yield [items[k]] + rest


for ms in multisets(irr, 10):
    faithful3 = any(i[0][0] != '1' for i in ms)
    faithful2 = any(i[0][1] > 1 for i in ms)
    if faithful3 and faithful2:
        found.append(ms)
for ms in found:
    names = ' + '.join('(%s,%d)' % i[0] for i in ms)
    cnt = Counter(i[0] for i in ms)
    # allowed signatures: each isotypic component W^k contributes dim W * (r, k - r)
    comps = [(next(i[2] for i in ms if i[0] == key), k) for key, k in cnt.items()]
    sigs = set()
    for choice in itertools.product(*[range(k + 1) for _, k in comps]):
        p = sum(d * r for (d, k), r in zip(comps, choice))
        sigs.add((p, 10 - p))
    wts = []
    for i in ms:
        wts += complex_weights_su3su2(i[0], i[1])
    # add a 4th coordinate (unused u(1)) so that decompose() can use its functional uniformly
    wts4 = [w + (Fr(0),) for w in wts]
    reps = pair_up(wts4)
    Sp = half_spinor(reps, +1)
    Sm = half_spinor(reps, -1)
    dp = decompose([w[:3] + w[3:4] for w in Sp])
    dm = decompose([w[:3] + w[3:4] for w in Sm])
    fam = Counter({k: m for k, m in FAMILY})
    famb = Counter({k: m for k, m in FAMILY_BAR})
    one_family = dp in (fam, famb)
    print()
    print('  V = %s' % names)
    print('    signatures allowed by invariant forms: %s' % sorted(sigs, reverse=True))
    print('    S+ |su3+su2 = %s' % fmt(dp))
    print('    S- |su3+su2 = %s' % fmt(dm))
    print('    one SM family at the su(3)+su(2) level: %s' % one_family)
    found[found.index(ms)] = (names, sigs, one_family, dp)

check('1a  exactly two faithful 10-dim real reps of su(3)+su(2): (3,1)+(1,2) [E1] and (3,1)+(1,3)+(1,1) [E2]',
      sorted(f[0] for f in found) == sorted(['(3,1) + (1,2)', '(3,1) + (1,3) + (1,1)'][::-1]) or
      sorted(f[0] for f in found) == sorted(['(1,2) + (3,1)', '(1,1) + (1,3) + (3,1)']))
E1 = [f for f in found if '(1,3)' not in f[0]][0]
E2 = [f for f in found if '(1,3)' in f[0]][0]
check('1b  E1 allows only (10,0),(6,4),(4,6),(0,10) and gives one family on S+ (su(3)+su(2) level)',
      E1[1] == {(10, 0), (6, 4), (4, 6), (0, 10)} and E1[2])
check('1c  E2 (su(2) as an so(3) block; su(3) via u(3) in so(6) or G2 in so(7), the same 7 = 3+3b+1) allows '
      '(9,1),(7,3) but its S+ is vector-like: (3,2)+(3b,2)+2(1,2)', (9, 1) in E2[1] and (7, 3) in E2[1] and not E2[2]
      and E2[3] == Counter({('3', 2): 1, ('3b', 2): 1, ('1', 2): 2}))
sig_with_embedding = set().union(*[f[1] for f in found])
for pq in ((8, 2), (5, 5), (2, 8)):
    check('1d  %s: no faithful embedding of su(3)+su(2) at all' % (pq,), pq not in sig_with_embedding)
print('  [A] E2 fixes the trivial vector (1,1): g lies in so(9), and S+ of so(10) restricts to the spinor of so(9),')
print('      which is self-conjugate; so no u(1) can make it chiral.  Shown directly below with the u(1) included.')

# E2 with every u(1) in the centraliser: the centraliser of su(3)+su(2) on (3,1)+(1,3)+(1,1) is u(1) (complex
# structure of (3,1)); the (1,3) and (1,1) admit none.  Y = y * J_(3,1).  Check S+ is self-conjugate for y = 1.
w_E2 = [a + b + (Fr(1),) for a in su3_weights('3') for b in su2_weights(1)]
w_E2 = w_E2 + [neg(w) for w in w_E2]
w_E2 += [(Fr(0),) * 3 + b + (Fr(0),) for b in su2_weights(3)] + [(Fr(0),) * 5]
reps = pair_up(w_E2)
Sp = Counter(half_spinor(reps, +1))
check('1e  E2 with Y = J_(3,1): the weights of S+ are symmetric under w -> -w (self-conjugate, vector-like)',
      all(Sp[w] == Sp[neg(w)] for w in Sp))

# E1 with the full centraliser u(1)_a + su(2)'  (Y = a J_(3,1) + b T3'): solve for SM hypercharges
print()
print('  E1 hypercharge: Y = a * (charge 1 on the 3 of (3,1)) + b * T3 of the commutant su(2) of (1,2) ~ (2,2).')
# realisation: (1,2) realified = (2,2) of su(2)+su(2)'; weights (t, t') with t, t' = +-1/2.

def with_y(r3, d2, y):
    return [a + b + (y,) for a in su3_weights(r3) for b in su2_weights(d2)]


# one SM family with nu^c, full weights (su(3), T3, Y); its conjugate is the right-handed family
TARGET = Counter(with_y('3', 2, Fr(1, 6)) + with_y('3b', 1, Fr(-2, 3)) + with_y('3b', 1, Fr(1, 3))
                 + with_y('1', 2, Fr(-1, 2)) + with_y('1', 1, Fr(1)) + with_y('1', 1, Fr(0)))
TARGET_BAR = Counter({neg(w): m for w, m in TARGET.items()})
ok_hyper = []
scan = [Fr(s * k, d) for s in (1, -1) for k, d in ((1, 3), (2, 3), (1, 2), (1, 1), (1, 6))]
for a_ in scan:
    for b_ in (Fr(1), Fr(-1), Fr(1, 2), Fr(-1, 2), Fr(0), Fr(2)):
        wv = []
        for w in W3:
            wv.append(w + (Fr(0), a_))
            wv.append(neg(w) + (Fr(0), -a_))
        for t in (Fr(1, 2), Fr(-1, 2)):
            for tp in (Fr(1, 2), Fr(-1, 2)):
                wv.append((Fr(0),) * 3 + (t, b_ * tp))
        reps = pair_up(wv)
        for chir in (+1, -1):
            Sp = Counter(half_spinor(reps, chir))
            if Sp == TARGET or Sp == TARGET_BAR:
                ok_hyper.append((str(a_), str(b_), chir))
print('  (a, b, chirality of the half-spinor) giving exactly one SM family, weights (su3, T3, Y) compared in full:')
print('   ', ok_hyper)
check('1f  E1: exactly one hypercharge up to signs, a = +-1/3 (Y on the vector triplet; = (1/2)(B-L) there) and '
      'b = +-1 (= T3R): Y = (1/2)(B-L) + T3R', sorted({(abs(Fr(a_)), abs(Fr(b_))) for a_, b_, _ in ok_hyper})
      == [(Fr(1, 3), Fr(1))])

# ------------------------------------------------------------------------------------------------- part 2: Pati-Salam
print()
print('=' * 100)
print('2. Pati-Salam su(4)+su(2)+su(2): all faithful 10-dimensional real representations')
print('=' * 100)
su4_irr = {'1': (1, 'R'), '4': (4, 'C'), '6': (6, 'R'), '10': (10, 'C'), '15': (15, 'R')}
ps_irr = []
for r4, (d4, t4) in su4_irr.items():
    for dl in range(1, 11):
        for dr in range(1, 11):
            t = prod_type(prod_type(t4, su2_type(dl)), su2_type(dr))
            cd = d4 * dl * dr
            rd = cd if t == 'R' else 2 * cd
            if rd <= 10:
                ps_irr.append(((r4, dl, dr), t, rd))
ps_found = []
for ms in multisets(ps_irr, 10):
    if any(i[0][0] != '1' for i in ms) and any(i[0][1] > 1 for i in ms) and any(i[0][2] > 1 for i in ms):
        ps_found.append(' + '.join('(%s,%d,%d)' % i[0] for i in ms))
print('  faithful 10-dim real representations:', ps_found)
check('2a  the only faithful 10-dim real rep of PS is (6,1,1)+(1,2,2), i.e. the block embedding',
      ps_found == ['(6,1,1) + (1,2,2)'] or ps_found == ['(1,2,2) + (6,1,1)'])
print('  [A] rank: PS has rank 5; so(7)+so(3), so(8)+so(2) (semisimple rank 4), so(9) and so(5)+so(5) have')
print('      semisimple rank <= 4, so PS does not embed in (7,3), (8,2), (9,1) or (5,5) at all.')
ranks = {(p, 10 - p): (p // 2 + (10 - p) // 2, (p // 2 if p > 2 else 0) + ((10 - p) // 2 if 10 - p > 2 else 0))
         for p in range(11)}
check('2b  semisimple rank of so(p)+so(q) >= 5 only for (10,0),(6,4),(4,6),(0,10)',
      sorted(k for k, v in ranks.items() if v[1] >= 5) == [(0, 10), (4, 6), (6, 4), (10, 0)])

# ------------------------------------------------------------------------------------------------- part 3: lemma
print()
print('=' * 100)
print('3. Self-conjugacy lemma: the (half-)spinor of so(N) has a negation-symmetric weight multiset unless N = 2 mod 4')
print('=' * 100)
lem = True
for N in range(3, 23):
    r = N // 2
    basis = [tuple(Fr(1) if k == i else Fr(0) for k in range(r)) for i in range(r)]
    Sp = Counter(half_spinor(basis, +1)) if N % 2 == 0 else Counter(half_spinor(basis, +1) + half_spinor(basis, -1))
    symm = all(Sp[w] == Sp[neg(w)] for w in Sp)
    expect = not (N % 4 == 2)
    lem &= symm == expect
    print('  N = %2d: S%s self-conjugate: %s' % (N, '+' if N % 2 == 0 else ' ', symm))
check('3a  self-conjugate exactly when N is odd or N = 0 mod 4', lem)
print('  So for N odd or N = 0 mod 4 the restriction to ANY subalgebra is self-conjugate: no net chiral family.')
print('  With rank(g_SM) = 4 (N >= 8), a chiral family can occur only for N = 10, 14, 18, ...; N = 10 is settled')
print('  above (E1, definite blocks); N = 14, 18, ... with non-block embeddings are NOT examined here.')

print()
print('SUMMARY: %d PASS, %d FAIL' % (sum(1 for _, c in OUT if c), sum(1 for _, c in OUT if not c)))
