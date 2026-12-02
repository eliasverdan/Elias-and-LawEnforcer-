# r2_bordism.py - referee check of item 2 / 6: Omega_5 by the Wall-splitting route (integral, twisted homology via
# Bockstein ranks) and the Stiefel-Whitney numbers surviving the Wu relations. Own code; not the Adams route.
# EXPECTED BEFORE RUNNING (hand):
#  orientable: rank(Sq^1: H^5 -> H^6) on BSpin x BSO(4) = 1, Sq^1-cohomology 0 in degrees 5, 6  => H_5(X;Z) = Z_2,
#              Omega_5 = Z_2 (H_0(X;Z_2), w2w3(V6)) + Z_2 = Z_2^2. Wu: 2 numbers survive in degree 5 (w2w3, w2'w3').
#  parity (V_4 an O(4) bundle, w_1(V_4) = w_1(TM)): d = Sq^1 + w_1': rank(d: H^5 -> H^6) on BSpin x BO(4) = 3,
#              d-cohomology 0 in degrees 5, 6, rank(d: H^1 -> H^2) = 0  => Omega_5 = Z_2 + Z_2^3 = Z_2^4.
#              Wu: 4 numbers survive (authors: w2w3, w2'w3', w2 w3', w2 w1'^3).
from itertools import product
from math import comb


class Ring:
    def __init__(self, gens):          # gens: list of (name, degree, bundle, index) ; bundle rank dict below
        self.g = gens
        self.n = len(gens)
        self.name = [x[0] for x in gens]

    def deg(self, m):
        return sum(e * g[1] for e, g in zip(m, self.g))

    def monos(self, d):
        out = []

        def rec(i, rem, cur):
            if i == self.n:
                if rem == 0:
                    out.append(tuple(cur))
                return
            dg = self.g[i][1]
            for e in range(rem // dg + 1):
                rec(i + 1, rem - e * dg, cur + [e])
        rec(0, d, [])
        return out

    def mul(self, p, q):
        r = set()
        for a in p:
            for b in q:
                r ^= {tuple(x + y for x, y in zip(a, b))}
        return r

    def show(self, m):
        return ' '.join(f'{n}^{e}' if e > 1 else n for n, e in zip(self.name, m) if e) or '1'


def make(bundles, extra=()):
    """bundles: list of (prefix, rank, has_w1). extra: (name, degree, {k: poly-as-list-of-name-dicts}) generators
    with given Sq^k (only for BSpin classes)."""
    gens = []
    for pre, rank, w1 in bundles:
        for j in range(1 if w1 else 2, rank + 1):
            gens.append((f'{pre}{j}', j, pre, j))
    for nm, dg, _ in extra:
        gens.append((nm, dg, None, None))
    R = Ring(gens)
    idx = {g[0]: i for i, g in enumerate(gens)}
    ranks = {pre: (rank, w1) for pre, rank, w1 in bundles}

    def gen(nm):
        if nm not in idx:
            return None
        m = [0] * R.n
        m[idx[nm]] = 1
        return tuple(m)
    one = tuple([0] * R.n)

    def w(pre, j):
        rank, w1 = ranks[pre]
        if j == 0:
            return {one}
        if j > rank or (j == 1 and not w1):
            return set()
        return {gen(f'{pre}{j}')}

    def sq_gen(i, k):                 # Sq^k of generator i
        nm, dg, pre, j = R.g[i]
        if k == 0:
            return {gen(nm)}
        if k > dg:
            return set()
        if pre is None:
            sqd = dict(extra_map[nm])
            polys = sqd.get(k, [])
            out = set()
            for mono in polys:
                m = [0] * R.n
                for a, e in mono.items():
                    m[idx[a]] += e
                out ^= {tuple(m)}
            return out
        if k == j:
            return R.mul(w(pre, j), w(pre, j))
        out = set()
        for t in range(k + 1):        # Wu: Sq^k w_j = sum_t C(j-k+t-1, t) w_{k-t} w_{j+t}
            if comb(j - k + t - 1, t) % 2:
                out ^= R.mul(w(pre, k - t), w(pre, j + t))
        return out
    extra_map = {nm: sq for nm, dg, sq in extra}

    memo = {}

    def sq_mono(m, k):
        key = (m, k)
        if key in memo:
            return memo[key]
        i = next((i for i in range(R.n) if m[i]), None)
        if i is None:
            res = {one} if k == 0 else set()
        else:
            rest = list(m)
            rest[i] -= 1
            rest = tuple(rest)
            res = set()
            for a in range(k + 1):
                A = sq_gen(i, a)
                if not A:
                    continue
                B = sq_mono(rest, k - a)
                if B:
                    res ^= R.mul(A, B)
        memo[key] = res
        return res

    def sq(p, k):
        r = set()
        for m in p:
            r ^= sq_mono(m, k)
        return r
    return R, sq, gen


def rank_f2(vecs):
    basis = {}
    r = 0
    for v in vecs:
        v = set(v)
        while v:
            lead = max(v)
            if lead in basis:
                v ^= basis[lead]
            else:
                basis[lead] = v
                r += 1
                break
    return r, basis


def wu_numbers(parity):
    b = [('w', 6, False), ('p', 4, parity)]
    R, sq, gen = make(b)
    v1 = {gen('p1')} if parity else set()
    v2 = {gen('w2'), gen('p2')}
    for n in (5,):
        rels = []
        for x in R.monos(n - 1):
            rels.append(sq({x}, 1) ^ R.mul(v1, {x}))
        for x in R.monos(n - 2):
            rels.append(sq({x}, 2) ^ R.mul(v2, {x}))
        r, basis = rank_f2(rels)
        H = R.monos(n)
        # survivors: add monomials greedily
        surv = []
        cur = [basis[k] for k in basis]
        rr = r
        for m in H:
            r2, _ = rank_f2(cur + [{m}])
            if r2 > rr:
                surv.append(m)
                cur.append({m})
                rr = r2
        print(f'  Wu, degree {n}: dim H = {len(H)}, relations rank {r}, surviving numbers {len(H) - r}:',
              [R.show(m) for m in surv])
        # test the authors' named set
        names = [{'w2': 1, 'w3': 1}, {'p2': 1, 'p3': 1}] + ([{'w2': 1, 'p3': 1}, {'w2': 1, 'p1': 3}] if parity else [])
        vs = []
        for d in names:
            m = [0] * R.n
            for a, e in d.items():
                m[R.name.index(a)] = e
            vs.append({tuple(m)})
        r3, _ = rank_f2([basis[k] for k in basis] + vs)
        print(f'  authors\' named numbers independent modulo relations: {r3 - r} of {len(vs)}')
        # w5, cross terms
        for d in ([{'w5': 1}, {'w2': 1, 'p3': 1}, {'w3': 1, 'p2': 1}] if not parity else []):
            m = [0] * R.n
            for a, e in d.items():
                m[R.name.index(a)] = e
            r4, _ = rank_f2([basis[k] for k in basis] + [{tuple(m)}])
            print(f'    {R.show(tuple(m))} vanishes on closed manifolds: {r4 == r}')


def wall(parity):
    # BSpin classes s4, s6, s7 (degrees <= 7): Sq^1 s4 = 0, Sq^1 s6 = s7, Sq^1 s7 = 0
    extra = [('s4', 4, {}), ('s6', 6, {1: [{'s7': 1}]}), ('s7', 7, {})]
    R, sq, gen = make([('p', 4, parity)], extra)
    w1 = {gen('p1')} if parity else set()

    def d(p):
        return sq(p, 1) ^ R.mul(w1, p)
    info = {}
    for n in range(0, 7):
        H = R.monos(n)
        imgs = [d({m}) for m in H]
        r, _ = rank_f2([v for v in imgs if v])
        info[n] = (len(H), r)
    for n in range(0, 7):
        dimH, r = info[n]
        rin = info[n - 1][1] if n > 0 else 0
        print(f'  degree {n}: dim {dimH}, rank d out {r}, rank d in {rin}, d-cohomology {dimH - r - rin}')
    # check d^2 = 0
    for n in range(0, 6):
        for m in R.monos(n):
            assert not d(d({m}))
    h5 = info[5][1]
    h1 = info[1][1]
    print(f'  torsion H^6 (= H_5(X;Z_w)) rank {h5}; torsion H^2 (= H_1(X;Z_w)) rank {h1}; H_0(X;Z_2) = 1')
    print(f'  => Omega_5 = Z_2^{h5 + h1 + 1}  (valid if d-cohomology in degrees 5, 6 equals the rational rank 0)')


print('ORIENTABLE (Spin x_Z2 G_PS)')
wu_numbers(False)
wall(False)
print('WITH THE REFLECTION (V_4 an O(4) bundle, w_1(V_4) = w_1(TM))')
wu_numbers(True)
wall(True)
