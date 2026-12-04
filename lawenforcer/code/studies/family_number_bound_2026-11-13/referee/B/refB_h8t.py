# Referee B, item 1 (H8T): independent recomputation. Exact rational arithmetic. No import from the authors' code.
import itertools, json, sys
from fractions import Fraction as Fr
from collections import Counter
n = 5
def vec(*a): return tuple(Fr(x) for x in a)
def add(a, b): return tuple(x + y for x, y in zip(a, b))
def sub(a, b): return tuple(x - y for x, y in zip(a, b))
def ip(a, b): return sum(x * y for x, y in zip(a, b))
roots = []
for i in range(n):
    for j in range(i + 1, n):
        for si in (1, -1):
            for sj in (1, -1):
                v = [0] * n; v[i] = si; v[j] = sj; roots.append(vec(*v))
assert len(roots) == 40
rootset = set(roots)
def compact(a):
    s = [i for i in range(n) if a[i] != 0]
    return (s[0] < 3) == (s[1] < 3)
# Weyl group W(D5): signed permutations, even number of sign changes
W = []
for p in itertools.permutations(range(n)):
    for sg in itertools.product((1, -1), repeat=n):
        if sg.count(-1) % 2 == 0: W.append((p, sg))
assert len(W) == 1920
def act(w, v):
    p, sg = w; return tuple(sg[i] * v[p[i]] for i in range(n))
def is_WK(w):
    p, sg = w
    if set(p[:3]) != {0, 1, 2}: return False
    return sg[:3].count(-1) % 2 == 0 and sg[3:].count(-1) % 2 == 0
WK = [w for w in W if is_WK(w)]
assert len(WK) == 96
rho = vec(4, 3, 2, 1, 0)
std_pos = frozenset(a for a in roots if ip(a, rho) > 0)
cpos = frozenset(a for a in std_pos if compact(a))
rho_c = tuple(sum(a[i] for a in cpos) / 2 for i in range(n))
print("rho_c", [str(x) for x in rho_c])
possys = set()
for w in W:
    possys.add(frozenset(act(w, a) for a in std_pos))
assert len(possys) == 1920
chambers = sorted([P for P in possys if cpos <= P], key=lambda P: sorted(P))
print("chambers containing Delta_c^+:", len(chambers))
varpi16 = vec(*[Fr(1, 2)] * 5)
varpi16b = vec(Fr(1, 2), Fr(1, 2), Fr(1, 2), Fr(1, 2), Fr(-1, 2))
def nnc(P): return sum(1 for a in P if (not compact(a)) and a not in std_pos)
sgn = [(-1) ** nnc(P) for P in chambers]
print("chamber signs (+,-):", sgn.count(1), sgn.count(-1))
def orbit(v): return set(act(w, v) for w in W)
def simple(P):
    S = []
    for a in P:
        if not any(sub(a, b) in P for b in P): S.append(a)
    return S
def span_roots(J):
    cur = set(J) | set(tuple(-x for x in a) for a in J)
    ch = True
    while ch:
        ch = False
        for a in list(cur):
            for b in list(cur):
                c = add(a, b)
                if c in rootset and c not in cur: cur.add(c); ch = True
    return frozenset(cur)
S0 = simple(std_pos); assert len(S0) == 5
base = []
for r in range(6):
    for J in itertools.combinations(S0, r):
        L = span_roots(J) if J else frozenset()
        U = frozenset(a for a in std_pos if a not in L)
        base.append((L, U))
parabs = set()
for (L, U) in base:
    for w in W:
        parabs.add((frozenset(act(w, a) for a in L), frozenset(act(w, a) for a in U)))
print("parabolic subsets containing t:", len(parabs))
reps = []
seen = set()
for q in sorted(parabs, key=lambda q: (len(q[1]), sorted(q[1]), sorted(q[0]))):
    if q in seen: continue
    orb = set((frozenset(act(w, a) for a in q[0]), frozenset(act(w, a) for a in q[1])) for w in WK)
    seen |= orb
    cand = [o for o in orb if all((a in cpos) for a in o[1] if compact(a))]
    assert len(cand) >= 1
    reps.append(sorted(cand, key=lambda o: (sorted(o[1]), sorted(o[0])))[0])
print("theta-stable parabolics up to K:", len(reps), " proper:", sum(1 for q in reps if len(q[1]) > 0))
def weyl_order(L):
    if not L: return 1
    Ls = sorted(L)
    def refl(a, v):
        c = 2 * ip(a, v) / ip(a, a); return tuple(x - c * y for x, y in zip(v, a))
    gens = [tuple(Ls.index(refl(a, v)) for v in Ls) for a in Ls]
    ident = tuple(range(len(Ls))); G = {ident}; fr = [ident]
    while fr:
        nf = []
        for g in fr:
            for h in gens:
                k = tuple(h[g[i]] for i in range(len(Ls)))
                if k not in G: G.add(k); nf.append(k)
        fr = nf
    return len(G)
def has_pair(L):
    for a in L:
        idx = [i for i in range(n) if a[i] != 0]
        b = list(a); b[idx[1]] = -b[idx[1]]
        if tuple(b) in L: return True
    return False
info = []
dist = Counter()
for (L, U) in reps:
    if not U: continue
    Lk = frozenset(a for a in L if compact(a))
    nW = weyl_order(L) // weyl_order(Lk)
    supp = [ci for ci, P in enumerate(chambers) if U <= P]
    assert len(supp) == nW, (len(supp), nW)
    dist[nW] += 1
    info.append(dict(L=L, U=U, n=nW, supp=tuple(supp), R=sum(1 for a in U if not compact(a)), pair=has_pair(L)))
print("|W(l,t)^1| distribution over proper q:", dict(sorted(dist.items())))
print("n == number of chambers containing Delta(u), all q: OK (asserted)")
print("q with a pair e_i-e_j, e_i+e_j in Delta(l), by n:", dict(sorted(Counter(q['n'] for q in info if q['pair']).items())))
print("largest n among q WITHOUT such a pair:", max(q['n'] for q in info if not q['pair']))
# lambda search with no assumption on the form of lambda:
# x runs over W(rho+varpi); Delta^+(l) := {a in Delta(l): <x,a> > 0} (x must be l-regular);
# lambda := x - rho(u) - rho_l(x); require lambda orthogonal to Delta(l).
# good range: <x,a> > 0 on Delta(u).  weakly fair: <lambda+rho(u),a> >= 0 on Delta(u).  'any': no range condition.
def search(target):
    good = {}; anyr = Counter(); fair = Counter()
    orb = orbit(add(rho, target))
    for qi, q in enumerate(info):
        L, U = q['L'], q['U']
        rhou = tuple(sum(a[i] for a in U) / 2 for i in range(n))
        for x in orb:
            if any(ip(x, a) == 0 for a in L): continue
            Lp = [a for a in L if ip(x, a) > 0]
            rhol = tuple(sum(a[i] for a in Lp) / 2 for i in range(n))
            lam = sub(sub(x, rhou), rhol)
            if any(ip(lam, a) != 0 for a in L): continue
            anyr[qi] += 1
            if all(ip(add(lam, rhou), a) >= 0 for a in U): fair[qi] += 1
            if all(ip(x, a) > 0 for a in U):
                good.setdefault(qi, set()).add(lam)
    return good, anyr, fair
res = {}
for name, t in (("16", varpi16), ("16bar", varpi16b)):
    good, anyr, fair = search(t)
    res[name] = good
    print("\n== infinitesimal character of the", name, "==")
    print(" q admitting a good-range lambda:", len(good), " max lambdas per q:", max(len(v) for v in good.values()))
    print(" by n:", dict(sorted(Counter(info[qi]['n'] for qi in good).items())))
    print(" q admitting ANY one-dim lambda with this inf. char. (no range condition), by n:",
          dict(sorted(Counter(info[qi]['n'] for qi in anyr).items())))
    print(" q admitting a weakly fair lambda, by n:", dict(sorted(Counter(info[qi]['n'] for qi in fair).items())))
    allpm = all(all(abs(c) == Fr(1, 2) for c in lam) for v in good.values() for lam in v)
    print(" every good-range lambda has all coordinates +-1/2:", allpm)
    for nn in (12, 10, 8):
        for qi, q in enumerate(info):
            if q['n'] == nn:
                print("  n=%2d q#%d dim(u cap p)=%d |Delta(l)|=%d pair in l: %s  good lambda: %s  any lambda: %s" % (
                    nn, qi, q['R'], len(q['L']), q['pair'], qi in good, qi in anyr))
def modules(good):
    mods = {}
    for qi, lams in good.items():
        for lam in lams:
            key = (lam, frozenset(a for a in info[qi]['U'] if not compact(a)))
            mods.setdefault(key, []).append(qi)
    out = []
    for key, qs in mods.items():
        supps = set(info[qi]['supp'] for qi in qs); Rs = set(info[qi]['R'] for qi in qs)
        assert len(supps) == 1 and len(Rs) == 1
        out.append(dict(supp=supps.pop(), s=(-1) ** Rs.pop(), nq=len(qs)))
    return out
mods = modules(res["16"])
print("\ndistinct modules (16):", len(mods), " (16bar):", len(modules(res["16bar"])))
print("support sizes:", dict(sorted(Counter(len(m['supp']) for m in mods).items())),
      " signs + / -:", sum(1 for m in mods if m['s'] > 0), sum(1 for m in mods if m['s'] < 0))
print("distinct supports:", len(set(m['supp'] for m in mods)))
big = [m for m in mods if len(m['supp']) == 10]
print("size-10 towers:", [(m['supp'], m['s']) for m in big])
if len(big) == 2:
    a, b = set(big[0]['supp']), set(big[1]['supp'])
    print(" disjoint and covering all 20:", (a | b) == set(range(20)) and not (a & b))
print("max |S_t| over towers:", max(len(m['supp']) for m in mods),
      " => dual certificate y_C = 1/10: T >= 20 N_f/10 = 2 N_f over REAL coefficients of either sign")
json.dump([dict(supp=list(m['supp']), s=m['s']) for m in mods], open("refB_h8t_towers.json", "w"))
