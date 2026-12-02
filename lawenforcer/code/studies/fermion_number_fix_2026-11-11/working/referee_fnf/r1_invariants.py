# Referee R1: independent count of Pati-Salam invariants, graded by field type and X.
# Method (different from c1_quartics.py): symmetric powers by direct generating-function DP per field type
# (no Newton power sums), invariants by the Weyl integration formula
#     #inv = (1/|W|) * ConstantTerm[ chi * prod_{all roots} (1 - e^alpha) ],  |W| = 24*2*2 = 96.
# Pure python, single thread.
import itertools, sys, time
from collections import defaultdict
t0 = time.time()

def w4(c):  # su(4) weight from eps-coordinates, reduced so the 4th coordinate is 0
    return (c[0] - c[3], c[1] - c[3], c[2] - c[3])
E = [tuple(1 if i == j else 0 for i in range(4)) for j in range(4)]
def vadd(u, v): return tuple(a + b for a, b in zip(u, v))
def vneg(u): return tuple(-a for a in u)

F4 = [w4(e) for e in E]
T10 = [w4(vadd(E[i], E[j])) for i in range(4) for j in range(i, 4)]
A15 = [w4(vadd(E[i], vneg(E[j]))) for i in range(4) for j in range(4) if i != j] + [(0, 0, 0)] * 3
ONE = [(0, 0, 0)]
D1, D2, D3 = [0], [1, -1], [2, 0, -2]

def rep(w4s, ls, rs, conj=False):
    out = [a + (l, r) for a in w4s for l in ls for r in rs]
    return [vneg(w) for w in out] if conj else out

# scalar field types: name -> (weights, X)
SC = {
    'R':  (rep(T10, D1, D3), 2), 'R*': (rep(T10, D1, D3, True), -2),
    'L':  (rep(T10, D3, D1), 2), 'L*': (rep(T10, D3, D1, True), -2),
    'P':  (rep(ONE, D2, D2), 0), 'P*': (rep(ONE, D2, D2, True), 0),
    'S':  (rep(A15, D2, D2), 0), 'S*': (rep(A15, D2, D2, True), 0),
}
FE = {'psiL': (rep(F4, D2, D1), 1), 'psic': (rep(F4, D1, D2, True), -1),
      'psiL+': (rep(F4, D2, D1, True), -1), 'psic+': (rep(F4, D1, D2), 1)}

def sympowers(ws, kmax):
    # polys[k] = character of Sym^k as dict weight -> multiplicity
    polys = [defaultdict(int) for _ in range(kmax + 1)]
    polys[0][(0, 0, 0, 0, 0)] = 1
    for w in ws:
        for k in range(1, kmax + 1):      # ascending k: allows repeated use of w (1/(1 - t e^w))
            src = polys[k - 1]
            dst = polys[k]
            for u, m in list(src.items()):
                dst[vadd(u, w)] += m
    return [dict(p) for p in polys]

def mul(A, B):
    d = defaultdict(int)
    for u, a in A.items():
        for v, b in B.items():
            d[vadd(u, v)] += a * b
    return dict(d)

# Weyl denominator squared: prod over all roots (1 - e^alpha)
DEN = {(0, 0, 0, 0, 0): 1}
for i in range(4):
    for j in range(4):
        if i != j:
            a = w4(vadd(E[i], vneg(E[j]))) + (0, 0)
            DEN = mul(DEN, {(0, 0, 0, 0, 0): 1, a: -1})
for a in ((0, 0, 0, 2, 0), (0, 0, 0, -2, 0), (0, 0, 0, 0, 2), (0, 0, 0, 0, -2)):
    DEN = mul(DEN, {(0, 0, 0, 0, 0): 1, a: -1})
DEN = {k: v for k, v in DEN.items() if v}

def ninv(chars):
    # number of invariants in the tensor product of the given characters
    chars = sorted(chars, key=len)
    big = chars[-1]
    Q = DEN
    for c in chars[:-1]:
        Q = mul(Q, c)
    tot = 0
    for u, a in big.items():
        b = Q.get(vneg(u))
        if b: tot += a * b
    assert tot % 96 == 0, tot
    return tot // 96

# controls of the machinery: 4 x 4bar has 1 invariant, 10 x 10 none, Sym^2(15) one, 4^4 one (epsilon)
c4 = {w + (0, 0): 1 for w in F4}; c4b = {vneg(k): v for k, v in c4.items()}
assert ninv([c4, c4b]) == 1 and ninv([c4, c4]) == 0 and ninv([c4, c4, c4, c4]) == 1
print('machinery controls pass (4x4bar:1, 4x4:0, 4^4:1)')

KMAX = 4
SP = {n: sympowers(ws, KMAX) for n, (ws, X) in SC.items()}
names = list(SC)

def compositions(total, slots):
    if slots == 1:
        yield (total,); return
    for k in range(total + 1):
        for rest in compositions(total - k, slots - 1):
            yield (k,) + rest

def scan(deg, use):
    res = {}
    for comp in compositions(deg, len(use)):
        chars = [SP[n][k] for n, k in zip(use, comp) if k]
        n = ninv(chars) if chars else 1
        if n:
            res[comp] = n
    return res

def merged(use, comp):
    # merge P with P*, S with S* in the label (as the report does); keep R, R*, L, L*
    lab = defaultdict(int)
    for n, k in zip(use, comp):
        if k: lab[n.replace('P*', 'P').replace('S*', 'S')] += k
    return ' '.join('%s^%d' % (n, k) if k > 1 else n for n, k in lab.items())

def X_of(use, comp): return sum(SC[n][1] * k for n, k in zip(use, comp))

def report(tag, use, deg):
    res = scan(deg, use)
    byX = defaultdict(int); typ = defaultdict(int)
    for comp, n in res.items():
        X = X_of(use, comp); byX[X] += n
        if X: typ[(X, merged(use, comp))] += n
    tot = sum(byX.values())
    print('%-28s degree %d: total %3d  X-neutral %3d  X-charged %3d  by X %s' %
          (tag, deg, tot, byX.get(0, 0), tot - byX.get(0, 0), dict(sorted(byX.items()))))
    for (X, lab), n in sorted(typ.items()):
        print('      X = %+3d  %-16s %2d   X mod 3 = %d' % (X, lab, n, X % 3))
    return byX

print()
print('SCALAR INVARIANTS (real count = invariants of Sym^k of V + V*)')
for deg in (1, 2, 3):
    report('R L P S', names, deg)
report('R L P (record 43/37)', names[:6], 4)
report('S (record 34)', names[6:], 4)
report('P S (record 84)', names[4:], 4)
b = report('R L P S (record 229/191)', names, 4)
print('   any X-charged quartic with X = 0 mod 3:', any(X and X % 3 == 0 for X in b))
print('   all X = 0 mod 4:', all(X % 4 == 0 for X in b))
print('   elapsed %.0f s' % (time.time() - t0)); sys.stdout.flush()

print()
print('YUKAWA-TYPE: invariants in f1 x f2 x scalar (gauge structure only; Lorentz scalar bilinears of left-handed fields)')
FC = {n: {w: ws.count(w) for w in set(ws)} for n, (ws, X) in FE.items()}
for f1, f2 in (('psiL', 'psiL'), ('psiL', 'psic'), ('psic', 'psic')):
    for s in names:
        n = ninv([FC[f1], FC[f2], SP[s][1]])
        if n:
            X = FE[f1][1] + FE[f2][1] + SC[s][1]
            print('   %-5s %-5s %-3s : %d  X = %+d' % (f1, f2, s, n, X))
print('DIMENSION 5: f1 x f2 x scalar x scalar with X != 0 (existence only)')
for f1, f2 in (('psiL', 'psiL'), ('psiL', 'psic'), ('psic', 'psic')):
    for i, s1 in enumerate(names):
        for s2 in names[i:]:
            X = FE[f1][1] + FE[f2][1] + SC[s1][1] + SC[s2][1]
            if X == 0: continue
            n = ninv([FC[f1], FC[f2], SP[s1][1], SP[s2][1]])
            if n:
                print('   %-5s %-5s %-3s %-3s : %d  X = %+d  (X mod 3 = %d)' % (f1, f2, s1, s2, n, X, X % 3))
print('FOUR-FERMION gauge invariants f^4 (left-handed fields only; gauge structure only):')
for comp in compositions(4, 2):
    chars = [FC['psiL']] * comp[0] + [FC['psic']] * comp[1]
    n = ninv(chars)
    print('   psiL^%d psic^%d : %d   X = %+d' % (comp[0], comp[1], n, comp[0] - comp[1]))
print('VECTOR CURRENTS f1^dagger f2 x (6,2,2) boost, and x (15,1,1), gauge structure only:')
B622 = {}
for a in [w4(vadd(E[i], E[j])) for i in range(4) for j in range(i + 1, 4)]:
    for l in D2:
        for r in D2:
            B622[a + (l, r)] = B622.get(a + (l, r), 0) + 1
for f1, f2 in (('psiL+', 'psiL'), ('psic+', 'psic'), ('psic+', 'psiL'), ('psiL+', 'psic')):
    n = ninv([FC[f1], FC[f2], B622])
    print('   %-6s %-5s (6,2,2): %d   X = %+d' % (f1, f2, n, FE[f1][1] + FE[f2][1]))
print('   elapsed %.0f s' % (time.time() - t0)); sys.stdout.flush()

print()
print('DIMENSION 6 in Delta_R, Delta_L only: first Z_3-allowed X-charged scalar operators (X = +12)')
SP6 = {n: sympowers(SC[n][0], 6) for n in ('R', 'L')}
for k in range(7):
    chars = [c for c in (SP6['R'][k] if k else None, SP6['L'][6 - k] if 6 - k else None) if c]
    print('   R^%d L^%d : %d   X = +12' % (k, 6 - k, ninv(chars)))
print('DIMENSION 5 scalars, X-charged with X = 0 mod 3: impossible (|X| <= 10, X = 0 mod 4). Count of all quintics by X:')
SP5 = {n: sympowers(ws, 5) for n, (ws, X) in SC.items() if n in ('R', 'R*', 'L', 'L*', 'P', 'P*')}
res = defaultdict(int)
use = ['R', 'R*', 'L', 'L*', 'P', 'P*']
for comp in compositions(5, 6):
    chars = [SP5[n][k] for n, k in zip(use, comp) if k]
    n = ninv(chars)
    if n: res[X_of(use, comp)] += n
print('   R L P quintics by X:', dict(sorted(res.items())))
print('elapsed %.0f s' % (time.time() - t0))
