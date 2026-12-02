# Referee 7 recomputation: SU(4) data, counts 2/16/90/268, isospin<=1/2 bound, asymptotic-freedom theorem, betas.
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import sys

def dim4(a, b, c):
    return (a+1)*(b+1)*(c+1)*(a+b+2)*(b+c+2)*(a+b+c+3)//12

def ssyt_weights(lam):
    # semistandard tableaux of shape lam (3 rows max) with entries 1..4, built row by row as GT patterns
    # use Gelfand-Tsetlin patterns: rows l4=lam(4 entries), l3 (3), l2 (2), l1 (1), interlacing
    l4 = list(lam) + [0]*(4-len(lam))
    out = defaultdict(int)
    def inter(top):
        n = len(top)-1
        rngs = [range(top[i+1], top[i]+1) for i in range(n)]
        return product(*rngs)
    for l3 in inter(l4):
        for l2 in inter(l3):
            for l1 in inter(l2):
                s = [sum(l1), sum(l2), sum(l3), sum(l4)]
                w = (s[0], s[1]-s[0], s[2]-s[1], s[3]-s[2])
                out[w] += 1
    return out

def su4data(a, b, c):
    lam = (a+b+c, b+c, c)
    W = ssyt_weights(lam)
    d = sum(W.values())
    assert d == dim4(a, b, c)
    T = sum(F((w[0]-w[1])**2, 4)*m for w, m in W.items())
    A = sum(F((w[0]+w[1]+w[2]-3*w[3])**3, 24)*m for w, m in W.items())  # sign: A(4bar)=+1 here; flip
    A = -A
    quad = (a+2*b+3*c) % 4
    return d, T, A, quad

def t2(m):
    return F(m*(m*m-1), 12)

MAXD = 130
su4 = []
for a in range(0, 8):
    for b in range(0, 8):
        for c in range(0, 8):
            if dim4(a, b, c) <= MAXD:
                d, T, A, q = su4data(a, b, c)
                su4.append(((a, b, c), d, T, A, q))
print("SU(4) irreps (Dynkin, dim, T, A, quadrality), dim<=36:")
for r in sorted(su4, key=lambda x: x[1]):
    if r[1] <= 36:
        print("  ", r[0], r[1], r[2], r[3], r[4])
odd = sorted(set(r[1] for r in su4 if r[4] % 2 == 1))
print("odd-quadrality dims:", odd[:14], " all divisible by 4:", all(x % 4 == 0 for x in odd))

def ps_irreps(maxdim, cminus=True, only_Gps=True):
    out = []
    for (dyn, d, T, A, q) in su4:
        for m in range(1, 12):
            for n in range(1, 12):
                D = d*m*n
                if D > maxdim:
                    continue
                if only_Gps and (q + m - 1 + n - 1) % 2 != 0:
                    continue
                cm = (q % 2 == 1)
                if cminus and not cm:
                    continue
                out.append(dict(dyn=dyn, m=m, n=n, dim=D, T4=T*m*n, TL=d*n*t2(m), TR=d*m*t2(n), A=A*m*n, c=-1 if cm else 1))
    return out

def conj(r):
    a, b, c = r['dyn']
    return ((c, b, a), r['m'], r['n'])

def pairs(irr):
    # group complex irreps into conjugate pairs; drop self-conjugate (real) ones
    key = {(r['dyn'], r['m'], r['n']): r for r in irr}
    seen = set(); P = []
    for k, r in key.items():
        ck = conj(r)
        if ck == k:
            continue
        if k in seen:
            continue
        seen.add(k); seen.add(ck)
        P.append(r)
    return P

# 1. counts of chiral anomaly-free c=-1 sets at total dimension 16..64
irr = ps_irreps(64)
# Witten check on c=-1 irreps
print("c=-1 irreps to dim 64:", len(irr), " all TL,TR integer and even(Witten):",
      all((r['TL']).denominator == 1 and (r['TR']).denominator == 1 for r in irr))
P = pairs(irr)
def count_sets(P, D, extra=lambda r: True):
    # DP over conjugate pairs: state (dim, anomaly) -> count
    st = {(0, F(0)): 1}
    for r in P:
        if not extra(r):
            continue
        new = defaultdict(int)
        for (d, A), cnt in st.items():
            new[(d, A)] += cnt
            k = 1
            while d + k*r['dim'] <= D:
                if r['A'] == 0:
                    new[(d + k*r['dim'], A)] += 2*cnt
                else:
                    new[(d + k*r['dim'], A + k*r['A'])] += cnt
                    new[(d + k*r['dim'], A - k*r['A'])] += cnt
                k += 1
        st = new
    return st
st = count_sets(P, 64)
print("counts at 16,32,48,64:", [st.get((D, F(0)), 0) for D in (16, 32, 48, 64)], "(paper: 2, 16, 90, 268)")
print("nonzero dims below 32:", sorted(d for (d, A), c in st.items() if A == 0 and c and 0 < d < 32))

# 2. isospin <= 1/2
irr80 = ps_irreps(80)
P80 = pairs(irr80)
st2 = count_sets(P80, 80, extra=lambda r: r['m'] <= 2 and r['n'] <= 2)
for D in range(4, 81, 4):
    c = st2.get((D, F(0)), 0)
    fam = 2 if D % 16 == 0 else 0
    if c != fam:
        print("  isospin<=1/2: dim", D, "sets", c, "of which family multiples", fam)
print("isospin<=1/2 done (only dims with non-family sets are listed above)")

# 3. asymptotic freedom, c=-1
def af_sets(irr, strict=True):
    P = [r for r in pairs(irr)]
    cand = []
    for r in P:
        for sgn in (1, -1):
            cand.append((r, sgn))
    res = []
    ok = (lambda x, b: x < b) if strict else (lambda x, b: x <= b)
    def rec(i, T4, TL, TR, A, cur):
        if i == len(P):
            if cur and A == 0 and TL.denominator == 1 and TR.denominator == 1:
                res.append(list(cur))
            return
        rec(i+1, T4, TL, TR, A, cur)
        r = P[i]
        for sgn in (1, -1):
            k = 1
            while ok(T4 + k*r['T4'], 22) and ok(TL + k*r['TL'], 11) and ok(TR + k*r['TR'], 11):
                cur.append((r['dyn'] if sgn == 1 else r['dyn'][::-1], r['m'], r['n'], k))
                rec(i+1, T4 + k*r['T4'], TL + k*r['TL'], TR + k*r['TR'], A + sgn*k*r['A'], cur)
                cur.pop()
                k += 1
    rec(0, F(0), F(0), F(0), F(0), [])
    return res
irrAF = [r for r in ps_irreps(MAXD) if r['T4'] < 22 and r['TL'] < 11 and r['TR'] < 11]
print("c=-1 irreps individually inside the AF bounds:", sorted((r['dyn'], r['m'], r['n'], r['dim']) for r in irrAF))
R = af_sets(irrAF)
print("AF sets with c=-1:", len(R))
for s in R:
    print("   ", s)
# 3b. the step questioned: (20,2,1) with anomaly cancelled by fundamentals only: SU(4) index
d20 = [r for r in su4 if r[0] == (1, 1, 0)][0]; d20pp = [r for r in su4 if r[0] == (3, 0, 0)][0]
print("20: T,A =", d20[2], d20[3], "  20'': T,A =", d20pp[2], d20pp[3])
print("(20,2,1): T4 =", 2*d20[2], " |A| =", abs(2*d20[3]), " fundamental doublets needed:", abs(2*d20[3])/2,
      " total T4 =", 2*d20[2] + abs(2*d20[3])/2, "(SU(4) bound 22)")
print("(20'',2,1): T4 =", 2*d20pp[2], " |A| =", abs(2*d20pp[3]), " fundamental doublets needed:", abs(2*d20pp[3])/2)

# 3c. without c=-1 (representations of G_PS, complex only)
irrall = [r for r in ps_irreps(MAXD, cminus=False) if r['T4'] < 22 and r['TL'] < 11 and r['TR'] < 11]
Rall = af_sets(irrall)
def tdim(s):
    tot = 0
    for (dyn, m, n, k) in s:
        tot += dim4(*dyn)*m*n*k
    return tot
fam = [s for s in Rall if all(dim4(*x[0]) == 4 and x[1]*x[2] == 2 for x in s) and len(s) == 2]
print("AF sets without the c-rule:", len(Rall), " further (non-family):", len(Rall) - len(R),
      " smallest further dimension:", min(tdim(s) for s in Rall if s not in R))
for s in sorted([s for s in Rall if s not in R], key=tdim)[:3]:
    print("    dim", tdim(s), s)

# 4. beta coefficients
def b(N, scal):
    b4 = F(44, 3) - F(2, 3)*2*N; bL = F(22, 3) - F(2, 3)*2*N; bR = F(22, 3) - F(2, 3)*2*N
    T = {1: F(0), 4: F(1, 2), 10: F(3), 15: F(4), 6: F(1)}
    for (d, m, n) in scal:
        b4 -= F(1, 3)*T[d]*m*n; bL -= F(1, 3)*d*n*t2(m); bR -= F(1, 3)*d*m*t2(n)
    return b4, bL, bR
print("X + bidoublet, N=3:", b(3, [(4, 1, 2), (1, 2, 2)]), " N=4:", b(4, [(4, 1, 2), (1, 2, 2)]), " N=5:", b(5, [(4, 1, 2), (1, 2, 2)]))
print("(10,1,3) alone, N=1:", b(1, [(10, 1, 3)]), "  b_R = 2/3 - 4N/3")
print("record model N=3 with (15,2,2):", b(3, [(10, 1, 3), (10, 3, 1), (1, 2, 2), (15, 2, 2)]))
print("record model N=3 without (15,2,2):", b(3, [(10, 1, 3), (10, 3, 1), (1, 2, 2)]))
print("index of (10,1,3) for SU(2)_R:", 10*t2(3), "; (4,4,1) for SU(2)_L:", 4*t2(4), "; (4,2,3) for SU(2)_R:", 4*2*t2(3))
# 5. edges of the symbol graph: sources a,b,c,d ; targets p,q,r,s as (2j1, 2j2)
src = {'a': (4, 1), 'b': (2, 1), 'c': (2, 3), 'd': (0, 3)}
tgt = {'p': (3, 2), 'q': (3, 0), 'r': (1, 4), 's': (1, 2)}
edges = [(s, t) for s, (x, y) in src.items() for t, (u, v) in tgt.items() if abs(x-u) == 1 and abs(y-v) == 1]
print("edges:", len(edges), edges, " moduli:", len(edges) - 8 + 1)
lin0 = [(s, t) for s, v in src.items() for t, w in tgt.items() if v == w]
anti0 = [(s, t) for s, v in src.items() for t, w in tgt.items() if (v[1], v[0]) == w]
print("zeroth order: linear", len(lin0), " antilinear", len(anti0))
