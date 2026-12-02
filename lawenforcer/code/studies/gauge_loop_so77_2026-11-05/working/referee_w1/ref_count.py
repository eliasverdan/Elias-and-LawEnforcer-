"""Referee check C1(a): independent count of U(1)_X-neutral, PS-invariant real quartics of
Delta_R (10,1,3), Delta_L (10,3,1), Phi (1,2,2) (complex fields), and the count per field type.

Method (different from the author's count_characters.py, which uses power sums + Weyl-group alternation):
  * per slot (field or conjugate field), the weight multiplicities of Sym^k (k <= 4) by dynamic programming over the
    slot's weight vectors (Sym(V) = tensor product over weight vectors of Sym(C e_w));
  * per multidegree (k_slot), the character of the product of Sym^k's by convolution;
  * multiplicity of the trivial representation as the constant term
        CT[ ch * prod_{alpha > 0} (1 - e^{-alpha}) ] = sum_{S subset Delta_+} (-1)^{|S|} m( sum_{alpha in S} alpha ),
    an expansion over subsets of positive roots (not over the Weyl group).
Weights: su(4) as occupation 4-vectors reduced by subtracting the 4th entry; su(2) as 2*T3; X charge (R, L: +1).
Real count: a self-conjugate type contributes dim_C; a pair (T, conj T) contributes 2 dim_C(T).
"""
import itertools
from collections import defaultdict

def su4_w(occ):
    return (occ[0] - occ[3], occ[1] - occ[3], occ[2] - occ[3])

E4 = [tuple(1 if k == i else 0 for k in range(4)) for i in range(4)]

def field_weights(name):
    W = []
    if name in ('R', 'L'):
        for i in range(4):
            for j in range(i, 4):
                occ = tuple(a + b for a, b in zip(E4[i], E4[j]))
                for m in (2, 0, -2):
                    W.append(su4_w(occ) + ((0, m) if name == 'R' else (m, 0)) + (1,))
    elif name == 'P':                                  # Phi -> U_L Phi U_R^dag : (2, 2bar), X = 0
        for a in (1, -1):
            for b in (1, -1):
                W.append((0, 0, 0, a, -b, 0))
    return W

def neg(w):
    return tuple(-x for x in w)

ZERO = (0,) * 6

def sym_powers(weights, kmax=4):
    """list over k of dict weight -> multiplicity of Sym^k(span of the weight vectors)."""
    state = [defaultdict(int) for _ in range(kmax + 1)]
    state[0][ZERO] = 1
    for w in weights:
        new = [defaultdict(int) for _ in range(kmax + 1)]
        for k in range(kmax + 1):
            for wt, m in state[k].items():
                for j in range(0, kmax - k + 1):
                    new[k + j][tuple(a + j * b for a, b in zip(wt, w))] += m
        state = new
    return state

def conv(A, B):
    out = defaultdict(int)
    for a, ma in A.items():
        for b, mb in B.items():
            out[tuple(x + y for x, y in zip(a, b))] += ma * mb
    return out

POS = []
for i in range(4):
    for j in range(i + 1, 4):
        occ = [0] * 4; occ[i] += 1; occ[j] -= 1
        POS.append(su4_w(occ) + (0, 0, 0))
POS += [(0, 0, 0, 2, 0, 0), (0, 0, 0, 0, 2, 0)]
SUBSETS = []
for k in range(len(POS) + 1):
    for S in itertools.combinations(POS, k):
        SUBSETS.append(((-1) ** k, tuple(sum(x) for x in zip(*S)) if S else ZERO))

def trivial_mult(ch):
    return sum(sg * ch.get(mu, 0) for sg, mu in SUBSETS)

def count(fields):
    slots = []
    for f in fields:
        slots += [(f, False), (f, True)]
    sp = []
    for f, cj in slots:
        W = field_weights(f)
        sp.append(sym_powers([neg(w) if cj else w for w in W]))
    xch = [(1 if f in ('R', 'L') else 0) * (-1 if cj else 1) for f, cj in slots]
    per = {}
    for deg in itertools.product(range(5), repeat=len(slots)):
        if sum(deg) != 4 or sum(d * x for d, x in zip(deg, xch)) != 0:
            continue
        ch = {ZERO: 1}
        for s, k in enumerate(deg):
            if k:
                ch = conv(ch, sp[s][k])
        d = trivial_mult(ch)
        if d:
            per[deg] = d
    seen = set(); real = 0; rows = []
    for deg, d in per.items():
        if deg in seen:
            continue
        conj = tuple(deg[2 * (k // 2) + (1 - k % 2)] for k in range(len(deg)))
        lab = ''.join((slots[s][0] + ('~' if slots[s][1] else '')) * deg[s] for s in range(len(deg)))
        if conj == deg:
            real += d; rows.append((lab, d, 'self-conj', d)); seen.add(deg)
        else:
            assert per.get(conj, 0) == d
            real += 2 * d; rows.append((lab, d, 'pair', 2 * d)); seen.add(deg); seen.add(conj)
    return real, rows

if __name__ == '__main__':
    import sys
    sys.stdout.reconfigure(encoding='utf-8')
    for fields in (['R'], ['P'], ['R', 'L'], ['R', 'L', 'P']):
        real, rows = count(fields)
        print(f'{fields}: real U(1)_X-neutral PS-invariant quartics = {real}', flush=True)
        if fields == ['R', 'L', 'P']:
            for lab, d, kind, r in sorted(rows):
                print(f'    type {lab:10s} dim_C {d}  ({kind}) -> real {r}')
