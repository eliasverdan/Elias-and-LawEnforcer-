"""GL-S machinery (pre-freeze, not decisive): exact count of the U(1)_X-neutral PS-invariant real quartics of
(Delta_R, Delta_L, Phi, Sigma), and of the U(1)_PQ-neutral subspace, by the Racah-Speiser / Weyl formula (the method
of W1's w1/count_characters.py, copied here with one extra U(1) weight for PQ).
PQ charges (W1's, extended): Delta_R 0, Delta_L 2, Phi 1, Sigma 1 (Sigma couples through conj(Sigma), like Phi).
Output: printed counts (gls_count_run<N>_output.txt)."""
import sys, itertools
from collections import Counter
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')

PQ = {'R': 0, 'L': 2, 'P': 1, 'S': 1}

def colour(occ):
    return (occ[0] - occ[3], occ[1] - occ[3], occ[2] - occ[3])

def rep_weights(content, with_pq):
    W = []
    e = [tuple(1 if k == i else 0 for k in range(4)) for i in range(4)]
    for name in content:
        q = PQ[name] if with_pq else 0
        if name in ('R', 'L'):
            for i in range(4):
                for j in range(i, 4):
                    occ = [a + b for a, b in zip(e[i], e[j])]
                    for m in (2, 0, -2):
                        wL, wR = (0, m) if name == 'R' else (m, 0)
                        W.append((*colour(occ), wL, wR, 1, q))
        if name == 'P':
            for a in (1, -1):
                for b in (1, -1):
                    W.append((0, 0, 0, a, -b, 0, q))
        if name == 'S':
            adj = [colour([x - y for x, y in zip(e[i], e[j])]) for i in range(4) for j in range(4) if i != j]
            adj += [(0, 0, 0)] * 3
            for c in adj:
                for a in (1, -1):
                    for b in (1, -1):
                        W.append((*c, a, -b, 0, q))
    W = W + [tuple(-x for x in w) for w in W]
    return W

def scale(D, k):
    return Counter({tuple(k * x for x in w): m for w, m in D.items()})

def conv(A, B):
    out = Counter()
    for a, ma in A.items():
        for b, mb in B.items():
            out[tuple(x + y for x, y in zip(a, b))] += ma * mb
    return out

def at(A, B, mu):
    s = 0
    for a, ma in A.items():
        b = tuple(m - x for m, x in zip(mu, a))
        if b in B:
            s += ma * B[b]
    return s

def count(content, with_pq=False):
    D1 = Counter(rep_weights(content, with_pq))
    D2 = scale(D1, 2); D3 = scale(D1, 3); D4 = scale(D1, 4)
    D11 = conv(D1, D1)
    def sym4(mu):
        return Fraction(at(D11, D11, mu) + 6 * at(D11, D2, mu) + 3 * at(D2, D2, mu) + 8 * at(D1, D3, mu)
                        + 6 * D4.get(mu, 0), 24)
    rho4 = (3, 2, 1, 0)
    total = Fraction(0)
    for perm in itertools.permutations(range(4)):
        sgn = 1
        p = list(perm)
        for i in range(4):
            for j in range(i + 1, 4):
                if p[i] > p[j]: sgn = -sgn
        srho = [rho4[p[i]] for i in range(4)]
        dc = colour([rho4[i] - srho[i] for i in range(4)])
        for sL in (1, -1):
            for sR in (1, -1):
                mu = (*dc, (1 - sL), (1 - sR), 0, 0)
                total += sgn * sL * sR * sym4(mu)
    return total

if __name__ == '__main__':
    import time
    for content in (['R', 'L', 'P'], ['S'], ['P', 'S'], ['R', 'L', 'P', 'S']):
        t0 = time.time()
        a = count(content); b = count(content, with_pq=True)
        print(f'{content}: X-neutral {a}; X- and PQ-neutral {b}  ({time.time() - t0:.0f} s)', flush=True)
