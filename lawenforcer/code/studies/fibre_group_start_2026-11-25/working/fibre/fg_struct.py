"""Test FG, item 1: structure checks on Lambda^5 V, V = R^(6,4).
(a) Hodge star J with J^2 = -1 commuting with so(6,4) and isometric for G; blocks by b = number of V- indices;
    G-sign per block; su(4) (from so(6)), su(2)_L, su(2)_R (from so(4), 't Hooft split) Casimirs per block, to be
    compared with the engine's C2 table (W1/GL-S: R 4.5/0/2, L 4.5/2/0, S 4/0.75/0.75; sextet 2.5/0/0 expected).
(b) Weyl counts for compact SO(10) on the 126 (weights read off this construction with the Euclidean star):
    invariant symmetric bilinear forms on the real 252, invariant real quartics on the real 252 by (p,q) type.
Usage: py -3.11 fg_struct.py"""
import sys, itertools, math, json
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from collections import Counter
from fractions import Fraction

n = 10
G = np.diag([1.0] * 6 + [-1.0] * 4)
subsets = list(itertools.combinations(range(n), 5))
idx = {I: k for k, I in enumerate(subsets)}
D = len(subsets)
bcount = np.array([sum(1 for i in I if i >= 6) for I in subsets])

def perm_sign(seq):
    s = 1; seq = list(seq)
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]: s = -s
    return s

def hodge(metric):
    J = np.zeros((D, D))
    for I in subsets:
        Ic = tuple(sorted(set(range(n)) - set(I)))
        s = perm_sign(I + Ic) * np.prod([metric[i, i] for i in I])
        J[idx[Ic], idx[I]] = s
    return J

def wedge_gen(M):
    """derivation action of the 10x10 matrix M on 5-forms in the basis e_I."""
    R = np.zeros((D, D))
    for I in subsets:
        for pos, i in enumerate(I):
            for j in range(n):
                if M[j, i] == 0: continue
                newI = list(I); newI[pos] = j
                if len(set(newI)) < 5: continue
                s = perm_sign(newI)
                R[idx[tuple(sorted(newI))], idx[I]] += M[j, i] * s
    return R

def Mab(a, b, metric):
    """so(metric) generator: M v = e_a (metric v)_b - e_b (metric v)_a."""
    M = np.zeros((n, n)); M[a, b] += metric[b, b]; M[b, a] -= metric[a, a]
    return M

out = {}
JG = hodge(G)
print(f'J^2 = -1: {np.allclose(JG @ JG, -np.eye(D))}; J compact-orthogonal: {np.allclose(JG.T @ JG, np.eye(D))}')
Gf = np.diag([(-1.0) ** b for b in bcount])          # G-induced form on 5-forms in the basis e_I
print(f'J is a G-isometry: {np.allclose(JG.T @ Gf @ JG, Gf)}')
gens = {(a, b): wedge_gen(Mab(a, b, G)) for a in range(n) for b in range(a + 1, n)}
comm = max(np.abs(R @ JG - JG @ R).max() for R in gens.values())
Ginv = max(np.abs(R.T @ Gf + Gf @ R).max() for R in gens.values())
print(f'[J, so(6,4)] max {comm:.1e}; so(6,4) G-antisymmetric (R^T Gf + Gf R) max {Ginv:.1e}')
# noncompact generators are compact-symmetric, compact ones compact-antisymmetric
nc_sym = max(np.abs(gens[(a, b)] - gens[(a, b)].T).max() for a in range(6) for b in range(6, 10))
print(f'noncompact generators compact-symmetric: max |R - R^T| {nc_sym:.1e} (=> no SO(6,4)-invariant positive form)')
out['J'] = dict(Jsq=bool(np.allclose(JG @ JG, -np.eye(D))), comm=float(comm))

# su(4) from so(6) on V+ (indices 0..5), su(2)_L / su(2)_R from so(4) on V- (6..9), 't Hooft split
so6 = [gens[(a, b)] for a in range(6) for b in range(a + 1, 6)]
c = lambda a, b: gens[(6 + a, 6 + b)] if a < b else -gens[(6 + b, 6 + a)]
Lg = [0.5 * (c(1, 2) + c(0, 3)), 0.5 * (c(2, 0) + c(1, 3)), 0.5 * (c(0, 1) + c(2, 3))]
Rg = [0.5 * (c(1, 2) - c(0, 3)), 0.5 * (c(2, 0) - c(1, 3)), 0.5 * (c(0, 1) - c(2, 3))]
print(f'[L, R] = 0: {max(np.abs(a @ b - b @ a).max() for a in Lg for b in Rg):.1e}')
C6 = -sum(R @ R for R in so6) / 2.0           # su(4) Casimir (so(6) vector -> 5/2, Lambda^3 -> 9/2)
CL = -sum(R @ R for R in Lg); CR = -sum(R @ R for R in Rg)
blocks = {'b0+b4 (6,1,1)': np.isin(bcount, (0, 4)), 'b1+b3 (15,2,2)': np.isin(bcount, (1, 3)), 'b2': bcount == 2}
res = {}
for nm, m in blocks.items():
    sub = np.ix_(m, m)
    e6 = np.round(np.linalg.eigvalsh(C6[sub]), 6); eL = np.round(np.linalg.eigvalsh(CL[sub]), 6); eR = np.round(np.linalg.eigvalsh(CR[sub]), 6)
    sgn = np.unique(np.diag(Gf)[m])
    res[nm] = dict(real_dim=int(m.sum()), G_sign=sgn.tolist(), C4=sorted(set(e6.tolist())), CL=sorted(set(eL.tolist())),
                   CR=sorted(set(eR.tolist())))
    print(f'{nm}: real dim {m.sum()}, G-sign {sgn}, C2(su4) {sorted(set(e6.tolist()))}, C2(L) {sorted(set(eL.tolist()))}, C2(R) {sorted(set(eR.tolist()))}')
# split b = 2 into (10,1,3) and (10bar,3,1) by C2(L)
m2 = bcount == 2; sub = np.ix_(m2, m2)
w, U = np.linalg.eigh(CL[sub])
for val in sorted(set(np.round(w, 6))):
    Us = U[:, np.isclose(w, val, atol=1e-6)]
    C4s = np.round(np.linalg.eigvalsh(Us.T @ C6[sub] @ Us), 6); CRs = np.round(np.linalg.eigvalsh(Us.T @ CR[sub] @ Us), 6)
    Jb = JG[sub]; jinv = np.abs(Jb @ Us - Us @ (Us.T @ Jb @ Us)).max()
    print(f'   b2 sub-block C2(L) = {val}: real dim {Us.shape[1]}, C2(su4) {sorted(set(C4s.tolist()))}, C2(R) {sorted(set(CRs.tolist()))}, J-invariant {jinv:.1e}')
    res[f'b2 C2L={val}'] = dict(real_dim=int(Us.shape[1]), C4=sorted(set(C4s.tolist())), CR=sorted(set(CRs.tolist())))
# complex dims of the + and - parts of the 126 (J-complex): real dim / 2
pos = int(sum(1 for b in bcount if b % 2 == 0)); neg = D - pos
print(f'G-form on the real 252: signature (+{pos}, -{neg}); on the 126 (complex): (+{pos // 2}, -{neg // 2})')
out['blocks'] = res; out['signature_real'] = [pos, neg]

# ---------------- (b) Weyl counts, compact SO(10) ----------------
JE = hodge(np.eye(n))
assert np.allclose(JE @ JE, -np.eye(D))
cart = [wedge_gen(Mab(2 * k, 2 * k + 1, np.eye(n))) for k in range(5)]
Pp = (np.eye(D) - 1j * JE) / 2                         # projector onto the +i eigenspace (the 126)
Q, _ = np.linalg.qr(Pp @ np.random.default_rng(0).normal(size=(D, 126)))
Hs = [Q.conj().T @ (1j * Ck) @ Q for Ck in cart]       # Hermitian Cartan generators on the 126
rng = np.random.default_rng(1); cmb = sum(rng.normal() * H for H in Hs)
_, V = np.linalg.eigh(cmb)
W126 = [tuple(int(round(float(np.real(V[:, k].conj() @ H @ V[:, k])))) for H in Hs) for k in range(126)]
w126 = Counter(W126); w126b = Counter({tuple(-x for x in w): m for w, m in w126.items()})
print(f'126 weights: {len(W126)} ({len(w126)} distinct); highest-type weights with all |w_i| = 1: {sum(m for w, m in w126.items() if all(abs(x) == 1 for x in w))}')

def scale(Dd, k): return Counter({tuple(k * x for x in w): m for w, m in Dd.items()})
def conv(A, B):
    o = Counter()
    for a, ma in A.items():
        for b, mb in B.items():
            o[tuple(x + y for x, y in zip(a, b))] += ma * mb
    return o
def add(*terms):
    o = Counter()
    for coef, Dd in terms:
        for w, m in Dd.items(): o[w] += Fraction(coef) * m
    return o
def sym(Dd, p):
    if p == 0: return Counter({(0,) * 5: 1})
    if p == 1: return Dd
    D2 = scale(Dd, 2); D11 = conv(Dd, Dd)
    if p == 2: return add((Fraction(1, 2), D11), (Fraction(1, 2), D2))
    D3 = scale(Dd, 3); D111 = conv(D11, Dd)
    if p == 3: return add((Fraction(1, 6), D111), (Fraction(1, 2), conv(Dd, D2)), (Fraction(1, 3), D3))
    D4 = scale(Dd, 4)
    return add((Fraction(1, 24), conv(D111, Dd)), (Fraction(1, 4), conv(D11, D2)), (Fraction(1, 8), conv(D2, D2)),
               (Fraction(1, 3), conv(Dd, D3)), (Fraction(1, 4), D4))
def at(A, B, mu):
    s = 0
    for a, ma in A.items():
        b = tuple(m - x for m, x in zip(mu, a))
        if b in B: s += ma * B[b]
    return s
rho = (4, 3, 2, 1, 0)
weyl = []
for perm in itertools.permutations(range(5)):
    sp = perm_sign(perm)
    for signs in itertools.product((1, -1), repeat=5):
        if np.prod(signs) != 1: continue
        wr = tuple(signs[i] * rho[perm[i]] for i in range(5))
        weyl.append((sp, tuple(r - x for r, x in zip(rho, wr))))
def ninv(A, B):
    return sum(sp * at(A, B, mu) for sp, mu in weyl)
cnt = {}
for p in range(5):
    q = 4 - p
    cnt[f'({p},{q})'] = int(ninv(sym(w126, p), sym(w126b, q)))
cnt2 = {f'({p},{2 - p})': int(ninv(sym(w126, p), sym(w126b, 2 - p))) for p in range(3)}
print(f'SO(10)-invariant quadratics on the real 252 by (p,q) type: {cnt2} -> real symmetric bilinear forms: {sum(cnt2.values())}')
print(f'SO(10)-invariant quartics on the real 252 by (p,q) type: {cnt}; total real dimension {sum(cnt.values())}; U(1)-invariant: {cnt["(2,2)"]}')
out['quadratic_counts'] = cnt2; out['quartic_counts'] = cnt
json.dump(out, open('fg_struct_output.json', 'w'), indent=1, default=str)
