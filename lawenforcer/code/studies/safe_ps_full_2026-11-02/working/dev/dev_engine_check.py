# development check of spsf_engine: SM control (K1-type) and the bases' b coefficients (K3-type). No test-set result.
import numpy as np, time
from scipy import sparse
from fractions import Fraction as Fr
import spsf_groups as G, spsf_engine as E
t0 = time.time()
# ---- SM
T3 = G.sun_fund(3); S2 = G.spin(1)
fields = [('Q', '3', 2, Fr(1, 6)), ('uc', '3b', 1, Fr(-2, 3)), ('dc', '3b', 1, Fr(1, 3)), ('L', '1', 2, Fr(-1, 2)), ('ec', '1', 1, Fr(1))]
def g3(n): return {'1': [np.zeros((1, 1), complex)] * 8, '3': T3, '3b': [-t.conj() for t in T3]}[n]
def g2(d): return S2 if d == 2 else [np.zeros((1, 1), complex)] * 3
blocks = []  # (name, family, dim, gens dict)
for fam in range(3):
    for name, c3, d2, Y in fields:
        a, b = g3(c3), g2(d2)
        n3, n2 = a[0].shape[0], b[0].shape[0]
        I3, I2 = np.eye(n3), np.eye(n2)
        gens = {'1': [np.sqrt(3 / 5) * float(Y) * np.eye(n3 * n2)], '2': [np.kron(I3, t) for t in b], '3': [np.kron(t, I2) for t in a]}
        blocks.append((name, fam, n3 * n2, gens))
off = {}; o = 0
for name, fam, d, gens in blocks:
    off[(name, fam)] = o; o += d
nF = o
def full(f, A):
    return sparse.block_diag([sparse.csr_matrix(gens[f][A]) for _, _, _, gens in blocks]).toarray()
# Higgs (1,2)_{1/2} complex: complex coords 2
tH = {'1': [np.sqrt(3 / 5) * 0.5 * np.eye(2)], '2': S2, '3': [np.zeros((2, 2))] * 8}
th = {f: [G.Multiplet._realify(t.astype(complex)) for t in tH[f]] for f in tH}
factors = [('1', 0, 1, [full('1', 0)], th['1']), ('2', 2, 3, [full('2', A) for A in range(3)], th['2']),
           ('3', 3, 8, [full('3', A) for A in range(8)], th['3'])]
gauge = E.Gauge(factors)
b0, b1 = gauge.b_coefficients()
print('SM b0', {f: round(b0[f], 10) for f in '123'})
print('SM -b1', [[round(-b1[(f, g)], 10) for g in '123'] for f in '123'])
# top Yukawa: C[(uc a), (Q b alpha), beta] = delta_ab eps_{alpha beta}, third family
eps = np.array([[0, 1], [-1, 0]])
C = np.zeros((nF, nF, 2), complex)
ou, oq = off[('uc', 2)], off[('Q', 2)]
for a_ in range(3):
    for al in range(2):
        for be in range(2):
            C[ou + a_, oq + 2 * a_ + al, be] = eps[al, be]
# invariance of the (uc,Q) coupling to H (holomorphic): sum over generators
worst = 0
for f in '123':
    for A, tF in enumerate(factors['123'.index(f)][3]):
        tHc = tH[f][A]
        R = np.einsum('ki,kjb->ijb', tF, C) + np.einsum('ikb,kj->ijb', C, tF) + np.einsum('ab,ija->ijb', tHc, C)
        worst = max(worst, np.abs(R).max())
print('top coupling invariance residual', worst)
Csym = C + np.transpose(C, (1, 0, 2))     # symmetric Y over the full space
Yreal = [sparse.csr_matrix(Csym[:, :, b] / np.sqrt(2)) for b in range(2)] + [sparse.csr_matrix(1j * Csym[:, :, b] / np.sqrt(2)) for b in range(2)]
rng = np.random.default_rng(1)
for trial in range(3):
    yt = rng.uniform(0.3, 1.2); al = {f: rng.uniform(0.01, 0.3) for f in '123'}
    Y = [y * yt for y in Yreal]
    B = E.beta_Y(Y, al, gauge)
    # project onto the structure Yreal
    num = sum(np.vdot(Yreal[a].toarray(), B[a]) for a in range(4)); den = sum(np.vdot(Yreal[a].toarray(), Yreal[a].toarray()) for a in range(4))
    byt = (num / den).real
    exp = yt * (4.5 * yt ** 2 - 17 / 20 * al['1'] - 9 / 4 * al['2'] - 8 * al['3'])
    _, Y2F, _, _ = E.yukawa_pieces(Y)
    S = E.S_shift(Y2F, gauge)
    print('beta_yt', round(byt, 12), 'expected', round(exp, 12), '| S/yt^2', {f: round(S[f] / yt ** 2, 10) for f in '123'})
# ---- Pati-Salam bases: b coefficients explicit vs Fraction
for base in ('B0', 'BSr', 'BSc'):
    c = G.Content(base, {})
    X = E.Explicit(c)
    b0e, b1e = X.gauge.b_coefficients()
    d0 = max(abs(b0e[a] - float(c.b0[a])) for a in 'LR4'); d1 = max(abs(b1e[k] - float(c.b1[k])) for k in c.b1)
    print(base, 'nF', X.nF, 'nS', X.nS, 'b0', {a: str(c.b0[a]) for a in '4LR'}, 'max diff explicit-vs-fraction', d0, d1)
print('time', round(time.time() - t0, 1))
