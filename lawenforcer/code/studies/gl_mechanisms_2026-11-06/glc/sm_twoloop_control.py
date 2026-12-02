"""Test GL-C control (machinery, run before the freeze): the two-loop quartic functional of twoloop.py on the Standard
Model, against Buttazzo et al., arXiv:1307.3536, appendix A ("Higgs quartic coupling", two-loop bracket), and an
index-form check of the lambda-dependent terms with a random (non-invariant) quartic tensor.

SM here: V = lambda (H^+H)^2 (so beta_lambda = 2 x Buttazzo's d lambda / d ln mu^2), g1 GUT-normalised (g' = sqrt(3/5)
g1), only y_t nonzero, three families of SM Weyl fermions, one Higgs doublet.
Pass criteria (fixed before running): every monomial coefficient of the two-loop beta_lambda equals Buttazzo's to
1e-8 absolute; the one-loop beta_lambda equals 24 l^2 - 6 y^4 + 3/8 (2 g2^4 + (g2^2 + g'^2)^2) + l (12 y^2 - 9 g2^2 -
3 g'^2) to 1e-10; the index-form terms equal the functional terms to 1e-10 relative.
Usage: python sm_twoloop_control.py  (writes sm_twoloop_control_run<N>_output.txt by redirect)."""
import sys, itertools, math
from fractions import Fraction as Fr
import numpy as np
import twoloop as TL

sys.stdout.reconfigure(encoding='utf-8')
rng = np.random.default_rng(20261106)

# ---------------------------------------------------------------- SM structures
s = [np.array([[0, 1], [1, 0]], complex) / 2, np.array([[0, -1j], [1j, 0]]) / 2, np.array([[1, 0], [0, -1]], complex) / 2]
lam_gm = []
for (i, j) in itertools.combinations(range(3), 2):
    m = np.zeros((3, 3), complex); m[i, j] = m[j, i] = 0.5; lam_gm.append(m)
    m = np.zeros((3, 3), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; lam_gm.append(m)
lam_gm.append(np.diag([1, -1, 0]).astype(complex) / 2)
lam_gm.append(np.diag([1, 1, -2]).astype(complex) / (2 * math.sqrt(3)))
T3 = lam_gm  # 8 generators, tr = 1/2

def real_gen(T):
    """complex vector z = (x + i y)/sqrt2, delta z = i T z -> real generator on (x, y)."""
    d = T.shape[0]
    t = np.zeros((2 * d, 2 * d))
    for col in range(2 * d):
        e = np.zeros(2 * d); e[col] = 1.0
        z = (e[:d] + 1j * e[d:]) / math.sqrt(2)
        dz = 1j * T @ z
        t[:, col] = np.concatenate([math.sqrt(2) * dz.real, math.sqrt(2) * dz.imag])
    return t

# scalar: Higgs doublet, Y = 1/2; generators ordered SU(3) (8), SU(2) (3), U(1) (1)
I2 = np.eye(2)
tS = [np.zeros((4, 4)) for _ in range(8)] + [real_gen(T) for T in s] + [real_gen(0.5 * I2)]
factor = [3] * 8 + [2] * 3 + [1]
# fermions per family (Weyl, LH): Q (3,2)_1/6 [6], u^c (3b,1)_-2/3 [3], d^c (3b,1)_1/3 [3], L (1,2)_-1/2 [2], e^c (1,1)_1 [1]
nf = 15
sl = dict(Q=slice(0, 6), u=slice(6, 9), d=slice(9, 12), L=slice(12, 14), e=slice(14, 15))
def blk(parts):
    G = np.zeros((nf, nf), complex)
    for k, m in parts.items():
        G[sl[k], sl[k]] = m
    return G
I3 = np.eye(3)
tF = []
for T in T3:
    tF.append(blk(dict(Q=np.kron(T, I2), u=-T.conj(), d=-T.conj())))
for T in s:
    tF.append(blk(dict(Q=np.kron(I3, T), L=T)))
tF.append(blk(dict(Q=np.eye(6) / 6, u=-2 / 3 * I3, d=1 / 3 * I3, L=-0.5 * I2, e=np.eye(1))))
gd = TL.GaugeData(np.array(tS), factor, np.array(tF), {3: 3.0, 2: 2.0, 1: 0.0}, nfam=3)
print('structure-constant check (C2(G) from f f):', f'{gd.check_fstruct():.1e}')
print('S2S per factor (real scalars):', gd.S2S, '; S2F per factor:', gd.S2F)
# Yukawa (family 3): -y_t eps_{al be} Q^{al i} H^be u^c_i ; Q index (i, al) -> 2 i + al
def Yt(y):
    Y = np.zeros((4, nf, nf), complex)
    eps = np.array([[0, 1], [-1, 0]])
    for a in range(4):
        e = np.zeros(4); e[a] = 1.0
        H = (e[:2] + 1j * e[2:]) / math.sqrt(2)
        for i in range(3):
            for al in range(2):
                v = y * sum(eps[al, be] * H[be] for be in range(2))
                Y[a, 2 * i + al, 6 + i] += v; Y[a, 6 + i, 2 * i + al] += v
    return Y
# sanity: top mass m_t = y v / sqrt2 at H = (0, v/sqrt2), i.e. x_2 = v
Ychk = Yt(1.0); Mv = np.einsum('a,aij->ij', np.array([0, 1.0, 0, 0]), Ychk)
print('top mass check (singular values of M at x_2 = 1, expect 1/sqrt2 x3):', np.round(np.linalg.svd(Mv, compute_uv=False)[:4], 6))

def Stensor(n):
    S = np.zeros((n,) * 4)
    for a, b, c, d in itertools.product(range(n), repeat=4):
        S[a, b, c, d] = (a == b) * (c == d) + (a == c) * (b == d) + (a == d) * (b == c)
    return S
S4 = Stensor(4)

def beta_sm(l, yt, g1, g2, g3, phis=None, loops=2):
    gp = math.sqrt(3 / 5) * g1
    gA = np.array([g3] * 8 + [g2] * 3 + [gp])
    lam = 2 * l * S4
    Yf = [np.zeros((4, nf, nf), complex), np.zeros((4, nf, nf), complex), Yt(yt)]
    C2S, C2Sf = TL.scalar_casimir(gd, gA); C2F = TL.fermion_casimir(gd, gA)
    inv = TL.yukawa_invariants(Yf, C2F)
    if phis is None:
        phis = rng.normal(size=(3, 4))
    V3 = np.einsum('abcd,xd->xabc', lam, phis); V2 = 0.5 * np.einsum('xabc,xc->xab', V3, phis)
    gradV = np.einsum('abcd,xb,xc,xd->xa', lam, phis, phis, phis) / 6
    r2 = np.einsum('xa,xa->x', phis, phis)
    if loops == 1:
        F = TL.one_loop_functional(phis, V2, gd, gA, Yf)
        Q = inv['Y2S'] - 3 * C2S
    else:
        F = TL.functional_terms(phis, V2, V3, gd, gA, Yf, inv, C2S, C2F)
        Lam2 = np.einsum('acde,bcde->ab', lam, lam) / 6
        Q = TL.wavefunction_Q(gd, gA, inv, Lam2, C2S, C2Sf)
    tot = F + np.einsum('xa,xa->x', phis @ Q.T, gradV)
    vals = 4 * tot / r2 ** 2
    return vals

# ---------------------------------------------------------------- one loop
worst1 = 0.0
for _ in range(20):
    l, yt, g1, g2, g3 = rng.uniform(0.1, 1.2, 5)
    gp2 = 3 / 5 * g1 ** 2
    ref = 24 * l ** 2 - 6 * yt ** 4 + 3 / 8 * (2 * g2 ** 4 + (g2 ** 2 + gp2) ** 2) + l * (12 * yt ** 2 - 9 * g2 ** 2 - 3 * gp2)
    v = beta_sm(l, yt, g1, g2, g3, loops=1)
    worst1 = max(worst1, np.abs(v - ref).max() / abs(ref))
print(f'one-loop beta_lambda vs textbook: worst relative deviation {worst1:.2e} (spread over points included)')

# ---------------------------------------------------------------- two loops: monomial fit
names = ['l', 'y2', 'g1s', 'g2s', 'g3s']
monos = [m for m in itertools.product(range(4), repeat=5) if sum(m) == 3]
X = []; Yv = []
for _ in range(140):
    c = rng.uniform(0.2, 1.3, 5)            # l, yt, g1, g2, g3
    v = beta_sm(*c)
    assert np.abs(v - v.mean()).max() <= 1e-9 * max(1.0, abs(v.mean())), 'beta_lambda depends on the point'
    sq = np.array([c[0], c[1] ** 2, c[2] ** 2, c[3] ** 2, c[4] ** 2])
    X.append([np.prod(sq ** np.array(m)) for m in monos]); Yv.append(v.mean())
coef, *_ = np.linalg.lstsq(np.array(X), np.array(Yv), rcond=None)
fitres = np.linalg.norm(np.array(X) @ coef - np.array(Yv)) / np.linalg.norm(Yv)
# Buttazzo et al. (A, two-loop bracket of d lambda / d ln mu^2), times 2 for d/d ln mu
B = {(3, 0, 0, 0, 0): -156, (2, 1, 0, 0, 0): -72, (2, 0, 0, 1, 0): 54, (2, 0, 1, 0, 0): Fr(54, 5),
     (1, 2, 0, 0, 0): Fr(-3, 2), (1, 1, 0, 0, 1): 40, (1, 1, 0, 1, 0): Fr(45, 4), (1, 1, 1, 0, 0): Fr(17, 4),
     (1, 0, 0, 2, 0): Fr(-73, 16), (1, 0, 2, 0, 0): Fr(1887, 400), (1, 0, 1, 1, 0): Fr(117, 40),
     (0, 3, 0, 0, 0): 15, (0, 2, 0, 0, 1): -16, (0, 2, 1, 0, 0): Fr(-4, 5),
     (0, 1, 0, 2, 0): Fr(-9, 8), (0, 1, 2, 0, 0): Fr(-171, 200), (0, 1, 1, 1, 0): Fr(63, 20),
     (0, 0, 0, 3, 0): Fr(305, 32), (0, 0, 3, 0, 0): Fr(-3411, 4000), (0, 0, 1, 2, 0): Fr(-289, 160), (0, 0, 2, 1, 0): Fr(-1677, 800)}
print(f'two-loop monomial fit: {len(monos)} monomials, relative fit residual {fitres:.1e}')
worst2 = 0.0
print('  monomial (l, y^2, g1^2, g2^2, g3^2): this code | Buttazzo x2 | difference')
for m, cf in zip(monos, coef):
    ref = 2 * float(B.get(m, 0))
    d = cf - ref
    worst2 = max(worst2, abs(d))
    if abs(cf) > 1e-9 or ref != 0:
        print(f'  {m}: {cf:+.10f} | {ref:+.10f} | {d:+.2e}')
print(f'two-loop: largest absolute coefficient difference {worst2:.2e}')

# ---------------------------------------------------------------- index-form check, random quartic tensor
def sym4(T):
    return sum(np.transpose(T, p) for p in itertools.permutations(range(4))) / 24
lamR = sym4(rng.normal(size=(4, 4, 4, 4)))
gA = np.array([0.9] * 8 + [0.7] * 3 + [0.45]); yR = 0.8
Yf = [np.zeros((4, nf, nf), complex)] * 2 + [Yt(yR)]
Yfull = Yf[2]
C2S, C2Sf = TL.scalar_casimir(gd, gA); C2F = TL.fermion_casimir(gd, gA)
inv = TL.yukawa_invariants(Yf, C2F)
th = -1j * gd.t                                     # theta^A
Th = np.einsum('a,aij->aij', gA, th)                # g_A theta^A
perms = list(itertools.permutations(range(4)))
def sp(T):  # sum over perms of a 4-index tensor
    return sum(np.transpose(T, p) for p in perms)
Y2S = inv['Y2S']
Yd = np.conj(np.transpose(Yfull, (0, 2, 1)))
idx = {}
idx['Lbar3'] = -0.25 * sp(np.einsum('abef,cegh,dfgh->abcd', lamR, lamR, lamR))
idx['L2Y'] = -4 * TL.KAPPA * 0.125 * sp(np.einsum('fg,abef,cdeg->abcd', Y2S, lamR, lamR))
hl = np.einsum('abef,cij,ejk,dkl,fli->abcd', lamR, Yfull, Yd, Yfull, Yd, optimize=True) + \
     np.einsum('abef,cij,ejk,dkl,fli->abcd', lamR, Yd, Yfull, Yd, Yfull, optimize=True)
idx['Hlam'] = 8 * TL.KAPPA * 0.125 * sp(np.real(hl))
idx['L2S'] = 2 * 0.125 * sp(np.einsum('fg,abef,cdeg->abcd', C2S, lamR, lamR))
idx['L2g'] = -6 * 0.125 * sp(np.real(np.einsum('abef,cdgh,Aeg,Afh->abcd', lamR, lamR, Th, Th)))
anti = np.einsum('aij,bjk->abik', Th, Th) + np.einsum('bij,ajk->abik', Th, Th)
idx['Alam'] = 2.5 * 0.25 * sp(np.real(np.einsum('abef,ABef,ABcd->abcd', lamR, anti, anti)))
idx['Abarlam'] = 0.5 * 0.25 * sp(np.real(np.einsum('abef,ABce,ABdf->abcd', lamR, anti, anti)))
phis = rng.normal(size=(4, 4))
V3 = np.einsum('abcd,xd->xabc', lamR, phis); V2 = 0.5 * np.einsum('xabc,xc->xab', V3, phis)
_, parts = TL.functional_terms(phis, V2, V3, gd, gA, Yf, inv, C2S, C2F, return_parts=True)
worst3 = 0.0
for k, T in idx.items():
    v = np.einsum('abcd,xa,xb,xc,xd->x', T, phis, phis, phis, phis) / 24
    rel = np.abs(v - parts[k]).max() / np.abs(v).max()
    worst3 = max(worst3, rel)
    print(f'  index form vs functional, {k:8s}: relative deviation {rel:.1e}')
print(f'index-form check: worst {worst3:.1e}')
ok = worst1 < 1e-10 and worst2 < 1e-8 and worst3 < 1e-10
print('CONTROL', 'PASS' if ok else 'FAIL')
