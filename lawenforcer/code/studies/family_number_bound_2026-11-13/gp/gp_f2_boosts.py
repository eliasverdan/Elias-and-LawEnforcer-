# Scoping GP-F, route F2: charge counting for the noncompact ("boost") generators of so(6,4) against fermion number X.
# Own code, numpy only. Compact dual so(10) is used for the algebra: a boost of so(6,4) is i times a mixed so(10)
# generator, so every statement about X-charges and selection rules is the same.
#
# Parts:
#  A. Cl(10): the 16, X = chirality of the so(4) block. X commutes with so(6)+so(4), anticommutes with the 24 boosts.
#  B. Normaliser: exp(i a X) T exp(-i a X) lies in the real span of the generators only for a in (pi/2) Z.
#     Which anomaly-free elements exp(2 pi i m X/4N) do that, N = 1..6.
#  C. Sym^2(16) = 10 + 126: Pati-Salam blocks, X-charges, boost matrix elements between blocks (the scalar-scalar-boost
#     vertex of a LINEAR realisation).
#  D. Character count: Pati-Salam singlets in (6,2,2) x A x B for the benchmark's scalars (the vertices a CCWZ
#     coupling to d_mu could have), with their X-charges.
#  E. One-loop boost contribution to the quartic in a linear realisation, Tr[M_W^2(phi)^2] over the 24 boosts,
#     decomposed by X-charge (Fourier in the X-phase).
#  F. Size estimate.
import itertools, math
from collections import defaultdict
import numpy as np

np.set_printoptions(linewidth=150, precision=4, suppress=True)
rng = np.random.default_rng(20261113)

# ---------------------------------------------------------------- A
s0 = np.eye(2); s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0, -1.0]).astype(complex)
def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms: out = np.kron(out, m)
    return out
G = []
for k in range(5):
    pre = [s3] * k; post = [s0] * (4 - k)
    G.append(kron(*(pre + [s1] + post)))
    G.append(kron(*(pre + [s2] + post)))
for a in range(10):
    for b in range(10):
        ac = G[a] @ G[b] + G[b] @ G[a]
        assert np.allclose(ac, 2 * (a == b) * np.eye(32))
G11 = np.eye(32, dtype=complex)
for g in G: G11 = G11 @ g
G11 = (-1j) ** 5 * G11
assert np.allclose(G11 @ G11, np.eye(32)) and np.allclose(G11, G11.conj().T)
w, v = np.linalg.eigh(G11)
B16 = v[:, w > 0]                       # 32 x 16 isometry onto the 16
assert B16.shape == (32, 16)
def red(M): return B16.conj().T @ M @ B16
def Sig(a, b): return 0.25 * (G[a] @ G[b] - G[b] @ G[a])
SO6 = [(a, b) for a in range(6) for b in range(a + 1, 6)]
SO4 = [(a, b) for a in range(6, 10) for b in range(a + 1, 10)]
BST = [(a, b) for a in range(6) for b in range(6, 10)]
T6 = [red(Sig(a, b)) for a, b in SO6]; T4 = [red(Sig(a, b)) for a, b in SO4]; TB = [red(Sig(a, b)) for a, b in BST]
X32 = G[6] @ G[7] @ G[8] @ G[9]
assert np.allclose(X32 @ X32, np.eye(32)) and np.allclose(X32, X32.conj().T) and np.allclose(X32 @ G11, G11 @ X32)
X = red(X32)
ev = np.round(np.linalg.eigvalsh(X)).astype(int)
print('A. Cl(10), the 16. X = Gamma_7 Gamma_8 Gamma_9 Gamma_10 (chirality of the so(4) block) restricted to the 16.')
print('   eigenvalues of X on the 16: +1 x %d, -1 x %d' % ((ev == 1).sum(), (ev == -1).sum()))
print('   max |[X, T]| over the 15 so(6) and 6 so(4) generators: %.1e' % max(np.abs(X @ T - T @ X).max() for T in T6 + T4))
print('   max |{X, T}| over the 24 boosts:                        %.1e' % max(np.abs(X @ T + T @ X).max() for T in TB))
# su(2)_L, su(2)_R: self-dual and anti-self-dual combinations of so(4)
def S4(a, b): return red(Sig(a, b))
JA = [0.5 * (S4(6, 7) + S4(8, 9)), 0.5 * (S4(6, 8) - S4(7, 9)), 0.5 * (S4(6, 9) + S4(7, 8))]
JB = [0.5 * (S4(6, 7) - S4(8, 9)), 0.5 * (S4(6, 8) + S4(7, 9)), 0.5 * (S4(6, 9) - S4(7, 8))]
def cas(Ts): return -sum(T @ T for T in Ts)
CA, CB, C6 = cas(JA), cas(JB), cas(T6)
Pp = (np.eye(16) + X) / 2; Pm = (np.eye(16) - X) / 2
def on(P, C): return np.trace(P @ C).real / np.trace(P).real
print('   on X=+1: C(su2_A) = %.3f, C(su2_B) = %.3f, C(so6) = %.3f ;  on X=-1: %.3f, %.3f, %.3f'
      % (on(Pp, CA), on(Pp, CB), on(Pp, C6), on(Pm, CA), on(Pm, CB), on(Pm, C6)))
print('   (0.75 = doublet, 0 = singlet; 3.75 = the 4 or 4bar of so(6)): the X=+1 block is a (4,2,1)-type, X=-1 a (4bar,1,2)-type block.')
print('   So every boost maps (4,2,1) <-> (4bar,1,2) and is a sum of an X=+2 and an X=-2 piece, with no X=0 piece.')
print()

# ---------------------------------------------------------------- B
print('B. Normaliser. Because {X,T} = 0: exp(iaX) T exp(-iaX) = cos(2a) T + sin(2a) (iXT).')
allgen = T6 + T4 + TB
def realvec(M): return np.concatenate([M.real.ravel(), M.imag.ravel()])
A_all = np.stack([realvec(T) for T in allgen], axis=1)                  # real span of so(10) in the 16
A_nc = np.stack([realvec(T) for T in T6 + T4] + [realvec(1j * T) for T in TB], axis=1)   # real span of so(6,4)
def resid(M, A):
    y = realvec(M); c = np.linalg.lstsq(A, y, rcond=None)[0]
    return np.linalg.norm(y - A @ c) / np.linalg.norm(y)
T = TB[0]
r1 = max(resid(1j * X @ Tb, A_all) for Tb in TB)
r2 = max(resid(1j * X @ (1j * Tb), A_nc) for Tb in TB)
print('   relative distance of iXT from the real span of so(10): %.3f (min over boosts %.3f); of iX(iT) from so(6,4): %.3f'
      % (r1, min(resid(1j * X @ Tb, A_all) for Tb in TB), r2))
for a, nm in ((2 * math.pi / 3, '2pi/3 (the Z_3)'), (math.pi / 2, 'pi/2 (SU(4) centre)'), (math.pi / 4, 'pi/4'), (math.pi, 'pi')):
    U = np.diag(np.exp(1j * a * np.linalg.eigvalsh(X)))  # placeholder, replaced below
    w_, v_ = np.linalg.eigh(X); U = v_ @ np.diag(np.exp(1j * a * w_)) @ v_.conj().T
    r = max(resid(U @ (1j * Tb) @ U.conj().T, A_nc) for Tb in TB)
    print('   a = %-20s residual of the conjugated boost from the real span of so(6,4): %.3f   (|sin 2a| = %.3f)'
          % (nm, r, abs(math.sin(2 * a))))
print('   With a Pati-Salam twist g (random element of the compact group), residual of g exp(iaX) T exp(-iaX) g^-1, a = 2pi/3:')
def expm_ah(K):       # K anti-Hermitian
    w_, v_ = np.linalg.eigh(1j * K); return v_ @ np.diag(np.exp(-1j * w_)) @ v_.conj().T
w_, v_ = np.linalg.eigh(X); U3 = v_ @ np.diag(np.exp(1j * (2 * math.pi / 3) * w_)) @ v_.conj().T
worst = 1.0
for trial in range(20):
    K = sum(rng.normal() * Tc for Tc in T6 + T4); g = expm_ah(K)
    r = max(resid(g @ U3 @ (1j * Tb) @ U3.conj().T @ g.conj().T, A_nc) for Tb in TB[:6])
    worst = min(worst, r)
print('      smallest over 20 random twists: %.3f  (a twist cannot help: it maps the real span to itself)' % worst)
print('   Anomaly-free elements exp(2 pi i m X/4N) of U(1)_X (m = 0..4N-1). They normalise the boosts iff sin(4 pi m/4N) = 0,')
print('   i.e. iff N divides m, i.e. iff the element lies in the Z_4 that is the SU(4) centre:')
for N in range(1, 7):
    ok = [m for m in range(4 * N) if abs(math.sin(2 * (2 * math.pi * m / (4 * N)))) < 1e-12]
    print('      N = %d : normalising m = %s  -> %d elements, all in <exp(i pi X/2)> : %s'
          % (N, ok, len(ok), all(m % N == 0 for m in ok)))
print('   So for NO family number does an anomaly-free element of U(1)_X outside the SU(4) centre normalise the boosts.')
print()

# ---------------------------------------------------------------- C
print('C. Sym^2(16) = 10 + 126 and the boost matrix elements between Pati-Salam blocks.')
I16 = np.eye(16)
def two(Tm): return np.kron(Tm, I16) + np.kron(I16, Tm)
SW = np.zeros((256, 256))
for i in range(16):
    for j in range(16):
        SW[i * 16 + j, j * 16 + i] = 1
Psym = (np.eye(256) + SW) / 2
w_, v_ = np.linalg.eigh(Psym); S = v_[:, w_ > 0.5]            # 256 x 136
assert S.shape == (256, 136)
def r2(M): return S.conj().T @ M @ S
X2 = r2(two(X))
c6 = -sum(r2(two(Tm)) @ r2(two(Tm)) for Tm in T6)
cA = -sum(r2(two(Tm)) @ r2(two(Tm)) for Tm in JA)
cB = -sum(r2(two(Tm)) @ r2(two(Tm)) for Tm in JB)
TB2 = [r2(two(Tm)) for Tm in TB]
c10 = c6 + (-sum(r2(two(Tm)) @ r2(two(Tm)) for Tm in T4)) - sum(Tm @ Tm for Tm in TB2)
# joint eigenspaces of the commuting Hermitian set (X2, c6, cA, cB); c10 is diagonalised afterwards inside each
H = X2 + 0.37 * c6 + 0.111 * cA + 0.0173 * cB
w_, v_ = np.linalg.eigh(H)
blocks = defaultdict(list)
for k in range(136):
    vec = v_[:, k]
    key = tuple(int(round(4 * (vec.conj() @ M @ vec).real)) for M in (X2, c6, cA, cB))
    blocks[key].append(vec)
def name(key):
    x, a6, a, b = key[0] / 4, key[1] / 4, key[2] / 4, key[3] / 4
    d6 = {0.0: '1', 5.0: '6', 9.0: '10/10b', 8.0: '15'}.get(a6, '?%.2f' % a6)
    dA = {0.0: '1', 0.75: '2', 2.0: '3'}.get(a, '?'); dB = {0.0: '1', 0.75: '2', 2.0: '3'}.get(b, '?')
    return '(%s,%s,%s) X=%+d' % (d6, dA, dB, int(x))
proj = {}
print('   blocks of Sym^2(16) (so(6) irrep, su2_A, su2_B; X additive):')
for key in sorted(blocks):
    V_ = np.stack(blocks[key], axis=1); P = V_ @ V_.conj().T
    proj[name(key)] = P
    c10v = np.linalg.eigvalsh(V_.conj().T @ c10 @ V_)
    print('      %-22s dim %3d   so(10) Casimir restricted to it: %s' % (name(key), V_.shape[1], sorted(set(float(x) for x in np.round(c10v, 3)))))
print('   (so(10) Casimir in this normalisation: 9 = the 10, 25 = the 126. The two (6,1,1) blocks, X = +2 and X = -2, are not Casimir')
print('    eigenspaces (17 = (9+25)/2): the sextet of the 126 is an equal mixture of the two X sectors.)')
names = list(proj)
print('   sum over the 24 boosts of |P_A T P_B|^2 (Frobenius), nonzero entries only:')
for i, a in enumerate(names):
    for b in names[i:]:
        val = sum(np.linalg.norm(proj[a] @ Tm @ proj[b]) ** 2 for Tm in TB2)
        if val > 1e-9:
            print('      %-22s <-> %-22s : %8.3f' % (a, b, val))
print('   max |P_A T P_B| for pairs with equal X: %.1e  (boosts change X by exactly 2)' % max(
    np.linalg.norm(proj[a] @ Tm @ proj[b]) for a in names for b in names for Tm in TB2[:6]
    if a.split('X=')[1] == b.split('X=')[1]))
print()

# ---------------------------------------------------------------- D
print('D. Pati-Salam singlets in (6,2,2) x A x B, A, B among the benchmark scalars and conjugates (character count).')
def su4_w(c):
    s = sum(c); return tuple(4 * x - s for x in c)
E = [tuple(1 if i == j else 0 for i in range(4)) for j in range(4)]
def add(u, v): return tuple(a + b for a, b in zip(u, v))
def neg(u): return tuple(-a for a in u)
W10 = [su4_w(add(E[i], E[j])) for i in range(4) for j in range(i, 4)]
W6 = [su4_w(add(E[i], E[j])) for i in range(4) for j in range(i + 1, 4)]
W15 = [su4_w(add(E[i], neg(E[j]))) for i in range(4) for j in range(4) if i != j] + [(0, 0, 0, 0)] * 3
W1 = [(0, 0, 0, 0)]
D1, D2, D3 = [0], [1, -1], [2, 0, -2]
def rep(w4, wl, wr, conj=False):
    out = [tuple(a) + (l, r) for a in w4 for l in wl for r in wr]
    return [neg(w) for w in out] if conj else out
RHO4 = (3, 1, -1, -3)
def psign(p):
    s = 1
    for i in range(4):
        for j in range(i + 1, 4):
            if p[i] > p[j]: s = -s
    return s
SH = defaultdict(int)
for p in itertools.permutations(range(4)):
    d4 = tuple(2 * (RHO4[i] - RHO4[p[i]]) for i in range(4))
    for sl, dl in ((1, 0), (-1, 2)):
        for sr, dr in ((1, 0), (-1, 2)):
            SH[d4 + (dl, dr)] += psign(p) * sl * sr
def nsing(*reps):
    cur = defaultdict(int); cur[(0,) * 6] = 1
    for R_ in reps:
        nxt = defaultdict(int)
        for u, m in cur.items():
            for w_ in R_: nxt[add(u, w_)] += m
        cur = nxt
    return sum(s * cur.get(sh, 0) for sh, s in SH.items())
F = {'R': (rep(W10, D1, D3), 2), 'L': (rep(W10, D3, D1), 2), 'P': (rep(W1, D2, D2), 0), 'S': (rep(W15, D2, D2), 0)}
FF = {}
for k, (w_, x) in F.items():
    FF[k] = (w_, x); FF[k + '*'] = ([neg(u) for u in w_], -x)
d622 = rep(W6, D2, D2)
print('   controls: singlets in R x R* = %d, R x R = %d, S x S* = %d, P x P = %d (expected 1, 0, 1, 1)'
      % (nsing(FF['R'][0], FF['R*'][0]), nsing(FF['R'][0], FF['R'][0]), nsing(FF['S'][0], FF['S*'][0]), nsing(FF['P'][0], FF['P'][0])))
keys = ['R', 'R*', 'L', 'L*', 'P', 'P*', 'S', 'S*']
found = []
for i, a in enumerate(keys):
    for b in keys[i:]:
        n = nsing(d622, FF[a][0], FF[b][0])
        if n: found.append((a, b, n, FF[a][1] + FF[b][1]))
for a, b, n, x in found:
    print('      (6,2,2) x %-2s x %-2s : %d singlet(s) ; X of the scalar bilinear = %+d' % (a, b, n, x))
print('   So the only boost-scalar-scalar vertices are Delta-Sigma ones, and each has X = +-2 (FNF s.6, "Not checked": CONFIRMED')
print('   as a statement about charges). There is no such vertex with Phi, none within (R, L, P): without the (15,2,2)')
print('   a boost has no linear vertex with the scalars at all.')
print('   X-neutral vertex bilinears: %s' % [(a, b) for a, b, n, x in found if x == 0])
print()

# ---------------------------------------------------------------- E
print('E. Linear realisation: the boosts\' one-loop quartic ~ sum_ab (phi^dag {T_a,T_b} phi)^2 on phi in the 126,')
print('   by X-charge of the monomials (phase rotation phi -> exp(i th X) phi; Fourier mode k = X-charge).')
def keyfind(s):
    return [n for n in names if n.startswith(s)]
P126 = None
w_, v_ = np.linalg.eigh(c10); V126 = v_[:, np.abs(w_ - 25.0) < 1e-6]; assert V126.shape[1] == 126
P126 = V126 @ V126.conj().T
PR = proj[[n for n in names if n.startswith('(10/10b,1,3)')][0]]; PL = proj[[n for n in names if n.startswith('(10/10b,3,1)')][0]]
PS = proj[[n for n in names if n.startswith('(15,2,2)')][0]]
def fourier(Pfield, label, ntrial=3):
    nth = 32; ths = 2 * np.pi * np.arange(nth) / nth
    xs = np.round(np.linalg.eigvalsh(X2)).astype(int)
    wx, vx = np.linalg.eigh(X2)
    for t in range(ntrial):
        phi = Pfield @ (rng.normal(size=136) + 1j * rng.normal(size=136)); phi /= np.linalg.norm(phi)
        f = []
        for th in ths:
            ph = vx @ (np.exp(1j * th * wx) * (vx.conj().T @ phi))
            tv = [Tm @ ph for Tm in TB2]
            Gm = np.array([[(ta.conj() @ tb) for tb in tv] for ta in tv])     # phi^dag T_a^dag T_b phi
            M2 = Gm + Gm.conj().T                                              # ~ phi^dag {T_a,T_b} phi up to sign
            f.append(np.sum(np.abs(M2) ** 2).real)
        c = np.fft.fft(np.array(f)) / nth
        modes = {k: abs(c[k % nth]) for k in (0, 4, 8, 12, 16)}
        print('      %-34s trial %d: |c_k|/c_0 for X = 4: %.3e   X = 8: %.3e   X = 12: %.1e   X = 16: %.1e'
              % (label, t, modes[4] / modes[0], modes[8] / modes[0], modes[12] / modes[0], modes[16] / modes[0]))
fourier(PR, 'phi in (10b,1,3) only')
fourier(PR + PL, 'phi in (10b,1,3)+(10,3,1)')
fourier(PR + PS, 'phi in (10b,1,3)+(15,2,2)')
fourier(PR + PL + PS, 'phi in all three')
print('   Reading: the pure vector loop has X = +-8 quartics once both triplets are present (type R^2 L^2 in the convention of the record)')
print('   and X = +-4 ones once both triplets and Sigma are (type R L S S*). With one triplet, or one triplet and')
print('   Sigma, this loop is X-neutral; the R^2 S^2-type terms need the mixed scalar-vector loops built from the vertices of D,')
print('   which are not evaluated here. These are relative weights inside one group-theory sum, not couplings.')
print('   (Run 1 printed a wrong reading sentence here; its numbers are identical.)')
print()

# ---------------------------------------------------------------- F
print('F. Size (ESTIMATE). Coleman-Weinberg coefficient of a vector loop: 3 g^4/(64 pi^2) per unit of the group sum and of the log.')
for g2 in (0.29, 0.32):
    print('   g^2 = %.2f : 3 g^4/(64 pi^2) = %.2e ;  g^4/(16 pi^2) = %.2e ;  g^2 lambda_N/(16 pi^2) at lambda_N = 1: %.2e'
          % (g2, 3 * g2 ** 2 / (64 * math.pi ** 2), g2 ** 2 / (16 * math.pi ** 2), g2 / (16 * math.pi ** 2)))
print('   Record anchors for the tolerance (X-neutral directions; none computed for X-charged ones): 2.9e-3 (B1T, nearest face),')
print('   1.3e-3 at the window centre, down to 7.5e-6 / 2.4e-7 at large lambda_N; B3 about 1e-4.')
print('   Instanton breaking of X: 1e-104 (N=3), 1e-122 (N=2), 1e-139 (N=1).')
