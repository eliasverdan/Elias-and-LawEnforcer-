"""Referee checks for Scoping SQ (independent code; does not import the author's scripts).
Part 1: U(1) charge algebra with the record's Yukawa conventions (gls_model.py l.7-8).
Part 2: Sym^2(16) of Spin(10)/Spin(6,4): PS content, Casimirs, Krein-form signs (own construction, different gamma basis).
Part 3: candidate 'natural' group-theory quartics, direction-averaged within each multiplet, as quadratic forms
        K_ij N_i N_j in (A, F, S): (Tr M_V^2)^2, Tr M_V^4 (gauge one-loop / beta-function structure), the non-abelian
        D-term sum_a (phi^dag T_a phi)^2, and per-factor versions. Reports implied weights w_i = sqrt(K_ii/K_AA) and
        portals s_ij = K_ij / sqrt(K_ii K_jj) (a perfect square needs all s_ij = 1).
Part 4: weight-scan bookkeeping: distinct (w_F, w_S) pairs, chance rates, binomial tails.
Run: py -3.11 ref_sq_checks.py > ref_sq_checks_output.txt
"""
import itertools, math
import numpy as np
from math import comb

np.set_printoptions(precision=5, suppress=True, linewidth=150)
rng = np.random.default_rng(2026)

print('=== Part 1: U(1) charges allowed by the record Yukawas ===')
# unknowns x = (a, b, qR, qL, qP, qS): a on psi_L (4,2,1), b on psi^c (4bar,1,2)
# record (gls_model.py l.7-8): f psi^c psi^c H_R ; f psi_L psi_L conj(H_L) ; y psi_L conj(Phi) psi^c ; s psi_L conj(Sigma) psi^c
Cmat = np.array([[0, 2, 1, 0, 0, 0],     # qR + 2b = 0
                 [2, 0, 0, -1, 0, 0],    # 2a - qL = 0
                 [1, 1, 0, 0, -1, 0],    # a + b - qP = 0
                 [1, 1, 0, 0, 0, -1]],   # a + b - qS = 0
                float)
u, sv, vt = np.linalg.svd(Cmat)
null = vt[np.sum(sv > 1e-12):]
print('null space dimension (independent U(1)s):', null.shape[0])
for v in null:
    v = v / np.max(np.abs(v))
    print('  basis vector (a, b, qR, qL, qP, qS) =', np.round(v, 4), ' qP - qS =', round(v[4] - v[5], 12))
# check against the record's named U(1)s
for nm, (a, b) in [('record PQ (gls_model l.10): DR 0, DL 2, Phi 1, Sigma 1', (1, 0)), ('record X: DR 2, DL 2, Phi 0', (1, -1)),
                   ('a = b', (1, 1))]:
    q = (-2 * b, 2 * a, a + b, a + b)
    print('  %-55s -> (qR, qL, qP, qS) = %s' % (nm, q))
print('  => q_Phi = q_Sigma identically (any a, b); |qR| = |qL| (parity) needs |a| = |b|.')
print('  With only y (no s): qP free of qS? s fixes qS = a + b; if s = 0, qS is unconstrained (a separate Sigma phase).')

print('\n=== Part 2: Sym^2(16), own construction ===')
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def kr(*m):
    o = np.array([[1 + 0j]])
    for x in m:
        o = np.kron(o, x)
    return o
# different ordering from the author's: put sy first in each pair
G = []
for k in range(5):
    G.append(kr(*([sz] * k), sy, *([s0] * (4 - k))))
    G.append(kr(*([sz] * k), sx, *([s0] * (4 - k))))
for a in range(10):
    for b in range(10):
        assert np.allclose(G[a] @ G[b] + G[b] @ G[a], 2 * (a == b) * np.eye(32))
chi = np.eye(32, dtype=complex)
for g in G:
    chi = chi @ g
chi = chi * (-1j) ** 5
assert np.allclose(chi @ chi, np.eye(32))
w, V = np.linalg.eigh(chi)
P = V[:, w > 0]
def res(M):
    return P.conj().T @ M @ P
def Sg(i, j):
    return 0.25 * (G[i] @ G[j] - G[j] @ G[i])
# Hermitian generators on the 16
so6 = [1j * res(Sg(i, j)) for i in range(6) for j in range(i + 1, 6)]          # 15 gens of so(6) = su(4)
J = lambda a, b: 1j * res(Sg(6 + a, 6 + b))
L1 = [0.5 * (J(1, 2) + J(0, 3)), 0.5 * (J(2, 0) + J(1, 3)), 0.5 * (J(0, 1) + J(2, 3))]
L2 = [0.5 * (J(1, 2) - J(0, 3)), 0.5 * (J(2, 0) - J(1, 3)), 0.5 * (J(0, 1) - J(2, 3))]
def normalise(gens):
    # orthonormalise w.r.t. tr_16(T_a T_b) = 2 delta (T(4) = T(2) = 1/2 on (4,2,1)+(4bar,1,2))
    M = np.array([[np.trace(x @ y).real for y in gens] for x in gens])
    ev, U = np.linalg.eigh(M)
    keep = ev > 1e-9
    out = []
    for k in np.where(keep)[0]:
        T = sum(U[i, k] * gens[i] for i in range(len(gens))) / math.sqrt(ev[k] / 2)
        out.append(T)
    return out
T4 = normalise(so6); TL = normalise(L1); TR = normalise(L2)
print('generators: SU(4)', len(T4), ' SU(2)a', len(TL), ' SU(2)b', len(TR))
# check commutation
for x in T4:
    for y in TL + TR:
        assert np.allclose(x @ y, y @ x)
# Sym^2 orthonormal basis
iu = np.triu_indices(16)
basis = []
for i, j in zip(*iu):
    E = np.zeros((16, 16), complex)
    if i == j:
        E[i, i] = 1
    else:
        E[i, j] = E[j, i] = 1 / math.sqrt(2)
    basis.append(E)
nB = len(basis)
Bst = np.array([E.ravel() for E in basis])     # nB x 256, orthonormal rows
def rep(T):
    # S -> T S + S T^T  (16 x 16 symmetric tensor transforms as psi psi)
    return np.array([[np.vdot(Bst[r], (T @ E + E @ T.T).ravel()) for E in basis] for r in range(nB)])
R4 = [rep(T) for T in T4]; RL = [rep(T) for T in TL]; RR = [rep(T) for T in TR]
C4 = sum(r @ r for r in R4); CL = sum(r @ r for r in RL); CR = sum(r @ r for r in RR)
# Krein form: h on 16 from gamma_{7..10}, induced form <S,S'> = Tr(S h S'^dag h^T)? use h S h^T for symmetric tensors
h = res(G[6] @ G[7] @ G[8] @ G[9]); h = 0.5 * (h + h.conj().T)
print('h on 16: eigenvalues', np.round(np.linalg.eigvalsh(h), 6)[[0, -1]], ' signature',
      (np.linalg.eigvalsh(h) > 0).sum(), (np.linalg.eigvalsh(h) < 0).sum())
# h must be invariant: T^dag h = h T for so(6)+so(4) (compact part, Hermitian T commuting with h)
print('h commutes with the PS generators:', all(np.allclose(h @ T, T @ h) for T in T4 + TL + TR))
# invariant form for S -> g S g^T with g^dag h g = h:  <S, S'> = Tr(S^dag h S' h^T)
Kf = np.array([[np.trace(Ea.conj().T @ h @ Eb @ h.T) for Eb in basis] for Ea in basis])
print('Krein form Hermitian:', np.allclose(Kf, Kf.conj().T), '; signature on Sym^2:',
      (np.linalg.eigvalsh(Kf) > 1e-9).sum(), (np.linalg.eigvalsh(Kf) < -1e-9).sum())
Kf = 0.5 * (Kf + Kf.conj().T)
H = C4 + math.sqrt(2) * CL + math.sqrt(3) * CR + 0.013 * Kf
H = 0.5 * (H + H.conj().T)
ev, U = np.linalg.eigh(H)
blocks = {}
for k in range(nB):
    x = U[:, k]
    key = tuple(np.round([np.vdot(x, C4 @ x).real, np.vdot(x, CL @ x).real, np.vdot(x, CR @ x).real, np.vdot(x, Kf @ x).real], 4))
    blocks.setdefault(key, []).append(k)
print('(C2 SU4, C2 SU2a, C2 SU2b, Krein sign): dim')
for key in sorted(blocks):
    print('  ', key, len(blocks[key]))
# subspaces
def sub(c4, cl, cr):
    idx = [k for key, ks in blocks.items() if abs(key[0] - c4) < 1e-3 and abs(key[1] - cl) < 1e-3 and abs(key[2] - cr) < 1e-3 for k in ks]
    return U[:, idx]
UA = np.hstack([sub(4.5, 2, 0), sub(4.5, 0, 2)])
UF = sub(0, 0.75, 0.75); US = sub(4, 0.75, 0.75)
print('dims: A', UA.shape[1], ' F', UF.shape[1], ' S', US.shape[1])
sgn = {nm: np.round(np.diag(Uu.conj().T @ Kf @ Uu).real, 6) for nm, Uu in (('A', UA), ('F', UF), ('S', US))}
print('Krein sign on each orthonormal component: A', set(sgn['A']), ' F', set(sgn['F']), ' S', set(sgn['S']))
print('=> U(8,8)-invariant quadratic Tr(S h S^dag h) restricted = A - F - S (+ sextets); its square has weights (1,-1,-1),')
print('   portals sAF = -1, sAS = -1, sFS = +1.')

print('\n=== Part 3: direction-averaged group-theory quartics as forms in (A, F, S) ===')
gens = {'SU4': [Uu for Uu in R4], 'SU2a': RL, 'SU2b': RR}
def sample(Uu, n):
    z = rng.normal(size=(n, Uu.shape[1])) + 1j * rng.normal(size=(n, Uu.shape[1]))
    z /= np.linalg.norm(z, axis=1, keepdims=True)
    return z @ Uu.T          # n x nB, unit norm vectors in the subspace
def masses(phi, gl):
    # M^2_ab = phi^dag {T_a, T_b} phi  (complex scalars, g = 1)
    Tp = [r @ phi for r in gl]
    M = np.array([[2 * np.vdot(Tp[a], Tp[b]).real for b in range(len(gl))] for a in range(len(gl))])
    return M
def forms(phi, which):
    gl = sum([gens[k] for k in which], [])
    M = masses(phi, gl)
    Dt = [np.vdot(phi, r @ phi).real for r in gl]
    return np.trace(M) ** 2, np.trace(M @ M), sum(d * d for d in Dt)
NS = 300
names = ['A', 'F', 'S']; Us = [UA, UF, US]
for which in (['SU4', 'SU2a', 'SU2b'], ['SU4'], ['SU2a', 'SU2b']):
    K = np.zeros((3, 3, 3))
    Ksd = np.zeros((3, 3, 3))
    samp = [sample(Uu, NS) for Uu in Us]
    diag = []
    for i in range(3):
        vals = np.array([forms(samp[i][n], which) for n in range(NS)])
        K[:, i, i] = vals.mean(0); Ksd[:, i, i] = vals.std(0) / math.sqrt(NS)
    for i, j in itertools.combinations(range(3), 2):
        vals = np.array([forms(samp[i][n] + samp[j][(n + 7) % NS], which) for n in range(NS)])
        for f in range(3):
            # E Q(u_i + u_j) = K_ii + K_jj + 2 K_ij (independent u_i, u_j); use per-sample subtraction for variance reduction
            pass
        vi = np.array([forms(samp[i][n], which) for n in range(NS)])
        vj = np.array([forms(samp[j][(n + 7) % NS], which) for n in range(NS)])
        cross = 0.5 * (vals - vi - vj)
        K[:, i, j] = K[:, j, i] = cross.mean(0)
        Ksd[:, i, j] = Ksd[:, j, i] = cross.std(0) / math.sqrt(NS)
    print('gauge factors:', '+'.join(which))
    for f, fname in enumerate(['(Tr M_V^2)^2', 'Tr M_V^4', 'sum_a (phi^dag T_a phi)^2 (D-term)']):
        k = K[f]
        if k[0, 0] <= 0:
            print('   %-36s K_AA = 0' % fname); continue
        wF = math.sqrt(max(k[1, 1], 0) / k[0, 0]); wS = math.sqrt(max(k[2, 2], 0) / k[0, 0])
        port = lambda i, j: k[i, j] / math.sqrt(k[i, i] * k[j, j]) if k[i, i] > 0 and k[j, j] > 0 else float('nan')
        print('   %-36s K diag (A,F,S) = %s (+-%s); w = sqrt(K_ii/K_AA): w_F %.3f w_S %.3f; portals AF %.3f AS %.3f FS %.3f'
              % (fname, np.round(np.diag(k), 3), np.round(np.diag(Ksd[f]), 3), wF, wS, port(0, 1), port(0, 2), port(1, 2)))
        ev3 = np.linalg.eigvalsh(k)
        print('   %-36s eigenvalues of K: %s (rank one needs two zeros)' % ('', np.round(ev3, 4)))
print('Reference: summed Casimirs 6.5, 1.5, 5.5 -> linear-C2 weights (0.231, 0.846), sqrt-C2 weights (0.480, 0.920).')
print('Tr M_V^4 with unequal couplings, M_ab = g_a g_b phi^dag {T_a,T_b} phi, r = g4^2/g2^2:')
allg = R4 + RL + RR
for r in (0.7, 1.0, 1.4):
    gw = np.array([math.sqrt(r)] * 15 + [1.0] * 6)
    def q4(phi):
        Tp = [x @ phi for x in allg]
        M = np.array([[2 * gw[a] * gw[b] * np.vdot(Tp[a], Tp[b]).real for b in range(21)] for a in range(21)])
        return np.trace(M @ M)
    samp = [sample(Uu, 200) for Uu in Us]
    k = np.zeros((3, 3))
    vi = [np.array([q4(samp[i][n]) for n in range(200)]) for i in range(3)]
    for i in range(3):
        k[i, i] = vi[i].mean()
    for i, j in itertools.combinations(range(3), 2):
        vij = np.array([q4(samp[i][n] + samp[j][(n + 7) % 200]) for n in range(200)])
        k[i, j] = k[j, i] = (0.5 * (vij - vi[i] - np.roll(vi[j], -7))).mean()
    print('   r = %.1f: w_F %.3f w_S %.3f; portals AF %.3f AS %.3f FS %.3f' % (
        r, math.sqrt(k[1, 1] / k[0, 0]), math.sqrt(k[2, 2] / k[0, 0]), k[0, 1] / math.sqrt(k[0, 0] * k[1, 1]),
        k[0, 2] / math.sqrt(k[0, 0] * k[2, 2]), k[1, 2] / math.sqrt(k[1, 1] * k[2, 2])))

print('\n=== Part 4: weight-scan bookkeeping ===')
FLO, FHI, SLO, SHI = 0.45, 0.65, 0.84, 1.20
C2 = {'A': 6.5, 'F': 1.5, 'S': 5.5}
print('band from flags: sqrt(0.2) = %.3f, sqrt(0.42) = %.3f, sqrt(0.7) = %.3f, sqrt(1.43) = %.3f' % tuple(math.sqrt(x) for x in (0.2, 0.42, 0.7, 1.43)))
print('band from margins: sqrt(0.28) = %.3f, sqrt(0.33) = %.3f, sqrt(0.84) = %.3f, sqrt(1.4) = %.3f' % tuple(math.sqrt(x) for x in (0.28, 0.33, 0.84, 1.4)))
print('PS sqrt-Casimir: w_F %.4f w_S %.4f -> pF %.4f pS %.4f (lN = 1); inside margins? pF %s pS %s'
      % (math.sqrt(1.5 / 6.5), math.sqrt(5.5 / 6.5), 1.5 / 6.5, 5.5 / 6.5, 0.28 <= 1.5 / 6.5 <= 0.33, 0.84 <= 5.5 / 6.5 <= 1.4))
print('SO(10) sqrt-Casimir: pF %.3f pS %.3f; inside margins? pF %s' % (4.5 / 12.5, 1.0, 0.28 <= 0.36 <= 0.33))
# SO(10) Casimirs from highest weights
rho = np.array([4, 3, 2, 1, 0])
for nm, lam in (('10', [1, 0, 0, 0, 0]), ('16', [.5] * 5), ('126', [1, 1, 1, 1, 1]), ('120', [1, 1, 1, 0, 0]), ('210', [1, 1, 1, 1, 0])):
    lam = np.array(lam, float)
    print('  SO(10) C2(%s) = %.3f' % (nm, 0.5 * lam @ (lam + 2 * rho)))
# distinct pairs in the author's 76 sets (reconstructed from sq_weights_output.txt values)
import re
pairs = []
txt = open(r'..\sq_weights_output.txt', encoding='utf-8').read().splitlines()
pat = re.compile(r'\s(-?\d+\.\d+)\s+(-?\d+\.\d+|inf)\s+(-?\d+\.\d+|inf)\s+(MISS.*|HIT|NEAR)\s*$')
for line in txt:
    m = pat.search(line)
    if m and not line.startswith('Y1'):
        pairs.append((round(float(m.group(2)), 4), round(float(m.group(3)), 4), m.group(4).split('(')[0]))
print('sets parsed:', len(pairs), ' distinct (w_F, w_S):', len(set((a, b) for a, b, _ in pairs)))
dist = {}
for a, b, g in pairs:
    dist[(a, b)] = g
nh = sum(1 for g in dist.values() if g == 'HIT')
print('distinct HIT pairs:', [k for k, g in dist.items() if g == 'HIT'])
# genuinely 2D, non-degenerate pairs: positive finite, not w_S == 1 forced, not w_F == w_S
gen2d = {k: g for k, g in dist.items() if np.isfinite(k[0]) and np.isfinite(k[1]) and k[0] > 0 and k[1] > 0 and abs(k[1] - 1) > 1e-9 and abs(k[0] - k[1]) > 1e-9}
print('genuinely two-coordinate distinct pairs:', len(gen2d), ' hits among them:', sum(1 for g in gen2d.values() if g == 'HIT'))
for p0, lab in ((0.0062, 'log-uniform'), (0.013, 'pool')):
    n = len(gen2d)
    tail = sum(comb(n, j) * p0 ** j * (1 - p0) ** (n - j) for j in range(1, n + 1))
    print('  P(>= 1 hit in %d 2D sets | %s %.4f) = %.3f' % (n, lab, p0, tail))
