"""ref_cn_vacuum.py -- referee check: unbroken gauge algebra at an explicit physical vacuum, K_F against the Tier O
survivor, under the inner-fluctuation reading (gauge algebra g^0 of the carrier, trace unimodularity).

Vacuum: species-aligned Yukawa block (u_L->u_R: y_u, d_L->d_R: y_d, colour-diagonal; nu_L->nu_R: y_nu, e_L->e_R: y_e,
as [Finite] eq:DF), with its J-image and Hermitian completion, plus the nu_R Majorana line m D_z. Same bimodule
model as ref_cn_bimodule.py (helpers rewritten here, nothing imported).
Run:  python ref_cn_vacuum.py > ref_cn_vacuum_output.txt
"""
import numpy as np

rng = np.random.default_rng(777003)
N = 32
EYE = np.eye(N, dtype=complex)
SECT = ['L', 'R', 'Lb', 'Rb']
SI = {s: i for i, s in enumerate(SECT)}
CONJ = {'L': False, 'R': False, 'Lb': True, 'Rb': True}
WEAK = {'L': 'l', 'Lb': 'l', 'R': 'r', 'Rb': 'r'}


def idx(s, I, a):
    return 8 * SI[s] + 2 * I + a


def sproj(s):
    P = np.zeros((N, N), complex)
    P[8 * SI[s]:8 * SI[s] + 8, 8 * SI[s]:8 * SI[s] + 8] = np.eye(8)
    return P


PS_ = {s: sproj(s) for s in SECT}
Cm = np.zeros((N, N))
for s, t in (('L', 'Lb'), ('Lb', 'L'), ('R', 'Rb'), ('Rb', 'R')):
    for k in range(8):
        Cm[8 * SI[t] + k, 8 * SI[s] + k] = 1
Jop = lambda X: Cm @ np.conj(X) @ Cm.T
Jvec = lambda v: Cm @ np.conj(v)
opp = lambda b: Jop(b.conj().T)
rv = lambda X: np.concatenate([X.real.ravel(), X.imag.ravel()])
mv = lambda v: (v[:N * N] + 1j * v[N * N:]).reshape(N, N)


def embed(s, M):
    X = np.zeros((N, N), complex)
    X[8 * SI[s]:8 * SI[s] + 8, 8 * SI[s]:8 * SI[s] + 8] = M
    return X


def orth(rows):
    A = np.asarray(rows, float)
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    return vt[:int(np.sum(s > 1e-8 * max(1.0, s[0])))]


def nullc(M):
    m, n = M.shape
    u, s, vt = np.linalg.svd(M, full_matrices=(m < n))
    sf = np.zeros(n)
    sf[:len(s)] = s
    return vt[int(np.sum(sf > 1e-8 * max(1.0, sf.max()))):].T


def munits(n):
    o = []
    for j in range(n):
        for k in range(n):
            E = np.zeros((n, n), complex)
            E[j, k] = 1
            o += [E, 1j * E]
    return o


I2, I4 = np.eye(2), np.eye(4)
SU2 = [np.array([[0, 1], [-1, 0]], complex), np.array([[0, 1j], [1j, 0]]), np.array([[1j, 0], [0, -1j]])]
H = [I2.astype(complex)] + SU2


def alg(name):
    if name == 'K_F (Pi_C PAA)':
        B = [embed('L', np.kron(E, I2)) + embed('R', np.kron(E, I2)) for E in munits(4)]
        B += [embed('Lb', np.kron(I4, np.conj(q))) for q in H] + [embed('Rb', np.kron(I4, np.conj(q))) for q in H]
    else:   # survivor Pi_C PPP: M_8(C) on L, M_8(C) on R, one real scalar on Lb + Rb
        B = [embed('L', E) for E in munits(8)] + [embed('R', E) for E in munits(8)] + [PS_['Lb'] + PS_['Rb']]
    return [mv(v) for v in orth([rv(b) for b in B])]


def g0(A):
    U = [mv(v) for v in orth([rv((a - a.conj().T) / 2) for a in A])]
    C = nullc(np.array([[np.trace(x).imag for x in U]]))
    U0 = [sum(C[k, m] * U[k] for k in range(len(U))) for m in range(C.shape[1])]
    return [mv(v) for v in orth([rv(x + Jop(x)) for x in U0])]


def stab(G, D):
    C = nullc(np.array([rv(D @ X - X @ D) for X in G]).T)
    return [sum(C[k, m] * G[k] for k in range(len(G))) for m in range(C.shape[1])]


def derived(G):
    if len(G) < 2:
        return 0
    return orth([rv(G[i] @ G[j] - G[j] @ G[i]) for i in range(len(G)) for j in range(i + 1, len(G))]).shape[0]


def first_order_res(D, A, n=40):
    w = 0.0
    for _ in range(n):
        a = np.tensordot(rng.normal(size=len(A)), np.asarray(A), axes=(0, 0))
        bo = opp(np.tensordot(rng.normal(size=len(A)), np.asarray(A), axes=(0, 0)))
        t = D @ a - a @ D
        w = max(w, float(np.max(np.abs(t @ bo - bo @ t))))
    return w


# vacuum
yu, yd, ynu, ye, mR = 0.9 + 0.1j, 0.03 - 0.02j, 0.4 + 0.3j, 0.2 - 0.05j, 5.0
Y = np.zeros((N, N), complex)
for I in range(3):
    Y[idx('R', I, 0), idx('L', I, 0)] = yu
    Y[idx('R', I, 1), idx('L', I, 1)] = yd
Y[idx('R', 3, 0), idx('L', 3, 0)] = ynu
Y[idx('R', 3, 1), idx('L', 3, 1)] = ye
DY = Y + Y.conj().T
DY = DY + Jop(DY)
z = np.zeros(N, complex)
z[idx('R', 3, 0)] = 1
Dz = np.outer(Jvec(z), z.conj()) + np.outer(z, Jvec(z).conj())
D = DY + mR * Dz
gF = sum((1 if s in ('L', 'Rb') else -1) * PS_[s] for s in SECT)
print(f'vacuum: Hermitian {np.allclose(D, D.conj().T)}, J-real {np.allclose(Jop(D), D)}, gamma_F-odd '
      f'{np.allclose(D @ gF, -gF @ D)}')
for name in ('K_F (Pi_C PAA)', 'survivor (Pi_C PPP)'):
    A = alg(name)
    E = [sum(c * a for c, a in zip(col, A)) for col in nullc(np.array([rv(Dz @ a - a @ Dz) for a in A]).T).T]
    G = g0(A)
    S = stab(G, D)
    Sz = stab(G, Dz)
    print(f'{name}: dim A {len(A)}, dim E {len(E)}; Yukawa block first order for E: residual '
          f'{first_order_res(DY, E):.1e}; dim g^0 {len(G)}')
    print(f'   unbroken at the nu_R line (stab of D_z in g^0): dim {len(Sz)}, derived {derived(Sz)}')
    print(f'   unbroken at the full vacuum (stab of D_Y + m D_z in g^0): dim {len(S)}, derived {derived(S)}')
    # is there an unbroken su(3) acting on the up-type quarks only (u_L, u_R and J-images), trivially on down?
    Xs = []
    for E3 in [np.array(M) for M in (np.diag([1j, -1j, 0]), np.diag([0, 1j, -1j]))]:
        X = np.zeros((N, N), complex)
        for s in ('L', 'R'):
            for I in range(3):
                for Jc in range(3):
                    X[idx(s, I, 0), idx(s, Jc, 0)] = E3[I, Jc]
        Xs.append(X + Jop(X))
    Qs = orth([rv(x) for x in S])
    inS = [bool(np.linalg.norm(rv(x) - Qs.T @ (Qs @ rv(x))) < 1e-8 * np.linalg.norm(rv(x))) for x in Xs]
    print(f'   colour Cartan generators acting on up-type quarks only lie in the unbroken algebra: {inS}')
