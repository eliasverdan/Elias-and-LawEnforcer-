"""ref_psg_rc1.py -- referee check of PSG's "new record observation" on rc1 R6 (ITL sec. 2(b): 1.4529 / 1.2300).

rc1's construction is COPIED (record rule: copy, do not import) from
notes/indefinite_trace_lemma_2026-10-28/working/referee_checks/rc1_independent_construction.py, with the same seed
(777) and the same order of random draws up to the random basis rb of R (R1: U0; R2: three grp() calls; R3: onb_of).
Then R6's two lines are rebuilt exactly (lprod, lent from the eigenvectors of TR3 + 1e-3 T4 in the rb basis) and
sum_a Tr(T_a D T_a D) is evaluated at 1.3 x l l^T (rc1's choice) and at 1.3 x conj(l) conj(l)^T.
For each H: (i) the (6,1,1) fraction s from the PS Casimir on Sym^2 in rc1's basis (my own projector); (ii) the weak
purity p_B of the state that D(H) actually pairs: for H = l l^T, M = sum H_ab |J r_a><r_b| = |J psi><psi| with
psi = sum_a conj(l_a) r_a; p_B = 1/2 + 2 sum_a <psi|T3R_a|psi>^2 (T^R_a = i suR[a], eigenvalues +-1/2);
(iii) the closed form (2 - 6 s)||H||^2 (REPORT PSG C1/PSG-1).
Writes ref_psg_rc1_output.txt.
"""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def log(s=''):
    print(s, flush=True)
    OUT.append(s)


rng = np.random.default_rng(777)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)


def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def rand_unitary(n):
    Zm = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, R = np.linalg.qr(Zm)
    return Q @ np.diag(np.diag(R) / np.abs(np.diag(R)))


# R1 (copied)
JW = []
for k in range(5):
    pre = [Z] * k
    post = [I2] * (4 - k)
    JW.append(kron(*(pre + [X] + post)))
    JW.append(kron(*(pre + [Y] + post)))
U0 = rand_unitary(32)
pos = [U0 @ JW[j] @ U0.conj().T for j in range(4, 10)]
neg = [U0 @ (1j * JW[j]) @ U0.conj().T for j in range(0, 4)]
G = pos + neg
N = 32
Id = np.eye(N)
chi_p = 1j * G[0] @ G[1] @ G[2] @ G[3] @ G[4] @ G[5]
chi_m = G[6] @ G[7] @ G[8] @ G[9]
rows = [np.kron(np.conj(Ga).T, Id) - np.kron(Id, Ga) for Ga in G]
gram = sum(r.conj().T @ r for r in rows)
ev, evec = np.linalg.eigh(gram)
C = evec[:, 0].reshape(N, N, order='F')
C = C / np.sqrt(np.real(np.trace(C.conj().T @ C)) / N)


def Jv(v):
    return C @ np.conj(v)


# R2 (copied: generators and the three random group elements, for the draw order)
P = {'L': (Id + chi_p) @ (Id + chi_m) / 4, 'R': (Id + chi_p) @ (Id - chi_m) / 4,
     'Lb': (Id - chi_p) @ (Id + chi_m) / 4, 'Rb': (Id - chi_p) @ (Id - chi_m) / 4}
so6 = [0.5 * G[a] @ G[b] for a in range(6) for b in range(a + 1, 6)]
so4 = [0.5 * G[a] @ G[b] for a in range(6, 10) for b in range(a + 1, 10)]
PLw, PRw = (Id + chi_m) / 2, (Id - chi_m) / 2
suL = [0.5 * G[6] @ G[b] @ PLw for b in range(7, 10)]
suR = [0.5 * G[6] @ G[b] @ PRw for b in range(7, 10)]
PS = so6 + suL + suR


def grp():
    T = sum(rng.normal() * t for t in so6 + so4)
    w, V = np.linalg.eig(T)
    return V @ np.diag(np.exp(w)) @ np.linalg.inv(V)


gs = [grp() for _ in range(3)]


# R3 (copied)
def onb_of(Pm, n):
    Zm = rng.normal(size=(N, n)) + 1j * rng.normal(size=(N, n))
    Q, _ = np.linalg.qr(Pm @ Zm)
    return [Q[:, i] for i in range(n)]


rb = onb_of(P['R'], 8)


def Dmaj(H):
    M = sum(H[a, b] * np.outer(Jv(rb[a]), rb[b].conj()) for a in range(8) for b in range(8))
    return M + M.conj().T


Rmat = np.array(rb).T
# R6 lines (copied)
TR3 = Rmat.conj().T @ (1j * suR[0]) @ Rmat
T4 = Rmat.conj().T @ (1j * so6[0] + 0.37j * so6[14] + 0.11j * so6[9]) @ Rmat
Mmix = TR3 + 1e-3 * T4
w_, V_ = np.linalg.eigh(Mmix)
lprod = V_[:, 0]
lent = (V_[:, 0] + V_[:, 7]) / np.sqrt(2)


def casimir_fun(Hm):
    D = Dmaj(Hm)
    return float(np.real(sum(np.trace(t @ D @ t @ D) for t in PS)))


# my own (6,1,1) projector: PS Casimir on Sym^2 in rc1's basis, action H -> w H + H w^T, w = conj(R^dag t R)
wgen = [np.conj(Rmat.conj().T @ t @ Rmat) for t in so6 + suR]
SB = []
for i in range(8):
    for j in range(i, 8):
        Mm = np.zeros((8, 8), complex)
        if i == j:
            Mm[i, i] = 1
        else:
            Mm[i, j] = Mm[j, i] = 1 / np.sqrt(2)
        SB.append(Mm)
SB = np.array(SB)
rho = []
for wg in wgen:
    Rr = np.zeros((36, 36), complex)
    for l in range(36):
        img = wg @ SB[l] + SB[l] @ wg.T
        Rr[:, l] = np.einsum('kij,ij->k', SB.conj(), img)
    rho.append(Rr)
Cas = -sum(r @ r for r in rho)
Cas = 0.5 * (Cas + Cas.conj().T)
ce_, cv_ = np.linalg.eigh(Cas)
vals = np.unique(np.round(ce_, 8))
log(f'PS Casimir on Sym^2(R) in rc1 normalisation: eigenvalues {vals} with multiplicities '
    f'{[int(np.sum(np.abs(ce_ - v) < 1e-6)) for v in vals]}')
low = vals[0]
P6 = cv_[:, np.abs(ce_ - low) < 1e-6]
assert P6.shape[1] == 6, 'expected the 6-dim sextet as the lower Casimir eigenspace'


def sext(H):
    x = np.einsum('kij,ij->k', SB.conj(), H)
    return float(np.linalg.norm(P6.conj().T @ x) ** 2 / np.linalg.norm(x) ** 2)


T3 = [Rmat.conj().T @ (1j * t) @ Rmat for t in suR]       # Hermitian su(2)_R on R in the rb basis, eigenvalues +-1/2
log(f'check: eigenvalues of T^R_1 on R: {np.round(np.linalg.eigvalsh(T3[0]), 6)}')


def pB(coef):
    v = coef / np.linalg.norm(coef)
    return 0.5 + 2 * sum(np.real(np.vdot(v, t @ v)) ** 2 for t in T3)


log('')
log('line          H              sum_a Tr(TDTD)   (6,1,1) frac s   (2-6s)|H|^2   p_B(v = sum l_a r_a)   p_B(paired psi)')
res = {}
for nm, l in (('product', lprod), ('entangled', lent)):
    for hv, H in (('l l^T', 1.3 * np.outer(l, l)), ('conj(l)conj(l)^T', 1.3 * np.outer(np.conj(l), np.conj(l)))):
        q1 = casimir_fun(H)
        s = sext(H)
        cf = (2 - 6 * s) * np.linalg.norm(H) ** 2
        # paired state: D(H) = |J psi><psi| + h.c., psi = sum_a conj(h_a) r_a for H = h h^T
        h = l if hv == 'l l^T' else np.conj(l)
        psi_coef = np.conj(h)
        # check the pairing claim directly: M psi' = 0 for psi' orthogonal to psi
        D = Dmaj(H)
        psi = Rmat @ (psi_coef / np.linalg.norm(psi_coef))
        Mblock = sum(H[a, b] * np.outer(Jv(rb[a]), rb[b].conj()) for a in range(8) for b in range(8))
        pair_ok = np.linalg.norm(Mblock - 1.3 * np.outer(Jv(psi), psi.conj())) < 1e-10 * np.linalg.norm(Mblock)
        res[(nm, hv)] = q1
        log(f'{nm:10s}  {hv:17s}  {q1:12.4f}     {s:.4f}         {cf:9.4f}       {pB(l):.4f}               '
            f'{pB(psi_coef):.4f}   (M = 1.3 |J psi><psi|: {pair_ok})')
log('')
log(f'rc1 R6 recorded: product line 1.4529, entangled line 1.2300 -> reproduced: '
    f'{abs(res[("product", "l l^T")] - 1.4529) < 5e-5 and abs(res[("entangled", "l l^T")] - 1.2300) < 5e-5}')
with open(os.path.join(HERE, 'ref_psg_rc1_output.txt'), 'w') as fh:
    fh.write('\n'.join(OUT) + '\n')
