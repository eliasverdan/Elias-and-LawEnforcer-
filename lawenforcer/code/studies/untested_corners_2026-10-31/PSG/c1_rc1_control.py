"""c1_rc1_control.py -- Test PSG control C1 (31 Oct 2026).

Copies rc1_independent_construction.py (ITL referee check rc1) verbatim for R1-R3 and the R6 control, with the same
seed (777) and the same order of random draws up to the random basis rb of R (U0, three grp() calls, rb), so that
sum_a Tr(T_a D T_a D) at 1.3 x 'product line' and 1.3 x 'entangled line' reproduces 1.4529 / 1.2300.
Then a diagnostic (new): which states the two lines pair.  For H = l l^T, D(H) = J|lbar><lbar| + h.c. with
|lbar> = sum_a conj(l_a) r_a, so the line l is the Majorana pairing of |lbar>, not of |l>.  We measure the weak
purity of |l> and |lbar>, the (6,1,1) fraction s of H, and evaluate the same functional on the pairings of the true
product state and of a maximally entangled state.  Normalisations: rc1's so(6) generators (1/2)G_aG_b have
T(4) = 1, its su(2) generators have T(2) = 1/2; ours (standard) have T = 1/2 for every factor, so
Q1_std = (1/2) Q1_rc1[su(4) part] + Q1_rc1[su(2)_R part] (+ su(2)_L, which gives 0 at phi = 0).
Run:  python c1_rc1_control.py   (writes c1_output.txt)
"""
import numpy as np, sys, io

buf = io.StringIO()
def say(s=''):
    print(s); buf.write(s + '\n')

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

def mx(a):
    return float(np.max(np.abs(a)))

def rand_unitary(n):
    Zm = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, R = np.linalg.qr(Zm)
    return Q @ np.diag(np.diag(R) / np.abs(np.diag(R)))

# ---------------- R1 (verbatim)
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
gF = chi_p @ chi_m
rows = [np.kron(np.conj(Ga).T, Id) - np.kron(Id, Ga) for Ga in G]
gram = sum(r.conj().T @ r for r in rows)
ev, evec = np.linalg.eigh(gram)
C = evec[:, 0].reshape(N, N, order='F')
C = C / np.sqrt(np.real(np.trace(C.conj().T @ C)) / N)

def Jv(v):
    return C @ np.conj(v)

# ---------------- R2 (verbatim, including the three grp() draws)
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

gs = [grp() for _ in range(3)]          # consumed only to keep rc1's random stream

# ---------------- R3 (verbatim)
def onb_of(Pm, n):
    Zm = rng.normal(size=(N, n)) + 1j * rng.normal(size=(N, n))
    Q, _ = np.linalg.qr(Pm @ Zm)
    return [Q[:, i] for i in range(n)]

rb = onb_of(P['R'], 8)

def Dmaj(H):
    M = sum(H[a, b] * np.outer(Jv(rb[a]), rb[b].conj()) for a in range(8) for b in range(8))
    return M + M.conj().T

Rmat = np.array(rb).T

# ---------------- R6 control (verbatim)
TR3 = Rmat.conj().T @ (1j * suR[0]) @ Rmat
T4 = Rmat.conj().T @ (1j * so6[0] + 0.37j * so6[14] + 0.11j * so6[9]) @ Rmat
Mmix = TR3 + 1e-3 * T4
w_, V_ = np.linalg.eigh(Mmix)
lprod = V_[:, 0]
lent = (V_[:, 0] + V_[:, 7]) / np.sqrt(2)

def Hline(l):
    return np.outer(l, l)

def casimir_fun(Hm, gens=PS):
    D = Dmaj(Hm)
    return float(np.real(sum(np.trace(t @ D @ t @ D) for t in gens)))

cp, ce = casimir_fun(1.3 * Hline(lprod)), casimir_fun(1.3 * Hline(lent))
okC1 = abs(cp - 1.4529) < 5e-5 and abs(ce - 1.2300) < 5e-5
say('C1  rc1 R6 control, copied construction (seed 777, same draw order up to rb)')
say(f'    sum_a Tr(T_a D T_a D): product line {cp:.4f}, entangled line {ce:.4f}   (record: 1.4529, 1.2300)'
    f'  -> {"PASS" if okC1 else "FAIL"}')

# ---------------- diagnostic: the PS action on H in rc1's module, and what the lines are
# check [T, D(H)] = D(conj(t) H + H conj(t)^T), t = Rmat^dag T Rmat  (rc1 R4: W = conj(g|_R))
Hr = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)); Hr = (Hr + Hr.T) / 2
dev = 0.0
for T in so6 + suR:
    t = Rmat.conj().T @ T @ Rmat
    dev = max(dev, mx(T @ Dmaj(Hr) - Dmaj(Hr) @ T - Dmaj(np.conj(t) @ Hr + Hr @ np.conj(t).T)))
say(f'    action check [T, D(H)] = D(conj(t) H + H conj(t)^T): max dev {dev:.1e}')
std = [t / np.sqrt(2) for t in so6] + list(suR)        # standard normalisation T = 1/2 for su(4) and su(2)_R
tR = [np.conj(Rmat.conj().T @ T @ Rmat) for T in std]  # generators acting on H's index

def cas(Hm):    # sum_a ||delta_a H||^2 / ||H||^2 with standard generators
    return sum(np.linalg.norm(t @ Hm + Hm @ t.T) ** 2 for t in tR) / np.linalg.norm(Hm) ** 2

def sextet_fraction(Hm):   # Casimir 6.5 on (10,1,3), 2.5 on (6,1,1)
    return (6.5 - cas(Hm)) / 4.0

# weak purity of a state psi in R (coefficients in rb): Bloch vector of the su(2)_R generators
sig = [2j * (Rmat.conj().T @ T @ Rmat) for T in suR]   # Hermitian, eigenvalues +-1 on R

def weak_purity(psi):
    psi = psi / np.linalg.norm(psi)
    n = np.array([np.real(psi.conj() @ s @ psi) for s in sig])
    return (1 + n @ n) / 2

# product structure check of the su(2)_R Bloch operators: they must satisfy the Pauli algebra on R
pauli_dev = mx(sig[0] @ sig[1] - 1j * sig[2]) if mx(sig[0] @ sig[1] - 1j * sig[2]) < 1e-9 else mx(sig[0] @ sig[1] + 1j * sig[2])
say(f'    su(2)_R Bloch operators obey the Pauli algebra on R: dev {pauli_dev:.1e}')
for nm, l in (('product line', lprod), ('entangled line', lent)):
    say(f'    {nm:15s}: weak purity of |l> {weak_purity(l):.4f}, of |lbar> (the state the line pairs) '
        f'{weak_purity(np.conj(l)):.4f}; (6,1,1) fraction of H = l l^T: {sextet_fraction(Hline(l)):.4f}')
# the lines that pair the intended states: H = conj(l) conj(l)^T
cp2, ce2 = casimir_fun(1.3 * Hline(np.conj(lprod))), casimir_fun(1.3 * Hline(np.conj(lent)))
s_p2, s_e2 = sextet_fraction(Hline(np.conj(lprod))), sextet_fraction(Hline(np.conj(lent)))
say(f'    pairing the intended states (H = conj(l) conj(l)^T): product {cp2:.4f} (s = {s_p2:.4f}), '
    f'entangled {ce2:.4f} (s = {s_e2:.4f})')
# closed form in rc1's normalisation: Q1_rc1 = (2 - 6 s) ||H||^2  (PSG-1: c10 = 2, c6 = -4 in rc1 normalisation)
H2 = 1.3 ** 2
pred = lambda s: (2 - 6 * s) * H2
s_p, s_e = sextet_fraction(Hline(lprod)), sextet_fraction(Hline(lent))
say(f'    closed form Q1_rc1 = (2 - 6 s)||H||^2: record lines {pred(s_p):.4f}, {pred(s_e):.4f}; intended lines '
    f'{pred(s_p2):.4f}, {pred(s_e2):.4f}')
# conversion to the standard normalisation
q_su4 = lambda Hm: casimir_fun(Hm, so6)
q_su2R = lambda Hm: casimir_fun(Hm, suR)
q_su2L = lambda Hm: casimir_fun(Hm, suL)
for nm, Hm in (('record product line', 1.3 * Hline(lprod)), ('record entangled line', 1.3 * Hline(lent)),
               ('intended product', 1.3 * Hline(np.conj(lprod))), ('intended entangled', 1.3 * Hline(np.conj(lent)))):
    a, b, c = q_su4(Hm), q_su2R(Hm), q_su2L(Hm)
    s = sextet_fraction(Hm)
    say(f'    {nm:22s}: rc1 parts su(4) {a:+.4f} su(2)_R {b:+.4f} su(2)_L {c:+.1e}; standard Q1 = {a/2 + b:+.4f}'
        f'  (closed form (1.25 - 4 s)||H||^2 = {(1.25 - 4 * s) * H2:+.4f})')
ok_diag = (abs(weak_purity(lprod) - 1) < 1e-9 and abs(s_p2) < 1e-9 and abs(s_e2 - 0.25) < 1e-9
           and abs(pred(s_p) - cp) < 1e-9 and abs(pred(s_e) - ce) < 1e-9)
say(f'    diagnostic consistent: {ok_diag}')
say('    Reading: the record lines are product / maximally entangled as coefficient vectors |l>, but H = l l^T pairs')
say('    |lbar>, which in rc1\'s random basis is neither; their (6,1,1) fractions are generic.  The control value')
say('    stands (it only shows the functional is not U(8)-invariant); the labels do not.')
open(__file__.replace('c1_rc1_control.py', 'c1_output.txt'), 'w').write(buf.getvalue())
