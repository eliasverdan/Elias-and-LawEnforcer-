"""quotient_group.py -- exploratory (27 Sep 2026, KK repair, lens: free quotients).

1. W_B = diag(w,w,w,1) in SU(4) acting on the real 6 = Lambda^2 C^4: eigenvalues, freeness on S^5, freeness of the
   Z6 = <antipode> x <W_B> on S^5 x S^3, centraliser dimension in so(6)+so(4).
2. Spinor lifts of the Z6 generator on the 32 of Cl(10) (constant spinors = Killing spinors of S^5 x S^3), all
   spin^c characters c with (c omega W)^6 = 1: invariant subspace and its PS / SM content.
3. The regular-representation (three-character) family and its Yukawa/Majorana pairings.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, itertools
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.linalg import expm, null_space

w = np.exp(2j * np.pi / 3)
np.set_printoptions(precision=4, suppress=True, linewidth=150)
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)

# ---------------------------------------------------------------- 1. W_B on Lambda^2 C^4 (the 6)
WB4 = np.diag([w, w, w, 1.0])
pairs = list(itertools.combinations(range(4), 2))
L2 = np.zeros((6, 6), complex)
for a, (i, j) in enumerate(pairs):
    # W e_i ^ e_j = W_ii W_jj e_i ^ e_j (diagonal)
    L2[a, a] = WB4[i, i] * WB4[j, j]
ev = np.linalg.eigvals(L2)
say('W_B eigenvalues on Lambda^2 C^4 (the 6):', np.round(ev, 6))
say('  any eigenvalue 1 on the 6?', bool(np.any(np.abs(ev - 1) < 1e-12)), '-> free on S^5 iff False')
# real 6x6 rotation: R^6 = C^3 with scalar multiplication by w (the pairs (i,4) span a C^3 on which W acts as w)
def rot(theta):
    R = np.eye(6)
    for k in range(3):
        c, s = np.cos(theta), np.sin(theta)
        R[2*k:2*k+2, 2*k:2*k+2] = [[c, -s], [s, c]]
    return R
R = rot(2 * np.pi / 3)
say('R_W real rotation eigenvalues:', np.round(np.linalg.eigvals(R), 6))
# Z6 elements on R^6 + R^4
fixed = []
for k in range(1, 6):
    A6 = ((-1) ** k) * np.linalg.matrix_power(R, k)
    A4 = ((-1) ** k) * np.eye(4)
    f6 = np.linalg.matrix_rank(A6 - np.eye(6), tol=1e-10) < 6
    f4 = np.linalg.matrix_rank(A4 - np.eye(4), tol=1e-10) < 4
    fixed.append((k, f6, f4))
    say('  g^%d: fixed vector on R^6: %s, on R^4: %s -> fixed point on S^5xS^3: %s' % (k, f6, f4, f6 and f4))
say('Z6 action free on S^5 x S^3:', not any(a and b for _, a, b in fixed))
say('Z3 alone free on S^5 (lens space L(3;1,1,1)); generator of Z6 acts on C^3 by -w = exp(5 pi i/3): L(6;1,1,1) x_Z2 S^3')

# centraliser in so(6)
def so_basis(n):
    B = []
    for i in range(n):
        for j in range(i + 1, n):
            E = np.zeros((n, n)); E[i, j] = 1; E[j, i] = -1; B.append(E)
    return B
B6 = so_basis(6)
M = np.array([(R @ E - E @ R).ravel() for E in B6]).T
dimC6 = 15 - np.linalg.matrix_rank(M, tol=1e-10)
say('dim centraliser of R_W in so(6) =', dimC6, '(u(3) = su(3)+u(1): 9); plus so(4) = 6 -> total', dimC6 + 6)

# ---------------------------------------------------------------- 2. spinors: Cl(10)
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0 + 0j, -1]); I2 = np.eye(2)
def kron(*ms):
    r = np.array([[1.0 + 0j]])
    for m in ms: r = np.kron(r, m)
    return r
G = []
for k in range(5):
    pre = [sz] * k; post = [I2] * (4 - k)
    G.append(kron(*pre, sx, *post)); G.append(kron(*pre, sy, *post))
for a in range(10):
    for b in range(10):
        ac = G[a] @ G[b] + G[b] @ G[a]
        assert np.allclose(ac, 2 * np.eye(32) * (a == b))
omega = np.eye(32, dtype=complex)
for g in G: omega = omega @ g
G6 = G[0] @ G[1] @ G[2] @ G[3] @ G[4] @ G[5]
G4 = G[6] @ G[7] @ G[8] @ G[9]
say('omega^2 = -1:', np.allclose(omega @ omega, -np.eye(32)), '; omega = G6 G4:', np.allclose(omega, G6 @ G4))
J = 0.5 * (G[0] @ G[1] + G[2] @ G[3] + G[4] @ G[5])      # spinor image of the complex structure of C^3 (U(1) of U(3))
Lft = expm((2 * np.pi / 3) * J)                           # a lift of R_W
# check it implements R_W on vectors: L G_a L^-1 = sum_b R_ba G_b (up to R vs R^-1 convention)
Li = np.linalg.inv(Lft)
def implements(Lm, Rm):
    return all(np.allclose(Lm @ G[a] @ np.linalg.inv(Lm), sum(Rm[b, a] * G[b] for b in range(6))) for a in range(6))
say('lift implements R_W or R_W^-1:', implements(Lft, R), implements(Lft, R.T))
for sgn, name in ((1, 'L'), (-1, '-L')):
    Lm = sgn * Lft
    order = next(k for k in range(1, 13) if np.allclose(np.linalg.matrix_power(Lm, k), np.eye(32)))
    say('  order of lift %s on spinors: %d' % (name, order))
W = Lft if np.allclose(np.linalg.matrix_power(Lft, 3), np.eye(32)) else -Lft
say('order-3 lift chosen (= W_B on spinors); commutes with omega, G6, G4:',
    np.allclose(W @ omega, omega @ W), np.allclose(W @ G6, G6 @ W), np.allclose(W @ G4, G4 @ W))
# B-L from J: on the 4 (G6 = +i), lepton = the J-eigenvalue with |.| = 3/2
P4 = (np.eye(32) - 1j * G6) / 2          # projector onto G6 = +i
evJ = np.linalg.eigvals(P4 @ J @ P4)
say('J eigenvalues on the G6=+i space (x2 for G4, x...):', sorted(set(np.round(evJ.imag, 6))))
# Define B-L = (2i/3) J * s with s chosen so the lepton of the 4 (G6 = +i) has B-L = -1
Jlep = [e for e in np.linalg.eigvals(P4 @ J @ P4) if abs(abs(e) - 1.5) < 1e-9][0]
s = -1.0 / ((2j / 3) * Jlep)
BL = (2j / 3) * J * s.real
say('B-L on the 4 sector eigenvalues:', sorted(set(np.round(np.linalg.eigvals(P4 @ BL @ P4).real, 6))))
WBL = expm(2j * np.pi * BL)
say('exp(2 pi i (B-L)) equals the order-3 lift W:', np.allclose(WBL, W), '; equals W^-1:', np.allclose(WBL, np.linalg.inv(W)))
Wn = WBL  # use W_B := exp(2 pi i (B-L)) as the canonical order-3 lift

# joint labels
def labels(v):
    v = v / np.linalg.norm(v)
    g6 = np.vdot(v, G6 @ v); g4 = np.vdot(v, G4 @ v); bl = np.vdot(v, BL @ v)
    return np.round(g6, 6), np.round(g4.real, 6), np.round(bl.real, 6)

def content(V):
    """decompose a subspace (columns) by (G6, G4, B-L); simultaneous diagonalisation via a generic combination."""
    if V.shape[1] == 0: return {}
    Pv = V @ V.conj().T
    Hm = Pv @ (0.37 * (-1j) * G6 + 0.21 * G4 + 0.113 * BL) @ Pv
    e, U = np.linalg.eigh((Hm + Hm.conj().T) / 2)
    res = {}
    for k in range(len(e)):
        if abs(e[k]) < 1e-9 and np.linalg.norm(Pv @ U[:, k]) < 0.5: continue
        u = U[:, k]
        if np.linalg.norm(Pv @ u) < 0.99: continue
        key = labels(u)
        key = ('4' if abs(key[0] - 1j) < 1e-6 else '4b', '(2,1)' if key[1] > 0 else '(1,2)', key[2])
        res[key] = res.get(key, 0) + 1
    return res

def smname(key, mult):
    s4, s2, bl = key
    colour = 3 if abs(abs(bl) - 1 / 3) < 1e-6 else 1
    table = {('4', '(2,1)', 1/3): 'Q', ('4', '(2,1)', -1.0): 'L', ('4b', '(1,2)', -1/3): 'q^c=(u^c,d^c)',
             ('4b', '(1,2)', 1.0): 'l^c=(e^c,nu^c)', ('4', '(1,2)', 1/3): 'Q\'(mirror,R)', ('4', '(1,2)', -1.0): 'L\'(mirror,R)',
             ('4b', '(2,1)', -1/3): 'q^c\'(mirror,L)', ('4b', '(2,1)', 1.0): 'l^c\'(mirror,L)'}
    nm = [v for k, v in table.items() if k[0] == s4 and k[1] == s2 and abs(k[2] - bl) < 1e-6]
    return '%s %s B-L=%+.3f: %d states  [%s]' % (s4, s2, bl, mult, nm[0] if nm else '?')

fam = null_space(omega - 1j * np.eye(32))
say('family (omega=+i) content:')
for k, m in sorted(content(fam).items(), key=str): say('   ', smname(k, m))

say('\nAll spin^c lifts of the Z6 generator: U = c * omega * W_B, with U^6 = 1 <=> c^6 = -1:')
lifts = []
for m in range(6):
    c = np.exp(1j * np.pi * (2 * m + 1) / 6)
    U = c * omega @ Wn
    assert np.allclose(np.linalg.matrix_power(U, 6), np.eye(32))
    V = null_space(U - np.eye(32))
    cont = content(V)
    lifts.append((m, c, V.shape[1], cont))
    say('  c = exp(i pi %d/6) (i c = %s): invariant dim %d' % (2 * m + 1, np.round(1j * c, 4), V.shape[1]))
    for k, mm in sorted(cont.items(), key=str): say('      ', smname(k, mm))
say('No lift keeps a complete family: max invariant dim among family-type lifts =',
    max(l[2] for l in lifts), '(16 needed)')

# regular-representation family: S (x) C[Z3] with Z3 acting on the flavour index by diag(1, w, w^2)
Ufam = None
tot = {}
for m in range(6):
    c = np.exp(1j * np.pi * (2 * m + 1) / 6)
    if abs((1j * c) ** 3 - 1) < 1e-9:   # family-type (omega = +i) lifts
        for k, mm in lifts[m][3].items(): tot[k] = tot.get(k, 0) + mm
say('\nRegular-representation (character-compensated) family = sum of the three omega=+i lifts:')
for k, m in sorted(tot.items(), key=str): say('   ', smname(k, m))
say('   total states:', sum(tot.values()), '(one complete 16)')

# which character each SM multiplet carries (W_B eigenvalue on it, family sector)
say('\nW_B eigenvalue (flavour character needed) per family multiplet: Q -> w, L -> 1, q^c -> w^2, l^c -> 1')
for nm, key in (('Q', ('4', 1/3)), ('L', ('4', -1.0)), ('q^c', ('4b', -1/3)), ('l^c', ('4b', 1.0))):
    ph = np.exp(2j * np.pi * key[1])
    k = int(round((np.angle(ph) / (2 * np.pi / 3)))) % 3
    say('   %-4s W_B = w^%d' % (nm, k))
say('Yukawa pairings (total W_B phase must be 1 for an untwisted scalar):  Q q^c: w*w^2 = 1 (bidoublet OK);  L l^c: 1 (OK);')
say('   Q Q: w^2 (couples only to a w-twisted scalar: colour-triplet channel absent for untwisted Phi);  q^c q^c: w (idem);')
say('   l^c l^c (nu^c nu^c): 1 -> couples to the untwisted C3 (1,1,3)_{B-L=2};  q^c q^c Majorana leg (u^c u^c): needs a w-twisted C3.')

open(str(_REPO / "code/studies/kk_repair_2026-09-27/working/quotient_group_output.txt"),
     'w', encoding='utf-8').write('\n'.join(out) + '\n')
