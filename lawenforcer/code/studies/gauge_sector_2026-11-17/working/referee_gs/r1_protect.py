"""Referee check of NOTE section 2 and 4.3 (first criterion). Own construction of the 16:
left-handed 16 = (4,2,1) + (4bar,1,2) built by tensor products (no Clifford algebra).
Counts symmetric invariant bilinear forms (Majorana mass terms).
Run: py -3.11 r1_protect.py > r1_protect_output.txt
"""
import itertools
from fractions import Fraction
import numpy as np

def E(i, j, n=4):
    M = np.zeros((n, n), complex); M[i, j] = 1; return M

def su(n_idx):
    """anti-Hermitian basis of su(k) acting on the listed indices of C^4"""
    g = []
    for i, j in itertools.combinations(n_idx, 2):
        g.append(E(i, j) - E(j, i)); g.append(1j * (E(i, j) + E(j, i)))
    for i, j in zip(n_idx[:-1], n_idx[1:]):
        g.append(1j * (E(i, i) - E(j, j)))
    return g

I2 = np.eye(2); I4 = np.eye(4); Z8 = np.zeros((8, 8), complex)
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]

def blk(A, B):
    M = np.zeros((16, 16), complex); M[:8, :8] = A; M[8:, 8:] = B; return M

def col(X):                       # X in su(4) (anti-Hermitian) on 4 x 2  +  4bar x 2
    return blk(np.kron(X, I2), np.kron(X.conj(), I2))

su4 = [col(X) for X in su([0, 1, 2, 3])]
su3 = [col(X) for X in su([0, 1, 2])]
BL = col(1j * np.diag([1 / 3, 1 / 3, 1 / 3, -1]))            # i (B-L)
su2L = [blk(np.kron(I4, 0.5j * s), Z8) for s in sig]
su2R = [blk(Z8, np.kron(I4, 0.5j * s)) for s in sig]
T3L, T3R = su2L[2], su2R[2]                                   # i T3

basis = []
for i in range(16):
    for j in range(i, 16):
        B = np.zeros((16, 16), complex); B[i, j] = B[j, i] = 1; basis.append(B)
Bst = np.array(basis)

def inv(gens):
    if not gens:
        return 136
    rows = [(np.einsum('ba,nbc->nac', X, Bst) + np.einsum('nab,bc->nac', Bst, X)).reshape(136, -1).T for X in gens]
    s = np.linalg.svd(np.vstack(rows), compute_uv=False)
    return int((s < 1e-9).sum()) + max(0, 136 - len(s))

print("charges check: i*BL eigen:", sorted(np.round(np.diag(BL).imag, 3).tolist()))
print("               i*T3R eigen:", sorted(np.round(np.diag(T3R).imag, 3).tolist()))
print("\nTable of section 2")
rows = [
 ("nothing", []),
 ("su(2)+su(2) alone", su2L + su2R),
 ("su(4) alone", su4),
 ("su(4)+su(2)_L", su4 + su2L),
 ("su(4)+su(2)_R", su4 + su2R),
 ("su(3)+su(2)+su(2)", su3 + su2L + su2R),
 ("su(3)+su(2)+su(2)+u(1)_BL", su3 + su2L + su2R + [BL]),
 ("Pati-Salam", su4 + su2L + su2R),
 ("su(3)+su(2)_L (no u(1))", su3 + su2L),
 ("su(3)+su(2)_L+u(1)_Y, Y=T3R+(B-L)/2", su3 + su2L + [T3R + 0.5 * BL]),
 ("su(3)+su(2)_L+u(1), T3R-(B-L)/2", su3 + su2L + [T3R - 0.5 * BL]),
 ("su(3)+su(2)_L+u(1)_T3R  (b=0)", su3 + su2L + [T3R]),
 ("su(3)+su(2)_L+u(1)_BL   (a=0)", su3 + su2L + [BL]),
 ("su(3)+su(2)_L+u(1)_T3R+u(1)_BL", su3 + su2L + [T3R, BL]),
]
for n, g in rows:
    print(f"  {n:45s} {inv(g)}")

print("\nSmaller algebras that already forbid every mass term (the note says su(4)+su(2) or LR is needed)")
rng = np.random.default_rng(1)
tor = [col(1j * np.diag([1, -1, 0, 0])), col(1j * np.diag([0, 1, -1, 0])), BL, T3L, T3R]
small = [
 ("u(1)_BL alone", [BL]),
 ("u(1)_T3R alone", [T3R]),
 ("u(1)_T3L alone", [T3L]),
 ("u(1)_Y alone", [T3R + 0.5 * BL]),
 ("u(1): T3L + T3R + 3(B-L)/2 ... (generic-looking integer)", [T3L + T3R + 1.5 * BL]),
 ("u(1): 2 T3L + T3R + BL", [2 * T3L + T3R + BL]),
 ("one random u(1) in the torus of K", [sum(c * t for c, t in zip(rng.normal(size=5), tor))]),
 ("u(1)_BL + u(1)_T3R", [BL, T3R]),
 ("su(2)_L + u(1)_BL", su2L + [BL]),
 ("su(2)_L + u(1)_T3R", su2L + [T3R]),
 ("su(3) + u(1)_BL", su3 + [BL]),
 ("su(3) alone", su3),
 ("su(2)_L alone", su2L),
 ("su(4)+u(1)_T3R", su4 + [T3R]),
 ("su(4)+u(1)_T3L", su4 + [T3L]),
 ("su(2)_L+su(2)_R+u(1)_BL", su2L + su2R + [BL]),
 ("su(2)_L+u(1)_Y", su2L + [T3R + 0.5 * BL]),
 ("su(3)+u(1)_Y", su3 + [T3R + 0.5 * BL]),
]
for n, g in small:
    print(f"  {n:58s} {inv(g)}")

print("\nScan su(3)+su(2)_L+u(1), charge a*T3R + b*(B-L), all reduced b/a with |b|,|a| <= 12 (a >= 0)")
hits = {}
tot = 0
for a in range(0, 13):
    for b in range(-12, 13):
        if (a, b) == (0, 0) or np.gcd(a, abs(b)) != 1:
            continue
        if a == 0 and b < 0:
            continue
        tot += 1
        n = inv(su3 + su2L + [a * T3R + b * BL])
        if n:
            hits[(a, b)] = n
print(f"  directions scanned: {tot};  with at least one mass term: {hits}")

print("\nSame with su(2)_R in place of su(2)_L and T3L in place of T3R")
hits = {}
for a in range(0, 13):
    for b in range(-12, 13):
        if (a, b) == (0, 0) or np.gcd(a, abs(b)) != 1 or (a == 0 and b < 0):
            continue
        n = inv(su3 + su2R + [a * T3L + b * BL])
        if n:
            hits[(a, b)] = n
print(f"  with at least one mass term: {hits}")
