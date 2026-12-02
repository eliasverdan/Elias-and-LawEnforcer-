"""Referee K1, claim (c): representations and anomalies.  Run: py -3.11 ref_c.py > out_c.txt
EXPECTATIONS (written before the first run)
 c1 Spin(13) spinor 64 by weights (+-1/2)^6, so(3) = last Cartan, so(10) = first five: (2,16)+(2,16bar).
 c2 Spin(7) x Spin(6): (8,4) -> su(2)_grav x SU(2)_L x SU(2)_R x SU(4): (2;2,1;4)+(2;1,2;4).  Left-handed Weyl
    content (4,2,1)+(4,1,2): sum of Q^3, Q = diag(1,1,1,-3): 4*(-24) = -96.  The 16: 0.
 c3 Self-conjugacy: groups with only self-conjugate representations (all but SU(n>=3), Spin(4k+2), E6) give
    R = R-bar for any embedding (hand argument; not computed).
 c4 COUNTEREXAMPLE SEARCH outside the note's scope.
    (i)  product G = SU(2) x Spin(10): (2,16) is a G-representation, trivially.
    (ii) G = SU(4)_a x SU(4)_b x SU(4)_c, su(2)_grav = diagonal of the su(2) factors of su(2) x su(2) < su(4)_a,
         su(4)_b (4 = (2,2)); V = (4,1,4) + (1,4,4bar).  Expect: centraliser of su(2)_grav in g of dimension 21
         = su(2)_L + su(2)_R + su(4)_c (Pati-Salam exactly); V = all doublets; multiplicity space has the weights
         of the 16 = (4,2,1)+(4bar,1,2); SU(4)_c cubic sum 0; adjoint has integer su(2)_grav spin only.
         If so: a single chiral 16 times a gravitational doublet DOES appear alone for a unitary product group.
    (iii) simple G acting irreducibly on C^32 = (2,16) and containing su(2) + so(10) with a (3, .) generator:
         expect the generated algebra to be su(32) (dimension 1023), centraliser su(16), the 16 anomalous.
"""
import itertools
import numpy as np
from ref_common import expm_ah

rng = np.random.default_rng(777003)
print("c1  Spin(13) -> so(3) x so(10)")
cnt = {}
for w in itertools.product((1, -1), repeat=6):
    chir = "16" if np.prod(w[:5]) > 0 else "16bar"
    cnt[chir] = cnt.get(chir, 0) + 1
print("   so(10) chirality counts over the 64 weights:", cnt, "; so(3) weight +-1/2 on every state (all doublets)")
print("   => (2,16) + (2,16bar)")

print("c2  Spin(7) x Spin(6), (8,4)")
# so(7) spinor weights (+-1/2)^3: so(4) Cartans = first two, so(3) = last.  L3 = (w1+w2)/2, R3 = (w1-w2)/2
c8 = {}
for w in itertools.product((1, -1), repeat=3):
    key = "(2;2,1)" if w[0] == w[1] else "(2;1,2)"
    c8[key] = c8.get(key, 0) + 1
print("   8 -> states:", c8, " => (2;2,1) + (2;1,2)")
q4 = [1, 1, 1, -3]
A4 = sum(q ** 3 for q in q4)
print("   sum Q^3 on the 4: %d ; (8,4) as left-handed Weyl fields (4,2,1)+(4,1,2): %d ; 16 = (4,2,1)+(4bar,1,2): %d"
      % (A4, 2 * A4 + 2 * A4, 2 * A4 - 2 * A4))

print("c4 (ii)  G = SU(4)_a x SU(4)_b x SU(4)_c, diagonal su(2)_grav")
s = [np.array([[0, 1], [1, 0]], dtype=complex), np.array([[0, -1j], [1j, 0]]), np.diag([1.0 + 0j, -1.0])]
tau = [-0.5j * x for x in s]
I2, I4 = np.eye(2), np.eye(4)


def su_basis(n):
    out = []
    for a in range(n):
        for b in range(a + 1, n):
            m = np.zeros((n, n), dtype=complex); m[a, b] = 1; m[b, a] = -1; out.append(m)
            m = np.zeros((n, n), dtype=complex); m[a, b] = 1j; m[b, a] = 1j; out.append(m)
    for a in range(n - 1):
        m = np.zeros((n, n), dtype=complex); m[a, a] = 1j; m[a + 1, a + 1] = -1j; out.append(m)
    return out


su4 = su_basis(4)
Z = np.zeros((16, 16), dtype=complex)


def blk(a, b):
    return np.block([[a, Z], [Z, b]])


# V = (C^4_a (x) C^4_c)  (+)  (C^4_b (x) C^4bar_c)
ga = [blk(np.kron(m, I4), Z) for m in su4]
gb = [blk(Z, np.kron(m, I4)) for m in su4]
gc = [blk(np.kron(I4, m), np.kron(I4, m.conj())) for m in su4]     # 4 and 4bar (m -> conj(m) = -m^T)
gens = ga + gb + gc
# su(2) x su(2) in su(4): 4 = 2_g (x) 2_{L or R}
tg = [blk(np.kron(np.kron(t, I2), I4), np.kron(np.kron(t, I2), I4)) for t in tau]
print("   su(2)_grav closes:", np.allclose(tg[0] @ tg[1] - tg[1] @ tg[0], tg[2]),
      "; Casimir on V = -3/4 (all doublets):", np.allclose(sum(t @ t for t in tg), -0.75 * np.eye(32)))
G = np.array([m.reshape(-1) for m in gens])
print("   dim g = %d (real span rank %d)" % (len(gens), np.linalg.matrix_rank(np.vstack([G.real.T, G.imag.T]))))
# centraliser: real combinations c with [sum c_n gens_n, t_i] = 0 for i = 1,2,3
rows = []
for t in tg:
    M = np.array([(m @ t - t @ m).reshape(-1) for m in gens]).T     # (1024, 45)
    rows.append(M.real); rows.append(M.imag)
M = np.vstack(rows)
u, sv, vh = np.linalg.svd(M)
cen = vh[(sv > 1e-9).sum():]
print("   centraliser of su(2)_grav in g: dimension %d ; components in su(4)_a, su(4)_b, su(4)_c: %d, %d, %d"
      % (cen.shape[0], np.linalg.matrix_rank(cen[:, :15], tol=1e-9), np.linalg.matrix_rank(cen[:, 15:30], tol=1e-9),
         np.linalg.matrix_rank(cen[:, 30:], tol=1e-9)))
# spin content of the adjoint under su(2)_grav: Casimir of ad on g
adC = np.zeros((45, 45))
Gr = np.vstack([G.real.T, G.imag.T])
for t in tg:
    cols = []
    for m in gens:
        c = (t @ m - m @ t).reshape(-1)
        cols.append(np.linalg.lstsq(Gr, np.concatenate([c.real, c.imag]), rcond=None)[0])
    a = np.array(cols).T
    adC += a @ a
ev = np.round(np.linalg.eigvals(adC).real, 6)
print("   su(2)_grav Casimir -j(j+1) on the adjoint: values and multiplicities:",
      {float(v): int((ev == v).sum()) for v in sorted(set(ev))})
# weights on V: su(2)_grav T3, L3, R3, B-L (su(4)_c charge diag(1,1,1,-3)/3)
T3g = 1j * tg[2]
L3 = 1j * blk(np.kron(np.kron(I2, tau[2]), I4), Z)
R3 = 1j * blk(Z, np.kron(np.kron(I2, tau[2]), I4))
qc = np.diag([1, 1, 1, -3]) / 3.0
BL = blk(np.kron(I4, qc), np.kron(I4, -qc))
ws = sorted((round(float(L3[n, n].real), 3), round(float(R3[n, n].real), 3), round(float(BL[n, n].real), 3))
            for n in range(32) if T3g[n, n].real > 0)
# the 16 of Spin(10): weights (+-1/2)^5, even number of minus signs; so(6) = first three, so(4) = last two
# 4 of SU(4) = so(6) spinor with product of signs +: B-L = (2/3)(w1+w2+w3) * (-1) convention fixed below
w16 = []
for w in itertools.product((0.5, -0.5), repeat=5):
    if np.prod(np.sign(w)) > 0:
        l3 = (w[3] + w[4]) / 2; r3 = (w[3] - w[4]) / 2
        w16.append((round(l3, 3), round(r3, 3), round(-(2.0 / 3.0) * (w[0] + w[1] + w[2]), 3)))
w16 = sorted(w16)
print("   weights (L3, R3, B-L) of the su(2)_grav highest-weight states = those of the Spin(10) 16:", ws == w16)
print("      V side :", ws)
print("   SU(4)_c cubic sum over left-handed fields (half of tr_V): %.1f ; SU(2)_L doublets (Weyl): %d (even)"
      % (27 * np.trace(BL @ BL @ BL).real / 2, 4))
Qa = blk(np.kron(np.diag([1, 1, 1, -3]), I4), Z)
print("   naive tr_V Q_a^3 for SU(4)_a (meaning unclear: SU(4)_a does not commute with the spinor index): %.0f" % np.trace(Qa @ Qa @ Qa).real)

print("c4 (iii)  algebra generated in su(32) by su(2) (x) 1, 1 (x) so(10)|_16 and one mixed generator")
# so(10) on the 16
sx, sy, sz = s
def kr(*a):
    out = np.eye(1)
    for x in a:
        out = np.kron(out, x)
    return out
g10 = []
for j in range(5):
    g10.append(kr(*([sz] * j + [sx] + [np.eye(2)] * (4 - j))))
    g10.append(kr(*([sz] * j + [sy] + [np.eye(2)] * (4 - j))))
chi = kr(sz, sz, sz, sz, sz)
keep = np.where(np.diag(chi).real > 0)[0]
so10 = [(0.5 * g10[a] @ g10[b])[np.ix_(keep, keep)] for a in range(10) for b in range(a + 1, 10)]
g4 = (g10[0] @ g10[1] @ g10[2] @ g10[3])[np.ix_(keep, keep)]          # an element of the 210 (anti-Hermitian? check)
g4 = g4 if np.allclose(g4, -g4.conj().T) else 1j * g4
assert np.allclose(g4, -g4.conj().T)


def closure(seed, cap=1100):
    assert all(np.allclose(m, -m.conj().T) for m in seed), "seed must be anti-Hermitian (first run had t (x) a Hermitian: fixed)"
    def vec(m):
        v = m.reshape(-1)
        return np.concatenate([v.real, v.imag])
    basis = []
    Q = np.zeros((0, 2 * 1024))

    def add(m):
        nonlocal Q
        v = vec(m)
        v = v / np.linalg.norm(v)
        r = v - Q.T @ (Q @ v)
        r = r - Q.T @ (Q @ r)
        if np.linalg.norm(r) > 1e-7:
            Q = np.vstack([Q, r / np.linalg.norm(r)])
            basis.append(m / np.linalg.norm(m))
            return True
        return False
    for m in seed:
        add(m)
    stall = 0
    while stall < 40 and len(basis) < cap:
        n = len(basis)
        a = sum(c * basis[i] for c, i in zip(rng.normal(size=6), rng.integers(0, n, size=6)))
        b = sum(c * basis[i] for c, i in zip(rng.normal(size=6), rng.integers(0, n, size=6)))
        c = a @ b - b @ a
        if np.linalg.norm(c) > 1e-9 and add(c):
            stall = 0
        else:
            stall += 1
    return len(basis)


base = [np.kron(t, np.eye(16)) for t in tau] + [np.kron(np.eye(2), m) for m in so10]
print("   seed su(2)+so(10): closure dimension %d (expect 48)" % closure(base))
print("   plus t_1 (x) (generator of so(10))  [the (3,45)]: closure dimension %d (su(32) = 1023)" % closure(base + [np.kron(tau[0], 1j * so10[0])]))
print("   plus t_1 (x) (four-gamma element)   [the (3,210)]: closure dimension %d (su(32) = 1023)" % closure(base + [np.kron(tau[0], 1j * g4)]))
