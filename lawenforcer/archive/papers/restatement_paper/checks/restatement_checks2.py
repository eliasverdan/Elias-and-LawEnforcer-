"""Second batch of checks for the restatement paper (orchestrator, 23 Sep 2026).

6. Takagi values of the composite cone H(X)_{(Ia),(Jb)} = X_{Ja} X_{Ib}: x^2, y^2, xy, xy.
7. Full 32-dimensional D_E(phi, H): Peccei--Quinn invariance of spec(D_F^2) under phi -> e^{i alpha} phi;
   the quadratic form in phi at H = w e_nu e_nu^T is diagonal in the two columns, with the stated coefficients.
8. Commutant dimensions dim_R {a in A_PS : [D_E(0,H), pi(a)] = 0}: product line 24; w=1 with invertible S 23;
   rank-one entangled line 13; generic cone (rank X = 2) <= 16 (Theorem 7.1 bound); random H (w = 4): the bound
   is 8, and the expected value is 5 = dim H_L + the unit (q_R, m) = (1, 1).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

rng = np.random.default_rng(20260923)

# ---------------------------------------------------------------- 6. cone Takagi values
worst = 0.0
for _ in range(200):
    X = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
    H = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    H[2 * I + a, 2 * J + b] = X[J, a] * X[I, b]
    assert np.allclose(H, H.T)
    tak = np.sort(np.linalg.svd(H, compute_uv=False))[::-1][:4]
    x, y = np.linalg.svd(X, compute_uv=False)
    pred = np.sort(np.array([x * x, y * y, x * y, x * y]))[::-1]
    worst = max(worst, np.max(np.abs(tak - pred)) / tak[0])
print(f"6. cone Takagi values = (x^2, y^2, xy, xy): worst relative error over 200 random X = {worst:.2e}")

# ---------------------------------------------------------------- finite space
# H_F = particles (16) + antiparticles (16); each 16 = colour (4) x slots (L1, L2, R1, R2).
def idx(part, I, s):          # part 0 = particle, 1 = antiparticle; I colour 0..3 (3 = lepton); s slot 0..3
    return 16 * part + 4 * I + s

T = np.zeros((16, 8))         # C^8 = colour x right slot  ->  right slots of C^16
for I in range(4):
    for a in range(2):
        T[4 * I + 2 + a, 2 * I + a] = 1.0

def D_E(phi, H):
    blk = np.zeros((4, 4), complex)
    blk[0:2, 2:4] = phi
    blk[2:4, 0:2] = phi.conj().T
    A = np.kron(np.eye(4), blk)
    M = T @ H @ T.T
    return np.block([[A, M], [M.conj().T, A.conj()]])

def quat(a, b):               # unit-free quaternion [[a, -conj b], [b, conj a]]
    return np.array([[a, -np.conj(b)], [b, np.conj(a)]])

def pi(m, qL, qR):
    slots = np.zeros((4, 4), complex)
    slots[0:2, 0:2] = qL
    slots[2:4, 2:4] = qR
    return np.block([[np.kron(np.eye(4), slots), np.zeros((16, 16))],
                     [np.zeros((16, 16)), np.kron(m, np.eye(4))]])

# ---------------------------------------------------------------- 7. PQ invariance and doublet form
F = lambda m: np.exp(-m)      # heat kernel: F(m) = int_0^inf u e^{-(u+m)} du = e^{-m}
def density(phi, H):
    ev = np.linalg.eigvalsh(D_E(phi, H))
    return np.sum(F(ev ** 2))

w = 0.8
e_nu = np.zeros(8); e_nu[2 * 3 + 0] = 1.0            # lepton colour, T3R = +1/2 slot
Hnu = w * np.outer(e_nu, e_nu)
phi0 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
Hr = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)); Hr = Hr + Hr.T
pq = max(abs(np.sort(np.linalg.eigvalsh(D_E(np.exp(1j * al) * phi0, Hr)))
             - np.sort(np.linalg.eigvalsh(D_E(phi0, Hr)))).max() for al in (0.3, 1.1, 2.5))
print(f"7a. PQ invariance: max |spectrum change| under phi -> e^(i alpha) phi (random phi, H) = {pq:.2e}")

# quadratic form in the 8 real coordinates of phi at H = w e_nu e_nu^T (numerical Hessian)
def phi_of(v):
    return (v[0:4] + 1j * v[4:8]).reshape(2, 2)
eps = 1e-3
Hq = np.zeros((8, 8))
base = density(np.zeros((2, 2)), Hnu)
for i in range(8):
    for j in range(8):
        vi = np.zeros(8); vi[i] = eps
        vj = np.zeros(8); vj[j] = eps
        Hq[i, j] = (density(phi_of(vi + vj), Hnu) - density(phi_of(vi - vj), Hnu)
                    - density(phi_of(-vi + vj), Hnu) + density(phi_of(-vi - vj), Hnu)) / (4 * eps * eps)
# coordinates: phi[a, c] with a = row (left slot), c = column (0 = up slot R1, 1 = down slot R2)
up = [0, 2, 4, 6]; dn = [1, 3, 5, 7]
cross = np.abs(Hq[np.ix_(up, dn)]).max()
c_up = np.diag(Hq)[up] / 2; c_dn = np.diag(Hq)[dn] / 2
Fp = lambda m: -np.exp(-m)
print(f"7b. quadratic form: max |cross term up-down| = {cross:.2e}; off-diagonal within columns = "
      f"{np.abs(Hq[np.ix_(up, up)] - np.diag(np.diag(Hq)[up])).max():.2e}")
print(f"    coefficient per |phi_up entry|^2 = {c_up.mean():.6f} (predict 3*4F'(0) + 4F'(w^2) = {12 * Fp(0) + 4 * Fp(w * w):.6f});"
      f" per |phi_down entry|^2 = {c_dn.mean():.6f} (predict 16F'(0) = {16 * Fp(0):.6f})")
print(f"    difference = {c_up.mean() - c_dn.mean():.6f} (predict 4 int_0^(w^2) f = {4 * (1 - np.exp(-w * w)):.6f})")

# ---------------------------------------------------------------- 8. commutant dimensions
def basis_A():
    B = []
    for r in range(4):                       # M_4(C): 32 real
        for c in range(4):
            for z in (1.0, 1j):
                m = np.zeros((4, 4), complex); m[r, c] = z
                B.append((m, np.zeros((2, 2)), np.zeros((2, 2))))
    quats = [quat(1, 0), quat(1j, 0), quat(0, 1), quat(0, 1j)]
    for q in quats:                           # H_L
        B.append((np.zeros((4, 4)), q, np.zeros((2, 2))))
    for q in quats:                           # H_R
        B.append((np.zeros((4, 4)), np.zeros((2, 2)), q))
    return B
BA = basis_A()
def commutant_dim(H):
    D = D_E(np.zeros((2, 2)), H)
    cols = []
    for (m, qL, qR) in BA:
        C = D @ pi(m, qL, qR) - pi(m, qL, qR) @ D
        cols.append(np.concatenate([C.real.ravel(), C.imag.ravel()]))
    Mx = np.array(cols).T
    s = np.linalg.svd(Mx, compute_uv=False)
    return int((s < 1e-9 * max(1.0, s[0])).sum() + (len(BA) - len(s)))

def prod_vec(c, r):
    return np.kron(c, r)
c = rng.normal(size=4) + 1j * rng.normal(size=4); r = rng.normal(size=2) + 1j * rng.normal(size=2)
z_prod = prod_vec(c, r)
Z = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2)); z_ent = Z.reshape(-1)
S_inv = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)); S_inv = S_inv + S_inv.T
H_w1 = np.kron(np.outer(c, c), S_inv)
X = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
H_cone = np.zeros((8, 8), complex)
for I in range(4):
    for a in range(2):
        for J in range(4):
            for b in range(2):
                H_cone[2 * I + a, 2 * J + b] = X[J, a] * X[I, b]
H_rand = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)); H_rand = H_rand + H_rand.T
cases = [("nu_R line (product, SM)", np.outer(e_nu, e_nu)),
         ("random product line", np.outer(z_prod, z_prod)),
         ("w = 1, S invertible", H_w1),
         ("rank-one entangled line", np.outer(z_ent, z_ent)),
         ("generic cone point (rank X = 2)", H_cone),
         ("random H (w = 4)", H_rand)]
for name, H in cases:
    print(f"8. commutant dim_R for {name:32s} = {commutant_dim(H)}")
