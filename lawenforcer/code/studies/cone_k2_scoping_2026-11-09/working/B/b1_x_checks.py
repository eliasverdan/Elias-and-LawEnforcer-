"""Brief B scoping checks (9 Nov 2026). Small, not a test; nothing here is decisive.

Checks three record statements about an elementary X in M_{4x2}(C) ~ (4,1,2), X -> U X W^dagger:
  (1) the one-loop gauge box along X (W1's form (3/2) tr M_V^4), on the product and the maximally entangled
      orientation: record VA/K-VA says the nu_R-line box is 99/32 g4^4 + 9/8 g4^2 gR^2 + 9/8 gR^4 and the shape box
      is 16 pi^2 beta_betaX > 2.25 g4^2 (g4^2 - gR^2), i.e. box(product) - box(entangled) = 1.125 g4^2 (g4^2 - gR^2);
      tr M_V^2 (the Lambda^2 term) is the same on both (Schur).
  (2) the two quadratic maps X -> Majorana block: C2 = vec(X) vec(X)^T (rank one always) and C1 = the colour swap
      H_(Ia),(Jb) = X_Ja X_Ib (Takagi values x^2, y^2, xy, xy), as in the crux paper l.1883-1887 and OA sweep sec. 2.3.
  (3) a singlet-fermion seesaw y (psi_R . X) N + M_N N N: its fermion spectrum depends on X only through |X|
      (U(8)-blind), unlike a C1-type dimension-five block.
Run: py -3.11 -B b1_x_checks.py > b1_x_checks_output.txt
"""
import numpy as np

rng = np.random.default_rng(20261109)


def su_n_generators(n):
    """Hermitian generators of su(n) with tr(T_a T_b) = delta_ab / 2."""
    gens = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex)
            m[i, j] = m[j, i] = 0.5
            gens.append(m)
            m = np.zeros((n, n), complex)
            m[i, j] = -0.5j
            m[j, i] = 0.5j
            gens.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        for i in range(k):
            m[i, i] = 1.0
        m[k, k] = -k
        m *= 1.0 / np.sqrt(2.0 * k * (k + 1))
        gens.append(m)
    return gens


T4 = su_n_generators(4)
T2 = su_n_generators(2)
for G in (T4, T2):
    for a, A in enumerate(G):
        for b, B in enumerate(G):
            assert abs(np.trace(A @ B) - 0.5 * (a == b)) < 1e-12


def vector_mass_matrix(X, g4, gR):
    """M^2_AB = 2 g_A g_B Re tr[(G_A X)^dagger (G_B X)] for |D X|^2, D X = dX - i g4 A.T X + i gR B X.tau."""
    acts = [g4 * (T @ X) for T in T4] + [-gR * (X @ t) for t in T2]
    n = len(acts)
    M2 = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            M2[i, j] = 2.0 * np.real(np.trace(acts[i].conj().T @ acts[j]))
    return M2


def box(X, g4, gR):
    M2 = vector_mass_matrix(X, g4, gR)
    ev = np.linalg.eigvalsh(M2)
    return 1.5 * np.sum(ev ** 2), np.sum(ev), np.sum(ev > 1e-10)


Xp = np.zeros((4, 2), complex)
Xp[3, 0] = 1.0                      # a product c (x) r (PS-equivalent to the nu_R line)
Xe = np.zeros((4, 2), complex)
Xe[0, 0] = Xe[1, 1] = 1.0 / np.sqrt(2.0)   # maximally entangled, colour-breaking

print("(1) GAUGE BOX ALONG X, unit norm; box = (3/2) tr M_V^4 (W1's gauge part)")
print("    g4     gR     box_prod   rec_prod   box_ent   prod-ent   1.125g4^2(g4^2-gR^2)  trM2_p  trM2_e  #massive p/e")
for g4, gR in [(0.5, 0.5), (0.5689, 0.5409), (0.4747, 0.5190), (0.6, 0.4), (0.4, 0.6), (1.0, 0.0), (0.0, 1.0)]:
    bp, tp, np_ = box(Xp, g4, gR)
    be, te, ne = box(Xe, g4, gR)
    rec = 99 / 32 * g4 ** 4 + 9 / 8 * g4 ** 2 * gR ** 2 + 9 / 8 * gR ** 4
    shape = 1.125 * g4 ** 2 * (g4 ** 2 - gR ** 2)
    print(f"    {g4:.4f} {gR:.4f} {bp:10.6f} {rec:10.6f} {be:10.6f} {bp - be:+10.6f} {shape:+12.6f}"
          f"          {tp:7.4f} {te:7.4f}  {np_}/{ne}")

# exact coefficient fit for the entangled box: a g4^4 + b g4^2 gR^2 + c gR^4
pts = [(1.0, 0.0), (0.0, 1.0), (1.0, 1.0)]
vals = [box(Xe, g4, gR)[0] for g4, gR in pts]
a, c = vals[0], vals[1]
b = vals[2] - a - c
print(f"    entangled box = {a:.6f} g4^4 + {b:.6f} g4^2 gR^2 + {c:.6f} gR^4  (expect 63/32 = 1.968750, 9/4, 9/8)")
print("    random-orientation check: box(X) - box(Xp) vs -1.125 g4^2(g4^2-gR^2) * 4 delta, delta = det(X^+X)/t^2")
for _ in range(4):
    X = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
    X /= np.linalg.norm(X)
    d = np.real(np.linalg.det(X.conj().T @ X))
    for g4, gR in [(0.57, 0.54), (0.45, 0.6)]:
        diff = box(X, g4, gR)[0] - box(Xp, g4, gR)[0]
        pred = -1.125 * g4 ** 2 * (g4 ** 2 - gR ** 2) * 4 * d
        print(f"      delta={d:.4f} g4={g4} gR={gR}: {diff:+.6e} vs {pred:+.6e}")


def takagi_values(H):
    return np.sort(np.linalg.svd(H, compute_uv=False))[::-1]


def c2_block(X):
    z = X.reshape(8)                # index (I a) -> 2 I + a
    return np.outer(z, z)


def c1_block(X):
    H = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    H[2 * I + a, 2 * J + b] = X[J, a] * X[I, b]
    return H


print()
print("(2) MAJORANA BLOCK FROM X (Takagi values, largest first)")
for name, X in [("product  ", Xp), ("entangled", Xe)]:
    s2 = takagi_values(c2_block(X))
    s1 = takagi_values(c1_block(X))
    print(f"    {name} C2 = vec(X)vec(X)^T: {np.round(s2[:4], 6)}  rank {np.sum(s2 > 1e-12)}")
    print(f"    {name} C1 = colour swap   : {np.round(s1[:4], 6)}  rank {np.sum(s1 > 1e-12)}")
    assert np.allclose(c1_block(X), c1_block(X).T) and np.allclose(c2_block(X), c2_block(X).T)


def seesaw_spectrum(X, y, MN):
    """Fermions (psi_R: 8 gauge x 3 families) + (N: 3 singlets); Dirac block y_ij (psi_R,i . X) N_j; Majorana M_N."""
    z = X.reshape(8)
    D = np.kron(y, z.reshape(8, 1))   # (3*8) x 3: rows (family i, gauge index), columns N_j
    M = np.zeros((27, 27), complex)
    M[:24, 24:] = D
    M[24:, :24] = D.T
    M[24:, 24:] = MN
    return np.sort(np.linalg.svd(M, compute_uv=False))[::-1]


print()
print("(3) SINGLET-FERMION SEESAW: spectrum at fixed |X| for the two orientations (phi = 0)")
y = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
MN = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
MN = MN + MN.T
sp = seesaw_spectrum(Xp, y, MN)
se = seesaw_spectrum(Xe, y, MN)
Xr = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
Xr /= np.linalg.norm(Xr)
sr = seesaw_spectrum(Xr, y, MN)
print(f"    nonzero values, product  : {np.round(sp[:6], 6)}")
print(f"    nonzero values, entangled: {np.round(se[:6], 6)}")
print(f"    nonzero values, random X : {np.round(sr[:6], 6)}")
print(f"    max |difference| product vs entangled: {np.max(np.abs(sp - se)):.2e}; vs random: {np.max(np.abs(sp - sr)):.2e}")
print("    C1-type dimension-five block c (x) H_C1(X), c = 1: Takagi values")
print(f"      product  : {np.round(takagi_values(c1_block(Xp))[:4], 6)}; sum s^2 = {np.sum(takagi_values(c1_block(Xp))**2):.6f},"
      f" sum s^4 = {np.sum(takagi_values(c1_block(Xp))**4):.6f}")
print(f"      entangled: {np.round(takagi_values(c1_block(Xe))[:4], 6)}; sum s^2 = {np.sum(takagi_values(c1_block(Xe))**2):.6f},"
      f" sum s^4 = {np.sum(takagi_values(c1_block(Xe))**4):.6f}")
print("    (sum s^2 equal: the Lambda^2 trace is blind; sum s^4 lower on the entangled block, so a Schur-convex fermion")
print("     functional favours the entangled X there, as VA's ansatz did.)")
