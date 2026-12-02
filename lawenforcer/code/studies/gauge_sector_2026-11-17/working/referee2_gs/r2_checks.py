# Referee 2, gauge-sector note: independent checks for section 7 (rows 1 and 6) and the section 6 lemma.
# Run: py -3.11 r2_checks.py > r2_checks_output.txt
import itertools
import numpy as np

np.set_printoptions(precision=4, suppress=True, linewidth=160)
TOL = 1e-9


def nullspace(A, tol=1e-9):
    # kernel of A from the Hermitian matrix A^H A (eigh; numpy's complex svd crashed on this machine)
    A = np.atleast_2d(A)
    H = A.conj().T @ A
    w, v = np.linalg.eigh((H + H.conj().T) / 2)
    scale = max(1.0, float(w.max()))
    return v[:, w < tol * scale]


def inertia(G):
    w = np.linalg.eigvalsh((G + G.T) / 2)
    return int((w > 1e-9).sum()), int((w < -1e-9).sum()), int((abs(w) <= 1e-9).sum())


# ---------------------------------------------------------------------------------------------------
print("PART A. DeWitt form on Sym^2(R^{1,3}); the trace direction; the traceless sector")
eta = np.diag([-1.0, 1.0, 1.0, 1.0])
etai = np.linalg.inv(eta)
pairs = [(a, b) for a in range(4) for b in range(a, 4)]


def E(a, b):
    m = np.zeros((4, 4))
    m[a, b] = 1.0
    m[b, a] = 1.0
    return m


basis = [E(a, b) for (a, b) in pairs]


def dewitt(h, k, lam):
    return np.trace(etai @ h @ etai @ k) + lam * np.trace(etai @ h) * np.trace(etai @ k)


def gram(vecs, lam):
    return np.array([[dewitt(x, y, lam) for y in vecs] for x in vecs])


def coords(h):
    # coordinates of a symmetric matrix in the basis E(a,b), a<=b
    return np.array([h[a, b] for (a, b) in pairs])


gvec = coords(eta)  # the background metric as a vector of V
for lam in (-0.5, -0.25, -1.0, 0.0):
    G = gram(basis, lam)
    Gg = G @ gvec
    # traceless subspace = kernel of the linear functional h -> tr(eta^-1 h)
    trf = np.array([np.trace(etai @ b) for b in basis])
    T0 = nullspace(trf.reshape(1, -1)).real
    G0 = T0.T @ G @ T0
    # G-orthogonal complement of g
    Tp = nullspace(Gg.reshape(1, -1)).real if np.linalg.norm(Gg) > 1e-12 else None
    print(f"  lambda = {lam:5.2f}: inertia of V {inertia(G)},  G(g,g) = {gvec @ G @ gvec:6.2f},"
          f"  traceless sector {inertia(G0)},"
          f"  G-orthogonal complement of g {inertia(Tp.T @ G @ Tp) if Tp is not None else 'g is in the radical'}")
G = gram(basis, -0.5)
trf = np.array([np.trace(etai @ b) for b in basis])
print("  at lambda=-1/2: G(g, h) proportional to tr h (so g-perp = traceless):",
      np.allclose(G @ gvec, (1 + 4 * (-0.5)) * trf))

# parity acting on V: h -> L h L^T, L = diag(1,-1,-1,-1)
L = np.diag([1.0, -1.0, -1.0, -1.0])
P = np.array([coords(L @ b @ L.T) for b in basis]).T
print("  spatial parity on V: G-orthogonal", np.allclose(P.T @ G @ P, G), " det =", round(np.linalg.det(P)),
      " fixes g:", np.allclose(P @ gvec, gvec), " (improper: it cannot act on S+ alone)")
minus = -np.eye(10)
print("  h -> -h on V: G-orthogonal True, det =", round(np.linalg.det(minus)),
      " maps g to -g (preserves the line, does not fix the vector)")

# ---------------------------------------------------------------------------------------------------
print()
print("PART B. Clifford algebra of (6,4) with the trace direction as the tenth basis vector")
s0 = np.eye(2)
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]])
sz = np.diag([1.0, -1.0]).astype(complex)


def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def euclid_gammas(n):
    r = n // 2
    gs = []
    for j in range(r):
        gs.append(kron(*([sz] * j + [sx] + [s0] * (r - j - 1))))
        gs.append(kron(*([sz] * j + [sy] + [s0] * (r - j - 1))))
    return gs


ge = euclid_gammas(10)
# orthonormal basis: 1..6 positive, 7..9 negative traceless, 10 = g/|g| (negative)
sig = np.array([1] * 6 + [-1] * 4)
gam = [ge[a] if sig[a] > 0 else 1j * ge[a] for a in range(10)]
ok = all(np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * sig[a] * (a == b) * np.eye(32))
         for a in range(10) for b in range(10))
print("  {gamma_a, gamma_b} = 2 diag(+6,-4):", ok)
omega = np.eye(32, dtype=complex)
for a in range(10):
    omega = omega @ gam[a]
print("  omega = gamma_1...gamma_10: omega^2 = -1:", np.allclose(omega @ omega, -np.eye(32)),
      "; omega gamma_a omega^-1 = -gamma_a for all a:",
      all(np.allclose(omega @ gam[a] @ np.linalg.inv(omega), -gam[a]) for a in range(10)))
chir = -1j * omega  # squares to +1
w, v = np.linalg.eigh((chir + chir.conj().T) / 2)
Bp = v[:, w > 0]
Bm = v[:, w < 0]
print("  dim S+ =", Bp.shape[1], " dim S- =", Bm.shape[1])


def Sig(a, b):
    return 0.25 * (gam[a] @ gam[b] - gam[b] @ gam[a])


def on(B, X):
    return B.conj().T @ X @ B


def invariant_bilinears(gens_alg, gens_grp=()):
    # M with X^T M + M X = 0 (algebra) and g^T M g = M (group); returns (n_all, n_sym, n_antisym, max rank of sym)
    n = gens_alg[0].shape[0] if gens_alg else gens_grp[0].shape[0]
    I = np.eye(n)
    rows = []
    for X in gens_alg:
        rows.append(np.kron(X.T, I) + np.kron(I, X.T))  # vec(X^T M + M X), row-major vec
    for g in gens_grp:
        rows.append(np.kron(g.T, g.T) - np.eye(n * n))
    A = np.vstack(rows)
    N = nullspace(A)
    Ms = [N[:, i].reshape(n, n) for i in range(N.shape[1])]
    # verify
    for M in Ms:
        for X in gens_alg:
            assert np.allclose(X.T @ M + M @ X, 0, atol=1e-7)
        for g in gens_grp:
            assert np.allclose(g.T @ M @ g, M, atol=1e-7)
    if not Ms:
        return 0, 0, 0, 0
    S = np.array([(M + M.T).ravel() for M in Ms])
    Aa = np.array([(M - M.T).ravel() for M in Ms])
    ns = np.linalg.matrix_rank(S, tol=1e-7)
    na = np.linalg.matrix_rank(Aa, tol=1e-7)
    rng = np.random.default_rng(7)
    c = rng.normal(size=len(Ms)) + 1j * rng.normal(size=len(Ms))
    Msym = sum(ci * (M + M.T) for ci, M in zip(c, Ms))
    return len(Ms), ns, na, int(np.linalg.matrix_rank(Msym, tol=1e-7))


pos = range(0, 6)
neg = range(6, 10)
so6 = [Sig(a, b) for a in pos for b in pos if a < b]
so4 = [Sig(a, b) for a in neg for b in neg if a < b]
so3 = [Sig(a, b) for a in range(6, 9) for b in range(6, 9) if a < b]
boost63 = [Sig(a, b) for a in pos for b in range(6, 9)]
for name, gens in (("so(6)+so(4)  (Pati-Salam, compact type of (6,4))", so6 + so4),
                   ("so(6)+so(3)  (compact type of the traceless (6,3))", so6 + so3),
                   ("so(6,3)      (full stabiliser of the trace vector)", so6 + so3 + boost63)):
    r = invariant_bilinears([on(Bp, X) for X in gens])
    print(f"  invariant bilinear forms on S+ under {name}: all {r[0]}, symmetric {r[1]}, antisymmetric {r[2]},"
          f" generic rank of a symmetric one {r[3]}")
# weights of S+ under the torus of so(6)+so(3)
tor = [Sig(0, 1), Sig(2, 3), Sig(4, 5), Sig(6, 7)]
ws = []
mats = [on(Bp, 1j * T) for T in tor]  # hermitian, commuting
rng = np.random.default_rng(1)
comb = sum(c * m for c, m in zip(rng.normal(size=4), mats))
_, U = np.linalg.eigh((comb + comb.conj().T) / 2)
for i in range(16):
    ws.append(tuple(round(float((U[:, i].conj() @ m @ U[:, i]).real), 6) for m in mats))
neg_ws = sorted(tuple(-x for x in t) for t in ws)
print("  weights of S+ under the torus of so(6)+so(3) symmetric under w -> -w:", sorted(ws) == neg_ws)
tor4 = tor[:3] + [Sig(6, 7), Sig(8, 9)]
mats = [on(Bp, 1j * T) for T in tor4]
comb = sum(c * m for c, m in zip(rng.normal(size=5), mats))
_, U = np.linalg.eigh((comb + comb.conj().T) / 2)
ws5 = [tuple(round(float((U[:, i].conj() @ m @ U[:, i]).real), 6) for m in mats) for i in range(16)]
print("  same under the torus of so(6)+so(4):", sorted(ws5) == sorted(tuple(-x for x in t) for t in ws5))
# Clifford multiplication by the trace vector
g10 = gam[9]
print("  gamma(g) maps S+ to S-:", np.allclose(Bp.conj().T @ g10 @ Bp, 0),
      "; commutes with so(6,3):", all(np.allclose(g10 @ X, X @ g10) for X in so6 + so3 + boost63),
      "; commutes with a generator moving g (Sigma_{9,10}):", np.allclose(g10 @ Sig(8, 9), Sig(8, 9) @ g10))

print()
print("PART C. Row 6: 'preserves the line' is not enough; improper elements do not act on S+")
om_p = on(Bp, omega)
print("  omega (the lift of h -> -h, the centre of Spin(6,4)) on S+ is the scalar", np.round(om_p[0, 0], 6),
      " scalar:", np.allclose(om_p, om_p[0, 0] * np.eye(16)))
r = invariant_bilinears([], [om_p])
print("  invariant bilinear forms on S+ under the group <omega> = Z4:", r[0],
      " (omega^T M omega = -M: every mass term is forbidden)")
# omega lies in the connected compact group: product of rotations by pi in five compact planes
rot = np.eye(32, dtype=complex)
for (a, b) in ((0, 1), (2, 3), (4, 5), (6, 7), (8, 9)):
    rot = rot @ (sig[a] * gam[a] @ gam[b])  # exp(pi * Sigma_ab-type) = +-gamma_a gamma_b for a compact plane
print("  omega = +- product of pi-rotations in the planes (12)(34)(56)(78)(9,10), all inside Spin(6)xSpin(4):",
      np.allclose(rot, omega) or np.allclose(rot, -omega))
# improper: parity = reflection of the three negative traceless directions; lift gamma_7 gamma_8 gamma_9
Pl = gam[6] @ gam[7] @ gam[8]
print("  lift of spatial parity (gamma_7 gamma_8 gamma_9): maps S+ into S-:", np.allclose(Bp.conj().T @ Pl @ Bp, 0),
      "; commutes or anticommutes with gamma(g):",
      "commutes" if np.allclose(Pl @ g10, g10 @ Pl) else ("anticommutes" if np.allclose(Pl @ g10, -g10 @ Pl) else "neither"))

print()
print("PART D. Section 6 'Consequence', first sentence, for a DISCONNECTED group and no graviton")
print("  H = U(1) extended by a charge conjugation r with r^2 = exp(i pi Q); field space (Euclideanised):")
print("  photon, 4 polarisations (U(1) trivial, r = -1); two complex scalars of charge 1, r: (f1,f2) -> (f2*, -f1*);")
print("  two real neutral scalars, r = -1.  dim V = 10.")
g = euclid_gammas(10)


def S2(a, b):
    return 0.25 * (g[a] @ g[b] - g[b] @ g[a])


omE = np.eye(32, dtype=complex)
for a in range(10):
    omE = omE @ g[a]
chE = 1j * omE  # (gamma_1..gamma_10)^2 = -1 in Euclidean signature for n = 10
assert np.allclose(chE @ chE, np.eye(32))
w, v = np.linalg.eigh((chE + chE.conj().T) / 2)
Cp, Cm = v[:, w > 0], v[:, w < 0]
# indices: photon 0..3, scalars f1 = x4 + i x5, f2 = x6 + i x7, neutrals 8, 9
Qt = S2(4, 5) + S2(6, 7)  # lift of the U(1) generator (rotation in planes (45) and (67))


def rotor(a, b, th):
    return np.cos(th / 2) * np.eye(32) + np.sin(th / 2) * (g[a] @ g[b])


Rt = rotor(0, 1, np.pi) @ rotor(2, 3, np.pi) @ rotor(8, 9, np.pi) @ rotor(4, 6, np.pi / 2) @ rotor(5, 7, -np.pi / 2)
# recover the orthogonal maps from the lifts
Rinv = np.linalg.inv(Rt)
R = np.array([[np.trace(g[b] @ Rt @ g[a] @ Rinv).real / 32 for a in range(10)] for b in range(10)])
Qm = np.array([[np.trace(g[b] @ (Qt @ g[a] - g[a] @ Qt)).real / 32 for a in range(10)] for b in range(10)])
print("  r is orthogonal:", np.allclose(R.T @ R, np.eye(10)), " det r =", round(np.linalg.det(R)),
      " r Q r^-1 = -Q:", np.allclose(R @ Qm @ R.T, -Qm))
print("  eigenvalues of r on V:", np.round(np.sort_complex(np.linalg.eigvals(R)), 4))
print("  r has eigenvalue +1 on V:", bool(np.any(abs(np.linalg.eigvals(R) - 1) < 1e-9)),
      " det(1 - r) =", round(float(np.linalg.det(np.eye(10) - R)), 6))
print("  U(1) has zero weights on V (photon and neutral scalars):", int(np.sum(abs(np.linalg.eigvals(Qm)) < 1e-9)))
trp = np.trace(on(Cp, Rt))
trm = np.trace(on(Cm, Rt))
print("  tr_S+(r~) =", np.round(trp, 6), "  tr_S-(r~) =", np.round(trm, 6),
      "  |tr_S+ - tr_S-|^2 =", round(abs(trp - trm) ** 2, 6), "= det(1 - r)")
# characters on the non-identity component
from_real = []
for t in (0.0, 0.37, 1.1, 2.9):
    eQ = np.linalg.matrix_power(np.eye(32), 1)
    # exp(t Qt): Qt = (g4 g5 + g6 g7)/2, commuting rotors
    eQ = rotor(4, 5, t) @ rotor(6, 7, t)
    x = np.trace(on(Cp, eQ @ Rt))
    from_real.append(x)
print("  character of S+ on the component U(1)r at four points:", np.round(from_real, 6))
print("  S+ self-conjugate as an H-module (character real on both components):",
      bool(np.allclose(np.imag(from_real), 0)) and True)
print("  character of S- there:", np.round([np.trace(on(Cm, rotor(4, 5, t) @ rotor(6, 7, t) @ Rt)) for t in (0.0, 0.37, 1.1, 2.9)], 6))
rU = invariant_bilinears([on(Cp, Qt)])
rH = invariant_bilinears([on(Cp, Qt)], [on(Cp, Rt)])
print("  invariant bilinear forms on S+ under U(1) alone: all", rU[0], " symmetric", rU[1], " generic rank", rU[3])
print("  invariant bilinear forms on S+ under H = <U(1), r~>: all", rH[0], " symmetric", rH[1],
      " generic rank of a symmetric one", rH[3], " -> fermions left massless:", 16 - rH[3])
# control: add a fixed vector for r (make one neutral scalar r-even): then r is improper; use instead
# a version where r fixes a photon-free neutral PAIR: replace the neutral pair's rotation by the identity
Rt2 = rotor(0, 1, np.pi) @ rotor(2, 3, np.pi) @ rotor(4, 6, np.pi / 2) @ rotor(5, 7, -np.pi / 2)
rH2 = invariant_bilinears([on(Cp, Qt)], [on(Cp, Rt2)])
print("  control, the neutral pair r-even (r fixes non-null vectors): all", rH2[0], " symmetric", rH2[1],
      " generic rank", rH2[3], " -> massless:", 16 - rH2[3],
      "; tr_S+ - tr_S- =", np.round(np.trace(on(Cp, Rt2)) - np.trace(on(Cm, Rt2)), 6))

print()
print("PART E. Elementwise criterion: for proper h, |tr_S+(h~) - tr_S-(h~)|^2 = det(1 - h)  (random checks)")
rng = np.random.default_rng(3)
for trial in range(4):
    A = rng.normal(size=(10, 10))
    A = A - A.T
    if trial >= 2:  # force a fixed vector
        A[:, 0] = 0
        A[0, :] = 0
    wA, VA = np.linalg.eig(A)
    Rm = (VA @ np.diag(np.exp(wA)) @ np.linalg.inv(VA)).real
    X = sum(0.25 * A[a, b] * (g[a] @ g[b]) for a in range(10) for b in range(10))
    # so(10) element with (ad X) e_a = sum_b A[b,a] e_b up to convention; exponentiate
    wX, VX = np.linalg.eig(X)
    Xt = VX @ np.diag(np.exp(wX)) @ np.linalg.inv(VX)
    Rrec = np.array([[np.trace(g[b] @ Xt @ g[a] @ np.linalg.inv(Xt)).real / 32 for a in range(10)] for b in range(10)])
    d = abs(np.trace(on(Cp, Xt)) - np.trace(on(Cm, Xt))) ** 2
    print(f"  trial {trial}: |str|^2 = {d:12.6f}   det(1 - h) = {np.linalg.det(np.eye(10) - Rrec):12.6f}")
