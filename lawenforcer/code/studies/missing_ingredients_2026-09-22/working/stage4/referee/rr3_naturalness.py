"""RR3: adversarial re-derivation of P_principles F1 (naturalness 'derives' D5): Casimir dressing, Michel criticality via
stabiliser fixed spaces, protection (survival) counting, and a near-U(8) test of whether 'one superheavy Weyl state' is
independent of the wall sign.  R4 conventions (rr_common.py)."""
from rr_common import *
rng = np.random.default_rng(5)
f = np.eye(2); e = np.eye(4)

# ---- (a) gauge dressing C(M) = sum_a T_a M T_a^T, hermitian generators with tr(T_a T_b) = delta/2 ------------------------
def herm_gens(n):
    out = []
    for i in range(n):
        for j in range(i+1, n):
            X = np.zeros((n, n), complex); X[i, j] = X[j, i] = 0.5; out.append(X)
            X = np.zeros((n, n), complex); X[i, j] = -0.5j; X[j, i] = 0.5j; out.append(X)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k; out.append(np.diag(d/np.sqrt(2*k*(k+1))).astype(complex))
    return out
T2 = [np.kron(t, I4) for t in herm_gens(2)]; T4 = [np.kron(I2, t) for t in herm_gens(4)]
def Cd(M, gens): return sum(t @ M @ t.T for t in gens)
Hs = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); Hs = Hs + Hs.T
A6 = P6(Hs); A10 = Hs - A6
print("== (a) one-loop gauge dressing eigenvalues (formula (C2(R) - 2 C2(fund))/2) ==")
for nm, g, exp10, exp6 in (("su(4)", T4, (9/2 - 2*15/8)/2, (5/2 - 2*15/8)/2), ("su(2)_R", T2, (2 - 2*3/4)/2, (0 - 2*3/4)/2)):
    c10 = (np.vdot(A10, Cd(A10, g))/np.vdot(A10, A10)).real; c6 = (np.vdot(A6, Cd(A6, g))/np.vdot(A6, A6)).real
    print("  %-8s on (10,1,3): %+.4f (formula %+.4f)   on (6,1,1): %+.4f (formula %+.4f)" % (nm, c10, exp10, c6, exp6))
def line(t): return sq(np.cos(t)*vec(f[0], e[3]) + np.sin(t)*vec(f[1], e[0]))
for t in (0.0, 0.1, np.pi/4):
    M = line(t); sv = np.linalg.svd(M + 0.01*(Cd(M, T2) + Cd(M, T4)), compute_uv=False)
    print("  line t = %.3f: singular values of M + 0.01 C(M) above 1e-12: %s" % (t, np.array2string(sv[sv > 1e-12], precision=4)))

# ---- (b) Michel criticality: F(H) = stab(H)-fixed subspace; normal part N(H) = F(H) perp to the orbit tangent ---------------
def orbit_tangent(H, gens=LIE_R):
    return np.array([rv(lie_act(Y, H)) for Y in gens]).T
def michel(H, extra=()):
    F = fixed_space(H, extra=extra)
    Tg = orbit_tangent(H)
    Q, _ = np.linalg.qr(Tg) if Tg.size else (np.zeros((144, 0)), None)
    r = np.linalg.matrix_rank(Tg, 1e-9)
    u, s, vt = np.linalg.svd(Tg); Qt = u[:, :r]
    Fm = np.array([rv(K) for K in F]).T                      # 144 x dimF (real coords of complex 8x8)
    Fn = Fm - Qt @ (Qt.T @ Fm)
    nrm = np.linalg.matrix_rank(Fn, 1e-8) if Fm.size else 0
    # generic rank of an invariant Majorana matrix (protection): random real combination of F
    Kg = sum(rng.normal()*K for K in F) if F else np.zeros((8, 8))
    rk = np.linalg.matrix_rank(Kg, 1e-8)
    return len(F), nrm, rk
vacua = {
    "D5  nu_R nu_R": line(0.0),
    "line t = 0.15": line(0.15),
    "line t = 0.40": line(0.40),
    "line max-entangled": line(np.pi/4),
    "lepton (x) 1_2 (nu nu + e e)": np.kron(I2, np.outer(e[3], e[3])),
    "lepton (x) (nu e + e nu)": np.kron(np.outer(f[0], f[1]) + np.outer(f[1], f[0]), np.outer(e[3], e[3])),
    "null sextet": np.kron(np.array([[0, 1], [-1, 0]]), np.outer(e[0], e[1]) - np.outer(e[1], e[0])).astype(complex),
    "real sextet": np.kron(np.array([[0, 1], [-1, 0]]), np.array([[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0]])).astype(complex),
    "cone max spread (rank 4)": None,
}
Xm = np.zeros((4, 2), complex); Xm[3, 0] = 1; Xm[0, 1] = 1
Hc = np.zeros((8, 8), complex)
for a, I, b, J in product(range(2), range(4), range(2), range(4)): Hc[idx(a, I), idx(b, J)] = Xm[J, a]*Xm[I, b]
vacua["cone max spread (rank 4)"] = Hc
print("\n== (b,c) stabiliser, fixed space, Michel normal fixed directions, protection ==")
print("  %-30s %5s %6s %7s %9s %9s | with U(1)_F: %6s %9s" % ("vacuum", "stab", "dimF", "normalF", "inv.rank", "protected", "dimF", "protected"))
for nm, H in vacua.items():
    st = stabiliser(H).shape[1]
    dF, nF, rk = michel(H)
    dF2, nF2, rk2 = michel(H, extra=U1F)
    print("  %-30s %5d %6d %7d %9d %9d | %19d %9d" % (nm, st, dF, nF, rk, 8 - rk, dF2, 8 - rk2))
print("  (normalF = 1 means only the radial direction survives: critical for EVERY PS-invariant potential)")

# ---- (d) near-U(8) test: V = -|H|^2 + a |H|^4 + b tr((HH^+)^2) + kappa |P6 H|^2, b < 0 (rank one preferred by the U(8) part) --
def V_and_G(H, a, b, kap):
    HH = H @ dag(H); x = np.trace(HH).real
    V = -x + a*x**2 + b*np.trace(HH @ HH).real + kap*np.linalg.norm(P6(H))**2
    G = -H + 2*a*x*H + 2*b*HH @ H + kap*P6(H)
    return V, G
def descend(H, a, b, kap, steps=40000, eta=0.02):
    for _ in range(steps):
        V, G = V_and_G(H, a, b, kap); H = H - eta*G; H = (H + H.T)/2
        if np.linalg.norm(G) < 1e-11: break
    return H, V_and_G(H, a, b, kap)[0], np.linalg.norm(G)
print("\n== (d) near-U(8) regime: U(8)-invariant part prefers rank one (a = 1, b = -0.5); PS-invariant split kappa |P6 H|^2 ==")
for kap in (+0.05, +0.01, -0.01, -0.05, -0.2):
    res = []
    for trial in range(6):
        H = 0.3*(rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8))); H = (H + H.T)/2
        H, V, g = descend(H, 1.0, -0.5, kap)
        sv = np.linalg.svd(H, compute_uv=False)
        res.append((V, sv, np.linalg.norm(P6(H))/np.linalg.norm(H), commutant_dim(D(H)), g))
    res.sort(key=lambda r: r[0])
    V, sv, p6, cd, g = res[0]
    print("  kappa = %+.2f: best V = %.5f  singular values %s  |P6H|/|H| = %.3f  commutant = %d  |grad| = %.1e" % (
        kap, V, np.array2string(sv[sv > 1e-6], precision=4), p6, cd, g))
    print("                 all 6 runs: V = %s, commutants = %s" % (np.array2string(np.array([r[0] for r in res]), precision=5), [r[3] for r in res]))
