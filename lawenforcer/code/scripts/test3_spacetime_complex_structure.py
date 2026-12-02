"""Test 3: does any spacetime datum induce a G-compatible complex structure on V = Sym^2(T*X)?
V = symmetric covariant 2-tensors at a point, base metric eta = diag(1,-1,-1,-1), DeWitt form
G_lam(h,k) = tr(eta h eta k) + lam tr(eta h) tr(eta k), lam = -1/2 (inertia (6,4)).
Lorentz action on covariant tensors: h -> Lam^{-T} h Lam^{-1}, Lie algebra: delta h = -(w^T h + h w), w in so(1,3).
For each subgroup H: centraliser z_H = {J in so(G): [J, rho(w)] = 0 for all w in h}, search for J^2 = -1 in z_H,
and the obstruction operators (Casimir eigenspaces / kernels of nilpotent generators) whose dimensions must be
even if an invariant complex structure exists (J commutes with them, hence preserves their kernels/eigenspaces).
"""
import json
import numpy as np
import scipy.optimize as opt

np.set_printoptions(precision=4, suppress=True, linewidth=150)
TOL = 1e-8
rng = np.random.default_rng(11)
eta = np.diag([1.0, -1.0, -1.0, -1.0])
LAM = -0.5
out = {}

# ---- basis of V = Sym^2(R^4) ----
pairs = [(m, n) for m in range(4) for n in range(m, 4)]
def sym_basis():
    B = []
    for (m, n) in pairs:
        E = np.zeros((4, 4))
        if m == n: E[m, m] = 1.0
        else: E[m, n] = E[n, m] = 1 / np.sqrt(2)
        B.append(E)
    return B
Bv = sym_basis()
def vec(h):                                    # coordinates of a symmetric matrix in the basis Bv (orthonormal for tr(hk))
    return np.array([np.trace(E @ h) for E in Bv])
def mat(c):
    return sum(ci * E for ci, E in zip(c, Bv))
def Gform(h, k, lam=LAM):
    return np.trace(eta @ h @ eta @ k) + lam * np.trace(eta @ h) * np.trace(eta @ k)
def gram(lam=LAM):
    return np.array([[Gform(a, b, lam) for b in Bv] for a in Bv])
G = gram()
evG = np.linalg.eigvalsh(G)
print("G_{-1/2} Gram eigenvalues:", np.round(evG, 4), "-> inertia (%d,%d)" % (np.sum(evG > 0), np.sum(evG < 0)))
Ginv = np.linalg.inv(G)

# ---- so(1,3) and its action on V ----
def gen(a, b):                                 # (w_ab)^mu_nu = delta^mu_a eta_{b nu} - delta^mu_b eta_{a nu}
    w = np.zeros((4, 4))
    for mu in range(4):
        for nu in range(4):
            w[mu, nu] = (1.0 if mu == a else 0.0) * eta[b, nu] - (1.0 if mu == b else 0.0) * eta[a, nu]
    return w
so13 = {"J1": gen(2, 3), "J2": gen(3, 1), "J3": gen(1, 2), "K1": gen(0, 1), "K2": gen(0, 2), "K3": gen(0, 3)}
assert all(np.allclose(w.T @ eta + eta @ w, 0) for w in so13.values())
def rhoV(w):                                   # matrix of h -> -(w^T h + h w) on V
    return np.array([vec(-(w.T @ E + E @ w)) for E in Bv]).T
for name, w in so13.items():
    Rw = rhoV(w)
    assert np.allclose(Rw.T @ G + G @ Rw, 0), name        # G-invariance of the action
print("Lorentz action preserves G_{-1/2}: True")

# ---- subgroups ----
v_null = np.array([1.0, 0.0, 0.0, 1.0])                        # null vector e_0 + e_3
stab_v = []
A = np.array([(w @ v_null) for w in so13.values()]).T
u, s, vt = np.linalg.svd(A)
ns = vt[int(np.sum(s > 1e-10)):]
stab_v = [sum(c * w for c, w in zip(n, so13.values())) for n in ns]
assert len(stab_v) == 3
brs = [a @ b - b @ a for a in stab_v for b in stab_v]
Ab = np.array([b.ravel() for b in brs]); u, s, vt = np.linalg.svd(Ab, full_matrices=False)
k = int(np.sum(s > 1e-10)); unip = [vt[i].reshape(4, 4) for i in range(k)]
print(f"little group of v: dim {len(stab_v)}; derived algebra (null rotations, Weyl-spinor stabiliser): dim {len(unip)}; nilpotent (N^3 = 0): {all(np.allclose(np.linalg.matrix_power(N, 3), 0) for N in unip)}")
subgroups = {
    "SO0(1,3)": list(so13.values()),
    "SO(3) (observer e_0)": [so13["J1"], so13["J2"], so13["J3"]],
    "SO(2) (observer + axis e_3)": [so13["J3"]],
    "E(2) little group of null v": stab_v,
    "Weyl-spinor stabiliser (null rotations)": unip,
}

# ---- so(G) basis ----
soG = []
for i in range(10):
    for j in range(i + 1, 10):
        M = np.zeros((10, 10)); M[i, j] = 1; M[j, i] = -1
        soG.append(M @ G)                      # (M G)^T G + G (M G) = -G M G + G M G = 0
assert all(np.allclose(X.T @ G + G @ X, 0) for X in soG) and len(soG) == 45
def null_space(M, tol=1e-9):
    u, s, vt = np.linalg.svd(M, full_matrices=True)
    r = int(np.sum(s > tol * max(1.0, s[0]))) if s.size else 0
    return vt[r:].T
def centraliser(gens, algebra):
    A = np.vstack([np.array([(Z @ Rw - Rw @ Z).ravel() for Z in algebra]).T for Rw in gens])
    ns = null_space(A)
    return [sum(c * Z for c, Z in zip(n, algebra)) for n in ns.T]
gl10 = [np.eye(10)[:, [i]] @ np.eye(10)[[j], :] for i in range(10) for j in range(10)]
def find_J(Z, starts=40):
    """search J = sum c_i Z_i with J^2 = -1; returns list of distinct solutions (by residual < 1e-10)."""
    if not Z: return []
    Zs = np.array([z.ravel() for z in Z])
    def resid(c):
        J = (c @ Zs).reshape(10, 10)
        return (J @ J + np.eye(10)).ravel()
    sols = []
    for _ in range(starts):
        c0 = rng.normal(size=len(Z))
        r = opt.least_squares(resid, c0, xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=4000)
        if np.linalg.norm(r.fun) < 1e-9:
            J = (r.x @ Zs).reshape(10, 10)
            sols.append(J)
    return sols
def tangent_dim(J, Z):
    A = np.array([(J @ z + z @ J).ravel() for z in Z]).T
    return null_space(A).shape[1]
def even_report(name, op, what):
    ev, vecs = np.linalg.eig(op)
    # kernel dim
    kd = null_space(op).shape[1]
    return kd

print("\n==== subgroup table ====")
table = {}
for name, gens in subgroups.items():
    R = [rhoV(w) for w in gens]
    Z = centraliser(R, soG)                                   # centraliser in so(G)
    E = centraliser(R, gl10)                                  # commutant End_H(V)
    sols = find_J(Z)
    print(f"\n-- H = {name}: dim h = {len(gens)}, dim End_H(V) = {len(E)}, dim centraliser in so(6,4) = {len(Z)}, complex structures found: {len(sols)}")
    entry = dict(dim_h=len(gens), dim_EndH=len(E), dim_centraliser=len(Z), n_solutions=len(sols))
    # obstruction operators: Casimir-type invariants in the associative algebra generated by rho(h), and kernels of generators
    obstr = []
    if name.startswith("SO"):
        # Casimir from the Killing form of h (B_ij = tr(ad w_i ad w_j)); abelian h: use rho(w)^2
        ad = [np.array([np.linalg.lstsq(np.array([g.ravel() for g in gens]).T, (wi @ wj - wj @ wi).ravel(), rcond=None)[0] for wj in gens]).T for wi in gens]
        Bk = np.array([[np.trace(ad[i] @ ad[j]) for j in range(len(gens))] for i in range(len(gens))])
        if np.linalg.matrix_rank(Bk, tol=1e-9) == len(gens):
            Bi = np.linalg.inv(Bk)
            Cas = sum(Bi[i, j] * R[i] @ R[j] for i in range(len(gens)) for j in range(len(gens)))
        else:
            Cas = sum(Rw @ Rw for Rw in R)
        casok = all(np.allclose(Cas @ Rw, Rw @ Cas) for Rw in R)
        ev = np.linalg.eigvals(Cas); vals, counts = np.unique(np.round(ev.real, 6), return_counts=True)
        print("   Casimir (Killing-form) commutes with rho(h):", casok, "; eigenvalues", vals, "eigenspace dims", counts,
              "-> odd-dimensional H-invariant eigenspace present:", bool(np.any(counts % 2 == 1)))
        entry["casimir"] = [[float(a), int(b)] for a, b in zip(vals, counts)]
    for i, Rw in enumerate(R):
        kd = null_space(Rw).shape[1]; kd2 = null_space(Rw @ Rw).shape[1]; rk = 10 - kd
        obstr.append((kd, kd2, rk))
    print("   per generator (dim ker, dim ker^2, rank):", obstr)
    if len(gens) > 1:
        joint_ker = null_space(np.vstack(R)).shape[1]
        print("   dim of joint kernel (H-invariants in V):", joint_ker)
        entry["joint_kernel"] = int(joint_ker)
    entry["gen_kernels"] = [list(map(int, o)) for o in obstr]
    if sols:
        tds = sorted(set(tangent_dim(Js, Z) for Js in sols))
        td = max(tds)
        print(f"   tangent dimensions found across the {len(sols)} solutions: {tds}")
        # discrete components: classify solutions by the spectrum of J restricted to the isotypic blocks -> use invariants tr(J rho(w)) and signature data
        inv = []
        for J in sols:
            # signature of the Hermitian form G(x, conj y) on the +i eigenspace, and traces against generators
            w_, V_ = np.linalg.eig(J); Lp = V_[:, np.abs(w_ - 1j) < 1e-6]
            Hm = Lp.conj().T @ G @ Lp; sgn = (int(np.sum(np.linalg.eigvalsh((Hm + Hm.conj().T) / 2) > 1e-8)))
            inv.append((sgn,) + tuple(np.round([np.trace(J @ Rw) for Rw in R], 3)))
        comps = sorted(set(inv))
        print(f"   YES: invariant compatible complex structures exist; dim of solution manifold at a solution = {td}; distinct (Hermitian sign, tr(J rho(w))) classes among {len(sols)} solutions: {comps}")
        entry.update(solution_manifold_dim=int(td), classes=[list(map(float, c)) for c in comps])
    else:
        # best residual to report
        Zs = np.array([z.ravel() for z in Z]) if Z else None
        best = np.inf
        if Z:
            for _ in range(20):
                c0 = rng.normal(size=len(Z))
                r = opt.least_squares(lambda c: ((c @ Zs).reshape(10, 10) @ (c @ Zs).reshape(10, 10) + np.eye(10)).ravel(), c0, max_nfev=2000)
                best = min(best, np.linalg.norm(r.fun))
        print(f"   NO solution found (best |J^2+1| over 20 starts = {best:.3e}); obstruction: see odd-dimensional invariant subspaces above")
        entry["best_residual"] = float(best)
    table[name] = entry
out["table"] = table

# ---- spectrum of the centraliser for the non-compact cases (all eigenvalues real => no J with J^2 = -1) ----
print("\n==== centraliser spectra (non-compact H) ====")
for name in ["E(2) little group of null v", "Weyl-spinor stabiliser (null rotations)"]:
    R = [rhoV(w) for w in subgroups[name]]
    Z = centraliser(R, soG)
    maxim = 0.0
    for _ in range(50):
        X = sum(rng.normal() * z for z in Z)
        maxim = max(maxim, np.max(np.abs(np.linalg.eigvals(X).imag)))
    # nilpotency / solvability
    brs = [a @ b - b @ a for a in Z for b in Z]
    d1 = null_space(np.array([b.ravel() for b in brs]).T).shape
    Ab = np.array([b.ravel() for b in brs]); rk1 = np.linalg.matrix_rank(Ab, tol=1e-9) if len(brs) else 0
    print(f"{name}: dim centraliser {len(Z)}; max |Im eigenvalue| over 50 random elements = {maxim:.2e}; dim [z,z] = {rk1}")
    nil = [min(k for k in range(1, 11) if np.allclose(np.linalg.matrix_power(z, k), 0, atol=1e-9)) if any(np.allclose(np.linalg.matrix_power(z, k), 0, atol=1e-9) for k in range(1, 11)) else None for z in Z]
    print(f"   nilpotency index of each centraliser basis element (None = not nilpotent): {nil}  -> every element has spectrum {{0}}: {all(n is not None for n in nil) and rk1 == 0}")
    Kall = null_space(np.vstack(R)); GKa = Kall.T @ G @ Kall
    rad = null_space(GKa)
    print(f"   V^H (H-invariants): dim {Kall.shape[1]}; radical of G|V^H: dim {rad.shape[1]} (a 1-dimensional radical is J-invariant for any G-isometry J commuting with H, impossible for J^2=-1)")
    # decomposition of V under the unipotent radical: kernels of N, N^2 for N in unip, and their G-restrictions
    for i, N in enumerate([rhoV(w) for w in unip]):
        K1 = null_space(N); K2 = null_space(N @ N)
        print(f"   null rotation {i}: dim ker N = {K1.shape[1]}, dim ker N^2 = {K2.shape[1]}, dim im N = {10 - K1.shape[1]}, N^3 = 0: {np.allclose(np.linalg.matrix_power(N, 3), 0)}")
    Nall = np.vstack([rhoV(w) for w in unip])
    K = null_space(Nall)
    GK = K.T @ G @ K
    print(f"   joint kernel V^U: dim {K.shape[1]}; G restricted to V^U has rank {np.linalg.matrix_rank(GK, tol=1e-9)} and eigenvalues {np.round(np.linalg.eigvalsh((GK+GK.T)/2), 4)}")

# ---- fact F2: the null 4-plane N_v = v (.) T*X ----
print("\n==== F2: N_v = v (.) T*X for the null covector v_a = eta_ab v^b ====")
v_cov = eta @ v_null
Nv = [vec((np.outer(v_cov, e) + np.outer(e, v_cov)) / 2) for e in np.eye(4)]
Nv = np.array(Nv).T                                            # 10 x 4
for lam in (-0.5, -1.0, -0.3, 0.0):
    Gl = gram(lam)
    ind = Nv.T @ Gl @ Nv
    print(f"lam = {lam:+.2f}: rank of the induced form on N_v = {np.linalg.matrix_rank(ind, tol=1e-9)} (0 = totally null; 1 = three-dimensional null part), 2+4lam = {2+4*lam:+.2f}")
ind = Nv.T @ G @ Nv
print("at lam=-1/2: max |G(N_v,N_v)| = %.1e ; dim N_v = %d" % (np.max(np.abs(ind)), np.linalg.matrix_rank(Nv)))
# N_v^perp / N_v
perp = null_space((G @ Nv).T)                                  # {x : G(x, N_v) = 0}
print("dim N_v^perp =", perp.shape[1])
# quotient form: restrict G to perp, kernel should be N_v; signature of the quotient
Gp = perp.T @ G @ perp
evq = np.linalg.eigvalsh((Gp + Gp.T) / 2)
print("G on N_v^perp: eigenvalues", np.round(evq, 4), "-> quotient N_v^perp/N_v has signature (%d,%d)" % (np.sum(evq > 1e-9), np.sum(evq < -1e-9)))
# E(2)-invariance of N_v and the Dirac structure L = N_v (x) C + C (w1 + i w2)
RE = [rhoV(w) for w in stab_v]
invN = max(np.linalg.norm((np.eye(10) - Nv @ np.linalg.pinv(Nv)) @ Rw @ Nv) for Rw in RE)
print("N_v is E(2)-invariant: residual %.1e" % invN)
# positive directions of the quotient: eigenvectors of Gp with positive eigenvalue, lifted
w_, W_ = np.linalg.eigh((Gp + Gp.T) / 2)
pos = perp @ W_[:, w_ > 1e-9]                                  # 10 x 2, span a complement of N_v in N_v^perp on which G > 0
# make them G-orthonormal
Gpos = pos.T @ G @ pos
Lchol = np.linalg.cholesky(Gpos); pos = pos @ np.linalg.inv(Lchol).T
wc = pos[:, 0] + 1j * pos[:, 1]
Lc = np.hstack([Nv.astype(complex), wc[:, None]])
print("L = N_v (x) C + C(w1 + i w2): dim %d, max |G(L,L)| = %.1e (isotropic), dim L ∩ conj(L) = %d" %
      (np.linalg.matrix_rank(Lc), np.max(np.abs(Lc.T @ G @ Lc)), np.linalg.matrix_rank(Lc) + np.linalg.matrix_rank(np.conj(Lc)) - np.linalg.matrix_rank(np.hstack([Lc, np.conj(Lc)]))))
invL = max(np.linalg.norm((np.eye(10) - Lc @ np.linalg.pinv(Lc)) @ Rw @ Lc) for Rw in RE)
print("L is E(2)-invariant (a Dirac structure, not a complex structure): residual %.1e" % invL)
# maximality: is L contained in a larger isotropic subspace? (5 is maximal in dim 10)
out["F2"] = dict(dimNv=int(np.linalg.matrix_rank(Nv)), quotient_signature=[int(np.sum(evq > 1e-9)), int(np.sum(evq < -1e-9))],
                 dimL=int(np.linalg.matrix_rank(Lc)), dim_L_cap_Lbar=int(np.linalg.matrix_rank(Lc) + np.linalg.matrix_rank(np.conj(Lc)) - np.linalg.matrix_rank(np.hstack([Lc, np.conj(Lc)]))))

# ---- SO(2) family: structure of the isotypic blocks and G-signatures ----
print("\n==== SO(2) case: isotypic blocks ====")
R3 = rhoV(so13["J3"])
ev, W = np.linalg.eig(R3)
for q in (0.0, 1.0, 2.0):
    idx = np.abs(np.abs(ev.imag) - q) < 1e-8
    Wq = W[:, idx]
    # real subspace spanned by real and imaginary parts
    Wr = np.hstack([Wq.real, Wq.imag]); Wr = Wr[:, np.linalg.matrix_rank(Wr) and np.abs(Wr).sum(0) > 1e-12]
    u, s, vt = np.linalg.svd(Wr, full_matrices=False); Wr = u[:, s > 1e-9]
    Gq = Wr.T @ G @ Wr; eq = np.linalg.eigvalsh((Gq + Gq.T) / 2)
    print(f"charge ±{int(q)}: real dim {Wr.shape[1]}, G signature ({np.sum(eq > 1e-9)},{np.sum(eq < -1e-9)})")
json.dump(out, open("../results/test3_numbers.json", "w"), indent=1, default=str)
print("saved ../results/test3_numbers.json")
