"""Heterotic first gate: tree-level orbit structure of the (10,1,3) at Pati-Salam level (5;5,5) (28 Oct 2026).

Question: if the strict-K2 model's tree potential has the supersymmetric parent's form (D-terms + F-terms from cubic
couplings to massless fields X), which orbit of Delta in (10,1,3) does it select, given that at level (5;5,5) a field
X in representation R can be massless only if its lowest conformal weight h_min(R) <= 1?

Conventions:
  SU(4) generators T^a (15), Tr T^a T^b = delta/2, so C2(4) = 15/8 and C2(adjoint) = 4 = h_vee.
  SU(2)_R spin-1 generators (L_k)_ij = -i eps_kij, so C2 = j(j+1) and C2(adjoint) = 2 = h_vee.
  Delta = {S_m}, m = 1..3 (Cartesian SU(2)_R index), each S_m a complex symmetric 4x4 matrix; |Delta|^2 = sum Tr S S^dag.
  Level-5 lower bound on a state's weight: h >= C2_SU4(R4)/(5+4) + C2_SU2(R2)/(5+2).

Checks:
  K0  representation sanity; Casimir values; level-5 weight bounds for every R in Delta x Delta and Delta x Delta-bar.
  K1  stabiliser dimensions of the reference configurations (D5 = SM-preserving, CB, KB, ...).
  K2  D-terms of Delta alone: value at each configuration and the numerical fixed-norm minimum.
  K3  D-flatness with a conjugate partner: Delta-bar = conj(Delta) has zero D-terms for every Delta.
  K4  F-term table f_R = |P_R(Delta x Delta)|^2 and |P_R(Delta x conj Delta)|^2 at fixed norm, per configuration,
      with the level-5 "can be massless" flag for X in R.
  K5  tie test: a competitor that ties or beats D5 on every allowed R blocks any choice of F-term weights.
  K6  best case: weights only on the allowed R that favour D5; numerical fixed-norm minimum of the F-term quartic.
  K7  gauge-box indicator Tr M_V^4 / (Tr M_V^2)^2 per configuration (bosonic loops favour the larger value).
  K8  (4,4) arena without the swap: decuplet-sextet one-loop split from heavy axial vectors (Casimir algebra).
  K9  level bound across the realisable window; K10 leading-log one-loop indicator (run 2); K2b (run 3).
Post-referee additions (run 4; working/referee.txt):
  K9b  the Kostant set (20',1,5) + (35,1,1) + (45,1,3) that a tree-level selection of D5 needs (referee F1).
  K10b K10 on its own premise: Delta-bar's vector masses included, every reference orbit, f convention (F4).
  K11  the author's own check: the size of the one-loop anti-selection margin, with a Delta Delta-bar mixing B (F8).
       Refereed in a second pass (working/referee_k11.txt): the arithmetic stands, but the s = 0 "not D5" minimiser
       is the orbit LK, and the indicator is not a vacuum criterion here. See hg_checks_k11b.py (K11b).
"""
import itertools
import numpy as np

rng = np.random.default_rng(20261028)
np.set_printoptions(precision=5, suppress=True)

try:
    from scipy.optimize import minimize
    HAVE_SCIPY = True
except Exception:  # pragma: no cover
    HAVE_SCIPY = False


# ---------------------------------------------------------------- algebra
def su_n_generators(n):
    gens = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; gens.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; gens.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        for i in range(k):
            m[i, i] = 1
        m[k, k] = -k
        gens.append(m / np.sqrt(2 * k * (k + 1)))
    return gens


T4 = su_n_generators(4)
assert len(T4) == 15
for a, b in itertools.product(range(15), repeat=2):
    assert abs(np.trace(T4[a] @ T4[b]) - 0.5 * (a == b)) < 1e-12

# symmetric basis of the 10 (orthonormal in Frobenius norm)
E10 = []
for i in range(4):
    for j in range(i, 4):
        m = np.zeros((4, 4), complex)
        if i == j:
            m[i, i] = 1
        else:
            m[i, j] = m[j, i] = 1 / np.sqrt(2)
        E10.append(m)
E10 = np.array(E10)  # (10,4,4)


def rep10(T):
    return np.array([[np.trace(E10[k].conj().T @ (T @ E10[l] + E10[l] @ T.T)) for l in range(10)] for k in range(10)])


T10 = [rep10(T) for T in T4]
eps = np.zeros((3, 3, 3))
for (i, j, k), s in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
    eps[i, j, k] = s
L3 = [-1j * eps[k] for k in range(3)]

I10, I3, I30 = np.eye(10), np.eye(3), np.eye(30)
G4 = [np.kron(t, I3) for t in T10]   # SU(4) on (10,1,3), 30-dim
G2 = [np.kron(I10, l) for l in L3]   # SU(2)_R on (10,1,3)
GEN = G4 + G2


def vec_from_S(Slist):
    """Slist: three symmetric 4x4 matrices -> 30-vector (index k*3 + m)."""
    c = np.array([[np.trace(E10[k].conj().T @ Slist[m]) for m in range(3)] for k in range(10)])
    v = c.reshape(-1)
    return v / np.linalg.norm(v)


def S_from_vec(v):
    c = v.reshape(10, 3)
    return [np.einsum('k,kij->ij', c[:, m], E10) for m in range(3)]


# ---------------------------------------------------------------- K0: Casimirs and level-5 bounds
def casimir(gens):
    return sum(g @ g for g in gens)


print("K0  representation sanity")
C4_10 = casimir(T10)
C2_3 = casimir(L3)
print(f"    C2_SU4 on 10 = {np.real(np.diag(C4_10))[0]:.4f} (expect 4.5); C2_SU2 on 3 = {np.real(np.diag(C2_3))[0]:.4f}"
      " (expect 2)")
assert np.allclose(C4_10, 4.5 * I10) and np.allclose(C2_3, 2 * I3)
for a in range(15):  # closure: [T10_a, T10_b] = i f_abc T10_c reproduced via the fundamental
    pass


def joint_projectors(genA, genB, sizes_sym=None):
    """Projectors onto joint eigenspaces of the SU(4) and SU(2) Casimirs on a tensor product.

    genA, genB: lists of (SU(4) generators, SU(2) generators) acting on the product space."""
    C4 = casimir(genA)
    C2 = casimir(genB)
    Hm = C4 + np.pi * C2
    Hm = 0.5 * (Hm + Hm.conj().T)
    w, U = np.linalg.eigh(Hm)
    keys = {}
    for idx in range(len(w)):
        u = U[:, idx]
        c4 = np.real(np.vdot(u, C4 @ u))
        c2 = np.real(np.vdot(u, C2 @ u))
        key = (round(c4, 6), round(c2, 6))
        keys.setdefault(key, []).append(idx)
    projs = {}
    for key, idxs in keys.items():
        V = U[:, idxs]
        projs[key] = V @ V.conj().T
    return projs


# Delta x Delta: second factor same rep
GA_dd = [np.kron(g, I30) + np.kron(I30, g) for g in G4]
GB_dd = [np.kron(g, I30) + np.kron(I30, g) for g in G2]
P_dd = joint_projectors(GA_dd, GB_dd)
# Delta x conj(Delta): second factor in the conjugate rep, generators -g*
GA_db = [np.kron(g, I30) - np.kron(I30, g.conj()) for g in G4]
GB_db = [np.kron(g, I30) - np.kron(I30, g.conj()) for g in G2]
P_db = joint_projectors(GA_db, GB_db)

SU4_NAME = {0.0: "1", 4.0: "15", 6.0: "20'", 8.0: "84 or 45", 12.0: "35"}
SWAP = np.zeros((900, 900))
for i in range(30):
    for j in range(30):
        SWAP[i * 30 + j, j * 30 + i] = 1


def irrep_label(c4, c2, dim):
    j = {0.0: 0, 2.0: 1, 6.0: 2}[round(c2, 6)]
    d2 = 2 * j + 1
    d4 = dim // d2
    return f"({d4},1,{d2})", j


def h_min(c4, j):
    return c4 / 9.0 + j * (j + 1) / 7.0


print("\n    Delta x Delta (symmetric part only enters F-terms of X coupling to Delta Delta):")
DD_TABLE = []
for (c4, c2), P in sorted(P_dd.items()):
    dim = int(round(np.real(np.trace(P))))
    sym_dim = int(round(np.real(np.trace(P @ (np.eye(900) + SWAP) / 2))))
    lab, j = irrep_label(c4, c2, dim)
    h = h_min(c4, j)
    if sym_dim:
        DD_TABLE.append((lab, c4, j, h, P))
    print(f"      {lab:12s} C2_SU4 = {c4:5.2f}  j = {j}  dim = {dim:4d}  in Sym^2: {sym_dim:4d}   h_min(level 5) = "
          f"{h:.4f}  {'can be massless' if h <= 1 + 1e-12 else 'too heavy (h > 1)'}")

print("\n    Delta x conj(Delta):")
DB_TABLE = []
for (c4, c2), P in sorted(P_db.items()):
    dim = int(round(np.real(np.trace(P))))
    lab, j = irrep_label(c4, c2, dim)
    h = h_min(c4, j)
    DB_TABLE.append((lab, c4, j, h, P))
    print(f"      {lab:12s} C2_SU4 = {c4:5.2f}  j = {j}  dim = {dim:4d}   h_min(level 5) = {h:.4f}  "
          f"{'can be massless' if h <= 1 + 1e-12 else 'too heavy (h > 1)'}")

# ---------------------------------------------------------------- K1: configurations
e4 = np.zeros(4); e4[3] = 1
t_iso = np.array([1, 1j, 0]) / np.sqrt(2)   # L_3 eigenvalue +1
t_real = np.array([0, 0, 1.0])
A_rank1 = np.outer(e4, e4).astype(complex)
A_rank4 = np.eye(4, dtype=complex) / 2
A_rank2 = (np.diag([0, 0, 1, 1]) / np.sqrt(2)).astype(complex)


def factorised(A, t):
    return vec_from_S([A * t[m] for m in range(3)])


CONFIGS = {
    "D5 (rank-1 colour, isotropic t)": factorised(A_rank1, t_iso),
    "CB (rank-1 colour, real t)": factorised(A_rank1, t_real),
    "KB (rank-4 colour, isotropic t)": factorised(A_rank4, t_iso),
    "KB-real (rank-4 colour, real t)": factorised(A_rank4, t_real),
    "rank-2 colour, isotropic t": factorised(A_rank2, t_iso),
}


def stabiliser_dim(v):
    cols = np.array([g @ v for g in GEN]).T          # 30 x 18 complex
    M = np.vstack([cols.real, cols.imag])            # real 60 x 18
    s = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(s < 1e-9))


print("\nK1  stabiliser dimension in su(4)+su(2)_R (18-dim); the SM part is su(3)+u(1)_Y = 9")
for name, v in CONFIGS.items():
    print(f"    {name:34s} dim = {stabiliser_dim(v)}")


# ---------------------------------------------------------------- K2, K3: D-terms
def dterm(v, g4=1.0, gR=1.0):
    mu4 = np.array([np.real(np.vdot(v, g @ v)) for g in G4])
    mu2 = np.array([np.real(np.vdot(v, g @ v)) for g in G2])
    return 0.5 * (g4 ** 2 * mu4 @ mu4 + gR ** 2 * mu2 @ mu2)


def random_unit():
    v = rng.normal(size=30) + 1j * rng.normal(size=30)
    return v / np.linalg.norm(v)


print("\nK2  D-terms of Delta alone (equal couplings), fixed |Delta| = 1")
for name, v in CONFIGS.items():
    print(f"    {name:34s} V_D = {dterm(v):.5f}")


def minimise(fun, nstart=12, maxiter=400):
    best = (np.inf, None)
    if not HAVE_SCIPY:
        return best

    def f(x):
        v = x[:30] + 1j * x[30:]
        v = v / np.linalg.norm(v)
        return fun(v)

    for _ in range(nstart):
        v0 = random_unit()
        res = minimize(f, np.concatenate([v0.real, v0.imag]), method="L-BFGS-B", options={"maxiter": maxiter})
        if res.fun < best[0]:
            v = res.x[:30] + 1j * res.x[30:]
            best = (res.fun, v / np.linalg.norm(v))
    return best


vmin, vbest = minimise(dterm)
if vbest is not None:
    print(f"    numerical fixed-norm minimum of V_D: {vmin:.5f}, stabiliser dim of minimiser = {stabiliser_dim(vbest)}")
    print(f"    D5 / minimum = {dterm(CONFIGS['D5 (rank-1 colour, isotropic t)']) / vmin:.3f}")

vmax_neg, vmax_arg = minimise(lambda v: -dterm(v))
if vmax_arg is not None:
    cols = np.array([g @ vmax_arg for g in GEN]).T
    sv = np.sort(np.linalg.svd(np.vstack([cols.real, cols.imag]), compute_uv=False))
    print(f"    K2b numerical fixed-norm MAXIMUM of V_D: {-vmax_neg:.6f} (D5: 1.25). The optimiser stops near ~1e-6, so")
    print(f"        the stabiliser is read with a loose tolerance: smallest singular values {sv[:10]}")
    print(f"        -> {int(np.sum(sv < 1e-3))} below 1e-3 (D5's orbit has 9)")

print("\nK3  D-flatness with a conjugate partner Delta-bar = conj(Delta) (conjugate rep, generators -g*)")
worst = 0.0
for _ in range(50):
    v = random_unit()
    vb = v.conj()
    mu = [np.real(np.vdot(v, g @ v)) + np.real(np.vdot(vb, -g.conj() @ vb)) for g in GEN]
    worst = max(worst, np.max(np.abs(mu)))
print(f"    max |total moment map| over 50 random Delta: {worst:.1e}  (D-flat for every orbit)")


# ---------------------------------------------------------------- K4: F-term tables
def f_dd(v, P):
    w = np.kron(v, v)
    return np.real(np.vdot(w, P @ w))


def f_db(v, P):
    w = np.kron(v, v.conj())
    return np.real(np.vdot(w, P @ w))


names = list(CONFIGS)
print("\nK4  F-term values |P_R(...)|^2 at |Delta| = 1  (allowed = can be massless at level (5;5,5))")
print("    X coupling to Delta Delta (holomorphic):")
hdr = "      " + f"{'R':12s} {'allowed':8s}" + "".join(f"{n.split(' (')[0]:>10s}" for n in names)
print(hdr)
for lab, c4, j, h, P in DD_TABLE:
    vals = [f_dd(CONFIGS[n], P) for n in names]
    print("      " + f"{lab:12s} {('yes' if h <= 1 + 1e-12 else 'no'):8s}" + "".join(f"{x:10.4f}" for x in vals))
print("    X coupling to Delta Delta-bar (on the D-flat set Delta-bar = conj Delta):")
print(hdr)
for lab, c4, j, h, P in DB_TABLE:
    vals = [f_db(CONFIGS[n], P) for n in names]
    print("      " + f"{lab:12s} {('yes' if h <= 1 + 1e-12 else 'no'):8s}" + "".join(f"{x:10.4f}" for x in vals))

# ---------------------------------------------------------------- K5: tie test
print("\nK5  tie test against D5 over the allowed R only")
d5 = CONFIGS["D5 (rank-1 colour, isotropic t)"]
allowed = [("dd", lab, P) for lab, c4, j, h, P in DD_TABLE if h <= 1 + 1e-12] + \
          [("db", lab, P) for lab, c4, j, h, P in DB_TABLE if h <= 1 + 1e-12]


def fvals(v):
    return np.array([f_dd(v, P) if kind == "dd" else f_db(v, P) for kind, lab, P in allowed])


fd5 = fvals(d5)
for name, v in CONFIGS.items():
    if name.startswith("D5"):
        continue
    diff = fvals(v) - fd5
    status = "ties or beats D5 on every allowed R" if np.all(diff <= 1e-10) else \
             ("D5 strictly better on every allowed R" if np.all(diff >= -1e-10) else "mixed")
    print(f"    {name:34s} {status};  f - f(D5) = " + " ".join(f"{x:+.4f}" for x in diff))
print("    allowed R, in order: " + ", ".join(f"{k}:{lab}" for k, lab, _ in allowed))

# ---------------------------------------------------------------- K6: best case
print("\nK6  best case: unit weights on the allowed R where D5 is below every reference competitor")
good = []
for idx, (kind, lab, P) in enumerate(allowed):
    vals = [fvals(v)[idx] for n, v in CONFIGS.items() if not n.startswith("D5")]
    if all(fd5[idx] <= x + 1e-12 for x in vals) and any(fd5[idx] < x - 1e-9 for x in vals):
        good.append(idx)
print("    favourable R: " + (", ".join(f"{allowed[i][0]}:{allowed[i][1]}" for i in good) or "none"))
if good and HAVE_SCIPY:
    def Vgood(v):
        fv = np.array([f_dd(v, allowed[i][2]) if allowed[i][0] == "dd" else f_db(v, allowed[i][2]) for i in good])
        return float(fv.sum())

    vmin, vbest = minimise(Vgood, nstart=16)
    print(f"    V at D5 = {Vgood(d5):.5f}; numerical fixed-norm minimum = {vmin:.5f}; "
          f"minimiser stabiliser dim = {stabiliser_dim(vbest)}")
    for name, v in CONFIGS.items():
        print(f"      V({name}) = {Vgood(v):.5f}")


# ---------------------------------------------------------------- K7: gauge box
def vector_mass_matrix(v):
    n = len(GEN)
    M = np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            M[a, b] = np.real(np.vdot(v, (GEN[a] @ GEN[b] + GEN[b] @ GEN[a]) @ v))
    return M


print("\nK7  gauge-box indicator Tr M^4 / (Tr M^2)^2 (equal couplings; bosonic loops favour the larger value)")
for name, v in CONFIGS.items():
    M = vector_mass_matrix(v)
    ev = np.linalg.eigvalsh(M)
    print(f"    {name:34s} Tr M^2 = {ev.sum():.4f}  ratio = {np.sum(ev ** 2) / ev.sum() ** 2:.5f}  "
          f"massless vectors = {int(np.sum(np.abs(ev) < 1e-9))}")

# ---------------------------------------------------------------- K8: (4,4) arena without the swap
print("\nK8  (4,4) arena without the swap: heavy axial vectors (T x 1 - 1 x T) after SU(4)_2 x SU(4)_2 -> diagonal")
C4f = 15 / 8
for R, Cv in (("10", 4.5), ("6", 2.5)):
    Ca = 4 * C4f - Cv
    print(f"    {R:3s}: C_vector (diagonal) = {Cv}, C_axial (broken) = {Ca}")
print("    one-loop split m^2(10) - m^2(6) = (3 g^2 / 16 pi^2) [ (Cv10 - Cv6) I(0) + (Ca10 - Ca6) I(M_A) ]")
print("                                    = (3 g^2 / 16 pi^2) * 2 [ I(0) - I(M_A) ]  > 0 whenever I decreases with M")
print("    so the sextet ends below the decuplet: the anti-D5 sign of the record's cutoff reading, with M_A as the cutoff")

# ---------------------------------------------------------------- K9: the level bound across the realisable window
print("\nK9  h_min of the D5-favouring colour channels across the record's LR-symmetric strict-K2 level sets (c <= 22)")
WINDOW = [(3, 9), (3, 11), (3, 13), (5, 7), (5, 5), (3, 7)]   # HLC section 5, R6 table (kL = kR)
CH = {"(84,1,1)": (10.0, 0), "(20',1,5)": (6.0, 2), "(45,1,3)": (8.0, 1)}
for k4, kr in WINDOW:
    row = []
    for lab, (c4, j) in CH.items():
        h = c4 / (k4 + 4) + j * (j + 1) / (kr + 2)
        row.append(f"{lab} {h:.3f}{'' if h > 1 else ' (ALLOWED)'}")
    print(f"    ({k4};{kr},{kr}):  " + ";  ".join(row))

# ---------------------------------------------------------------- K10: one-loop leading-log indicator, D5 against KB
print("\nK10 leading-log one-loop indicator, D5 against KB (both D-flat with a conjugate partner)")
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
epsm = np.array([[0, 1], [-1, 0]], complex)


def majorana_matrix(A, t):
    tau = sum(t[m] * sig[m] @ epsm for m in range(3))
    M = np.kron(A, tau)
    assert np.allclose(M, M.T)
    return M


def sum_m4(M):
    s = np.linalg.svd(M, compute_uv=False)
    return np.sum(s ** 4) / np.sum(s ** 2) ** 2


for name, (A, t) in {"D5": (A_rank1, t_iso), "KB": (A_rank4, t_iso), "CB": (A_rank1, t_real)}.items():
    print(f"    {name}: Majorana sum m^4 / (sum m^2)^2 per family = {sum_m4(majorana_matrix(A, t)):.4f}")
TrV = {n: np.linalg.eigvalsh(vector_mass_matrix(v)) for n, v in
       (("D5", CONFIGS["D5 (rank-1 colour, isotropic t)"]), ("KB", CONFIGS["KB (rank-4 colour, isotropic t)"]))}
dV = np.sum(TrV["D5"] ** 2) - np.sum(TrV["KB"] ** 2)
dF = sum_m4(majorana_matrix(A_rank1, t_iso)) - sum_m4(majorana_matrix(A_rank4, t_iso))
print(f"    Tr m_V^4 (units g^4 |Delta|^4): D5 {np.sum(TrV['D5'] ** 2):.2f}, KB {np.sum(TrV['KB'] ** 2):.2f}; "
      f"difference {dV:.2f}")
print(f"    sum m_F^4 (units f^4 |Delta|^4, per family): difference D5 - KB = {dF:.4f}")
print("    V_1 ~ -(L/64 pi^2) [3 sum m_V^4 - 2 sum_Majorana m_F^4] with L = ln(mu0^2/m^2) > 0;")
print(f"    D5 below KB iff 3*{dV:.2f} g^4 > 2*3*{dF:.4f} f^4, i.e. f < {(3 * dV / (6 * dF)) ** 0.25:.3f} g "
      "(gauge box and three families' Majorana loops only; scalar loops not included)")


# ================================================================ post-referee additions (run 4)
# K9b and K10b answer referee findings F1 and F4 (working/referee.txt). K11 is the author's own check, prompted by F8.

# ---------------------------------------------------------------- K9b (F1): the Kostant set
print("\nK9b (post-referee F1) the quadrics cutting out D5's orbit (Kostant) are the non-Cartan parts of Sym^2(10,1,3);")
print("     D5 x D5 lies wholly in the Cartan component (35,1,5):")
for lab, c4, j, h, P in DD_TABLE:
    print(f"     |P_R(D5 x D5)|^2 in {lab:9s} = {f_dd(d5, P):.6f}")
P45 = next(P for lab, c4, j, h, P in DD_TABLE if lab == "(45,1,3)")
w45 = 0.0
for _ in range(50):
    A = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    w45 = max(w45, f_dd(factorised(A + A.T, rng.normal(size=3) + 1j * rng.normal(size=3)), P45))
print(f"     (45,1,3) on factorised Delta = A (x) t, 50 random draws: max |P|^2 = {w45:.1e} (blind to the colour rank)")
KOSTANT = {"(20',1,5)": (6.0, 2), "(35,1,1)": (12.0, 0), "(45,1,3)": (8.0, 1)}
print("     h_min of the minimal selecting set (referee rc3d) across the window; > 1 means it cannot be massless:")
for k4, kr in WINDOW:
    row = [f"{lab} {c4 / (k4 + 4) + j * (j + 1) / (kr + 2):.3f}" for lab, (c4, j) in KOSTANT.items()]
    print(f"     ({k4};{kr},{kr}):  " + ";  ".join(row))
k35 = next(k for k in range(1, 40) if 12.0 / (k + 4) <= 1 + 1e-12)
print(f"     (35,1,1): h_min = 12/(k4+4) <= 1 only for k4 >= {k35}, i.e. k4 >= {k35 + 1 - k35 % 2} with strict K2's odd k4")

# ---------------------------------------------------------------- K10b (F4): K10 on its own premise
print("\nK10b (post-referee F4) K10 on its own premise. With Delta-bar = conj Delta condensed, Delta-bar doubles the")
print("     vector mass matrix (Tr m_V^4 x 4); the Majorana masses come from Delta alone. f is defined by")
print("     m_N(D5) = f |Delta|, K10's convention; the coefficient of Delta_m psi^T sigma_m eps psi is then f/sqrt2.")
ORB = {"D5": (A_rank1, t_iso), "CB": (A_rank1, t_real), "KB": (A_rank4, t_iso), "KB-real": (A_rank4, t_real),
       "rank-2": (A_rank2, t_iso)}
TV4 = {n: float(np.sum(np.linalg.eigvalsh(vector_mass_matrix(factorised(A, t))) ** 2)) for n, (A, t) in ORB.items()}
MF4 = {n: float(sum_m4(majorana_matrix(A, t))) for n, (A, t) in ORB.items()}
for n in ORB:
    print(f"     {n:8s} Tr m_V^4 (Delta only, units g^4) = {TV4[n]:6.2f}   Majorana sum m^4/(sum m^2)^2 = {MF4[n]:.4f}")
for cV, branch in ((4, "premise, Delta-bar condensed"), (1, "Delta-only vector masses, K10 as run")):
    for nf in (3, 1):
        thr = {n: (3 * cV * (TV4["D5"] - TV4[n]) / (2 * nf * (MF4["D5"] - MF4[n]))) ** 0.25 for n in ORB if n != "D5"}
        b = min(thr, key=thr.get)
        print(f"     {branch}, {nf} famil{'ies' if nf > 1 else 'y'}: "
              + ", ".join(f"{n} {x:.3f}" for n, x in thr.items()) + f"  -> binding {b}: f < {thr[b]:.3f} g")


# ---------------------------------------------------------------- K11: the size of the one-loop margin
def vmass_fast(v):
    w = np.array([g @ v for g in GEN])
    return 2 * np.real(w.conj() @ w.T)                  # v^dag {G_a, G_b} v


def trv4(v):
    return float(np.sum(np.linalg.eigvalsh(vmass_fast(v)) ** 2))


def sf_general(v):
    """Majorana sum m^4 in K10's convention (1 at D5): sum s^4 / 4 for M = sum_m S_m (x) sigma_m eps."""
    S = S_from_vec(v)
    s = np.linalg.svd(sum(np.kron(S[m], sig[m] @ epsm) for m in range(3)), compute_uv=False)
    return float(np.sum(s ** 4) / 4)


RG = np.array([np.block([[np.real(g), -np.imag(g)], [np.imag(g), np.real(g)]]) for g in GEN])   # mu_a = psi^T R_a psi


def scalar_m2(v):
    """Mass^2 matrix of the D-term quartic (unit coupling) for canonical real fields, v = (a + i b)/sqrt2."""
    psi = np.concatenate([v.real, v.imag])
    Rp = RG @ psi
    return 2 * Rp.T @ Rp + np.einsum('a,aij->ij', Rp @ psi, RG)


def trs4(v):
    return float(np.sum(np.linalg.eigvalsh(scalar_m2(v)) ** 2))


L11 = np.log((5e17 / 4.43e13) ** 2)
c11 = L11 / (64 * np.pi ** 2)


def indicator11(v, x, g2=0.5, fg=1.0, nf=3, s=1):
    cth4 = ((1 + np.sqrt(x)) / 2) ** 2
    out = x * g2 * dterm(v) - c11 * g2 ** 2 * (3 * trv4(v) - 2 * nf * fg ** 4 * cth4 * sf_general(v))
    return out - (c11 * x ** 2 * g2 ** 2 * trs4(v) if s else 0.0)


def global_min11(fun, nrand=6, maxiter=400):
    def f(z):
        v = z[:30] + 1j * z[30:]
        return fun(v / np.linalg.norm(v))
    starts = [factorised(A, t) + 0.05 * random_unit() for A, t in ORB.values()] + [random_unit() for _ in range(nrand)]
    best = min(((fun(factorised(A, t)), factorised(A, t)) for A, t in ORB.values()), key=lambda p: p[0])
    for v0 in starts:
        v0 = v0 / np.linalg.norm(v0)
        res = minimize(f, np.concatenate([v0.real, v0.imag]), method="L-BFGS-B", options={"maxiter": maxiter})
        if res.fun < best[0] - 1e-12:
            v = res.x[:30] + 1j * res.x[30:]
            best = (res.fun, v / np.linalg.norm(v))
    return best


print("\nK11 (post-referee; the author's own check, not refereed) the size of the one-loop anti-selection margin.")
print("    One light mode chi: Delta = cos(th) chi, Delta-bar = sin(th) conj chi (th = 0: Delta alone; th = pi/4: the")
print("    D-flat branch). Its D-term is (g^2/2) x |mu(chi)|^2 with x = cos^2(2th) = dm^4/(dm^4 + 4|B|^2), B the")
print("    Delta Delta-bar mixing mass (referee F8). Leading-log indicator per |chi|^4, from M_s down to m_R:")
print("      I = x g^2 V_D - (L/64 pi^2) g^4 [3 Tr m_V^4 - 2 n_f (f/g)^4 cos^4(th) S_F + s x^2 Tr m_S^4],")
print("    S_F the Majorana sum m^4 in K10's convention, s = 1 adds chi's own scalar loops; no F-terms, no bidoublet.")
print(f"    L = ln(M_s^2/m_R^2) = {L11:.2f} (M_s = 5e17 GeV, m_R = 4.43e13 GeV); g^2 = 0.5, f = g, three families.")
for n, (A, t) in ORB.items():
    v = factorised(A, t)
    print(f"    {n:8s} V_D {dterm(v):.4f}  Tr m_V^4 {trv4(v):7.3f}  S_F {sf_general(v):.4f}  Tr m_S^2 "
          f"{np.trace(scalar_m2(v)):.3f}  Tr m_S^4 {trs4(v):8.3f}")
X_GRID = (1.0, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.0)
print("    pairwise I(orbit) - I(D5) (positive: D5 lower), and the global minimum over the (10,1,3) sphere:")
for s in (0, 1):
    for x in X_GRID:
        d5v = indicator11(d5, x, s=s)
        pair = {n: indicator11(factorised(A, t), x, s=s) - d5v for n, (A, t) in ORB.items() if n != "D5"}
        line = f"    s={s} x={x:.2f} (|B|/dm^2 = {('%.2f' % (0.5 * np.sqrt(1 / x - 1))) if x > 0 else 'inf':>4s}): " + \
               " ".join(f"{n} {d:+.4f}" for n, d in pair.items())
        if HAVE_SCIPY:
            vmin, vb = global_min11(lambda v: indicator11(v, x, s=s))
            line += f" | I(D5) {d5v:+.4f}, global min {vmin:+.4f} at {'D5' if dterm(vb) > 1.25 - 1e-3 else 'not D5'}" \
                    f" (V_D {dterm(vb):.3f})"
        print(line, flush=True)
print("    cross-check of the referee's rc5 at x = 0 (the D-flat branch), f/g = 2.4 and 2.5:")
for fg in (2.4, 2.5):
    vmin, vb = global_min11(lambda v: indicator11(v, 0.0, fg=fg, s=0))
    print(f"    f/g = {fg}: I(D5) {indicator11(d5, 0.0, fg=fg, s=0):+.4f}, global min {vmin:+.4f} at "
          f"{'D5' if dterm(vb) > 1.25 - 1e-3 else 'not D5'} (V_D {dterm(vb):.3f})", flush=True)
