# r1_parity_ops.py -- referee's own construction (11 Nov 2026). Imports nothing from the record or from p1_structure.py.
# Part A: explicit left-handed Weyl fields psi (4,2,1), chi (4bar,1,2) and their conjugates; the candidate
#         operations P, C (D-parity), CP as linear maps on W = (psi, chi, psi*, chi*) (x) spinor C^2.
# Part B: Yukawa conditions (three families) for each operation.
# Part C: an oscillator Cl(10) cross-check of B7.1's LR = Gamma_10, D = Gamma_6 Gamma_10.
# Part D: the low-degree ranks used in the bordism argument.
import os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np, itertools, sys
rng = np.random.default_rng(7)
TOL = 1e-10
allok = True
def check(name, cond, extra=""):
    global allok
    allok = allok and bool(cond)
    print(("PASS " if cond else "FAIL ") + name + ((" | " + str(extra)) if extra else "")); sys.stdout.flush()
def nrm(a): return float(np.abs(a).max()) if a.size else 0.0

# ---------------- Part A
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0, -1.0]).astype(complex)
I2 = np.eye(2); I4 = np.eye(4); I8 = np.eye(8)
eps = np.array([[0, 1], [-1, 0]], float)           # i sigma_2, real
def su_n(n):
    gens = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = 1; m[j, i] = 1; gens.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -1j; m[j, i] = 1j; gens.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        for i in range(k): m[i, i] = 1
        m[k, k] = -k; gens.append(m)
    return gens
T4 = su_n(4); tau = [s1 / 2, s2 / 2, s3 / 2]
Z8 = np.zeros((8, 8), complex)
def onW(Apsi, Achi):   # Hermitian generator acting on (psi, chi, psi*, chi*)
    out = np.zeros((32, 32), complex)
    out[0:8, 0:8] = Apsi; out[8:16, 8:16] = Achi; out[16:24, 16:24] = -Apsi.conj(); out[24:32, 24:32] = -Achi.conj()
    return out
G4 = [onW(np.kron(t, I2), np.kron(-t.conj(), I2)) for t in T4]     # psi in 4, chi in 4bar
GL = [onW(np.kron(I4, t), Z8) for t in tau]
GR = [onW(Z8, np.kron(I4, t)) for t in tau]
ALG = G4 + GL + GR
X = np.diag([1.0] * 8 + [-1.0] * 8 + [-1.0] * 8 + [1.0] * 8).astype(complex)   # fermion number on fields and conjugates
check("X commutes with su(4)+su(2)_L+su(2)_R", all(nrm(X @ g - g @ X) < TOL for g in ALG))
def blocks(d):   # d: dict (row block, col block) -> 8x8
    out = np.zeros((32, 32), complex)
    for (r, c), m in d.items(): out[8 * r:8 * r + 8, 8 * c:8 * c + 8] = m
    return out
E = np.kron(I4, eps)
# P : psi -> E chi*, chi -> E psi* (and conjugates); needs the spinor map i sigma_2 (left- to right-handed), x -> -x
MP = blocks({(0, 3): E, (1, 2): E, (2, 1): E, (3, 0): E})
MP0 = blocks({(0, 3): I8, (1, 2): I8, (2, 1): I8, (3, 0): I8})      # the same without the epsilon
# C (D-parity) : psi <-> chi, internal, no reflection
MC = blocks({(0, 1): I8, (1, 0): I8, (2, 3): I8, (3, 2): I8})
# CP : psi -> psi*, chi -> chi*, with the spinor map and x -> -x
MCP = blocks({(0, 2): I8, (2, 0): I8, (1, 3): I8, (3, 1): I8})
def inspan(m, basis):
    B = np.array([b.ravel() for b in basis]).T
    c, *_ = np.linalg.lstsq(B, m.ravel(), rcond=None)
    return nrm(B @ c - m.ravel()) < 1e-9
def classify(name, M):
    Mi = np.linalg.inv(M)
    normal = all(inspan(M @ g @ Mi, ALG) for g in ALG)
    keeps4 = all(inspan(M @ g @ Mi, G4) for g in G4)
    LtoR = all(inspan(M @ g @ Mi, GR) for g in GL); LtoL = all(inspan(M @ g @ Mi, GL) for g in GL)
    # inner or outer on su(4): the cubic invariant tr_4(A^3) of the image of h = diag(1,1,1,-3), read on the psi block
    h = T4[-1]; img = M @ onW(np.kron(h, I2), np.kron(-h.conj(), I2)) @ Mi
    A = img[0:8, 0:8].reshape(4, 2, 4, 2).trace(axis1=1, axis2=3) / 2
    cub = np.real(np.trace(A @ A @ A)) / np.real(np.trace(h @ h @ h))
    xs = "+X" if nrm(M @ X @ Mi - X) < TOL else ("-X" if nrm(M @ X @ Mi + X) < TOL else "neither")
    flips = nrm(M[0:16, 0:16]) < TOL      # maps fields to conjugate fields: chirality flips, a reflection is needed
    print("  %-4s normalises G_PS: %s | su(4) -> su(4): %s, cubic invariant ratio %+.0f (%s) | su(2)_L -> %s | "
          "M X M^-1 = %s | field -> conjugate (needs a spatial reflection): %s"
          % (name, normal, keeps4, cub, "not conjugated" if cub > 0 else "conjugated",
             "su(2)_R" if LtoR else ("su(2)_L" if LtoL else "?"), xs, flips))
    return normal, cub, LtoR, xs, flips
print("A. the operations on one family")
rP = classify("P", MP); rP0 = classify("P0", MP0); rC = classify("C", MC); rCP = classify("CP", MCP)
check("P: reflection, su(4) not conjugated, L <-> R, P X P^-1 = +X", rP == (True, 1.0, True, "+X", True) or
      (rP[0] and rP[1] > 0 and rP[2] and rP[3] == "+X" and rP[4]))
check("C (D-parity): internal, su(4) conjugated, L <-> R, C X C^-1 = -X",
      rC[0] and rC[1] < 0 and rC[2] and rC[3] == "-X" and not rC[4])
check("CP: reflection, su(4) conjugated, L and R kept, CP X CP^-1 = -X",
      rCP[0] and rCP[1] < 0 and (not rCP[2]) and rCP[3] == "-X" and rCP[4])
check("P C = CP up to a gauge element (compare actions on X and on the algebra)",
      nrm((MP0 @ MC) - MCP) < TOL)
# squares, with the spinor factor: (i sigma_2)(i sigma_2)^* = -1 for the field <-> conjugate maps
sq = lambda M, refl: (-1 if refl else 1) * (M @ M)
check("P^2 = +1 with the epsilon, (-1)^F without: the sign of P^2 is a gauge choice",
      nrm(sq(MP, True) - np.eye(32)) < TOL and nrm(sq(MP0, True) + np.eye(32)) < TOL)
gE = np.zeros((32, 32), complex)
for r in range(4): gE[8 * r:8 * r + 8, 8 * r:8 * r + 8] = E
check("the two differ by exp(i pi tau_2) in SU(2)_L x SU(2)_R, whose square is -1 on every fermion",
      nrm(MP - gE @ MP0) < TOL and nrm(gE @ gE + np.eye(32)) < TOL)
# the Z_3 and the discrete groups (modulo the gauge group and fermion parity)
z = np.diag(np.exp(2j * np.pi * np.diag(X).real / 3))
check("z = exp(2 pi i X/3): P z P^-1 = z ; C z C^-1 = z^-1 ; CP z CP^-1 = z^-1",
      nrm(MP @ z @ np.linalg.inv(MP) - z) < TOL and nrm(MC @ z @ np.linalg.inv(MC) - z @ z) < TOL and
      nrm(MCP @ z @ np.linalg.inv(MCP) - z @ z) < TOL)
def closure(gens):
    els = [np.eye(32, dtype=complex)]; front = list(els)
    while front:
        new = []
        for e in front:
            for g in gens:
                m = e @ g
                if not any(min(nrm(m - q), nrm(m + q)) < 1e-8 for q in els):   # modulo fermion parity -1
                    els.append(m); new.append(m)
        front = new
    return els
for nm, M in (("P", MP), ("C", MC), ("CP", MCP)):
    G = closure([z, M]); ab = all(min(nrm(a @ b - b @ a), nrm(a @ b + b @ a)) < 1e-8 for a in G for b in G)
    print("  group <z, %s> modulo fermion parity: order %d, abelian %s -> %s" % (nm, len(G), ab, "Z_3 x Z_2" if ab else "S_3"))
    check("<z,%s>: %s" % (nm, "Z_6 = Z_3 x Z_2" if nm == "P" else "S_3"), len(G) == 6 and (ab == (nm == "P")))
# the triplets: X of the bilinears they couple to.  psi psi Delta_L^*, chi chi Delta_R  => X(Delta_L) = X(Delta_R) = +2
def xbil(u, v):   # X charge of the bilinear u (x) v
    b = np.kron(u, v); Xb = np.kron(X, np.eye(32)) + np.kron(np.eye(32), X)
    return np.real(np.vdot(b, Xb @ b) / np.vdot(b, b))
u = np.zeros(32, complex); u[0:8] = rng.normal(size=8); v = np.zeros(32, complex); v[0:8] = rng.normal(size=8)
print("  X(psi psi) = %+.0f ; under P -> %+.0f ; under C -> %+.0f ; under CP -> %+.0f"
      % (xbil(u, v), xbil(MP @ u, MP @ v), xbil(MC @ u, MC @ v), xbil(MCP @ u, MCP @ v)))
check("P keeps X on the Majorana bilinear (Delta_L <-> Delta_R, X = +2 -> +2); C and CP invert it "
      "(Delta_L <-> Delta_R^*, Delta -> Delta^*)",
      abs(xbil(MP @ u, MP @ v) - 2) < TOL and abs(xbil(MC @ u, MC @ v) + 2) < TOL and abs(xbil(MCP @ u, MCP @ v) + 2) < TOL)
# anomaly sums per family
AL = 4 * (+1); AR = 4 * (-1)
print("  per family: sum X = %d, sum X^3 = %d, SU(4)^2 X = %d, SU(2)_L^2 X = %+d, SU(2)_R^2 X = %+d"
      % (8 - 8, 8 - 8, 2 - 2, AL, AR))
print("  Z_3 conditions without parity: 4 N = 0 mod 3. With P (odd part only): (A_L - A_R) N = 8 N = 0 mod 3. Same: N = 0 mod 3.")

# ---------------- Part B: Dirac Yukawa  L = Y_fg Phi_ab psi_fa chi_gb + c.c.  (colour contracted, spin singlet)
print("B. Yukawa conditions, three families")
def Lag(Y, Phi, psi, chi): return 2 * np.real(np.einsum("fg,ab,fa,gb->", Y, Phi, psi, chi))
def test(Yk):
    out = {}
    for nm in ("P", "C", "CP"):
        d = 0.0
        for _ in range(20):
            psi = rng.normal(size=(3, 2)) + 1j * rng.normal(size=(3, 2)); chi = rng.normal(size=(3, 2)) + 1j * rng.normal(size=(3, 2))
            Phi = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
            if nm == "P": L2 = Lag(Yk, Phi.conj().T, chi.conj(), psi.conj())      # psi -> chi*, chi -> psi*, Phi -> Phi^dag
            if nm == "C": L2 = Lag(Yk, Phi.T, chi, psi)                           # psi <-> chi, Phi -> Phi^T
            if nm == "CP": L2 = Lag(Yk, Phi.conj(), psi.conj(), chi.conj())       # all conjugated
            d = max(d, abs(L2 - Lag(Yk, Phi, psi, chi)))
        out[nm] = d < 1e-9
    return out
A = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
res = {"Hermitian": test(A + A.conj().T), "complex symmetric": test(A + A.T), "real generic": test(A.real), "generic": test(A)}
for k, v in res.items(): print("  Y %-18s invariant under: %s" % (k, ", ".join(n for n in v if v[n]) or "none"))
check("P <=> Y Hermitian; C <=> Y symmetric; CP <=> Y real",
      res["Hermitian"] == {"P": True, "C": False, "CP": False} and res["complex symmetric"] == {"P": False, "C": True, "CP": False}
      and res["real generic"] == {"P": False, "C": False, "CP": True} and not any(res["generic"].values()))

# ---------------- Part C: oscillator Cl(10)
print("C. Cl(10) from five fermionic oscillators (6-block = modes 1-3, 4-block = modes 4-5)")
a = np.array([[0, 1], [0, 0]], complex)
def mode(k):
    out = np.eye(1, dtype=complex)
    for j in range(5): out = np.kron(out, s3 if j < k else (a if j == k else I2))
    return out
Gm = []
for k in range(5):
    ak = mode(k); Gm.append(ak + ak.conj().T); Gm.append(-1j * (ak - ak.conj().T))
check("Clifford relations", all(nrm(Gm[i] @ Gm[j] + Gm[j] @ Gm[i] - 2 * (i == j) * np.eye(32)) < TOL for i in range(10) for j in range(10)))
def prod(ix):
    o = np.eye(32, dtype=complex)
    for i in ix: o = o @ Gm[i]
    return o
chi6 = (1j) ** 3 * prod(range(6)); chi4 = (1j) ** 2 * prod(range(6, 10)); chi10 = chi6 @ chi4
check("chi6, chi4, chi10 are involutions", all(nrm(c @ c - np.eye(32)) < TOL for c in (chi6, chi4, chi10)))
P16 = (np.eye(32) + chi10) / 2
# on the 16 (chi10 = +1): X = +1 on (4,2,1), -1 on (4bar,1,2), i.e. X = chi4 there; on the 16bar X = -chi4.  So X = chi4 chi10 = chi6.
LR = Gm[9]; Dp = Gm[5] @ Gm[9]
su4c = [Gm[i] @ Gm[j] for i in range(6) for j in range(i + 1, 6)]
check("LR = Gamma_10: odd (16 -> 16bar), commutes with spin(6), commutes with X = chi6",
      nrm(LR @ chi10 + chi10 @ LR) < TOL and all(nrm(LR @ t - t @ LR) < TOL for t in su4c) and nrm(LR @ chi6 - chi6 @ LR) < TOL)
check("D = Gamma_6 Gamma_10: even (16 -> 16), anticommutes with X = chi6, exchanges the two su(2) (anticommutes with chi4)",
      nrm(Dp @ chi10 - chi10 @ Dp) < TOL and nrm(Dp @ chi6 + chi6 @ Dp) < TOL and nrm(Dp @ chi4 + chi4 @ Dp) < TOL)
check("LR anticommutes with chi4 (exchanges su(2)_L and su(2)_R)", nrm(LR @ chi4 + chi4 @ LR) < TOL)
w = prod(range(10))
check("centre of Spin(10): omega^2 = -1, omega = +-i on the 16", nrm(w @ w + np.eye(32)) < TOL)

# ---------------- Part D: ranks
print("D. low-degree ranks for pi_n(MSpin ^ MO) = sum_j N_j (x) H_{n-j}(MSpin; Z_2)")
def series(gens, top):
    co = [1] + [0] * top
    for d in gens:
        for k in range(d, top + 1): co[k] += co[k - d]
    return co
top = 7
Nj = series([d for d in range(2, top + 1) if (d + 1) & d], top)
Hm = series([4, 6, 7], top)           # (A//A(1))_* = Z_2[xi_1^4, xi_2^2, xi_3, ...], valid below degree 8
pi = [sum(Nj[j] * Hm[n - j] for j in range(n + 1)) for n in range(top + 1)]
print("  N_j:", Nj, " H_j(MSpin):", Hm, " ranks:", pi)
check("degree 5: rank 1 (N_5 (x) H_0), degree 6: all 2-torsion (rank %d)" % pi[6], pi[5] == 1 and Nj[5] == 1 and Hm[5] == 0 and Nj[1] == 0)
print("ALL PASS" if allok else "SOME FAILED")
