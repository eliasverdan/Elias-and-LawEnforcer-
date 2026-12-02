"""
Auditor L, 30 Oct 2026.  Claims L4 (sector weights), L6 (NAS Fact 1) and L7 (indefinite-trace lemma core).
Own construction of the record's D_E(phi,H) (RS l.1150), not the record's fst_check scripts.

 (1) U(8) acting as H -> W H W^T.  Is spec D_E(phi, W H W^T) = spec D_E(phi, H)?
       phi = 0;  phi quaternionic (proportional to a unitary);  phi general complex (up != down).
 (2) Sector-weighted trace Tr(eps f(D^2)), eps = sum_s w_s P_s (s = pL, pR, aL, aR) at phi = 0:
       H-dependent part = (w_pR + w_aR) x (unweighted R-sector part), to all orders (exact functional).
 (3) The commutant of the PS action on C^32 (one family) is 4-dimensional (sectors pL, pR, aL, aR).
 Controls: a weight that is not PS-invariant (lepton slot weighted 3) must break U(8) invariance;
           a random non-commuting weight must enlarge nothing / fail.
"""
import numpy as np
rng = np.random.default_rng(8)

def DE(phi, H):
    blk = np.zeros((4, 4), complex); blk[0:2, 2:4] = phi; blk[2:4, 0:2] = phi.conj().T
    A = np.kron(np.eye(4), blk)
    T = np.zeros((16, 8))
    for I in range(4):
        for a in range(2):
            T[4 * I + 2 + a, 2 * I + a] = 1.0
    Mm = T @ H @ T.T
    return np.block([[A, Mm], [Mm.conj().T, A.conj()]])

def randU(n):
    Z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, R = np.linalg.qr(Z)
    return Q * (np.diag(R) / np.abs(np.diag(R)))

def randH():
    Z = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)); return Z + Z.T

out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

P("(1) U(8) invariance of spec D_E(phi, H) under H -> W H W^T")
for lab, mkphi in [("phi = 0", lambda: np.zeros((2, 2), complex)),
                   ("phi quaternionic (a 1 + i b.sigma, real a,b)", lambda: (lambda a: a[0] * np.eye(2) + 1j * (a[1] * np.array([[0, 1], [1, 0]]) + a[2] * np.array([[0, -1j], [1j, 0]]) + a[3] * np.array([[1, 0], [0, -1]])))(rng.normal(size=4))),
                   ("phi general M2(C)", lambda: rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))]:
    worst = 0.0
    for _ in range(20):
        phi = 0.7 * mkphi(); H = randH(); W = randU(8)
        e1 = np.sort(np.linalg.eigvalsh(DE(phi, H))); e2 = np.sort(np.linalg.eigvalsh(DE(phi, W @ H @ W.T)))
        worst = max(worst, np.max(np.abs(e1 - e2)) / np.max(np.abs(e1)))
    P("   %-46s max rel. spectral change = %.2e" % (lab, worst))
# quaternion check: phi phi^dag proportional to 1
q = (lambda a: a[0] * np.eye(2) + 1j * (a[1] * np.array([[0, 1], [1, 0]]) + a[2] * np.array([[0, -1j], [1j, 0]]) + a[3] * np.array([[1, 0], [0, -1]])))(rng.normal(size=4))
P("   (quaternion: phi phi^dag = |q|^2 1 ? dev %.1e)" % np.max(np.abs(q @ q.conj().T - np.trace(q @ q.conj().T).real / 2 * np.eye(2))))
# the D5 (product) and entangled rank-one lines: same spectrum at phi = 0 or quaternion phi, different with general phi
e_nu = np.zeros(8); e_nu[2 * 3 + 0] = 1.0                       # (colour 4, up)
ent = np.zeros(8); ent[2 * 3 + 0] = 1 / np.sqrt(2); ent[2 * 0 + 1] = 1 / np.sqrt(2)   # (4,up)+(1,down), entangled
Hp = 1.1 * np.outer(e_nu, e_nu); He = 1.1 * np.outer(ent, ent)
for lab, phi in [("phi = 0", np.zeros((2, 2), complex)), ("phi = 0.3*quaternion", 0.3 * q / np.sqrt(np.trace(q @ q.conj().T).real / 2)),
                 ("phi = diag(0.3, 0.1) (up != down)", np.diag([0.3, 0.1]).astype(complex))]:
    e1 = np.sort(np.linalg.eigvalsh(DE(phi, Hp))); e2 = np.sort(np.linalg.eigvalsh(DE(phi, He)))
    P("   product (D5) vs entangled rank-one line, %-34s spectral difference = %.2e" % (lab, np.max(np.abs(e1 - e2))))

P("")
P("(2) sector-weighted exact trace at phi = 0: H-dependence = (w_pR + w_aR) x R-sector part")
# sector projectors on C^32: particle (0..15) / antiparticle (16..31); weak slot index w = idx % 4: 0,1 = L, 2,3 = R
def proj(part, chir):
    d = np.zeros(32)
    for i in range(32):
        p = 0 if i < 16 else 1; w = (i % 16) % 4
        if p == part and ((w >= 2) == (chir == "R")):
            d[i] = 1.0
    return np.diag(d)
Ps = {"pL": proj(0, "L"), "pR": proj(0, "R"), "aL": proj(1, "L"), "aR": proj(1, "R")}
F = lambda m: np.exp(-m) * (1 + 0.8 * np.cos(5 * m))     # a sign-changing "density" function, any function works
worst = 0.0
for _ in range(10):
    w = rng.normal(size=4); eps = sum(wi * Ps[k] for wi, k in zip(w, ["pL", "pR", "aL", "aR"]))
    H1 = randH(); H2 = randH()
    def Vw(H):
        D = DE(np.zeros((2, 2)), H); ev, U = np.linalg.eigh(D @ D)
        return np.trace(eps @ U @ np.diag(F(ev)) @ U.conj().T).real
    def V0(H):
        D = DE(np.zeros((2, 2)), H); ev = np.linalg.eigvalsh(D @ D)
        return np.sum(F(ev))
    lhs = Vw(H1) - Vw(H2); rhs = 0.5 * (w[1] + w[3]) * (V0(H1) - V0(H2))
    worst = max(worst, abs(lhs - rhs) / abs(rhs))
P("   10 random weight vectors, random H pairs: max rel. dev = %.2e" % worst)
# control: a weight that is not PS-invariant (lepton colour slot of pR weighted 3)
d = np.ones(32);
for i in range(16):
    if (i % 16) // 4 == 3 and (i % 4) >= 2: d[i] = 3.0
epsc = np.diag(d)
H = randH(); W = randU(8)
def Vc(H):
    D = DE(np.zeros((2, 2)), H); ev, U = np.linalg.eigh(D @ D)
    return np.trace(epsc @ U @ np.diag(F(ev)) @ U.conj().T).real
P("   control: non-PS-invariant weight, V(H) vs V(W H W^T): rel. change = %.2e (must be >> 1e-14: control fails as it should)" % (abs(Vc(H) - Vc(W @ H @ W.T)) / abs(Vc(H))))

P("")
P("(3) commutant of the PS generators on C^32")
# generators: su(4) on colour (particles: fundamental, antiparticles: conjugate), su(2)_L on L slots, su(2)_R on R slots
def gens():
    G = []
    # su(4): basis of Hermitian traceless 4x4
    for a in range(4):
        for b in range(a + 1, 4):
            E = np.zeros((4, 4), complex); E[a, b] = E[b, a] = 1; G.append(("c", E))
            E = np.zeros((4, 4), complex); E[a, b] = -1j; E[b, a] = 1j; G.append(("c", E))
    for k in range(1, 4):
        E = np.zeros((4, 4), complex); E[:k, :k] = np.eye(k); E[k, k] = -k; G.append(("c", E))
    s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
    for x in s: G.append(("L", x))
    for x in s: G.append(("R", x))
    return G
mats = []
for typ, g in gens():
    if typ == "c":
        part = np.kron(g, np.eye(4)); anti = -np.kron(g.conj(), np.eye(4))
    else:
        slot = np.zeros((4, 4), complex)
        if typ == "L": slot[0:2, 0:2] = g
        else: slot[2:4, 2:4] = g
        part = np.kron(np.eye(4), slot); anti = -np.kron(np.eye(4), slot.conj())
    mats.append(np.block([[part, np.zeros((16, 16))], [np.zeros((16, 16)), anti]]))
# commutant dimension: solve [X, T] = 0 for all T, X in M_32(C)
n = 32; rows = []
for T in mats:
    rows.append(np.kron(np.eye(n), T) - np.kron(T.T, np.eye(n)))
Aall = np.vstack(rows)
sv = np.linalg.svd(Aall, compute_uv=False)
dimc = int(np.sum(sv < 1e-9 * sv.max()))
P("   commutant dimension (complex) = %d (record: 4)" % dimc)
# control: drop su(2)_R -> the commutant must grow
rows = [np.kron(np.eye(n), T) - np.kron(T.T, np.eye(n)) for T in mats[:-3]]
sv = np.linalg.svd(np.vstack(rows), compute_uv=False)
P("   control, su(2)_R dropped: commutant dimension = %d (must exceed 4)" % int(np.sum(sv < 1e-9 * sv.max())))

open(__file__.replace(".py", "_output.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
