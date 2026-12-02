"""rp2: referee checks for Props 3.2(ii), 3.3, 3.4, 4.1, 4.3, 4.4, Thm 4.5, Cor 4.6, Prop 5.4 (spinor side).

Own realisation: Cl(6,0) on C^8 (Hermitian gammas), Cl(0,4) on C^4 (anti-Hermitian gammas),
graded tensor product Gamma_a = g_a (x) 1, Gamma_{6+b} = chi_6 (x) f_b.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from functools import reduce
from scipy.linalg import null_space

rng = np.random.default_rng(11)
s0 = np.eye(2, dtype=complex); s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex)
kron = lambda *a: reduce(np.kron, a)

def euclid_gammas(n):   # 2n Hermitian gammas on C^(2^n), squares +1
    G = []
    for k in range(n):
        pre = [s3]*k; post = [s0]*(n-k-1)
        G.append(kron(*(pre + [s1] + post)))
        G.append(kron(*(pre + [s2] + post)))
    return G
def chirality(G):
    n = len(G)//2
    c = (-1j)**n * reduce(np.matmul, G)
    assert np.allclose(c @ c, np.eye(c.shape[0]))
    return c

g6 = euclid_gammas(3); chi6 = chirality(g6)
g4e = euclid_gammas(2); chi4 = chirality(g4e)
f4 = [1j*g for g in g4e]          # anti-Hermitian, square -1
I8, I4 = np.eye(8), np.eye(4)
Gam = [np.kron(g, I4) for g in g6] + [np.kron(chi6, f) for f in f4]
etaV = np.diag([1.]*6 + [-1.]*4)
ok = all(np.allclose(Gam[i] @ Gam[j] + Gam[j] @ Gam[i], 2*etaV[i, j]*np.eye(32)) for i in range(10) for j in range(10))
print("Clifford relations {G_i,G_j} = 2 eta_ij, eta=(6,4):", ok)
gF = np.kron(chi6, chi4)
prod = reduce(np.matmul, Gam)
ph = np.trace(gF.conj().T @ prod)/32
print("gamma_F = chi6 x chi4 proportional to product of all gammas:", np.allclose(prod, ph*gF), " phase", np.round(ph, 6))
print("Hermiticity: V_+ gammas Hermitian:", all(np.allclose(G, G.conj().T) for G in Gam[:6]),
      "; V_- gammas anti-Hermitian:", all(np.allclose(G, -G.conj().T) for G in Gam[6:]))

# spin representation rho(X) = 1/4 sum_ij (eta X)_ij Gamma^i Gamma^j
Gup = [etaV[i, i]*Gam[i] for i in range(10)]
def rho(X):
    B = etaV @ X
    return 0.25*sum(B[i, j]*Gup[i] @ Gup[j] for i in range(10) for j in range(10))
def so_basis():
    out = []
    for a in range(10):
        for b in range(a+1, 10):
            M = np.zeros((10, 10)); M[a, b] = 1; M[b, a] = -1
            out.append(((a, b), etaV @ M))
    return out
SB = so_basis()
X = SB[3][1]; ok = all(np.allclose(rho(X) @ Gam[k] - Gam[k] @ rho(X), sum(X[i, k]*Gam[i] for i in range(10))) for k in range(10))
print("[rho(X), Gamma_k] = Gamma(X e_k):", ok)
herm = []
for (a, b), X in SB:
    R = rho(X)
    same = (a < 6) == (b < 6)
    herm.append((same, np.allclose(R, -R.conj().T), np.allclose(R, R.conj().T)))
print("Prop 3.2(ii): same-block bivectors anti-Hermitian:", all(ah for s, ah, h in herm if s),
      "; mixed bivectors Hermitian:", all(h for s, ah, h in herm if not s))
# faithfulness of rho on so(6,4)
Rm = np.array([np.concatenate([rho(X).real.ravel(), rho(X).imag.ravel()]) for _, X in SB])
print("rho faithful (rank of 45 images):", np.linalg.matrix_rank(Rm))

# ---------- Prop 4.1: real structures and KO-dimension for all four branches, both conventions
def gammas_pq(p, q):
    G = euclid_gammas(5)                 # 10 Hermitian on C^32
    return [G[i] if i < p else 1j*G[i] for i in range(10)]
import itertools
def clifford_products(Gs):
    n = Gs[0].shape[0]
    out = []
    for k in range(len(Gs)+1):
        for I in itertools.combinations(range(len(Gs)), k):
            M = np.eye(n, dtype=complex)
            for i in I:
                M = M @ Gs[i]
            out.append((I, M))
    return out
def real_structures(Gs):
    """Antilinear J = U o conj with J Gamma_i J^-1 = eps Gamma_i, i.e. U conj(Gamma_i) = eps Gamma_i U.
    Intertwiners are obtained by averaging over the Clifford group (exact projector);
    the dimension of the intertwiner space is the rank of the projector."""
    n = Gs[0].shape[0]
    res = {}
    gam = chirality_general(Gs)
    prods = clifford_products(Gs)
    for eps in (+1, -1):
        def proj(M):
            acc = np.zeros((n, n), complex)
            for I, GI in prods:
                src = GI.conj()
                acc += (eps**len(I))*GI @ M @ np.linalg.inv(src)
            return acc/len(prods)
        # dimension of intertwiner space: rank of the projector on a few random inputs
        imgs = [proj(rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))) for _ in range(3)]
        dim = np.linalg.matrix_rank(np.array([x.ravel() for x in imgs]), tol=1e-8)
        U = imgs[0]
        U = U/np.sqrt(np.abs(np.trace(U @ U.conj().T))/n)
        assert all(np.allclose(U @ G.conj(), eps*G @ U) for G in Gs)
        J2 = U @ U.conj()
        s_J2 = np.real(np.trace(J2))/n
        comm = U @ gam.conj() @ np.linalg.inv(U)
        s_g = np.real(np.trace(comm @ gam))/n
        res[eps] = (dim, round(s_J2, 6), round(s_g, 6))
    return res
def chirality_general(Gs):
    c = reduce(np.matmul, Gs)
    c2 = c @ c
    lam = c2[0, 0]
    return c/np.sqrt(lam)
KO = {(1, 1): 0, (-1, -1): 2, (-1, 1): 4, (1, -1): 6}
print("\nProp 4.1 real structures: (null-space dim, J^2 sign, J gamma J^-1 = s gamma) and KO-dim")
for conv, label in ((+1, "Gamma(v)^2=+G(v,v)"), (-1, "Gamma(v)^2=-G(v,v)")):
    for (p, q), name in (((6, 4), "Lor, lam<-1/4"), ((7, 3), "Lor, lam>-1/4"), ((9, 1), "Euc, lam<-1/4"), ((10, 0), "Euc, lam>-1/4")):
        pp, qq = (p, q) if conv == 1 else (q, p)
        r = real_structures(gammas_pq(pp, qq))
        out = {eps: (v[0], KO.get((int(np.sign(v[1])), int(np.sign(v[2]))), None)) for eps, v in r.items()}
        print(f"  {label:20s} G-inertia {(p, q)} [{name}]: eps=+1 -> (dim {out[1][0]}, KO {out[1][1]}),  eps=-1 -> (dim {out[-1][0]}, KO {out[-1][1]})")

# ---------- Prop 3.3 branching: identify su(4)=so(V+), su(2)_L, su(2)_R
Pp = lambda c: (np.eye(c.shape[0]) + c)/2
Pm = lambda c: (np.eye(c.shape[0]) - c)/2
gF_plus = np.kron(Pp(chi6), Pp(chi4)) + np.kron(Pm(chi6), Pm(chi4))
print("\nProp 3.3: {gF=+1} = (S6+ x S4+) + (S6- x S4-):", np.allclose((np.eye(32)+gF)/2, gF_plus))
# so(4) on S_4: bivectors f_a f_b ; split into the two su(2)'s via chi4
bv4 = [f4[a] @ f4[b] for a in range(4) for b in range(a+1, 4)]
suL = [(np.eye(4)+chi4)/2 @ X for X in bv4]; suR = [(np.eye(4)-chi4)/2 @ X for X in bv4]
print("so(4) bivectors commute with chi4:", all(np.allclose(X @ chi4, chi4 @ X) for X in bv4))
print("rank of su(2) on S4+ / S4-:", np.linalg.matrix_rank(np.array([x.ravel() for x in suL])), np.linalg.matrix_rank(np.array([x.ravel() for x in suR])))

# ---------- Prop 3.4 hypercharges (plain arithmetic in the PS basis)
BL4 = np.array([1/3, 1/3, 1/3, -1]); T3R = np.array([0.5, -0.5])
Y_421 = [0 + 0.5*b for b in BL4]
Y_412bar = sorted({round(t + 0.5*(-b), 6) for b in BL4 for t in T3R})
print("\nProp 3.4: Y on (4,2,1):", sorted(set(np.round(Y_421, 6))), "; Y on (4bar,1,2):", Y_412bar)

# ---------- Props 4.3, 4.4, Thm 4.5, Cor 4.6: pure spinors of the right-handed carrier S6+ (x) S4-
S6p = null_space(np.eye(8) - chi6)     # 8x4
S4m = null_space(np.eye(4) + chi4)     # 4x2
def carrier(Xmat):   # Xmat: 4x2 complex, psi = sum_{I,a} X_{Ia} e_I (x) f_a
    return sum(Xmat[I, a]*np.kron(S6p[:, I], S4m[:, a]) for I in range(4) for a in range(2))
def annihilator(psi):
    A = np.array([G @ psi for G in Gam]).T   # 32 x 10 ; v in C^10 with sum v_i Gamma_i psi = 0
    return null_space(A)
def rand_c(*s): return rng.normal(size=s) + 1j*rng.normal(size=s)
prod_vec = np.outer(rand_c(4), rand_c(2))
ent_vec = rand_c(4, 2)
for name, Xm in (("product", prod_vec), ("entangled", ent_vec)):
    L = annihilator(carrier(Xm))
    print(f"Prop 4.4: {name:9s} Schmidt rank {np.linalg.matrix_rank(Xm)} -> dim L_psi = {L.shape[1]}")
# isotropy of L and J_psi
L = annihilator(carrier(prod_vec))
print("L_psi isotropic (complex bilinear eta):", np.allclose(L.T @ etaV @ L, 0))
Lp, Lm_ = L[:6, :], L[6:, :]
print("L = L+ (+) L- with dims:", np.linalg.matrix_rank(Lp, tol=1e-9), np.linalg.matrix_rank(Lm_, tol=1e-9))
basis = np.hstack([L, L.conj()])
print("V (x) C = L (+) Lbar:", np.linalg.matrix_rank(basis) == 10)
Jc = basis @ np.diag([1j]*5 + [-1j]*5) @ np.linalg.inv(basis)
print("J_psi real:", np.allclose(Jc.imag, 0), "; J^2=-1:", np.allclose(Jc @ Jc, -np.eye(10)),
      "; G-compatible:", np.allclose(Jc.T @ etaV @ Jc, etaV), "; preserves V+/V-:", np.allclose(Jc[:6, 6:], 0) and np.allclose(Jc[6:, :6], 0))
J = Jc.real
# Prop 4.3 type: Hermitian form h(v,w)=G(v,w)-iG(Jv,w) on (R^10, J) ~ C^5 : signature via complex basis of +i eigvecs
# The real subspace: choose e_k from V; h-matrix in complex basis {u_k} spanning a J-complex complement
Wc = []
for k in range(10):
    v = np.zeros(10); v[k] = 1
    cand = Wc + [v]
    Mx = np.array([np.concatenate([w, J @ w]) for w in cand])
    if np.linalg.matrix_rank(np.array([x for w in cand for x in (w, J @ w)])) == 2*len(cand):
        Wc = cand
    if len(Wc) == 5: break
Hm = np.array([[v @ etaV @ w - 1j*((J @ v) @ etaV @ w) for w in Wc] for v in Wc])
ev = np.linalg.eigvalsh((Hm + Hm.conj().T)/2)
print("Prop 4.3: Hermitian form h Hermitian:", np.allclose(Hm, Hm.conj().T), " signature (+,-) =", (int((ev > 1e-9).sum()), int((ev < -1e-9).sum())))
# Thm 4.5 (i): stabiliser of J_psi inside so(6)+so(4)
kgens = [X for (a, b), X in SB if (a < 6) == (b < 6)]
A = np.array([(X @ J - J @ X).ravel() for X in kgens]).T
print("Thm 4.5(i): dim Stab(R) cap Stab(J_psi) =", null_space(A).shape[1], "(expect 13)")
# stabilisers in the spin representation of so(6)+so(4) (21 generators)
psi = carrier(prod_vec); psi = psi/np.linalg.norm(psi)
def stab_dim(psi, line=False):
    cols = []
    for X in kgens:
        v = rho(X) @ psi
        if line:
            v = v - psi*(psi.conj() @ v)
        cols.append(np.concatenate([v.real, v.imag]))
    return null_space(np.array(cols).T).shape[1]
print("Thm 4.5(ii)/Cor 4.6: stabiliser of the product VECTOR in the full PS algebra so(6)+so(4):", stab_dim(psi), "(expect 12)")
print("                      stabiliser of its LINE:", stab_dim(psi, True), "(expect 13)")
psiE = carrier(ent_vec); psiE /= np.linalg.norm(psiE)
print("  (entangled generic vector: vector stabiliser dim", stab_dim(psiE), ", line stabiliser dim", stab_dim(psiE, True), ")")

# ---------- Prop 5.4 parity lift: Pi = G7 G8 G9 (three shifts), conformal mode = index 9 (G10)
Pi = Gam[6] @ Gam[7] @ Gam[8]
print("\nProp 5.4: Pi anticommutes with gamma_F:", np.allclose(Pi @ gF, -gF @ Pi))
bvp = [Gam[a] @ Gam[b] for a in range(6) for b in range(a+1, 6)]
print("Pi commutes with so(V+) bivectors:", all(np.allclose(Pi @ X, X @ Pi) for X in bvp))
signs = []
for k in range(10):
    c = Pi @ Gam[k] @ np.linalg.inv(Pi)
    signs.append(int(np.round(np.real(np.trace(c @ np.linalg.inv(Gam[k])))/32)))
print("plain conjugation Pi Gamma_k Pi^-1 = s_k Gamma_k, s =", signs, "(i.e. it implements -P; twisted adjoint implements P)")
# exchange of su(2)_L and su(2)_R: Pi maps S6+ x S4+ into S6+ x S4-
Pplus = np.kron(Pp(chi6), Pp(chi4)); Pminus = np.kron(Pp(chi6), Pm(chi4))
print("Pi maps (4,2,1)=S6+xS4+ onto S6+xS4- =(4,1,2):", np.allclose(Pminus @ Pi @ Pplus, Pi @ Pplus) and np.linalg.matrix_rank(Pi @ Pplus) == 8)
suLf = [np.kron(I8, (np.eye(4)+chi4)/2 @ X) for X in bv4]
suRf = [np.kron(I8, (np.eye(4)-chi4)/2 @ X) for X in bv4]
imgs = [Pi @ X @ np.linalg.inv(Pi) for X in suLf]
spanR = np.array([x.ravel() for x in suRf])
print("Ad(Pi) su(2)_L subset su(2)_R:", all(np.linalg.matrix_rank(np.vstack([spanR, y.ravel()]), tol=1e-9) == np.linalg.matrix_rank(spanR, tol=1e-9) for y in imgs))
