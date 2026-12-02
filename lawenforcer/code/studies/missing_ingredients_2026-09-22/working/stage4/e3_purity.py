"""E3: purity <-> rank one <-> compatible complex structure <-> Fock vacuum <-> SU(5)-singlet <-> coherent state, on the
right-chiral carrier (4,1,2) of Spin(6,4).  Jordan-Wigner Cl(10) as in stage3/o4_pure_spinor.py (qubits 0-2 = Cl(6), 3-4 = Cl(4))."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from functools import reduce
rng = np.random.default_rng(5)
s0 = np.eye(2); s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1., -1.]).astype(complex)
def kr(*a): return reduce(np.kron, a)
GE = []
for k in range(5):
    pre = [s3]*k; post = [s0]*(4 - k)
    GE.append(kr(*(pre + [s1] + post))); GE.append(kr(*(pre + [s2] + post)))
eta = np.array([1]*6 + [-1]*4)                     # G = diag(+6, -4): V_+ = R^6 (Cl(6) part), V_- = R^4 (Cl(4) part)
GL = [GE[a] if eta[a] > 0 else 1j*GE[a] for a in range(10)]   # Gamma_a Gamma_b + Gamma_b Gamma_a = 2 G_ab
for a in range(10):
    for b in range(10):
        assert np.allclose(GL[a]@GL[b] + GL[b]@GL[a], 2*(a == b)*eta[a]*np.eye(32))
g7 = kr(s3, s3, s3, s0, s0); r5 = kr(s0, s0, s0, s3, s3)
idx = np.where((np.diag(g7).real < 0) & (np.diag(r5).real < 0))[0]
def psi_of(X): v = np.zeros(32, complex); v[idx] = X.ravel(); return v
def X_of(psi): return psi[idx].reshape(4, 2)
def rank(X): return np.linalg.matrix_rank(X, tol=1e-9)
def Lspace(psi, Gam):
    M = np.column_stack([Ga@psi for Ga in Gam]); U, s, Vh = np.linalg.svd(M)
    r = int(np.sum(s > 1e-9)); return Vh[r:].conj().T         # columns: v in C^10 with sum v_a Gamma_a psi = 0
# compact so(10) and so(6,4) spinor reps: rho(X) = 1/4 sum_ab (X G)_ab Gamma_a Gamma_b
def rho(Xm, Gam, G):
    XG = Xm @ G
    return 0.25*sum(XG[a, b]*Gam[a]@Gam[b] for a in range(10) for b in range(10))
Gd = np.diag(eta).astype(float)
def so_basis(G):
    B = []
    for a in range(10):
        for b in range(a+1, 10):
            E = np.zeros((10, 10)); E[a, b] = 1; E[b, a] = -1
            B.append(E @ np.linalg.inv(G) if G is not None else E)      # X with X^T G + G X = 0
    return B
def stab_dim(psi, Gam, G, basis):
    M = np.column_stack([np.concatenate([(rho(Xm, Gam, G)@psi).real, (rho(Xm, Gam, G)@psi).imag]) for Xm in basis])
    s = np.linalg.svd(M, compute_uv=False); return len(basis) - int(np.sum(s > 1e-9))
def line_stab_dim(psi, Gam, G, basis):
    # {X : rho(X) psi in C psi}
    P = np.eye(32) - np.outer(psi, psi.conj())/np.vdot(psi, psi)
    M = np.column_stack([np.concatenate([(P@rho(Xm, Gam, G)@psi).real, (P@rho(Xm, Gam, G)@psi).imag]) for Xm in basis])
    s = np.linalg.svd(M, compute_uv=False); return len(basis) - int(np.sum(s > 1e-9))
I10 = np.eye(10)
BE = so_basis(I10)                  # compact so(10)
BL = so_basis(Gd)                   # so(6,4)
BK = [Xm for Xm in BL if np.allclose(Xm[:6, 6:], 0)]   # compact part so(6)+so(4) = Pati-Salam (15+6 = 21)
print("dims: so(10) %d, so(6,4) %d, so(6)+so(4) %d" % (len(BE), len(BL), len(BK)))

Xs = {'rank one  c r^T (random)': np.outer(rng.normal(size=4) + 1j*rng.normal(size=4), rng.normal(size=2) + 1j*rng.normal(size=2)),
      'rank one  nu_R-type e4 f1^T': np.outer(np.eye(4)[3], np.eye(2)[0]).astype(complex),
      'rank two  (0.8, 0.6)': 0.8*np.outer(np.eye(4)[0], np.eye(2)[0]) + 0.6*np.outer(np.eye(4)[1], np.eye(2)[1]) + 0j,
      'rank two  random': rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2))}
print("\n=== E3.a purity, (6,4) real structure, stabilisers ===")
print("  %-28s rank  dimL(6,4)  dim(L cap Lbar)  stab so(10)  stab PS=so(6)+so(4)  line-stab PS  J real & G-compatible & type" % "")
for nm, X in Xs.items():
    psi = psi_of(X); psi = psi/np.linalg.norm(psi)
    L = Lspace(psi, GL); dL = L.shape[1]
    LLb = np.linalg.matrix_rank(np.column_stack([L, L.conj()]), tol=1e-9) if dL else 0
    inter = 2*dL - LLb
    sE = stab_dim(psi, GE, I10, BE); sK = stab_dim(psi, GL, Gd, BK); lK = line_stab_dim(psi, GL, Gd, BK)
    info = "-"
    if dL == 5 and inter == 0:
        B = np.column_stack([L, L.conj()]); Jc_ = B @ np.diag([1j]*5 + [-1j]*5) @ np.linalg.inv(B)
        real = np.allclose(Jc_.imag, 0, atol=1e-9); J = Jc_.real
        compat = np.allclose(J.T @ Gd @ J, Gd, atol=1e-9) and np.allclose(J @ J, -I10, atol=1e-9)
        # type: signature of h = G - i G(J.,.) as Hermitian form on (R^10, J) ~ C^5: count positive directions of G on a J-complex basis
        ev = np.linalg.eigvalsh(Gd); pos = int(np.sum(ev > 0))//2; neg = int(np.sum(ev < 0))//2
        commR = np.allclose(J[:6, 6:], 0, atol=1e-9)
        info = "real %s, compatible %s, commutes with R %s, type (%d,%d)" % (real, compat, commR, pos, neg)
    print("  %-28s %d     %d          %d                %2d           %2d                   %2d            %s" % (nm, rank(X), dL, inter, sE, sK, lK, info))
print("  [expected: pure <=> rank one; stab so(10) of a pure spinor = su(5) (24); PS stab = SM (12, as a vector), line = u(3)+u(2) (13)]")

print("\n=== E3.b rho(J) spectrum on the (4,1,2) block for the complex structure J_l of the nu_R pure spinor ===")
psi0 = psi_of(Xs['rank one  nu_R-type e4 f1^T']); L = Lspace(psi0, GL)
B = np.column_stack([L, L.conj()]); J = (B @ np.diag([1j]*5 + [-1j]*5) @ np.linalg.inv(B)).real
RJ = rho(J, GL, Gd)
Pb = np.zeros((32, 8), complex)
for k, i in enumerate(idx): Pb[i, k] = 1
RJb = Pb.conj().T @ RJ @ Pb
print("  rho(J_l) preserves the block:", np.allclose(Pb@RJb@Pb.conj().T @ Pb, RJ @ Pb))
ev, V = np.linalg.eig(RJb)
vals = np.round(ev.imag, 6)
for val in sorted(set(vals)):
    sub = V[:, np.abs(vals - val) < 1e-6]
    # max Schmidt rank available in the eigenspace
    ranks = [rank((sub @ (rng.normal(size=sub.shape[1]) + 1j*rng.normal(size=sub.shape[1]))).reshape(4, 2)) for _ in range(20)]
    print("  eigenvalue %+.2f i : multiplicity %d ; generic vector in the eigenspace has Schmidt rank %d" % (val, sub.shape[1], max(ranks)))
print("  -> only the extremal (Fock-vacuum) eigenline is forced to be rank one; 'the vacuum line is an eigenline of some compatible J'")
print("     is weaker than purity (non-extremal eigenspaces contain rank-two vectors).")

print("\n=== E3.c coherent-state (generalised unentanglement) characterisation on C^4 (x) C^2_R ===")
def gm(n):
    out = []
    for i in range(n):
        for j in range(i+1, n):
            A = np.zeros((n, n), complex); A[i, j] = A[j, i] = 0.5; out.append(A)
            Bm = np.zeros((n, n), complex); Bm[i, j] = -0.5j; Bm[j, i] = 0.5j; out.append(Bm)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        out.append(np.diag(d).astype(complex)/np.sqrt(2*k*(k+1)))
    return out
gens = [np.kron(T, np.eye(2)) for T in gm(4)] + [np.kron(np.eye(4), t) for t in gm(2)]
def Pg(z): z = z/np.linalg.norm(z); return sum(np.real(np.vdot(z, G@z))**2 for G in gens)
def Pformula(z):
    Z = (z/np.linalg.norm(z)).reshape(4, 2); rc = Z@Z.conj().T; rr = Z.T@Z.conj()
    return 0.5*(np.real(np.trace(rc@rc)) - 1/4) + 0.5*(np.real(np.trace(rr@rr)) - 1/2)
zs = [np.outer(rng.normal(size=4) + 1j*rng.normal(size=4), rng.normal(size=2) + 1j*rng.normal(size=2)).ravel() for _ in range(3)] + \
     [(rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2))).ravel() for _ in range(3)]
for z in zs:
    Z = z.reshape(4, 2); G = Z.conj().T@Z; delta = np.real(np.linalg.det(G))/np.real(np.trace(G))**2
    print("  Schmidt rank %d, delta = %.4f :  sum_a <T_a>^2 = %.6f  (formula %.6f; max = 1/2(1-1/4)+1/2(1-1/2) = 0.625)"
          % (rank(Z), delta, Pg(z), Pformula(z)))
print("  identity: sum_a <T_a>^2 = 0.625 - 2 delta  (tr rho_c^2 = tr rho_R^2 = 1 - 2 delta): maximal <=> delta = 0 <=> rank one")
print("DONE")
