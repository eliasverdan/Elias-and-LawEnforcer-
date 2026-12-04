"""Boundary strata of X = SO0(6,4)/(SO(6)xSO(4)) (space of majorants/polarisations) and their
images on the Majorana menu.  For each standard parabolic P_I (stabiliser of a nested real
isotropic flag of dims I in R^{6,4}), compute the Lie algebra k_I = k cap p_I (k = so(6)+so(4) = PS),
its action on the right-handed carrier C^8 = C^4 (x) C^2_R, the k_I-fixed LINES in C^8, and whether
those lines are product (Segre, D5) or entangled (E).  An equivariant map K/K_I -> (orbit of [v])
exists iff K_I fixes [v] up to conjugation, so 'fixed lines' = possible images of the stratum.
Also rank-one H = v v^T vs spread is tested on fixed vectors of Sym^2.
Variants: 4 vs 4bar, and the two orientations of the isometry phi: V+ -> V- (f4 -> -f4)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import numpy as np, itertools
np.set_printoptions(precision=4, suppress=True)
s = [np.array([[0,1],[1,0]],complex), np.array([[0,-1j],[1j,0]]), np.array([[1,0],[0,-1]],complex)]
I2 = np.eye(2)
def kron(*a):
    out = np.eye(1)
    for x in a: out = np.kron(out, x)
    return out
def gammas(n):  # Euclidean Cl(n), n even, 2^(n/2) dim
    m = n//2; g = []
    for j in range(m):
        pre = [s[2]]*j; post = [I2]*(m-j-1)
        g.append(kron(*pre, s[0], *post)); g.append(kron(*pre, s[1], *post))
    chi = (-1j)**m * np.linalg.multi_dot(g) if n > 2 else -1j*g[0]@g[1]
    return g, chi
def spin_gens(n, chir):
    g, chi = gammas(n)
    P = (np.eye(len(chi)) + chir*chi)/2
    w, U = np.linalg.eigh(P); B = U[:, w > 0.5]
    gen = {}
    for a in range(n):
        for b in range(a+1, n):
            gen[(a,b)] = B.conj().T @ (0.25*(g[a]@g[b]-g[b]@g[a])) @ B
    return gen
def so_gen(n, a, b):
    M = np.zeros((n,n)); M[a,b] = 1; M[b,a] = -1; return M

def run(c6, c4, sign4):
    S6 = spin_gens(6, c6); S4 = spin_gens(4, c4)   # 4-dim (SU(4)) and 2-dim (SU(2)_R) chiral reps
    # basis of k = so(6)+so(4): vector rep on R^10 and spinor rep on C^8 = C^4 (x) C^2
    basis = []
    for (a,b),M in S6.items():
        V = np.zeros((10,10)); V[:6,:6] = so_gen(6,a,b); basis.append((V, np.kron(M, np.eye(2))))
    for (a,b),M in S4.items():
        V = np.zeros((10,10)); V[6:,6:] = so_gen(4,a,b); basis.append((V, np.kron(np.eye(4), M)))
    f = [1,1,1,sign4]
    results = {}
    for r in range(1,5):
        for I in itertools.combinations([1,2,3,4], r):
            # nested isotropic flag L_k = span(e_i + f[i] f_i, i<k), k in I
            cons = []
            for k in I:
                L = np.zeros((10,k))
                for i in range(k): L[i,i] = 1; L[6+i,i] = f[i]
                Q = np.eye(10) - L @ np.linalg.pinv(L)
                cons.append([ (Q @ V @ L).ravel() for V,_ in basis ])
            A = np.hstack([np.array(c).T for c in cons]).T if False else None
            rows = np.vstack([np.array(c).T for c in cons])  # (constraints) x (basis)
            u,sv,vh = np.linalg.svd(rows)
            null = vh[np.sum(sv > 1e-9):].T                    # coefficients of k_I
            gens = [sum(c*basis[j][1] for j,c in enumerate(col)) for col in null.T]
            dimk = len(gens)
            # fixed lines: common eigenvectors. derived algebra fixed space, then diagonalise abelian part
            br = [x@y - y@x for x in gens for y in gens]
            D = [b for b in br if np.linalg.norm(b) > 1e-9]
            if D:
                Mm = np.vstack(D); _,sd,vd = np.linalg.svd(Mm)
                W = vd[np.sum(sd > 1e-9):].conj().T
            else:
                W = np.eye(8, dtype=complex)
            lines = []
            if W.shape[1] > 0:
                rng = np.random.default_rng(1)
                X = sum(rng.normal()*g for g in gens) if gens else np.zeros((8,8))
                Xw = np.linalg.pinv(W) @ X @ W
                # check W invariant
                ok = np.linalg.norm(W @ Xw - X @ W) < 1e-8
                ev, EV = np.linalg.eig(Xw)
                # group eigenvalues
                used = np.zeros(len(ev), bool)
                for i in range(len(ev)):
                    if used[i]: continue
                    grp = np.abs(ev - ev[i]) < 1e-6; used |= grp
                    Esp = W @ EV[:, grp]
                    Esp, _ = np.linalg.qr(Esp)
                    # check simultaneous eigen for all gens
                    sim = all(np.linalg.norm((np.eye(8)-Esp@Esp.conj().T) @ g @ Esp) < 1e-7 for g in gens)
                    if not sim: continue
                    # Schmidt ranks attainable in eigenspace: min and generic
                    def srank(v): return np.sum(np.linalg.svd(v.reshape(4,2), compute_uv=False) > 1e-8)
                    gen_r = srank(Esp @ (rng.normal(size=Esp.shape[1]) + 1j*rng.normal(size=Esp.shape[1])))
                    basis_r = [srank(Esp[:,j]) for j in range(Esp.shape[1])]
                    # does eigenspace contain a product vector? minimise s2/s1 over unit vectors
                    best = 1.0
                    for t in range(300):
                        z = rng.normal(size=Esp.shape[1]) + 1j*rng.normal(size=Esp.shape[1])
                        for it in range(60):
                            v = Esp @ z; M = v.reshape(4,2)
                            U_,sv_,Vh_ = np.linalg.svd(M)
                            # project rank-1 approximation back to Esp
                            R1 = sv_[0]*np.outer(U_[:,0], Vh_[0]).ravel()
                            z = Esp.conj().T @ R1
                        v = Esp @ z; sv_ = np.linalg.svd(v.reshape(4,2), compute_uv=False)
                        best = min(best, sv_[1]/sv_[0])
                    lines.append(dict(dim=Esp.shape[1], eig=complex(np.round(ev[i],6)), generic_rank=int(gen_r),
                                      has_product=bool(best < 1e-6)))
            results[I] = (dimk, lines)
    return results

out = []
for c6 in (+1,-1):
    for c4 in (+1,-1):
        for sg in (+1,-1):
            res = run(c6, c4, sg)
            out.append(f"=== variant chirality6={c6:+d} chirality4={c4:+d} phi(f4)={sg:+d} ===")
            for I,(dk,lines) in res.items():
                desc = "; ".join(f"[eigsp dim {l['dim']}, generic Schmidt {l['generic_rank']}, contains product: {l['has_product']}]" for l in lines) or "NO fixed line"
                kind = ("ONLY-PRODUCT" if lines and all(l['generic_rank']==1 for l in lines) else
                        "NONE" if not lines else
                        ("PRODUCT+ENTANGLED" if any(l['has_product'] for l in lines) else "ONLY-ENTANGLED"))
                out.append(f"I={I}  dim k_I={dk}  dim K/K_I={21-dk}  -> {kind}  {desc}")
txt = "\n".join(out); print(txt)
open(str(_REPO / "code/studies/fibre_boundary_scoping_2026-10-31/boundary_strata_run1_output.txt"),"w").write(txt+"\n")
