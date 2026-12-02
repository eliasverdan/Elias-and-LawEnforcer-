# T1 explicit construction: enumerate all delta/epsilon contractions per X-neutral type, numerical rank,
# gauge-invariance check, parity / CP action on the invariant space.
import numpy as np, pickle, time
import model as m
t0 = time.time()
basis, report = m.build_basis()
print("total independent real X-neutral invariants constructed:", len(basis), " (%.1fs)" % (time.time()-t0))
rng = np.random.default_rng(3)
xs = rng.normal(size=(120, m.NX))
# gauge invariance: grad . theta_A x = 0
worst = 0
for I in basis:
    v, g = I.valgrad(xs[:6])
    for th in m.THETAS:
        worst = max(worst, np.max(np.abs(np.einsum('zi,ij,zj->z', g, th, xs[:6])))/np.max(np.abs(v)+1))
print("max |grad I . theta_A x| over basis, generators (gauge invariance):", worst)
# gradient check by finite differences
I = basis[3]; x0 = xs[0]; v, g = I.valgrad(x0); d = rng.normal(size=m.NX); h = 1e-5
fd = (I.val(x0+h*d)-I.val(x0-h*d))/(2*h)
print("gradient FD check:", fd[0], g[0] @ d)
V = np.array([I.val(xs) for I in basis]).T     # (pts, 37)
sv = np.linalg.svd(V, compute_uv=False)
print("rank of full set on 120 points:", int(np.sum(sv > 1e-9*sv[0])), " cond:", sv[0]/sv[-1])
def action(Mat):
    Vp = np.array([I.val(xs @ Mat.T) for I in basis]).T
    A, res, rk, _ = np.linalg.lstsq(V, Vp, rcond=None)
    err = np.max(np.abs(V @ A-Vp))
    return A.T, err      # I_k(Mx) = sum_l A[k,l] I_l(x)
for name, Mat in [('P (R<->L, Phi->Phi^dag)', m.PMAT), ('CP (all fields conjugated)', m.CPMAT), ('C = P.CP', m.CMAT)]:
    A, err = action(Mat)
    ev = np.linalg.eigvals(A)
    npos = int(np.sum(np.abs(ev-1) < 1e-6)); nneg = int(np.sum(np.abs(ev+1) < 1e-6))
    print("%-28s closure err %.1e   even %d  odd %d" % (name, err, npos, nneg))
AP, _ = action(m.PMAT); ACP, _ = action(m.CPMAT)
def even_dim(mats):
    Pr = np.eye(len(basis))
    for A in mats: Pr = Pr @ (np.eye(len(basis))+A)/2
    s = np.linalg.svd(Pr, compute_uv=False)
    return int(np.sum(s > 1e-8))
print("P-even:", even_dim([AP]), " CP-even:", even_dim([ACP]), " P- and CP-even:", even_dim([AP, ACP]))
# PQ-neutral subset
def pq(I):
    q = {'R': -2, 'Rc': 2, 'L': 2, 'Lc': -2, 'F': 2, 'Fc': -2}
    return sum(q[l] for l in I.letters)
idx_pq0 = [k for k, I in enumerate(basis) if pq(I) == 0]
print("PQ-neutral among the 37:", len(idx_pq0))
sub = np.ix_(idx_pq0, idx_pq0)
def even_dim_sub(mats):
    n = len(idx_pq0); Pr = np.eye(n)
    for A in mats: Pr = Pr @ (np.eye(n)+A[sub])/2
    return int(np.sum(np.linalg.svd(Pr, compute_uv=False) > 1e-8))
print("PQ-neutral & P-even:", even_dim_sub([AP]), "  PQ-neutral & P-even & CP-even:", even_dim_sub([AP, ACP]))
for k, I in enumerate(basis): print(k, I.name(), "PQ=%d" % pq(I))
pickle.dump([(I.letters, I.epsaxes, I.subs, I.part) for I in basis], open('basis37.pkl', 'wb'))
np.savez('sym_actions.npz', AP=AP, ACP=ACP)
