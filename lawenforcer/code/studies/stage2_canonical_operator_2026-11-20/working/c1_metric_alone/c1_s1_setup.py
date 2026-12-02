# c1_s1_setup.py -- Test CFO / C1, script 1: the objects.
# EXPECTATIONS (written before the first run, not edited afterwards):
#  E1  DeWitt form on Sym^2(R^{1,3}) has signature (6,4).
#  E2  The Lorentz action on Sym^2 preserves G; Sym^2 = (1,1)+(0,0); the spin lift is a homomorphism.
#  E3  S+ (16) = (3/2,1/2) + (1/2,3/2), each once; S- has the same content.
#  E4  Centraliser of the Lorentz image in so(6,4) is zero.
#  E5  Commutant of the Lorentz action in End(S+) is 2-dimensional (the two block projectors).
#  E6  Lorentz-invariant sesquilinear forms on S+: 2 complex dimensions, every Hermitian one of signature (8,8)
#      (it pairs the two blocks); none positive.  Lorentz-invariant bilinear forms on S+: 2 dimensions.
#  E7  The Spin(6,4)-invariant Hermitian form on S+ exists (product of the four timelike gammas preserves chirality)
#      and has signature (8,8); it is one of the forms in E6.
#  E8  Under rotations alone the 16 is 2 x (spin 2 + spin 1).
# Output: out_s1_setup.txt
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c1_common import *

out = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out_s1_setup.txt'), 'w')
def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s); out.write(s + '\n')

D = build_all()
J, K, eps = D['J'], D['K'], D['eps']
def comm(a, b): return a @ b - b @ a
def check_alg(J, K, name):
    err = 0
    for i in range(3):
        for j in range(3):
            err = max(err, np.abs(comm(J[i], J[j]) - sum(eps[i, j, k] * J[k] for k in range(3))).max())
            err = max(err, np.abs(comm(J[i], K[j]) - sum(eps[i, j, k] * K[k] for k in range(3))).max())
            err = max(err, np.abs(comm(K[i], K[j]) + sum(eps[i, j, k] * J[k] for k in range(3))).max())
    P('  algebra residual', name, '%.2e' % err)
    return err

P('E1 eigenvalues of the DeWitt Gram matrix:', np.round(D['Gw'], 4), ' signature (%d,%d)' % ((D['etahat'] > 0).sum(), (D['etahat'] < 0).sum()))
P('E2 commutation relations:')
check_alg(J, K, 'vector 4'); check_alg(D['JE'], D['KE'], 'Sym^2 (10)'); check_alg(D['JS'], D['KS'], 'spin lift (32)')
check_alg(*weyl_gens(+1), 'Sigma_+'); check_alg(*weyl_gens(-1), 'Sigma_-')
eh = np.diag(D['etahat'])
P('  so(6,4) residual max|etahat A + A^T etahat| =', '%.2e' % max(np.abs(eh @ A + A.T @ eh).max() for A in D['JE'] + D['KE']))
Gam = D['Gam']
cl = max(np.abs(Gam[a] @ Gam[b] + Gam[b] @ Gam[a] - 2 * eh[a, b] * np.eye(32)).max() for a in range(10) for b in range(10))
P('  Clifford residual =', '%.2e' % cl)
# vector property: [s(A), Gam_b] = Gam_a A^a_b
vr = 0
for A, S in zip(D['JE'] + D['KE'], D['JS'] + D['KS']):
    for b in range(10):
        vr = max(vr, np.abs(comm(S, Gam[b]) - sum(Gam[a] * A[a, b] for a in range(10))).max())
P('  [s(A),Gam_b] - Gam_a A^a_b residual =', '%.2e' % vr)
P('  content of vector 4      :', content(J, K))
P('  content of Sigma_+       :', content(*weyl_gens(+1)))
P('  content of Sigma_-       :', content(*weyl_gens(-1)))
P('  content of Sym^2 (10)    :', content(D['JE'], D['KE']))
P('E3 content of S+ (16)      :', content(D['JSp'], D['KSp']))
P('   content of S- (16)      :', content(D['JSm'], D['KSm']))
P('   chirality commutes with lift:', '%.2e' % max(np.abs(comm(D['chi'], S)).max() for S in D['JS'] + D['KS']))

# E4 centraliser in so(6,4)
basis = []
for a in range(10):
    for b in range(a + 1, 10):
        X = np.zeros((10, 10)); X[a, b] = 1; X[b, a] = -1
        basis.append(eh @ X)   # etahat * antisymmetric = element of so(6,4) (eh A antisym <=> A = eh X)
rows = []
for G in D['JE'] + D['KE']:
    rows.append(np.array([comm(G, X).reshape(-1) for X in basis]).T)
M = np.vstack(rows)
sv = np.linalg.svd(M, compute_uv=False)
P('E4 centraliser of the Lorentz image in so(6,4): dim =', int((sv < 1e-9 * sv[0]).sum()), ' smallest singular value %.4f' % sv[-1])
# also commutant in End(R^10) (should be 2: projectors on (1,1) and (0,0))
rows = []
I10 = np.eye(10)
for G in D['JE'] + D['KE']:
    rows.append(np.kron(G, I10) - np.kron(I10, G.T))
sv = np.linalg.svd(np.vstack(rows), compute_uv=False)
P('   commutant of Lorentz in End(Sym^2): dim =', int((sv < 1e-9 * sv[0]).sum()))

# E5 commutant in End(S+), End(S-), and Hom(S+,S-)
def hom_dim(J1, K1, J2, K2):
    n1, n2 = J1[0].shape[0], J2[0].shape[0]
    rows = []
    for a, b in zip(J1 + K1, J2 + K2):
        rows.append(np.kron(b, np.eye(n1)) - np.kron(np.eye(n2), a.T))  # b X - X a, X: n2 x n1 row-major
    N, s = nullspace(np.vstack(rows))
    return N.shape[1], N
d, N = hom_dim(D['JSp'], D['KSp'], D['JSp'], D['KSp']); P('E5 commutant of Lorentz in End(S+): dim =', d)
d, _ = hom_dim(D['JSm'], D['KSm'], D['JSm'], D['KSm']); P('   commutant of Lorentz in End(S-): dim =', d)
d, _ = hom_dim(D['JSp'], D['KSp'], D['JSm'], D['KSm']); P('   Hom_Lorentz(S+,S-): dim =', d)
# full 32: commutant in End(S+ + S-)
d, _ = hom_dim(D['JS'], D['KS'], D['JS'], D['KS']); P('   commutant of Lorentz in End(S+ + S-) (32): dim =', d)

# E6 invariant sesquilinear forms psi^dag B phi on S+: X^dag B + B X = 0
def forms(Jl, Kl, kind):
    n = Jl[0].shape[0]
    rows = []
    for X in Jl + Kl:
        Xl = X.conj().T if kind == 'sesq' else X.T
        rows.append(np.kron(Xl, np.eye(n)) + np.kron(np.eye(n), X.T))  # Xl B + B X, B row-major
    N, s = nullspace(np.vstack(rows))
    return [N[:, i].reshape(n, n) for i in range(N.shape[1])]
Fs = forms(D['JSp'], D['KSp'], 'sesq')
P('E6 invariant sesquilinear forms on S+: complex dim =', len(Fs))
rng = np.random.default_rng(1)
sigs = set()
for t in range(200):
    c = rng.normal(size=len(Fs)) + 1j * rng.normal(size=len(Fs))
    B = sum(ci * F for ci, F in zip(c, Fs)); H = B + B.conj().T
    ev = np.linalg.eigvalsh(H)
    sigs.add(((ev > 1e-9).sum(), (ev < -1e-9).sum()))
P('   signatures of 200 random invariant Hermitian forms:', sigs)
Fb = forms(D['JSp'], D['KSp'], 'bil')
P('   invariant bilinear forms on S+: dim =', len(Fb), ' symmetric parts norm:', [round(np.abs(F + F.T).max(), 6) for F in Fb], ' antisymmetric parts norm:', [round(np.abs(F - F.T).max(), 6) for F in Fb])
# block structure: projectors on the two blocks
Pr = isotypic_projectors(D['JSp'], D['KSp'])
P('   blocks of S+:', {k: int(round(np.trace(v).real)) for k, v in Pr.items()})
kA, kB = (1.5, 0.5), (0.5, 1.5)
H = Fs[0] + Fs[0].conj().T
P('   Hermitian form restricted to block (3/2,1/2): max|.| = %.2e ; to block (1/2,3/2): %.2e (isotropic blocks)' %
  (np.abs(Pr[kA].conj().T @ H @ Pr[kA]).max(), np.abs(Pr[kB].conj().T @ H @ Pr[kB]).max()))

# E7 Spin(6,4)-invariant form: beta = product of the four timelike gammas (hermitian generators)
neg = [a for a in range(10) if D['etahat'][a] < 0]
beta = np.eye(32, dtype=complex)
for a in neg: beta = beta @ D['herm'][a]
# invariance: s^dag beta + beta s = 0 for all 45 generators
r = 0
for a in range(10):
    for b in range(a + 1, 10):
        s = 0.5 * Gam[a] @ Gam[b]
        r = max(r, np.abs(s.conj().T @ beta + beta @ s).max())
P('E7 so(6,4)-invariance residual of beta (all 45 generators): %.2e ; [beta,chi] = %.2e ; beta^dag - beta = %.2e' %
  (r, np.abs(comm(beta, D['chi'])).max(), np.abs(beta - beta.conj().T).max()))
bp = D['Up'].conj().T @ beta @ D['Up']
ph = bp[np.unravel_index(np.abs(bp).argmax(), bp.shape)];
Hb = bp if np.abs(bp - bp.conj().T).max() < 1e-9 else 1j * bp
ev = np.linalg.eigvalsh(Hb)
P('   signature of beta on S+: (%d,%d)' % ((ev > 1e-9).sum(), (ev < -1e-9).sum()))
# is beta|S+ in the span of the Lorentz-invariant forms?
A = np.array([F.reshape(-1) for F in Fs]).T
res = np.linalg.lstsq(A, bp.reshape(-1), rcond=None)
P('   distance of beta|S+ from the span of the Lorentz-invariant forms: %.2e' % np.abs(A @ res[0] - bp.reshape(-1)).max())
# invariant sesquilinear forms under the whole so(6,4) on S+
rows = []
for a in range(10):
    for b in range(a + 1, 10):
        s = D['Up'].conj().T @ (0.5 * Gam[a] @ Gam[b]) @ D['Up']
        rows.append(np.kron(s.conj().T, np.eye(16)) + np.kron(np.eye(16), s.T))
N, s = nullspace(np.vstack(rows))
P('   so(6,4)-invariant sesquilinear forms on S+: complex dim =', N.shape[1])

# E8 rotation content
def so3_content(Jl):
    C = -sum(j @ j for j in Jl)
    ev = np.sort(np.linalg.eigvals(C).real)
    js = np.round((-1 + np.sqrt(1 + 4 * ev)) / 2 * 2) / 2
    out = {}
    for j in js: out[j] = out.get(j, 0) + 1
    return {j: int(c / (2 * j + 1)) for j, c in out.items()}
P('E8 rotation content of S+:', so3_content(D['JSp']), ' of S-:', so3_content(D['JSm']))
Jf, Kf = tensor_gens(*weyl_gens(+1), D['JSp'], D['KSp'])
P('   rotation content of Sigma_+ x S+:', so3_content(Jf))
P('   Lorentz content of Sigma_+ x S+ :', content(Jf, Kf))
Jt, Kt = tensor_gens(*weyl_gens(-1), D['JSp'], D['KSp'])
P('   Lorentz content of Sigma_- x S+ :', content(Jt, Kt))
out.close()
