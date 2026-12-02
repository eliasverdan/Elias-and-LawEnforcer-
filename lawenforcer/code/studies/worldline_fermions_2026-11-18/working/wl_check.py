# Scoping WL (18 Nov 2026): worldline fermions valued in E = Sym^2 T*X with the form G_{-1/2}.
# Exploratory, not registered. Run: py -3.11 wl_check.py > wl_check_output.txt
# A spinning particle with odd coordinates theta^mu (in TX, form eta of signature (1,3)) and psi_A (in E, form G of
# signature (6,4)) has, after quantisation, the Clifford algebra of TX + E, of signature (7,7), acting on a space of
# dimension 2^7 = 128. This script computes:
#  (1) the half of that space selected by the total worldline fermion parity, as a module of
#      (spacetime Lorentz acting on theta only) x (K = so(6) + so(4) acting on psi only);
#  (2) the same half as a module of the DIAGONAL Lorentz algebra (the induced connection: Lorentz acts on psi through
#      its action on symmetric tensors);
#  (3) which generators of so(6,4) are anti-Hermitian for the positive inner product, and the signature of the
#      so(6,4)-invariant Hermitian form on the 16;
#  (4) the vertical odd coordinates of a superparticle confined to a section of the bundle of metrics.
import itertools, numpy as np
np.set_printoptions(linewidth=150, suppress=True, precision=4)
eta = np.diag([-1.0, 1, 1, 1])          # only its inertia matters below; the overall sign is a convention
idx = [(i, j) for i in range(4) for j in range(i, 4)]
def Emat(i, j):
    M = np.zeros((4, 4)); M[i, j] = 1; M[j, i] = 1; return M
E = [Emat(i, j) for (i, j) in idx]
def Gf(h, hp): return np.trace(eta @ h @ eta @ hp) - 0.5 * np.trace(eta @ h) * np.trace(eta @ hp)
Gram = np.array([[Gf(a, b) for b in E] for a in E])
w, O = np.linalg.eigh(Gram)
f = [sum(O[a, c] * E[a] for a in range(10)) / np.sqrt(abs(w[c])) for c in range(10)]      # G-orthonormal basis of V
sgV = np.sign(w)
print('signature of G_{-1/2} on V:', (int((sgV > 0).sum()), int((sgV < 0).sum())), '; of eta on T:', (1, 3) if True else None)
# fourteen gamma matrices: 4 for T (signs of eta, with the convention that eta has one direction of the minority sign),
# 10 for V. To make the total (7,7) the time direction is taken positive: signs (+,-,-,-) for T and sgV for V.
sgT = np.array([1.0, -1, -1, -1])
sg = np.concatenate([sgT, sgV])
print('total signature on T + V with eta = (+,-,-,-):', (int((sg > 0).sum()), int((sg < 0).sum())))
s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def kron(*a):
    m = np.eye(1, dtype=complex)
    for x in a: m = np.kron(m, x)
    return m
Gam = []
for j in range(7):
    Gam.append(kron(*([sz] * j + [sx] + [s0] * (6 - j)))); Gam.append(kron(*([sz] * j + [sy] + [s0] * (6 - j))))
gam = [Gam[c] if sg[c] > 0 else 1j * Gam[c] for c in range(14)]
for c in range(14):
    assert np.allclose(gam[c] @ gam[c], sg[c] * np.eye(128))
gT, gV = gam[:4], gam[4:]
def chir(gs):
    M = np.eye(128, dtype=complex)
    for g in gs: M = M @ g
    return M / np.sqrt((M @ M)[0, 0])
chi_tot, chi_T, chi_V = chir(gam), chir(gT), chir(gV)
print('total chirality = (chirality of T) x (chirality of V), up to a phase:', np.allclose(chi_tot, chi_T @ chi_V) or np.allclose(chi_tot, -chi_T @ chi_V)
      or np.allclose(chi_tot, 1j * chi_T @ chi_V) or np.allclose(chi_tot, -1j * chi_T @ chi_V))
wv, vv = np.linalg.eigh((chi_tot + chi_tot.conj().T) / 2)
Bp = vv[:, wv > 0]
print('dimension of the half selected by total parity:', Bp.shape[1])
def res(M): return Bp.conj().T @ M @ Bp
# generators
def lor(mu, nu):                         # so(1,3) on covectors, preserving the form with signs sgT
    L = np.zeros((4, 4)); L[mu, nu] = sgT[nu]; L[nu, mu] = -sgT[mu]; return L
def lift_T(L):                           # spin lift on the theta sector: (1/4) sum s_a s_b X_ab g_a g_b, X_ab = <e_a, L e_b>
    X = np.array([[sgT[a] * L[a, b] for b in range(4)] for a in range(4)])
    return sum(sgT[a] * sgT[b] * X[a, b] * gT[a] @ gT[b] for a in range(4) for b in range(4)) / 4
etaT = np.diag(sgT)
def Gf2(h, hp): return np.trace(etaT @ h @ etaT @ hp) - 0.5 * np.trace(etaT @ h) * np.trace(etaT @ hp)
def lift_V(L):                           # the same Lorentz element acting on symmetric tensors, lifted to the psi sector
    X = np.array([[Gf2(f[c], L @ f[d] + f[d] @ L.T) for d in range(10)] for c in range(10)]) * np.sign(Gf2(f[0], f[0]) * sgV[0])
    return sum(sgV[c] * sgV[d] * X[c, d] * gV[c] @ gV[d] for c in range(10) for d in range(10)) / 4
# note: G for the sign convention (+,-,-,-) equals G for (-,+,+,+) (the form is even in eta), so f and sgV are unchanged
assert np.allclose(np.array([[Gf2(a, b) for b in E] for a in E]), Gram)
pairsJ = ((2, 3), (3, 1), (1, 2)); pairsK = ((0, 1), (0, 2), (0, 3))
JT = [lift_T(lor(a, b)) for a, b in pairsJ]; KT = [lift_T(lor(a, b)) for a, b in pairsK]
JV = [lift_V(lor(a, b)) for a, b in pairsJ]; KV = [lift_V(lor(a, b)) for a, b in pairsK]
def closes(J): return np.allclose(J[0] @ J[1] - J[1] @ J[0], J[2]) or np.allclose(J[0] @ J[1] - J[1] @ J[0], -J[2])
print('spin lifts close as so(3): theta sector', closes(JT), ', psi sector', closes(JV))
def cas_pairs(J, K, Bsub):
    """joint (j1, j2) content on the subspace with orthonormal columns Bsub"""
    A = [(j + 1j * k) / 2 for j, k in zip(J, K)]; B = [(j - 1j * k) / 2 for j, k in zip(J, K)]
    CA = -sum(a @ a for a in A); CB = -sum(b @ b for b in B)
    CA = Bsub.conj().T @ CA @ Bsub; CB = Bsub.conj().T @ CB @ Bsub
    M = CA + np.pi * CB                                   # generic combination to read joint eigenvalues
    ev = np.linalg.eigvals(M)
    out = {}
    for lam in ev:
        best = None
        for j1 in (0, .5, 1, 1.5, 2, 2.5, 3):
            for j2 in (0, .5, 1, 1.5, 2, 2.5, 3):
                if abs(lam - (j1 * (j1 + 1) + np.pi * j2 * (j2 + 1))) < 1e-6: best = (j1, j2)
        out[best] = out.get(best, 0) + 1
    return {k: (v, v // int((2 * k[0] + 1) * (2 * k[1] + 1))) for k, v in sorted(out.items(), key=lambda t: str(t[0]))} if None not in out else out
print('(1) spacetime Lorentz acting on theta only, on the 64: (j1,j2): (dimension, multiplicity) =', cas_pairs(JT, KT, Bp))
# K acting on psi only: so(6) + so(4) Casimirs
so6 = [(c, d) for c in range(10) for d in range(c + 1, 10) if sgV[c] > 0 and sgV[d] > 0]
so4 = [(c, d) for c in range(10) for d in range(c + 1, 10) if sgV[c] < 0 and sgV[d] < 0]
C6 = -sum((gV[c] @ gV[d] / 2) @ (gV[c] @ gV[d] / 2) for c, d in so6)
C4 = -sum((gV[c] @ gV[d] / 2) @ (gV[c] @ gV[d] / 2) for c, d in so4)
PL = (np.eye(128) + chi_T) / 2
for name, P in (('theta-chirality +', PL), ('theta-chirality -', np.eye(128) - PL)):
    sub = np.linalg.svd(P @ Bp, full_matrices=False)
    Bs = sub[0][:, sub[1] > 1e-9]
    e6 = sorted(set(np.round(np.linalg.eigvals(Bs.conj().T @ C6 @ Bs).real, 4)))
    e4 = sorted(set(np.round(np.linalg.eigvals(Bs.conj().T @ C4 @ Bs).real, 4)))
    cv = sorted(set(np.round(np.linalg.eigvals(Bs.conj().T @ chi_V @ Bs), 4)))
    print(f'    {name}: dimension {Bs.shape[1]}, chirality of V on it {cv}, so(6) Casimir {e6}, so(4) Casimir {e4}')
print('    so each theta-chirality carries one half-spin module of V of dimension 16, and opposite chiralities carry opposite modules:')
print('    64 = (2,1) x 16 + (1,2) x 16-bar: one family and its conjugate, and nothing else.')
# (2) diagonal Lorentz
Jd = [a + b for a, b in zip(JT, JV)]; Kd = [a + b for a, b in zip(KT, KV)]
print('(2) diagonal Lorentz (induced connection) on the 64:', cas_pairs(Jd, Kd, Bp))
print('    psi sector alone, on the 128:', cas_pairs(JV, KV, np.eye(128, dtype=complex)))
# (3) hermiticity
nah = sum(1 for c in range(10) for d in range(c + 1, 10) if np.allclose((gV[c] @ gV[d]), -(gV[c] @ gV[d]).conj().T))
print('(3) generators g_c g_d of so(6,4) that are anti-Hermitian for the positive inner product:', nah, 'of 45')
# so(6,4)-invariant Hermitian form: <u, beta v> with beta = product of the positive (or negative) gammas
beta = np.eye(128, dtype=complex)
for c in range(10):
    if sgV[c] < 0: beta = beta @ gV[c]
beta = beta / np.sqrt(abs((beta @ beta)[0, 0])) if abs((beta @ beta)[0, 0]) > 0 else beta
for ph in (1, 1j):
    Hh = ph * beta
    if np.allclose(Hh, Hh.conj().T):
        inv = all(np.allclose((gV[c] @ gV[d]).conj().T @ Hh + Hh @ (gV[c] @ gV[d]), 0) for c in range(10) for d in range(c + 1, 10))
        wV, vV = np.linalg.eigh((chi_V + chi_V.conj().T) / 2)
        for sign, lab in ((1, 'one half-spin module'), (-1, 'the other')):
            Bh = vV[:, sign * wV > 0]
            ev = np.linalg.eigvalsh(Bh.conj().T @ Hh @ Bh)
            print(f'    invariant Hermitian form (invariant: {inv}) on {lab} (dimension {Bh.shape[1]} = 16 x 4 copies):',
                  (int((ev > 1e-9).sum()), int((ev < -1e-9).sum())), '(a block of zeros means the form pairs the two halves)')
# (4) confinement to a section
rng = np.random.default_rng(5)
print('(4) a superparticle confined supersymmetrically to a section g(x): the vertical odd coordinates are psi_A = theta^mu d_mu g_A.')
dg = rng.normal(size=(4, 10))            # d_mu g_A for a generic (non-covariantly-constant) section in some chart
cT = [gT[m] for m in range(4)]
slaved = [sum(dg[m, A] * cT[m] for m in range(4)) for A in range(10)]
span = np.linalg.matrix_rank(np.array([s.ravel() for s in slaved]))
print('    the ten operators theta^mu d_mu g_A span a space of dimension', span, '(at most 4: they lie in the span of the theta^mu);')
print('    their anticommutators are d_mu g_A d_nu g_B eta^{mu nu}, a form of rank at most 4 on the ten, not G.')
print('    for the tautological section with the Levi-Civita connection, nabla g = 0 and they vanish.')
