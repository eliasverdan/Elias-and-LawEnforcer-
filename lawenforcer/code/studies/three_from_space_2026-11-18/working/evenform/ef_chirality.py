# Scoping EVENFORM (19 Nov 2026, sub-agent). Script 2: the two gradings on fibre forms, and the invariant forms on X.
# Run: py -3.11 ef_chirality.py > ef_chirality_output.txt     (pre-registration: header of ef_ring.py, P-B1, P-B2)
# Part 1: Lambda(R^8) = S (x) S* through the Clifford map. Left multiplication by the chirality element G = (G (x) 1);
#         conjugation by G = (G (x) G). Which grading of forms is which, and do both anticommute with the symbol of d + d*.
# Part 2: invariant forms of the isotropy group on the tangent space R^2 (x) R^4 of X: Betti numbers, the form p,
#         its duality, and the eigenvalues of the two gradings on the three classes.
import itertools
import numpy as np

s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1]); I2 = np.eye(2)


def kron(*ms):
    out = np.eye(1)
    for m in ms:
        out = np.kron(out, m)
    return out


gam = []
for k in range(4):
    gam.append(kron(*([s3] * k + [s1] + [I2] * (3 - k))))
    gam.append(kron(*([s3] * k + [s2] + [I2] * (3 - k))))
for i in range(8):
    for j in range(8):
        assert np.allclose(gam[i] @ gam[j] + gam[j] @ gam[i], 2 * (i == j) * np.eye(16))
G = np.eye(16, dtype=complex)
for g in gam:
    G = G @ g
print('PART 1. Clifford algebra of R^8, spinors of dimension 16')
print('  G = product of the eight gammas: G^2 = 1:', np.allclose(G @ G, np.eye(16)), ' trace', np.round(np.trace(G).real, 6))
subsets = [c for k in range(9) for c in itertools.combinations(range(8), k)]


def cl(I):
    out = np.eye(16, dtype=complex)
    for i in I:
        out = out @ gam[i]
    return out


C = {I: cl(I) for I in subsets}
# the 256 matrices are a basis (trace-orthogonal)
gram = np.array([[np.trace(C[I].conj().T @ C[J]) for J in subsets] for I in subsets])
print('  the 256 products c(e_I) are trace-orthogonal, so forms = S (x) S*:', np.allclose(gram, 16 * np.eye(256)))
okp, okt, okc = True, True, True
tau_sign = {}
for I in subsets:
    A = C[I]
    okp &= np.allclose(G @ A @ G, (-1) ** len(I) * A)                     # G (x) G  = form parity
    Ic = tuple(sorted(set(range(8)) - set(I)))
    B = G @ A                                                             # G (x) 1
    c = np.trace(C[Ic].conj().T @ B) / 16
    okt &= np.allclose(B, c * C[Ic]) and np.isclose(abs(c), 1)
    tau_sign[I] = c
    for i in range(8):                                                    # left Clifford multiplication = e^ - i_e
        Lf = gam[i] @ A
        if i in I:
            J = tuple(x for x in I if x != i)
        else:
            J = tuple(sorted(I + (i,)))
        cc = np.trace(C[J].conj().T @ Lf) / 16
        okc &= np.allclose(Lf, cc * C[J])
print('  A -> G A G  equals (-1)^degree on every c(e_I)   [chirality (x) chirality = FORM PARITY]:', bool(okp))
print('  A -> G A    sends c(e_I) to (phase) c(e_complement) [chirality (x) 1 = HODGE-type grading tau]:', bool(okt))
print('  A -> gamma_i A  changes the degree by +-1 (= e_i wedge - contraction, the symbol of d + d*):', bool(okc))
print('  gamma_i anticommutes with G, hence the symbol anticommutes with BOTH gradings (one line of algebra):',
      all(np.allclose(g @ G + G @ g, 0) for g in gam))
print('  dimensions: tau = +1 on', 128, 'of 256 (S+ (x) S), form parity = +1 on',
      sum(1 for I in subsets if len(I) % 2 == 0), '(S+ (x) S+ + S- (x) S-)')

print(); print('PART 2. Invariant forms on the tangent space m = R^2 (x) R^4 of X = SO(6)/S(O(2)xO(4))')
idx = lambda a, i: 4 * a + i
gens = []
J2 = np.array([[0, -1.0], [1, 0]])
gens.append(np.kron(J2, np.eye(4)))
for i in range(4):
    for j in range(i + 1, 4):
        E = np.zeros((4, 4)); E[i, j] = 1; E[j, i] = -1
        gens.append(np.kron(np.eye(2), E))
outer = np.kron(np.diag([1.0, -1]), np.diag([1.0, 1, 1, -1]))            # second component of the isotropy group


def sort_sign(seq):
    seq = list(seq); sgn = 1
    for a in range(len(seq)):
        for b in range(len(seq) - 1 - a):
            if seq[b] > seq[b + 1]:
                seq[b], seq[b + 1] = seq[b + 1], seq[b]; sgn = -sgn
    return tuple(seq), sgn


def deriv(A, k):
    bas = list(itertools.combinations(range(8), k)); pos = {b: n for n, b in enumerate(bas)}
    M = np.zeros((len(bas), len(bas)))
    for n, I in enumerate(bas):
        for r, i in enumerate(I):
            for j in range(8):
                if A[j, i] != 0:
                    new = list(I); new[r] = j
                    if len(set(new)) < k:
                        continue
                    srt, sg = sort_sign(new)
                    M[pos[srt], n] += sg * A[j, i]
    return M, bas


def diag_act(D, k):
    bas = list(itertools.combinations(range(8), k))
    return np.diag([np.prod([D[i, i] for i in I]) for I in bas])


def null(M, tol=1e-9):
    u, s, vt = np.linalg.svd(M)
    return vt[np.sum(s > tol):].T


b0, bX, pform = [], [], None
for k in range(9):
    stack = np.vstack([deriv(A, k)[0] for A in gens])
    N = null(stack)
    b0.append(N.shape[1])
    if N.shape[1]:
        O = N.T @ diag_act(outer, k) @ N                                  # outer element on the invariants
        w, W = np.linalg.eigh((O + O.T) / 2)
        inv = N @ W[:, w > 0.5]
        bX.append(inv.shape[1])
        if k == 4:
            pform = inv[:, 0]; bas4 = list(itertools.combinations(range(8), 4))
    else:
        bX.append(0)
print('  invariant k-forms, k = 0..8, identity component SO(2)xSO(4) (= Betti numbers of Q4):', b0, ' sum', sum(b0))
print('  invariant k-forms, k = 0..8, full isotropy S(O(2)xO(4))    (= Betti numbers of X): ', bX, ' sum', sum(bX))
full = tuple(range(8))


def star4(vec):
    out = np.zeros_like(vec); pos = {b: n for n, b in enumerate(bas4)}
    for n, I in enumerate(bas4):
        Ic = tuple(sorted(set(full) - set(I)))
        _, sg = sort_sign(I + Ic)
        out[pos[Ic]] += sg * vec[n]
    return out


sp_ = star4(pform)
eta_p = float(sp_ @ pform / (pform @ pform))
wedge = sum(pform[n] * pform[bas4.index(tuple(sorted(set(full) - set(I))))] * sort_sign(I + tuple(sorted(set(full) - set(I))))[1]
            for n, I in enumerate(bas4))
print('  the invariant four-form p: number of non-zero components', int(np.sum(abs(pform) > 1e-9)),
      ';  *p = eta p with eta =', round(eta_p, 9), ' (exactly dual or anti-dual:', np.allclose(sp_, eta_p * pform), ')')
print('  p ^ p = (', round(float(wedge), 9), ') vol  for |p|^2 =', round(float(pform @ pform), 9),
      ' -> p^2 != 0, and *p = +p in the orientation where the integral of p^2 is positive')
# the two gradings on the three classes, in the Clifford picture
one = C[()]; vol = C[full]; pc = sum(pform[n] * C[I] for n, I in enumerate(bas4))
classes = [one, pc, vol]
names = ['1', 'p', 'vol']


def coords(A):
    Mb = np.array([c.flatten() for c in classes]).T
    sol, res, *_ = np.linalg.lstsq(Mb, A.flatten(), rcond=None)
    assert np.allclose(Mb @ sol, A.flatten())
    return sol


tau = np.array([coords(G @ A) for A in classes]).T
par = np.array([coords(G @ A @ G) for A in classes]).T
print('  on span{1, p, vol} (the harmonic classes):')
print('    tau = G (x) 1 :', np.round(tau.real, 6).tolist(), ' eigenvalues', np.round(np.sort(np.linalg.eigvals(tau).real), 6))
print('    parity = G (x) G :', np.round(par.real, 6).tolist(), ' eigenvalues', np.round(np.sort(np.linalg.eigvals(par).real), 6))
ev = np.sort(np.linalg.eigvals(tau).real)
print('    => Hodge grading: the three split', int(np.sum(ev > 0)), '+', int(np.sum(ev < 0)), ', net', int(round(ev.sum())),
      ' (overall sign = orientation convention);  form parity: 3 + 0, net 3')

print(); print('PART 3. The counts as twisted Dirac indices (chi = 3, sigma = 1, A-hat = 0; [R] REPORT_KINDEX table)')
chi, sig = 3, 1
print('  index(D x S+) = (sigma + chi)/2 =', (sig + chi) // 2, ';  index(D x S-) = (sigma - chi)/2 =', (sig - chi) // 2)
print('  ungraded twist  S (x) 16            : net 16_L =', (sig + chi) // 2 + (sig - chi) // 2, ' (as 2 left + 1 right: one mirror)')
print('  graded twist    S+ (x) 16 + S- (x) 16c: net 16_L =', (sig + chi) // 2 - (sig - chi) // 2,
      ' (a right-handed conjugate 16 is a left-handed 16)')
print('  dimension check of the graded content: 8 x 16 + 8 x 16 =', 8 * 16 + 8 * 16,
      '= one half-spinor of an 18-dimensional orthogonal group (G_18 = G_8 (x) G_10)')
