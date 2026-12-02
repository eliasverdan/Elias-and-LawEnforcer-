# b2_littlegroups.py  (Scoping CFL, LEAD B)  little groups of the condensate orientations, massless fermions,
# and what the residual group still allows.
#
# EXPECTED OUTCOME (written before the first run; not edited afterwards):
#  V1 control, nu_R nu_R in (10,1,3):         stabiliser dim 12, centre 1 (SU(3)xSU(2)_LxU(1)_Y), hypercharges of the
#                                             16 in ratio (Q 1/6, u^c -2/3, d^c 1/3, L -1/2, e^c 1, nu^c 0); 1 massive Weyl.
#  V2a (1,2,2) aligned (Phi unitary, k=1):    dim 18, centre 0 (SU(4) x SU(2)_V); no massless fermion.
#  V2b (1,2,2) generic (kappa != kappa'):     dim 16, centre 1 (SU(4) x U(1)); no massless fermion.
#  V3a RR sextet, Sigma = J (|a| = |b|):      dim 16, centre 0 (Sp(4) x SU(2)_L x SU(2)_R); psi_R all massive, 8 psi_L massless.
#  V3b RR sextet, |a| != |b|:                 dim 12, centre 0 (SU(2)xSU(2) x SU(2)_L x SU(2)_R).
#  V3c RR sextet, rank 2 (b = 0):             dim 13 (SU(2)xSU(2)xU(1) x L x R), 4 psi_R massless.
#  V4  RR (10,1,1), k = 2, colour identity:   gauge stabiliser dim 12 (SO(4) x L x R).
#  V5  after V3a: invariant LL bilinears (k=1): exactly 1 (the LL sextet along the conjugate J); with it the group is
#      unchanged (dim 16) and no fermion is massless. Invariant RR and LR bilinears beyond the vev: none.
#  V6  B-L and colour: B-L is NOT in the stabiliser of V3a; SU(3)_c intersect stabiliser has dim 3 (an SU(2)).
#  V7  Sp(4) Casimirs on 4 x 4 (numerical): 0, 2, 3 with multiplicities 1, 5, 10; C2(4) = 5/4.
import numpy as np, itertools
np.set_printoptions(linewidth=200, precision=4, suppress=True)

def su_gens(N):
    g = []
    for i in range(N):
        for j in range(i + 1, N):
            a = np.zeros((N, N), complex); a[i, j] = a[j, i] = 0.5; g.append(a)
            a = np.zeros((N, N), complex); a[i, j] = -0.5j; a[j, i] = 0.5j; g.append(a)
    for d in range(1, N):
        a = np.zeros((N, N), complex)
        for i in range(d): a[i, i] = 1
        a[d, d] = -d
        g.append(a / np.sqrt(2 * d * (d + 1)))
    return g
T4, T2 = su_gens(4), su_gens(2)
I2, I4 = np.eye(2), np.eye(4)
Z8 = np.zeros((8, 8), complex)
def blk(a, b):
    return np.block([[a, Z8], [Z8, b]])
# basis: psi_L = 4 (x) 2_L  (index 2*a+i),  psi_R = 4bar (x) 2_R ; total 16 per family
G = []
for t in T4: G.append(('4', blk(np.kron(t, I2), np.kron(-t.T, I2))))
for t in T2: G.append(('L', blk(np.kron(I4, t), Z8)))
for t in T2: G.append(('R', blk(Z8, np.kron(I4, t))))
BL = blk(np.kron(np.diag([1/3, 1/3, 1/3, -1]), I2), np.kron(-np.diag([1/3, 1/3, 1/3, -1]), I2))
T3R = blk(Z8, np.kron(I4, np.diag([0.5, -0.5])))

def fam(gens, k):
    return [np.kron(g, np.eye(k)) for g in gens]

def stabiliser(M, gens):
    cols = []
    for g in gens:
        X = g.T @ M + M @ g
        cols.append(np.concatenate([X.real.ravel(), X.imag.ravel()]))
    A = np.array(cols).T
    u, s, vt = np.linalg.svd(A)
    null = vt[np.sum(s > 1e-9):]
    return null  # rows: real coefficient vectors

def centre_dim(null, gens):
    hs = [sum(c * g for c, g in zip(row, gens)) for row in null]
    if not hs: return 0, hs
    cols = []
    for h in hs:
        cols.append(np.concatenate([np.concatenate([(h @ h2 - h2 @ h).real.ravel(), (h @ h2 - h2 @ h).imag.ravel()]) for h2 in hs]))
    A = np.array(cols).T
    s = np.linalg.svd(A, compute_uv=False)
    return len(hs) - int(np.sum(s > 1e-9)), hs

def report(name, M, k=1, extra=None):
    gens = fam([g for _, g in G], k)
    null = stabiliser(M, gens)
    cd, hs = centre_dim(null, gens)
    rank = np.linalg.matrix_rank(M, tol=1e-9)
    nL = 8 * k - np.linalg.matrix_rank(M[:, [i for i in range(16 * k) if (i // k) < 8]], tol=1e-9)
    print("%-44s stabiliser dim %2d, centre %d; massless Weyl: %2d of %d" % (name, len(null), cd, 16 * k - rank, 16 * k))
    return null, hs, gens

def sym(M): return M + M.T
eps = np.array([[0, 1], [-1, 0]], complex)
J = np.kron(I2, eps)   # symplectic form on colour, pairs (1,2),(3,4)
def RR(c4, c2):
    M = np.zeros((16, 16), complex); M[8:, 8:] = np.kron(c4, c2); return M
def LL(c4, c2):
    M = np.zeros((16, 16), complex); M[:8, :8] = np.kron(c4, c2); return M
def LR(phi):
    M = np.zeros((16, 16), complex); M[:8, 8:] = np.kron(I4, phi); return sym(M)

# V1
e = np.zeros(8); e[2 * 3 + 0] = 1
M = RR(np.diag([0, 0, 0, 1.0]), np.diag([1.0, 0]))
null, hs, gens = report("V1 nu_R nu_R (10,1,3)", M)
# central generator = hypercharge?
cols = []
for h in hs:
    cols.append(np.concatenate([np.concatenate([(h @ h2 - h2 @ h).real.ravel(), (h @ h2 - h2 @ h).imag.ravel()]) for h2 in hs]))
u, s, vt = np.linalg.svd(np.array(cols).T)
zc = vt[-1]; Y = sum(c * h for c, h in zip(zc, hs))
Y = Y / Y[0, 0] * (1 / 6)
print("   central generator, normalised to Y(Q)=1/6: diag =", np.round(np.diag(Y).real, 4))
print("   equals T3R + (B-L)/2 :", np.allclose(Y, T3R + BL / 2))
# V2
report("V2a (1,2,2) aligned, Phi = 1", LR(I2))
report("V2a' (1,2,2) aligned, Phi = eps", LR(eps))
report("V2b (1,2,2) generic, Phi = diag(1,0.4)", LR(np.diag([1, 0.4])))
report("V2c (1,2,2) rank one, Phi = diag(1,0)", LR(np.diag([1, 0.0])))
# V3
n3a, hs3a, gens = report("V3a RR sextet, Sigma = J", RR(J, eps))
report("V3b RR sextet, Sigma = (eps, 0.5 eps)", RR(np.kron(np.diag([1, 0.5]), eps), eps))
report("V3c RR sextet, Sigma = (eps, 0)", RR(np.kron(np.diag([1, 0.0]), eps), eps))
report("V3d RR sextet, Sigma = (eps, i eps)", RR(np.kron(np.diag([1, 1j]), eps), eps))
# V4, k = 2
def famM(M16, F): return np.kron(M16, F)
M4 = famM(RR(I4, eps), eps)
report("V4 RR (10,1,1), k=2, colour 1, family eps", M4, k=2)
M3k = famM(RR(J, eps), np.eye(2))
report("V3a at k=2, family delta", M3k, k=2)
M2k = famM(LR(I2), np.eye(2))
report("V2a at k=2, family delta", M2k, k=2)
# V5 invariant bilinears under the V3a stabiliser
def invariant_bilinears(hs, block):
    idx = {'LL': (range(0, 8), range(0, 8)), 'RR': (range(8, 16), range(8, 16)), 'LR': (range(0, 8), range(8, 16))}[block]
    basis = []
    for i in idx[0]:
        for j in idx[1]:
            if block != 'LR' and j < i: continue
            B = np.zeros((16, 16), complex); B[i, j] = 1
            B = B + B.T if i != j else B
            basis.append(B)
    cols = []
    for B in basis:
        cols.append(np.concatenate([np.concatenate([(h.T @ B + B @ h).real.ravel(), (h.T @ B + B @ h).imag.ravel()]) for h in hs]))
    A = np.array(cols).T
    # complex coefficients: treat real and imaginary coefficient separately -> complex nullity = real nullity / 2
    A2 = np.hstack([A, np.array([np.concatenate([np.concatenate([(1j * (h.T @ B + B @ h)).real.ravel(), (1j * (h.T @ B + B @ h)).imag.ravel()]) for h in hs]) for B in basis]).T])
    s = np.linalg.svd(A2, compute_uv=False)
    return (A2.shape[1] - int(np.sum(s > 1e-9))) // 2
print("V5 invariant symmetric bilinears (k=1, family-symmetric) under the V3a stabiliser: LL %d, RR %d, LR %d"
      % tuple(invariant_bilinears(hs3a, b) for b in ('LL', 'RR', 'LR')))
Jc = np.linalg.inv(J).T
for cand, nm in ((LL(J, eps), "LL J"), (LL(Jc, eps), "LL J^-T")):
    print("   %s invariant under V3a stabiliser: %s" % (nm, all(np.allclose(h.T @ cand + cand @ h, 0) for h in hs3a)))
report("V5 RR sextet J + LL sextet J", RR(J, eps) + LL(J, eps))
# V6
print("V6 B-L in V3a stabiliser:", np.allclose(BL.T @ RR(J, eps) + RR(J, eps) @ BL, 0))
su3 = [g for (lab, g), t in zip(G[:15], T4) if abs(t[3, :]).sum() + abs(t[:, 3]).sum() < 1e-12]
print("   SU(3)_c generators found:", len(su3), "; dim of SU(3)_c intersect V3a stabiliser:", len(stabiliser(RR(J, eps), su3)))
print("   stabiliser of V3a inside {SU(3)_c, B-L, T3R, SU(2)_L} :", len(stabiliser(RR(J, eps), su3 + [BL, T3R] + [g for l, g in G if l == 'L'])))
# V7 Sp(4) Casimirs on 4 x 4
sp = [sum(c * t for c, t in zip(row, T4)) for row in stabiliser(J.astype(complex), [-t.T for t in T4])]
# orthonormalise wrt tr(ab) = 1/2 delta
Gm = np.array([[np.trace(a @ b).real for b in sp] for a in sp]); w, v = np.linalg.eigh(Gm)
spn = [sum(v[i, n] * sp[i] for i in range(len(sp))) / np.sqrt(2 * w[n]) for n in range(len(sp))]
C4 = sum(a @ a for a in spn)
big = sum((np.kron(a, I4) + np.kron(I4, a)) @ (np.kron(a, I4) + np.kron(I4, a)) for a in spn)
ev = np.round(np.linalg.eigvalsh(big), 6)
print("V7 dim sp(4) =", len(sp), "; C2(4) =", np.round(C4[0, 0].real, 6), "; C2 on 4x4:", {float(x): int(np.sum(ev == x)) for x in sorted(set(ev))})
# CHOICE C2 (added after run 1, header untouched): the expected "Y = T3R + (B-L)/2" check printed False only because the
# vev was put on the isospin-up component; in this labelling Y = (B-L)/2 - T3R. Check that instead.
print("V1 (C2) central generator equals (B-L)/2 - T3R :", np.allclose(Y, BL / 2 - T3R))
