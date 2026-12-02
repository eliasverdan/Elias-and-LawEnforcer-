"""S10b: one-loop gauge dressing of a Majorana mass matrix M in Sym^2(C^8) (H -> g H g^T): the exchange of one PS gauge boson
between the two legs gives delta M ~ (g^2/16 pi^2) log * C(M), C(M) = sum_a T_a M T_a^T (sum over su(4) and su(2)_R separately,
couplings g4 = gR at the spectral boundary).  C is PS-equivariant, hence diagonal on (10,1,3) + (6,1,1).  Test: eigenvalues of C
on the two components; rank of M + eps C(M) for the D5 line vs entangled lines (does radiative dressing keep a LINE a line?)."""
from p_common import *
def P6(H):
    Ht = H.reshape(4, 2, 4, 2); return ((Ht - Ht.transpose(2, 1, 0, 3))/2).reshape(8, 8)
def C(M, gens): return sum(t @ M @ t.T for t in gens)
T4g = [np.kron(t, f2) for t in T4]; T2g = [np.kron(e4, t) for t in T2]
rng = np.random.default_rng(2)
Hs = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); Hs = Hs + Hs.T
A10, A6 = Hs - P6(Hs), P6(Hs)
for nm, gens in (('su(4)', T4g), ('su(2)_R', T2g)):
    c10 = np.vdot(A10, C(A10, gens))/np.vdot(A10, A10); c6 = np.vdot(A6, C(A6, gens))/np.vdot(A6, A6)
    res = np.linalg.norm(C(A10, gens) - c10*A10) + np.linalg.norm(C(A6, gens) - c6*A6)
    print("C_%-8s eigenvalue on (10,1,3): %+.4f   on (6,1,1): %+.4f   (equivariance residual %.1e)" % (nm, c10.real, c6.real, res))
print()
def line(t):
    Z = np.cos(t)*np.outer(e4[LEP], f2[UP]) + np.sin(t)*np.outer(e4[0], f2[DN]); z = vecZ(Z.astype(complex)); return np.outer(z, z)
for t, nm in ((0.0, 'D5 line'), (0.1, 'Schmidt t = 0.1'), (np.pi/4, 'max entangled')):
    M = line(t); dM = C(M, T4g) + C(M, T2g)
    for eps in (1e-2,):
        s = np.linalg.svd(M + eps*dM, compute_uv=False)
        print("%-16s |P6 M|/|M| = %.3f   singular values of M + 0.01 C(M): %s" % (nm, np.linalg.norm(P6(M))/np.linalg.norm(M),
              np.array2string(s[s > 1e-12], precision=4)))
