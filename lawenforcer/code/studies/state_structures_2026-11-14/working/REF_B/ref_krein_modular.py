# Referee B, 14 Nov 2026. Independent recomputation of QB's B5 branch (d) (working/Q/krein_modular_check.py was READ
# for conventions only; nothing imported). Different Clifford construction: Cl(10) = Cl(6) (x) Cl(4) "adapted" form,
#   Gamma_i     = g6_i (x) 1_4          i = 0..5   (V_+, the six positive DeWitt directions; so(6) = su(4))
#   Gamma_{6+a} = c6   (x) g4_a         a = 0..3   (V_-, the four negative directions; so(4) = su(2) + su(2))
# so the two PS-sectors of the chiral 16 are explicit tensor products S6^+- (x) S4^+- = C^4 (x) C^2 and product /
# entangled vectors can be written down directly.
# Checks:
#  K1  so(6,4)-invariant Hermitian forms on the 16 (and on the 32); PS-invariant Hermitian forms on the 16.
#  K2  eta = Gamma_6 Gamma_7 Gamma_8 Gamma_9 (SO(4) chirality) is invariant, = +-1 on the two PS sectors; PS irreducible
#      on each sector; induced form on Sym^2(R) = +1, on Sym^2(L) = +1, on L (x) R = -1 (cf. record B31, MM9:27-45).
#  K3  [eta, k] = 0 (T3R-even).
#  K4  relative modular operator of two majorants: Delta = h1^{-1} h2 = e^{-2X}; Delta^{it} block off-diagonal (R <-> L).
#  K5  stabiliser dimensions (boosts i*p, compact k, total so(6,4)) for many Majorana configurations H in Sym^2(C^8_R),
#      in both the Sym^2(16) action (X H + H X^T) and the dual action (X^T H + H X).
#  K6  the states fixed by SOME relative modular flow: maximal kernel of X_LR over X in p, and the stabilisers of
#      higher-rank states whose range lies in such a kernel.
import numpy as np
np.set_printoptions(precision=4, suppress=True, linewidth=150)
TOL = 1e-9
s0 = np.eye(2, dtype=complex); s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex); s3 = np.array([[1, 0], [0, -1]], complex)
def kr(*ms):
    out = np.eye(1, dtype=complex)
    for m in ms: out = np.kron(out, m)
    return out
# Cl(6) on C^8 (Hermitian, square 1)
g6 = [kr(s1, s0, s0), kr(s2, s0, s0), kr(s3, s1, s0), kr(s3, s2, s0), kr(s3, s3, s1), kr(s3, s3, s2)]
c6 = (-1j)**3 * g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]
# Cl(4) on C^4
g4 = [kr(s1, s0), kr(s2, s0), kr(s3, s1), kr(s3, s2)]
c4 = (-1)**2 * g4[0] @ g4[1] @ g4[2] @ g4[3]
assert np.allclose(c6 @ c6, np.eye(8)) and np.allclose(c6, c6.conj().T)
assert np.allclose(c4 @ c4, np.eye(4)) and np.allclose(c4, c4.conj().T)
Gam = [kr(g, np.eye(4)) for g in g6] + [kr(c6, g) for g in g4]
for a in range(10):
    for b in range(10):
        assert np.allclose(Gam[a] @ Gam[b] + Gam[b] @ Gam[a], 2*(a == b)*np.eye(32))
G11 = kr(c6, c4)          # chirality (commutes with all M_ab, anticommutes with every Gamma)
for a in range(10): assert np.allclose(G11 @ Gam[a] + Gam[a] @ G11, 0)
# chiral 16 = G11 = +1 = (S6+ x S4+) + (S6- x S4-); build an explicit adapted basis
def eigsp(A, val):
    w, V = np.linalg.eigh((A + A.conj().T)/2); return V[:, np.abs(w - val) < 1e-8]
S6p, S6m = eigsp(c6, 1), eigsp(c6, -1)     # 8 x 4 each
S4p, S4m = eigsp(c4, 1), eigsp(c4, -1)     # 4 x 2 each
B_pp = np.kron(S6p, S4p)   # 32 x 8 : S6+ (x) S4+
B_mm = np.kron(S6m, S4m)   # 32 x 8 : S6- (x) S4-
B16 = np.hstack([B_pp, B_mm])                 # 32 x 16, orthonormal, basis of the chiral 16
assert np.allclose(B16.conj().T @ B16, np.eye(16))
assert np.allclose(G11 @ B16, B16)
r16 = lambda X: B16.conj().T @ X @ B16
M = {}
for a in range(10):
    for b in range(a+1, 10):
        M[(a, b)] = 0.25*(Gam[a] @ Gam[b] - Gam[b] @ Gam[a])
kgen = [r16(M[ab]) for ab in M if (ab[0] < 6 and ab[1] < 6) or (ab[0] >= 6 and ab[1] >= 6)]
pgen = [r16(M[ab]) for ab in M if ab[0] < 6 <= ab[1]]
ipgen = [1j*X for X in pgen]                  # Hermitian boosts
so64 = kgen + ipgen
print("K0 dims: k %d  p %d  so(6,4) %d" % (len(kgen), len(pgen), len(so64)))
for X in kgen: assert np.allclose(X, -X.conj().T)
for X in ipgen: assert np.allclose(X, X.conj().T)

def herm_basis(n):
    bas = []
    for i in range(n):
        for j in range(i, n):
            E = np.zeros((n, n), complex); E[i, j] = E[j, i] = 1; bas.append(E)
            if i != j:
                F = np.zeros((n, n), complex); F[i, j] = 1j; F[j, i] = -1j; bas.append(F)
    return bas
def invariant_forms(gens, n):
    bas = herm_basis(n)
    blocks = []
    for X in gens:
        cols = [(X.conj().T @ B + B @ X).ravel() for B in bas]
        A = np.array(cols).T
        blocks.append(np.vstack([A.real, A.imag]))
    A = np.vstack(blocks)
    Gm = A.T @ A                                   # real symmetric n^2 x n^2; null space = invariant forms
    w, V = np.linalg.eigh(Gm)
    null = V[:, w < 1e-8*max(1.0, w.max())].T
    return [sum(c*B for c, B in zip(v, bas)) for v in null]

# K1
f16 = invariant_forms(so64, 16)
print("K1 dim so(6,4)-invariant Hermitian forms on the chiral 16:", len(f16))
fPS = invariant_forms(kgen, 16)
print("   dim PS-invariant (k-invariant) Hermitian forms on the 16:", len(fPS), "(expect 2: a P_L + b P_R)")
kgen32 = [M[ab] for ab in M if (ab[0] < 6 and ab[1] < 6) or (ab[0] >= 6 and ab[1] >= 6)]
ip32 = [1j*M[ab] for ab in M if ab[0] < 6 <= ab[1]]
f32 = invariant_forms(kgen32 + ip32, 32)
print("   dim so(6,4)-invariant Hermitian forms on the Dirac 32 (= 16 + 16'):", len(f32))

# K2
eta = r16(Gam[6] @ Gam[7] @ Gam[8] @ Gam[9])
print("K2 eta Hermitian, eta^2 = 1:", np.allclose(eta, eta.conj().T), np.allclose(eta @ eta, np.eye(16)))
print("   eta invariant under so(6,4):", max(np.abs(X.conj().T @ eta + eta @ X).max() for X in so64) < 1e-12)
Bf = f16[0]/np.abs(f16[0]).max()
cfit = np.vdot(eta.ravel(), Bf.ravel())/np.vdot(eta.ravel(), eta.ravel())
print("   the unique invariant form is a real multiple of eta:", np.allclose(Bf, cfit*eta), " factor %.4f%+.4fi" % (cfit.real, cfit.imag))
print("   eta in adapted basis = diag(+1 on S6+ x S4+, -1 on S6- x S4-)?",
      np.allclose(eta, np.diag([1]*8 + [-1]*8)), "or the opposite:", np.allclose(eta, np.diag([-1]*8 + [1]*8)))
# which so(4) ideal acts on which sector
so4 = [r16(M[(a, b)]) for a in range(6, 10) for b in range(a+1, 10)]
# self-dual / anti-self-dual combinations
Jp = [r16(M[(6, 7)] + M[(8, 9)]), r16(M[(6, 8)] - M[(7, 9)]), r16(M[(6, 9)] + M[(7, 8)])]
Jm = [r16(M[(6, 7)] - M[(8, 9)]), r16(M[(6, 8)] + M[(7, 9)]), r16(M[(6, 9)] - M[(7, 8)])]
def blk(X, s, t):
    i = slice(0, 8) if s == 'P' else slice(8, 16); j = slice(0, 8) if t == 'P' else slice(8, 16)
    return X[i, j]
print("   ideal J+ acts on (pp sector, mm sector): norms",
      [round(float(np.linalg.norm(blk(X, 'P', 'P'))), 3) for X in Jp], [round(float(np.linalg.norm(blk(X, 'M', 'M'))), 3) for X in Jp])
print("   ideal J- acts on (pp sector, mm sector): norms",
      [round(float(np.linalg.norm(blk(X, 'P', 'P'))), 3) for X in Jm], [round(float(np.linalg.norm(blk(X, 'M', 'M'))), 3) for X in Jm])
# irreducibility of PS on each sector (commutant dimension)
def commutant_dim(gens):
    n = gens[0].shape[0]
    A = np.vstack([np.kron(np.eye(n), Y) - np.kron(Y.T, np.eye(n)) for Y in gens])
    return n*n - np.linalg.matrix_rank(A, tol=1e-9)
kP = [X[:8, :8] for X in kgen]; kM = [X[8:, 8:] for X in kgen]
print("   commutant dim of PS on pp sector:", commutant_dim(kP), " on mm sector:", commutant_dim(kM))
# induced forms on two-fermion spaces
eP = eta[:8, :8]; eM = eta[8:, 8:]
print("   induced form eta(x)eta on Sym^2(pp) = +1:", np.allclose(np.kron(eP, eP), np.eye(64)),
      "; on Sym^2(mm) = +1:", np.allclose(np.kron(eM, eM), np.eye(64)),
      "; on pp (x) mm = -1:", np.allclose(np.kron(eP, eM), -np.eye(64)))
# K3
print("K3 [eta, k] = 0 :", max(np.abs(eta @ X - X @ eta).max() for X in kgen) < 1e-12,
      "; {eta, i p} = 0 :", max(np.abs(eta @ X + X @ eta).max() for X in ipgen) < 1e-12)

# K4: relative modular operator of two majorants
rng = np.random.default_rng(20261114)
def expmh(Hm, t=1.0):
    w, V = np.linalg.eigh((Hm + Hm.conj().T)/2); return V @ np.diag(np.exp(t*w)) @ V.conj().T
c = rng.normal(size=len(ipgen)); Xb = 0.4*sum(ci*X for ci, X in zip(c, ipgen))/np.linalg.norm(c)
g = expmh(Xb)                                     # element of Spin(6,4) (Hermitian positive boost)
print("K4 g preserves the Krein form (g^dag eta g = eta):", np.allclose(g.conj().T @ eta @ g, eta))
h1 = np.eye(16)                                   # majorant of fundamental symmetry eta
J2 = g @ eta @ np.linalg.inv(g)                   # second fundamental symmetry
h2 = eta @ J2                                     # Gram matrix of x -> K(x, J2 x) = x^dag eta J2 x
print("   h2 Hermitian positive:", np.allclose(h2, h2.conj().T), bool(np.all(np.linalg.eigvalsh((h2 + h2.conj().T)/2) > 0)))
print("   Delta = h1^-1 h2 = exp(-2X):", np.allclose(h2, expmh(Xb, -2.0)))
gen = -2*Xb                                       # Delta^{it} = exp(i t gen)
print("   generator of Delta^{it} block off-diagonal (maps pp <-> mm only):",
      np.allclose(gen[:8, :8], 0) and np.allclose(gen[8:, 8:], 0))

# K5: Majorana configurations in Sym^2 of one sector.  Choose the "R" sector = mm block (S6- x S4-): basis vectors
# B16 columns 8..15 are kron(S6m[:, i], S4m[:, al]) -> index 2*i + al: an explicit C^4 (x) C^2.
def sector_embed(H8, sector='M'):
    H16 = np.zeros((16, 16), complex)
    if sector == 'M': H16[8:, 8:] = H8
    else: H16[:8, :8] = H8
    return H16
def stab_dim(H16, gens, dual=False):
    rows = []
    for X in gens:
        Y = (X.T @ H16 + H16 @ X) if dual else (X @ H16 + H16 @ X.T)
        rows.append(np.concatenate([Y.real.ravel(), Y.imag.ravel()]))
    return len(gens) - np.linalg.matrix_rank(np.array(rows), tol=1e-8)
e4 = np.eye(4); e2 = np.eye(2)
def vec(a, b): return np.kron(a, b)
def unit(v): return v/np.linalg.norm(v)
a1, a2, a3, a4 = e4; b1, b2 = e2
ra = unit(rng.normal(size=4) + 1j*rng.normal(size=4)); rb = unit(rng.normal(size=2) + 1j*rng.normal(size=2))
states = {}
states["D5 product a1 x b1"] = np.outer(vec(a1, b1), vec(a1, b1))
states["D5 product random"] = np.outer(vec(ra, rb), vec(ra, rb))
vE = unit(vec(a1, b1) + vec(a2, b2)); states["E max-entangled rank one"] = np.outer(vE, vE)
vP = unit(np.cos(0.4)*vec(a1, b1) + np.sin(0.4)*vec(a2, b2)); states["partially entangled rank one"] = np.outer(vP, vP)
Wn = np.zeros((8, 8), complex)
A_as = np.outer(a1, a2) - np.outer(a2, a1); B_as = np.outer(b1, b2) - np.outer(b2, b1)
states["null sextet (a1^a2)(b1^b2), rank 4"] = np.kron(A_as, B_as)
Om = np.outer(a1, a2) - np.outer(a2, a1) + np.outer(a3, a4) - np.outer(a4, a3)
states["Sp(4) sextet Omega x eps, rank 8"] = np.kron(Om, B_as)
states["spread 1_8"] = np.eye(8, dtype=complex)
states["decuplet rank 2: (a1 a1^T) x 1_2"] = np.kron(np.outer(a1, a1), np.eye(2))
states["decuplet rank 2: (a1a1^T + a2a2^T) x b1b1^T"] = np.kron(np.outer(a1, a1) + np.outer(a2, a2), np.outer(b1, b1))
states["decuplet rank 4: (a1a1^T+a2a2^T) x 1_2"] = np.kron(np.outer(a1, a1) + np.outer(a2, a2), np.eye(2))
states["rank 2: a1b1 a1b1^T + a2b2 a2b2^T"] = np.outer(vec(a1, b1), vec(a1, b1)) + np.outer(vec(a2, b2), vec(a2, b2))
Rr = rng.normal(size=(8, 2)) + 1j*rng.normal(size=(8, 2)); states["generic rank 2"] = Rr @ Rr.T
Rr4 = rng.normal(size=(8, 4)) + 1j*rng.normal(size=(8, 4)); states["generic rank 4"] = Rr4 @ Rr4.T
Rr8 = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); states["generic full rank"] = Rr8 + Rr8.T
print("K5 stabiliser dimensions, H in Sym^2 of the mm sector [boosts i*p | compact k | total so(6,4)],"
      " action X H + H X^T  /  dual action X^T H + H X:")
for name, H8 in states.items():
    assert np.allclose(H8, H8.T)
    H16 = sector_embed(H8, 'M')
    d = (stab_dim(H16, ipgen), stab_dim(H16, kgen), stab_dim(H16, so64))
    dd = (stab_dim(H16, ipgen, True), stab_dim(H16, kgen, True), stab_dim(H16, so64, True))
    print("   %-46s rank %d   %s   /   %s" % (name, np.linalg.matrix_rank(H8, tol=1e-9), d, dd))
# same for the other sector (parity image) as a symmetry check
print("   parity check, same states placed in Sym^2 of the pp sector (action X H + H X^T):")
for name in ["D5 product a1 x b1", "E max-entangled rank one", "null sextet (a1^a2)(b1^b2), rank 4", "spread 1_8"]:
    H16 = sector_embed(states[name], 'P')
    print("   %-46s %s" % (name, (stab_dim(H16, ipgen), stab_dim(H16, kgen), stab_dim(H16, so64))))

# K6: which states are fixed by SOME relative modular flow?  X.H = 0 <=> X_LR kills range(H).  Kernel of X_LR
# (mm -> pp block of X) over X in i*p: random search plus the Cartan-type element.
def ker_LR(X):
    XLR = X[:8, 8:]                    # maps mm sector -> pp sector
    u, s, vh = np.linalg.svd(XLR)
    return vh[np.sum(s > 1e-9):].conj().T     # 8 x k basis of kernel in the mm sector
mx = 0
for _ in range(2000):
    cc = rng.normal(size=24); X = sum(ci*Y for ci, Y in zip(cc, ipgen))
    mx = max(mx, ker_LR(X).shape[1])
print("K6 max dim ker(X_LR) over 2000 random boosts:", mx)
Xc2 = r16(1j*(Gam[0] @ Gam[6] + Gam[1] @ Gam[7])/2)          # "rank-2 Cartan" boost, equal hyperbolic angles
Xc4 = r16(1j*(Gam[0] @ Gam[6] + Gam[1] @ Gam[7] + Gam[2] @ Gam[8] + Gam[3] @ Gam[9])/2)
Xc1 = r16(1j*(Gam[0] @ Gam[6])/2)
Xc22 = r16(1j*(Gam[0] @ Gam[6] + Gam[1] @ Gam[7] + 2*Gam[2] @ Gam[8] + 2*Gam[3] @ Gam[9])/2)
for nm, X in [("single boost  t A1", Xc1), ("t(A1+A2)", Xc2), ("t(A1+A2+A3+A4)", Xc4), ("t(A1+A2)+2t(A3+A4)", Xc22)]:
    print("   dim ker X_LR for %-22s: %d" % (nm, ker_LR(X).shape[1]))
# a general element of p is K-conjugate to a Cartan element sum t_j A_j; the maximal kernel is reached at t1=t2, t3=t4=0
Kb = ker_LR(Xc2)                                     # 8 x 4
# describe the kernel in C^4 (x) C^2 terms: Schmidt ranks of kernel vectors, and whether it contains product vectors
def schmidt_rank(v):
    return np.linalg.matrix_rank(v.reshape(4, 2), tol=1e-9)
print("   kernel of t(A1+A2): Schmidt ranks of its basis vectors:", [schmidt_rank(Kb[:, j]) for j in range(Kb.shape[1])])
# rank-4 and rank-2 states with range inside this kernel, generic symmetric coefficient matrices
for kk in (2, 3, 4):
    C = rng.normal(size=(kk, kk)) + 1j*rng.normal(size=(kk, kk)); C = C + C.T
    Bsub = Kb[:, :kk] if kk < 4 else Kb
    Hk = Bsub @ C @ Bsub.T
    H16 = sector_embed(Hk, 'M')
    print("   generic rank-%d state with range in ker(t(A1+A2))_LR: rank %d, stabilisers [i*p | k | so(6,4)] = %s;"
          " fixed by Delta^{it} of that pair: %s" % (kk, np.linalg.matrix_rank(Hk, tol=1e-9),
          (stab_dim(H16, ipgen), stab_dim(H16, kgen), stab_dim(H16, so64)),
          np.allclose(Xc2 @ H16 + H16 @ Xc2.T, 0)))
# the boost stabiliser of a rank-one state as a function of the vector (D5-type vs entangled family)
print("   rank-one family v = cos(th) a1 b1 + sin(th) a2 b2: boost stabiliser dims:",
      [stab_dim(sector_embed(np.outer(unit(np.cos(t)*vec(a1, b1) + np.sin(t)*vec(a2, b2)),
                                      unit(np.cos(t)*vec(a1, b1) + np.sin(t)*vec(a2, b2))), 'M'), ipgen)
       for t in np.linspace(0, np.pi/4, 6)])
# largest boost stabiliser over random rank-2 states built from two kernel-type vectors of some degenerate boost
best = 0
for _ in range(300):
    cc = rng.normal(size=24); X = sum(ci*Y for ci, Y in zip(cc, ipgen))
    Hr = Rr @ Rr.T
    best = max(best, stab_dim(sector_embed(Hr, 'M'), ipgen))
print("   (control) generic rank-2 boost stabiliser:", best)
