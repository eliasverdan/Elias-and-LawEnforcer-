# Referee D, items 1, 4, 6, 7.  Own code.  Run with "python -E" (3.11, scipy).
#  A. The Majorana condition chi U^T f U = f is REAL-LINEAR in U once U is unitary:  chi f U = conj(U) f.
#     Solve by a null-space computation (no random-start fitting), list the unitary elements, read det(U)^4.
#  B. Full system with Dirac Yukawas (least squares, random starts): degenerate f (generic / aligned textures),
#     and SU(n) colour with odd n at N = 4, 6 (generic Yukawa / none / block texture).
#  C. Exact tables: allowed phases for SU(n) colour, general family action against family-universal action.
#  D. Anomaly arithmetic: the U(1) "X_1 - X_2"; the SU(4N) embedding.
import numpy as np, itertools, sys
from fractions import Fraction as Fr
from scipy.optimize import least_squares
rng = np.random.default_rng(20261113 + 4)

def rsym(N, rank=None):
    f = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)); f = f + f.T
    if rank is not None and rank < N:
        V = np.linalg.qr(rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)))[0]
        d = np.zeros(N); d[:rank] = rng.uniform(0.5, 2.0, size=rank)
        f = V.T @ np.diag(d) @ V
    return f

def nullspace_real(N, f, chi):
    # real-linear map U -> chi f U - conj(U) f on C^(N x N) = R^(2 N^2)
    cols = []
    for k in range(2 * N * N):
        v = np.zeros(2 * N * N); v[k] = 1
        U = (v[:N * N] + 1j * v[N * N:]).reshape(N, N)
        W = chi * f @ U - U.conj() @ f
        cols.append(np.concatenate([W.real.ravel(), W.imag.ravel()]))
    A = np.array(cols).T
    u, s, vt = np.linalg.svd(A)
    null = vt[np.sum(s > 1e-9 * s[0]):]
    return [(v[:N * N] + 1j * v[N * N:]).reshape(N, N) for v in null]

print('A. NULL-SPACE METHOD: {U unitary : chi f U = conj(U) f}  (equivalent to chi U^T f U = f)')
print('   generic complex symmetric f (det f != 0). For each chi on a grid of 24 N points of the circle:')
print('   real dimension of the solution space, number of unitary solutions (expected 2^N), and det(U)^4 * chi^(2N).')
for N in (1, 2, 3, 4):
    f = rsym(N)
    grid = [np.exp(2j * np.pi * k / (24 * N)) for k in range(24 * N)]
    dims = set(); nun = set(); devmax = 0.0; good = []
    for kk, chi in enumerate(grid):
        ns = nullspace_real(N, f, chi)
        dims.add(len(ns))
        K = sum(rng.normal() * M for M in ns)
        w, V = np.linalg.eig(K)
        Vi = np.linalg.inv(V)
        cnt = 0; anyfree = False
        for signs in itertools.product((1, -1), repeat=N):
            U = V @ np.diag([s * chi ** -0.5 for s in signs]) @ Vi
            ok = np.linalg.norm(U.conj().T @ U - np.eye(N)) < 1e-8 and np.linalg.norm(chi * U.T @ f @ U - f) < 1e-8
            if ok:
                cnt += 1
                d4 = np.linalg.det(U) ** 4
                devmax = max(devmax, abs(d4 * chi ** (2 * N) - 1))
                if abs(d4 - 1) < 1e-8: anyfree = True
        nun.add(cnt)
        if anyfree: good.append(Fr(kk, 24 * N))
    print('   N = %d: solution-space dims %s ; unitary solutions per chi %s ; max|det(U)^4 chi^(2N) - 1| = %.1e'
          % (N, sorted(dims), sorted(nun), devmax))
    print('          chi with an anomaly-free solution (as fractions of a turn): %s' % ', '.join(str(x) for x in good))
    print('          = the 2N-th roots of unity: %s' % (sorted(good) == [Fr(k, 2 * N) for k in range(2 * N)]))
print('   degenerate singular values (f = V^T V, all singular values equal): the unitary solutions are')
print('   chi^(-1/2) V^+ O V with O real orthogonal; det(U)^4 = chi^(-2N) still (det O = +-1). Check N = 3:')
N = 3; V = np.linalg.qr(rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)))[0]; f = V.T @ V
chi = np.exp(0.83j); ns = nullspace_real(N, f, chi)
print('   real dim of solution space = %d (N^2 = 9: chi^(-1/2) V^+ (real matrix) V)' % len(ns))
O = np.linalg.qr(rng.normal(size=(N, N)))[0]; U = chi ** -0.5 * V.conj().T @ O @ V
print('   a random such U: |chi U^T f U - f| = %.1e, |det(U)^4 chi^(2N) - 1| = %.1e'
      % (np.linalg.norm(chi * U.T @ f @ U - f), abs(np.linalg.det(U) ** 4 * chi ** (2 * N) - 1)))
print('   rank f < N: the solution space contains chi^(-1/2) on the complement and ANY unitary on ker f:')
for N, r in ((2, 1), (3, 2), (3, 1)):
    f = rsym(N, rank=r); chi = np.exp(1.234j)
    ns = nullspace_real(N, f, chi)
    # explicit: U = chi^(-1/2) P + c (1 - P) with P the projector on the complement of ker f; choose c so det(U)^4 = 1
    w, Vv = np.linalg.eigh(f.conj().T @ f); K = Vv[:, w < 1e-10]; Pk = K @ K.conj().T
    c = (chi ** (0.5 * r)) ** (1.0 / (N - r))
    U = chi ** -0.5 * (np.eye(N) - Pk) + c * Pk
    print('   N = %d rank %d: real dim %d ; explicit U at chi = e^(1.234 i): |chi U^T f U - f| = %.1e, |U^+U - 1| = %.1e,'
          ' |det U - 1| = %.1e' % (N, r, len(ns), np.linalg.norm(chi * U.T @ f @ U - f),
                                   np.linalg.norm(U.conj().T @ U - np.eye(N)), abs(np.linalg.det(U) - 1)))
print()

# ---------------------------------------------------------------------------------------------------------------
def solve_full(N, n, f, fL, Ys, nstart=40, use_anom=True, seed=0, tied_phases=None):
    """unknowns U, UL in U(N), chi, chiL, one phase p_a per Yukawa structure.
       eqs: chi U^T f U = f ; UL^T fL UL = chiL fL ; p_a UL^T Y_a U = Y_a ;
            det(U)^n = 1 ; det(UL)^n = 1 ; det(UL)^2 det(U)^2 = 1 ; unitarity."""
    r = np.random.default_rng(seed)
    nY = len(Ys)
    def unpack(x):
        U = (x[:N * N] + 1j * x[N * N:2 * N * N]).reshape(N, N)
        UL = (x[2 * N * N:3 * N * N] + 1j * x[3 * N * N:4 * N * N]).reshape(N, N)
        ph = np.exp(1j * x[4 * N * N:])
        return U, UL, ph[0], ph[1], ph[2:]
    def res(x):
        U, UL, chi, chiL, p = unpack(x)
        out = [chi * U.T @ f @ U - f, UL.T @ fL @ UL - chiL * fL, U.conj().T @ U - np.eye(N), UL.conj().T @ UL - np.eye(N)]
        for a, Y in enumerate(Ys):
            pa = p[a] if tied_phases is None else p[tied_phases[a][0]] ** tied_phases[a][1]
            out.append(pa * UL.T @ Y @ U - Y)
        v = np.concatenate([o.ravel() for o in out])
        extra = []
        if use_anom:
            extra = [np.linalg.det(U) ** n - 1, np.linalg.det(UL) ** n - 1, np.linalg.det(UL) ** 2 * np.linalg.det(U) ** 2 - 1]
        v = np.concatenate([v, np.array(extra, dtype=complex)])
        return np.concatenate([v.real, v.imag])
    sols = []
    for s in range(nstart):
        U0 = np.linalg.qr(r.normal(size=(N, N)) + 1j * r.normal(size=(N, N)))[0]
        UL0 = np.linalg.qr(r.normal(size=(N, N)) + 1j * r.normal(size=(N, N)))[0]
        x0 = np.concatenate([U0.real.ravel(), U0.imag.ravel(), UL0.real.ravel(), UL0.imag.ravel(),
                             r.uniform(0, 2 * np.pi, size=2 + nY)])
        o = least_squares(res, x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        if np.linalg.norm(o.fun) < 1e-9:
            U, UL, chi, chiL, p = unpack(o.x)
            sols.append((U, UL, chi, chiL, p))
    return sols

def summarize(tag, sols, power, nstart):
    if not sols:
        print('   %s: 0 of %d starts converged' % (tag, nstart)); return
    vals = np.array([s[2] ** power for s in sols])
    offs = max(np.linalg.norm(s[0] - np.trace(s[0]) / len(s[0]) * np.eye(len(s[0]))) for s in sols)
    print('   %s: %d of %d starts converged; max|chi^%d - 1| = %.1e ; chi^%d min real part %.3f ; max |U - scalar| = %.1e'
          % (tag, len(sols), nstart, power, np.abs(vals - 1).max(), power, vals.real.min(), offs))

print('B1. DEGENERATE f AT N = 2 (n = 4), full system with Yukawas.  R^4 carries chi^4.')
N, n = 2, 4
f = rsym(2, rank=1); fL = rsym(2, rank=1)
Y1 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)); Y2 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
def comm_dim(mats):
    Nn = mats[0].shape[0]; rows = []
    for M in mats:
        rows.append(np.kron(M, np.eye(Nn)) - np.kron(np.eye(Nn), M.T))
    s = np.linalg.svd(np.vstack(rows), compute_uv=False)
    return int(np.sum(s < 1e-9 * s[0]))
print('   (a) rank f = rank f_L = 1 in generic position, ONE generic Yukawa matrix:')
print('       commutant of {Y^+Y, f^+f} on the psi^c family space: dim %d (1 = scalars only)' % comm_dim([Y1.conj().T @ Y1, f.conj().T @ f]))
summarize('(a)', solve_full(N, n, f, fL, [Y1], 40, seed=1), 4, 40)
print('   (b) the same without any Yukawa (Majorana terms and anomalies only):')
summarize('(b)', solve_full(N, n, f, fL, [], 40, seed=2), 4, 40)
fd = np.diag([1.3, 0.0]).astype(complex); fLd = np.diag([0.7, 0.0]).astype(complex)
Yd = np.diag(rng.normal(size=2) + 1j * rng.normal(size=2))
Ya = np.array([[0, 1.1 + 0.3j], [0, 0]]); Yb = np.array([[0, 0], [0.4 - 0.9j, 0]])
print('   (c) f = diag(f1, 0), f_L = diag(g1, 0), Yukawa DIAGONAL (aligned texture):')
summarize('(c)', solve_full(N, n, fd, fLd, [Yd], 40, seed=3), 4, 40)
print('   (d) the same, Phi Yukawas family-OFF-diagonal: Y(Phi) only (1,2), Y(Phi~) only (2,1), phases p and 1/p:')
summarize('(d)', solve_full(N, n, fd, fLd, [Ya, Yb], 40, seed=4, tied_phases=[(0, 1), (0, -1)]), 4, 40)
print('   (e) the same, Phi off-diagonal as in (d) AND a Sigma Yukawa diagonal (independent phase): mixing allowed')
summarize('(e)', solve_full(N, n, fd, fLd, [Ya, Yb, Yd], 40, seed=5, tied_phases=[(0, 1), (0, -1), (1, 1)]), 4, 40)
print('   (f) f = diag(f1, 0), f_L = diag(g1, 0), Yukawa GENERIC (not aligned):')
print('       commutant of {Y^+Y, f^+f}: dim %d' % comm_dim([Y1.conj().T @ Y1, fd.conj().T @ fd]))
summarize('(f)', solve_full(N, n, fd, fLd, [Y1], 40, seed=6), 4, 40)
print('   (g) f = diag(f1, 0), f_L = 0, diag Yukawa; Phi and Phi~ both diagonal (phases p, 1/p):')
Yd2 = np.diag(rng.normal(size=2) + 1j * rng.normal(size=2))
summarize('(g)', solve_full(N, n, fd, 0 * fLd, [Yd, Yd2], 40, seed=7, tied_phases=[(0, 1), (0, -1)]), 4, 40)
print('   reading: chi^4 = 1 in (a), (f) (Yukawa not aligned with ker f: U forced to a scalar); chi free in (b)-(e), (g).')
print()

print('B2. SU(n) COLOUR WITH ODD n = 3: the first holomorphic invariants have degree 6 and carry chi^6.')
n = 3
for N, nst in ((2, 30), (4, 30), (6, 16)):
    f = rsym(N); fL = rsym(N); Y = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
    summarize('N = %d, no Yukawa      ' % N, solve_full(N, n, f, fL, [], nst, seed=10 + N), 6, nst)
    summarize('N = %d, generic Yukawa ' % N, solve_full(N, n, f, fL, [Y], nst, seed=20 + N), 6, nst)
# N = 4, block texture: Takagi-diagonal f, f_L and Yukawa that does not mix family 1 with the others
N = 4
f = np.diag(rng.uniform(0.5, 2, size=N)).astype(complex); fL = np.diag(rng.uniform(0.5, 2, size=N)).astype(complex)
Y = np.zeros((N, N), dtype=complex); Y[0, 0] = 0.8 + 0.2j; Y[1:, 1:] = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
summarize('N = 4, block Yukawa 1+3', solve_full(N, n, f, fL, [Y], 30, seed=99), 6, 30)
print('   reading: chi^6 = -1 occurs at N = 4 only when a family reflection (det = -1 on family space) is a symmetry;')
print('   with a generic Yukawa U is a scalar and chi^6 = 1 at N = 2 and N = 4; N = 6 is the first with chi^6 != 1.')
print()

# ---------------------------------------------------------------------------------------------------------------
print('C. EXACT TABLE, SU(n) colour (phases as fractions of a turn).  General family action: det U = +-chi^(-N/2)')
print('   (either sign is available when det f != 0), anomaly det(U)^n = 1.  Family-universal: U = u, chi = u^-2, u^(nN) = 1.')
print('   Operator: degree n for even n (carries chi^n), degree 2n for odd n (carries chi^(2n)).  Witten: n N even.')
print('    n  N | Witten ok | general: |group|, forbiddable | universal: |group|, forbiddable')
def frac_mod1(x): return x - (x.numerator // x.denominator)
for n in (2, 3, 4, 5, 6):
    deg = n if n % 2 == 0 else 2 * n
    for N in range(1, 9):
        M = 4 * n * N
        gen = set(); uni = set()
        for k in range(M):
            t = Fr(k, M)                                  # chi = exp(2 pi i t)
            # det U = sign * chi^(-N/2), with both square roots: phase of det U = -N t/2 + j/2, j = 0, 1 (covers +-)
            for j in (0, 1):
                d = -N * t / 2 + Fr(j, 2)
                if frac_mod1(n * d) == 0: gen.add(t)
        for k in range(n * N):
            u = Fr(k, n * N); uni.add(frac_mod1(-2 * u))
        fg = any(frac_mod1(deg * t) != 0 for t in gen); fu = any(frac_mod1(deg * t) != 0 for t in uni)
        print('    %d  %d |   %-5s   |   %3d        %-5s      |   %3d        %-5s' % (n, N, (n * N) % 2 == 0, len(gen), fg, len(uni), fu))
print('   For n = 4 both columns agree: mu_2N, forbiddable iff N >= 3.')
print('   For odd n (N even by Witten): general action forbiddable from N = 4; family-universal action from N = 6.')
print()

print('D1. THE U(1) "X_1 - X_2" at N = 2 (charges: psi_L1 +1, psi^c_1 -1, psi_L2 -1, psi^c_2 +1; R, L +2)')
ch = {'psiL1': (1, 8, 'L'), 'psic1': (-1, 8, 'R'), 'psiL2': (-1, 8, 'L'), 'psic2': (1, 8, 'R')}   # (charge, dim, which SU(2))
su4 = sum(q * 2 for q, d, s in ch.values())            # each multiplet: 2 (anti)fundamentals of SU(4), index 1/2 each -> 2 T = 1 per (anti)fund
su2L = sum(q * 4 for q, d, s in ch.values() if s == 'L')
su2R = sum(q * 4 for q, d, s in ch.values() if s == 'R')
grav = sum(q * d for q, d, s in ch.values()); cub = sum(q ** 3 * d for q, d, s in ch.values())
print('   SU(4)^2 Q: %d ; SU(2)_L^2 Q: %d ; SU(2)_R^2 Q: %d ; grav^2 Q: %d ; Q^3: %d   (all zero: a gaugeable U(1))' % (su4, su2L, su2R, grav, cub))
print('   Majorana f_1 psi^c_1 psi^c_1 R: charge %d ; f_L1 psi_L1 psi_L1 conj(L): %d' % (-2 + 2, 2 - 2))
print('   R^4, L^4, R^2L^2: charge 8.  X = +4 quartics: 4 + c q_Sigma with c in {-2, 0, 2}: non-zero unless q_Sigma = +-2.')
print('   Dirac term psi_Li psi^c_j Phi: charge matrix [[0, 2], [-2, 0]] + q_Phi ; with Phi~: [[0, 2], [-2, 0]] - q_Phi.')
print('     q_Phi = 0: both Phi structures family-diagonal.  q_Phi = +2: Phi only (2,1), Phi~ only (1,2)  (and reversed for -2).')
print('     q_Sigma = 0 with q_Phi = +-2: Sigma diagonal, Phi off-diagonal -> general 2 x 2 Dirac matrices, mixing allowed,')
print('     and all 38 X-charged quartics still forbidden (q_Sigma != +-2).')
print()
print('D2. THE SU(4N) x SU(2) x SU(2) EMBEDDING, (4N,2,1) + (4N-bar,1,2)')
for N in (1, 2, 3, 4):
    m = 4 * N
    cubic = 2 * 1 + 2 * (-1)                    # A(fund) = 1, A(antifund) = -1, multiplicity 2 each
    z = np.exp(2j * np.pi / m)
    g = np.diag(np.exp(2j * np.pi * rng.uniform(size=4))); g = g / np.linalg.det(g) ** 0.25
    # element z^k (g (x) 1_N) of U(4N): determinant must be 1
    dets = max(abs(np.linalg.det(z ** k * np.kron(g, np.eye(N))) - 1) for k in range(m))
    # kernel of SU(4) x Z_4N -> SU(4N): (c 1_4, z^k) with c z^k = 1, c in Z_4: k multiple of N
    ker = [k for k in range(m) if abs((z ** k) ** 4 - 1) < 1e-12]
    print('   N = %d: SU(4N)^3 coefficient %d ; doublets per SU(2): %d (even) ; max|det(z^k g(x)1) - 1| = %.0e ; kernel k in %s (Z_4)'
          % (N, cubic, m, dets, ker))
print('   centre generator z = exp(2 pi i/4N): +z on (4N,2,1), 1/z on (4N-bar,1,2)  = exp(2 pi i X/4N) on the fermions.')
print('   z^N = i = SU(4) centre generator; z^(2N) = -1 = (-1)^F. The element (-1,-1,-1) of SU(4N) x SU(2) x SU(2) acts')
print('   trivially on both multiplets: the faithful group is the Z_2 quotient, whose bundles the simply connected')
print('   computation does not cover.')
