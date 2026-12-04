# PROP check, part B (attacks 2, 3, 6, 8): the group of (U, chi) preserving the Majorana term, with the anomaly
# condition; random-start numerical solution AND the structural (Takagi) check.  numpy + scipy.
# Convention: psi^c -> U psi^c, Delta_R -> chi Delta_R, term psi^c^T f psi^c Delta_R  =>  chi U^T f U = f.
import numpy as np, cmath
from fractions import Fraction as Fr
from scipy.optimize import least_squares
rng = np.random.default_rng(20261113)

def herm(v, N):
    H = np.zeros((N, N), complex); k = 0
    for i in range(N):
        H[i, i] = v[k]; k += 1
    for i in range(N):
        for j in range(i + 1, N):
            H[i, j] = v[k] + 1j * v[k + 1]; H[j, i] = v[k] - 1j * v[k + 1]; k += 2
    return H
def uni(v, N):
    w, V = np.linalg.eigh(herm(v, N)); return (V * np.exp(1j * w)) @ V.conj().T
def solve(f, n_anom, starts, use_anom=True):
    """random-start solutions of chi U^T f U = f (and det(U)^n_anom = 1 if use_anom). returns list of (U, chi)"""
    N = f.shape[0]; out = []
    def res(v):
        U = uni(v[:-1], N); chi = cmath.exp(1j * v[-1])
        r = (chi * U.T @ f @ U - f).ravel()
        r = np.concatenate([r.real, r.imag])
        if use_anom:
            d = np.linalg.det(U) ** n_anom - 1
            r = np.concatenate([r, [d.real, d.imag]])
        return r
    for s in range(starts):
        v0 = rng.normal(size=N * N + 1) * 2.0
        sol = least_squares(res, v0, xtol=1e-15, ftol=1e-15, gtol=1e-15)
        if np.linalg.norm(sol.fun) < 1e-9:
            out.append((uni(sol.x[:-1], N), cmath.exp(1j * sol.x[-1])))
    return out
def takagi(f):
    # f = V^T D V, D > 0 diagonal, V unitary (generic spectrum assumed)
    w, Z = np.linalg.eigh(f.conj().T @ f)          # f^dag f = Z D^2 Z^dag
    B = Z.T @ f @ Z                                # diagonal: D times phases
    ph = np.exp(0.5j * np.angle(np.diag(B)))
    V = (Z * ph.conj()[None, :]).conj().T          # then V^T D V = f
    return V, np.sqrt(np.clip(w, 0, None))

print('B1. NON-DEGENERATE f: allowed chi with the SU(2)_R condition det(U)^4 = 1   (claim: exactly the 2N-th roots of 1)')
print('    columns: N | solutions found/starts | max |det(U)^2 chi^N - 1| | max |chi^(2N) - 1| | distinct chi found,')
print('    as k in e^{2 pi i k/2N} | all 2N roots found | max off-diagonal of W = V U V^-1 (Takagi basis) |')
print('    max |W_ii^2 chi - 1| | Takagi residual')
for N in range(1, 6):
    f = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)); f = f + f.T
    st = 60 if N < 5 else 100
    sols = solve(f, 4, st)
    V, D = takagi(f)
    tk = np.linalg.norm(V.T @ np.diag(D) @ V - f)
    ks = set(); e1 = e2 = e3 = e4 = 0
    for U, chi in sols:
        e1 = max(e1, abs(np.linalg.det(U) ** 2 * chi ** N - 1)); e2 = max(e2, abs(chi ** (2 * N) - 1))
        ks.add(int(round(np.angle(chi) * 2 * N / (2 * np.pi))) % (2 * N))
        W = V @ U @ V.conj().T
        e3 = max(e3, np.linalg.norm(W - np.diag(np.diag(W)))); e4 = max(e4, max(abs(np.diag(W) ** 2 * chi - 1)))
    print('    N = %d | %3d/%3d | %.1e | %.1e | k = %s | %s | %.1e | %.1e | %.0e'
          % (N, len(sols), st, e1, e2, sorted(ks), len(ks) == 2 * N, e3, e4, tk))
print('    structure (generic f): U = V^-1 diag(s_i chi^(-1/2)) V, s_i = +-1; det(U)^4 = chi^(-2N). So chi^(2N) = 1 is')
print('    necessary and sufficient, and each of the 2N roots is realised.')
print()
print('B2. WITHOUT the anomaly condition chi is a free phase (continuous family U = chi^(-1/2)):')
for N in (1, 2, 3):
    f = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)); f = f + f.T
    sols = solve(f, 4, 12, use_anom=False)
    print('    N = %d: %d solutions; 2N arg(chi)/2pi = %s' % (N, len(sols),
          ' '.join('%.3f' % ((np.angle(c) * 2 * N / (2 * np.pi)) % (2 * N)) for _, c in sols[:8])))
print()
print('B3. DEGENERATE f (rank r < N), WITH det(U)^4 = 1: chi is again a free phase')
for N, r in ((2, 1), (3, 2), (3, 1), (4, 3)):
    A = rng.normal(size=(N, r)) + 1j * rng.normal(size=(N, r))
    f = A @ np.diag(rng.uniform(0.5, 2, r)) @ A.T
    sols = solve(f, 4, 16)
    e = max(abs(np.linalg.det(U) ** 4 - 1) for U, _ in sols)
    print('    N = %d rank %d: %d solutions, max|det^4 - 1| = %.0e; 2N arg(chi)/2pi = %s ; chi^4: %s'
          % (N, r, len(sols), e, ' '.join('%.3f' % ((np.angle(c) * 2 * N / (2 * np.pi)) % (2 * N)) for _, c in sols[:6]),
             ' '.join('%+.2f%+.2fi' % ((c ** 4).real, (c ** 4).imag) for _, c in sols[:3])))
print('    explicit N = 2, f = diag(1, 0): U = diag(e^{ia}, e^{-ia}), chi = e^{-2ia}: det U = 1 for any a; R^4 -> e^{-8ia} R^4.')
print()
print('B4. SU(n) COLOUR: det(U)^n = 1 in place of det(U)^4 = 1.  Claim: chi in mu_(nN/2) (n even), mu_(nN) (n odd)')
for n in (2, 3, 5, 6):
    for N in (1, 2, 3):
        f = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)); f = f + f.T
        sols = solve(f, n, 60)
        m = n * N // 2 if n % 2 == 0 else n * N
        e = max(abs(c ** m - 1) for _, c in sols)
        ks = set(int(round(np.angle(c) * m / (2 * np.pi))) % m for _, c in sols)
        deg = n if n % 2 == 0 else 2 * n
        forb = any(abs(cmath.exp(2j * np.pi * k * deg / m) - 1) > 1e-9 for k in range(m))
        print('    n = %d N = %d: %2d sols, max|chi^%d - 1| = %.0e, roots found %d of %d; operator of degree %d forbiddable: %s'
              '; n N even (no Witten anomaly): %s' % (n, N, len(sols), m, e, len(ks), m, deg, forb, (n * N) % 2 == 0))
print()
print('B5. JOINT CONDITIONS (exact arithmetic; phases as fractions of a turn on a 1/(8N) grid). From the determinants:')
print('    det(U)^2 = chi_R^(-N), det(U_L)^2 = chi_L^N.  SU(2)_R: chi_R^(2N) = 1; SU(2)_L: chi_L^(2N) = 1;')
print('    SU(4): det(U)^2 det(U_L)^2 = (chi_L/chi_R)^N = 1.')
one = lambda x: x % 1 == 0
for N in (1, 2, 3, 4):
    grid = [Fr(k, 8 * N) for k in range(8 * N)]
    full = [(a, b) for a in grid for b in grid if one(2 * N * a) and one(2 * N * b) and one(N * (b - a))]
    nosu4 = [(a, b) for a in grid for b in grid if one(2 * N * a) and one(2 * N * b)]
    def forb(S, fn): return any(not one(fn(a, b)) for a, b in S)
    print('    N = %d: allowed (chi_R, chi_L): %3d ; R^4 forbiddable %s ; L^4 %s ; R^2L^2 %s ; R^2L^2 if the SU(4) condition'
          ' is dropped: %s' % (N, len(full), forb(full, lambda a, b: 4 * a), forb(full, lambda a, b: 4 * b),
                               forb(full, lambda a, b: 2 * a + 2 * b), forb(nosu4, lambda a, b: 2 * a + 2 * b)))
print()
print('B6. THE 32 QUARTICS WITH X = +-4: phase chi_R^a chi_L^b s^c, a + b = 2, c in {-2, 0, 2} (s = phase of Sigma).')
print('    Sigma Yukawa psi_L Y conj(Sigma) psi^c non-degenerate: det(U_L) det(U) = s^N, so s^(2N) = (chi_L/chi_R)^N = 1.')
types = [(2, 0, -2), (2, 0, 0), (1, 1, -2), (2, 0, 2), (1, 1, 0), (0, 2, -2), (0, 2, 0), (1, 1, 2), (0, 2, 2)]
for N in (1, 2, 3):
    grid = [Fr(k, 8 * N) for k in range(8 * N)]
    trip = [(a, b, s) for a in grid for b in grid for s in grid
            if one(2 * N * a) and one(2 * N * b) and one(N * (b - a)) and one(2 * N * s)]
    tripu = [(a, b, s) for (a, b, s) in trip if one(2 * s - (b - a))]     # family-universal relation s^2 = chi_L/chi_R
    nf = [t for t in types if all(one(t[0] * a + t[1] * b + t[2] * s) for a, b, s in trip)]
    nfu = [t for t in types if all(one(t[0] * a + t[1] * b + t[2] * s) for a, b, s in tripu)]
    print('    N = %d: types NOT forbiddable under the determinant conditions alone: %d of 9 ; with also s^2 = chi_L/chi_R: %d of 9'
          % (N, len(nf), len(nfu)))
print('    N = 1: all nine types (the 32 quartics, with conjugates) are neutral: chi_R = chi_L = +-1, s = +-1.')
print('    If s is NOT tied (no Sigma Yukawa and no neutral coupling fixing s^2), the six types with c = +-2 can be')
print('    forbidden at N = 1 by the Sigma phase alone; the three types with c = 0 cannot.')
