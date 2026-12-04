"""Referee B, Test M14 Q-b, Q-c, Q-d. Independent of the m14 scripts (no gamma matrices needed here).
 [b] kinetic signs: S_B = -(1/4) Tr [X^A,X^B][X_A,X_B] evaluated directly; exact second differences (S_B is quartic)
     about a commuting spacetime background, for a fluctuation in ONE direction at a time: internal a, and a spatial
     spacetime direction (the healthy reference), and the time direction.
 [c] one-loop exponent per pair: Hessian of S_B by exact second differences on the off-diagonal modes of N = 2, plus the
     background-gauge term, plus the ghost operator; log|det| fitted against log|x^2| over random x of both signs.
     Also (14,0), to show that the same exponent appears in the Euclidean bosonic model.
 [d] five-form: Tr X^[a X^b X^c X^d X^e] for random Hermitian matrices, N = 2, 3, 4 (is it non-zero? real?);
     dimension count of Lambda^5 under so(6)+so(4); sign of *^2 on five-forms.
Run: python refB_qbcd.py > refB_qbcd_output.txt
"""
import itertools, math, sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
rng = np.random.default_rng(4242)


def comm(a, b): return a @ b - b @ a


def SB(X, eta):
    s = 0.0
    for A in range(len(X)):
        for B in range(len(X)):
            c = comm(X[A], X[B])
            s += -0.25 * eta[A] * eta[B] * np.trace(c @ c).real
    return s


def herm(N, diag_free=False):
    M = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)); M = M + M.conj().T
    return M


def quad_form(X0, eta, A, phi):
    """exact coefficient of eps^2 in S_B(X0 + eps phi e_A): S is quartic in eps, use 5-point elimination"""
    def S(e):
        X = [x.copy() for x in X0]; X[A] = X[A] + e * phi
        return SB(X, eta)
    # even part: S(e)+S(-e) = 2 S0 + 2 c2 e^2 + 2 c4 e^4
    e1, e2 = 1.0, 2.0
    f1 = (S(e1) + S(-e1)) / 2 - S(0); f2 = (S(e2) + S(-e2)) / 2 - S(0)
    c4 = (f2 - 4 * f1) / 12.0
    return f1 - c4


print('[b] kinetic signs about a commuting spacetime background (N = 3). eta = (+ x7, - x7), directions 0-6 +, 7-13 -')
eta = [1] * 7 + [-1] * 7
for name, st in (('k=1 spacetime (1,3): time 0 (+), space 7,8,9 (-)', [0, 7, 8, 9]), ('k=3 spacetime (3,1): space 0,1,2 (+), time 7 (-)', [0, 1, 2, 7])):
    N = 3
    X0 = [np.zeros((N, N), complex) for _ in range(14)]
    for mu in st:
        X0[mu] = np.diag(rng.integers(-5, 6, size=N).astype(float)).astype(complex)
    time_dir = st[0] if name.startswith('k=1') else st[3]
    space_dirs = [m for m in st if m != time_dir]
    internal = [a for a in range(14) if a not in st]
    # one off-diagonal fluctuation, same matrix phi for all directions
    phi = np.zeros((N, N), complex); phi[0, 1] = 1.0; phi[1, 0] = 1.0
    # reference operator K phi = sum_mu eta_mu ||[x^mu, phi]||^2 (all four spacetime directions)
    Kfull = sum(eta[mu] * np.trace(comm(X0[mu], phi).conj().T @ comm(X0[mu], phi)).real for mu in st)
    print(f'  {name}; background diag: ' + '; '.join(f'x^{m}={np.diag(X0[m]).real.astype(int).tolist()}' for m in st))
    print(f'    K(phi) = sum_mu eta_mu ||[x^mu,phi]||^2 = {Kfull:+.1f}   (interval of the pair (0,1) times 2)')
    row = []
    for a in internal:
        q2 = quad_form(X0, eta, a, phi)
        row.append(q2 / (0.5 * Kfull))
    print('    internal directions', internal, ': quadratic coefficient / (K/2) =', [f'{r:+.3f}' for r in row], ' (= eta_aa)')
    for nm, dirs in (('space', space_dirs), ('time', [time_dir])):
        for m in dirs:
            q2 = quad_form(X0, eta, m, phi)
            Kred = sum(eta[mu] * np.trace(comm(X0[mu], phi).conj().T @ comm(X0[mu], phi)).real for mu in st if mu != m)
            print(f'    {nm} direction {m} (eta {eta[m]:+d}): quadratic coefficient / (K_without_own_direction/2) = {q2 / (0.5 * Kred):+.3f}')
    ns = sum(1 for a in internal if eta[a] == eta[space_dirs[0]]); nt = sum(1 for a in internal if eta[a] == eta[time_dir])
    print(f'    internal scalars with the sign of SPACE: {ns} ; with the sign of TIME: {nt}')

print('\n[c] one-loop exponent per pair, N = 2, bosons + ghosts, from exact second differences of S_B')


def exponent(p, q, nx=10):
    D = p + q; eta = [1] * p + [-1] * q
    xs, ld_b, ld_g = [], [], []
    modes = []
    for A in range(D):
        for k in range(2):
            m = np.zeros((2, 2), complex)
            if k == 0: m[0, 1] = m[1, 0] = 1
            else: m[0, 1] = -1j; m[1, 0] = 1j
            modes.append((A, m))
    while len(xs) < nx:
        x = rng.integers(-6, 7, size=D).astype(float)
        x2 = sum(e * v * v for e, v in zip(eta, x))
        if abs(x2) < 1: continue
        X0 = [np.diag([v / 2, -v / 2]).astype(complex) for v in x]

        def S(coef):
            X = [m.copy() for m in X0]
            for c, (A, m) in zip(coef, modes):
                X[A] = X[A] + c * m
            s = SB(X, eta)
            # background gauge term (1/2)|| sum_A eta_A [x^A, a^A] ||^2
            g = sum(eta[A] * comm(X0[A], X[A] - X0[A]) for A in range(D))
            return s, 0.5 * np.trace(g.conj().T @ g).real
        n = len(modes); H = np.zeros((n, n)); Hg = np.zeros((n, n))
        # Hessian by exact mixed differences: the quadratic part is isolated with steps +-1, +-2
        def quadpart(u):
            vals = {}
            for e in (1.0, 2.0):
                sp, gp = S(e * u); sm, gm = S(-e * u)
                vals[e] = ((sp + sm) / 2, (gp + gm) / 2)
            f1, f2 = vals[1.0][0], vals[2.0][0]
            c4 = (f2 - 4 * f1) / 12.0
            return f1 - c4, vals[1.0][1]
        diag = []
        for i in range(n):
            u = np.zeros(n); u[i] = 1; diag.append(quadpart(u))
        for i in range(n):
            H[i, i] = 2 * diag[i][0]; Hg[i, i] = 2 * diag[i][1]
            for j in range(i + 1, n):
                u = np.zeros(n); u[i] = u[j] = 1
                qq = quadpart(u)
                H[i, j] = H[j, i] = qq[0] - diag[i][0] - diag[j][0]
                Hg[i, j] = Hg[j, i] = qq[1] - diag[i][1] - diag[j][1]
        Ht = H + Hg
        # identity test: Ht = c x^2 eta_AB (x) 1_2 ; zero modes of H alone
        nz = int((np.abs(np.linalg.eigvalsh(H)) < 1e-8).sum())
        ratio = np.diag(Ht) / np.array([eta[A] * x2 for A, _ in modes])
        off = np.abs(Ht - np.diag(np.diag(Ht))).max()
        xs.append((x2, nz, ratio.min(), ratio.max(), off))
        ld_b.append(np.log(np.abs(np.linalg.det(Ht))))
        # ghost operator: c -> [x,[x,c]] on the two off-diagonal modes = x^2 each (interval), det = (x^2)^2
        ld_g.append(2 * np.log(abs(x2)))
    lx = np.log(np.abs([r[0] for r in xs]))
    sb = np.polyfit(lx, ld_b, 1)[0]; sg = np.polyfit(lx, ld_g, 1)[0]
    print(f'  ({p},{q}) D = {D}: x^2 sample {[int(r[0]) for r in xs]}')
    print(f'      zero modes of the un-fixed Hessian: {sorted(set(r[1] for r in xs))} ; gauge-fixed Hessian / (eta_AA x^2) in '
          f'[{min(r[2] for r in xs):.3f}, {max(r[3] for r in xs):.3f}], off-diagonal max {max(r[4] for r in xs):.1e}')
    print(f'      d log|det H_gf| / d log|x^2| = {sb:.4f} -> bosons |x^2|^({-sb / 2:.3f}) ; ghosts |x^2|^(+{sg:.0f}) ; '
          f'net {-sb / 2 + sg:+.3f}   [-(D-2) = {-(D - 2)}]')
    return -sb / 2 + sg


for pq in ((9, 1), (10, 0), (7, 7), (14, 0), (11, 3)):
    exponent(*pq)
print('  fermions: Pfaffian of a real antisymmetric form on 2 x (number of real components) off-diagonal modes, each block')
print('  (Gamma.x) with (Gamma.x)^2 = x^2: exponent = (real components)/2: 16 -> +8 ; 64 (one MW 64, if the term existed) -> +32 ;')
print('  2 x 64 (doubled) -> +64. Net: (9,1): -8 + 8 = 0. (7,7): -12 + 0 = -12 (one 64, no term); -12 + 64 = +52 (doubled).')

print('\n[d] five-form Tr X^[a X^b X^c X^d X^e] on random Hermitian matrices')


def parity(perm):
    s = 1; perm = list(perm)
    for i in range(len(perm)):
        while perm[i] != i:
            j = perm[i]; perm[i], perm[j] = perm[j], perm[i]; s = -s
    return s


for k in (3, 4, 5):
    for N in (2, 3, 4):
        Xs = [herm(N) for _ in range(k)]
        tot = 0
        for perm in itertools.permutations(range(k)):
            M = np.eye(N, dtype=complex)
            for i in perm:
                M = M @ Xs[i]
            tot += parity(perm) * np.trace(M)
        scale = np.prod([np.linalg.norm(x) for x in Xs])
        print(f'  k = {k}, N = {N}: Tr of the antisymmetrised product / (product of norms) = {tot.real / scale:+.3e} + {tot.imag / scale:+.3e} i')
print('  dimension count, Lambda^5(R^10) under so(6)+so(4): sum_k C(6,k) C(4,5-k) =',
      [math.comb(6, k) * math.comb(4, 5 - k) for k in range(1, 6)], '=', sum(math.comb(6, k) * math.comb(4, 5 - k) for k in range(1, 6)))
print('  Lambda^3(R^6) (x) Lambda^2(R^4) = 20 x 6 = 120 real = [(10 + 10bar) of su(4)] x [(3,1) + (1,3)]:')
print('     contains the real form of (10,1,3) + (10bar,1,3) (60 real) and of (10,3,1) + (10bar,3,1) (60 real).')
for (p, q) in ((10, 0), (6, 4), (9, 1), (5, 5)):
    print(f'  *^2 on five-forms in signature ({p},{q}): (-1)^(k(n-k)) (-1)^q = {(-1) ** 25 * (-1) ** q:+d}'
          + ('  -> no real self-dual split; the 252 real five-forms are ONE real irreducible representation of so(p,q)' if (-1) ** 25 * (-1) ** q < 0 else '  -> real self-dual + anti-self-dual, 126 + 126'))
