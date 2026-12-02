# Referee WL, script 2: the worldline supersymmetry algebra, hermiticity, and the confinement model.
# Run: py -3.11 ref2_susy.py > ref2_susy_output.txt
import numpy as np, sympy as sp
np.set_printoptions(linewidth=160, suppress=True, precision=4)
s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def kron(*a):
    m = np.eye(1, dtype=complex)
    for x in a: m = np.kron(m, x)
    return m
rng = np.random.default_rng(11)
sgT = np.array([1.0, -1, -1, -1]); sgV = np.array([1.0] * 6 + [-1.0] * 4); sg = np.concatenate([sgT, sgV])
JW = []
for j in range(7):
    JW.append(kron(*([sz] * j + [sx] + [s0] * (6 - j)))); JW.append(kron(*([sz] * j + [sy] + [s0] * (6 - j))))
gam = [JW[a] if sg[a] > 0 else 1j * JW[a] for a in range(14)]
I = np.eye(128)
th_up = [g / np.sqrt(2) for g in gam[:4]]                 # theta^mu, {theta^mu, theta^nu} = eta^{mu nu}  (eta^{-1} = eta)
psi = [g / np.sqrt(2) for g in gam[4:]]                   # psi_A,  {psi_A, psi_B} = G_AB (orthonormal frame, G = diag sgV)
Gm = np.diag(sgV); Ginv = Gm.copy(); eta = np.diag(sgT)
def rand_so(G):                                           # omega_A^B with G^{AB} omega_B^C antisymmetric in (A,C)
    a = rng.normal(size=(10, 10)); a = a - a.T            # a^{AC} antisymmetric
    return G @ a                                          # omega_A^C = G_AB a^{BC}
def rand_k(G):
    a = np.zeros((10, 10)); b = rng.normal(size=(6, 6)); a[:6, :6] = b - b.T; c = rng.normal(size=(4, 4)); a[6:, 6:] = c - c.T
    return G @ a
def Aop(om):                                              # calA = (i/2) omega^{AC} psi_A psi_C,  omega^{AC} = G^{AB} omega_B^C
    up = Ginv @ om
    return 0.5j * sum(up[a, c] * psi[a] @ psi[c] for a in range(10) for c in range(10))
print('1. THE ALGEBRA Q^2 = H, constant non-abelian potential in flat space (F = [omega_mu, omega_nu] is not zero), momentum eigenstate k.')
for name, gen in (('omega in so(6,4)', rand_so), ('omega in k = so(6)+so(4)', rand_k)):
    om = [gen(Gm) for _ in range(4)]; k = rng.normal(size=4)
    A = [Aop(o) for o in om]
    # the D_tau psi_A = psidot_A + xdot^mu omega_{mu A}^B psi_B of the note: check [calA_mu, psi_A] = i omega_{mu A}^B psi_B  (so that i[xdot.calA, psi] reproduces it up to the sign convention)
    c1 = all(np.allclose(A[m] @ psi[a] - psi[a] @ A[m], 1j * sum(om[m][a, b] * psi[b] for b in range(10))) for m in range(4) for a in range(10))
    c2 = all(np.allclose(A[m] @ psi[a] - psi[a] @ A[m], -1j * sum(om[m][a, b] * psi[b] for b in range(10))) for m in range(4) for a in range(10))
    pi = [k[m] * I - A[m] for m in range(4)]              # pi_mu = p_mu - calA_mu
    Q = sum(th_up[m] @ pi[m] for m in range(4))
    H0 = 0.5 * sum(eta[m, m] * pi[m] @ pi[m] for m in range(4))
    def Fterm(sign):
        tot = np.zeros((128, 128), complex)
        for m in range(4):
            for n in range(4):
                F = sign * (om[m] @ om[n] - om[n] @ om[m])            # F_{mu nu A}^C, matrix product (om_mu om_nu)_A^C = om_{mu A}^B om_{nu B}^C
                up = Ginv @ F
                tot += th_up[m] @ th_up[n] @ sum(up[a, c] * psi[a] @ psi[c] for a in range(10) for c in range(10))
        return tot
    R = Q @ Q - H0
    fits = {}
    for sign in (1, -1):
        Ft = Fterm(sign)
        coef = np.vdot(Ft, R) / np.vdot(Ft, Ft)
        fits[sign] = (coef, np.linalg.norm(R - coef * Ft) / np.linalg.norm(R))
    print(f'   {name}: [calA_mu, psi_A] = +i omega psi: {c1}; = -i omega psi: {c2}')
    for sign, (coef, resid) in fits.items():
        print(f'      Q^2 - (1/2) pi^2 = c * theta^mu theta^nu F_(mu nu)^(AB) psi_A psi_B (full sums), F = {sign:+d}[omega_mu, omega_nu]: c = {coef.real:+.6f}{coef.imag:+.6f}i, residual {resid:.1e}')
    print('      [Q, Q^2] = 0:', np.allclose(Q @ (Q @ Q) - (Q @ Q) @ Q, 0), '; Q odd under total parity: ', end='')
    chi = I.astype(complex)
    for g in gam: chi = chi @ g
    print(np.allclose(chi @ Q + Q @ chi, 0))
    # hermiticity
    bT = gam[0]                                            # Dirac form on the base spinor: theta^0 (Hermitian)
    bV = I.astype(complex)
    for a in range(10):
        if sgV[a] < 0: bV = bV @ gam[4 + a]
    cands = {'positive form (identity)': I, 'Dirac form on the base x positive internal form': bT}
    for ph in (1, 1j):
        for nm, M in (('Dirac form x internal Krein form (base gamma^0 times product of negative fibre gammas)', bT @ bV), ('internal Krein form only', bV)):
            if np.allclose(ph * M, (ph * M).conj().T): cands[nm] = ph * M
    for nm, B in cands.items():
        sa = np.allclose((B @ Q).conj().T, B @ Q); asa = np.allclose((B @ Q).conj().T, -(B @ Q))
        print(f'      Q self-adjoint for the {nm}: {sa}' + (' (anti-self-adjoint)' if asa else ''))
print('   A connection whose G-symmetric part is not zero: only the antisymmetric part of G^{AB} omega_B^C enters psi_A psi_C; check:')
om_s = Gm @ (lambda s: s + s.T)(rng.normal(size=(10, 10)))
print('      calA(symmetric part) is a multiple of the identity:', np.allclose(Aop(om_s), Aop(om_s)[0, 0] * I), '(a c-number; it drops out of D_tau psi and shifts p by a constant)')

print()
print('2. SYMBOLIC CHECK with a position-dependent connection: base R^{1,1}, fibre of signature (2,1), D = gamma^mu (d_mu + S(omega_mu)),')
print('   S(omega) = (1/4) omega^{AB} Gamma_A Gamma_B;   claim: D^2 = eta^{mu nu} nabla_mu nabla_nu + (1/2) gamma^mu gamma^nu S(F_{mu nu}), F = d omega + [omega, omega] in the matching convention.')
t, x = sp.symbols('t x', real=True)
Sx = sp.Matrix([[0, 1], [1, 0]]); Sy = sp.Matrix([[0, -sp.I], [sp.I, 0]]); Sz = sp.Matrix([[1, 0], [0, -1]]); S0 = sp.eye(2)
kp = sp.kronecker_product
g2 = [kp(Sx, sp.eye(2)), kp(sp.I * Sy, sp.eye(2))]        # (+,-)
G3 = sp.diag(1, 1, -1)
Gam3 = [kp(Sz, Sx), kp(Sz, Sy), kp(Sz, sp.I * Sz)]        # graded: chirality of base (Sz) times fibre generators; squares (+,+,-)
for a in range(3):
    for b in range(3):
        assert (Gam3[a] * Gam3[b] + Gam3[b] * Gam3[a] - 2 * G3[a, b] * sp.eye(4)) == sp.zeros(4)
    for m in range(2): assert Gam3[a] * g2[m] + g2[m] * Gam3[a] == sp.zeros(4)
def so21(f1, f2, f3):                                      # omega^{AB} antisymmetric
    return sp.Matrix([[0, f1, f2], [-f1, 0, f3], [-f2, -f3, 0]])
om_up = [so21(t * x, x**2, 1 + t), so21(x, t**2 * x, t - x**2)]
def Sop(up): return sum((up[a, b] * Gam3[a] * Gam3[b] for a in range(3) for b in range(3)), sp.zeros(4)) / 4
fs = sp.Matrix([sp.Function(f'f{i}')(t, x) for i in range(4)])
co = (t, x); eta2 = sp.diag(1, -1)
def nab(m, v): return sp.diff(v, co[m]) + Sop(om_up[m]) * v
D = lambda v: g2[0] * nab(0, v) + g2[1] * nab(1, v)
lhs = sp.simplify(D(D(fs)))
# omega as endomorphism: omega_A^C = G_AB omega^{BC}; curvature F_A^C = d omega + omega omega (matrix product in this index order), raised: F^{AC}
om_mat = [G3 * u for u in om_up]
for sign in (1, -1):
    Fm = sp.diff(om_mat[1], t) - sp.diff(om_mat[0], x) + sign * (om_mat[0] * om_mat[1] - om_mat[1] * om_mat[0])     # F_{01}
    F_up = G3.inv() * Fm
    rhs = nab(0, nab(0, fs)) - nab(1, nab(1, fs)) + sp.Rational(1, 2) * (g2[0] * g2[1] - g2[1] * g2[0]) * Sop(F_up) * fs
    print(f'   F = d omega {"+" if sign > 0 else "-"} [omega_mu, omega_nu] (endomorphism convention omega_A^B): D^2 f - rhs = 0 :', sp.simplify(lhs - rhs) == sp.zeros(4, 1))

print()
print('3. CONFINEMENT BY A POTENTIAL with N = 1 worldline supersymmetry. Vertical scalar multiplets (h^A, chi^A), form G of signature (6,4);')
print('   fermi multiplets lambda^a with form K; superpotential terms Lambda^a W_a(H), W_a = M_aA h^A. Q = chi.p + lambda.W + (base part);')
print('   Q^2 = (1/2) G^{AB} p_A p_B + (1/2) K^{ab} W_a W_b - i chi^A lambda^a M_aA.')
# verify the fermionic part of Q^2 on a Clifford module with p, h replaced by matrices obeying nothing: use the identity {chi^A, lambda^a} = 0 and [p_A, h^B] = -i delta.
# boson and fermion normal-mode frequencies:
def modes(G, K, M):
    wB2 = np.linalg.eigvals(np.linalg.inv(G) @ M.T @ np.linalg.inv(K) @ M)          # hddot = -G^{-1} M^T K^{-1} M h
    nchi, nlam = G.shape[0], K.shape[0]
    # fermions: H_F = -i chi^A M_aA lambda^a, {chi,chi} = G^{-1}, {lambda,lambda} = K^{-1}:  chidot = G^{-1} M^T lambda (up to sign), lambdadot = -K^{-1} M chi
    big = np.block([[np.zeros((nchi, nchi)), np.linalg.inv(G) @ M.T], [-np.linalg.inv(K) @ M, np.zeros((nlam, nlam))]])
    wF = np.linalg.eigvals(big)                                                      # eigenvalues +- i omega
    wF2 = -wF**2
    return np.sort_complex(np.round(wB2, 8)), np.sort_complex(np.round(wF2, 8))
G = np.diag(sgV); m = 1.3
for nm, K, M in (('(a) K = G (the invariant choice), W = m h: ten constraints', G, m * np.eye(10)),
                 ('(b) K = majorant (positive), W = m h', np.eye(10), m * np.eye(10)),
                 ('(c) K = G, six constraints on V_+ only (rank 6)', np.diag(sgV[:6]), m * np.eye(10)[:6]),
                 ('(d) K = G + ten further fermi multiplets with W = 0 (n_lambda = 20, rank 10)', np.diag(np.concatenate([sgV, sgV])), np.vstack([m * np.eye(10), np.zeros((10, 10))]))):
    wB2, wF2 = modes(G, K, M)
    nzB = int((abs(wB2) < 1e-9).sum()); nzF = int((abs(wF2) < 1e-9).sum())
    print(f'   {nm}')
    print(f'      boson omega^2: {np.real_if_close(wB2)}')
    print(f'      fermion omega^2 (each twice for a chi-lambda pair): {np.real_if_close(np.unique(wF2))};  massless bosons {nzB}, massless odd coordinates {nzF}')
    # energies of the bosonic oscillators: sign of G on each direction
print('   (a): all omega^2 = m^2 > 0: real frequencies. On the four negative directions kinetic and potential terms are both negative: oscillators of')
print('        negative energy (ghost oscillators), not inverted ones. The mass-shell constraint then reads p^2 = 2 m (N_+ - N_-) up to ordering:')
print('        the four-dimensional mass squared is unbounded below.')
print('   (b): four omega^2 = -m^2: inverted oscillators; needs the majorant, i.e. a polarisation, and is unstable.')
print('   In every case: number of massless vertical chi = number of massless vertical bosons = 10 - rank(M); the surplus massless odd')
print('   coordinates are n_lambda - rank(M) fermi multiplets that do not enter W at all. n_fermi - n_scalar is unchanged by any W.')
