"""FVS_B_derive.py -- Method B for Test FVS (Protocol K3): direct linearisation of the 12D field equations,
coupled (scalar on S^5) x (scalar on S^3) sector, M^4 x S^5(a) x S^3(b), F5 = q5 vol(S^5), F3 = q3 vol(S^3).

Conventions: a = 1 (all masses in units of 1/a^2), rho = a/b, s5 = 1/a^2 = 1, s3 = 1/b^2 = rho^2,
q5^2 = 8/a^2 = 8, q3^2 = 4/b^2 = 4 rho^2, Lambda = q5^2 + q3^2/2 = 8 + 2 rho^2 (all verified from the O(eps^0) equations).
nu5 = k(k+4) (-Laplacian on S^5, a = 1), nu3 = l(l+2) rho^2, nu0 = m^2 (Box phi = m^2 phi, mostly plus).
Parts:
  1. build the linearised equations; background, structure, internal-consistency, gauge and Bianchi-rank checks
  2. symbolic 5x5 mass matrix for k, l >= 2 in the basis (hbar5, cbbar5, hbar3, cbbar3, thbar53);
     symbolic comparison with Brown-Dahlen 1310.6360 eqs. (109), (118)-(120) generalised to unequal q_i
  3. symbolic reduced matrices for the special harmonics (k or l in {0, 1})
  4. comparison points (the ONLY eigenvalue evaluations of our model): rho = 0.77 at (k,l) = (0,0), (2,0), (0,2),
     (1,1), (2,3), (3,1), (4,4); (0,0) at rho = 1.3219063098794765 (fsk_run control). Two routes each: the reduced
     matrix M_x and the gcd of all maximal minors of the gauge-fixed full system.
  5. literature controls on OTHER backgrounds, by symbolic identity only (no eigenvalue evaluation):
     C-BD2  M4 x S^3 x S^3 with F3 on each (Brown-Dahlen's own equal-q N = 2 case, eqs. 118-120, D = 10)
     C-BD1  M4 x S^5 with F5 and Lambda (Brown-Dahlen N = 1, eqs. 121-122, D = 9)
     C-FR   AdS4 x S^q, Lambda = 0, q = 5 and 7 (Freund-Rubin; Brown-Dahlen eq. 130 = DeWolfe et al. hep-th/0105047):
            char. poly == (m^2 - l(l-q+1))(m^2 - (l+q-1)(l+2q-2)) for symbolic l; also the l = 1 and l = 0 formulas
            (Brown-Dahlen eqs. 123-124).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, time, itertools
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/studies/ld_fvs_derivations_2026-09-27"))
import sympy as sp
import mpmath as mp
from FVS_B_core import Factor, Model
from FVS_B_reduce import reduce_case, spectrum_polynomial, select_equations

mp.mp.dps = 30
T0 = time.time()
FAILS = []


def say(*a):
    print(*a, flush=True)


def check(label, ok, detail=''):
    say('  [%s] %s %s' % ('PASS' if ok else 'FAIL', label, detail))
    if not ok:
        FAILS.append(label)
    return ok


rho = sp.Symbol('rho', positive=True)

# ======================================================================================================== part 1
say('=' * 110)
say('PART 1. Linearised 12D equations on the cohomogeneity-three ansatz (t, theta, chi) with round S^4, S^2, R^3 orbits')
say('=' * 110)
f = [Factor('0', 4, -1, 'flat'), Factor('5', 5, 1, 'sphere', flux=True), Factor('3', 3, 1, 'sphere', flux=True)]
M = Model(f)
E0, E1 = M.build()
nu0, nu5, nu3 = f[0].nu, f[1].nu, f[2].nu
q5s, q3s, Lam = f[1].q, f[2].q, M.Lam
s5, s3 = f[1].s, f[2].s
# background: solve the O(eps^0) equations for (s5, s3, Lambda) at given q5, q3  (a, b free)
A5, B3 = sp.symbols('a b', positive=True)
bg_generic = {}
for k, v in E0.items():
    v = M.red(v)
    # remaining position dependence must cancel: evaluate structure
    bg_generic[k] = sp.simplify(v)
say('  O(eps^0) equations with free (s5, s3, q5, q3, Lambda):')
for k, v in bg_generic.items():
    say('     %-14s %s' % (k, v))
sol = sp.solve([bg_generic[('rad', 0, 0)], bg_generic[('fib', 1)], bg_generic[('fib', 2)]], [s5, s3, Lam], dict=True)
say('  solution:', sol)
sol = sol[0]
check('background: a^2 = 8/q5^2, b^2 = 4/q3^2, Lambda = q5^2 + q3^2/2 (task statement)',
      sp.simplify(sol[s5] - q5s ** 2 / 8) == 0 and sp.simplify(sol[s3] - q3s ** 2 / 4) == 0 and
      sp.simplify(sol[Lam] - q5s ** 2 - q3s ** 2 / 2) == 0)
PAR = {s5: 1, s3: rho ** 2, q5s: sp.sqrt(8), q3s: 2 * rho, Lam: 8 + 2 * rho ** 2}
allzero = all(sp.simplify(M.red(v.subs(PAR))) == 0 for v in E0.values())
check('all 11 O(eps^0) equations vanish on the background (a = 1, b = 1/rho)', allzero)

eqs, bad = M.extract()
check('structure check: every component is (background function) x (constant form) on the expected monomials',
      len(bad) == 0, '(%d violations)' % len(bad))
for b in bad[:10]:
    say('     violation:', b)
eqsP = {k: sp.expand(v.subs(PAR)) for k, v in eqs.items()}
# internal consistency (radial vs fibre extraction of the same tensor coefficients)
for A in (1, 2):
    F = f[A]
    eP, eQ = eqsP[('fibP', A)], eqsP[('fibQ', A)]
    check('factor S^%d: radP = eP - nu eQ and radQ = -d eQ (same tensor coefficients from two components)' % F.n,
          sp.expand(eqsP[('radP', A)] - (eP - F.nu * eQ)) == 0 and sp.expand(eqsP[('radQ', A)] + F.d * eQ) == 0)
num = sp.expand(eqsP[('radP', 0)] + eqsP[('fibP', 0)])
qq, rr = sp.div(sp.Poly(num, nu0), sp.Poly(nu0, nu0))
check('M^4 block: radP_0 + fibP_0 divisible by nu0 (gives e^Q_0 of the nabla_mu nabla_nu Psi structure)', rr.as_expr() == 0)
say('\n  The 11 algebraic equations (a = 1; coefficients of the tensor structures; amplitude names in FVS_B_core):')
for k in sorted(eqsP, key=str):
    say('     %-14s = %s' % (k, sp.factor(eqsP[k])))
amps = M.amplitudes()
say('\n  amplitudes:', amps)
# gauge invariance
gv = M.gauge_vectors()
for A, g in enumerate(gv):
    okg = all(sp.expand(sum(sp.expand(v).coeff(s) * c for s, c in g.items())) == 0 for v in eqsP.values())
    check('gauge invariance under xi = X d_%s Psi (dQ=2X, dT=X, dbeta=X), all components, symbolic nu' % f[A].name, okg)
# Bianchi: rank of the full 15-row coefficient matrix (fib/rad/T/mx all components) at random rational nu's
rowsall = list(eqsP.values())
Efull = sp.Matrix([[sp.expand(r).coeff(s) for s in amps] for r in rowsall])
import random
random.seed(3)
for trial in range(2):
    sub = {nu0: sp.Rational(random.randint(1, 900), 37), nu5: sp.Rational(random.randint(5, 900), 41),
           nu3: sp.Rational(random.randint(3, 900), 43), rho: sp.Rational(random.randint(20, 300), 101)}
    r = Efull.subs(sub).rank()
    check('rank of the full %dx%d system at a random rational point = 8 (11 fields - 3 gauge; 3 Bianchi identities)'
          % Efull.shape, r == 8, '(rank %d)' % r)

# ======================================================================================================== part 2
say('\n' + '=' * 110)
say('PART 2. Generic harmonics k >= 2, l >= 2: symbolic reduced mass matrix')
say('=' * 110)
st_gen = {0: 'ext', 1: 'gen', 2: 'gen'}
R = reduce_case(M, eqs, st_gen, PAR, nu0)
for c in R['checks']:
    if c[0].startswith('radP') or c[0].startswith('radQ') or c[0].startswith('e^Q'):
        continue                                  # (these are checked on-shell in part 1)
    check(c[0], c[1])
say('  constraint solution (aux fields in terms of gauge-fixed dynamical fields):')
for a, row in zip(R['aux'], R['K'].tolist()):
    say('     %s = %s' % (a, ' + '.join('(%s) %s' % (sp.factor(c), d) for c, d in zip(row, R['dyn']) if c != 0)))
say('  rows used to invert the nu0-block:', R['used'])
Mx = R['Mx']
say('  basis x =', R['xnames'])
say('  M_x (m^2 in units of 1/a^2; nu5 = k(k+4), nu3 = l(l+2) rho^2):')
for i in range(Mx.shape[0]):
    say('     [' + ',  '.join(str(sp.factor(Mx[i, j])) for j in range(Mx.shape[1])) + ']')


def BD_general(qs, cs2, Rs2, lams, p, D, Linv2=0, sign_theta=+1):
    """Brown-Dahlen 1310.6360 eqs. (109), (118)-(120), each sphere with its own q_i (our generalisation for
    unequal q_i; exact B-D for equal q). lams = B-D eigenvalues lambda_i = -nu_i (<= 0). Basis per sphere
    (hbar_i, c_i bbar_i), then thbar_12 if both lambdas non-zero. Returns matrix S with Box X = S X."""
    N = len(qs)
    lt = sum(lams)
    Mz = sp.zeros(N, N)
    for i in range(N):
        for j in range(N):
            Mz[i, j] = (qs[i] * cs2[i] - 2 * (qs[i] - 1) / Rs2[i] if i == j else 0) - qs[i] * (qs[j] - 1) * cs2[j] / sp.Integer(D - 2)
    n = 2 * N + (1 if N == 2 else 0)
    S = sp.zeros(n, n)
    for i in range(N):
        qi, c2, R2, li = qs[i], cs2[i], Rs2[i], lams[i]
        S[2 * i, 2 * i] += -lt - 2 * sp.Rational(qi - 1, qi) * li
        for j in range(N):
            S[2 * i, 2 * j] += Mz[i, j]
        S[2 * i, 2 * i + 1] = -4 / c2 * sp.Rational(qi - 1, qi) * li * (li + qi / R2)
        S[2 * i + 1, 2 * i] = c2 * sp.Rational(qi - 1, qi)
        S[2 * i + 1, 2 * i + 1] = -lt + 2 * sp.Rational(qi - 1, qi) * li
    if N == 2:
        t = 2 * N
        S[t, t] = -lt - 2 * (p - 1) * Linv2
        for i in range(N):
            qi, c2, R2, li = qs[i], cs2[i], Rs2[i], lams[i]
            S[t, 2 * i] = sign_theta * sp.Rational(qi - 1, qi)
            S[t, 2 * i + 1] = sign_theta * (sp.Rational(qi - 1, qi) * 2 * li / c2 + 2 * (qi - 1) / R2 / c2)
    return S


S_BD = BD_general([5, 3], [8, 4 * rho ** 2], [1, 1 / rho ** 2], [-nu5, -nu3], 4, 12)
diff4 = sp.simplify(Mx[:4, :4] - S_BD[:4, :4])
check('M_x 4x4 (hbar, cbbar) block == Brown-Dahlen (109),(118),(119) generalised to (q1,q2) = (5,3): symbolic identity',
      diff4 == sp.zeros(4, 4))
check('M_x is block lower-triangular: thbar53 does not feed back (column 5 = (0,0,0,0,nu5+nu3))',
      all(sp.simplify(Mx[i, 4]) == 0 for i in range(4)) and sp.simplify(Mx[4, 4] - nu5 - nu3) == 0)
row_plus = sp.simplify(Mx[4, :4] - S_BD[4, :4])
row_minus = sp.simplify(Mx[4, :4] + S_BD[4, :4])
say('  thbar row: M_x - BD(120)gen = %s ;  M_x + BD(120)gen = %s' % (list(row_plus), list(row_minus)))
say('  (the thbar row only affects eigenvectors; its eigenvalue nu5 + nu3 = -lambda_tot is BD eq. 120)')
charS = sp.factor(sp.expand((Mx[:4, :4] - sp.Symbol('m2') * sp.eye(4)).det()))
say('  det(M_4x4 - m2) =', charS)

# ======================================================================================================== part 3
say('\n' + '=' * 110)
say('PART 3. Special harmonics: symbolic reduced matrices')
say('=' * 110)
cases = {
    '(0,0)': {0: 'ext', 1: 'zero', 2: 'zero'},
    '(k>=2,0)': {0: 'ext', 1: 'gen', 2: 'zero'},
    '(0,l>=2)': {0: 'ext', 1: 'zero', 2: 'gen'},
    '(1,0)': {0: 'ext', 1: 'conf', 2: 'zero'},
    '(0,1)': {0: 'ext', 1: 'zero', 2: 'conf'},
    '(1,1)': {0: 'ext', 1: 'conf', 2: 'conf'},
    '(k>=2,1)': {0: 'ext', 1: 'gen', 2: 'conf'},
    '(1,l>=2)': {0: 'ext', 1: 'conf', 2: 'gen'},
}
CASEMX = {}
for name, st in cases.items():
    par = dict(PAR)
    if st[1] == 'zero':
        par[nu5] = 0
    if st[2] == 'zero':
        par[nu3] = 0
    if st[1] == 'conf':
        par[nu5] = 5            # k = 1: k(k+4) = 5 (a = 1)
    if st[2] == 'conf':
        par[nu3] = 3 * rho ** 2  # l = 1: l(l+2)/b^2 = 3 rho^2
    Rc = reduce_case(M, eqs, st, par, nu0)
    oks = [c for c in Rc['checks'] if True]
    allok = all(c[1] for c in oks)
    check('case %s: constraints nu0-free, invertible, Bianchi-consistent (%d checks)' % (name, len(oks)), allok)
    if not allok:
        for c in oks:
            say('       ', c)
    CASEMX[name] = Rc
    say('    basis', Rc['xnames'])
    for i in range(Rc['Mx'].shape[0]):
        say('     [' + ',  '.join(str(sp.factor(Rc['Mx'][i, j])) for j in range(Rc['Mx'].shape[1])) + ']')

# zero-mode: compare with BD (109) generalised (and hence fsk)
Mz = CASEMX['(0,0)']['Mx']
Mz_BD = sp.Matrix([[16, -4 * rho ** 2], [-sp.Rational(48, 5), sp.Rational(28, 5) * rho ** 2]])
check('(0,0): M_x == BD (109) generalised = [[16, -4 rho^2], [-48/5, 28/5 rho^2]]', sp.simplify(Mz - Mz_BD) == sp.zeros(2, 2))
# fsk's own moduli matrix: K^-1 Hess(U_ref)/2 in (ln a, ln b) with Hess = diag(320/a^2, 48/b^2), K = diag(n)+n n^T/2
K = sp.diag(5, 3) + sp.Matrix([[5], [3]]) * sp.Matrix([[5, 3]]) / 2
Mfsk = K.inv() * sp.diag(320, 48 * rho ** 2) / 2
m2s = sp.Symbol('m2')
check('(0,0): char. poly equals fsk_run moduli(): K^-1 diag(320/a^2, 48/b^2)/2, symbolic in rho',
      sp.expand((Mz - m2s * sp.eye(2)).det() - (Mfsk - m2s * sp.eye(2)).det()) == 0)

# ======================================================================================================== part 4
say('\n' + '=' * 110)
say('PART 4. Comparison points (the only eigenvalue evaluations of our model)')
say('=' * 110)


def status_of(k, l):
    s1 = 'zero' if k == 0 else ('conf' if k == 1 else 'gen')
    s2 = 'zero' if l == 0 else ('conf' if l == 1 else 'gen')
    return {0: 'ext', 1: s1, 2: s2}


def evaluate(k, l, rv, label):
    st = status_of(k, l)
    par = dict(PAR)
    par[nu5] = k * (k + 4)
    par[nu3] = l * (l + 2) * rho ** 2
    par = {kk: (v.subs(rho, rv) if isinstance(v, sp.Basic) else v) for kk, v in par.items()}
    par[rho] = rv
    Rc = reduce_case(M, eqs, st, par, nu0)
    okc = all(c[1] for c in Rc['checks'] if True)
    Mxv = sp.Matrix(Rc['Mx']).applyfunc(sp.nsimplify)
    cp = sp.Poly(sp.expand((Mxv - m2s * sp.eye(Mxv.shape[0])).det()), m2s)
    g, E = spectrum_polynomial(M, eqs, st, par, nu0)
    gp = sp.Poly(g, nu0)
    # compare monic polynomials
    cpm = sp.Poly(cp.monic().as_expr().subs(m2s, nu0), nu0)
    agree = sp.expand(gp.monic().as_expr() - cpm.as_expr()) == 0
    ev = sorted([complex(x) for x in sp.Poly(cp.monic().as_expr(), m2s).nroots(n=25)], key=lambda z: z.real)
    say('\n  %s  (k,l) = (%d,%d), rho = %s, status %s' % (label, k, l, rv, [st[1], st[2]]))
    say('    basis', Rc['xnames'])
    for i in range(Mxv.shape[0]):
        say('     [' + ',  '.join(str(Mxv[i, j]) for j in range(Mxv.shape[1])) + ']')
    say('    M_x (decimal):')
    for i in range(Mxv.shape[0]):
        say('     [' + ',  '.join('%14.8f' % float(Mxv[i, j]) for j in range(Mxv.shape[1])) + ']')
    say('    char. poly (monic, in m^2 a^2):', sp.factor(cp.monic().as_expr()))
    say('    gcd of all %d-minors of the gauge-fixed %dx%d full system (monic): %s' %
        (E.shape[1], E.shape[0], E.shape[1], sp.factor(gp.monic().as_expr())))
    check('    route 1 (reduced M_x) and route 2 (gcd of minors) give the same monic polynomial', agree and okc)
    say('    eigenvalues m^2 a^2 =', ', '.join(('%.10f' % z.real) + ('' if abs(z.imag) < 1e-20 else ' %+.3ei' % z.imag) for z in ev))
    return dict(k=k, l=l, rho=rv, Mx=Mxv, ev=ev)


rho77 = sp.Rational(77, 100)
PTS = [(0, 0), (2, 0), (0, 2), (1, 1), (2, 3), (3, 1), (4, 4)]
RES = [evaluate(k, l, rho77, 'CP') for (k, l) in PTS]
rho_obs = sp.Rational(1.3219063098794765)
r00 = evaluate(0, 0, rho_obs, 'CONTROL (fsk)')
ev = sorted(z.real for z in r00['ev'])
check('(0,0) at rho = 1.3219063098794765 reproduces fsk m^2 a^2 = 4.13176511110088, 21.653878124654508 (1e-9)',
      abs(ev[0] - 4.13176511110088) < 1e-9 and abs(ev[1] - 21.653878124654508) < 1e-9, '(%.12f, %.12f)' % tuple(ev))

# ======================================================================================================== part 5
say('\n' + '=' * 110)
say('PART 5. Literature controls on other backgrounds (symbolic identities only)')
say('=' * 110)

# --- C-BD2: M4 x S3 x S3, F3 on each, Minkowski (equal q = 3, D = 10): exactly Brown-Dahlen's case
g = [Factor('0', 4, -1, 'flat'), Factor('A', 3, 1, 'sphere', flux=True), Factor('B', 3, 1, 'sphere', flux=True)]
Mb = Model(g)
Mb.build()
eb, badb = Mb.extract()
x = sp.Symbol('x', positive=True)          # x = R_A / R_B, R_A = 1
# background: (q-1)/R_i^2 = c_i^2/2 -> c_A^2 = 4, c_B^2 = 4 x^2; Minkowski: sum c^2 = 2 Lambda
parb = {g[1].s: 1, g[2].s: x ** 2, g[1].q: 2, g[2].q: 2 * x, Mb.Lam: 2 + 2 * x ** 2}
check('C-BD2 background (BD eqs. 11-12) solves the O(eps^0) equations; structure check',
      all(sp.simplify(Mb.red(v.subs(parb))) == 0 for v in Mb.E0.values()) and len(badb) == 0)
Rb = reduce_case(Mb, eb, {0: 'ext', 1: 'gen', 2: 'gen'}, parb, g[0].nu)
check('C-BD2 reduction checks', all(c[1] for c in Rb['checks'] if True))
SB = BD_general([3, 3], [4, 4 * x ** 2], [1, 1 / x ** 2], [-g[1].nu, -g[2].nu], 4, 10)
check('C-BD2: 4x4 block == Brown-Dahlen eqs. (109),(118),(119) exactly (equal q, no generalisation)',
      sp.simplify(Rb['Mx'][:4, :4] - SB[:4, :4]) == sp.zeros(4, 4))
check('C-BD2: thbar diagonal == BD eq. (120): -lambda_tot', sp.simplify(Rb['Mx'][4, 4] - g[1].nu - g[2].nu) == 0)
say('  C-BD2 thbar row: ours', [sp.factor(v) for v in Rb['Mx'][4, :4]], ' BD(120):', [sp.factor(v) for v in SB[4, :4]])
check('C-BD2: thbar row == -(BD eq. 120 row) (sign convention of theta^LL, eigenvalue-neutral)',
      sp.simplify(Rb['Mx'][4, :4] + SB[4, :4]) == sp.zeros(1, 4))

# --- C-BD1: M4 x S5 with F5, Lambda (D = 9); Minkowski: c^2 = 4 Lambda/(q-1) = Lambda, R^2 = 8/c^2 -> c^2 = 8
h = [Factor('0', 4, -1, 'flat'), Factor('5', 5, 1, 'sphere', flux=True)]
M1 = Model(h)
M1.build()
e1, bad1 = M1.extract()
par1 = {h[1].s: 1, h[1].q: sp.sqrt(8), M1.Lam: 8}
check('C-BD1 background solves O(eps^0); structure check',
      all(sp.simplify(M1.red(v.subs(par1))) == 0 for v in M1.E0.values()) and len(bad1) == 0)
R1 = reduce_case(M1, e1, {0: 'ext', 1: 'gen'}, par1, h[0].nu)
check('C-BD1 reduction checks', all(c[1] for c in R1['checks'] if True))
lamv = -h[1].nu
S1 = sp.Matrix([[-5 * 4 / sp.Integer(7) * 8, 0], [0, 0]]) + sp.Matrix([
    [-lamv - 8 + 5 * 8 - 2 * sp.Rational(4, 5) * lamv, -4 / sp.Integer(8) * sp.Rational(4, 5) * lamv * (lamv + 5)],
    [sp.Rational(4, 5) * 8, -lamv + 2 * sp.Rational(4, 5) * lamv]])
check('C-BD1: 2x2 matrix == Brown-Dahlen eqs. (121)-(122) with q = 5, D = 9, R = 1, c^2 = 8 (symbolic in lambda)',
      sp.simplify(R1['Mx'] - S1) == sp.zeros(2, 2))
say('  C-BD1 M_x:', R1['Mx'].tolist())

# --- C-FR: AdS4 x S^q, Lambda = 0 (Freund-Rubin), q = 5 and 7
for qd in (5, 7):
    D = 4 + qd
    c2 = sp.Rational(2 * (qd - 1) * (D - 2), 3)           # BD eq. 129 with R = 1, p = 4
    Linv2 = sp.Rational((qd - 1) ** 2, 9)                  # AdS: (p-1)/L^2 = (q-1) c^2/(2(D-2)) -> 1/L^2 = (q-1)^2/(p-1)^2
    u = [Factor('0', 4, -1, 'AdS'), Factor('S', qd, 1, 'sphere', flux=True)]
    Mu = Model(u)
    Mu.build()
    eu, badu = Mu.extract()
    paru = {u[0].s: Linv2, u[1].s: 1, u[1].q: sp.sqrt(c2), Mu.Lam: 0}
    check('C-FR q=%d: AdS4 background (1/L^2 = %s, c^2 = %s) solves O(eps^0); structure check (curved M^4 factor)'
          % (qd, Linv2, c2), all(sp.simplify(Mu.red(v.subs(paru))) == 0 for v in Mu.E0.values()) and len(badu) == 0)
    ell = sp.Symbol('ell', positive=True)
    paru_g = dict(paru)
    paru_g[u[1].nu] = ell * (ell + qd - 1)
    Ru = reduce_case(Mu, eu, {0: 'ext', 1: 'gen'}, paru_g, u[0].nu)
    oks = list(Ru['checks'])
    check('C-FR q=%d: reduction checks incl. radP/radQ consistency of the curved M^4 block' % qd, all(c[1] for c in oks))
    cp = sp.expand((Ru['Mx'] - m2s * sp.eye(2)).det())
    target = sp.expand((m2s - ell * (ell - qd + 1)) * (m2s - (ell + qd - 1) * (ell + 2 * qd - 2)))
    check('C-FR q=%d: char. poly == (m^2 - l(l-q+1))(m^2 - (l+q-1)(l+2q-2)) (BD eq. 130; DFGHM), symbolic l' % qd,
          sp.expand(cp - target) == 0)
    # l = 1 and l = 0 (BD eqs. 123, 124)
    for ellv, stt, formula in ((1, 'conf', qd + sp.Rational(qd * 3, D - 2) * c2),
                               (0, 'zero', -2 * (qd - 1) + sp.Rational(qd * 3, D - 2) * c2)):
        pv = dict(paru)
        pv[u[1].nu] = ellv * (ellv + qd - 1)
        Rv = reduce_case(Mu, eu, {0: 'ext', 1: stt}, pv, u[0].nu)
        check('C-FR q=%d, l=%d: single mode m^2 == BD eq. %s' % (qd, ellv, '124' if ellv == 1 else '123'),
              Rv['Mx'].shape == (1, 1) and sp.simplify(Rv['Mx'][0, 0] - formula) == 0, '(ours %s, BD %s)' % (Rv['Mx'][0, 0], formula))

say('\n' + '=' * 110)
say('SUMMARY: %d failed checks %s ; runtime %.1f s' % (len(FAILS), FAILS, time.time() - T0))
