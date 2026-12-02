"""FVS_A_scalar.py  --  Method A (analytic harmonic decomposition), scalar-harmonic sector.

Test FVS (Protocol K3), DERIVATION STAGE ONLY.  Background M_p x S^{n_1}(R_1) x ... x S^{n_N}(R_N), a separate
n_i-form flux F_i = c_i vol(S^{n_i}) on each sphere, cosmological term Lambda.  Action (Brown-Dahlen conventions)
    S = (1/2kappa^2) Int sqrt(-g) [ R - 2 Lambda - sum_i F_i^2 / (2 n_i!) ].
Our case: p = 4, D = 12, (n_1, n_2) = (5, 3), F5 = dC4 on S^5(a), F3 = dC2 on S^3(b), flat M4 (K = 0).

Conventions (stated once; the report repeats them)
  * mostly-plus signature; box = nabla^2; scalar harmonics box_i Y = lam_i Y with lam_i = -k_i(k_i+n_i-1)/R_i^2 <= 0.
  * 4D mass: box_x phi = m2 phi (so m2 > 0 is non-tachyonic).  K = (p-1)/L^2 (K = 0 Minkowski, K < 0 AdS).
  * background: (n_i-1)/R_i^2 = c_i^2/2 + K ;  K = 2 Lambda/(D-2) - sum_k (n_k-1) c_k^2 / (2(D-2)).
  * fluctuations (Brown-Dahlen 1310.6360 eq. 56-59, 67, generalised to unequal n_i):
      h_{mu nu} = H_{mu nu} - (1/(p-2)) sum_k h_k g_{mu nu};  Psi := H^mu_mu - (2/(p-2)) sum_k h_k (= full trace of h)
      h_{mu a_i} = C_{mu,i} nabla_{a_i} Y          (Cdiv_i := nabla^mu C_{mu,i})
      h_{a_i b_i} = (h_i/n_i) g Y + phi_i nabla_(a nabla_b) Y
      h_{a_i b_j} = theta_ij nabla_{a_i} nabla_{b_j} Y   (i != j)
      B_i|_{S^{n_i}} = b_i eps^g_{a_2..a_{n_i}} nabla_g Y,  so  f_i|_{S^{n_i}} = b_i (box_i Y) eps.  We use B_i := c_i b_i.
  * gauge (BD eq. 61): sum_i lam_i C_{mu,i} = 0 ; sum_i nabla^{a_i} h_{a_i b_j} = (1/n_j) nabla_{b_j} h_j.
    With Z_i := Psi - 2 Cdiv_i.
Component equations (derived by hand in FVS_A_report.txt sec. 3; general-gauge form, D_i below):
  D_i   = Cdiv_i + h_i/n_i + g_i phi_i + sum_{j!=i} lam_j theta_ij,   g_i = (n_i-1)/n_i lam_i + (n_i-1)/R_i^2
  E79_i = (m2 + lt + 2(n_i-1)/R_i^2) phi_i + Psi - 2 D_i                       [traceless (a_i b_i)]
  E80_i = (m2 + lt + 2K) h_i + lam_i (Psi - 2 D_i) - (n_i-1) c_i^2 h_i + 2 n_i lam_i B_i
          + n_i sum_k (n_k-1)/(D-2) (c_k^2 h_k - 2 lam_k B_k)                  [trace (a_i b_i), x 2 n_i]
  E83_ij= (m2 + lt + 2K) theta_ij + Psi - D_i - D_j + B_i + B_j                [(a_i b_j), x (-2)]
  E84_i = (m2 + lt) B_i + (c_i^2/2)(Psi - 2 D_i) + c_i^2 g_i phi_i - ((n_i-1)/n_i) c_i^2 h_i   [Maxwell, x c_i]
  lt = sum_k lam_k.
This script:
  (S1) checks the general-gauge equations are invariant under linearised diffeomorphisms (symbolic, general n_i);
  (S2) derives the reduced scalar mass matrix symbolically for the generic harmonic (k_i >= 2) in the barred
       variables of BD eq. 117 and compares with the generalisation of BD eqs. 118-120;
  (S3) literature controls: N = 1 against DeWolfe et al. hep-th/0105047 eq. 4.7 (Lambda = 0, AdS) and
       Bousso-DeWolfe-Myers hep-th/0205080 eq. 4.8-4.9 (Lambda != 0: AdS, dS, flat limit); N = 2 equal-q against
       Brown-Dahlen 1310.6360 eqs. 109, 118-120, 136-139;
  (S4) our case: (0,0) at rho = 1.3219063 against fsk_run (4.132, 21.654), and the comparison points at
       rho = 0.77: (k,l) = (0,0),(2,0),(0,2),(1,1),(2,3),(3,1),(4,4).  NO other rho, NO (k,l) grid.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, itertools
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import sympy as sp
import numpy as np

m2 = sp.Symbol('m2')
OUT = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)


# ------------------------------------------------------------------------------------------------------------------
# generic equation builder.  spheres: list of dicts with n, R2 (=R^2), c2 (=c^2), lam ; K, D.
# fields dict maps names -> sympy expressions (unknown symbols or 0).
# ------------------------------------------------------------------------------------------------------------------
def gcoef(n, R2, lam):
    return sp.Rational(1, 1) * (n - 1) / n * lam + sp.Rational(1, 1) * (n - 1) / R2


def equations(sph, K, D, F, general_gauge=True):
    """Return dict of component equations.  F: dict with keys h{i}, B{i}, phi{i}, th{i}{j}(i<j), Psi, C{i}
    (general gauge) or Z{i} (gauge-fixed, then D_i = Cdiv_i + h_i/n_i and Psi - 2 D_i = Z_i - 2 h_i/n_i)."""
    N = len(sph)
    lt = sum(s['lam'] for s in sph)
    th = lambda i, j: F.get('th%d%d' % (min(i, j), max(i, j)), 0)
    E = {}
    PD = {}   # Psi - 2 D_i
    PDhalf = {}  # Psi - D_i - D_j handled below
    Dd = {}
    for i, s in enumerate(sph):
        n, R2, c2, lam = s['n'], s['R2'], s['c2'], s['lam']
        if general_gauge:
            Dd[i] = F['C%d' % i] + F['h%d' % i] / n + gcoef(n, R2, lam) * F.get('phi%d' % i, 0) \
                + sum(sph[j]['lam'] * th(i, j) for j in range(N) if j != i)
            PD[i] = F['Psi'] - 2 * Dd[i]
        else:
            PD[i] = F.get('Z%d' % i, 0) - 2 * F['h%d' % i] / n
    tracesum = sum(sp.Rational(sph[k]['n'] - 1, D - 2) * (sph[k]['c2'] * F['h%d' % k] - 2 * sph[k]['lam'] * F.get('B%d' % k, 0))
                   for k in range(N))
    for i, s in enumerate(sph):
        n, R2, c2, lam = s['n'], s['R2'], s['c2'], s['lam']
        h, B, phi = F['h%d' % i], F.get('B%d' % i, 0), F.get('phi%d' % i, 0)
        E['79_%d' % i] = (m2 + lt + 2 * sp.Rational(1, 1) * (n - 1) / R2) * phi + PD[i]
        E['80_%d' % i] = (m2 + lt + 2 * K) * h + lam * PD[i] - (n - 1) * c2 * h + 2 * n * lam * B + n * tracesum
        if general_gauge:
            E['84_%d' % i] = (m2 + lt) * B + c2 / 2 * PD[i] + c2 * gcoef(n, R2, lam) * phi - sp.Rational(n - 1, n) * c2 * h
        else:
            # gauge-fixed: the phi terms cancel identically (see report sec. 3.4): (c^2/2)(Psi-2D_i)+c^2 g phi
            # with D_i -> Cdiv + h/n + g phi + sum lam theta, and the gauge sum = 0  => keep +c^2 g_i phi_i
            E['84_%d' % i] = (m2 + lt) * B + c2 / 2 * PD[i] + c2 * gcoef(n, R2, lam) * phi - sp.Rational(n - 1, n) * c2 * h
    for i, j in itertools.combinations(range(N), 2):
        if general_gauge:
            E['83_%d%d' % (i, j)] = (m2 + lt + 2 * K) * th(i, j) + F['Psi'] - Dd[i] - Dd[j] + F.get('B%d' % i, 0) + F.get('B%d' % j, 0)
        else:
            E['83_%d%d' % (i, j)] = (m2 + lt + 2 * K) * th(i, j) + (PD[i] + PD[j]) / 2 + F.get('B%d' % i, 0) + F.get('B%d' % j, 0)
    # gauge conditions (BD 63/64): sum_{i != j} lam_i theta_ij + g_j phi_j = 0
    for j, s in enumerate(sph):
        E['G_%d' % j] = sum(sph[i]['lam'] * th(i, j) for i in range(N) if i != j) + gcoef(s['n'], s['R2'], s['lam']) * F.get('phi%d' % j, 0)
    return E


# ------------------------------------------------------------------------------------------------------------------
# (S1) gauge invariance of the general-gauge component equations, symbolic, N = 2 and N = 3, general n_i
# ------------------------------------------------------------------------------------------------------------------
def S1():
    say('=' * 110)
    say('(S1) linearised-diffeomorphism invariance of E79, E80, E83, E84 (general gauge, symbolic n_i, R_i, K, lam_i)')
    say('=' * 110)
    ok_all = True
    for N in (2, 3):
        K, D, p = sp.symbols('K D p')
        sph = []
        for i in range(N):
            n, R2, lam = sp.symbols('n%d R2_%d lam%d' % (i, i, i))
            sph.append(dict(n=n, R2=R2, lam=lam, c2=2 * ((n - 1) / R2 - K)))
        # D = p + sum n_i ; keep D symbolic (the trace-sum is gauge invariant for any D)
        F = {'Psi': sp.Symbol('Psi')}
        for i in range(N):
            for nm in ('h', 'B', 'phi', 'C'):
                F['%s%d' % (nm, i)] = sp.Symbol('%s%d' % (nm, i))
        for i, j in itertools.combinations(range(N), 2):
            F['th%d%d' % (i, j)] = sp.Symbol('th%d%d' % (i, j))
        # override the rational helper for symbolic n
        E = equations_sym(sph, K, D, F)
        xi = [sp.Symbol('xi%d' % i) for i in range(N)]
        xi0 = sp.Symbol('xi0')
        dF = {'Psi': 2 * m2 * xi0 + 2 * sum(sph[k]['lam'] * xi[k] for k in range(N))}
        for i in range(N):
            dF['h%d' % i] = 2 * sph[i]['lam'] * xi[i]
            dF['phi%d' % i] = 2 * xi[i]
            dF['B%d' % i] = sph[i]['c2'] * xi[i]
            dF['C%d' % i] = m2 * (xi[i] + xi0)
        for i, j in itertools.combinations(range(N), 2):
            dF['th%d%d' % (i, j)] = xi[i] + xi[j]
        sub = {sp.Symbol(k) if k != 'Psi' else sp.Symbol('Psi'): v for k, v in dF.items()}
        for name, e in E.items():
            if name.startswith('G_'):
                continue
            # equations are linear: delta E = E(dF)
            var = sorted(e.free_symbols & set(sp.Symbol(k) for k in F), key=str)
            de = sp.expand(e.subs({v: sub[v] for v in var}, simultaneous=True))
            de = sp.simplify(de)
            flag = (de == 0)
            ok_all &= flag
            say('  N=%d  %-7s  delta = %s   [%s]' % (N, name, de, 'PASS' if flag else 'FAIL'))
    say('(S1) overall:', 'PASS' if ok_all else 'FAIL')
    return ok_all


def equations_sym(sph, K, D, F):
    """same as equations(general_gauge=True) but with symbolic n (no sp.Rational of symbols)."""
    N = len(sph)
    lt = sum(s['lam'] for s in sph)
    th = lambda i, j: F.get('th%d%d' % (min(i, j), max(i, j)), 0)
    g = lambda s: (s['n'] - 1) / s['n'] * s['lam'] + (s['n'] - 1) / s['R2']
    Dd, PD, E = {}, {}, {}
    for i, s in enumerate(sph):
        Dd[i] = F['C%d' % i] + F['h%d' % i] / s['n'] + g(s) * F['phi%d' % i] + sum(sph[j]['lam'] * th(i, j) for j in range(N) if j != i)
        PD[i] = F['Psi'] - 2 * Dd[i]
    tracesum = sum((sph[k]['n'] - 1) / (D - 2) * (sph[k]['c2'] * F['h%d' % k] - 2 * sph[k]['lam'] * F['B%d' % k]) for k in range(N))
    for i, s in enumerate(sph):
        n, R2, c2, lam = s['n'], s['R2'], s['c2'], s['lam']
        h, B, phi = F['h%d' % i], F['B%d' % i], F['phi%d' % i]
        E['79_%d' % i] = (m2 + lt + 2 * (n - 1) / R2) * phi + PD[i]
        E['80_%d' % i] = (m2 + lt + 2 * K) * h + lam * PD[i] - (n - 1) * c2 * h + 2 * n * lam * B + n * tracesum
        E['84_%d' % i] = (m2 + lt) * B + c2 / 2 * PD[i] + c2 * g(s) * phi - (n - 1) / n * c2 * h
    for i, j in itertools.combinations(range(N), 2):
        E['83_%d%d' % (i, j)] = (m2 + lt + 2 * K) * th(i, j) + F['Psi'] - Dd[i] - Dd[j] + F['B%d' % i] + F['B%d' % j]
    return E


# ------------------------------------------------------------------------------------------------------------------
# reduction to a mass matrix: per case choose dynamical X, auxiliary Y, constraint equations
# ------------------------------------------------------------------------------------------------------------------
def classify(k):
    return 'z' if k == 0 else ('c' if k == 1 else 'g')


def build_case(sph, K, D, ks):
    """Gauge-fixed system for harmonic levels ks (list).  Returns (X, Y, Ec, Ed, E, fixed) where fixed are the
    residual-gauge fixings applied (B_i = 0)."""
    N = len(sph)
    typ = [classify(k) for k in ks]
    exc = [t != 'z' for t in typ]
    F = {}
    X, Y = [], []
    for i in range(N):
        F['h%d' % i] = sp.Symbol('h%d' % i); X.append(F['h%d' % i])
        if exc[i]:
            F['B%d' % i] = sp.Symbol('B%d' % i); X.append(F['B%d' % i])
            F['Z%d' % i] = sp.Symbol('Z%d' % i); Y.append(F['Z%d' % i])
        if typ[i] == 'g':
            F['phi%d' % i] = sp.Symbol('phi%d' % i); Y.append(F['phi%d' % i])
    for i, j in itertools.combinations(range(N), 2):
        if exc[i] and exc[j]:
            F['th%d%d' % (i, j)] = sp.Symbol('th%d%d' % (i, j))
    E = equations(sph, K, D, F, general_gauge=False)
    # keep only equations that exist for this harmonic
    keep = {}
    for i in range(N):
        keep['80_%d' % i] = E['80_%d' % i]
        if exc[i]:
            keep['84_%d' % i] = E['84_%d' % i]
            if not (sp.expand(E['G_%d' % i]) == 0):
                keep['G_%d' % i] = E['G_%d' % i]
        if typ[i] == 'g':
            keep['79_%d' % i] = E['79_%d' % i]
    for i, j in itertools.combinations(range(N), 2):
        if exc[i] and exc[j]:
            keep['83_%d%d' % (i, j)] = E['83_%d%d' % (i, j)]
    # theta: dynamical if all its gauge rows can be solved by phi's; else fixed by gauge (auxiliary)
    ths = [F[k] for k in F if k.startswith('th')]
    # gauge rows: drop linearly dependent ones
    grows = [k for k in keep if k.startswith('G_')]
    allv = list(F.values())
    Gm = sp.Matrix([[sp.expand(keep[g]).coeff(v) for v in allv] for g in grows]) if grows else sp.zeros(0, len(allv))
    indep = []
    for gi, g in enumerate(grows):
        trial = indep + [gi]
        if Gm.extract(trial, list(range(len(allv)))).rank() == len(trial):
            indep.append(gi)
    for gi, g in enumerate(grows):
        if gi not in indep:
            del keep[g]
    grows = [grows[i] for i in indep]
    # residual gauge: number of excited spheres whose xi is not fixed. gauge map xi -> (G rows): theta_ij -> xi_i+xi_j,
    # phi_j -> 2 xi_j.
    exc_idx = [i for i in range(N) if exc[i]]
    xis = [sp.Symbol('xi%d' % i) for i in exc_idx]
    sub = {}
    for i in exc_idx:
        if 'phi%d' % i in F:
            sub[F['phi%d' % i]] = 2 * sp.Symbol('xi%d' % i)
    for (i, j) in itertools.combinations(range(N), 2):
        if 'th%d%d' % (i, j) in F:
            sub[F['th%d%d' % (i, j)]] = sp.Symbol('xi%d' % i) + sp.Symbol('xi%d' % j)
    A = sp.Matrix([[sp.expand(keep[g].subs(sub)).coeff(x) for x in xis] for g in grows]) if grows else sp.zeros(0, len(xis))
    ns = A.nullspace() if len(xis) else []
    fixed = []
    for v in ns:
        for a, i in enumerate(exc_idx):
            if v[a] != 0 and ('B%d' % i) not in fixed:
                fixed.append('B%d' % i)
                break
    for f in fixed:
        s = F['B%d' % int(f[1:])]
        for k in keep:
            keep[k] = keep[k].subs(s, 0)
        X.remove(s)
    # theta placement: if the number of phi's < number of independent gauge rows, thetas are auxiliary (forced);
    # else theta dynamical and phi's auxiliary.
    nphi = sum(1 for k in F if k.startswith('phi'))
    if ths:
        if nphi >= len(grows) and nphi > 0 and len(grows) > 0 and all(('phi%d' % j) in F for j in [int(g[2:]) for g in grows]):
            X.extend(ths)
        else:
            Y.extend(ths)
    # constraint equations: G rows, 79 rows, and extra algebraic ones to match len(Y)
    Ec = [k for k in keep if k.startswith('G_') or k.startswith('79_')]
    rest = [k for k in keep if k not in Ec]
    # find additional constraints: equations whose m2-coefficient vanishes identically after nothing (pure constraints)
    need = len(Y) - len(Ec)
    extra = []
    if need > 0:
        # prefer 83 (theta forced to 0 makes it algebraic), then 84 of spheres with B fixed to zero
        cand = [k for k in rest if k.startswith('83_')] + [k for k in rest if k.startswith('84_') and ('B' + k[3:]) in fixed]
        cand += [k for k in rest if k not in cand]
        for k in cand:
            if len(extra) == need:
                break
            trial = Ec + extra + [k]
            M = sp.Matrix([[sp.expand(keep[e]).coeff(y) for y in Y] for e in trial])
            if M.rank() == len(trial):
                extra.append(k)
    Ec = Ec + extra
    Ed = [k for k in keep if k not in Ec]
    return X, Y, Ec, Ed, keep, fixed


def reduce_case(sph, K, D, ks):
    X, Y, Ec, Ed, keep, fixed = build_case(sph, K, D, ks)
    assert len(Ec) == len(Y), (ks, Ec, Y)
    assert len(Ed) == len(X), (ks, Ed, X)
    sol = sp.solve([keep[e] for e in Ec], Y, dict=True) if Y else [{}]
    assert len(sol) == 1, ('constraint solve failed', ks, sol)
    sol = sol[0]
    rows = [sp.expand(keep[e].subs(sol)) for e in Ed]
    M1 = sp.Matrix([[sp.expand(r).coeff(m2).coeff(x) for x in X] for r in rows])
    M0 = sp.Matrix([[sp.expand(r).subs(m2, 0).coeff(x) for x in X] for r in rows])
    # check linearity in m2
    for r in rows:
        assert sp.expand(r).as_poly(m2) is None or sp.degree(sp.expand(r), m2) <= 1
    S = sp.simplify(-M1.inv() * M0)
    return X, S, dict(Y=Y, Ec=Ec, Ed=Ed, fixed=fixed, sol=sol)


def sph_list(ns, R2s, K):
    return [dict(n=n, R2=R2, c2=2 * (sp.Rational(n - 1) / R2 - K)) for n, R2 in zip(ns, R2s)]


def with_lams(sph, ks):
    out = []
    for s, k in zip(sph, ks):
        t = dict(s)
        t['lam'] = -sp.Rational(k * (k + s['n'] - 1)) / s['R2']
        out.append(t)
    return out


def eigs(S):
    ev = np.linalg.eigvals(np.array(S.evalf(30).tolist(), dtype=float))
    return np.array(sorted(ev, key=lambda z: (z.real, z.imag)))


# ------------------------------------------------------------------------------------------------------------------
# (S2) symbolic generic reduction, barred variables, comparison with generalised BD 118-120
# ------------------------------------------------------------------------------------------------------------------
def S2():
    say('=' * 110)
    say('(S2) generic harmonic (k_1, k_2 >= 2): reduced mass matrix in barred variables (BD eq. 117), general n_i')
    say('=' * 110)
    K, n1, n2, R1s, R2s, l1, l2, Dd = sp.symbols('K n1 n2 R2_1 R2_2 lam1 lam2 D')
    sph = [dict(n=n1, R2=R1s, lam=l1, c2=2 * ((n1 - 1) / R1s - K)), dict(n=n2, R2=R2s, lam=l2, c2=2 * ((n2 - 1) / R2s - K))]
    h0, h1, B0, B1, th, Z0, Z1, p0, p1 = sp.symbols('h0 h1 B0 B1 th01 Z0 Z1 phi0 phi1')
    lt = l1 + l2
    g = lambda s: (s['n'] - 1) / s['n'] * s['lam'] + (s['n'] - 1) / s['R2']
    hs, Bs, Zs, ps = [h0, h1], [B0, B1], [Z0, Z1], [p0, p1]
    PD = [Zs[i] - 2 * hs[i] / sph[i]['n'] for i in range(2)]
    ts = sum((sph[k]['n'] - 1) / (Dd - 2) * (sph[k]['c2'] * hs[k] - 2 * sph[k]['lam'] * Bs[k]) for k in range(2))
    E = {}
    for i in range(2):
        s = sph[i]
        E['79_%d' % i] = (m2 + lt + 2 * (s['n'] - 1) / s['R2']) * ps[i] + PD[i]
        E['80_%d' % i] = (m2 + lt + 2 * K) * hs[i] + s['lam'] * PD[i] - (s['n'] - 1) * s['c2'] * hs[i] + 2 * s['n'] * s['lam'] * Bs[i] + s['n'] * ts
        E['84_%d' % i] = (m2 + lt) * Bs[i] + s['c2'] / 2 * PD[i] + s['c2'] * g(s) * ps[i] - (s['n'] - 1) / s['n'] * s['c2'] * hs[i]
    E['83'] = (m2 + lt + 2 * K) * th + (PD[0] + PD[1]) / 2 + B0 + B1
    E['G_0'] = l2 * th + g(sph[0]) * p0
    E['G_1'] = l1 * th + g(sph[1]) * p1
    Y = [p0, p1, Z0, Z1]
    sol = sp.solve([E['G_0'], E['G_1'], E['79_0'], E['79_1']], Y, dict=True)[0]
    X = [h0, h1, B0, B1, th]
    rows = [sp.expand(E[k].subs(sol)) for k in ('80_0', '80_1', '84_0', '84_1', '83')]
    M1 = sp.Matrix([[r.coeff(m2).coeff(x) for x in X] for r in rows])
    M0 = sp.Matrix([[r.subs(m2, 0).coeff(x) for x in X] for r in rows])
    c2 = [sph[0]['c2'], sph[1]['c2']]
    # barred variables  Xb = T X :  hb_i = h_i - 2 lam_i B_i/c_i^2 ;  Bb_i = B_i - (c_i^2/2) phi_i(theta) ;
    #                               thb = theta - B_0/c_0^2 - B_1/c_1^2
    dphi = [sp.diff(sol[p0], th), sp.diff(sol[p1], th)]
    T = sp.zeros(5, 5)
    T[0, 0] = 1; T[0, 2] = -2 * l1 / c2[0]
    T[1, 1] = 1; T[1, 3] = -2 * l2 / c2[1]
    T[2, 2] = 1; T[2, 4] = -c2[0] / 2 * dphi[0]
    T[3, 3] = 1; T[3, 4] = -c2[1] / 2 * dphi[1]
    T[4, 4] = 1; T[4, 2] = -1 / c2[0]; T[4, 3] = -1 / c2[1]
    # prediction P = generalised BD (118)-(120)
    ls = [l1, l2]
    P = sp.zeros(5, 5)
    for i in range(2):
        n, R2 = sph[i]['n'], sph[i]['R2']
        for j in range(2):
            P[i, j] = (n * c2[i] - 2 * (n - 1) / R2 if i == j else 0) - n * (sph[j]['n'] - 1) / (Dd - 2) * c2[j]
        P[i, i] += -lt - 2 * (n - 1) / n * ls[i]
        P[i, 2 + i] = -4 / c2[i] * (n - 1) / n * ls[i] * (ls[i] + n / R2)
        P[2 + i, i] = c2[i] * (n - 1) / n
        P[2 + i, 2 + i] = -lt + 2 * (n - 1) / n * ls[i]
        # NOTE: overall sign opposite to BD eq. (120) as printed (found by the exact check; spectrum-irrelevant,
        # the matrix is block-triangular).  Relative signs inside (83) are fixed by gauge invariance (S1).
        P[4, i] = -(n - 1) / n
        P[4, 2 + i] = -((n - 1) / n * 2 * ls[i] / c2[i] + 2 * (n - 1) / R2 / c2[i])
    P[4, 4] = -lt - 2 * K
    say('Predicted reduced matrix  m2 Xb = Sb Xb,  Xb = (hb_1, hb_2, Bb_1, Bb_2, thb), Bb_i := c_i bb_i :')
    names = ['hb1', 'hb2', 'Bb1', 'Bb2', 'thb']
    for a in range(5):
        for b in range(5):
            if P[a, b] != 0:
                say('   Sb[%s,%s] = %s' % (names[a], names[b], P[a, b]))
    # (i) exact rational check at random parameter points: -M1^{-1} M0 == T^{-1} P T
    import random
    random.seed(20260927)
    ok_num = True
    for trial in range(6):
        vals = {n1: random.choice([2, 3, 4, 5, 6, 7]), n2: random.choice([2, 3, 4, 5, 6, 7]),
                R1s: sp.Rational(random.randint(5, 20), 10), R2s: sp.Rational(random.randint(5, 20), 10),
                K: sp.Rational(random.randint(-10, 3), 20), Dd: None}
        vals[Dd] = 4 + vals[n1] + vals[n2]
        k1, k2 = random.randint(2, 6), random.randint(2, 6)
        vals[l1] = -sp.Rational(k1 * (k1 + vals[n1] - 1)) / vals[R1s]
        vals[l2] = -sp.Rational(k2 * (k2 + vals[n2] - 1)) / vals[R2s]
        M1n, M0n, Tn, Pn = [A.subs(vals) for A in (M1, M0, T, P)]
        Sn = -M1n.inv() * M0n
        d = sp.simplify(Sn - Tn.inv() * Pn * Tn)
        good = d == sp.zeros(5, 5)
        ok_num &= good
        say('   exact check %d: n=(%s,%s) R^2=(%s,%s) K=%s k=(%d,%d): -M1^-1 M0 == T^-1 Sb T  [%s]' %
            (trial, vals[n1], vals[n2], vals[R1s], vals[R2s], vals[K], k1, k2, 'PASS' if good else 'FAIL'))
    # (ii) the same identity as a rational-function identity at our dimensions n = (5,3), D = 12: 24 random rational
    #      points in (R_1^2, R_2^2, K, lam_1, lam_2) with lam_i NOT restricted to harmonic values (Schwartz-Zippel)
    ok_sym = True
    for trial in range(24):
        vals = {n1: 5, n2: 3, Dd: 12, R1s: sp.Rational(random.randint(3, 30), 10), R2s: sp.Rational(random.randint(3, 30), 10),
                K: sp.Rational(random.randint(-20, 5), 23), l1: -sp.Rational(random.randint(1, 400), 7), l2: -sp.Rational(random.randint(1, 400), 11)}
        M1n, M0n, Tn, Pn = [A.subs(vals) for A in (M1, M0, T, P)]
        if M1n.det() == 0 or any(v == 0 for v in (Tn.det(),)):
            continue
        d = sp.simplify(-M1n.inv() * M0n - Tn.inv() * Pn * Tn)
        ok_sym &= (d == sp.zeros(5, 5))
    say('  rational-identity check at n=(5,3), D=12, 24 random points (lam_i free):', 'PASS' if ok_sym else 'FAIL')
    say('  => Sb is block-lower-triangular: thb decouples with eigenvalue -lam_tot - 2K (entries Sb[.,thb] = 0 above)')
    return P, (ok_num and ok_sym)


# ------------------------------------------------------------------------------------------------------------------
# (S3) literature controls
# ------------------------------------------------------------------------------------------------------------------
def bg_N1(p, q, R2, Lam):
    D = p + q
    K = (2 * Lam - sp.Rational((q - 1) ** 2) / R2) / (p - 1)
    return D, K


def S3():
    say('=' * 110)
    say('(S3) literature controls')
    say('=' * 110)
    ok = True
    # --- DeWolfe-Freedman-Gubser-Horowitz-Mitra hep-th/0105047 eq. (4.7): Lambda = 0, AdS_p x S^q,
    #     m^2 R^2 = k(k-q+1) [minus, k>=2], (k+2q-2)(k+q-1) [plus, k>=0]   (L = (p-1)R/(q-1))
    say('-- N = 1, Lambda = 0 vs DFGHM eq. 4.7 (m_-^2 R^2 = k(k-q+1), m_+^2 R^2 = (k+2q-2)(k+q-1)):')
    for (p, q) in [(4, 5), (4, 3), (4, 7), (5, 4), (4, 8)]:
        R2 = sp.Integer(1)
        D, K = bg_N1(p, q, R2, 0)
        for k in range(0, 6):
            sph = with_lams(sph_list([q], [R2], K), [k])
            X, S, info = reduce_case(sph, K, D, [k])
            ev = sorted(np.real(eigs(S)))
            pred = [(k + 2 * q - 2) * (k + q - 1)] + ([k * (k - q + 1)] if k >= 2 else [])
            pred = sorted(pred)
            good = len(ev) == len(pred) and np.allclose(ev, pred, atol=1e-9)
            ok &= good
            say('   p=%d q=%d k=%d  ours %s   DFGHM %s  [%s]' % (p, q, k, np.round(ev, 9).tolist(), pred, 'PASS' if good else 'FAIL'))
    # --- Bousso-DeWolfe-Myers hep-th/0205080 eq. (4.8)-(4.9): m^2 Lt^2 = lb + At +- sqrt(At^2 + 4 lb Bt),
    #     At = (p-2)/(D-2) at + (p-1)^2, Bt = (p-1)/(D-2) at + (p-1)^2, at = 2 Lambda Lt^2, lb = Lt^2 k(k+q-1)/R^2,
    #     Lt^2 = -L^2 = -(p-1)/K (continued to dS);   minus branch only for k >= 2.
    say('-- N = 1, Lambda != 0 vs BDM eq. 4.8-4.9 (AdS, dS by continuation; flat as the limit):')
    for (p, q, Lam) in [(4, 5, sp.Rational(3, 10)), (4, 3, sp.Rational(1, 2)), (4, 5, -sp.Rational(1, 3)), (5, 4, sp.Rational(7, 5)),
                        (4, 5, sp.Rational(2, 1)), (4, 3, sp.Rational(1, 1))]:
        R2 = sp.Integer(1)
        D, K = bg_N1(p, q, R2, Lam)
        c2 = 2 * (sp.Rational(q - 1) / R2 - K)
        if c2 <= 0:
            continue
        for k in range(0, 5):
            sph = with_lams(sph_list([q], [R2], K), [k])
            X, S, info = reduce_case(sph, K, D, [k])
            ev = sorted(np.real(eigs(S)))
            if K != 0:
                Lt2 = -(p - 1) / K
                at = 2 * Lam * Lt2
                lb = Lt2 * k * (k + q - 1) / R2
                At = sp.Rational(p - 2, D - 2) * at + (p - 1) ** 2
                Bt = sp.Rational(p - 1, D - 2) * at + (p - 1) ** 2
                pl = float((lb + At + sp.sqrt(At ** 2 + 4 * lb * Bt)) / Lt2)
                mi = float((lb + At - sp.sqrt(At ** 2 + 4 * lb * Bt)) / Lt2)
            pred = sorted([pl] + ([mi] if k >= 2 else []))
            good = len(ev) == len(pred) and np.allclose(ev, pred, atol=1e-9)
            ok &= good
            say('   p=%d q=%d Lam=%s (K=%s) k=%d  ours %s  BDM %s  [%s]' % (p, q, Lam, K, k, np.round(ev, 8).tolist(), np.round(pred, 8).tolist(), 'PASS' if good else 'FAIL'))
    # flat limit of BDM: m^2 = mu + A +- sqrt(A^2 + 4 mu B), A = 2 Lam (p-2)/(D-2), B = 2 Lam (p-1)/(D-2), mu = k(k+q-1)/R^2
    say('-- N = 1 Minkowski (K = 0) vs the flat limit of BDM 4.8:')
    for (p, q) in [(4, 5), (4, 3), (6, 5)]:
        R2 = sp.Integer(1)
        D = p + q
        Lam = sp.Rational((q - 1) ** 2, 2) / R2
        D_, K = bg_N1(p, q, R2, Lam)
        assert K == 0
        for k in range(0, 5):
            sph = with_lams(sph_list([q], [R2], K), [k])
            X, S, info = reduce_case(sph, K, D, [k])
            ev = sorted(np.real(eigs(S)))
            mu = k * (k + q - 1) / R2
            A = 2 * Lam * sp.Rational(p - 2, D - 2)
            B = 2 * Lam * sp.Rational(p - 1, D - 2)
            pred = sorted([float(mu + A + sp.sqrt(A ** 2 + 4 * mu * B))] + ([float(mu + A - sp.sqrt(A ** 2 + 4 * mu * B))] if k >= 2 else []))
            good = len(ev) == len(pred) and np.allclose(ev, pred, atol=1e-9)
            ok &= good
            say('   p=%d q=%d k=%d  ours %s  BDM-flat %s  [%s]' % (p, q, k, np.round(ev, 8).tolist(), np.round(pred, 8).tolist(), 'PASS' if good else 'FAIL'))
    # --- Brown-Dahlen 1310.6360: N = 2, equal q, S = A + U V^T (eqs. 136-139), thb eigenvalue -lam_tot - 2K (eq. 120)
    say('-- N = 2 equal q vs Brown-Dahlen eqs. 109 (zero modes), 118-120 and 136-139:')
    for (p, q, Lam, R2a, R2b) in [(4, 3, sp.Rational(1, 3), sp.Integer(1), sp.Rational(7, 10)), (4, 5, sp.Rational(1, 1), sp.Integer(1), sp.Rational(9, 10)),
                                  (4, 4, sp.Rational(-1, 2), sp.Integer(1), sp.Rational(13, 10)), (5, 2, sp.Rational(1, 5), sp.Integer(1), sp.Rational(1, 2))]:
        D = p + 2 * q
        # background: (q-1)/R_i^2 = c_i^2/2 + K ; K = 2Lam/(D-2) - (q-1)(c1^2+c2^2)/(2(D-2))  -> solve K
        Ks = sp.Symbol('Ks')
        eqK = sp.Eq(Ks, 2 * Lam / (D - 2) - sp.Rational(q - 1, 2 * (D - 2)) * (2 * ((q - 1) / R2a - Ks) + 2 * ((q - 1) / R2b - Ks)))
        K = sp.solve(eqK, Ks)[0]
        base = sph_list([q, q], [R2a, R2b], K)
        if any(s['c2'] <= 0 for s in base):
            say('   skip (negative c^2)')
            continue
        for ks in [(0, 0), (2, 0), (0, 2), (2, 2), (3, 2), (2, 4), (1, 3), (1, 1), (1, 0)]:
            sph = with_lams(base, list(ks))
            X, S, info = reduce_case(sph, K, D, list(ks))
            ev = eigs(S)
            # BD matrix
            lam = [s['lam'] for s in sph]
            lt = sum(lam)
            R2 = [R2a, R2b]
            c2 = [s['c2'] for s in sph]
            typ = [classify(k) for k in ks]
            if all(t == 'z' for t in typ):
                M = sp.Matrix(2, 2, lambda i, j: (q * c2[i] - 2 * sp.Rational(q - 1) / R2[i] if i == j else 0) - q * sp.Rational(q - 1, D - 2) * c2[j])
                bd = eigs(M)
            elif all(t == 'g' for t in typ):
                Ab = sp.zeros(4, 4)
                for i in range(2):
                    Ai = sp.Matrix([[-R2[i] * lt - 2 * (q - 1) + q * c2[i] * R2[i] - 2 * sp.Rational(q - 1, q) * R2[i] * lam[i],
                                     -4 / (c2[i] * R2[i]) * sp.Rational(q - 1, q) * R2[i] * lam[i] * (R2[i] * lam[i] + q)],
                                    [sp.Rational(q - 1, q) * c2[i] * R2[i], -R2[i] * lt + 2 * sp.Rational(q - 1, q) * R2[i] * lam[i]]]) / R2[i]
                    Ab[2 * i:2 * i + 2, 2 * i:2 * i + 2] = Ai
                U = sp.Matrix([1, 0, 1, 0])
                V = -q * sp.Rational(q - 1, D - 2) * sp.Matrix([c2[0], 0, c2[1], 0])
                bd = np.array(sorted(list(eigs(Ab + U * V.T)) + [complex(float(-lt - 2 * K))], key=lambda z: (z.real, z.imag)))
            else:
                bd = None
            if bd is not None:
                good = len(ev) == len(bd) and np.allclose(ev, bd, atol=1e-9)
                ok &= good
                say('   p=%d q=%d Lam=%s R^2=(%s,%s) ks=%s  ours %s  BD %s [%s]' % (p, q, Lam, R2a, R2b, ks, np.round(ev, 7).tolist(), np.round(bd, 7).tolist(), 'PASS' if good else 'FAIL'))
            else:
                say('   p=%d q=%d Lam=%s R^2=(%s,%s) ks=%s  ours %s  (special harmonic; BD give no closed matrix) count=%d' % (p, q, Lam, R2a, R2b, ks, np.round(ev, 7).tolist(), len(ev)))
    say('(S3) overall:', 'PASS' if ok else 'FAIL')
    return ok


# ------------------------------------------------------------------------------------------------------------------
# (S4) our case, controls and comparison points ONLY
# ------------------------------------------------------------------------------------------------------------------
def S4():
    say('=' * 110)
    say('(S4) our case p=4, D=12, S^5(a) x S^3(b) with F5 on S^5 and F3 on S^3, flat M4 (K=0).  Units a = 1.')
    say('     c5^2 a^2 = 8, c3^2 b^2 = 4, Lambda = c5^2 + c3^2/2.  rho = a/b.')
    say('=' * 110)
    D = 12
    ok = True

    def base(rho):
        R2b = 1 / rho ** 2
        return sph_list([5, 3], [sp.Integer(1), R2b], 0)

    # control: (0,0) at rho = 1.3219063 vs fsk_run homogeneous moduli
    rho = sp.Rational(13219063, 10000000)
    sph = with_lams(base(rho), [0, 0])
    X, S, info = reduce_case(sph, 0, D, [0, 0])
    ev = sorted(np.real(eigs(S)))
    good = np.allclose(ev, [4.132, 21.654], atol=6e-4)
    ok &= good
    say('control (0,0) at rho = 1.3219063: X = %s' % X)
    say('   S =', S.evalf(10).tolist())
    say('   m^2 a^2 =', np.round(ev, 6).tolist(), ' fsk_run: 4.13, 21.65 (synthesis: 4.132, 21.654)  [%s]' % ('PASS' if good else 'FAIL'))
    # the same from the fsk Einstein-frame potential: m^2 = eig(K^{-1} Hess)/2, Hess = diag(320/a^2, 48/b^2)
    Kin = np.array([[17.5, 7.5], [7.5, 7.5]])
    Hs = np.diag([320.0, 48.0 * float(rho) ** 2])
    evf = sorted(np.real(np.linalg.eigvals(np.linalg.solve(Kin, Hs))) / 2)
    good2 = np.allclose(ev, evf, atol=1e-9)
    ok &= good2
    say('   fsk formula (K^-1 Hess/2, Hess = diag(320, 48 rho^2)) :', np.round(evf, 9).tolist(), '[%s]' % ('PASS' if good2 else 'FAIL'))
    # comparison points at rho = 0.77
    rho = sp.Rational(77, 100)
    say('\ncomparison points at rho = a/b = 0.77 (m^2 in units 1/a^2):')
    for ks in [(0, 0), (2, 0), (0, 2), (1, 1), (2, 3), (3, 1), (4, 4)]:
        sph = with_lams(base(rho), list(ks))
        X, S, info = reduce_case(sph, 0, D, list(ks))
        ev = eigs(S)
        say('  (k,l) = %s  lam5 a^2 = %s, lam3 a^2 = %s' % (ks, sph[0]['lam'], sp.nsimplify(sph[1]['lam'])))
        say('     dynamical X = %s ; auxiliary Y = %s ; constraints %s ; residual-gauge fixings %s' % (X, info['Y'], info['Ec'], info['fixed']))
        Sn = np.array(S.evalf(15).tolist(), dtype=float)
        for r in Sn:
            say('       [' + ', '.join('%14.8f' % v for v in r) + ' ]')
        say('     eigenvalues m^2 a^2 =', ['%.8f%s' % (z.real, '' if abs(z.imag) < 1e-12 else ('%+.8fi' % z.imag)) for z in ev])
    say('(S4) controls overall:', 'PASS' if ok else 'FAIL')
    return ok


if __name__ == '__main__':
    r1 = S1()
    Sb, r2 = S2()
    r3 = S3()
    r4 = S4()
    say('\nSUMMARY  S1 gauge invariance: %s | S2 generalised-BD matrix: %s | S3 literature: %s | S4 controls: %s' %
        tuple('PASS' if r else 'FAIL' for r in (r1, r2, r3, r4)))
