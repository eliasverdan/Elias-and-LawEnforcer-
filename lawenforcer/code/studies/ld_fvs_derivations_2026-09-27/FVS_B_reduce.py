"""FVS_B_reduce.py -- Method B, reduction of the linearised algebraic system (from FVS_B_core) to a 4D mass matrix.

For one harmonic (k on sphere 1, l on sphere 2, ...) each sphere factor A has a status
   'zero'  nu_A = 0   (k = 0: no d_A Psi, so Q_A, T_AB, beta_A and their equations are absent),
   'conf'  k = 1      (conformal scalar: nabla nabla Psi = -s_A g Psi, so Q_A is absorbed into P_A and the two
                       A-block equations merge into e^P_A - s_A e^Q_A),
   'gen'   k >= 2.
Equation set used:  e^P_A and e^Q_A for every factor (curved or sphere),  e^P_0 and e^Q_0 = -(radP_0 + fibP_0)/nu_0 for
the flat extended factor (exact polynomial division is checked), T_AB for non-zero pairs, Maxwell_A for non-zero flux
factors.  Gauge fixing: Q_A = 0 on 'gen' factors and on the extended factor; beta_A = 0 on 'conf' flux factors.
Auxiliary (non-dynamical) fields: P_0 and T_0A (A non-zero).  Constraint rows: e^Q_0 and T_0A (checked nu_0-free).
Dynamical basis (Brown-Dahlen 1310.6360 eq. 117 in our notation):
   hbar_A = n_A P_A + 2 nu_A beta_A   (gauge Q_A = 0),  cbbar_A = q_A^2 beta_A,  thbar_AB = T_AB - beta_A - beta_B.
Result: (A0 + nu_0 A1) z = 0 on the remaining rows; M = -A1_sel^{-1} A0_sel, checked on ALL rows (A0 + A1 M = 0 exactly,
which is the content of the Bianchi identities), then M_x = L M L^{-1} in the hbar/cbbar/thbar basis.
The 4D mass-squared values are the eigenvalues of M_x (Box phi = m^2 phi).
"""
import itertools
import sympy as sp


def select_equations(M, eqs, status, params=None):
    """status: dict factor index -> 'ext' | 'zero' | 'conf' | 'gen'. Returns (rows dict, checks list).
    params (optional): the background/harmonic substitution already applied to eqs; applied to nu_A, s_A in checks."""
    f = M.f
    rows = {}
    checks = []
    params = params or {}

    def nu_of(F):
        return sp.sympify(F.nu).subs(params)
    for A, F in enumerate(f):
        st = status[A]
        if st == 'ext':
            if F.kind == 'flat':
                num = sp.expand(eqs[('radP', A)] + eqs[('fibP', A)])
                qq, rr = sp.div(sp.Poly(num, F.nu), sp.Poly(F.nu, F.nu))
                checks.append(('e^Q_0 = -(radP+fibP)/nu_0 exact division', rr.as_expr() == 0))
                rows[('eP', A)] = eqs[('fibP', A)]
                rows[('eQ', A)] = sp.expand(-qq.as_expr())
            else:
                eP = eqs[('fibP', A)]
                eQ = sp.expand(F.eta * eqs[('fibQ', A)])
                checks.append(('radP = eta eP - nu eQ (factor %s)' % F.name,
                               sp.expand(eqs[('radP', A)] - (F.eta * eP - nu_of(F) * eQ)) == 0))
                checks.append(('radQ = -d eQ (factor %s)' % F.name, sp.expand(eqs[('radQ', A)] + F.d * eQ) == 0))
                rows[('eP', A)] = eP
                rows[('eQ', A)] = eQ
        else:
            eP = eqs[('fibP', A)]
            eQ = sp.expand(F.eta * eqs[('fibQ', A)])
            checks.append(('radP = eta eP - nu eQ (factor %s)' % F.name,
                           sp.expand(eqs[('radP', A)] - (F.eta * eP - nu_of(F) * eQ)) == 0))
            checks.append(('radQ = -d eQ (factor %s)' % F.name, sp.expand(eqs[('radQ', A)] + F.d * eQ) == 0))
            if st == 'gen':
                rows[('eP', A)] = eP
                rows[('eQ', A)] = eQ
            elif st == 'conf':
                rows[('ePc', A)] = sp.expand(eP - sp.sympify(F.s).subs(params) * eQ)
            elif st == 'zero':
                rows[('eP', A)] = eP
    for A, B in itertools.combinations(range(M.N), 2):
        if status[A] != 'zero' and status[B] != 'zero':
            rows[('T', A, B)] = eqs[('T', A, B)]
    for A, F in enumerate(f):
        if F.flux and status[A] != 'zero':
            rows[('mx', A)] = eqs[('mx', A)]
    return rows, checks


def field_substitution(M, status):
    """Zero out absent/gauge-fixed amplitudes. Returns substitution dict and remaining field list (aux first)."""
    f = M.f
    sub = {}
    for A, F in enumerate(f):
        st = status[A]
        if st in ('ext', 'gen', 'conf', 'zero'):
            sub[F.Q] = 0                           # gauge (ext, gen), absorbed (conf), absent (zero)
        if st == 'zero':
            if F.flux:
                sub[F.b] = 0
            for B in range(M.N):
                if B != A:
                    sub[M.Tsym(A, B)] = 0
        if st == 'conf' and F.flux:
            sub[F.b] = 0                           # gauge beta_A = 0
    ext = [A for A in range(M.N) if status[A] == 'ext'][0]
    aux = [f[ext].P] + [M.Tsym(ext, B) for B in range(M.N) if B != ext and status[B] != 'zero']
    dyn = []
    xnames = []
    Lrows = []
    for A, F in enumerate(f):
        if A == ext:
            continue
        dyn.append(F.P)
        xnames.append('hbar_' + F.name)
        if F.flux and status[A] == 'gen':
            dyn.append(F.b)
            xnames.append('cbbar_' + F.name)
    for A, B in itertools.combinations(range(M.N), 2):
        if ext in (A, B):
            continue
        if status[A] != 'zero' and status[B] != 'zero':
            dyn.append(M.Tsym(A, B))
            xnames.append('thbar_' + f[A].name + f[B].name)
    return sub, aux, dyn, xnames


def x_map(M, status, dyn):
    """Matrix L with x = L z (z = dyn fields in the gauge-fixed basis)."""
    f = M.f
    n = len(dyn)
    L = sp.zeros(n, n)
    idx = {s: i for i, s in enumerate(dyn)}
    r = 0
    for A, F in enumerate(f):
        if status[A] == 'ext':
            continue
        L[r, idx[F.P]] = F.n
        if F.flux and status[A] == 'gen':
            L[r, idx[F.b]] = 2 * F.nu
            r += 1
            L[r, idx[F.b]] = F.q ** 2
        r += 1
    for A, B in itertools.combinations(range(M.N), 2):
        if status[A] == 'ext' or status[B] == 'ext':
            continue
        if status[A] != 'zero' and status[B] != 'zero':
            T = M.Tsym(A, B)
            L[r, idx[T]] = 1
            for X in (A, B):
                if f[X].flux and status[X] == 'gen':
                    L[r, idx[f[X].b]] = -1
            r += 1
    return L


def reduce_case(M, eqs, status, params, nu0):
    """params: substitution for curvature/flux/Lambda/nu_A. Returns dict with M_x etc."""
    # consistency checks are only meaningful on the background: substitute the parameters first
    rows, checks = select_equations(M, {kk: sp.expand(v.subs(params)) for kk, v in eqs.items()}, status, params)
    sub, aux, dyn, xnames = field_substitution(M, status)
    ext = [A for A in range(M.N) if status[A] == 'ext'][0]
    R = {k: sp.expand(v.subs(sub).subs(params)) for k, v in rows.items()}
    allf = aux + dyn
    # nu_0 dependence of constraint rows
    cons_keys = [('eQ', ext)] + [('T', min(ext, B), max(ext, B)) for B in range(M.N)
                                 if B != ext and status[B] != 'zero']
    for k in cons_keys:
        checks.append(('constraint row %s is nu_0-free' % (k,), not R[k].has(nu0)))
    # solve constraints for aux
    Cm = sp.Matrix([[sp.expand(R[k]).coeff(s) for s in allf] for k in cons_keys])
    Ca, Cd = Cm[:, :len(aux)], Cm[:, len(aux):]
    detCa = sp.simplify(Ca.det())
    checks.append(('constraint block invertible (det %s)' % sp.factor(detCa), detCa != 0))
    K = -Ca.LUsolve(Cd)                          # aux = K dyn
    other = [k for k in R if k not in cons_keys]
    A0 = sp.zeros(len(other), len(dyn))
    A1 = sp.zeros(len(other), len(dyn))
    hi = False
    for i, k in enumerate(other):
        row = sp.Matrix([[sp.expand(R[k]).coeff(s) for s in allf]])
        red_row = (row[:, :len(aux)] * K + row[:, len(aux):]).applyfunc(sp.expand)
        for j in range(len(dyn)):
            pj = sp.Poly(sp.together(red_row[0, j]).as_numer_denom()[0], nu0)
            den = sp.together(red_row[0, j]).as_numer_denom()[1]
            if den.has(nu0):
                hi = True
            cs = pj.all_coeffs()[::-1]
            if len(cs) > 2:
                hi = True
            A0[i, j] = sp.simplify((cs[0] if len(cs) > 0 else 0) / den)
            A1[i, j] = sp.simplify((cs[1] if len(cs) > 1 else 0) / den)
    checks.append(('reduced rows at most linear in nu_0', not hi))
    # select rows with invertible A1
    n = len(dyn)
    Msol = None
    for comb in itertools.combinations(range(len(other)), n):
        sub1 = A1.extract(list(comb), list(range(n)))
        d = sp.simplify(sub1.det())
        if d != 0:
            Msol = sp.simplify(-sub1.LUsolve(A0.extract(list(comb), list(range(n)))))
            used = comb
            break
    checks.append(('found invertible nu_0-block', Msol is not None))
    resid = sp.simplify(A0 + A1 * Msol)
    checks.append(('A0 + A1 M = 0 on all %d rows (Bianchi consistency)' % len(other), resid == sp.zeros(*resid.shape)))
    L = x_map(M, status, dyn).subs(params)
    Mx = sp.simplify(L * Msol * L.inv())
    return dict(rows=R, checks=checks, aux=aux, dyn=dyn, xnames=xnames, K=K, M=Msol, L=L, Mx=Mx,
                other=other, used=[other[i] for i in used])


def spectrum_polynomial(M, eqs, status, params, nu0):
    """Independent route: gauge-fixed full system (no constraint solving), gcd of all maximal minors in nu_0."""
    rows, _ = select_equations(M, eqs, status)
    sub, aux, dyn, xnames = field_substitution(M, status)
    allf = aux + dyn
    R = [sp.expand(v.subs(sub).subs(params)) for v in rows.values()]
    E = sp.Matrix([[r.coeff(s) for s in allf] for r in R])
    ncol = E.shape[1]
    # each maximal minor is a polynomial in nu_0 of degree <= 2*ncol (entries are at most quadratic in nu_0);
    # compute it exactly by evaluating the rational determinant at 2*ncol+1 integer nodes and interpolating.
    degmax = 2 * ncol
    nodes = list(range(-ncol, ncol + 2))[:degmax + 1]
    Evals = [E.subs(nu0, sp.Integer(z)) for z in nodes]
    g = None
    for comb in itertools.combinations(range(E.shape[0]), ncol):
        vals = [Ev.extract(list(comb), list(range(ncol))).det(method='bareiss') for Ev in Evals]
        if all(v == 0 for v in vals):
            continue
        d = sp.expand(sp.interpolate(list(zip(nodes, vals)), nu0))
        g = d if g is None else sp.gcd(g, d)
    return sp.factor(g) if g is not None else None, E
