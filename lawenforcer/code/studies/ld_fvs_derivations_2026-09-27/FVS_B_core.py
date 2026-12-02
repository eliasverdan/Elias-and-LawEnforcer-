"""FVS_B_core.py -- Method B engine: direct linearisation of the full nonlinear D-dimensional field equations
of  S = (1/2k^2) Int sqrt(-G) [ R - 2 Lambda - sum_A F_A^2 / (2 p_A!) ]  on a cohomogeneity ansatz.

GEOMETRY (all factors treated uniformly)
  M = X_0 x X_1 x ... x X_{N-1};  factor X_A has dimension n_A and, in "polar" form,
      g_A = eta_A dr_A^2 + w_A(r_A)^2 ghat_A ,   ghat_A = unit metric of curvature kappa_A on the (n_A - 1)-dim orbit,
  eta_A = -1 for the extended (Lorentzian) factor (r = t), +1 for spheres (r = proper polar distance a*theta).
      flat M^p : w = 1, kappa = 0, s = 0            (orbit R^{p-1})
      dS_p     : w = L cosh(t/L), kappa = +1, s = -1/L^2
      AdS_p    : w = L sin(t/L),  kappa = -1, s = +1/L^2   (open slicing)
      S^n(a)   : w = a sin(r/a),  kappa = +1, s = +1/a^2
  Rules used symbolically: w'' = -s w,  w'^2 = eta kappa - s w^2.  C_A = w_A'/w_A.
  The whole metric is a multiply warped product over the N-dim base (r_0,...,r_{N-1}) with flat background base
  metric diag(eta_A); the Ricci tensor is computed from the multiply-warped formula validated in FVS_B_ricci_check.py.

FLUXES  F_A = q_A vol(X_A) on selected sphere factors (a p_A = n_A form).  Potential C_A = c_A(r) vol(ghat_A) with
  d_{r_A} cbar_A = q_A w_A^{n_A - 1};  F_A = dc_A ^ vol(ghat_A).  (Only dc enters.)

FIELD EQUATIONS (trace-reversed; fsk_run.py and Brown-Dahlen 1310.6360 eq. 6 use the same normalisation)
  E_MN = R_MN - 2 Lambda/(D-2) g_MN - sum_A 1/(2 (p_A-1)!) [ F_A M.. F_A N^.. - (p_A-1)/(p_A (D-2)) g_MN F_A^2 ] = 0,
  Maxwell_A = d_a ( sqrt|g_base| prod_B w-factors  e^{-2 d_A phi_A} g^{ab} d_b c_A ) = 0 ,  d_A = n_A - 1.

PERTURBATION (scalar-harmonic sector, one harmonic Psi = prod_A F_A(r_A))
  Mode functions: F_A'' = -d_A C_A F_A' - nu_A F_A.  For spheres nu_A = k(k+n_A-1)/a^2 (the -Laplacian eigenvalue);
  for the extended factor nu_0 = m^2 in the convention Box phi = m^2 phi (mostly plus), i.e. the 4D mass squared.
  Metric: h|_{A-block} = P_A g_A Psi + Q_A nabla_A nabla_A Psi ,   h|_{A,B-mixed} = T_AB nabla_A nabla_B Psi
          i.e. base components h_{r_A r_A} = P_A eta_A Psi + Q_A d_A^2 Psi,  h_{r_A r_B} = T_AB d_A d_B Psi,
          orbit (fibre) components  delta(w_A^2) / w_A^2 = P_A Psi + eta_A Q_A C_A d_A Psi.
  Forms:  delta c_A = q_A beta_A w_A^{d_A} d_A Psi     (delta C_A = q_A beta_A *_A d_A Psi).
  Gauge (diffeo xi = X_A d_A Psi on factor A, plus the induced i_xi F): dQ_A = 2 X_A, dT_AB = X_A + X_B, dbeta_A = X_A.
  Gauge-invariant combinations (Brown-Dahlen eq. 117 translated):
      hbar_A = n_A P_A - nu_A Q_A + 2 nu_A beta_A ,  cbbar_A = q_A^2 (beta_A - Q_A/2) ,  thbar_AB = T_AB - beta_A - beta_B.

EXTRACTION  After substitution, each equation is a sum over monomials prod_A (F_A or F_A') with coefficients that must be
  (fixed background function) x (constant linear form in the amplitudes).  The constants are the algebraic equations:
    fibP_A : coefficient of Psi in E_fibre_A / g            (= e^P_A)
    fibQ_A : coefficient of C_A d_A Psi in E_fibre_A / g     (= eta_A e^Q_A)   [spheres/curved factors only]
    radP_A : coefficient of Psi in E_{r_A r_A}              (= eta_A e^P_A - nu_A e^Q_A)
    radQ_A : coefficient of C_A d_A Psi in E_{r_A r_A}       (= -d_A e^Q_A)
    T_AB   : coefficient of d_A d_B Psi in E_{r_A r_B}
    MX_A   : Maxwell_A / (q_A prod_{B != A} w_B^{d_B})  coefficient of d_A Psi
  Every other monomial coefficient must vanish identically; the code checks this (structure check).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import itertools
import sympy as sp


class Factor:
    def __init__(self, name, n, eta, kind, flux=False):
        self.name, self.n, self.eta, self.kind, self.flux = name, n, eta, kind, flux
        self.d = n - 1
        i = name
        self.w = sp.Symbol('w_' + i, positive=True)
        self.wp = sp.Symbol('wp_' + i)
        self.F = sp.Symbol('F_' + i)
        self.Fp = sp.Symbol('Fp_' + i)
        self.nu = sp.Symbol('nu_' + i)
        self.s = sp.Symbol('s_' + i)            # curvature parameter (value substituted later)
        self.q = sp.Symbol('q_' + i, positive=True)
        self.P = sp.Symbol('P_' + i)
        self.Q = sp.Symbol('Q_' + i)
        self.b = sp.Symbol('b_' + i)
        if kind == 'flat':
            self.kappa = 0
        elif kind == 'dS':
            self.kappa = 1
        elif kind == 'AdS':
            self.kappa = -1
        elif kind == 'sphere':
            self.kappa = 1
        else:
            raise ValueError(kind)


class Model:
    def __init__(self, factors, D=None):
        self.f = factors
        self.N = len(factors)
        self.Dim = sum(F.n for F in factors) if D is None else D
        self.Lam = sp.Symbol('Lambda')
        self.T = {}
        for A, B in itertools.combinations(range(self.N), 2):
            self.T[(A, B)] = sp.Symbol('T_%s%s' % (factors[A].name, factors[B].name))
        self.Psi = sp.Mul(*[F.F for F in factors])
        # flat factor: w = 1 exactly
        self.flatsub = {}
        for F in factors:
            if F.kind == 'flat':
                self.flatsub.update({F.w: 1, F.wp: 0, F.s: 0})

    # ------------------------------------------------------------------ derivation d/dr_A on the symbol ring
    def D(self, A, e):
        F = self.f[A]
        if F.kind == 'flat':
            rules = {F.F: F.Fp, F.Fp: -F.nu * F.F}
        else:
            rules = {F.w: F.wp, F.wp: -F.s * F.w, F.F: F.Fp, F.Fp: -F.d * F.wp / F.w * F.Fp - F.nu * F.F}
        return sum(sp.diff(e, sym) * val for sym, val in rules.items())

    def red(self, e):
        """Expand and reduce wp_A^2 -> eta kappa - s w^2."""
        e = sp.expand(e.subs(self.flatsub))
        for F in self.f:
            if F.kind == 'flat':
                continue
            if not e.has(F.wp):
                continue
            out = 0
            for term in sp.Add.make_args(e):
                c, k = term.as_coeff_exponent(F.wp)
                k = int(k)
                if k >= 2:
                    c = c * sp.expand((F.eta * F.kappa - F.s * F.w ** 2) ** (k // 2))
                    k = k % 2
                out += c * F.wp ** k
            e = sp.expand(out)
        return e

    def Tsym(self, A, B):
        return self.T[(min(A, B), max(A, B))]

    # ------------------------------------------------------------------ build all equations to first order
    def build(self):
        N, f = self.N, self.f
        red, D = self.red, self.D
        eta = [F.eta for F in f]
        Psi = self.Psi
        dPsi = [D(A, Psi) for A in range(N)]
        # first-order base metric perturbation
        h = [[0] * N for _ in range(N)]
        for A in range(N):
            h[A][A] = red(f[A].P * eta[A] * Psi + f[A].Q * D(A, dPsi[A]))
            for B in range(A + 1, N):
                v = red(self.Tsym(A, B) * D(B, dPsi[A]))
                h[A][B] = v
                h[B][A] = v
        C = [0 if F.kind == 'flat' else F.wp / F.w for F in f]
        dlt = [red(f[A].P * Psi + eta[A] * f[A].Q * C[A] * dPsi[A]) for A in range(N)]
        # inverse metric, sqrt det (first order parts)
        gi1 = [[-eta[a] * eta[b] * h[a][b] for b in range(N)] for a in range(N)]
        sg1 = sum(eta[a] * h[a][a] for a in range(N)) / 2
        # Christoffel (first order only; background base is flat)
        G1 = [[[red(eta[c] * (D(a, h[c][b]) + D(b, h[c][a]) - D(c, h[a][b])) / 2) for b in range(N)]
               for a in range(N)] for c in range(N)]
        RB1 = [[0] * N for _ in range(N)]
        for a in range(N):
            for b in range(a, N):
                v = sum(D(c, G1[c][a][b]) - D(b, G1[c][c][a]) for c in range(N))
                RB1[a][b] = RB1[b][a] = red(v)
        # warps phi_A = ln w_A + eps delta_A/2
        dphi0 = [[C[A] if a == A else 0 for a in range(N)] for A in range(N)]
        dphi1 = [[red(D(a, dlt[A]) / 2) for a in range(N)] for A in range(N)]
        H0 = [[[red(D(A, C[A])) if (a == A and b == A) else 0 for b in range(N)] for a in range(N)] for A in range(N)]
        H1 = [[[red(D(a, D(b, dlt[A])) / 2 - G1[A][a][b] * C[A]) for b in range(N)] for a in range(N)]
              for A in range(N)]

        def inner(u0, u1, v0, v1):
            z = sum(eta[a] * u0[a] * v0[a] for a in range(N))
            o = sum(eta[a] * (u0[a] * v1[a] + u1[a] * v0[a]) for a in range(N))
            o += sum(gi1[a][b] * u0[a] * v0[b] for a in range(N) for b in range(N))
            return red(z), red(o)

        lap0 = [red(sum(eta[a] * H0[A][a][a] for a in range(N))) for A in range(N)]
        lap1 = [red(sum(eta[a] * H1[A][a][a] for a in range(N)) +
                    sum(gi1[a][b] * H0[A][a][b] for a in range(N) for b in range(N))) for A in range(N)]
        S0 = [sum(f[B].d * dphi0[B][a] for B in range(N)) for a in range(N)]
        S1 = [sum(f[B].d * dphi1[B][a] for B in range(N)) for a in range(N)]
        # Ricci
        R0 = [[0] * N for _ in range(N)]
        R1 = [[0] * N for _ in range(N)]
        for a in range(N):
            for b in range(a, N):
                z = -sum(f[A].d * (H0[A][a][b] + dphi0[A][a] * dphi0[A][b]) for A in range(N))
                o = RB1[a][b] - sum(f[A].d * (H1[A][a][b] + dphi0[A][a] * dphi1[A][b] + dphi1[A][a] * dphi0[A][b])
                                    for A in range(N))
                R0[a][b] = R0[b][a] = red(z)
                R1[a][b] = R1[b][a] = red(o)
        Rf0, Rf1 = [], []
        for A in range(N):
            F = f[A]
            i0, i1 = inner(dphi0[A], dphi1[A], S0, S1)
            if F.kind == 'flat':
                k0, k1 = 0, 0
            else:
                k0 = F.kappa * (F.d - 1) / F.w ** 2
                k1 = -k0 * dlt[A]
            Rf0.append(red(k0 - lap0[A] - i0))
            Rf1.append(red(k1 - lap1[A] - i1))
        # fluxes
        Dm2 = self.Dim - 2
        flux = [A for A in range(N) if f[A].flux]
        dc0, dc1, X0, X1, ew0, ew1 = {}, {}, {}, {}, {}, {}
        for A in flux:
            F = f[A]
            dc0[A] = [F.q * F.w ** F.d if a == A else 0 for a in range(N)]
            dcA = F.q * F.b * F.w ** F.d * dPsi[A]
            dc1[A] = [red(D(a, dcA)) for a in range(N)]
            ew0[A] = F.w ** (-2 * F.d)
            ew1[A] = red(-2 * F.d * dlt[A] / 2 * ew0[A])      # e^{-2 d phi} first order
            n0, n1 = inner(dc0[A], dc1[A], dc0[A], dc1[A])
            X0[A] = red(ew0[A] * n0)
            X1[A] = red(ew0[A] * n1 + ew1[A] * n0)
        Lam = self.Lam
        E0, E1 = {}, {}
        g0 = [[eta[a] if a == b else 0 for b in range(N)] for a in range(N)]
        for a in range(N):
            for b in range(a, N):
                z = R0[a][b] - 2 * Lam / Dm2 * g0[a][b]
                o = R1[a][b] - 2 * Lam / Dm2 * h[a][b]
                for A in flux:
                    dA = f[A].d
                    z -= sp.Rational(1, 2) * ew0[A] * dc0[A][a] * dc0[A][b] - sp.Rational(dA, 2 * Dm2) * X0[A] * g0[a][b]
                    o -= (sp.Rational(1, 2) * (ew1[A] * dc0[A][a] * dc0[A][b] +
                                               ew0[A] * (dc1[A][a] * dc0[A][b] + dc0[A][a] * dc1[A][b]))
                          - sp.Rational(dA, 2 * Dm2) * (X1[A] * g0[a][b] + X0[A] * h[a][b]))
                E0[('rad', a, b)] = red(z)
                E1[('rad', a, b)] = red(o)
        for B in range(N):
            z = Rf0[B] - 2 * Lam / Dm2
            o = Rf1[B]
            for A in flux:
                dA = f[A].d
                z -= (sp.Rational(1, 2) if A == B else 0) * X0[A] - sp.Rational(dA, 2 * Dm2) * X0[A]
                o -= (sp.Rational(1, 2) if A == B else 0) * X1[A] - sp.Rational(dA, 2 * Dm2) * X1[A]
            E0[('fib', B)] = red(z)
            E1[('fib', B)] = red(o)
        for A in flux:
            F = f[A]
            # weight W = sqrt|g| prod_B e^{d_B phi_B} e^{-2 d_A phi_A}
            W0 = sp.Mul(*[f[B].w ** f[B].d for B in range(N)]) * ew0[A]
            W1 = W0 * (sg1 + sum(f[B].d * dlt[B] / 2 for B in range(N))) + \
                sp.Mul(*[f[B].w ** f[B].d for B in range(N)]) * ew1[A]
            W1 = red(W1)
            J0 = [W0 * eta[a] * dc0[A][a] for a in range(N)]
            J1 = [red(W1 * eta[a] * dc0[A][a] + W0 * (eta[a] * dc1[A][a] + sum(gi1[a][b] * dc0[A][b] for b in range(N))))
                  for a in range(N)]
            E0[('mx', A)] = red(sum(D(a, J0[a]) for a in range(N)))
            E1[('mx', A)] = red(sum(D(a, J1[a]) for a in range(N)))
        self.E0, self.E1 = E0, E1
        self.C = C
        self.dPsi = dPsi
        return E0, E1

    # ------------------------------------------------------------------ monomial extraction
    def monomial(self, which):
        """which: set of factor indices carrying F' instead of F."""
        return sp.Mul(*[(F.Fp if A in which else F.F) for A, F in enumerate(self.f)])

    def coeff(self, e, which):
        """Coefficient of the monomial prod (F or F') in e (e linear in each factor's pair)."""
        c = sp.expand(e)
        for A, F in enumerate(self.f):
            if A in which:
                c = sp.expand(c).coeff(F.Fp)
            else:
                c = sp.expand(c).coeff(F.F)
        return sp.expand(c)

    def extract(self):
        """Return dict of algebraic equations and a list of structure-check failures."""
        f, N = self.f, self.N
        eqs = {}
        bad = []
        allsubsets = [set(s) for r in range(N + 1) for s in itertools.combinations(range(N), r)]
        wsyms = set()
        for F in f:
            if F.kind != 'flat':
                wsyms |= {F.w, F.wp}

        def const(c, label):
            c = sp.expand(c)
            if c.free_symbols & wsyms:
                bad.append((label, 'non-constant', c))
            return c
        for B in range(N):
            e = self.E1[('fib', B)]
            for S in allsubsets:
                c = self.coeff(e, S)
                if S == set():
                    eqs[('fibP', B)] = const(c, ('fibP', B))
                elif S == {B} and f[B].kind != 'flat':
                    eqs[('fibQ', B)] = const(sp.expand(c / self.C[B]), ('fibQ', B))
                elif c != 0:
                    bad.append((('fib', B), S, c))
            e = self.E1[('rad', B, B)]
            for S in allsubsets:
                c = self.coeff(e, S)
                if S == set():
                    eqs[('radP', B)] = const(c, ('radP', B))
                elif S == {B}:
                    if f[B].kind == 'flat':
                        if c != 0:
                            bad.append((('rad', B, B), S, c))
                    else:
                        eqs[('radQ', B)] = const(sp.expand(c / self.C[B]), ('radQ', B))
                elif c != 0:
                    bad.append((('rad', B, B), S, c))
        for A, B in itertools.combinations(range(N), 2):
            e = self.E1[('rad', A, B)]
            for S in allsubsets:
                c = self.coeff(e, S)
                if S == {A, B}:
                    eqs[('T', A, B)] = const(c, ('T', A, B))
                elif c != 0:
                    bad.append((('rad', A, B), S, c))
        for A in range(N):
            if not f[A].flux:
                continue
            norm = f[A].q * sp.Mul(*[f[B].w ** f[B].d for B in range(N) if B != A])
            e = sp.expand(self.E1[('mx', A)] / norm)
            e = self.red(e)
            for S in allsubsets:
                c = self.coeff(e, S)
                if S == {A}:
                    eqs[('mx', A)] = const(c, ('mx', A))
                elif c != 0:
                    bad.append((('mx', A), S, c))
        return eqs, bad

    def amplitudes(self):
        f = self.f
        amps = []
        for F in f:
            amps += [F.P, F.Q]
        amps += [self.T[k] for k in sorted(self.T)]
        amps += [F.b for F in f if F.flux]
        return amps

    def gauge_vectors(self):
        """List of dicts amplitude -> shift, one per factor."""
        out = []
        for A, F in enumerate(self.f):
            g = {F.Q: 2}
            for B in range(self.N):
                if B != A:
                    g[self.Tsym(A, B)] = 1
            if F.flux:
                g[F.b] = 1
            out.append(g)
        return out
