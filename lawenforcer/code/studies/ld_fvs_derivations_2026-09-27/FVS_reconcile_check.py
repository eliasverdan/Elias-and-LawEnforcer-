"""FVS_reconcile_check.py -- reconciler's independent checks for Test FVS (Protocol K3).

Part R1 (symbolic): Method A's closed-form scalar matrix Sb and Method B's M_x are the same operator
         (identical entries after reordering, general nu5, nu3, rho), including all special-harmonic reductions.
Part R2 (numerical, independent engine): a gauge-free "null-space" test of the NON-scalar sectors, which neither A
         nor B verified pointwise against the 12D equations (both transcribed Brown-Dahlen with q -> n_j).
         Engine: exact second-order jets (value, gradient, Hessian) of every field component, obtained by running
         sympy-lambdified expressions on a small forward-mode jet class (no finite differences); the FULL nonlinear
         equations  E_MN = R_MN - Tbar_MN,  Max_i = g^{MA} nabla_A F_{i,M N2..}  are then linearised by the complex
         step g -> g + i d h, C -> C + i d dC (d = 1e-30).  Internal tensors are built from ambient polynomial fields
         on R^6 / R^4, pulled back to stereographic coordinates on S^5(a=1) and S^3(b=1/rho).
         For a structure span {s_j} (all components the harmonic can carry, NO gauge fixing) and a trial m2 (plane
         wave e^{kappa.x}, kappa^2 = m2), the columns r_j = (all linearised equation components at 3 random points)
         are stacked; #null singular values = (#gauge directions in the span) + (#physical modes at m2).
         Tested ONLY at rho = 0.77 (comparison value) and only at the comparison labels (plus the rho-blind Killing
         x constant massless check).
Conventions: identical to FVS_A/FVS_B: S = (1/2k^2) Int sqrt(-G)[R - 2 Lam - F5^2/(2 5!) - F3^2/(2 3!)], mostly plus,
  box phi = m2 phi; a = 1, rho = a/b, c5^2 = 8, c3^2 = 4 rho^2, Lam = 8 + 2 rho^2.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, itertools, math, time
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
import sympy as sp

OUT = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)


# =====================================================================================================================
# Part R1: symbolic identity of A's and B's scalar-sector matrices
# =====================================================================================================================
def part_R1():
    say('=' * 116)
    say('R1. Symbolic comparison of the scalar-harmonic matrices of Method A (Sb) and Method B (M_x)')
    say('=' * 116)
    n5, n3, r = sp.symbols('nu5 nu3 rho', positive=True)
    lam5, lam3 = -n5, -n3
    lt = lam5 + lam3
    # A (FVS_A_report 3.4), basis (hb5, hb3, Bb5, Bb3, thb)
    SA = sp.Matrix([
        [-lt - sp.Rational(8, 5) * lam5 + 16, -4 * r**2, -sp.Rational(2, 5) * lam5 * (lam5 + 5), 0, 0],
        [-sp.Rational(48, 5), -lt - sp.Rational(4, 3) * lam3 + sp.Rational(28, 5) * r**2, 0,
         -sp.Rational(2, 3) / r**2 * lam3 * (lam3 + 3 * r**2), 0],
        [sp.Rational(32, 5), 0, -lt + sp.Rational(8, 5) * lam5, 0, 0],
        [0, sp.Rational(8, 3) * r**2, 0, -lt + sp.Rational(4, 3) * lam3, 0],
        # thb row (A 3.4): Sb[thb,hb_s] = -(n_s-1)/n_s ; Sb[thb,Bb_s] = -[2(n_s-1)lam_s/(n_s c_s^2) + 2(n_s-1)/(R_s^2 c_s^2)]
        [-sp.Rational(4, 5), -sp.Rational(2, 3),
         -(2 * 4 * lam5 / (5 * 8) + 2 * 4 / 8), -(2 * 2 * lam3 / (3 * 4 * r**2) + 2 * 2 * r**2 / (4 * r**2)), -lt]])
    # B (FVS_B_report 3.1), basis (hbar5, cbbar5, hbar3, cbbar3, thbar53)
    MB = sp.Matrix([
        [(5 * n3 + 13 * n5 + 80) / 5, -2 * n5 * (n5 - 5) / 5, -4 * r**2, 0, 0],
        [sp.Rational(32, 5), (5 * n3 - 3 * n5) / 5, 0, 0, 0],
        [-sp.Rational(48, 5), 0, (35 * n3 + 15 * n5 + 84 * r**2) / 15, -2 * n3 * (n3 - 3 * r**2) / (3 * r**2), 0],
        [0, 0, 8 * r**2 / 3, -(n3 - 3 * n5) / 3, 0],
        [-sp.Rational(4, 5), (n5 - 5) / 5, -sp.Rational(2, 3), (n3 - 3 * r**2) / (3 * r**2), n3 + n5]])
    perm = [0, 2, 1, 3, 4]    # B order -> A order: A = (hb5, hb3, Bb5, Bb3, thb) = B[(0, 2, 1, 3, 4)]
    MBp = MB.extract(perm, perm)
    diff = sp.simplify(SA - MBp)
    say('  A.Sb - P B.M_x P^T (generic k,l >= 2) =', diff.tolist())
    ok = diff == sp.zeros(5, 5)
    say('  -> entrywise identical, including the thb/thbar row (same sign in A and B):', 'PASS' if ok else 'FAIL')
    # special harmonics: B's printed reduced matrices vs restriction of the generic matrix (drop rows/cols)
    def restrict(M, keep):
        return M.extract(keep, keep)
    cases = {
        '(0,0)': ({n5: 0, n3: 0}, [0, 2], sp.Matrix([[16, -4 * r**2], [-sp.Rational(48, 5), sp.Rational(28, 5) * r**2]])),
        '(1,0)': ({n5: 5, n3: 0}, [0, 2], sp.Matrix([[29, -4 * r**2], [-sp.Rational(48, 5), 5 + sp.Rational(28, 5) * r**2]])),
        '(0,1)': ({n5: 0, n3: 3 * r**2}, [0, 2], sp.Matrix([[16 + 3 * r**2, -4 * r**2], [-sp.Rational(48, 5), sp.Rational(63, 5) * r**2]])),
        '(1,1)': ({n5: 5, n3: 3 * r**2}, [0, 2, 4], sp.Matrix([[29 + 3 * r**2, -4 * r**2, 0], [-sp.Rational(48, 5), 5 + sp.Rational(63, 5) * r**2, 0], [-sp.Rational(4, 5), -sp.Rational(2, 3), 5 + 3 * r**2]])),
    }
    for name, (sb, keep, printed) in cases.items():
        d = sp.simplify(restrict(MB.subs(sb), keep) - printed)
        good = d == sp.zeros(*printed.shape)
        ok &= good
        say('  B special %s: restriction of generic M_x (B basis rows %s) == B printed reduced matrix: %s' % (name, keep, 'PASS' if good else 'FAIL'))
    # (k>=2,0) and (0,l>=2)
    d1 = sp.simplify(restrict(MB.subs(n3, 0), [0, 1, 2]) - sp.Matrix([[(13 * n5 + 80) / 5, -2 * n5 * (n5 - 5) / 5, -4 * r**2], [sp.Rational(32, 5), -3 * n5 / 5, 0], [-sp.Rational(48, 5), 0, n5 + sp.Rational(28, 5) * r**2]]))
    d2 = sp.simplify(restrict(MB.subs(n5, 0), [0, 2, 3]) - sp.Matrix([[n3 + 16, -4 * r**2, 0], [-sp.Rational(48, 5), 7 * (5 * n3 + 12 * r**2) / 15, -2 * n3 * (n3 - 3 * r**2) / (3 * r**2)], [0, 8 * r**2 / 3, -n3 / 3]]))
    g1 = d1 == sp.zeros(3, 3); g2 = d2 == sp.zeros(3, 3)
    ok &= g1 and g2
    say('  B special (k>=2,0), (0,l>=2): restriction == printed:', 'PASS' if (g1 and g2) else 'FAIL')
    # the rho-dependence of the (k,0) block is only through the hb5-hb3 coupling and the hb3 diagonal (formula-level)
    say('  A sealing rule == B special-harmonic rule (drop Bb_s at k_s in {0,1}; thb iff k,l >= 1): identical by the above.')
    # comparison-point spectra from the symbolic matrix (rho = 77/100), B basis, to cross-check both reports' numbers
    rv = sp.Rational(77, 100)
    pts = {(0, 0): [0, 2], (2, 0): [0, 1, 2], (0, 2): [0, 2, 3], (1, 1): [0, 2, 4], (2, 3): [0, 1, 2, 3, 4],
           (3, 1): [0, 1, 2, 4], (4, 4): [0, 1, 2, 3, 4]}
    say('  comparison-point eigenvalues (m2 a^2) from the common matrix, rho = 77/100:')
    for (k, l), keep in pts.items():
        M = restrict(MB.subs({n5: k * (k + 4), n3: l * (l + 2) * r**2}), keep).subs(r, rv)
        ev = sorted([complex(e) for e in np.linalg.eigvals(np.array(M.evalf(30).tolist(), dtype=float))], key=lambda z: z.real)
        say('     (%d,%d): %s' % (k, l, ', '.join('%.8f' % z.real + ('' if abs(z.imag) < 1e-12 else ' +/- %.3gi' % abs(z.imag)) for z in ev)))
    M = restrict(MB.subs({n5: 0, n3: 0}), [0, 2]).subs(r, sp.Float('1.3219063098794765', 30))
    ev = sorted(np.linalg.eigvals(np.array(M.evalf(30).tolist(), dtype=float)).real)
    say('     (0,0) control at rho = 1.3219063098794765: %.10f, %.10f  (fsk 4.13176511110088, 21.653878124654508)' % tuple(ev))
    ok &= abs(ev[0] - 4.13176511110088) < 1e-8 and abs(ev[1] - 21.653878124654508) < 1e-8
    say('R1 overall:', 'PASS' if ok else 'FAIL')
    return ok


# =====================================================================================================================
# Part R2: jet engine
# =====================================================================================================================
D = 12
IX = list(range(0, 4)); IY = list(range(4, 9)); IZ = list(range(9, 12))


class Jet:
    __slots__ = ('v', 'g', 'h')

    def __init__(self, v, g=None, h=None):
        self.v = v
        self.g = np.zeros(D) if g is None else g
        self.h = np.zeros((D, D)) if h is None else h

    def __add__(s, o):
        if isinstance(o, Jet):
            return Jet(s.v + o.v, s.g + o.g, s.h + o.h)
        return Jet(s.v + o, s.g, s.h)
    __radd__ = __add__

    def __neg__(s):
        return Jet(-s.v, -s.g, -s.h)

    def __sub__(s, o):
        return s + (-o)

    def __rsub__(s, o):
        return (-s) + o

    def __mul__(s, o):
        if isinstance(o, Jet):
            og = np.outer(s.g, o.g)
            return Jet(s.v * o.v, s.g * o.v + o.g * s.v, s.h * o.v + o.h * s.v + og + og.T)
        return Jet(s.v * o, s.g * o, s.h * o)
    __rmul__ = __mul__

    def _fn(s, f0, f1, f2):
        return Jet(f0, f1 * s.g, f1 * s.h + f2 * np.outer(s.g, s.g))

    def __truediv__(s, o):
        if isinstance(o, Jet):
            return s * o._fn(1.0 / o.v, -1.0 / o.v**2, 2.0 / o.v**3)
        return s * (1.0 / o)

    def __rtruediv__(s, o):
        return s._fn(1.0 / s.v, -1.0 / s.v**2, 2.0 / s.v**3) * o

    def __pow__(s, n):
        n = float(n)
        if n == 0:
            return Jet(1.0)
        if n == 1:
            return s
        return s._fn(s.v**n, n * s.v**(n - 1), n * (n - 1) * s.v**(n - 2))


def jexp(x):
    if isinstance(x, Jet):
        e = math.exp(x.v)
        return x._fn(e, e, e)
    return math.exp(x)


def jsqrt(x):
    if isinstance(x, Jet):
        r = math.sqrt(x.v)
        return x._fn(r, 0.5 / r, -0.25 / r**3)
    return math.sqrt(x)


def perm_parity(seq):
    seq = list(seq); s = 1
    for i in range(len(seq)):
        while seq[i] != i:
            j = seq[i]; seq[i], seq[j] = seq[j], seq[i]; s = -s
    return s


def sort_sign(idx):
    """sign of the permutation sorting idx (distinct), and the sorted tuple"""
    order = sorted(range(len(idx)), key=lambda q: idx[q])
    return perm_parity(order), tuple(idx[q] for q in order)


class Geometry:
    def __init__(self, rho):
        self.rho = sp.nsimplify(rho)
        self.a = sp.Integer(1); self.b = 1 / self.rho
        self.X = sp.symbols('x0:12')
        self.xs = self.X[0:4]; self.ys = self.X[4:9]; self.zs = self.X[9:12]
        ry = sum(v**2 for v in self.ys); rz = sum(v**2 for v in self.zs)
        self.Om5 = 2 * self.a / (1 + ry); self.Om3 = 2 * self.b / (1 + rz)
        self.u = [self.a * 2 * v / (1 + ry) for v in self.ys] + [self.a * (1 - ry) / (1 + ry)]
        self.w = [self.b * 2 * v / (1 + rz) for v in self.zs] + [self.b * (1 - rz) / (1 + rz)]
        self.c5sq = 8 / self.a**2; self.c3sq = 4 / self.b**2
        self.c5 = sp.sqrt(self.c5sq); self.c3 = sp.sqrt(self.c3sq)
        self.Lam = self.c5sq + self.c3sq / 2
        self.U = sp.symbols('U0:6'); self.W = sp.symbols('W0:4')    # ambient symbols

    # ---- ambient -> sphere helpers ----
    def emb(self, which):
        return (self.u, self.ys, self.Om5, IY, self.U, self.a) if which == 5 else (self.w, self.zs, self.Om3, IZ, self.W, self.b)

    def scalar(self, which, poly):
        e, co, Om, I, A, R = self.emb(which)
        return poly.subs(dict(zip(A, e)), simultaneous=True)

    def oneform(self, which, P):
        """pull back ambient covector field P_A(U) -> dict {(global idx,): expr}"""
        e, co, Om, I, A, R = self.emb(which)
        sub = dict(zip(A, e))
        Pe = [p.subs(sub, simultaneous=True) for p in P]
        return {(I[a],): sp.together(sum(Pe[B] * sp.diff(e[B], co[a]) for B in range(len(e)))) for a in range(len(co))}

    def symtensor(self, which, T):
        """pull back ambient symmetric tensor T_AB(U) -> dict {(i,j): expr} on the sphere"""
        e, co, Om, I, A, R = self.emb(which)
        sub = dict(zip(A, e))
        Te = [[T[A1][B1].subs(sub, simultaneous=True) for B1 in range(len(e))] for A1 in range(len(e))]
        de = [[sp.diff(e[B], co[a]) for B in range(len(e))] for a in range(len(co))]
        out = {}
        for a in range(len(co)):
            for b in range(a, len(co)):
                out[(I[a], I[b])] = sum(Te[A1][B1] * de[a][A1] * de[b][B1] for A1 in range(len(e)) for B1 in range(len(e)))
        return out

    def metric_block(self, which):
        e, co, Om, I, A, R = self.emb(which)
        return {(I[a], I[a]): Om**2 for a in range(len(co))}

    def d(self, form):
        """exterior derivative of a form dict {sorted global idx tuple: expr}"""
        out = {}
        for I, f in form.items():
            for M in range(D):
                if M in I:
                    continue
                df = sp.diff(f, self.X[M])
                if df == 0:
                    continue
                s, J = sort_sign((M,) + I)
                out[J] = out.get(J, 0) + s * df
        return {k: v for k, v in out.items() if v != 0}

    def hodge(self, which, form):
        """sphere Hodge star of a form living purely on sphere 'which' (conformally flat metric Om^2 delta,
        orientation = increasing stereographic index order)"""
        e, co, Om, I, A, R = self.emb(which)
        n = len(co)
        out = {}
        for J, f in form.items():
            r = len(J)
            comp = [q for q in I if q not in J]
            s, K = sort_sign(J + tuple(comp))
            assert K == tuple(I)
            key = tuple(comp)
            out[key] = out.get(key, 0) + s * Om**(n - 2 * r) * f
        return out

    @staticmethod
    def wedge(A_, B_):
        out = {}
        for I, f in A_.items():
            for J, g in B_.items():
                if set(I) & set(J):
                    continue
                s, K = sort_sign(I + J)
                out[K] = out.get(K, 0) + s * f * g
        return out

    @staticmethod
    def scale(form, fac):
        return {k: v * fac for k, v in form.items()}


def compile_exprs(exprs, X):
    if len(exprs) == 0:
        return None
    return sp.lambdify(X, exprs, modules=[{'exp': jexp, 'sqrt': jsqrt}], cse=True)


def eval_jets(f, n, pt):
    """value/grad/Hessian of compiled expressions at the numeric point pt (exact forward-mode jets)"""
    if f is None:
        return []
    args = [Jet(float(pt[q]), np.eye(D)[q].copy(), np.zeros((D, D))) for q in range(D)]
    res = f(*args)
    out = []
    for r in res:
        out.append(r if isinstance(r, Jet) else Jet(float(r)))
    assert len(out) == n
    return out


def jets_of(exprs, X, pt):
    return eval_jets(compile_exprs(exprs, X), len(exprs), pt)


def dense_sym(comp_jets, keys):
    G = np.zeros((D, D)); dG = np.zeros((D, D, D)); ddG = np.zeros((D, D, D, D))
    for (a, b), j in zip(keys, comp_jets):
        for (p, q) in {(a, b), (b, a)}:
            G[p, q] = j.v; dG[:, p, q] = j.g; ddG[:, :, p, q] = j.h
    return G, dG, ddG


def dense_form(comp_jets, keys, rank):
    """potential C (rank r) jets -> field strength F = dC (rank r+1) and its first derivatives, dense antisymmetric"""
    C = np.zeros((D,) * rank); dC = np.zeros((D,) + (D,) * rank); ddC = np.zeros((D, D) + (D,) * rank)
    for I, j in zip(keys, comp_jets):
        for perm in itertools.permutations(range(rank)):
            s = perm_parity(perm)
            T = tuple(I[q] for q in perm)
            C[T] = s * j.v
            dC[(slice(None),) + T] = s * j.g
            ddC[(slice(None), slice(None)) + T] = s * j.h
    F = sum(((-1) ** k) * np.moveaxis(dC, 0, k) for k in range(rank + 1))
    dF = sum(((-1) ** k) * np.moveaxis(ddC, 1, k + 1) for k in range(rank + 1))
    return F, dF


class Engine:
    def __init__(self, geo):
        self.geo = geo
        g = geo
        self.bg_metric = {}
        for m in IX:
            self.bg_metric[(m, m)] = sp.Integer(-1 if m == 0 else 1)
        self.bg_metric.update(g.metric_block(5)); self.bg_metric.update(g.metric_block(3))
        # background field strengths as "potential-free" dense forms: F5 = c5 Om5^5 dy^5, F3 = c3 Om3^3 dz^3
        self.bgF = [(tuple(IY), g.c5 * g.Om5**5, 5), (tuple(IZ), g.c3 * g.Om3**3, 3)]

    def background_arrays(self, pt):
        if not hasattr(self, '_bgc'):
            keys = list(self.bg_metric)
            self._bgc = (keys, compile_exprs([self.bg_metric[k] for k in keys], self.geo.X),
                         [(I, compile_exprs([expr], self.geo.X), n) for I, expr, n in self.bgF])
        keys, fm, ff = self._bgc
        J = eval_jets(fm, len(keys), pt)
        G, dG, ddG = dense_sym(J, keys)
        Fs = []
        for I, f, n in ff:
            j = eval_jets(f, 1, pt)[0]
            F = np.zeros((D,) * n); dF = np.zeros((D,) + (D,) * n)
            for perm in itertools.permutations(range(n)):
                s = perm_parity(perm); T = tuple(I[q] for q in perm)
                F[T] = s * j.v; dF[(slice(None),) + T] = s * j.g
            Fs.append((F, dF))
        return G, dG, ddG, Fs

    def equations(self, bg, pert, dl=1e-30):
        """linearised full equations: returns 1D real array of all independent components"""
        G0, dG0, ddG0, Fs0 = bg
        Gh, dGh, ddGh, dFs = pert
        eps = 1j * dl
        g = G0 + eps * Gh; dg = dG0 + eps * dGh; ddg = ddG0 + eps * ddGh
        gi = np.linalg.inv(g)
        dgi = -np.einsum('ab,qbc,cd->qad', gi, dg, gi)
        Gl = 0.5 * (np.transpose(dg, (1, 0, 2)) + np.transpose(dg, (1, 2, 0)) - dg)        # Gamma_{d b c}
        Gam = np.einsum('ad,dbc->abc', gi, Gl)
        dGl = 0.5 * (np.transpose(ddg, (0, 2, 1, 3)) + np.transpose(ddg, (0, 2, 3, 1)) - ddg)  # d_e Gamma_{d b c}
        dGam = np.einsum('ead,dbc->eabc', dgi, Gl) + np.einsum('ad,edbc->eabc', gi, dGl)
        # write it plainly: R_bc = d_a G^a_bc - d_c G^a_ab + G^a_ad G^d_bc - G^a_cd G^d_ab
        Ric = (np.einsum('aabc->bc', dGam) - np.einsum('caab->bc', dGam)
               + np.einsum('aad,dbc->bc', Gam, Gam) - np.einsum('acd,dab->bc', Gam, Gam))
        That = 2 * self.geo_Lam / (D - 2) * g
        maxw = []
        for (F0, dF0), (F1, dF1), n in zip(Fs0, dFs, (5, 3)):
            F = F0 + eps * F1; dF = dF0 + eps * dF1
            Fu = F
            for ax in range(1, n):
                Fu = np.moveaxis(np.tensordot(gi, Fu, axes=([1], [ax])), 0, ax)
            FF = np.tensordot(F, Fu, axes=(list(range(1, n)), list(range(1, n))))
            F2 = np.tensordot(gi, FF, axes=([0, 1], [0, 1]))
            That = That + FF / (2 * math.factorial(n - 1)) - (n - 1) / (2 * (D - 2) * math.factorial(n)) * F2 * g
            # Maxwell: g^{MA} [d_A F_{M N..} - Gam^B_{AM} F_{B N..} - sum_k Gam^B_{A N_k} F_{M .. B .. }]
            div = np.einsum('am,am...->...', gi, dF)
            gv = np.einsum('am,bam->b', gi, Gam)                       # g^{MA} Gam^B_{AM}
            div = div - np.tensordot(gv, F, axes=([0], [0]))
            Gt = np.einsum('ma,ban->mbn', gi, Gam)                      # g^{MA} Gam^B_{A N}
            for k in range(1, n):
                t = np.tensordot(Gt, F, axes=([0, 1], [0, k]))          # axes: N_k, remaining F axes (1..n-1 without k)
                t = np.moveaxis(t, 0, k - 1)
                div = div - t
            maxw.append(div)
        E = Ric - That
        out = [E[np.triu_indices(D)]]
        for div, n in zip(maxw, (5, 3)):
            idx = [c for c in itertools.combinations(range(D), n - 1)]
            out.append(np.array([div[c] for c in idx]))
        full = np.concatenate(out)
        return full.imag / dl, full.real

    geo_Lam = None


class CompiledStruct:
    def __init__(self, geo, S):
        self.hkeys = list(S.get('h', {}))
        self.hf = compile_exprs([S['h'][k] for k in self.hkeys], geo.X)
        self.forms = []
        for name, rank in (('C4', 4), ('C2', 2)):
            comps = S.get(name, {})
            ks = list(comps)
            self.forms.append((ks, compile_exprs([comps[k] for k in ks], geo.X), rank))

    def at(self, pt):
        J = eval_jets(self.hf, len(self.hkeys), pt)
        Gh, dGh, ddGh = dense_sym(J, self.hkeys)
        dFs = []
        for ks, f, rank in self.forms:
            Jc = eval_jets(f, len(ks), pt)
            dFs.append(dense_form(Jc, ks, rank))
        return Gh, dGh, ddGh, dFs


def null_test(geo, eng, make_structs, m2, npts=3, seed=0, label='', ref=None):
    rng = np.random.default_rng(seed)
    # kappa with kappa^2 = m2 (eta = diag(-1,1,1,1)); random spatial direction
    t = rng.normal() * 0.4
    nhat = rng.normal(size=3); nhat /= np.linalg.norm(nhat)
    s2 = m2 + t**2
    if s2 < 0:
        t = math.sqrt(-m2) * 1.3; s2 = m2 + t**2
    kap = np.concatenate([[t], math.sqrt(s2) * nhat])
    eta = np.diag([-1.0, 1, 1, 1])
    assert abs(kap @ eta @ kap - m2) < 1e-12
    # transverse polarisations: spatial, orthogonal to nhat and to each other (eta-orthogonal to kappa for any m2)
    n1 = rng.normal(size=3); n1 -= (n1 @ nhat) * nhat; n1 /= np.linalg.norm(n1)
    n2 = np.cross(nhat, n1)
    e1 = np.concatenate([[0.0], n1]); e2 = np.concatenate([[0.0], n2])
    structs = make_structs(geo, kap, e1, e2)
    names = list(structs)
    comp = [CompiledStruct(geo, structs[nm]) for nm in names]
    cols = []
    for q in range(npts):
        pt = np.concatenate([rng.normal(size=4) * 0.2, rng.normal(size=5) * 0.45, rng.normal(size=3) * 0.45])
        bg = eng.background_arrays(pt)
        col = []
        for cs in comp:
            lin, zero = eng.equations(bg, cs.at(pt))
            col.append(lin)
        cols.append(np.array(col).T)
        bgres = np.max(np.abs(zero))
    A = np.vstack(cols)
    nrm = np.linalg.norm(A, axis=0)
    # columns are scaled by a structure-intrinsic reference norm (the column norm at the first control value, same
    # seed => same points/directions); a column whose residual vanishes relative to its reference is a null direction
    if ref is None:
        ref = nrm.copy()
    zmask = nrm < 1e-10 * ref
    zero_cols = ['%s(|r|/ref=%.1e)' % (names[j], nrm[j] / ref[j]) for j in range(len(names)) if zmask[j]]
    Ak = A[:, ~zmask] / ref[~zmask]
    sv = np.linalg.svd(Ak, compute_uv=False) if Ak.shape[1] else np.array([1.0])
    nnull = int(np.sum(sv < 1e-9 * max(1.0, sv[0]))) + int(zmask.sum())
    OUT.append(ref)
    return nnull, sv, bgres, zero_cols, names


# ---------------------------------------------------------------------------------------------------------------------
# structure builders
# ---------------------------------------------------------------------------------------------------------------------
def pw(geo, kap):
    return sp.exp(sum(sp.Float(float(kap[m]), 20) * geo.xs[m] for m in range(4)))


def dx(vec):
    return {(m,): sp.Float(float(vec[m]), 20) for m in range(4) if vec[m] != 0}


def one(geo):
    return {(): sp.Integer(1)}


def vec_harm(geo, which, level, variant=0):
    """ambient transverse vector harmonic P_A (tangent, divergence-free, harmonic polynomial of degree 'level')"""
    A = geo.U if which == 5 else geo.W
    N = len(A)
    P = [sp.Integer(0)] * N
    def rot(i, j, h):   # (x_i e_j - x_j e_i) h, h independent of x_i, x_j
        P[j] += A[i] * h; P[i] += -A[j] * h
    if which == 5:
        if level == 1:
            K = [(0, 1, 1), (2, 3, sp.Rational(3, 7)), (1, 4, sp.Rational(-2, 5)), (0, 5, sp.Rational(1, 3))]
            for i, j, c in K: rot(i, j, c)
        elif level == 2:
            rot(0, 1, A[2] + sp.Rational(3, 10) * A[5]); rot(2, 3, sp.Rational(7, 10) * (A[1] - sp.Rational(1, 2) * A[4]))
        elif level == 3:
            rot(0, 1, A[2] * A[3] + sp.Rational(2, 5) * (A[4]**2 - A[5]**2)); rot(3, 4, sp.Rational(1, 2) * A[0] * A[5])
        elif level == 4:
            rot(0, 1, A[2] * A[3] * A[4] + sp.Rational(1, 3) * A[5] * (A[5]**2 - 3 * A[2]**2))
        else:
            raise ValueError
    else:
        if level == 1:
            K = [(0, 1, 1), (2, 3, sp.Rational(-4, 9)), (1, 2, sp.Rational(2, 7)), (0, 3, sp.Rational(1, 5))]
            for i, j, c in K: rot(i, j, c)
        elif level == 2:
            rot(0, 1, A[2] + sp.Rational(3, 5) * A[3]); rot(2, 3, sp.Rational(-1, 2) * A[1] + sp.Rational(1, 4) * A[0])
        elif level == 3:
            rot(0, 1, A[2] * A[3] + sp.Rational(3, 10) * (A[2]**2 - A[3]**2)); rot(2, 3, sp.Rational(2, 5) * A[0] * A[1])
        elif level == 4:
            rot(0, 1, A[2] * A[3] * (A[2] + A[3]) - sp.Rational(1, 3) * (A[2]**3 + A[3]**3) + (A[2]**2 * A[3] + A[2] * A[3]**2) * 0)
        else:
            raise ValueError
    # checks: tangent, divergence-free, harmonic
    assert sp.expand(sum(A[i] * P[i] for i in range(N))) == 0
    assert sp.expand(sum(sp.diff(P[i], A[i]) for i in range(N))) == 0
    for i in range(N):
        assert sp.expand(sum(sp.diff(P[i], A[j], 2) for j in range(N))) == 0
    return P


def scal_harm(geo, which, k):
    e = geo.U if which == 5 else geo.W
    if k == 0: Y = sp.Integer(1)
    elif k == 1: Y = e[0] + sp.Rational(3, 7) * e[1]
    elif k == 2: Y = e[0] * e[1] + sp.Rational(2, 5) * (e[2]**2 - e[-1]**2)
    elif k == 3: Y = e[0] * e[1] * e[2] + sp.Rational(1, 3) * e[0] * (e[0]**2 - 3 * e[-1]**2)
    else: raise ValueError
    assert sp.expand(sum(sp.diff(Y, v, 2) for v in e)) == 0
    return Y


def sym_nabla(geo, which, P):
    """ambient (1/2)(d_A P_B + d_B P_A): pulls back to nabla_(a V_b) on the sphere"""
    A = geo.U if which == 5 else geo.W
    N = len(A)
    return [[(sp.diff(P[j], A[i]) + sp.diff(P[i], A[j])) / 2 for j in range(N)] for i in range(N)]


def add(d1, d2):
    out = dict(d1)
    for k, v in d2.items():
        out[k] = out.get(k, 0) + v
    return out


def hsym_from(dct):
    return {k: v for k, v in dct.items()}


# =====================================================================================================================
def main():
    t00 = time.time()
    allok = part_R1()
    rho = sp.Rational(77, 100)
    geo = Geometry(rho)
    eng = Engine(geo)
    Engine.geo_Lam = float(geo.Lam)
    r2 = float(rho**2)
    results = []

    only = sys.argv[1:] 

    def run(label, maker, masses, controls, expect_extra):
        """masses: list of predicted m2 (each expected to add 'expect_extra[i]' nulls); controls: m2 values not in the spectrum"""
        nonlocal allok
        if only and not any(o in label for o in only):
            return
        say('-' * 116)
        say(label)
        base = None
        rows = []
        ref = None
        for m2 in controls:
            nn, sv, bgres, zc, names = null_test(geo, eng, maker, m2, seed=7, ref=ref)
            if ref is None:
                ref = OUT[-1]
            rows.append(('control', m2, nn, sv))
            base = nn if base is None else base
            say('   control  m2 = %+12.8f : #null = %d   (smallest sv: %s)   structures=%s zero-cols=%s  bg-res %.1e'
                % (m2, nn, np.array2string(sv[-min(len(sv), 5):][::-1], precision=2), len(names), zc, bgres))
        ok = all(r[2] == base for r in rows)
        for m2, ex in zip(masses, expect_extra):
            nn, sv, bgres, zc, names = null_test(geo, eng, maker, m2, seed=7, ref=ref)
            good = (nn == base + ex)
            ok &= good
            say('   predicted m2 = %+12.8f : #null = %d  (= gauge %d + %d expected)  smallest sv: %s zero-cols=%s -> %s'
                % (m2, nn, base, ex, np.array2string(sv[-min(len(sv), 5):][::-1], precision=2), zc, 'PASS' if good else 'FAIL'))
        say('   => %s   [%.0fs]' % ('PASS' if ok else 'FAIL', time.time() - t00))
        allok &= ok
        results.append((label, ok))

    say('\n' + '=' * 116)
    say('R2. Independent 12D null-space checks of the non-scalar sectors, rho = 0.77 (a = 1), plus engine validation')
    say('=' * 116)

    # ---------------- engine validation: scalar sector (2,0), with the tachyonic comparison value -------------------
    def mk_scalar20(geo, kap, e1, e2):
        E = pw(geo, kap)
        Yp = scal_harm(geo, 5, 2); Y = geo.scalar(5, Yp)
        st = {}
        st['h_eta'] = {'h': {(m, m): (-1 if m == 0 else 1) * Y * E for m in IX}}
        st['h_kk'] = {'h': {(m, n): float(kap[m] * kap[n]) * Y * E for m in IX for n in IX if m <= n}}
        dY = {(IY[a],): sp.diff(Y, geo.ys[a]) for a in range(5)}
        st['h_ka'] = {'h': {(m, a[0]): float(kap[m]) * v * E for m in IX for a, v in dY.items()}}
        st['h_gY5'] = {'h': {k: v * Y * E for k, v in geo.metric_block(5).items()}}
        HH = [[sp.diff(Yp, geo.U[i], geo.U[j]) for j in range(6)] for i in range(6)]
        st['h_HY'] = {'h': {k: v * E for k, v in geo.symtensor(5, HH).items()}}
        st['h_gY3'] = {'h': {k: v * Y * E for k, v in geo.metric_block(3).items()}}
        st['C4_sdY'] = {'C4': geo.scale(geo.hodge(5, dY), E)}
        return st
    run('ENGINE VALIDATION  scalar x scalar (2,0): predicted (A = B) -2.78708842, 14.32536146, 43.78196696; gauge 2',
        mk_scalar20, [-2.78708842, 14.32536146, 43.78196696], [5.0, -1.0], [1, 1, 1])

    # ---------------- V-T S^5: vector_S5(2) x const ----------------------------------------------------------------
    def mk_VT5(level, lS3):
        def mk(geo, kap, e1, e2):
            E = pw(geo, kap)
            Y = geo.scalar(3, scal_harm(geo, 3, lS3))
            V = geo.oneform(5, vec_harm(geo, 5, level))
            st = {}
            st['h_eV'] = {'h': {(m, a[0]): float(e1[m]) * v * Y * E for m in IX for a, v in V.items()}}
            sdV = geo.hodge(5, geo.d(V))
            st['C4_e_sdV'] = {'C4': geo.scale(geo.wedge(dx(e1), sdV), Y * E)}
            st['C2_e_V'] = {'C2': geo.scale(geo.wedge(dx(e1), V), Y * E)}       # expected decoupled (no S^3 leg)
            return st
        return mk
    def vt(mu_v, mu_s, c2):
        return sorted([mu_v + mu_s - math.sqrt(c2 * mu_v), mu_v + mu_s + math.sqrt(c2 * mu_v)])
    mv5 = lambda j: (j + 1) * (j + 3)
    mv3 = lambda j: (j + 1)**2 * r2
    ms5 = lambda k: k * (k + 4)
    ms3 = lambda l: l * (l + 2) * r2
    p = vt(mv5(2), 0, 8.0)
    run('V-T  vector_S5(2) x const [label (2,0)]: predicted %s (A = B formula); decoupled C2 = e.dx^V at Hodge %g' % (np.round(p, 8), mv5(2)),
        mk_VT5(2, 0), p + [mv5(2)], [10.0, 20.0], [1, 1, 1])
    p = vt(mv5(1), 0, 8.0)
    run('V-T  Killing_S5 x const [label (1,0), rho-blind]: predicted %s -> massless SO(6) gauge boson + 2c^2' % np.round(p, 8),
        mk_VT5(1, 0), [0.0, p[1], mv5(1)], [4.0, 11.0], [1, 1, 1])
    p = vt(mv5(1), ms3(1), 8.0)
    run('V-T  Killing_S5 x Y1(S3) [label (1,1)]: predicted %s' % np.round(p, 8), mk_VT5(1, 1), p + [mv5(1) + ms3(1)], [4.0, 12.0], [1, 1, 1])
    p = vt(mv5(2), ms3(3), 8.0)
    run('V-T  vector_S5(2) x Y3(S3) [label (2,3)]: predicted %s' % np.round(p, 8), mk_VT5(2, 3), p + [mv5(2) + ms3(3)], [18.0, 30.0], [1, 1, 1])

    # ---------------- V-T S^3 -------------------------------------------------------------------------------------
    def mk_VT3(level, kS5):
        def mk(geo, kap, e1, e2):
            E = pw(geo, kap)
            Y = geo.scalar(5, scal_harm(geo, 5, kS5))
            W = geo.oneform(3, vec_harm(geo, 3, level))
            st = {}
            st['h_eW'] = {'h': {(m, a[0]): float(e1[m]) * v * Y * E for m in IX for a, v in W.items()}}
            sdW = geo.hodge(3, geo.d(W))
            st['C2_e_sdW'] = {'C2': geo.scale(geo.wedge(dx(e1), sdW), Y * E)}
            return st
        return mk
    p = vt(mv3(2), 0, 4 * r2)
    run('V-T  vector_S3(2) x const [label (0,2)]: predicted %s' % np.round(p, 8), mk_VT3(2, 0), p, [3.0, 6.0], [1, 1])
    p = vt(mv3(1), ms5(1), 4 * r2)
    run('V-T  Killing_S3 x Y1(S5) [label (1,1)]: predicted %s' % np.round(p, 8), mk_VT3(1, 1), p, [7.0, 12.0], [1, 1])
    p = vt(mv3(3), ms5(2), 4 * r2)
    run('V-T  vector_S3(3) x Y2(S5) [label (2,3)]: predicted %s' % np.round(p, 8), mk_VT3(3, 2), p, [20.0, 30.0], [1, 1])

    # ---------------- S-TL S^5: vector_S5 x scalar_S3 (4D scalars) ------------------------------------------------
    def mk_STL5(level, lS3):
        def mk(geo, kap, e1, e2):
            E = pw(geo, kap)
            Yp = scal_harm(geo, 3, lS3); Y = geo.scalar(3, Yp)
            P = vec_harm(geo, 5, level)
            V = geo.oneform(5, P)
            dY = {(IZ[i],): sp.diff(Y, geo.zs[i]) for i in range(3)}
            st = {}
            st['h_kV'] = {'h': {(m, a[0]): float(kap[m]) * v * Y * E for m in IX for a, v in V.items()}}
            if level >= 2:
                st['h_nablaV'] = {'h': {k: v * Y * E for k, v in geo.symtensor(5, sym_nabla(geo, 5, P)).items()}}
            st['h_VdY'] = {'h': {(a[0], i[0]): v * w * E for a, v in V.items() for i, w in dY.items()}}
            sdV = geo.hodge(5, geo.d(V))
            st['C4_k_sdV'] = {'C4': geo.scale(geo.wedge(dx(kap), sdV), Y * E)}
            st['C4_sV'] = {'C4': geo.scale(geo.hodge(5, V), Y * E)}
            st['C4_sdV_dY'] = {'C4': geo.scale(geo.wedge(sdV, dY), E)}
            st['C2_k_V'] = {'C2': geo.scale(geo.wedge(dx(kap), V), Y * E)}
            st['C2_dV'] = {'C2': geo.scale(geo.d(V), Y * E)}
            st['C2_V_dY'] = {'C2': geo.scale(geo.wedge(V, dY), E)}
            return st
        return mk
    # decoupled C2 physical scalar (co-exact 2-form on the product built from V x Y) expected at mu_v + mu_s
    p = vt(mv5(1), ms3(1), 8.0)
    run('S-TL Killing_S5 x Y1(S3) [label (1,1)]: A/B list %s; TEST: lower branch (= mu_s) absent at a Killing vector (0 extra), upper present; + decoupled C2 at %g' % (np.round(p, 8), mv5(1) + ms3(1)),
        mk_STL5(1, 1), p + [mv5(1) + ms3(1)], [5.0, 12.0], [0, 1, 1])
    p = vt(mv5(2), ms3(3), 8.0)
    run('S-TL vector_S5(2) x Y3(S3) [label (2,3)]: predicted %s; + decoupled C2 at %g' % (np.round(p, 8), mv5(2) + ms3(3)),
        mk_STL5(2, 3), p + [mv5(2) + ms3(3)], [18.0, 30.0], [1, 1, 1])

    # ---------------- S-TL S^3 ------------------------------------------------------------------------------------
    def mk_STL3(level, kS5):
        def mk(geo, kap, e1, e2):
            E = pw(geo, kap)
            Yp = scal_harm(geo, 5, kS5); Y = geo.scalar(5, Yp)
            P = vec_harm(geo, 3, level)
            W = geo.oneform(3, P)
            dY = {(IY[a],): sp.diff(Y, geo.ys[a]) for a in range(5)}
            st = {}
            st['h_kW'] = {'h': {(m, i[0]): float(kap[m]) * v * Y * E for m in IX for i, v in W.items()}}
            if level >= 2:
                st['h_nablaW'] = {'h': {k: v * Y * E for k, v in geo.symtensor(3, sym_nabla(geo, 3, P)).items()}}
            st['h_dYW'] = {'h': {(a[0], i[0]): v * w * E for a, v in dY.items() for i, w in W.items()}}
            sdW = geo.hodge(3, geo.d(W))
            st['C2_k_sdW'] = {'C2': geo.scale(geo.wedge(dx(kap), sdW), Y * E)}
            st['C2_sW'] = {'C2': geo.scale(geo.hodge(3, W), Y * E)}
            st['C2_dY_sdW'] = {'C2': geo.scale(geo.wedge(dY, sdW), E)}
            return st
        return mk
    p = vt(mv3(1), ms5(1), 4 * r2)
    run('S-TL Killing_S3 x Y1(S5) [label (1,1)]: A/B list %s; TEST: lower branch absent (0 extra), upper present' % np.round(p, 8), mk_STL3(1, 1), p, [7.0, 12.0], [0, 1])
    p = vt(mv3(1), ms5(3), 4 * r2)
    run('S-TL Killing_S3 x Y3(S5) [label (3,1)]: A/B list %s; TEST: lower branch absent (0 extra), upper present' % np.round(p, 8), mk_STL3(1, 3), p, [18.0, 30.0], [0, 1])
    p = vt(mv3(3), ms5(2), 4 * r2)
    run('S-TL vector_S3(3) x Y2(S5) [label (2,3)]: predicted %s' % np.round(p, 8), mk_STL3(3, 2), p, [20.0, 30.0], [1, 1])

    # ---------------- S-TT': vector_S5 x vector_S3 ---------------------------------------------------------------
    def mk_STTp(l5, l3):
        def mk(geo, kap, e1, e2):
            E = pw(geo, kap)
            V = geo.oneform(5, vec_harm(geo, 5, l5)); W = geo.oneform(3, vec_harm(geo, 3, l3))
            st = {}
            st['h_VW'] = {'h': {(a[0], i[0]): v * w * E for a, v in V.items() for i, w in W.items()}}
            st['C4_sdV_W'] = {'C4': geo.scale(geo.wedge(geo.hodge(5, geo.d(V)), W), E)}
            st['C2_V_sdW'] = {'C2': geo.scale(geo.wedge(V, geo.hodge(3, geo.d(W))), E)}
            return st
        return mk
    def sttp(m5, m3):
        s = math.sqrt(8.0 * m5 + 4 * r2 * m3)
        return sorted([m5 + m3 - s, m5 + m3, m5 + m3 + s])
    p = sttp(mv5(1), mv3(1))
    run("S-TT' Killing_S5 x Killing_S3 [label (1,1)]: predicted %s" % np.round(p, 8), mk_STTp(1, 1), p, [6.0, 14.0], [1, 1, 1])
    p = sttp(mv5(2), mv3(3))
    run("S-TT' vector_S5(2) x vector_S3(3) [label (2,3)]: predicted %s" % np.round(p, 8), mk_STTp(2, 3), p, [18.0, 30.0], [1, 1, 1])

    # ---------------- S-TT: TT tensor x scalar (Hopf squashing of S^5, and of S^3) --------------------------------
    def mk_TT(which, lother):
        def mk(geo, kap, e1, e2):
            E = pw(geo, kap)
            A = geo.U if which == 5 else geo.W
            N = len(A)
            J = sp.zeros(N, N)
            for i in range(0, N, 2):
                J[i, i + 1] = 1; J[i + 1, i] = -1
            eta_ = [sum(J[i, j] * A[j] for j in range(N)) for i in range(N)]
            R2 = 1 if which == 5 else float(geo.b**2)
            n = N - 1
            T = [[eta_[i] * eta_[j] for j in range(N)] for i in range(N)]
            Tp = geo.symtensor(which, T)
            gblk = geo.metric_block(which)
            Rsq = geo.a**2 if which == 5 else geo.b**2
            other = 3 if which == 5 else 5
            Y = geo.scalar(other, scal_harm(geo, other, lother))
            h = {k: (v - (Rsq / n) * gblk.get(k, 0)) * Y * E for k, v in Tp.items()}
            return {'h_Hopf': {'h': h}}
        return mk
    run('S-TT Hopf squashing TT_S5(2) x const [label (2,0)]: predicted 12 (rho-blind)', mk_TT(5, 0), [12.0], [10.0, 14.0], [1])
    run('S-TT Hopf squashing TT_S5(2) x Y3(S3) [label (2,3)]: predicted %.8f' % (12 + ms3(3)), mk_TT(5, 3), [12 + ms3(3)], [18.0, 24.0], [1])
    run('S-TT Hopf TT_S3(2) x const [label (0,2)]: predicted %.8f' % (8 * r2), mk_TT(3, 0), [8 * r2], [3.0, 6.0], [1])

    # ---------------- spin-2 and V-L -----------------------------------------------------------------------------
    def mk_T2(k, l):
        def mk(geo, kap, e1, e2):
            E = pw(geo, kap)
            Y = geo.scalar(5, scal_harm(geo, 5, k)) * geo.scalar(3, scal_harm(geo, 3, l))
            eps = np.outer(e1, e2) + np.outer(e2, e1)
            return {'h_spin2': {'h': {(m, n): float(eps[m, n]) * Y * E for m in IX for n in IX if m <= n}}}
        return mk
    run('T2 massive spin-2 on Y2(S5) Y3(S3) [label (2,3)]: predicted %.8f' % (ms5(2) + ms3(3)), mk_T2(2, 3), [ms5(2) + ms3(3)], [18.0, 24.0], [1])

    def mk_VL(k, l):
        def mk(geo, kap, e1, e2):
            E = pw(geo, kap)
            Y5 = geo.scalar(5, scal_harm(geo, 5, k)); Y3 = geo.scalar(3, scal_harm(geo, 3, l))
            Y = Y5 * Y3
            st = {}
            st['h_ek'] = {'h': {(m, n): float(e1[m] * kap[n] + kap[m] * e1[n]) * Y * E for m in IX for n in IX if m <= n}}
            st['h_e_dY5'] = {'h': {(m, IY[a]): float(e1[m]) * sp.diff(Y5, geo.ys[a]) * Y3 * E for m in IX for a in range(5)}}
            st['h_e_dY3'] = {'h': {(m, IZ[i]): float(e1[m]) * sp.diff(Y3, geo.zs[i]) * Y5 * E for m in IX for i in range(3)}}
            return st
        return mk
    run('V-L 4D vector on Y1(S5) Y1(S3) [label (1,1)]: predicted %.8f (+ 1 gauge: xi_mu = e_mu Y)' % (ms5(1) + ms3(1)),
        mk_VL(1, 1), [ms5(1) + ms3(1)], [4.0, 9.0], [1])

    say('\n' + '=' * 116)
    say('SUMMARY')
    for lab, ok in results:
        say('  %-6s %s' % ('PASS' if ok else 'FAIL', lab[:100]))
    say('RECONCILE CHECK overall:', 'PASS' if allok else 'FAIL', ' [%.0fs]' % (time.time() - t00))


if __name__ == '__main__':
    main()
