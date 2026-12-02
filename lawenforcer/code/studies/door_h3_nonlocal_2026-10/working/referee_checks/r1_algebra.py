"""Referee check R1 (independent of h3_checks.py): L1, L2, L3b, L3c re-derived, plus three items the NOTE does
not check: (Z) multipliers supported at k = 0 (polynomial x-space kernels) are excluded by gauge invariance,
(X) the x-space form of the E1 term, (S) the static responses of E and E1 vanish.

Conventions: eta = diag(-1,1,1,1); k, h, F, xi carry lower indices; x-space coordinates z^mu carry upper indices.
Fourier d_a -> k_a with the factors of i dropped (every identity below is homogeneous).
Run: python r1_algebra.py > r1_algebra_output.txt
"""
import itertools

import sympy as sp

ETA = sp.diag(-1, 1, 1, 1)
RES = []


def rep(name, ok, detail=''):
    RES.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  | {detail}" if detail else ''), flush=True)


def symmat(prefix):
    s = sp.symbols(f'{prefix}0:10')
    idx = {}
    n = 0
    for a in range(4):
        for b in range(a, 4):
            idx[(a, b)] = idx[(b, a)] = n
            n += 1
    return sp.Matrix(4, 4, lambda a, b: s[idx[(a, b)]]), s, idx


def dot(a, b):
    return (a.T * ETA * b)[0, 0]


def hk(h, k):
    return h * ETA * k


def tr(h):
    return (ETA * h).trace()


def wedge(a, b):
    return a * b.T - b * a.T


def eps2(a, b):
    """(eps(a,b))_cd = eps_cdef a^e b^f, upper indices raised with eta (sympy LeviCivita, eps_0123 = +1)."""
    au, bu = ETA * a, ETA * b
    return sp.Matrix(4, 4, lambda c, d: sum(sp.LeviCivita(c, d, e, f) * au[e] * bu[f]
                                             for e in range(4) for f in range(4)))


def three(k, F):
    return sp.Matrix([sp.expand(k[a] * F[b, c] + k[b] * F[c, a] + k[c] * F[a, b])
                      for a, b, c in itertools.combinations(range(4), 3)])


def zero(M):
    return all(sp.simplify(x) == 0 for x in M)


# ------------------------------------------------------------------------------------------------ L1 in x-space
X = sp.symbols('t x y z')
xi = [sp.Function(f'xi{a}')(*X) for a in range(4)]
hf = [[None] * 4 for _ in range(4)]
for a in range(4):
    for b in range(a, 4):
        hf[a][b] = hf[b][a] = sp.Function(f'h{a}{b}')(*X)


def dd(f, a):
    return sp.diff(f, X[a])


def V(h):
    trh = sum(ETA[a, a] * h[a][a] for a in range(4))
    return [sum(ETA[b, b] * dd(h[a][b], b) for b in range(4)) - sp.Rational(1, 2) * dd(trh, a) for a in range(4)]


hg = [[hf[a][b] + dd(xi[b], a) + dd(xi[a], b) for b in range(4)] for a in range(4)]
box = lambda f: sum(ETA[c, c] * dd(dd(f, c), c) for c in range(4))
ok = all(sp.simplify(V(hg)[a] - V(hf)[a] - box(xi[a])) == 0 for a in range(4))
rep('R-L1 x-space with undefined functions: V_a[h + d_a xi_b + d_b xi_a] = V_a[h] + box xi_a', ok)

# ------------------------------------------------------------------------------------------------ L2 (BPR formula)
k = sp.Matrix(sp.symbols('k0:4'))
q = sp.Matrix(sp.symbols('q0:4'))       # xi in Fourier space
H, Hs, Hidx = symmat('H')
k2 = dot(k, k)
G = k * q.T + q * k.T
c1, c2, c3 = sp.symbols('c1 c2 c3')
A1 = lambda h: c1 * k * tr(h) + c2 * k * dot(k, hk(h, k)) + c3 * hk(h, k)
dA = sp.expand(A1(H + G) - A1(H))
expected = (2 * c1 + 2 * c2 * k2 + c3) * dot(k, q) * k + c3 * k2 * q
F1 = wedge(k, A1(H))
rep('R-L2 gauge variation of c1 k trh + c2 k khk + c3 hk is (2c1 + 2c2 k^2 + c3)(k.xi) k + c3 k^2 xi, and '
    'k ^ A = c3 k ^ (hk)', zero(dA - expected) and zero(F1 - c3 * wedge(k, hk(H, k))))

# ------------------------------------------------------------------------------------------------ L3b, L3c
P = lambda h, kk=k: wedge(kk, hk(h, kk))
Q = lambda h, kk=k: eps2(kk, hk(h, kk))
okP = zero(sp.expand(P(H + G) - P(H) - k2 * wedge(k, q)))
okQ = zero(sp.expand(Q(H + G) - Q(H) - k2 * eps2(k, q)))
# pointwise independence of P(k), Q(k) as maps, and of k^xi, eps(k,xi), at random non-null and null k
def map_matrix(Mfun, kk):
    cols = []
    for (a, b) in [(a, b) for a in range(4) for b in range(a, 4)]:
        E = sp.zeros(4, 4)
        E[a, b] = E[b, a] = 1
        F = Mfun(E, kk)
        cols.append([F[i, j] for i, j in itertools.combinations(range(4), 2)])
    return sp.Matrix(cols).T          # 6 x 10
ks = {'timelike': sp.Matrix([-2, 1, 0, 1]), 'spacelike': sp.Matrix([1, 2, -1, 3]), 'null': sp.Matrix([-3, 1, 2, 2])}
indep = {}
for name, kk in ks.items():
    MP, MQ = map_matrix(P, kk), map_matrix(Q, kk)
    r = sp.Matrix.hstack(MP.reshape(60, 1), MQ.reshape(60, 1)).rank()
    xiv = sp.Matrix([1, -2, 3, 5])
    r2 = sp.Matrix.hstack(wedge(kk, xiv).reshape(16, 1), eps2(kk, xiv).reshape(16, 1)).rank()
    indep[name] = (r, r2)
rep('R-L3b P(h+k(.)xi) - P(h) = k^2 k^xi and Q(h+k(.)xi) - Q(h) = k^2 eps(k,xi) (symbolic); P(k), Q(k) independent '
    'as maps and k^xi, eps(k,xi) independent at timelike, spacelike and null k',
    okP and okQ and all(v == (2, 2) for v in indep.values()), f'ranks {indep}')

kn = ks['null']
assert dot(kn, kn) == 0
TP = three(k, P(H))
TQn = three(kn, Q(H, kn))
starK = sp.Matrix([sum(sp.LeviCivita(a, b, c, d) * (ETA * kn)[d] for d in range(4))
                   for a, b, c in itertools.combinations(range(4), 3)])
khk = dot(kn, hk(H, kn))
ratio = None
for x_, s_ in zip(TQn, starK):
    if s_ != 0:
        ratio = sp.simplify(x_ / (khk * s_))
        break
propto = ratio is not None and zero(TQn - ratio * khk * starK)
rep('R-L3c k ^ P = 0 identically (symbolic k, h); at a null k, k ^ Q = c (k.h.k) *k exactly, c a nonzero constant '
    '(so Q is not closed unless k.h.k = 0)', zero(TP) and propto and ratio != 0, f'c = {ratio}')

# Lorentz covariance of P and Q (infinitesimal, symbolic k and h, every generator)
def gens_cov():
    out = []
    for i, j in itertools.combinations(range(4), 2):
        A = sp.zeros(4, 4)
        A[i, j], A[j, i] = 1, -1
        L = ETA * A                      # vector rep: L^T eta + eta L = 0
        out.append(-L.T)                 # covector action
    return out
cov_ok = True
tt = sp.Symbol('tt')
for C in gens_cov():
    for Mf in (P, Q):
        # d/dt M(k + t Ck)[h] at t = 0 (M is quadratic in k) + M(k)[Ch + hC^T] = C M(k)[h] + M(k)[h] C^T
        dk = sp.diff(Mf(H, k + tt * C * k), tt).subs(tt, 0)
        lhs = dk + Mf(C * H + H * C.T, k)
        rhs = C * Mf(H, k) + Mf(H, k) * C.T
        cov_ok &= zero(sp.expand(lhs - rhs))
rep('R-cov P and Q are so(1,3)-covariant: D_k M[Ck][h] + M(k)[Ch + hC^T] = C M(k)[h] + M(k)[h] C^T for all six '
    'generators (symbolic k, h; Q uses eps, so SO+(1,3) and not parity)', cov_ok)

# ------------------------------------------------------------------------------------------------ (Z) zero modes
z = sp.Matrix(sp.symbols('z0:4'))        # coordinates z^mu = (x - y)^mu
zl = ETA * z                              # z_a
u = sp.expand((z.T * ETA * z)[0, 0])
n, m = sp.symbols('n m')


def kernel_P(h, f):
    w = h * z                              # (hz)_b = h_bc z^c
    return f * (zl * w.T - w * zl.T)


def kernel_Q(h, g):
    w = ETA * h * z                        # (hz)^d
    return g * sp.Matrix(4, 4, lambda a, b: sum(sp.LeviCivita(a, b, c, d) * z[c] * w[d]
                                                for c in range(4) for d in range(4)))


def gauge_divergence(Kfun):
    """D_ab^d = sum_c d/dz^c M_ab^{cd}, with K_ab[h] = sum_{cd} M_ab^{cd} h_cd, M symmetric in cd.
    The gauge variation of F(x) = int K(x-y)[h(y)] dy under h -> h + d(.)xi is 2 int D_ab^d(x-y) xi_d(y) dy."""
    Kh = Kfun(H)
    out = {}
    for a, b in itertools.combinations(range(4), 2):
        for d in range(4):
            tot = 0
            for c in range(4):
                s = Hs[Hidx[(c, d)]]
                Mcd = sp.diff(Kh[a, b], s) * (sp.Rational(1, 2) if c != d else 1)
                tot += sp.diff(Mcd, z[c])
            out[(a, b, d)] = sp.simplify(sp.powsimp(sp.expand(tot), force=True))
    return out


DP = gauge_divergence(lambda h: kernel_P(h, u ** n))
DQ = gauge_divergence(lambda h: kernel_Q(h, u ** m))
# expected: D^P_ab^d = -(2n+6) u^n (z_a delta_b^d - z_b delta_a^d)/2 (up to a fixed sign), and the same with eps for Q
SP = {(a, b, d): (zl[a] * (1 if b == d else 0) - zl[b] * (1 if a == d else 0)) for a, b in
      itertools.combinations(range(4), 2) for d in range(4)}
SQ = {(a, b, d): sum(sp.LeviCivita(a, b, c, e) * z[c] * (1 if e == d else 0) * ETA[d, d] for c in range(4)
                     for e in range(4)) for a, b in itertools.combinations(range(4), 2) for d in range(4)}


def ratio_to(Dd, S):
    r = None
    for key in Dd:
        if S[key] != 0 and Dd[key] != 0:
            r = sp.simplify(Dd[key] / S[key])
            break
    good = r is not None and all(sp.simplify(Dd[key] - r * S[key]) == 0 for key in Dd)
    return r, good


rP, gP = ratio_to(DP, SP)
rQ, gQ = ratio_to(DQ, SQ)
Usym = sp.Symbol('U', positive=True)


def in_U(expr):
    """Rewrite an expression in z as a function of U = u (valid since the ratios below depend on z only via u)."""
    zsub = {z[0]: sp.sqrt(-Usym + z[1] ** 2 + z[2] ** 2 + z[3] ** 2)}
    return sp.simplify(sp.powsimp(sp.expand(expr.subs(zsub)), force=True))


rP_s = sp.simplify(in_U(rP) / Usym ** n) if rP is not None else None
rQ_s = sp.simplify(in_U(rQ) / Usym ** m) if rQ is not None else None
rep('R-Z gauge divergence of the x-space kernels f(u) z^(hz) and g(u) eps(z,hz), with f = u^n, g = u^m: '
    'D^P = cP (2n+6) u^n S_P and D^Q = cQ (2m+6) u^m S_Q, so a polynomial kernel (n, m >= 0) is never gauge-invariant; '
    'only n = m = -3 survive (the light-cone kernels). Hence no covariant gauge-invariant multiplier supported at '
    'k = 0 exists', gP and gQ and sp.simplify(rP_s.subs(n, -3)) == 0 and sp.simplify(rQ_s.subs(m, -3)) == 0
    and all(sp.simplify(rP_s.subs(n, j)) != 0 and sp.simplify(rQ_s.subs(m, j)) != 0 for j in range(0, 8)),
    f'D^P/S_P = {rP_s} u^n; D^Q/S_Q = {rQ_s} u^m')
indepSPSQ = sp.Matrix([[SP[key] for key in sorted(SP)], [SQ[key] for key in sorted(SQ)]]).subs(
    {z[0]: 2, z[1]: 1, z[2]: -1, z[3]: 3}).rank() == 2
rep('R-Z2 the two structures S_P and S_Q are independent, so the P and Q conditions separate', indepSPSQ)

# closure in x-space: f(u) z^(hz) is closed for every f; g(u) eps(z,hz) at g = u^-3 is not closed
def dz_three(F):
    return [sp.simplify(sp.diff(F[b, c], z[a]) + sp.diff(F[c, a], z[b]) + sp.diff(F[a, b], z[c]))
            for a, b, c in itertools.combinations(range(4), 3)]
fF = sp.Function('f')
closedP = all(x == 0 for x in dz_three(kernel_P(H, fF(u))))
notclosedQ = any(x != 0 for x in dz_three(kernel_Q(H, u ** -3)))
rep('R-Z3 x-space closure: f(u) z^(hz) is closed for every f; u^-3 eps(z,hz) is not closed', closedP and notclosedQ)

# ------------------------------------------------------------------------------------------------ (X) E1 in x-space
phi = 1 / u
PD = sp.Matrix(4, 4, lambda a, b: sum(H[b, c] * ETA[c, c] * sp.diff(phi, z[a], z[c]) -
                                      H[a, c] * ETA[c, c] * sp.diff(phi, z[b], z[c]) for c in range(4)))
okX = zero(sp.simplify(PD - 8 * kernel_P(H, u ** -3)))
rep('R-X P(d) acting on 1/z^2 (the x-space Hadamard function up to normalisation) gives 8 z^(hz)/u^3 off the cone, '
    'which is the n = -3 gauge-invariant kernel of R-Z', okX)

# ------------------------------------------------------------------------------------------------ (S) static source
r_, T_, t_ = sp.symbols('r T t', positive=True)
# PV int_{-T}^{T} dt/(r^2 - t^2), T > r: the antiderivative is (1/2r) log|(r+t)/(r-t)|
anti = sp.log(sp.Abs((r_ + t_) / (r_ - t_))) / (2 * r_)
assert sp.simplify(sp.diff(sp.log((r_ + t_) / (r_ - t_)) / (2 * r_), t_) - 1 / (r_ ** 2 - t_ ** 2)) == 0
pv = sp.simplify(anti.subs(t_, T_) - anti.subs(t_, -T_))
lim_inf = sp.limit(sp.log((T_ + r_) / (T_ - r_)) / r_, T_, sp.oo)
rep('R-S static source: int dt E(t,r) = [delta(t-r) - delta(t+r)]/(4 pi r) integrates to 0, and '
    'PV int_{-T}^{T} dt/(r^2 - t^2) = (1/r) log((T+r)/(T-r)) -> 0 as T -> oo, so E * V and E1 * V vanish for '
    'static V (the convolution in time is zero at every r > 0)', lim_inf == 0, f'PV value {sp.simplify(pv)}; '
                                                                                  f'limit {lim_inf}')

print()
print(f'{sum(RES)}/{len(RES)} checks passed')
