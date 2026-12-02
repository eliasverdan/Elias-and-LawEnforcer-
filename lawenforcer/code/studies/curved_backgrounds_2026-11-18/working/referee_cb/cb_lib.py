"""Referee CB library (18 Nov 2026). Exact pointwise tensor calculus from jets.

All quantities are evaluated at one rational point p from the exact partial derivatives
(jets) of the metric components there. No simplification of symbolic curvature is needed.

Scalars are elements of a 'first-order nilpotent ring' Q[e_1..e_m]/(e_i e_j): numpy object
arrays [a0, a1, ..., am] of sympy Rationals, wrapped in class Nil. With m = 0 this is Q.
  * m = 1 (e = epsilon): linearisation of the Einstein tensor in the direction h.
  * m = n (e_a = delta x^a): first partial derivatives of the Einstein tensor at p.
"""
import itertools
import sympy as sp

R = sp.Rational


class Nil:
    __slots__ = ('a', 'v')

    def __init__(self, a, v=None, m=0):
        self.a = sp.sympify(a)
        self.v = list(v) if v is not None else [sp.Integer(0)] * m

    def _co(self, o):
        if isinstance(o, Nil):
            return o
        return Nil(o, m=len(self.v))

    def __add__(self, o):
        o = self._co(o)
        return Nil(self.a + o.a, [x + y for x, y in zip(self.v, o.v)])
    __radd__ = __add__

    def __neg__(self):
        return Nil(-self.a, [-x for x in self.v])

    def __sub__(self, o):
        o = self._co(o)
        return Nil(self.a - o.a, [x - y for x, y in zip(self.v, o.v)])

    def __rsub__(self, o):
        return self._co(o) - self

    def __mul__(self, o):
        o = self._co(o)
        return Nil(self.a * o.a, [self.a * y + x * o.a for x, y in zip(self.v, o.v)])
    __rmul__ = __mul__

    def inv(self):
        ia = 1 / self.a
        return Nil(ia, [-x * ia * ia for x in self.v])

    def __truediv__(self, o):
        o = self._co(o)
        return self * o.inv()


def zeros(shape, m):
    if len(shape) == 0:
        return Nil(0, m=m)
    return [zeros(shape[1:], m) for _ in range(shape[0])]


def mat_inv(g, n, m):
    """Inverse of an n x n matrix of Nil scalars: inv(A0 + N) = A0^-1 - A0^-1 N A0^-1."""
    A0 = sp.Matrix(n, n, lambda i, j: g[i][j].a)
    A0i = A0.inv()
    out = [[Nil(A0i[i, j], m=m) for j in range(n)] for i in range(n)]
    for r in range(m):
        N = sp.Matrix(n, n, lambda i, j: g[i][j].v[r])
        C = -A0i * N * A0i
        for i in range(n):
            for j in range(n):
                out[i][j].v[r] = C[i, j]
    return out


def curvature(g, dg, ddg, n, m=0):
    """g[a][b], dg[c][a][b] = d_c g_ab, ddg[d][c][a][b] = d_d d_c g_ab: Nil scalars.
    Returns dict with ginv, Gam[a][b][c] = Gamma^a_{bc}, dGam[e][a][b][c] = d_e Gamma^a_{bc},
    Riem[a][b][c][d] = R^a_{bcd}, Rdown[a][b][c][d], Ric, Rs (scalar), Ein (lower indices).
    Conventions: R^a_{bcd} = d_c Gam^a_{db} - d_d Gam^a_{cb} + Gam^a_{ce} Gam^e_{db} - Gam^a_{de} Gam^e_{cb},
    Ric_{bd} = R^a_{bad}; spheres have positive scalar curvature."""
    rg = range(n)
    gi = mat_inv(g, n, m)
    # d_e g^{ad} = - g^{ap} d_e g_{pq} g^{qd}
    dgi = zeros((n, n, n), m)
    for e in rg:
        for a in rg:
            for d in rg:
                s = Nil(0, m=m)
                for p in rg:
                    for q in rg:
                        s = s + gi[a][p] * dg[e][p][q] * gi[q][d]
                dgi[e][a][d] = -s
    # lowered Christoffel L[d][b][c] = 1/2 (d_b g_dc + d_c g_db - d_d g_bc)
    L = zeros((n, n, n), m)
    dL = zeros((n, n, n, n), m)
    half = R(1, 2)
    for d in rg:
        for b in rg:
            for c in rg:
                L[d][b][c] = (dg[b][d][c] + dg[c][d][b] - dg[d][b][c]) * half
                for e in rg:
                    dL[e][d][b][c] = (ddg[e][b][d][c] + ddg[e][c][d][b] - ddg[e][d][b][c]) * half
    Gam = zeros((n, n, n), m)
    dGam = zeros((n, n, n, n), m)
    for a in rg:
        for b in rg:
            for c in rg:
                s = Nil(0, m=m)
                for d in rg:
                    s = s + gi[a][d] * L[d][b][c]
                Gam[a][b][c] = s
                for e in rg:
                    s2 = Nil(0, m=m)
                    for d in rg:
                        s2 = s2 + dgi[e][a][d] * L[d][b][c] + gi[a][d] * dL[e][d][b][c]
                    dGam[e][a][b][c] = s2
    Riem = zeros((n, n, n, n), m)
    for a in rg:
        for b in rg:
            for c in rg:
                for d in rg:
                    s = dGam[c][a][d][b] - dGam[d][a][c][b]
                    for e in rg:
                        s = s + Gam[a][c][e] * Gam[e][d][b] - Gam[a][d][e] * Gam[e][c][b]
                    Riem[a][b][c][d] = s
    Rdown = zeros((n, n, n, n), m)
    for a in rg:
        for b in rg:
            for c in rg:
                for d in rg:
                    s = Nil(0, m=m)
                    for e in rg:
                        s = s + g[a][e] * Riem[e][b][c][d]
                    Rdown[a][b][c][d] = s
    Ric = zeros((n, n), m)
    for b in rg:
        for d in rg:
            s = Nil(0, m=m)
            for a in rg:
                s = s + Riem[a][b][a][d]
            Ric[b][d] = s
    Rs = Nil(0, m=m)
    for b in rg:
        for d in rg:
            Rs = Rs + gi[b][d] * Ric[b][d]
    Ein = zeros((n, n), m)
    for b in rg:
        for d in rg:
            Ein[b][d] = Ric[b][d] - g[b][d] * Rs * half
    return dict(ginv=gi, Gam=Gam, dGam=dGam, Riem=Riem, Rdown=Rdown, Ric=Ric, Rs=Rs, Ein=Ein)


# ---------------------------------------------------------------- symbolic input -> jets

def lie_metric(gs, xis, X):
    """(L_xi g)_{ab} for symbolic metric matrix gs and vector field components xis (upper)."""
    n = len(X)
    return sp.Matrix(n, n, lambda a, b: sum(xis[c] * sp.diff(gs[a, b], X[c]) + gs[c, b] * sp.diff(xis[c], X[a])
                                            + gs[a, c] * sp.diff(xis[c], X[b]) for c in range(n)))


def jets(hs, X, pt, order):
    """Exact partial derivatives of the symbolic matrix hs at the point pt (dict), up to 'order'.
    Returns dict: multi-index tuple (sorted) -> sympy Matrix of rationals."""
    n = len(X)
    out = {(): hs.subs(pt)}
    level = {(): hs}
    for k in range(1, order + 1):
        new = {}
        for idx in itertools.combinations_with_replacement(range(n), k):
            base = level[idx[:-1]]
            new[idx] = base.diff(X[idx[-1]])
        level = new
        for idx, mtx in new.items():
            out[idx] = mtx.subs(pt)
    return out


def J(jet, *idx):
    return jet[tuple(sorted(idx))]


def eps_data(jg, jh, n):
    """Nil(m=1) data for g + eps h at p from the jets jg, jh (order >= 2)."""
    rg = range(n)
    g = [[Nil(J(jg)[a, b], [J(jh)[a, b]]) for b in rg] for a in rg]
    dg = [[[Nil(J(jg, c)[a, b], [J(jh, c)[a, b]]) for b in rg] for a in rg] for c in rg]
    ddg = [[[[Nil(J(jg, d, c)[a, b], [J(jh, d, c)[a, b]]) for b in rg] for a in rg] for c in rg] for d in rg]
    return g, dg, ddg


def delta_data(jg, n):
    """Nil(m=n) data for g at p + delta from the jet jg (order >= 3)."""
    rg = range(n)
    g = [[Nil(J(jg)[a, b], [J(jg, e)[a, b] for e in rg]) for b in rg] for a in rg]
    dg = [[[Nil(J(jg, c)[a, b], [J(jg, c, e)[a, b] for e in rg]) for b in rg] for a in rg] for c in rg]
    ddg = [[[[Nil(J(jg, d, c)[a, b], [J(jg, d, c, e)[a, b] for e in rg]) for b in rg] for a in rg]
            for c in rg] for d in rg]
    return g, dg, ddg


def plain_data(jg, n):
    rg = range(n)
    g = [[Nil(J(jg)[a, b]) for b in rg] for a in rg]
    dg = [[[Nil(J(jg, c)[a, b]) for b in rg] for a in rg] for c in rg]
    ddg = [[[[Nil(J(jg, d, c)[a, b]) for b in rg] for a in rg] for c in rg] for d in rg]
    return g, dg, ddg


def lin_einstein(jg, jh, n):
    """(K_0 h)_{ab} = d/d eps G_{ab}[g + eps h] at p, exact; also returns the background data."""
    cur = curvature(*eps_data(jg, jh, n), n, m=1)
    K0 = sp.Matrix(n, n, lambda a, b: cur['Ein'][a][b].v[0])
    return K0, cur


def lie_of_einstein(jg, xi_jet, n):
    """(L_xi G)_{ab} at p. xi_jet: jets (order >= 1) of the n x 1 matrix of xi^a.
    Returns (L_xi G, G, dG) with dG[e] = d_e G."""
    cur = curvature(*delta_data(jg, n), n, m=n)
    G = sp.Matrix(n, n, lambda a, b: cur['Ein'][a][b].a)
    dG = [sp.Matrix(n, n, lambda a, b: cur['Ein'][a][b].v[e]) for e in range(n)]
    xi = J(xi_jet)
    dxi = [J(xi_jet, e) for e in range(n)]   # dxi[e][c] = d_e xi^c
    LG = sp.zeros(n, n)
    for a in range(n):
        for b in range(n):
            LG[a, b] = sum(xi[c] * dG[c][a, b] + G[c, b] * dxi[a][c] + G[a, c] * dxi[b][c] for c in range(n))
    return LG, G, dG


def background(jg, n):
    """Plain rational curvature data at p as sympy objects."""
    cur = curvature(*plain_data(jg, n), n, m=0)
    rg = range(n)
    out = {}
    out['g'] = J(jg)
    out['ginv'] = sp.Matrix(n, n, lambda a, b: cur['ginv'][a][b].a)
    out['Gam'] = [[[cur['Gam'][a][b][c].a for c in rg] for b in rg] for a in rg]
    out['dGam'] = [[[[cur['dGam'][e][a][b][c].a for c in rg] for b in rg] for a in rg] for e in rg]
    out['Rdown'] = [[[[cur['Rdown'][a][b][c][d].a for d in rg] for c in rg] for b in rg] for a in rg]
    out['Ric'] = sp.Matrix(n, n, lambda a, b: cur['Ric'][a][b].a)
    out['Rs'] = cur['Rs'].a
    out['Ein'] = sp.Matrix(n, n, lambda a, b: cur['Ein'][a][b].a)
    return out


def weyl_down(bg, n):
    g, Rd, Ric, Rs = bg['g'], bg['Rdown'], bg['Ric'], bg['Rs']
    rg = range(n)
    W = [[[[None] * n for _ in rg] for _ in rg] for _ in rg]
    for a in rg:
        for b in rg:
            for c in rg:
                for d in rg:
                    W[a][b][c][d] = (Rd[a][b][c][d]
                                     - R(1, n - 2) * (g[a, c] * Ric[b, d] - g[a, d] * Ric[b, c]
                                                      - g[b, c] * Ric[a, d] + g[b, d] * Ric[a, c])
                                     + Rs * R(1, (n - 1) * (n - 2)) * (g[a, c] * g[b, d] - g[a, d] * g[b, c]))
    return W


def riem_act(Rd, ginv, h, n):
    """(R h)_{mu nu} = R_{mu a nu b} h^{ab} for a 4-index lower tensor Rd."""
    hu = ginv * h * ginv
    return sp.Matrix(n, n, lambda m_, v_: sum(Rd[m_][a][v_][b] * hu[a, b] for a in range(n) for b in range(n)))


def second_cov(bg, jh, n):
    """Covariant derivatives of a symmetric 2-tensor at p from its jets (order >= 2).
    Returns (D1, D2): D1[c][a][b] = nabla_c h_ab, D2[d][c][a][b] = nabla_d nabla_c h_ab."""
    rg = range(n)
    Gam, dGam = bg['Gam'], bg['dGam']
    h = J(jh)
    dh = [J(jh, c) for c in rg]
    D1 = [[[dh[c][a, b] - sum(Gam[e][c][a] * h[e, b] + Gam[e][c][b] * h[a, e] for e in rg)
            for b in rg] for a in rg] for c in rg]
    # partial_d (nabla_c h_ab)
    pD1 = [[[[J(jh, d, c)[a, b]
              - sum(dGam[d][e][c][a] * h[e, b] + Gam[e][c][a] * dh[d][e, b]
                    + dGam[d][e][c][b] * h[a, e] + Gam[e][c][b] * dh[d][a, e] for e in rg)
              for b in rg] for a in rg] for c in rg] for d in rg]
    D2 = [[[[pD1[d][c][a][b]
             - sum(Gam[e][d][c] * D1[e][a][b] + Gam[e][d][a] * D1[c][e][b] + Gam[e][d][b] * D1[c][a][e] for e in rg)
             for b in rg] for a in rg] for c in rg] for d in rg]
    return D1, D2
