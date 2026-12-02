"""Door H3 scoping, post-run check L6 (added after run 1; see post-run note N1 in H3_FROZEN.txt).

Proposition 1 classifies the linear field strength with the polynomial covariants P = k ^ (hk) and Q = eps(k, hk)
(check L3a). On the light cone the stabiliser of k is E(2), smaller than the stabilisers off the cone (SO(3) or
SO(1,2)), so stabiliser-equivariant maps at a null k could in principle be more than the restrictions of polynomial
covariants. L6 counts, at a fixed k, the linear maps M: Sym^2 -> Lambda^2 (lower indices) that are
  (i)   equivariant under the Lie algebra of the stabiliser of k,
  (ii)  zero on pure-gauge h = k (.) xi, and
  (iii) closed: k ^ M(h) = 0 for every h,
and compares the result with P. It does the same at a timelike and a spacelike k, where Proposition 1 says nothing
survives (ii) + (iii).

Conventions as in h3_checks.py: eta = diag(-1, 1, 1, 1); k, h, F carry lower indices; a vector-representation
generator L (L^T eta + eta L = 0) acts on covectors as -L^T.

Run: python h3_checks_L6.py   (output captured to h3_checks_L6_run1_output.txt)
"""
import itertools

import sympy as sp

ETA = sp.diag(-1, 1, 1, 1)
SYM = [(a, b) for a in range(4) for b in range(a, 4)]
ALT = list(itertools.combinations(range(4), 2))
RESULTS = []


def report(name, ok, detail=''):
    RESULTS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ''), flush=True)


def gens():
    E = lambda i, j: sp.Matrix(4, 4, lambda a, b: 1 if (a, b) == (i, j) else 0)
    out = [E(i, j) - E(j, i) for i, j in itertools.combinations(range(1, 4), 2)]
    out += [E(0, i) + E(i, 0) for i in range(1, 4)]
    assert all((L.T * ETA + ETA * L) == sp.zeros(4, 4) for L in out)
    return out


def stabiliser(k):
    """Basis of {L in so(1,3): (-L^T) k = 0}, returned as covector actions C = -L^T."""
    G = gens()
    c = sp.symbols('c0:6')
    Lc = sum((ci * Li for ci, Li in zip(c, G)), sp.zeros(4, 4))
    eqs = list(-Lc.T * k)
    sol = sp.linsolve(eqs, c)
    (gen_sol,) = list(sol)
    free = sorted(set().union(*[sp.sympify(x).free_symbols for x in gen_sol]), key=str)
    basis = []
    for f in free:
        vals = [sp.sympify(x).subs({g: (1 if g == f else 0) for g in free}) for x in gen_sol]
        basis.append(-sum((v * Li for v, Li in zip(vals, G)), sp.zeros(4, 4)).T)
    return basis


def sym_vec(h):
    return sp.Matrix([h[a, b] for a, b in SYM])


def sym_mat(i):
    a, b = SYM[i]
    M = sp.zeros(4, 4)
    M[a, b] = M[b, a] = 1
    return M


def alt_vec(F):
    return sp.Matrix([F[a, b] for a, b in ALT])


def alt_mat(v):
    F = sp.zeros(4, 4)
    for n, (a, b) in enumerate(ALT):
        F[a, b], F[b, a] = v[n], -v[n]
    return F


def rep_sym(C):
    return sp.Matrix.hstack(*[sym_vec(C * sym_mat(i) + sym_mat(i) * C.T) for i in range(10)])


def rep_alt(C):
    cols = []
    for n in range(6):
        e = sp.zeros(6, 1)
        e[n] = 1
        F = alt_mat(e)
        cols.append(alt_vec(C * F + F * C.T))
    return sp.Matrix.hstack(*cols)


def three_form(k, F):
    return [k[a] * F[b, c] + k[b] * F[c, a] + k[c] * F[a, b] for a, b, c in itertools.combinations(range(4), 3)]


def count(k):
    m = sp.Matrix(6, 10, lambda i, j: sp.Symbol(f'm{i}_{j}'))
    unknowns = list(m)
    eq_i, eq_ii, eq_iii = [], [], []
    for C in stabiliser(k):
        eq_i += list(rep_alt(C) * m - m * rep_sym(C))
    for j in range(4):
        xi = sp.zeros(4, 1)
        xi[j] = 1
        eq_ii += list(m * sym_vec(k * xi.T + xi * k.T))
    for j in range(10):
        eq_iii += three_form(k, alt_mat(m[:, j]))

    def dim(eqs):
        A = sp.Matrix([[sp.diff(e, u) for u in unknowns] for e in eqs])
        return len(unknowns) - A.rank(), A

    d1, _ = dim(eq_i)
    d2, _ = dim(eq_i + eq_ii)
    d3, A3 = dim(eq_i + eq_ii + eq_iii)
    ns = A3.nullspace()
    return d1, d2, d3, ns, unknowns


def P_matrix(k):
    cols = []
    for i in range(10):
        h = sym_mat(i)
        u = h * ETA * k
        cols.append(alt_vec(k * u.T - u * k.T))
    return sp.Matrix.hstack(*cols)


kn = sp.Matrix([-1, 0, 0, 1])      # lower components of a null covector: k^2 = -1 + 1 = 0
kt = sp.Matrix([-1, 0, 0, 0])      # timelike
ks = sp.Matrix([0, 0, 0, 1])       # spacelike
assert (kn.T * ETA * kn)[0] == 0

d1, d2, d3, ns, unk = count(kn)
Pm = P_matrix(kn)
in_span = False
if d3 == 1:
    v = ns[0]
    N = sp.Matrix(6, 10, lambda i, j: v[unk.index(sp.Symbol(f'm{i}_{j}'))])
    ratio = None
    for a_, b_ in zip(N, Pm):
        if b_ != 0:
            ratio = a_ / b_
            break
    in_span = ratio is not None and (N - ratio * Pm) == sp.zeros(6, 10)
report('L6a null k: E(2)-equivariant maps Sym^2 -> Lambda^2 that vanish on pure gauge and are closed form a '
       'one-dimensional space, spanned by P = k ^ (hk) [exact]', d3 == 1 and in_span,
       f'dims: equivariant {d1}, + gauge-invariant {d2}, + closed {d3}; spanned by P: {in_span}')
for name, kk in (('timelike', kt), ('spacelike', ks)):
    e1, e2, e3, _, _ = count(kk)
    report(f'L6b {name} k: no stabiliser-equivariant map is gauge-invariant and closed, so the kernel vanishes off '
           f'the cone [exact]', e3 == 0, f'dims: equivariant {e1}, + gauge-invariant {e2}, + closed {e3}')

print()
print(f'{sum(RESULTS)}/{len(RESULTS)} checks passed')
