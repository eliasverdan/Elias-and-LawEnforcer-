"""Referee CB, task 3(a), open point 2: what does K o D = 0 force WITHOUT a weight premise?

Setting at one point, flat frame, metric eta of signature (1, n-1). Write
   D xi = nabla (.) xi + M xi,            M : covectors -> Sym^2, any linear map (order zero),
   K    = K_0 + c^alpha nabla_alpha + C_0,  c^alpha : Sym^2 -> Sym^2 (the first-order part).
K_0 o (nabla (.)) is of order one in xi (covariance identity), so the part of K o D of order two in xi is
   sigma_2(K_0)(k) M xi + c(k) (k (.) xi) = 0   for all k, xi.                               (*)
If K is formally self-adjoint, c(k) is antisymmetric for the pairing <h', h> = h'^{mn} h_{mn}.

Computed here, exactly over Q:
 (i)   with c antisymmetric: the dimension of the solution space of (*) and its projection to M;
 (ii)  that the solution space is NOT zero: it has dimension binom(n+2,3) for n = 4, 5, 6 (15 for n = 3),
       lies in (totally symmetric tensors) + (M_v), and contains the n-dimensional family
           M_v xi = (2-n)/2 v (.) xi + 2 <v, xi> eta,
       which is the gauge generator e^{-a phi} nabla' (.) (e^{a phi} xi), a = (6-n)/2, of the linearised
       Einstein theory of the conformal metric g' = e^{2 phi} g written in the field e^{-a phi} h, v = d phi;
 (iii) that c(k)(k (.) xi) = 0 for all k, xi forces c = 0 (so M = 0 forces the first-order part to vanish);
 (iv)  without self-adjointness: every M solves (*), with a unique c.
Run: py -3.11 cb_symbol_system.py
"""
import sys, itertools, time
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy import QQ

PASS = []


def check(label, cond):
    PASS.append(bool(cond))
    print(f'   [{"ok" if cond else "FAIL"}] {label}')


def setup(n):
    eta = sp.diag(-1, *([1] * (n - 1)))
    pairs = [(a, b) for a in range(n) for b in range(a, n)]
    N = len(pairs)
    basis = []
    for (a, b) in pairs:
        E = sp.zeros(n, n)
        E[a, b] = 1
        E[b, a] = 1
        basis.append(E)
    return eta, pairs, N, basis


def comp(h, pairs):
    """components of a symmetric matrix in the basis E_(ab)."""
    return [h[a, b] for (a, b) in pairs]


def fp(k, h, eta):
    """Fierz-Pauli symbol (linearised Einstein tensor times -2), lower indices."""
    n = eta.shape[0]
    kup = eta * k            # eta is its own inverse
    k2 = (k.T * kup)[0]
    kh = h * kup             # (k h)_nu
    t = (eta * h).trace()
    hkk = (kup.T * h * kup)[0]
    return k2 * h - k * kh.T - kh * k.T + t * k * k.T + eta * (hkk - k2 * t)


def pair(h1, h2, eta):
    return (eta * h1 * eta * h2).trace()


def build(n, antisym=True):
    eta, pairs, N, basis = setup(n)
    ks = sp.symbols('k0:%d' % n)
    k = sp.Matrix(n, 1, ks)
    monos = [ks[a] * ks[b] for a in range(n) for b in range(a, n)]
    # unknowns: M[lam][J] (n*N), then c[alpha][I][J]
    nM = n * N
    if antisym:
        cidx = {}
        cnt = nM
        for al in range(n):
            for I in range(N):
                for Jx in range(I + 1, N):
                    cidx[(al, I, Jx)] = (cnt, 1)
                    cidx[(al, Jx, I)] = (cnt, -1)
                    cnt += 1
    else:
        cidx = {}
        cnt = nM
        for al in range(n):
            for I in range(N):
                for Jx in range(N):
                    cidx[(al, I, Jx)] = (cnt, 1)
                    cnt += 1
    nunk = cnt
    # Kform(k)(E_I, E_J) as polynomial; c(k)(E_I, k (.) e_lam)
    KF = [[sp.Poly(pair(basis[I], fp(k, basis[Jx], eta), eta), *ks) for Jx in range(N)] for I in range(N)]
    rows = []
    for lam in range(n):
        e = sp.zeros(n, 1); e[lam] = 1
        kx = k * e.T + e * k.T                     # k (.) e_lam, lower indices
        kxc = comp(kx, pairs)                      # linear in k
        for I in range(N):
            row = {}
            # term 1: sum_J KF[I][J] M[lam][J]
            for Jx in range(N):
                for mon, co in KF[I][Jx].terms():
                    row.setdefault(mon, {})
                    row[mon][lam * N + Jx] = row[mon].get(lam * N + Jx, 0) + co
            # term 2: sum_al k_al sum_J c[al][I][J] (k (.) e_lam)^J
            for al in range(n):
                for Jx in range(N):
                    if (al, I, Jx) not in cidx:
                        continue
                    col, sg = cidx[(al, I, Jx)]
                    p = sp.Poly(ks[al] * kxc[Jx], *ks)
                    for mon, co in p.terms():
                        row.setdefault(mon, {})
                        row[mon][col] = row[mon].get(col, 0) + sg * co
            rows += list(row.values())
    A = sp.zeros(len(rows), nunk)
    for r, d in enumerate(rows):
        for cix, v in d.items():
            A[r, cix] = v
    return A, nM, nunk, (eta, pairs, N, basis)


def Mv_vectors(n, eta, pairs, N):
    """coefficient vectors (length n*N) of M_v for v = e_0..e_{n-1}."""
    out = []
    for vi in range(n):
        v = sp.zeros(n, 1); v[vi] = 1
        vec = []
        for lam in range(n):
            e = sp.zeros(n, 1); e[lam] = 1
            ve = (eta * v).T * e                                 # <v, xi>
            Mx = sp.Rational(2 - n, 2) * (v * e.T + e * v.T) + 2 * ve[0] * eta
            vec += comp(Mx, pairs)
        out.append(vec)
    return sp.Matrix(out)


def sym3_vectors(n, pairs):
    """coefficient vectors of M xi = S(., ., xi) for S a totally symmetric tensor (indices lowered)."""
    out = []
    for (a, b, c) in itertools.combinations_with_replacement(range(n), 3):
        S = {}
        for p in set(itertools.permutations((a, b, c))):
            S[p] = 1
        vec = []
        for lam in range(n):
            # xi = e_lam as a covector; M xi = S_{mu nu rho} eta^{rho lam}: sign eta^{lam lam}
            sg = -1 if lam == 0 else 1
            vec += [sg * S.get((m_, v_, lam), 0) for (m_, v_) in pairs]
        out.append(vec)
    return sp.Matrix(out)


def main():
    print('Referee CB: the second-order part (*) of K o D = 0 without a weight premise')
    for n in (3, 4, 5, 6):
        t0 = time.time()
        eta, pairs, N, basis = setup(n)
        # sanity: fp(k) kills k (.) xi
        ks = sp.symbols('k0:%d' % n); xs = sp.symbols('z0:%d' % n)
        k = sp.Matrix(n, 1, ks); z = sp.Matrix(n, 1, xs)
        check(f'n = {n}: Fierz-Pauli symbol annihilates k (.) xi',
              fp(k, k * z.T + z * k.T, eta).applyfunc(sp.expand) == sp.zeros(n, n))
        A, nM, nunk, _ = build(n, antisym=True)
        dm = DomainMatrix.from_Matrix(A).convert_to(QQ)
        ns = dm.nullspace().to_Matrix()             # rows span the null space
        dim = ns.shape[0]
        Mproj = ns[:, :nM]
        rM = Mproj.rank()
        MV = Mv_vectors(n, eta, pairs, N)
        rboth = Mproj.col_join(MV).rank() if dim else MV.rank()
        print(f'   n = {n}: unknowns {nunk} (M: {nM}), equations {A.shape[0]}, solution space dimension {dim}, '
              f'rank of its M-part {rM}, rank of M-part joined with the family M_v {rboth}, rank of M_v {MV.rank()} '
              f'[{time.time() - t0:.1f}s]')
        S3 = sym3_vectors(n, pairs)
        rS = S3.rank()
        rall = Mproj.col_join(S3).col_join(MV).rank()
        print(f'   n = {n}: dim Sym^3 = {rS}; rank of (M-part + Sym^3 + M_v) = {rall}')
        check(f'n = {n}: the family M_v lies in the solution space of (*) (c antisymmetric)', rboth == rM == dim)
        check(f'n = {n}: every solution has a unique c (the M-part has the full dimension {dim})', rM == dim)
        if n >= 4:
            check(f'n = {n}: the solution space has dimension binom(n+2,3) = {rS} and its M-part lies in '
                  f'(totally symmetric tensors) + (the family M_v)', dim == rS and rall == rS + n)
        else:
            check(f'n = 3: the solution space has dimension 15 (larger than binom(5,3) = 10)', dim == 15)
        check(f'n = {n}: M = 0 is NOT forced by (*): solution space of dimension {dim} > 0', dim > 0)
        if n <= 4:
            A2, nM2, nunk2, _ = build(n, antisym=False)
            dm2 = DomainMatrix.from_Matrix(A2).convert_to(QQ)
            ns2 = dm2.nullspace().to_Matrix()
            check(f'n = {n}: without self-adjointness every M solves (*) with a unique c '
                  f'(solution space dimension {ns2.shape[0]} = n N = {nM2}, M-part of rank {ns2[:, :nM2].rank()})',
                  ns2.shape[0] == nM2 and ns2[:, :nM2].rank() == nM2)
    print('ALL PASS' if all(PASS) else 'FAILURE')
    return 0 if all(PASS) else 1


if __name__ == '__main__':
    sys.exit(main())
