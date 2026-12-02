"""Referee A(iii)-(iv): one-loop beta functions of V = u (tr SS^dag)^2 + v tr(SS^dag SS^dag) on Sym^2(C^n),
computed by the GENERAL TENSOR FORMULA (not the Hessian trace used in ss_c3):
    V = (1/4!) lam_abcd phi_a phi_b phi_c phi_d,   16 pi^2 beta_abcd = lam_abef lam_efcd + (2 perms),
on canonically normalised real fields phi (kinetic 1/2 sum (d phi)^2).
Two normalisations of S are compared:
  (R) record / U16 convention: kinetic tr dS dS^dag canonical, i.e. tr SS^dag = sum |z|^2 = 1/2 sum phi^2
  (H) the convention implicit in ss_c3: tr SS^dag = sum x^2 with x treated as canonical (kinetic 1/2 tr dS dS^dag)
Done for n = 1..6 exactly, then fit polynomials in n and evaluate at n = 16.
"""
import itertools, numpy as np
from fractions import Fraction

def basis(n, scale):
    B = []
    for i in range(n):
        for j in range(i, n):
            E = np.zeros((n, n), complex)
            if i == j: E[i, i] = 1.0
            else: E[i, j] = E[j, i] = 1 / np.sqrt(2)
            B.append(scale * E); B.append(scale * 1j * E)
    return np.array(B)

def sym4(T):
    out = np.zeros_like(T)
    for p in itertools.permutations(range(4)):
        out += np.transpose(T, p)
    return out

def betas(n, conv):
    scale = 1 / np.sqrt(2) if conv == 'R' else 1.0
    B = basis(n, scale); d = len(B)
    G = np.einsum('aij,bij->ab', B, B.conj()).real          # N = sum G_ab phi_a phi_b
    lam1 = 8 * (np.einsum('ab,cd->abcd', G, G) + np.einsum('ac,bd->abcd', G, G) + np.einsum('ad,bc->abcd', G, G))
    M = np.einsum('aij,bkj->abik', B, B.conj())              # B_a B_b^dag
    T = np.einsum('abij,cdji->abcd', M, M).real              # tr(B_a B_b^dag B_c B_d^dag), real part
    lam2 = sym4(T)
    # check: lam2 contracted gives 4! T2 for a random phi
    rng = np.random.default_rng(n)
    ph = rng.normal(size=d); S = np.einsum('a,aij->ij', ph, B); P = S @ S.conj().T
    assert abs(np.einsum('abcd,a,b,c,d', lam2, ph, ph, ph, ph) / 24 - np.trace(P @ P).real) < 1e-9 * (1 + np.trace(P @ P).real)
    assert abs(np.einsum('abcd,a,b,c,d', lam1, ph, ph, ph, ph) / 24 - np.trace(P).real ** 2) < 1e-9 * (1 + np.trace(P).real ** 2)
    # pairings (ab|cd) + (ac|bd) + (ad|bc) of Y_{ab,cd};  np.transpose(Y,(0,2,1,3))[a,b,c,d] = Y[a,c,b,d],
    # np.transpose(Y,(0,2,3,1))[a,b,c,d] = Y[a,d,b,c]
    def bt2(L1, L2):
        X = np.tensordot(L1, L2, axes=([2, 3], [0, 1]))
        Y = 0.5 * (X + np.transpose(X, (2, 3, 0, 1)))
        out = Y + np.transpose(Y, (0, 2, 1, 3)) + np.transpose(Y, (0, 2, 3, 1))
        # sanity: fully symmetric
        assert np.allclose(out, np.transpose(out, (1, 0, 2, 3))) and np.allclose(out, np.transpose(out, (0, 2, 1, 3)))
        return out
    A = np.stack([lam1.ravel(), lam2.ravel()], 1)
    res = {}
    for key, (L1, L2) in {'uu': (lam1, lam1), 'uv': (lam1, lam2), 'vv': (lam2, lam2)}.items():
        b = bt2(L1, L2)
        if key == 'uv': b = 2 * b
        c, r, *_ = np.linalg.lstsq(A, b.ravel(), rcond=None)
        resid = np.linalg.norm(A @ c - b.ravel()) / np.linalg.norm(b.ravel())
        res[key] = (c, resid)
    return res

out = {}
for conv in ('R', 'H'):
    print(f"\n=== convention {conv} ===  (16 pi^2 beta_u, 16 pi^2 beta_v coefficients)")
    out[conv] = {}
    for n in range(1, 7):
        r = betas(n, conv)
        bu = [r['uu'][0][0], r['uv'][0][0], r['vv'][0][0]]
        bv = [r['uu'][0][1], r['uv'][0][1], r['vv'][0][1]]
        mres = max(r[k][1] for k in r)
        out[conv][n] = (bu, bv)
        nr = n * (n + 1)
        print(f" n={n} (N_real={nr:3d}): beta_u = {bu[0]:9.4f} u^2 + {bu[1]:9.4f} uv + {bu[2]:8.4f} v^2 ;"
              f" beta_v = {bv[0]:8.4f} u^2 + {bv[1]:8.4f} uv + {bv[2]:8.4f} v^2   proj resid {mres:.1e}"
              f"   [O(N) control {'2' if conv=='R' else '8'}(N+8) = {(2 if conv=='R' else 8)*(nr+8)}]")
    # polynomial fit in n (degree 2) of each coefficient, evaluate at n = 16
    ns = np.arange(2, 7)   # n = 1 excluded: I1 = I2 identically there (degenerate projection)
    print(" polynomial fits (degree <= 2 in n, n = 2..6, exact check on 5 points):")
    labels = ['bu_uu', 'bu_uv', 'bu_vv', 'bv_uu', 'bv_uv', 'bv_vv']
    vals16 = []
    for k in range(6):
        y = np.array([(out[conv][n][0] + out[conv][n][1])[k] for n in ns])
        p = np.polyfit(ns, y, 2)
        fitres = np.max(np.abs(np.polyval(p, ns) - y))
        fr = [str(Fraction(c).limit_denominator(8)) for c in p]
        v16 = np.polyval(p, 16)
        vals16.append(v16)
        print(f"   {labels[k]}: {fr[0]} n^2 + {fr[1]} n + {fr[2]}   (max fit resid {fitres:.1e}) -> n=16: {v16:.4f}")
    print(f" n = 16, convention {conv}: 16pi^2 beta_u = {vals16[0]:.3f} u^2 + {vals16[1]:.3f} uv + {vals16[2]:.3f} v^2;"
          f" 16pi^2 beta_v = {vals16[3]:.3f} u^2 + {vals16[4]:.3f} uv + {vals16[5]:.3f} v^2")
print("\nNote ss_c3 / NOTE 2.4(3): 2240 u^2 + 544 uv + 24 v^2 ; 96 uv + 296 v^2")
