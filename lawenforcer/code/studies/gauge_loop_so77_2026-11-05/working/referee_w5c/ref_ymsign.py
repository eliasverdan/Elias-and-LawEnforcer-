"""Referee W5C, items 2 and 3: which magnetic parameter kappa (W5C's Lagrangian, D = d + i e A, magnetic term
-i e kappa F^{mn} W^dag_m W_n, gyromagnetic ratio g_m = 1 - kappa) do the actual theories have?

Method (own code, exact symbolic identity, no plane waves, no W5C code): take the Yang-Mills-type action
L = -(1/4) sum eta^mm eta^nn K(F_mn, F_mn), F_mn = d_m A_n - d_n A_m + [A_m, A_n], with A_m = a_m H + b1_m B1 + b2_m B2,
where H is a Cartan generator and (B1, B2) a pair of coset generators rotated by H. Field values a_m, b_m and first
derivatives d_m a_n, d_m b_n are independent symbols, so the cubic part of L is a polynomial identity (no integration
by parts). It is matched to the cubic part of
  -(1/2)|D_m W_n - D_n W_m|^2 - i e kappa F^{mn} W^dag_m W_n,   W = (b1 - i b2) n_b,  A = a n_a,  D = d + i e A,
with n_a, n_b fixed by the quadratic terms (canonical normalisation). (e, e kappa) are solved for and the residual must
vanish identically.
Cases: (i) su(2) = so(3), K = -tr (the SU(2) control behind D1);
       (ii) so(10), K = -tr: so(6) Cartan and so(4) self-dual Cartan, coset = the (6,4) block (compact boosts);
       (iii) so(6,4) with W3's involutive majorant K = -tr(X Psi Y Psi), Psi = diag(1^6, -1^4) (class N);
       (iv) so(6,4) with the squashed majorant (b = 1.127, as w3_blocks.py): kappa = g_b^2/g_h^2 ratio check.
Also: K(X,[Y,Z]) / K([X,Y],Z) for random X in h, Y, Z in p (the W5 referee's ratio), own code."""
import sys, json, pathlib, itertools
import numpy as np
import sympy as sp
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
ETA = [1, -1, -1, -1]

def gen(n, eta, A, B):
    X = sp.zeros(n, n); X[A, B] = 1; X[B, A] = -eta[A] * eta[B]
    return X

def match(H, B1, B2, K, label):
    a = sp.symbols('a0:4'); b1 = sp.symbols('b0:4'); b2 = sp.symbols('c0:4')
    da = [[sp.Symbol(f'da{m}{n}') for n in range(4)] for m in range(4)]
    db1 = [[sp.Symbol(f'db{m}{n}') for n in range(4)] for m in range(4)]
    db2 = [[sp.Symbol(f'dc{m}{n}') for n in range(4)] for m in range(4)]
    Am = [a[m] * H + b1[m] * B1 + b2[m] * B2 for m in range(4)]
    dA = [[da[m][n] * H + db1[m][n] * B1 + db2[m][n] * B2 for n in range(4)] for m in range(4)]   # d_m A_n
    Lna = 0
    for m in range(4):
        for n in range(4):
            if m == n: continue
            Fmn = dA[m][n] - dA[n][m] + Am[m] * Am[n] - Am[n] * Am[m]
            Lna += -sp.Rational(1, 4) * ETA[m] * ETA[n] * K(Fmn, Fmn)
    Lna = sp.expand(Lna)
    allsyms = list(a) + list(b1) + list(b2) + [x for r in da + db1 + db2 for x in r]
    poly = sp.Poly(Lna, *allsyms)
    quad = sum(c * sp.prod([s**k for s, k in zip(allsyms, mon)]) for mon, c in poly.terms() if sum(mon) == 2)
    cub = sum(c * sp.prod([s**k for s, k in zip(allsyms, mon)]) for mon, c in poly.terms() if sum(mon) == 3)
    # canonical normalisation from the quadratic terms: -(1/2) |dW - dW|^2 and -(1/4) F^2
    na, nb, e, ek = sp.symbols('n_a n_b e ek')
    W = [(b1[m] - sp.I * b2[m]) * nb for m in range(4)]; Wd = [(b1[m] + sp.I * b2[m]) * nb for m in range(4)]
    dW = [[(db1[m][n] - sp.I * db2[m][n]) * nb for n in range(4)] for m in range(4)]
    dWd = [[(db1[m][n] + sp.I * db2[m][n]) * nb for n in range(4)] for m in range(4)]
    Aa = [a[m] * na for m in range(4)]; dAa = [[da[m][n] * na for n in range(4)] for m in range(4)]
    LP = 0
    for m in range(4):
        for n in range(4):
            if m == n: continue
            Wmn = dW[m][n] - dW[n][m] + sp.I * e * (Aa[m] * W[n] - Aa[n] * W[m])
            Wdmn = dWd[m][n] - dWd[n][m] - sp.I * e * (Aa[m] * Wd[n] - Aa[n] * Wd[m])
            Fmn = dAa[m][n] - dAa[n][m]
            LP += ETA[m] * ETA[n] * (-sp.Rational(1, 2) * Wdmn * Wmn - sp.Rational(1, 4) * Fmn * Fmn
                                     - sp.I * ek * Fmn * Wd[m] * W[n])
    LP = sp.expand(LP)
    pP = sp.Poly(LP, *allsyms)
    quadP = sum(c * sp.prod([s**k for s, k in zip(allsyms, mon)]) for mon, c in pP.terms() if sum(mon) == 2)
    cubP = sum(c * sp.prod([s**k for s, k in zip(allsyms, mon)]) for mon, c in pP.terms() if sum(mon) == 3)
    eqq = sp.Poly(sp.expand(quad - quadP), *allsyms).coeffs()
    sol_n = sp.solve(eqq, [na, nb], dict=True)
    sol_n = [s for s in sol_n if s[na].is_positive and s[nb].is_positive][0]
    eqc = sp.Poly(sp.expand((cub - cubP).subs(sol_n)), *allsyms).coeffs()
    sol = sp.solve(eqc, [e, ek], dict=True)
    assert len(sol) == 1, sol
    sol = sol[0]
    resid = sp.expand((cub - cubP).subs(sol_n).subs(sol))
    kappa = sp.nsimplify(sol[ek] / sol[e])
    print(f'{label}: n_a = {sol_n[na]}, n_b = {sol_n[nb]}; e = {sol[e]}, kappa = {kappa}, gyromagnetic ratio '
          f'g_m = 1 - kappa = {1 - kappa}; residual {resid}')
    return dict(e=str(sol[e]), kappa=str(kappa), g_m=str(1 - kappa), residual_zero=bool(resid == 0))

OUT = {}
# (i) su(2) = so(3)
e3 = [1, 1, 1]
H3, B13, B23 = gen(3, e3, 0, 1), gen(3, e3, 0, 2), gen(3, e3, 1, 2)
Ktr = lambda X, Y: -(X * Y).trace()
print('[H, B1] =', 'B2 x', sp.simplify((H3 * B13 - B13 * H3)[1, 2] / B23[1, 2]) if B23[1, 2] != 0 else '?')
OUT['su2'] = match(H3, B13, B23, Ktr, '(i)   su(2) = so(3), K = -tr            ')
# (ii)/(iii): 10x10, indices 0..5 = V+ (so(6)), 6..9 = V- (so(4))
e10 = [1] * 10; e64 = [1] * 6 + [-1] * 4
Psi = sp.diag(*([1] * 6 + [-1] * 4))
Kmaj = lambda X, Y: -(X * Psi * Y * Psi).trace()
Hs6 = gen(10, e10, 0, 1)                                          # so(6) (SU(4)) Cartan, same matrix in both forms
HL = (gen(10, e10, 6, 7) + gen(10, e10, 8, 9)) / 2                 # self-dual so(4) Cartan (SU(2)_L)
HR = (gen(10, e10, 6, 7) - gen(10, e10, 8, 9)) / 2                 # anti-self-dual (SU(2)_R)
cases = {'so(6) Cartan': (Hs6, (0, 6), (1, 6)), 'su(2)_L Cartan': (HL, (0, 6), (0, 7)), 'su(2)_R Cartan': (HR, (0, 6), (0, 7))}
for nm, (H, i1, i2) in cases.items():
    for form, eta, K, lab in (('so(10)', e10, Ktr, 'compact, K = -tr'), ('so(6,4)', e64, Kmaj, 'class N, majorant')):
        B1, B2 = gen(10, eta, *i1), gen(10, eta, *i2)
        # check the pair is ad_H-invariant: [H, B1], [H, B2] in span(B1, B2)
        C1, C2 = H * B1 - B1 * H, H * B2 - B2 * H
        def coords(C):
            x, y = sp.symbols('x y'); s = sp.solve(list(C - x * B1 - y * B2), [x, y], dict=True)
            return s[0] if s else None
        assert coords(C1) is not None and coords(C2) is not None, (nm, form)
        OUT[f'{form} {nm}'] = match(H, B1, B2, K, f'      {form:7s} {nm:14s} ({lab})')
# (iv) squashed majorant: kappa should scale like g_b^2/g_h^2 = K(B,B)/K(H,H)-dependent ratio
Psi_s = sp.diag(*([sp.Rational(1127, 1000)] * 6 + [-1] * 4))
Ks = lambda X, Y: -(X * Psi_s * Y * Psi_s).trace()
B1, B2 = gen(10, e64, 0, 6), gen(10, e64, 1, 6)
r = match(Hs6, B1, B2, Ks, '(iv)  so(6,4) so(6) Cartan, squashed majorant b = 1.127')
gb2_over_gh2 = Ks(Hs6, Hs6) / Ks(B1, B1)        # g^2 ~ 1/K: g_b^2/g_h^2 = K(H,H)/K(B,B)
print(f'      squashed: K(H,H) = {Ks(Hs6, Hs6)}, K(B,B) = {Ks(B1, B1)}, g_b^2/g_h^2 = K(H,H)/K(B,B) = {gb2_over_gh2} '
      f'= {float(gb2_over_gh2):.6f}; kappa = {r["kappa"]} = {float(sp.sympify(r["kappa"])):.6f}')
OUT['squashed'] = dict(r, gb2_over_gh2=str(gb2_over_gh2))
# the W5 referee's ratio, own random check
rng = np.random.default_rng(7)
hN = [np.array(gen(10, e64, A, B), float) for A in range(10) for B in range(A + 1, 10) if (A < 6) == (B < 6)]
pN = [np.array(gen(10, e64, A, B), float) for A in range(10) for B in range(A + 1, 10) if (A < 6) != (B < 6)]
PsiN = np.diag([1.0] * 6 + [-1.0] * 4)
KN = lambda X, Y: -np.trace(X @ PsiN @ Y @ PsiN)
rat = []
for _ in range(100):
    X = sum(rng.normal() * m for m in hN); Y = sum(rng.normal() * m for m in pN); Z = sum(rng.normal() * m for m in pN)
    rat.append(KN(X, Y @ Z - Z @ Y) / KN(X @ Y - Y @ X, Z))
print(f'K_majorant(X,[Y,Z]) / K_majorant([X,Y],Z), X in h, Y, Z in p, 100 random triples: [{min(rat):+.12f}, {max(rat):+.12f}]')
OUT['ratio_majorant'] = [float(min(rat)), float(max(rat))]
json.dump(OUT, open(HERE / 'ref_ymsign_output.json', 'w'), indent=1)
print('done')
