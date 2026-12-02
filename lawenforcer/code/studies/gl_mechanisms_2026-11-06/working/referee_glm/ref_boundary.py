"""Referee GL-M, check 3: the boundary-region reading (R9, D1, D1a).
Coefficients transcribed by the referee from Kleinert, Neu, Schulte-Frohlinde, Chetyrkin, Larin, hep-th/9503230, eq. (8)
(read from the arXiv PDF in this session): with L ⊃ (16 pi^2/4!) g (phi.phi)^2, beta(g) = dg/dln mu^2 =
  g^2 (n+8)/6 - g^3 (3n+14)/6 + g^4/432 [...] - g^5/7776 [...] + g^6/124416 [...].
W1's normalisation: V = lambda_N (phi.phi)^2/4, so g = 6 lambda_N/(16 pi^2) and
  d lambda_N/d ln mu = sum_k b_k lambda_N^(k+1),  b_k = 2 c_k 6^k/(16 pi^2)^k   (c_k the coefficient of g^(k+1)).
Computes, for n = 128 (GL-C control) and n = 248:
  (a) b_k, UV fixed points, T_k(inf -> 1), the large-n time 8 pi^2/n;
  (b) the anchor dependence of Lambda_c/Lambda_b = exp(T_k(inf->l0) - T_1(inf->l0)) for l0 = 0.25, 0.5, 1;
  (c) Pade approximants of beta/lambda^2 from the five coefficients: zeros, poles, T(inf -> 1);
  (d) the fixed-point truncations (k = 2, 4): the scale where lambda_N reaches X, relative to the one-loop pole,
      and the X at which that ratio is 1.373 (P_A's smallest miss factor);
  (e) the 't Hooft-like reading: scheme dependence of T_3 (a one-parameter change of the three-loop coefficient)."""
import math, json
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

z3, z4, z5, z6, z7 = 1.2020569031595943, 1.0823232337111382, 1.0369277551433699, 1.0173430619844491, 1.0083492773819228
K = 16 * math.pi ** 2

def cg(n):
    c1 = (n + 8) / 6
    c2 = -(3 * n + 14) / 6
    c3 = (33 * n**2 + 922 * n + 2960 + z3 * 96 * (5 * n + 22)) / 432
    c4 = -(-5 * n**3 + 6320 * n**2 + 80456 * n + 196648 + z3 * 96 * (63 * n**2 + 764 * n + 2332)
           - z4 * 288 * (5 * n + 22) * (n + 8) + z5 * 1920 * (2 * n**2 + 55 * n + 186)) / 7776
    c5 = (13 * n**4 + 12578 * n**3 + 808496 * n**2 + 6646336 * n + 13177344
          + z3 * 16 * (-9 * n**4 + 1248 * n**3 + 67640 * n**2 + 552280 * n + 1314336)
          + z3**2 * 768 * (-6 * n**3 - 59 * n**2 + 446 * n + 3264)
          - z4 * 288 * (63 * n**3 + 1388 * n**2 + 9532 * n + 21120)
          + z5 * 256 * (305 * n**3 + 7466 * n**2 + 66986 * n + 165084)
          - z6 * (n + 8) * 9600 * (2 * n**2 + 55 * n + 186)
          + z7 * 112896 * (14 * n**2 + 189 * n + 526)) / 124416
    return [c1, c2, c3, c4, c5]

c = cg(1)
print('n = 1 control, d g/d ln mu (2 c_k): ', [round(2 * x, 6) for x in c], '(expect 3, -5.666667, 32.549683, -271.6058, 2848.5683)')

def Tpole(P, lo, hi=math.inf):
    """time int_lo^hi dl / (l^2 P(l)) (P = beta/lambda^2), split for the infinite range."""
    if hi < math.inf:
        return quad(lambda x: 1 / (x * x * P(x)), lo, hi, limit=400)[0]
    return quad(lambda x: 1 / (x * x * P(x)), lo, 50.0, limit=400)[0] + quad(lambda y: 1 / P(1 / y), 1e-14, 1 / 50.0, limit=400)[0]

def pade(cs, L, M):
    """[L/M] Pade of sum cs[j] x^j: returns numerator p (len L+1), denominator q (len M+1, q0 = 1)."""
    N = L + M
    a = list(cs[:N + 1])
    if M == 0:
        return np.array(a[:L + 1]), np.array([1.0])
    A = np.array([[a[L + i - j] if 0 <= L + i - j < len(a) else 0.0 for j in range(1, M + 1)] for i in range(1, M + 1)])
    rhs = -np.array([a[L + i] for i in range(1, M + 1)])
    q = np.concatenate([[1.0], np.linalg.solve(A, rhs)])
    p = np.array([sum(a[i - j] * q[j] for j in range(0, min(i, M) + 1)) for i in range(L + 1)])
    return p, q

OUT = {}
for n in (128, 248):
    cc = cg(n)
    b = [2 * ck * 6 ** k / K ** k for k, ck in enumerate(cc, start=1)]   # b_k = 2 c_k 6^k / K^k
    print(f'\n=== n = {n}: b_k =', ', '.join(f'{x:+.6e}' for x in b))
    rec = dict(b=b)
    T = {}
    for k in range(1, 6):
        P = lambda x, k=k: sum(b[j] * x ** j for j in range(k))
        roots = np.roots(np.array(b[:k][::-1])) if k > 1 else []
        fps = sorted(r.real for r in roots if abs(r.imag) < 1e-12 and r.real > 0)
        T[k] = None if fps else Tpole(P, 1.0)
        print(f'  k = {k}: UV fixed points {[round(x, 4) for x in fps] or "none"}; T(inf -> 1) = {T[k]}')
        rec[f'k{k}'] = dict(fp=fps, T=T[k])
    TLN = 8 * math.pi ** 2 / n
    print(f'  large n: T = {TLN:.5f}; one loop {T[1]:.5f}')
    ratios = {f'k{k}': (math.exp(T[k] - T[1]) if T[k] is not None else None) for k in (3, 5)}
    ratios['largeN'] = math.exp(TLN - T[1])
    print('  Lambda_c/Lambda_b anchored at lambda_N = 1:', {k: (round(v, 4) if v else v) for k, v in ratios.items()})
    rec['ratios_anchor1'] = ratios
    # (b) anchor dependence
    for l0 in (0.25, 0.5, 1.0, 2.0):
        row = {}
        for k in (1, 3, 5):
            P = lambda x, k=k: sum(b[j] * x ** j for j in range(k))
            row[k] = Tpole(P, l0)
        rr = {f'k{k}': round(math.exp(row[k] - row[1]), 4) for k in (3, 5)}
        rr['largeN'] = round(math.exp(8 * math.pi ** 2 / n / l0 - row[1]), 4)
        print(f'  anchor lambda_N = {l0}: T_1 = {row[1]:.4f}; Lambda_c/Lambda_b = {rr}')
        rec[f'anchor_{l0}'] = rr
    # (c) Pade
    pad = {}
    for L, M in ((1, 1), (2, 1), (1, 2), (2, 2), (3, 1), (1, 3), (0, 1), (0, 2), (0, 3), (0, 4)):
        try:
            p, q = pade(b, L, M)
        except np.linalg.LinAlgError:
            continue
        zr = [r.real for r in np.roots(p[::-1]) if abs(r.imag) < 1e-12 and r.real > 0] if L > 0 else []
        pr = [r.real for r in np.roots(q[::-1]) if abs(r.imag) < 1e-12 and r.real > 0]
        Pf = lambda x, p=p, q=q: np.polyval(p[::-1], x) / np.polyval(q[::-1], x)
        if zr and (not pr or min(zr) < min(pr)):
            Tv = None; note = f'UV fixed point at {min(zr):.4f}'
        elif pr:
            Tv = None; note = f'pole of beta at lambda = {min(pr):.4f} (beta changes sign through infinity)'
        else:
            Tv = Tpole(Pf, 1.0); note = f'T = {Tv:.4f}, Lambda_c/Lambda_b = {math.exp(Tv - T[1]):.4f}'
        pad[f'[{L}/{M}]'] = dict(zeros=zr, poles=pr, T=Tv, note=note)
        print(f'  Pade [{L}/{M}]: {note}; positive zeros {[round(x, 3) for x in zr]}, poles {[round(x, 3) for x in pr]}')
    rec['pade'] = pad
    # (d) fixed-point truncations: where does lambda_N reach X, relative to the one-loop pole?
    for k in (2, 4):
        P = lambda x, k=k: sum(b[j] * x ** j for j in range(k))
        fp = rec[f'k{k}']['fp'][0]
        rows = []
        for X in (2.0, 4.0, 0.5 * fp, 0.9 * fp, 0.99 * fp, 0.999 * fp):
            if X >= fp:
                continue
            rows.append((round(X, 4), round(math.exp(Tpole(P, 1.0, X) - T[1]), 4)))
        need = brentq(lambda X: Tpole(P, 1.0, X) - T[1] - math.log(1.373), 1.0001, fp * (1 - 1e-12))
        print(f'  k = {k} (fixed point {fp:.4f}): Lambda(lambda_N = X)/Lambda_b: {rows}; ratio 1.373 needs X = {need:.5f} '
              f'({need / fp:.6f} of the fixed point)')
        rec[f'k{k}_reach'] = dict(rows=rows, X_for_1373=need, frac=need / fp)
    # (e) scheme dependence of the three-loop truncation: c3 -> c3 + delta (two-loop and one-loop are universal)
    for dl in (-0.5, -0.25, 0.25, 0.5):
        b3 = list(b[:3]); b3[2] = b[2] * (1 + dl)
        P = lambda x: sum(b3[j] * x ** j for j in range(3))
        roots = np.roots(np.array(b3[::-1])); fps = sorted(r.real for r in roots if abs(r.imag) < 1e-12 and r.real > 0)
        Tv = None if fps else Tpole(P, 1.0)
        print(f'  three-loop coefficient x{1 + dl:.2f}: ' + (f'UV fixed point {fps[0]:.3f}' if fps else
              f'T = {Tv:.4f}, Lambda_c/Lambda_b = {math.exp(Tv - T[1]):.4f}'))
    OUT[n] = rec
json.dump(OUT, open('ref_boundary_output.json', 'w'), indent=1, default=float)
