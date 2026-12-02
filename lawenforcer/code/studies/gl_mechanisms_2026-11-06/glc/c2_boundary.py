"""Test GL-C, C2 boundary region (decisive for reading BR; protocol s.3.5): the O(n) beta function of the norm coupling
through five loops, Kleinert, Neu, Schulte-Frohlinde, Chetyrkin, Larin, Phys. Lett. B272 (1991) 39 [hep-th/9503230],
eq. (analbeta): with u = g/16pi^2, V = (g/4!)(phi.phi)^2,
  du/dln mu^2 = c1 u^2 + c2 u^3 + c3 u^4 + c4 u^5 + c5 u^6.
In W1's normalisation (V = lambda_N (phi.phi)^2/4, g = 6 lambda_N, t = ln mu):
  d lambda_N/dt = sum_k b_k lambda_N^(k+1),  b_k = c_k 6^(k+1) / (3 (16 pi^2)^k).
Reports, for n = 128: the coefficients; for each truncation k = 1..5 the positive zeros of beta (UV fixed points);
the RG time T_k(lambda_max -> 1); the relative size of each term at lambda_N = 0.25, 0.5, 1, 2; the large-n
comparison. Applies the frozen BR rule. Usage: python c2_boundary.py > c2_boundary_run<N>_output.txt"""
import sys, math, json
import numpy as np
from scipy.integrate import quad
sys.stdout.reconfigure(encoding='utf-8')
import glc_common as G

H = G.assert_frozen()
print('frozen protocol prefix sha256', H)
z3, z4, z5, z6, z7 = 1.2020569031595943, 1.0823232337111382, 1.0369277551433699, 1.0173430619844491, 1.0083492773819228
K = 16 * math.pi ** 2


def coeffs(n):
    c1 = (n + 8) / 6
    c2 = -(3 * n + 14) / 6
    c3 = (33 * n ** 2 + 922 * n + 2960 + 96 * z3 * (5 * n + 22)) / 432
    c4 = -(-5 * n ** 3 + 6320 * n ** 2 + 80456 * n + 196648 + 96 * z3 * (63 * n ** 2 + 764 * n + 2332)
           - 288 * z4 * (5 * n + 22) * (n + 8) + 1920 * z5 * (2 * n ** 2 + 55 * n + 186)) / 7776
    c5 = (13 * n ** 4 + 12578 * n ** 3 + 808496 * n ** 2 + 6646336 * n + 13177344
          + 16 * z3 * (-9 * n ** 4 + 1248 * n ** 3 + 67640 * n ** 2 + 552280 * n + 1314336)
          + 768 * z3 ** 2 * (-6 * n ** 3 - 59 * n ** 2 + 446 * n + 3264)
          - 288 * z4 * (63 * n ** 3 + 1388 * n ** 2 + 9532 * n + 21120)
          + 256 * z5 * (305 * n ** 3 + 7466 * n ** 2 + 66986 * n + 165084)
          - 9600 * z6 * (n + 8) * (2 * n ** 2 + 55 * n + 186)
          + 112896 * z7 * (14 * n ** 2 + 189 * n + 526)) / 124416
    return [c1, c2, c3, c4, c5]


# control: n = 1 single-component values (standard: 3, -17/3, 145/8 + 12 zeta3 for d g / d ln mu in units of 16pi^2)
c = coeffs(1)
print(f'control n = 1: 2 c_k = {2 * c[0]:.6f}, {2 * c[1]:.6f}, {2 * c[2]:.6f} (expect 3, -5.666667, {145 / 8 + 12 * z3:.6f}); '
      f'2 c4 = {2 * c[3]:.4f}, 2 c5 = {2 * c[4]:.4f}')
n = 128
c = coeffs(n)
b = [ck * 6 ** (k + 2) / (3 * K ** (k + 1)) for k, ck in enumerate(c)]
print(f'n = {n}: b_k (d lambda_N/dt = sum b_k lambda^(k+1)): ' + ', '.join(f'{x:+.6e}' for x in b))
print(f'   checks: b_1 = 2(n+8)/16pi^2 = {2 * (n + 8) / K:.6f}; b_2 = -12(3n+14)/(16pi^2)^2 = {-12 * (3 * n + 14) / K ** 2:.6f}')
out = dict(protocol_sha256=H, n=n, c=c, b=b, truncations=[])


def beta(lam, k):
    return sum(b[j] * lam ** (j + 2) for j in range(k))


Tone = None
for k in range(1, 6):
    # positive zeros of beta/lambda^2 = sum_j b_j lambda^j
    poly = np.array([b[j] for j in range(k)][::-1])
    roots = np.roots(poly) if k > 1 else np.array([])
    pos = sorted(r.real for r in roots if abs(r.imag) < 1e-10 and r.real > 0)
    rec = dict(k=k, fixed_points=pos)
    for lmax in (2.0, 4.0, math.inf):
        if pos and pos[0] <= lmax:
            rec[f'T_{lmax}'] = None
            continue
        if lmax == math.inf:
            val = quad(lambda x: 1 / beta(x, k), 1.0, 50.0, limit=200)[0] + quad(lambda y: 1 / (beta(1 / y, k) * y * y), 1e-12, 1 / 50.0, limit=200)[0]
        else:
            val = quad(lambda x: 1 / beta(x, k), 1.0, lmax, limit=200)[0]
        rec[f'T_{lmax}'] = val
    out['truncations'].append(rec)
    fp = ', '.join(f'{p:.4f}' for p in pos) if pos else 'none'
    f_ = lambda v: 'undefined (above a fixed point)' if v is None else f'{v:.5f}'
    print(f'truncation k = {k}: UV fixed points at lambda_N = {fp}; T(2 -> 1) = {f_(rec["T_2.0"])}, T(4 -> 1) = {f_(rec["T_4.0"])}, '
          f'T(inf -> 1) = {f_(rec["T_inf"])} e-folds')
print('relative size of the k-loop term to one loop:')
for lam in (0.25, 0.5, 1.0, 2.0):
    rel = [b[j] * lam ** j / b[0] for j in range(5)]
    print(f'   lambda_N = {lam}: ' + ', '.join(f'{r:+.4f}' for r in rel))
    out[f'rel_{lam}'] = rel
# large n
aLO = n / (8 * math.pi ** 2); a1 = b[0]
print(f'large n: leading (bubble-chain) rate n/8pi^2 = {aLO:.5f} vs one loop (n+8)/8pi^2 = {a1:.5f}; '
      f'T(inf -> 1): {1 / aLO:.5f} vs {1 / a1:.5f} e-folds (difference {1 / aLO - 1 / a1:+.5f})')
x1 = 6 * n / K
print(f'O(1/n) series: with x = 6 n lambda_N/16pi^2 = {x1:.4f} lambda_N, the k-loop term relative to one loop at '
      f'lambda_N = 1 is ' + ', '.join(f'{b[j] / b[0]:+.4f}' for j in range(1, 5)) + ' (each O(x^(k-1)/n) at large n)')
out['large_n'] = dict(aLO=aLO, a1=a1, T_LO=1 / aLO, T_1L=1 / a1)
# BR rule (frozen s.3.6)
anyfp = any(r['fixed_points'] for r in out['truncations'])
Tinf = [r['T_inf'] for r in out['truncations'] if r['T_inf'] is not None]
spread = (max(Tinf) - min(Tinf)) if Tinf else None
br = 'BR-CONTROLLED' if (not anyfp and spread is not None and spread <= math.log(1.25)) else 'BR-UNCONTROLLED'
print(f'truncations with a UV fixed point: {[r["k"] for r in out["truncations"] if r["fixed_points"]]}; '
      f'T(inf -> 1) of the others: {[round(x, 5) for x in Tinf]} (spread {spread if spread is None else round(spread, 5)} e-fold)')
print('READING BR (frozen rule s.3.6):', br)
out['BR'] = br
json.dump(out, open(G.HERE / 'c2_boundary_output.json', 'w'), indent=1, default=float)
