"""Referee check of GL-C's boundary-region reading (BR): the O(n) beta function through five loops from Kleinert,
Neu, Schulte-Frohlinde, Chetyrkin, Larin, hep-th/9503230, eq. (8) (read from the arXiv PDF on 6 Nov 2026), with
beta(g) = dg/d ln mu^2 for L = ... + (16 pi^2/4!) g (phi.phi)^2. In W1's normalisation V = lambda_N (phi.phi)^2/4:
g = 6 lambda_N/16pi^2 and d lambda_N/dt = sum_k b_k lambda_N^(k+1) with b_k = 2 (16pi^2/6) c_k (6/16pi^2)^(k+1).
Recomputed independently: b_k at n = 128 (and the n = 1 values 3, -17/3, 145/8 + 12 z3, -(3499/48 + 78 z3 - 18 z4 + 120 z5),
764621/2304 + ... as controls), the positive zeros of each truncation, T_k(lambda_max -> 1), the BR rule, and two
readings of the spread: (i) the pole-type truncations k = 1, 3, 5 and (ii) a Pade [1/1]-type resummation of the
two-loop truncation's ratio (information only).
Usage: python ref_br.py > ref_br_run1_output.txt"""
import math
import numpy as np
from fractions import Fraction as Fr
from scipy.integrate import quad
from scipy.optimize import brentq

z3, z4, z5, z6, z7 = 1.2020569031595943, 1.0823232337111382, 1.0369277551433699, 1.0173430619844491, 1.0083492773819228
K = 16 * math.pi ** 2
def c(n):
    return [(n + 8) / 6, -(3 * n + 14) / 6,
            (33 * n ** 2 + 922 * n + 2960 + z3 * 96 * (5 * n + 22)) / 432,
            -(-5 * n ** 3 + 6320 * n ** 2 + 80456 * n + 196648 + z3 * 96 * (63 * n ** 2 + 764 * n + 2332)
              - z4 * 288 * (5 * n + 22) * (n + 8) + z5 * 1920 * (2 * n ** 2 + 55 * n + 186)) / 7776,
            (13 * n ** 4 + 12578 * n ** 3 + 808496 * n ** 2 + 6646336 * n + 13177344
             + z3 * 16 * (-9 * n ** 4 + 1248 * n ** 3 + 67640 * n ** 2 + 552280 * n + 1314336)
             + z3 ** 2 * 768 * (-6 * n ** 3 - 59 * n ** 2 + 446 * n + 3264)
             - z4 * 288 * (63 * n ** 3 + 1388 * n ** 2 + 9532 * n + 21120)
             + z5 * 256 * (305 * n ** 3 + 7466 * n ** 2 + 66986 * n + 165084)
             - z6 * (n + 8) * 9600 * (2 * n ** 2 + 55 * n + 186)
             + z7 * 112896 * (14 * n ** 2 + 189 * n + 526)) / 124416]
c1 = c(1)
ref1 = [3, -17 / 3, 145 / 8 + 12 * z3, -(3499 / 48 + 78 * z3 - 18 * z4 + 120 * z5),
        764621 / 2304 + 7965 / 16 * z3 - 1189 / 8 * z4 + 987 * z5 + 45 * z3 ** 2 - 675 / 2 * z6 + 1323 * z7]
print('n = 1 control (d g/d ln mu = 2 c_k): ' + ', '.join(f'{2 * a:.6f} (lit. {b:.6f})' for a, b in zip(c1, ref1)))
nn = 128
cc = c(nn)
b = [2 * (K / 6) * ck * (6 / K) ** (k + 2) for k, ck in enumerate(cc)]
print(f'n = 128, W1 normalisation: b_1..b_5 = ' + ', '.join(f'{x:+.6f}' for x in b))
print(f'   GL-C (R5): +1.72246, -0.191525, +0.187422, -0.153192, +0.238434')
def beta(l, k):
    return sum(b[j] * l ** (j + 2) for j in range(k))
for k in range(1, 6):
    poly = [b[j] for j in range(k)][::-1]
    roots = np.roots(poly) if k > 1 else []
    pos = sorted(r.real for r in roots if abs(r.imag) < 1e-12 and r.real > 0)
    if pos:
        T2 = quad(lambda x: 1 / beta(x, k), 1, 2)[0] if pos[0] > 2 else None
        print(f'  k = {k}: UV fixed point(s) {", ".join(f"{p:.4f}" for p in pos)}; T(2 -> 1) = {T2 if T2 is None else round(T2, 5)}')
    else:
        Tinf = quad(lambda x: 1 / beta(x, k), 1, 50)[0] + quad(lambda y: 1 / (beta(1 / y, k) * y * y), 1e-14, 1 / 50)[0]
        T2 = quad(lambda x: 1 / beta(x, k), 1, 2)[0]
        print(f'  k = {k}: no positive zero; T(inf -> 1) = {Tinf:.5f}; T(2 -> 1) = {T2:.5f}')
# relative sizes
for l in (0.25, 0.5, 1.0, 2.0):
    print(f'  lambda_N = {l}: k-loop / one-loop = ' + ', '.join(f'{b[j] * l ** j / b[0]:+.4f}' for j in range(1, 5)))
# information: the time from lambda_N = 2 and 4 to 1 in the truncations (sensitivity of 'where lambda_N = 1 sits')
print('information: T(lambda_max -> 1) per truncation for lambda_max = 1.5, 2, 3:')
for lmax in (1.5, 2.0, 3.0):
    row = []
    for k in range(1, 6):
        poly = [b[j] for j in range(k)][::-1]
        roots = np.roots(poly) if k > 1 else []
        pos = sorted(r.real for r in roots if abs(r.imag) < 1e-12 and r.real > 0)
        row.append('n/a' if (pos and pos[0] <= lmax) else f'{quad(lambda x: 1 / beta(x, k), 1, lmax)[0]:.4f}')
    print(f'  lambda_max = {lmax}: ' + ', '.join(row))
# Pade [1/1] in lambda of beta/(b1 lambda^2) built from b1, b2, b3 (information only): 1 + p1 l / (1 + q1 l)
r1, r2 = b[1] / b[0], b[2] / b[0]
q1 = -r2 / r1; p1 = r1
pade = lambda l: b[0] * l * l * (1 + p1 * l / (1 + q1 * l))
zero = (-1 / (p1 + q1)) if (p1 + q1) < 0 else None
print(f'information: Pade[1/1] of the series to three loops: 1 + {p1:.4f} l/(1 + {q1:.4f} l); zero at l = {zero}; '
      f'T(inf -> 1) = {quad(lambda x: 1 / pade(x), 1, 50)[0] + quad(lambda y: 1 / (pade(1 / y) * y * y), 1e-14, 1 / 50)[0]:.5f}' if zero is None or zero < 0
      else f'information: Pade[1/1] zero at lambda_N = {zero:.3f} (a UV fixed point)')
