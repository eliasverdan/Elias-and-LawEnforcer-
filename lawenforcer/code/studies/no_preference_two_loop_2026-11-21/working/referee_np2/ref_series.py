"""Referee NP2, task 2 (E1, E2, E3): independent recomputation of the closed-form numbers of np2_estimates.py and the
series part of np2_budget.py.

E1  O(N) one- and two-loop coefficients for N = 248 in the engine's normalisation V = (lam/4)(phi.phi)^2:
    (i) one loop from the functional 16pi^2 dV/dt = (1/2) tr(V''^2) on random points (N = 248);
    (ii) two loop from the general pure-scalar term  beta2_abcd = -2 sum_{3 pairings} l_abef l_cegh l_dfgh
         + sum_legs gamma2 l,  gamma2_ab = (1/12) l_acde l_bcde, with explicit tensors at N = 3, 4, 6, compared with
         -12(3N+14)/(16pi^2)^2 (the map of the textbook -(3N+14)/3 g^3 under g = 6 lam);
    (iii) the singlet s-wave a0 from explicit tensors (identical-particle normalisation), vs (N+2) lam/(16 pi);
    (iv) R = two-loop/one-loop as a function of a0; the pure one-loop O(248) trajectory a0(mu) from Lambda* at the
         actual MP-SC fixed points, against the record's a0 (REFEREE_MPSC MF2c: 0.5562 at mu_m, 0.73 at 2.2 mu_m,
         1.06 at 4.9 mu_m, 2.03 at 10.8 mu_m).
E2  scheme of "equal": MS-bar -> DR-bar shifts 1/alpha_i by -C_A(i)/(12 pi); difference for SU(4) vs SU(2);
    conversion with 0.62-0.66 (MP-SC S3) and 40 (MP-SC R3). For scale only: the gauge part of the static-potential
    (V-scheme) constant a1 = (31/9) C_A [L, memory].
E3  the record's b1..b5: k-loop/one-loop ratios; three-loop coefficient from the textbook formula (typed here) and its
    n^2 share; the share of the leading power of n in the four- and five-loop coefficients (polynomial structure read
    from glw_lib.on_coeffs, imported read-only); pole-to-lambda_h times for odd truncations and at leading order in
    1/N.
EXPECTED (written before the first run): E1 reproduces b1 = 3.2423, b2 = -0.36476, a0 = 4.9736 lam, R/a0 = 0.0226;
    the pure trajectory lies 5-15 % below the record's a0, most at mu_m. E2: 0.0531 -> 0.0008-0.0009. E3: ratios as in
    np2_budget; n^2 share 0.843; the leading power of n is NOT the largest part of c4 and c5 at n = 248.
"""
import math
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ref_common import Out  # noqa: E402
import numpy as np  # noqa: E402
from scipy.integrate import quad  # noqa: E402

o = Out('ref_series')
K16 = 16 * math.pi ** 2
N = 248
rng = np.random.default_rng(20261121)

# ------------------------------------------------------------------------------------------------ E1 (i) one loop
lam = 1.0
o('E1 (i) one loop from (1/2) tr(V\'\'^2), V = (lam/4)(phi.phi)^2, N = 248:')
vals = []
for _ in range(5):
    phi = rng.normal(size=N)
    p2 = phi @ phi
    Vpp = lam * (p2 * np.eye(N) + 2 * np.outer(phi, phi))
    half_tr = 0.5 * np.trace(Vpp @ Vpp)           # = 16 pi^2 dV/dt
    # dV/dt = (b1/4) lam^2 p2^2 -> b1 = 4 * half_tr / (K16 * p2^2)
    vals.append(4 * half_tr / (K16 * p2 ** 2))
b1 = vals[0]
o(f'   b1 = {b1:.7f} (spread over 5 points {max(vals) - min(vals):.1e}); 2(N+8)/16pi^2 = {2 * (N + 8) / K16:.7f}')
b1_LO = 2 * N / K16
o(f'   leading order in 1/N: 2N/16pi^2 = {b1_LO:.6f}; ratio {b1 / b1_LO:.5f}')

# ------------------------------------------------------------------------------------------------ E1 (ii) two loop


def sym_tensor(n, lam):
    d = np.eye(n)
    S = np.einsum('ab,cd->abcd', d, d) + np.einsum('ac,bd->abcd', d, d) + np.einsum('ad,bc->abcd', d, d)
    return 2 * lam * S, S          # l_abcd = d^4 V for V = (lam/4)(phi.phi)^2


o('E1 (ii) two loop from the general pure-scalar term with explicit tensors:')
for n in (3, 4, 6):
    l, S = sym_tensor(n, 1.0)
    T = np.einsum('abef,cegh,dfgh->abcd', l, l, l)
    pairs = T + np.transpose(T, (0, 2, 1, 3)) + np.transpose(T, (0, 3, 2, 1))
    g2 = np.einsum('acde,bcde->ab', l, l) / 12
    legs = (np.einsum('ae,ebcd->abcd', g2, l) + np.einsum('be,aecd->abcd', g2, l)
            + np.einsum('ce,abed->abcd', g2, l) + np.einsum('de,abce->abcd', g2, l))
    beta2 = -2 * pairs + legs                       # times 1/(16pi^2)^2
    # beta2 = 2 * b2' * S with b2' the coefficient of lam^3 (times (16pi^2)^2)
    coef = beta2[0, 0, 0, 0] / (2 * S[0, 0, 0, 0])
    resid = np.abs(beta2 - 2 * coef * S).max()
    o(f'   n = {n}: (16pi^2)^2 b2 = {coef:.6f}; -12(3n+14) = {-12 * (3 * n + 14)}; off-structure residual {resid:.1e}')
b2 = -12 * (3 * N + 14) / K16 ** 2
o(f'   N = 248: b2 = {b2:.7f} (record -0.36476); two-loop/one-loop = {b2 / b1:.5f} lam')

# ------------------------------------------------------------------------------------------------ E1 (iii) a0
o('E1 (iii) singlet s-wave a0 from explicit tensors (M_ab->cd = -l_abcd; |S> = sum_a |aa>/sqrt n; 1/2 for identical):')
for n in (3, 4, 6):
    l, S = sym_tensor(n, 1.0)
    MSS = -sum(l[a, a, c, c] for a in range(n) for c in range(n)) / n
    a0 = 0.5 * MSS / (16 * math.pi)
    o(f'   n = {n}: |a0|/lam = {abs(a0):.6f}; (n+2)/(16 pi) = {(n + 2) / (16 * math.pi):.6f}')
k_a0 = (N + 2) / (16 * math.pi)
o(f'   N = 248: a0 = {k_a0:.5f} lam (GLT K8: 250/16pi = 4.97359); strict a0 = 1/2 at lam = {0.5 / k_a0:.4f}, '
  f'lenient 1 at {1 / k_a0:.4f}')

# ------------------------------------------------------------------------------------------------ E1 (iv) R(a0)
r = b2 / b1
o('E1 (iv) R = |two-loop/one-loop| = |b2/b1| lam = c a0:')
o(f'   c = |b2/b1|/k_a0 = {abs(r) / k_a0:.5f}')
for a0 in (0.5, 0.5562, 0.5725, 1.0, 2.0, 2.487):
    o(f'   a0 = {a0:.4f}: lam = {a0 / k_a0:.4f}, R = {abs(r) * a0 / k_a0:.4f}')
# MP-SC 1L F:0.5 fixed points (from np2_start_sens_*.json: Lstar and mR_own at lambda_0 = 1e4)
pts = {'D': (1.062307276e15, 4.461855868e13), 'S': (1.063494e15, 4.460671401e13), 'H': (1.063418e15, 4.461673886e13)}
rec = [(1.0, 0.5562), (2.2, 0.73), (4.9, 1.06), (10.8, 2.03)]
o('   pure one-loop O(248) pole trajectory a0(mu) = k_a0/(b1 ln(Lambda*/mu)) vs the record (REFEREE_MPSC MF2c):')
for key, (Ls, mum) in pts.items():
    row = []
    for f, a_rec in rec:
        t = math.log(Ls / (f * mum))
        a = k_a0 / (b1 * t)
        row.append(f'{f:>4} mu_m: {a:.3f} vs {a_rec} ({a / a_rec - 1:+.1%})')
    o(f'   {key}: Lambda*/mu_m = {Ls / mum:.2f}; ' + '; '.join(row))
o('   (the record values are for the (0.5681, D) F:0.5 1L point at mu_m and along its rematched down-run)')
# time from the pole to lam = 0.5 (a0 = 2.49) and to the strict / lenient bounds
for lh in (1.0, 0.5, 0.2011, 0.1005):
    o(f'   one-loop time from the pole to lam = {lh:.4f} (a0 = {k_a0 * lh:.3f}): {1 / (b1 * lh):.4f} e-fold; '
      f'leading 1/N: {1 / (b1_LO * lh):.4f}')

# ------------------------------------------------------------------------------------------------ E2
o('E2 scheme of equal couplings:')
d_dr = (4 - 2) / (12 * math.pi)
o(f'   MS-bar vs DR-bar: delta(1/alpha_4 - 1/alpha_L) = (C_A(4) - C_A(2))/(12 pi) = {d_dr:.5f}')
for s in (0.62, 0.66):
    o(f'   x {s}: d ln rho\' = {s * d_dr:.4f}; d alpha_s = {s * d_dr / 40:.5f}')
o('   direction: equal in DR-bar => MS-bar 1/alpha_4 - 1/alpha_L = +0.053 at the start => start 0.042 e-fold above the')
o(f'   MS-bar meeting point (rate (b_4 - b_L)/2pi = {8 / (2 * math.pi):.4f}/e-fold) => rho\' up => alpha_s^SC down')
d_v = (31 / 9) * (4 - 2) / (4 * math.pi)
o(f'   for scale only [L]: gauge part of the V-scheme constant, (31/9)(C_A(4) - C_A(2))/(4 pi) = {d_v:.4f} '
  f'-> d ln rho\' {0.62 * d_v:.3f}-{0.66 * d_v:.3f}, d alpha_s {0.62 * d_v / 40:.4f}-{0.66 * d_v / 40:.4f}')
# scalar part of b_4 - b_L for B2 + Sigma (complex scalars: -(1/3) T(R) x multiplicity)
b4S = -(1 / 3) * (3 * 3 + 3 * 3 + 4 * 4)          # (10,1,3), (10,3,1), (15,2,2); Phi is an SU(4) singlet
bLS = -(1 / 3) * (2 * 10 + 0.5 * 2 + 0.5 * 15 * 2)   # (10,3,1), (1,2,2), (15,2,2)
o(f'   scalar parts: b_4^S = {b4S:.4f}, b_L^S = {bLS:.4f}, difference {b4S - bLS:.4f} (total b_4 - b_L = 8, gauge 22/3)')
o(f'   a threshold of the scalar-like content at kappa Lambda_b: delta(1/alpha_L - 1/alpha_4) = '
  f'{(b4S - bLS) / (2 * math.pi):.4f} ln kappa -> d alpha_s = {(b4S - bLS) / (2 * math.pi) * 0.64 / 40:.5f} ln kappa')

# ------------------------------------------------------------------------------------------------ E3
B = [3.2423, -0.36476, 0.61122, -0.52188, 0.98864]
o('E3 record series, k-loop term / one-loop term:')
for lamN in (0.11, 0.2, 0.3, 0.5, 0.7, 1.0, 2.0):
    rel = [B[k] * lamN ** k / B[0] for k in range(1, 5)]
    o(f'   lam = {lamN:4.2f} (a0 {k_a0 * lamN:5.2f}): ' + '  '.join(f'{k + 2}L {x:+.4f}' for k, x in enumerate(rel)))
z3 = 1.2020569031595942
c3 = (33 * N ** 2 + 922 * N + 2960) / 216 + 4 * (5 * N + 22) * z3 / 9      # V = (g/4!)(phi^2)^2, d g/dt units
b3 = c3 * 6 ** 3 / K16 ** 3
o(f'   three-loop (textbook, typed here): c3 = {c3:.2f}; b3 = {b3:.6f} (record 0.61122); n^2 share '
  f'{33 * N ** 2 / 216 / c3:.4f}; N = 1 check: {(33 + 922 + 2960) / 216:.4f} + {4 * 27 / 9:.0f} zeta3 '
  f'(known 145/8 = {145 / 8} + 12 zeta3)')

sys.path.insert(0, str(HERE.parents[2] / 'gl_mechanisms_2026-11-06' / 'glw'))
import glw_lib as L  # noqa: E402  (read-only; only on_coeffs / on_b are used)
bb = L.on_b(N)
o('   engine on_b(248): ' + ', '.join(f'{x:+.6f}' for x in bb))
# polynomial structure of c_L(n): fit exactly at small integer n
o('   polynomial structure of the Kleinert coefficients c_L(n) (du/dln mu^2 units), shares at n = 248:')
ns = np.arange(0, 8, dtype=float)
for Lk in range(5):
    cs = np.array([L.on_coeffs(float(x))[Lk] for x in ns])
    deg = max(1, Lk)
    pc = np.polyfit(ns, cs, deg)
    resid = np.abs(np.polyval(pc, ns) - cs).max()
    terms = [pc[i] * N ** (deg - i) for i in range(deg + 1)]
    tot = sum(terms)
    shares = ', '.join(f'n^{deg - i}: {terms[i] / tot:+.3f}' for i in range(deg + 1))
    o(f'   L = {Lk + 1}: degree {deg} (fit residual {resid:.1e}); total {tot:+.4e}; shares {shares}')
    if deg >= 2:
        o(f'      ratio (n^{deg - 1} term)/(n^{deg} term) at n = 248: {terms[1] / terms[0]:+.3f}')
# 't Hooft scaling of the leading power: L-loop term ~ a^(L+1) n^(p_L - L), a = n u
o('   leading powers: c1 ~ n, c2 ~ n, c3 ~ n^2, c4 ~ n^3, c5 ~ n^4 => in a = n u every L >= 2 enters at O(1/n)')
# O(1/n) part of the series (leading power of each c_L, L >= 2) in lambda_N units, and its partial sums
lead = []
for Lk in range(1, 5):
    cs = np.array([L.on_coeffs(float(x))[Lk] for x in ns])
    deg = max(1, Lk)
    pc = np.polyfit(ns, cs, deg)
    cl = pc[0] * N ** deg
    lead.append(cl * 6 ** (Lk + 2) / (3 * K16 ** (Lk + 1)))
o('   O(1/n) parts in lambda_N units (b_L^lead): ' + ', '.join(f'{x:+.5f}' for x in lead))
for lamN in (0.5, 1.0):
    rel = [lead[k] * lamN ** (k + 1) / B[0] for k in range(4)]
    o(f'   lam = {lamN}: O(1/n) parts / one loop: ' + '  '.join(f'{k + 2}L {x:+.4f}' for k, x in enumerate(rel)))


def pole_time(coefs, lam_h):
    """time from the pole (lam = inf) down to lam_h for beta = sum_k coefs[k] lam^(k+2); u = 1/lam."""
    m = len(coefs)

    def f(u):
        den = sum(coefs[k] * u ** (m - 1 - k) for k in range(m))
        return u ** (m - 1) / den
    val, err = quad(f, 0.0, 1.0 / lam_h, limit=200)
    return val


o('   pole-to-lam_h times (e-fold):')
for lh in (1.0, 0.5):
    t1 = pole_time(B[:1], lh)
    t3 = pole_time(B[:3], lh)
    t5 = pole_time(B[:5], lh)
    o(f'   lam_h = {lh}: 1L {t1:.4f}, 3L {t3:.4f}, 5L {t5:.4f}, leading 1/N {1 / (b1_LO * lh):.4f} '
      f'(GLW: 0.308, 0.173, 0.090 at 1)')
o.save()
