# -*- coding: utf-8 -*-
"""Exploratory supplement to control_bounds.py: optimum quotients, Guenther-corrected volume bound, W_B quotient U."""
import math
import numpy as np
from scipy.integrate import quad

MB = 2.435e18
a, b = 2.0817642254472726e-18, 1.5671203116181788e-18
volN = math.pi ** 5 * a ** 5 * b ** 3
fac12 = ((4 * math.pi) ** 6 * math.gamma(6) / 309.0) ** 0.1

def M12(q):                      # q = |Gamma| relative to N
    return (MB ** 2 * q / volN) ** 0.1

def sys_cyclic(k, s):
    best = float('inf'); j = np.arange(k)
    for e5, e3 in ((0.0, 0.0), (math.pi, math.pi)):
        t5 = (2 * math.pi * j / k + e5) % (2 * math.pi); t5 = np.minimum(t5, 2 * math.pi - t5)
        t3 = (2 * math.pi * ((j * s) % k) / k + e3) % (2 * math.pi); t3 = np.minimum(t3, 2 * math.pi - t3)
        dd = np.hypot(a * t5, b * t3)
        if e5 == 0.0:
            dd = dd[1:]
        if dd.size:
            best = min(best, float(dd.min()))
    return best

print('1. Optimum of min(M12 b, M12 sys) [and Lambda_s version] over k')
for lab, sgen in (('LR-preserving (s = 0)', lambda k: [0]), ('SM-preserving (best s)', lambda k: range(k))):
    best = (0, 0, 0); bestL = (0, 0)
    for k in range(1, 201):
        sy = max(sys_cyclic(k, s) for s in sgen(k))
        m = min(M12(k) * b, M12(k) * sy)
        if m > best[0]:
            best = (m, k, sy / b)
        mL = fac12 * m
        if mL > bestL[0]:
            bestL = (mL, k)
    print('  %-24s: max min(M12 b, M12 sys) = %.3f at k = %d (sys = %.3f b); in Lambda_s units %.2f (k = %d); '
          'k = 1 value %.3f' % (lab, best[0], best[1], best[2], bestL[0], bestL[1], M12(1) * b))

print('\n2. W_B Z3 lens quotient N_3 = (S5/Z3 x S3)/Z2 at the same radii')
q = 3; Mq = M12(q); Lq = Mq * fac12
sy = sys_cyclic(3, 0)
U = 0.5 * ((Lq * a) ** -2 + (Lq * b) ** -2)
print('  M12 a = %.3f, M12 b = %.3f, Ls a = %.2f, Ls b = %.2f, U(Ls) = %.3f (N: 0.111), sys = %.3f b, Ls sys = %.2f'
      % (Mq * a, Mq * b, Lq * a, Lq * b, U, sy / b, Lq * sy))
# W_B lift on the 4 of SU(4): eigenvalues (w,w,w,1); on Lambda^2 4 = 6: w^2 (x3, colour pairs), w (x3)
w = np.exp(2j * math.pi / 3)
W4 = np.diag([w, w, w, 1])
ev6 = sorted([np.round(W4[i, i] * W4[j, j], 6) for i in range(4) for j in range(i + 1, 4)], key=lambda z: np.angle(z))
print('  W_B eigenvalues on 6 = Lambda^2 4:', [complex(round(z.real, 3), round(z.imag, 3)) for z in ev6],
      '-> scalar omega on C^3 (and conj.): free Hopf action on S5')
for chi in (1, w ** -1, w):
    surv = [i for i in range(4) if abs(chi * W4[i, i] - 1) < 1e-9]
    print('  spin^c phase %s: invariant components of the 4 = %s' % (np.round(chi, 3), surv))

print('\n3. Guenther-corrected volume bound (sectional curvature <= 1/b^2): Vol(N)/|G| >= V_K(sys/2)')
vS7 = math.pi ** 4 / 3
def VK(r):
    return vS7 * quad(lambda t: (b * math.sin(t / b)) ** 7, 0, r)[0]
def sysmax(qrel):
    target = volN / qrel
    lo, hi = 1e-6 * b, math.pi * b          # ball radius r <= pi b
    if VK(hi) < target:
        return 2 * hi
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if VK(mid) < target:
            lo = mid
        else:
            hi = mid
    return 2 * lo
best = (0, 0)
for e in np.arange(0, 8.01, 0.05):
    qrel = 10 ** e
    smax = min(sysmax(qrel), math.pi * math.hypot(a, b))
    m = min(M12(qrel) * b, M12(qrel) * smax)
    if m > best[0]:
        best = (m, qrel, smax / b)
print('  optimum min(M12 b, M12 sys_max) = %.3f at |G|/2 = %.3g (sys_max = %.3f b; M12 a = %.3f); Lambda_s units %.2f'
      % (best[0], best[1], best[2], M12(best[1]) * a, fac12 * best[0]))
for Lt in (2, 3):
    qrel = (Lt / (M12(1) * b)) ** 10
    print('  M12 b = %d at |G|/2 = %.3g: Guenther sys_max = %.3f b -> M12 sys_max = %.3f' % (Lt, qrel, sysmax(qrel) / b,
                                                                                           Lt * sysmax(qrel) / b))

print('\n4. Warping check (toy): ds^2 = e^{2A(y)} dx^2 + dy^2 + R^2 dOmega_3, y in [0, L], A = -k y')
# 1/g^2 = (M^{D-2}/2) * int dy R^2 <|K|^2>_unit * Vol(S3_R)   (no warp factor: 4D YM Weyl invariance)
# Mbar^2 = M^{D-2} int dy e^{2A} Vol(S3_R)
for kL in (0.0, 1.0, 5.0, 20.0):
    L = 1.0
    Iw = quad(lambda y: math.exp(-2 * kL * y), 0, L)[0]
    print('  kL = %5.1f: int e^{2A} dy / L = %.4g  (Mbar^2 factor);  1/g^2 factor = 1 (warp-independent); '
          '(M_D l_K)^2 V_P(unwarped) = 2/g^2 unchanged' % (kL, Iw / L))
