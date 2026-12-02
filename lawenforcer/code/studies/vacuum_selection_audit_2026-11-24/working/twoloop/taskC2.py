"""Task C supplement: (a) the norm coupling's beta in absolute terms and by piece (the one-loop singlet beta has a zero
near lambda_N ~ 0.05-0.1 at the record's couplings, where the plain ratio is meaningless); (b) thresholds of the
direction-dependent ratio on a wider lambda_N range; (c) the O(128) sectors of the linearised flow, cleanly.
Usage: py -3.11 taskC2.py > taskC2.log"""
import sys, math, time
import numpy as np
import tl_paths
import glc_common as G
import tl_common as T

sys.stdout.reconfigure(encoding='utf-8')
m = T.model(); poly = T.Poly(); w = m.w; C = m.C; B = w.M.B; n = C.n
U = poly.U; K16 = T.K16
lib = T.library(C); names = list(lib); IV = np.array([B.val(lib[k]) for k in names]); iD5 = names.index('D5 (R rank-1)')

def singlet_of(c):
    V3E = G.V3Eval(w, c); tot = 0.0
    for X in m.groups:
        idx = m.probe[X][:1]
        V3 = V3E.v3(np.eye(n)[idx])
        tot += (m.gslices[X].stop - m.gslices[X].start) * np.trace(V3[0][idx[0]])
    return tot / (2 * n * (n + 2))
svec = np.array([singlet_of(U[:, k]) for k in range(13)])
sing = lambda c: svec @ (U.T @ c)
g_z = {'4': 0.0, 'L': 0.0, 'R': 0.0}; fam_z = [{'f': 0.0, 'y': 0.0}] * 3
LAMS = [0.03, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0]
print('(a) norm coupling: 16pi^2 d(lam_N)/dt at one loop and the two-loop term (also x 16pi^2), couplings at m_R, pattern D 0.5681')
g = dict(T.G0); fam = T.fam0_of(0.5681, 'D')
print(f"{'lam':>5s} {'1L total':>10s} {'1L pure O(128) 272 lam^2':>25s} {'1L gauge/Yukawa part':>21s} | {'2L total':>10s} {'2L pure -12(3n+14)lam^3/16pi^2':>31s} "
      f"{'2L/1L':>8s} {'2L/(1L pure)':>12s} {'2L pure/1L pure':>15s}")
for lam in LAMS:
    c = lam * w.cN
    b1 = sing(w.beta_c(c, g, fam)) * K16; b1p = sing(w.beta_c(c, g_z, fam_z)) * K16
    b2 = sing(poly.beta2_c(c, g, fam)) * K16; b2p = sing(poly.beta2_c(c, g_z, fam_z)) * K16
    print(f'{lam:5.2f} {b1:10.4f} {b1p:25.4f} {b1 - b1p:21.4f} | {b2:10.4f} {b2p:31.4f} {b2 / b1:+8.4f} {b2 / b1p:+12.4f} {b2p / b1p:+15.4f}')
a1 = U.T @ w.cN
print('   two-loop singlet beta by piece at lam = 1 (x 16pi^2), each piece scales with its power of lam:')
pc = poly.pieces_a(a1, g, fam)
print('   ' + ', '.join(f'{p} {svec @ v / K16:+.4f}' for p, v in pc.items()))
# zero of the one-loop singlet beta
from scipy.optimize import brentq
f1 = lambda lam: sing(w.beta_c(lam * w.cN, g, fam))
try:
    print(f'   zero of the one-loop singlet beta at lam_N = {brentq(f1, 1e-4, 0.5):.4f} (gauge wave-function term against 272 lam^2)')
except Exception as e:
    print('   no zero found', e)

print('\n(b) D5 minus competitor, two-loop/one-loop of dV4/dt at the norm-only point, thresholds on 0 < lam <= 30')
fine = np.linspace(0.005, 30.0, 6000)
for (pat, fm) in (('D', 0.3), ('D', 0.5681), ('S', 1e-5)):
    for mu in (T.MR, 1e16):
        gy1 = T.GY(m, T.fam0_of(fm, pat), loops=1, t_hi=math.log(max(mu, T.MR)) + 1e-9)
        g, fam = gy1.at(math.log(mu))
        for k in ('R=L rank-1 same vector', 'R colour-rank1 x su2 identity'):
            j = names.index(k); dv = IV[iD5] - IV[j]
            # the ratio is exactly linear in lam on these competitors: r = r0 + r1 lam
            r = lambda lam: (dv @ poly.beta2_c(lam * w.cN, g, fam)) / (dv @ w.beta_c(lam * w.cN, g, fam))
            rr = np.array([r(l) for l in fine])
            r1 = (r(2.0) - r(1.0)); r0 = r(1.0) - r1
            lin = np.abs(rr - (r0 + r1 * fine)).max()
            def last_below(th):
                bad = np.where(np.abs(rr) >= th)[0]
                return fine[-1] if len(bad) == 0 else fine[max(bad[0] - 1, 0)]
            print(f'   {pat} {fm:g} @ {mu:.2e}: D5 vs [{k}]: ratio = {r0:+.4f} {r1:+.4f} lam (linearity check {lin:.1e}); zero at lam = {-r0 / r1:.2f}; '
                  f'|ratio| < 25 % for all lam up to {last_below(0.25):.2f}, < 50 % up to {last_below(0.5):.2f}; max |ratio| on (0, 3]: {np.abs(rr[fine <= 3]).max():.4f}')

print('\n(c) O(128) sectors of the linearised flow at c = lam c_N (gauge, Yukawa off), 13-dim subspace')
def jac(fun, a, h=1e-3):
    J = np.zeros((13, 13))
    for k in range(13):
        e = np.zeros(13); e[k] = 1.0
        D1 = (fun(a + h * e) - fun(a - h * e)) / (2 * h); D2 = (fun(a + 2 * h * e) - fun(a - 2 * h * e)) / (4 * h)
        J[:, k] = (4 * D1 - D2) / 3
    return J
a0 = U.T @ w.cN
J1 = jac(lambda a: U.T @ w.beta_c(U @ a, g_z, fam_z) * K16, a0)
J2 = jac(lambda a: poly.beta2_a(a, g_z, fam_z) * K16 ** 2, a0)
for nm, e1 in (('rank-4 (shape)', 24.0), ('rank-2 (norm fractions)', 288.0), ('singlet', 544.0)):
    # projector on the one-loop eigenspace
    ev, vec = np.linalg.eig(J1)
    sel = np.abs(ev.real - e1) < 1e-6
    Vs = vec[:, sel].real
    Q, _ = np.linalg.qr(Vs)
    # J2 restricted to the (invariant) subspace
    R2 = np.linalg.lstsq(Q, J2 @ Q, rcond=None)[0]
    leak = np.linalg.norm(J2 @ Q - Q @ R2) / np.linalg.norm(J2 @ Q)
    e2 = np.linalg.eigvals(R2).real
    print(f'   {nm:24s}: dimension {sel.sum():2d}; one-loop exponent {e1:.1f} lam/16pi^2; two-loop {np.round(np.unique(np.round(e2, 3)), 3).tolist()} lam^2/(16pi^2)^2 '
          f'(invariance leak {leak:.1e}); two-loop/one-loop = {e2.mean() / e1 / K16:+.4f} lam; 25 % at lam = {0.25 * e1 * K16 / abs(e2.mean()):.3f}, 50 % at lam = {0.5 * e1 * K16 / abs(e2.mean()):.3f}')
print('   literature check [H]: cubic-anisotropy two-loop term -(5n+82)/36 u^2 with u = 12 lam gives -4(5n+82) lam^2 = %.1f for n = 128; '
      'singlet: d/dlam[-12(3n+14) lam^3] = %.1f lam^2' % (-4 * (5 * 128 + 82), -36 * (3 * 128 + 14)))
# integrated effect of the rank-4 and rank-2 exponents between lam0 and lam* on the one-loop O(128) trajectory
for lam0, lams in ((1.0, 0.12), (0.3, 0.106), (0.1, 0.068)):
    i1 = lambda e: e / 272 * math.log(lam0 / lams)
    i2 = lambda e: e / (272 * K16) * (lam0 - lams)
    print(f'   lam_N {lam0} -> {lams}: integrated exponents [E]: rank-4 one loop {i1(24):.3f}, two-loop correction {i2(-2888):+.3f}; '
          f'rank-2 one loop {i1(288):.3f}, two-loop correction {i2(-8696):+.3f}')
