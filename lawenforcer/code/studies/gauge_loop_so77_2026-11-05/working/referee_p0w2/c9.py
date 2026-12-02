"""Claim 9: T1 kinetic signs on R^{7,7}, window, b^2 = c^2, and the effect of the other invariants quadratic in F
(gamma tr(F Phi^2 F), delta tr(F Phi F)) that the frozen protocol lists / allows."""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np, itertools
rng = np.random.default_rng(99)
eta = np.array([1, -1, -1, -1] + [1] * 6 + [-1] * 4, float)
plane, Vp, Vm = list(range(4)), list(range(4, 10)), list(range(10, 14))
basis, kind = [], []
for i in range(14):
    for j in range(i + 1, 14):
        X = np.zeros((14, 14)); X[i, j] = 1.0; X[j, i] = -eta[i] * eta[j]; basis.append(X)
        blk = lambda s: 'P' if s in plane else ('+' if s in Vp else '-')
        kind.append(''.join(sorted(blk(i) + blk(j))))
kind = np.array(kind)   # 'PP' so(1,3), '++' so(6), '--' so(4), '+-' boosts, '+P', '-P' mixed
def coeffs(al, be, ga, de, a, b, c):
    Phi = np.diag([a] * 4 + [b] * 6 + [c] * 4)
    out = {}
    for X, k in zip(basis, kind):
        val = al * np.trace(X @ X) + be * np.trace(X @ Phi @ X @ Phi) + ga * np.trace(X @ Phi @ Phi @ X) + de * np.trace(X @ Phi @ X)
        out.setdefault(k, []).append(val)
    return out
def one_sign_45(al, be, ga, de, a, b, c):
    o = coeffs(al, be, ga, de, a, b, c)
    v = np.concatenate([o['++'], o['--'], o['+-']])
    return bool(np.all(v > 1e-12) or np.all(v < -1e-12))
# (1) random test of the stated window (gamma = delta = 0), both signs of beta
mism = []; n = 0
for t in range(3000):
    al, be = rng.normal(size=2); b, c = rng.normal(size=2); a = -(6 * b + 4 * c) / 4
    num = one_sign_45(al, be, 0, 0, a, b, c)
    stated = (b * c < 0) and (-be * min(b * b, c * c) < al < be * abs(b * c))
    ratio_form = (b * c < 0) and (-min(b * b, c * c) < al / be < abs(b * c))
    if num != stated: mism.append((al, be, b, c, num, stated, ratio_form))
    n += num != ratio_form
print(f'window test (3000 random, gamma=delta=0): mismatches with the stated window: {len(mism)}; with beta>0 only: '
      f'{sum(1 for m in mism if m[1] > 0)}; with the ratio form -min(b^2,c^2) < alpha/beta < |bc|: {n}')
if mism: print('   example mismatch (alpha, beta, b, c, one-sign?, stated?):', tuple(np.round(mism[0][:4], 3)), mism[0][4:6])
# (2) block coefficients: compact so(6) per tr(XX), so(4), boosts
def block(al, be, ga, de, a, b, c):
    o = coeffs(al, be, ga, de, a, b, c)
    def k(name):
        X = basis[list(kind).index(name)]
        return o[name][0] / np.trace(X @ X)
    return {nm: round(k(nm), 10) for nm in ['++', '--', '+-', '+P', '-P', 'PP']}
print('block coefficients kappa (per tr XX) at the authors example (1/2,1,0,0; -1/2,1,-1):', block(0.5, 1, 0, 0, -0.5, 1, -1))
print('  -> plane-V+ ("+P") coefficient alpha + beta a b = 0: the 24 plane-V+ generators get NO T1 kinetic term in the example')
for (al, be, ga, de) in [(0.5, 1, 0.3, 0), (0.5, 1, 0, 0.2), (0.5, 1, -1, 0)]:
    print(f'  (alpha,beta,gamma,delta)=({al},{be},{ga},{de}), Phi=(-1/2,1,-1): kappa', block(al, be, ga, de, -0.5, 1, -1))
# (3) g4 = gL = gR with b^2 != c^2 when gamma = -beta; and b^2 = c^2 not sufficient when delta != 0
b, c = 1.0, -0.4; a = -(6 * b + 4 * c) / 4
k = block(0.3, 1.0, -1.0, 0, a, b, c)
print(f'gamma = -beta, b={b}, c={c} (b^2 != c^2): kappa_so6 = {k["++"]}, kappa_so4 = {k["--"]} (equal), boost {k["+-"]};'
      f' one sign for the 45: {one_sign_45(0.3, 1.0, -1.0, 0, a, b, c)}')
k = block(0.5, 1.0, 0, 0.1, -0.5, 1, -1)
print(f'delta = 0.1 (tr F Phi F), b = -c = 1: kappa_so6 = {k["++"]}, kappa_so4 = {k["--"]} -> g4 != gL although b^2 = c^2')
# (4) normalisation: unit su(4) and su(2) generators have the same vector trace on R^{7,7}
#     (spinor trace over S+ is 8 for both; vector trace of the so(6) / so(4) rotation generator in a 2-plane is -2 for both)
print('vector trace of a unit rotation in a V+ plane and in a V- plane:', np.trace(basis[list(kind).index('++')] @ basis[list(kind).index('++')]),
      np.trace(basis[list(kind).index('--')] @ basis[list(kind).index('--')]), ' (equal: equal kappa <=> equal couplings)')
# (5) is -Phi0 on the orbit of Phi0?  eigenvalue multiplicities with eigenspace signatures
for (a, b, c) in [(-0.5, 1, -1)]:
    ev = {}
    for v, sig in zip([a] * 4 + [b] * 6 + [c] * 4, eta):
        ev.setdefault(round(v, 6), []).append(int(sig))
    evn = {}
    for v, sig in zip([-a] * 4 + [-b] * 6 + [-c] * 4, eta):
        evn.setdefault(round(v, 6), []).append(int(sig))
    f = lambda d: {k: (v.count(1), v.count(-1)) for k, v in sorted(d.items())}
    print(f'Phi0 eigenvalue -> (p,q) of eigenspace: {f(ev)} ; -Phi0: {f(evn)} -> not on the same SO(7,7) orbit, so no Z2 forbids odd powers of Phi')
