"""Task C: where is the calculation reliable? Ratios (two-loop)/(one-loop) at the norm-only point c = lambda_N c_N as
functions of lambda_N, from the polynomial two-loop beta (poly13.npz) and W1's one-loop engine:
 (a) the norm (O(128) singlet) coupling's beta: singlet(b) = sum_ab b_aabb / (2 n (n+2));
 (b) the direction-dependent part: [beta(D5) - beta(X)] for competitors X (beta(X) = dV4/dt along the unit direction X);
 (c) the O(128)-symmetric linearisation: eigenvalues of d(beta)/dc at the norm-only point with gauge and Yukawa
     couplings off (singlet, rank-2 and rank-4 sectors), one loop and two loops;
 (d) the same ratio as (b) along actual two-loop trajectories from the norm-only start.
Usage: py -3.11 taskC.py > taskC.log"""
import sys, math, time, json
import numpy as np
import tl_paths
import glc_common as G
import tl_common as T

sys.stdout.reconfigure(encoding='utf-8')
t0 = time.time()
m = T.model(); poly = T.Poly(); w = m.w; C = m.C; B = w.M.B; n = C.n
U = poly.U; K16 = T.K16
lib = T.library(C)
names = list(lib); IV = np.array([B.val(lib[k]) for k in names])
iD5 = names.index('D5 (R rank-1)')
COMP = ['R=L rank-1 same vector', 'R colour-rank1 x su2 identity', 'R colour-identity x identity (max rank)', 'R colour-rank2 x up',
        'Phi identity (unitary)', 'Phi diag(1,0)']

# singlet functional on the 13-dim subspace (GL-C's singlet_lambda, per basis vector)
def singlet_of(c):
    V3E = G.V3Eval(w, c); tot = 0.0
    for X in m.groups:
        idx = m.probe[X][:1]
        V3 = V3E.v3(np.eye(n)[idx])
        tr = np.trace(V3[0][idx[0]])
        nX = m.gslices[X].stop - m.gslices[X].start
        tot += nX * tr
    return tot / (2 * n * (n + 2))
svec = np.array([singlet_of(U[:, k]) for k in range(13)])
sing = lambda c: svec @ (U.T @ c)
print('singlet(c_N) =', sing(w.cN), '(expect 1)', flush=True)

LAMS = [0.03, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0]
fam_z = [{'f': 0.0, 'y': 0.0}] * 3; g_z = {'4': 0.0, 'L': 0.0, 'R': 0.0}
print('\n(a0) pure O(128) (gauge, Yukawa off): two-loop/one-loop of the norm coupling beta; expect -12(3n+14)lam/(2(n+8) 16pi^2) = -0.1113 lam')
for lam in LAMS:
    c = lam * w.cN
    print(f'   lam {lam:5.2f}: {sing(poly.beta2_c(c, g_z, fam_z)) / sing(w.beta_c(c, g_z, fam_z)):+.5f}')

results = {}
def couplings_at(pat, fm, mu):
    gy1 = T.GY(m, T.fam0_of(fm, pat), loops=1, t_hi=math.log(max(mu, T.MR)) + 1e-9)
    return gy1.at(math.log(mu))

for (pat, fm) in (('D', 0.3), ('D', 0.5681), ('S', 1e-5)):
    for mu in (T.MR, 1e16):
        g, fam = couplings_at(pat, fm, mu)
        key = f'{pat}{fm:g}@{mu:.3e}'
        print(f'\n=== pattern {pat} {fm:g}, couplings at mu = {mu:.3e} GeV (one-loop run from m_R): g4 {g["4"]:.4f} g2 {g["R"]:.4f} '
              f'f {[round(cp["f"], 4) for cp in fam]} y3 {fam[2]["y"]:.4f}')
        print(f"{'lam':>5s} | {'(a) norm':>9s} | " + ' | '.join(f'{k[:28]:>28s}' for k in COMP))
        rows = []
        for lam in LAMS:
            c = lam * w.cN
            b1 = w.beta_c(c, g, fam); b2 = poly.beta2_c(c, g, fam)
            ra = sing(b2) / sing(b1)
            v1 = IV @ b1; v2 = IV @ b2
            rb = [(v2[iD5] - v2[names.index(k)]) / (v1[iD5] - v1[names.index(k)]) for k in COMP]
            d1 = [(v1[iD5] - v1[names.index(k)]) for k in COMP]
            rows.append(dict(lam=lam, ra=ra, rb=rb, d1=d1))
            print(f'{lam:5.2f} | {ra:+9.4f} | ' + ' | '.join(f'{x:+10.4f} (1L diff {y * K16:+9.4f})' for x, y in zip(rb, d1)))
        results[key] = rows
        # decomposition of the D5 - (R=L) and D5 - (colour-rank1 x identity) differences by coupling order at lam = 1
        a1 = U.T @ w.cN
        pc = poly.pieces_a(a1, g, fam)
        for k in COMP[:2] + COMP[4:5]:
            j = names.index(k)
            d1v = (IV[iD5] - IV[j]) @ w.beta_c(w.cN, g, fam)
            print(f'   by piece at lam = 1, D5 minus [{k}] (two-loop piece / one-loop difference): ' +
                  ', '.join(f'{p} {((IV[iD5] - IV[j]) @ (U @ v)) / K16 ** 2 / d1v:+.4f}' for p, v in pc.items()))
        # thresholds for the nearest competitor (R=L rank-1): linear interpolation on a fine grid
        fine = np.linspace(0.01, 6.0, 600)
        for k in COMP[:2]:
            j = names.index(k)
            rr = []
            for lam in fine:
                c = lam * w.cN
                rr.append(((IV[iD5] - IV[j]) @ poly.beta2_c(c, g, fam)) / ((IV[iD5] - IV[j]) @ w.beta_c(c, g, fam)))
            rr = np.abs(np.array(rr))
            def last_below(th):
                bad = np.where(rr >= th)[0]
                return fine[-1] if len(bad) == 0 else (fine[bad[0] - 1] if bad[0] > 0 else 0.0)
            print(f'   D5 vs [{k}]: |two-loop/one-loop| of the difference < 25 % up to lam = {last_below(0.25):.2f}; < 50 % up to lam = {last_below(0.5):.2f} '
                  f'(scan to 6; value at lam = 0.01: {rr[0]:.4f})')

# ---------------------------------------------------------------- (c) O(128) linearisation
print('\n(c) linearisation d(beta)/dc at c = lam c_N, gauge and Yukawa off (13-dim subspace); eigenvalues / lam (one loop, x16pi^2) and')
print('    / lam^2 (two loops, x(16pi^2)^2):')
lam = 1.0; a0 = lam * (U.T @ w.cN)
def jac(fun, a, h=1e-3):
    J = np.zeros((13, 13))
    for k in range(13):
        e = np.zeros(13); e[k] = 1.0
        D1 = (fun(a + h * e) - fun(a - h * e)) / (2 * h); D2 = (fun(a + 2 * h * e) - fun(a - 2 * h * e)) / (4 * h)
        J[:, k] = (4 * D1 - D2) / 3
    return J
J1 = jac(lambda a: U.T @ w.beta_c(U @ a, g_z, fam_z) * K16, a0)
J2 = jac(lambda a: poly.beta2_a(a, g_z, fam_z) * K16 ** 2, a0)
e1 = np.sort(np.linalg.eigvals(J1).real); e2 = np.sort(np.linalg.eigvals(J2).real)
print('   one loop :', np.round(e1, 4).tolist())
print('   two loops:', np.round(e2, 3).tolist())
print(f'   commutator |[J1, J2]| / (|J1||J2|) = {np.linalg.norm(J1 @ J2 - J2 @ J1) / (np.linalg.norm(J1) * np.linalg.norm(J2)):.1e}')
ev, vec = np.linalg.eig(J1)
order = np.argsort(ev.real); ev = ev.real[order]; vec = vec.real[:, order]
J2d = np.linalg.solve(vec, J2 @ vec)
print('   two-loop matrix in the one-loop eigenbasis (diagonal):', np.round(np.diag(J2d), 3).tolist())
r4 = np.diag(J2d)[:11].mean() / ev[:11].mean()
print(f'   rank-4 (shape) sector: one-loop exponent {ev[:11].mean():.4f} lam, two-loop {np.diag(J2d)[:11].mean():.3f} lam^2: '
      f'two-loop/one-loop = {r4 / K16:+.4f} lam; rank-2 sector: {ev[11]:.4f} lam, {np.diag(J2d)[11]:.3f} lam^2: {np.diag(J2d)[11] / ev[11] / K16:+.4f} lam; '
      f'singlet: {ev[12]:.4f} lam, {np.diag(J2d)[12]:.3f} lam^2: {np.diag(J2d)[12] / ev[12] / K16:+.4f} lam')

# ---------------------------------------------------------------- (d) along actual two-loop trajectories
print('\n(d) along the two-loop trajectory from the norm-only start (two-loop gauge): d/dt[V4(D5) - V4(X)], two-loop part / one-loop part')
for (Lb, lamN, pat, fm) in ((1e16, 1.0, 'D', 0.5681), (1e16, 0.3, 'D', 0.3), (1e16, 0.1, 'D', 0.3), (1e17, 1.0, 'D', 0.3)):
    tb = math.log(Lb)
    gy = T.GY(m, T.fam0_of(fm, pat), loops=2, t_hi=tb + 1e-9, t_lo=math.log(T.MR) - 3)
    fl = T.Flow(m, gy, lamN * w.cN, tb, math.log(T.MR) - 3, two=True, poly=poly)
    ts, nm = T.first_flat(fl, IV, names)
    print(f'  Lambda_b {Lb:.0e} lam_N {lamN} {pat} {fm:g}: mu* = {math.exp(ts):.4e} ({nm})')
    print(f"   {'mu':>10s} {'singlet lam':>11s} {'(a) norm':>9s} | " + ' | '.join(f'{k[:26]:>26s}' for k in COMP[:2] + COMP[4:5]))
    for x in np.linspace(0.0, 1.0, 9):
        t = tb + x * (ts - tb)
        c = fl.c(t); g, fam = gy.at(t)
        b1 = w.beta_c(c, g, fam); b2 = poly.beta2_c(c, g, fam)
        v1 = IV @ b1; v2 = IV @ b2
        print(f'   {math.exp(t):10.3e} {sing(c):11.4f} {sing(b2) / sing(b1):+9.4f} | ' +
              ' | '.join(f'{(v2[iD5] - v2[names.index(k)]) / (v1[iD5] - v1[names.index(k)]):+9.4f} (1L {(v1[iD5] - v1[names.index(k)]) * K16:+8.4f})' for k in COMP[:2] + COMP[4:5]))
json.dump(results, open(tl_paths.HERE / 'taskC.json', 'w'), indent=1, default=float)
print(f'\ndone in {time.time() - t0:.0f} s')
