# Referee Q, item 1, sub-case a (A, B complex; 16 parameters, 13 observables): continuation from the UNTIED quark fit.
# usage: py -3.11 rq_cont_a.py SCALE NQUARK SEED
# Idea. In the tied family M_e = r(A - 3 rho B) lies in the complex span of M_u and M_d: M_e = g (M_u - al M_d), al and g
# complex and free (al, g <-> r, rho is a bijection). So: (1) fit the ten quark observables with complex extended
# textures M_u, M_d (REPORT_Q3's V2, 12 parameters: a two-parameter set of solutions or near-solutions);
# (2) for each, choose al to give the charged-lepton mass RATIOS (two real conditions on one complex number) and |g|
# for m_tau; (3) polish all 13 residuals in all coordinates; (4) basin hopping.
import sys, json
import numpy as np
from rq_core import *

scale, nq, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(seed)
T = tgt(scale)


def cz(x):
    return np.exp(x[0::2] + 1j * x[1::2])


def qmats(x):
    z = cz(x); return V2(*z[0:4]), V2(*z[4:8])


def qfun(x):
    Mu, Md = qmats(x)
    r = res13(obs13(Mu, Md, np.eye(3)), T, QIDX)
    return np.concatenate([r, np.zeros(6)])


def full_mats(x):          # x: 16 quark coordinates, then log|al|, arg al, log|g|
    Mu, Md = qmats(x[:16]); al = np.exp(x[16] + 1j * x[17])
    return Mu, Md, np.exp(x[18]) * (Mu - al * Md)


def ffun(x):
    r = res13(obs13(*full_mats(x)), T)
    return np.concatenate([r, np.zeros(6)])


def lep_ratio(p, Mu, Md):
    Me = Mu - np.exp(p[0] + 1j * p[1]) * Md
    m = left(Me)[0]
    return [np.log(m[0] / m[1] / (T[6] / T[7])) / 0.03, np.log(m[1] / m[2] / (T[7] / T[8])) / 0.03]


def quark_start():
    while True:
        a = real_v2_exact(T[0:3], rng.choice([-1, 1], 3), rng.random())
        b = real_v2_exact(T[3:6], rng.choice([-1, 1], 3), rng.random())
        if a is not None and b is not None:
            break
    z = np.concatenate([a * rng.choice([-1, 1], 4), b * rng.choice([-1, 1], 4)]).astype(complex)
    z = z * np.exp(1j * rng.normal(scale=rng.choice([0.1, 1.0, 3.0]), size=8))
    return np.ravel(np.column_stack([np.log(np.abs(z)), np.angle(z)]))


allres = []
nfound = 0
for iq in range(nq):
    s = least_squares(qfun, quark_start(), method='lm', x_scale='jac', max_nfev=3000)
    cq = 2 * s.cost
    if cq > 8.0:
        continue
    nfound += 1
    Mu, Md = qmats(s.x); zu = cz(s.x[:8]); zd = cz(s.x[8:16])
    cands = []
    for k in range(24):
        if k < 16:
            al = zu[k % 4] / zd[k % 4] * (1 + rng.normal(scale=10 ** rng.uniform(-4, 0)) * np.exp(1j * rng.uniform(0, 6.3)))
        else:
            al = (T[2] / T[5]) * 10 ** rng.uniform(-3, 3) * np.exp(1j * rng.uniform(0, 6.3))
        try:
            t = least_squares(lep_ratio, [np.log(abs(al)), np.angle(al)], args=(Mu, Md), method='lm', max_nfev=400)
        except Exception:
            continue
        cands.append((2 * t.cost, t.x))
    cands.sort(key=lambda c: c[0])
    seen = []
    for cl, p in cands[:6]:
        if any(abs(p[0] - q[0]) < 1e-3 and abs(np.exp(1j * p[1]) - np.exp(1j * q[1])) < 1e-3 for q in seen):
            continue
        seen.append(p)
        Me = Mu - np.exp(p[0] + 1j * p[1]) * Md
        g = np.log(T[8] / left(Me)[0][2])
        x0 = np.concatenate([s.x, p, [g]])
        try:
            f = least_squares(ffun, x0, method='lm', x_scale='jac', max_nfev=4000)
        except Exception:
            continue
        allres.append((2 * f.cost, f.x, cq, cl))
    if allres:
        allres.sort(key=lambda r: r[0])
        print(f'a {scale} quark sol {nfound} (of {iq+1} starts; chi2_q {cq:.3f}): lowest tied ' +
              ' '.join(f'{r[0]:.3f}' for r in allres[:6]), flush=True)
        json.dump([dict(chi2=float(r[0]), x=[float(v) for v in r[1]]) for r in allres[:20]],
                  open(f'ckpt_cont_a_{scale}_{seed}.json', 'w'))
print(f'cont a {scale}: {nfound} quark solutions, {len(allres)} tied fits; 15 lowest:',
      ' '.join(f'{r[0]:.3f}' for r in allres[:15]), flush=True)
best = None
for c, x, cq, cl in allres[:5]:
    p = polish(ffun, x)
    p2 = hop(ffun, p[1], rng, n=100)
    p2 = polish(ffun, p2[1])
    print(f'  polished {c:.5f} -> {p[0]:.6f} -> hop {p2[0]:.6f}', flush=True)
    if best is None or p2[0] < best[0]:
        best = p2
Mu, Md, Me = full_mats(best[1])
o = obs13(Mu, Md, Me); r = res13(o, T)
print(f'BEST cont a {scale}: chi2 = {best[0]:.6f}')
for k in range(13):
    print(f'  {N13[k]:6s} fit {o[k]:.5e} obs {T[k]:.5e} ratio {abs(o[k])/T[k]:.4f} pull {r[k]:+.2f}')
for nm, M in (('M_u', Mu), ('M_d', Md), ('M_e', Me)):
    print(f'  {nm}: a0/a2 = {M[1,1]/M[0,0]:.5g}  a1/a2 = {M[0,1]/M[0,0]:.5g}  c/a0 = {M[0,2]/M[1,1]:.5g}')
# independent check that the point is in the tied family: recover r, rho, A, B and rebuild
al = np.exp(best[1][16] + 1j * best[1][17]); g = np.exp(best[1][18])
# M_e = g(M_u - al M_d);  M_d = r(A + rho B), M_e = r(A - 3 rho B), M_u = A + B
# => A = (3 M_d + M_e)/(4r), B = (M_d - M_e)/(4 r rho); M_u = A + B fixes r, rho from M_u = [M_e/g + al M_d]:
#    coefficient of M_d: 3/(4r) + 1/(4 r rho) = al ;  coefficient of M_e: 1/(4r) - 1/(4 r rho) = 1/g
r_ = 1.0 / (al + 1.0 / g); rho_ = 1.0 / (4 * r_ * (al - 3.0 / (4 * r_)))
A = (3 * Md + Me) / (4 * r_); B = (Md - Me) / (4 * r_ * rho_)
o2 = obs13(A + B, r_ * (A + rho_ * B), r_ * (A - 3 * rho_ * B))
print(f'  rebuilt from A, B, r = {r_:.5g}, rho = {rho_:.5g}: chi2 = {np.sum(res13(o2, T)**2):.6f}')
print('  A coefficients (a0,a1,a2,c):', np.array2string(np.array([A[1,1], A[0,1], A[0,0], A[0,2]]), precision=5))
print('  B coefficients (a0,a1,a2,c):', np.array2string(np.array([B[1,1], B[0,1], B[0,0], B[0,2]]), precision=5))
json.dump(dict(scale=scale, chi2=float(best[0]), x=[float(v) for v in best[1]]), open(f'best_cont_a_{scale}_{seed}.json', 'w'))
