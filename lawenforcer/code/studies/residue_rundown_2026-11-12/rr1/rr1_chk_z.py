"""rr1_chk_z.py -- CHK-Z of PROTOCOL_RR1.txt (12 Nov 2026).

The zeta / log-determinant regulator is a function of the total D^2 but is not admissible in ITL (S4)'s sense
(f = log is not integrable). Question: does thm:lock's first step, and the link to the SU(2)_R form factor, hold
for it in the continued form?

Continuation used [A, in the report]: for f_s(u) = u^(-s),
    F_s(m) = int_0^inf u (u+m)^(-s) du = m^(2-s) / ((s-1)(s-2))      (Re s > 2, continued),
    pi_s(q) = 4 int_0^1 x(1-x) (x(1-x) q)^(-s) dx = 4 q^(-s) B(2-s, 2-s)   (Re s < 2),
and f = eps * log u = -eps d/ds u^(-s) at s = 0 gives
    F(m)  = eps ( m^2 log(m)/2 - 3 m^2/4 ),      F''(m) = eps log m = f(m),
    pi(q) = eps (2/3) ( log q - 5/3 ).
Units: mu^2 = 1 (the one scale of the scheme). eps = +1: 'Tr log D^2' as it stands; eps = -1: the fermionic sign.

Z0 control: ITL C9a's kernel identity V(M,0..0) - V(m') = int_0^M f(u) K(u) du for an admissible cutoff
            (Gaussian), with the functions copied from itl_checks.py l.300-330.
Z1: the closed forms above against quadrature (the pi integral; F'' = f by finite differences).
Z2: the kernel identity for f = eps log, with F in closed form (the divergent part is a polynomial of degree <= 2
    in m with an m^2 coefficient that only shifts mu, so it cancels or is absorbed; stated in the report).
Z3: scan of M: where is rank one preferred over (a) the equal spread, (b) a two-way split, (c) a near-rank-one
    split, (d) random spectra of the same norm; and is pi < 0 somewhere on (0, 4M] in every such case?
numpy only.
"""
import sys
import numpy as np

rng = np.random.default_rng(2026111202)
results = []


def line(tag, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {tag}: {detail}")
    results.append(ok)
    return ok


def trap(y, x):
    return float(np.sum((y[1:] + y[:-1]) * np.diff(x)) / 2)


# ------------------------------------------------------------------ Z0 control (copied from itl_checks.py)
ugrid = np.linspace(0.0, 60.0, 240001)


def F_num(f, m):
    return trap(ugrid * f(ugrid + m), ugrid)


def kernel_rhs(f, M, mp, npts=200001):
    u = np.linspace(0.0, M, npts)
    K = (M - u) - sum(np.maximum(mk - u, 0.0) for mk in mp)
    return trap(f(u) * K, u)


gauss = lambda v: np.exp(-v ** 2)
dev0 = 0.0
for t in range(6):
    M = float(rng.choice([0.05, 0.5, 2.0]))
    mp = rng.dirichlet(np.ones(8)) * M
    lhs = F_num(gauss, M) + 7 * F_num(gauss, 0.0) - sum(F_num(gauss, m) for m in mp)
    rhs = kernel_rhs(gauss, M, mp)
    dev0 = max(dev0, abs(lhs - rhs) / max(1e-3, abs(lhs)))
line('Z0 control (ITL C9a)', dev0 < 1e-5, f'kernel identity for the Gaussian cutoff, 6 cases: max rel. dev {dev0:.1e}')


# ------------------------------------------------------------------ Z1 closed forms
def F_log(m, eps):
    m = np.asarray(m, float)
    out = np.zeros_like(m)
    pos = m > 0
    out[pos] = eps * (0.5 * m[pos] ** 2 * np.log(m[pos]) - 0.75 * m[pos] ** 2)
    return out


def pi_log(q, eps):
    return eps * (2.0 / 3.0) * (np.log(q) - 5.0 / 3.0)


# pi by quadrature: 4 int_0^1 x(1-x) log(x(1-x) q) dx  (integrable; midpoint rule)
xm = (np.arange(2000000) + 0.5) / 2000000
w = xm * (1 - xm)
dev_pi = 0.0
for q in (0.01, 0.7, 5.0, 40.0):
    num = 4 * float(np.mean(w * np.log(w * q)))
    dev_pi = max(dev_pi, abs(num - pi_log(q, 1.0)))
# F'' = f by central differences
dev_F = 0.0
for m in (0.05, 0.9, 3.0, 20.0):
    hh = 1e-4 * m
    d2 = (F_log(np.array([m + hh]), 1)[0] - 2 * F_log(np.array([m]), 1)[0] + F_log(np.array([m - hh]), 1)[0]) / hh ** 2
    dev_F = max(dev_F, abs(d2 - np.log(m)))
# the continuation: -d/ds of m^(2-s)/((s-1)(s-2)) and of 4 q^(-s) B(2-s,2-s) at s = 0, by finite differences in s
from math import lgamma, exp, log


def F_s(m, s):
    return m ** (2 - s) / ((s - 1) * (s - 2))


def pi_s(q, s):
    return 4 * q ** (-s) * exp(2 * lgamma(2 - s) - lgamma(4 - 2 * s))


ds = 1e-5
dev_c = 0.0
for m in (0.3, 2.0, 7.0):
    dF = -(F_s(m, ds) - F_s(m, -ds)) / (2 * ds)
    dev_c = max(dev_c, abs(dF - F_log(np.array([m]), 1.0)[0]))
    dP = -(pi_s(m, ds) - pi_s(m, -ds)) / (2 * ds)
    dev_c = max(dev_c, abs(dP - pi_log(m, 1.0)))
line('Z1 closed forms', dev_pi < 1e-5 and dev_F < 1e-5 and dev_c < 1e-6,
     f'pi(q) = (2/3)(log q - 5/3) against quadrature: {dev_pi:.1e}; F\'\' = log m by differences: {dev_F:.1e}; '
     f'-d/ds at s = 0 of the continued F_s and pi_s equals the closed forms: {dev_c:.1e}')


# ------------------------------------------------------------------ Z2 kernel identity for f = eps log
def V_log(ms, eps):
    return float(np.sum(F_log(np.asarray(ms, float), eps)))


def kernel_log(M, mp, eps, npts=2000001):
    # int_0^M eps log(u) K(u) du; K(0) = M - sum m' = 0 and K ~ c u near 0, so the integrand is bounded.
    u = (np.arange(npts) + 0.5) * (M / npts)
    K = (M - u) - sum(np.maximum(mk - u, 0.0) for mk in mp)
    return float(np.sum(eps * np.log(u) * K) * (M / npts))


dev2, n2 = 0.0, 0
for t in range(12):
    M = float(rng.choice([0.05, 0.5, 2.0, 6.0, 30.0]))
    mp = rng.dirichlet(np.ones(8)) * M
    for eps in (+1, -1):
        lhs = V_log([M] + [0.0] * 7, eps) - V_log(mp, eps)
        rhs = kernel_log(M, mp, eps)
        dev2 = max(dev2, abs(lhs - rhs) / max(1e-3, abs(lhs)))
        n2 += 1
line('Z2 kernel identity for f = eps log', dev2 < 1e-5,
     f'V(M,0..0) - V(m\') = int_0^M eps log(u) K(u) du with the closed-form (zeta-continued) F: {n2} cases, max rel. '
     f'dev {dev2:.1e}')

# ------------------------------------------------------------------ Z3 scan
Ms = np.exp(np.linspace(np.log(1e-3), np.log(1e3), 241))
rows, viol = [], 0
thr = {}
for eps in (+1, -1):
    first_pref = None
    for M in Ms:
        comps = {'spread': [M / 8] * 8, 'two': [M / 2, M / 2] + [0.0] * 6,
                 'near rank one': [M * (1 - 1e-3), M * 1e-3] + [0.0] * 6}
        for j in range(20):
            comps[f'rnd{j}'] = list(rng.dirichlet(np.ones(8)) * M)
        d = {k: V_log([M] + [0.0] * 7, eps) - V_log(v, eps) for k, v in comps.items()}
        pref_some = min(d.values()) < -1e-12 * max(1.0, M * M)       # cheaper than at least one competitor
        pref_all = max(d.values()) < -1e-12 * max(1.0, M * M)        # cheaper than every competitor tried
        qs = np.exp(np.linspace(np.log(4 * M * 1e-6), np.log(4 * M), 400))
        pi_min = float(np.min(pi_log(qs, eps)))
        if pref_some and pi_min >= 0:
            viol += 1
        if pref_some and first_pref is None:
            first_pref = M
        rows.append((eps, M, pref_some, pref_all, pi_min))
    thr[eps] = first_pref
e53 = float(np.exp(5.0 / 3.0))
# thresholds on a fine grid for eps = -1 (the fermionic sign), per competitor
fine = np.exp(np.linspace(np.log(0.5), np.log(50.0), 20001))


def first_M(comp):
    for M in fine:
        v = comp(M)
        if V_log([M] + [0.0] * 7, -1) - V_log(v, -1) < 0:
            return float(M)
    return None


t_near = first_M(lambda M: [M * (1 - 1e-4), M * 1e-4] + [0.0] * 6)
t_two = first_M(lambda M: [M / 2, M / 2] + [0.0] * 6)
t_spread = first_M(lambda M: [M / 8] * 8)
npref = {eps: sum(1 for r in rows if r[0] == eps and r[2]) for eps in (+1, -1)}
nall = {eps: sum(1 for r in rows if r[0] == eps and r[3]) for eps in (+1, -1)}
print('\nZ3  scan of M/mu^2 over [1e-3, 1e3], 241 points per sign, 23 competitor spectra per point')
print(f'      eps = +1 (f = +log): rank one cheaper than some competitor at {npref[1]} points, than all at {nall[1]}; '
      f'pi(q) < 0 for every q < e^(5/3) = {e53:.4f}, so pi < 0 near q = 0 at every M')
print(f'      eps = -1 (f = -log, the fermionic sign): rank one cheaper than some competitor at {npref[-1]} points '
      f'(first at M = {thr[-1]:.4f}), than all at {nall[-1]}; pi(q) < 0 exactly for q > e^(5/3) = {e53:.4f}')
print(f'      eps = -1 thresholds (fine grid): against a near-rank-one split M > {t_near:.4f} (e = {np.e:.4f}); against '
      f'the two-way split M > {t_two:.4f}; against the equal spread M > {t_spread:.4f}')
print(f'      so the smallest M with any rank-one preference has 4M = {4 * min(t_near, t_two, t_spread):.4f} > '
      f'{e53:.4f}: pi < 0 on part of (0, 4M]')
line('Z3 lock in the continued form', viol == 0 and npref[1] > 0 and npref[-1] > 0,
     f'violations (rank one preferred over some spectrum of equal norm, yet pi >= 0 on all of (0, 4M]): {viol} of '
     f'{npref[1] + npref[-1]} preferring points')

print(f'\n{sum(results)}/{len(results)} checks pass')
sys.exit(0 if all(results) else 1)
