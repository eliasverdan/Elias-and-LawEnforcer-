"""Main-session check of the referee's MUST-FIX M1 on Test B1T (10 Nov 2026). Uses b1t_lib only (not the referee's
ref_lib). Own seeds, own larger search (32 lowest library + 11 special + 48 Gaussian starts at 0.999, 0.97, 0.9, 0.6
x_D5), own saddle check (12 kicked starts from D5_R and D5_L at x_D5 exactly).
(1) the GL-W family c = lambda_N A^2 + lambda_P P^2 + 2 s sqrt(lambda_N lambda_P) AP at W: is D5 first far from B1?
(2) the nearest face: the normal saved by the referee (r5_mindir.json), outcome at 2.898e-3 and 2.933e-3.
(3) the change of the quartic along the failing bidoublet direction at that boundary; the -P^2 direction.
(4) one of the referee's four saddle cases: +e1 at W, eps* 0.237.
Usage: python m1_check.py -> m1_check.json"""
import sys, json, math, time, pathlib, glob
sys.dont_write_bytecode = True
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
T = HERE.parents[1]
sys.path.insert(0, str(T / 'b1t'))
from b1t_lib import B1T, SETS, LB, STOP          # noqa: E402
from iru_lib import fmin                         # noqa: E402
from scipy.optimize import brentq                # noqa: E402
sys.stdout.reconfigure(encoding='utf-8')

b = B1T().setup_metric(); u = b.u; w = b.w; n = u.n
lamN, fm, pat = SETS['W']
C = w.C; idx = {}
for nm, nc in C.fields:
    o = C.off[nm]; idx[nm] = np.arange(o, o + 2 * nc)
iA = np.concatenate([idx['R'], idx['L']]); iP = idx['P']
A = lambda p: 0.5 * (p[iA] @ p[iA]); P = lambda p: 0.5 * (p[iP] @ p[iP])
cA2 = w.expand(lambda p: A(p) ** 2); cP2 = w.expand(lambda p: P(p) ** 2); cAP = w.expand(lambda p: A(p) * P(p))
print('check cN = A^2 + P^2 + 2AP: max residual', float(np.abs(cA2 + cP2 + 2 * cAP - b.cN).max()))
M = b.M; nN = b.nNM; basis = np.array(b.basis)
D5R = u.spS[b.names.index('D5_R')]; D5L = u.spS[b.names.index('D5_L')]
rng = np.random.default_rng(9110017)


def mdist(c):
    r = (c @ M @ b.cN) / nN ** 2
    d = c / r - b.cN
    return float(r), float(math.sqrt(d @ M @ d) / nN)


def xD5(sol):
    xend = float(sol.t[-1])
    grid = np.unique(np.concatenate([[0.0], np.geomspace(1e-9, xend, 400)]))
    vD = lambda x: float((b.ID5 @ sol.sol(x)).min())
    vals = np.array([vD(x) for x in grid]); k = np.nonzero(vals <= 0)[0]
    if not len(k):
        return None
    k = k[0]
    return brentq(vD, grid[k - 1], grid[k], xtol=1e-14, rtol=1e-12)


def saddle(c):
    starts = []
    for base in (D5R, D5L):
        for j in range(6):
            k = rng.normal(size=n)
            if j >= 3:                      # bidoublet-only kicks
                z = np.zeros(n); z[iP] = k[iP]; k = z
            k -= (k @ base) * base
            starts.append(base + 1e-2 * k / np.linalg.norm(k))
    val, x = fmin(u, c, np.array(starts), gtol=1e-10, ftol=1e-15)[0]
    lab, sig, _ = u.label(x)
    return float(val), lab, sig


def big(c):
    v = u.LibI @ c
    starts = list(u.spS) + [u.LibX[i] for i in np.argsort(v)[:32]] + list(rng.normal(size=(48, n)))
    val, x = fmin(u, c, np.array(starts), stop_below=STOP)[0]
    return float(val), x


def outcome_c(c0):
    v0 = u.LibI @ c0
    if v0.min() <= 0:
        return dict(out='UNBOUNDED-START')
    sol, L = b.flow(c0, fm, pat); xD = xD5(sol)
    if xD is None:
        return dict(out='NO-EXIT or D5 never flat')
    for frac in (0.999, 0.97, 0.9, 0.6):
        val, x = big(sol.sol(frac * xD))
        if val < STOP:
            lab, sig, _ = u.label(x)
            return dict(out='NOT-D5', frac=frac, value=val, label=lab, sig=sig, x=[float(z) for z in x], xD5=float(xD))
    sv, slab, ssig = saddle(sol.sol(xD))
    return dict(out='D5-FIRST' if sv >= -1e-9 else 'D5 A SADDLE AT x_D5', saddle_value=sv, saddle_label=f'{slab} {ssig}',
                xD5=float(xD), mustar=LB * math.exp(-xD))


out = {}
print('(1) GL-W family at W')
fam = lambda lP, s: cA2 + lP * cP2 + 2 * s * math.sqrt(lP) * cAP
for lP, s in ((0.1, 1.0), (0.5, 1.0), (2.0, 1.0), (0.03, 0.5), (1.0, 0.5), (0.03, 1.0), (0.1, 0.0)):
    t0 = time.time(); c0 = fam(lP, s); r, d = mdist(c0); o = outcome_c(c0)
    out[f'fam {lP} {s}'] = dict(r=r, dist=d, **{k: v for k, v in o.items() if k != 'x'})
    print(f'  (lambda_P, s) = ({lP:g}, {s:g}): radial {r:.3f}, M-distance {d:.4f} -> {o["out"]} {o.get("label", "")} {o.get("sig", "")} '
          f'saddle value {o.get("saddle_value")} mu* {o.get("mustar")} sec {time.time() - t0:.0f}', flush=True)

print('(2) nearest face (normal from the referee, r5_mindir.json)')
r5 = json.load(open(HERE.parent / 'referee_b1t' / 'r5_mindir.json'))
a = np.array(r5['A1']['faces'][0]['a']); print('  |a| =', float(np.linalg.norm(a)), ' largest components:', [(int(i) + 1, round(float(a[i]), 3)) for i in np.argsort(-np.abs(a))[:4]])
e = (a / np.linalg.norm(a)) @ basis; print('  M-norm of e:', float(math.sqrt(e @ M @ e)))
xfail = None
for eps in (2.898e-3, 2.933e-3, 3.2e-3):
    t0 = time.time(); c0 = b.start(lamN, e, eps); o = outcome_c(c0)
    if o['out'] == 'NOT-D5' and xfail is None:
        xfail = np.array(o['x'])
    out[f'face {eps}'] = {k: v for k, v in o.items() if k != 'x'}
    print(f'  eps {eps:.4e}: {o["out"]} {o.get("label", "")} {o.get("sig", "")} value {o.get("value")} saddle value {o.get("saddle_value")} sec {time.time() - t0:.0f}', flush=True)

print('(3) size of the change in the potential at the boundary')
val = lambda x, c: float(w.M.B.val(x / np.linalg.norm(x)) @ c)
if xfail is not None:
    c0 = b.start(lamN, e, 2.898e-3)
    ch = val(xfail, c0) / val(xfail, b.cN) - 1
    iPd = b.names.index('Phi_diag'); chd = float((u.LibI[iPd] @ c0) / (u.LibI[iPd] @ b.cN) - 1)
    out['change_failing_direction'] = ch; out['change_Phi_diag'] = chd
    print(f'  along the normal at eps 2.898e-3: V(failing direction) changes by {100 * ch:+.2f} %, V(Phi_diag) by {100 * chd:+.2f} %')
# -P^2 direction: M-unit transverse direction, and the start at the referee's eps* 5.62e-3 and first failure 6.04e-3
d = -cP2; r = (d @ M @ b.cN) / nN ** 2; dt = d - r * b.cN; eP = dt / math.sqrt(dt @ M @ dt)
for eps in (5.62e-3, 6.05e-3):
    t0 = time.time(); c0 = b.start(lamN, eP, eps); X = np.array([cA2, cP2, cAP]).T; co, *_ = np.linalg.lstsq(X, c0, rcond=None)
    o = outcome_c(c0); out[f'-P2 {eps}'] = dict(P2_coefficient=float(co[1] / co[0]), **{k: v for k, v in o.items() if k != 'x'})
    print(f'  -P^2 at eps {eps:.3e}: P^2 coefficient / A^2 coefficient = {co[1] / co[0]:.4f} -> {o["out"]} {o.get("label", "")} {o.get("sig", "")} sec {time.time() - t0:.0f}', flush=True)

print('(4) +e1 at W, B1T recorded last pass 0.237 (the referee: D5 a saddle there); and at 0.158')
for eps in (0.2371373705661655, 0.158):
    t0 = time.time(); sol, L = b.flow(b.start(lamN, basis[0], eps), fm, pat); xD = xD5(sol)
    sv, slab, ssig = saddle(sol.sol(xD)); out[f'+e1 {eps}'] = dict(saddle_value=sv, label=f'{slab} {ssig}')
    print(f'  eps {eps:.4f}: lowest value near D5 at x_D5 {sv:+.3e} ({slab} {ssig}) sec {time.time() - t0:.0f}', flush=True)
json.dump(out, open(HERE / 'm1_check.json', 'w'), indent=1)
