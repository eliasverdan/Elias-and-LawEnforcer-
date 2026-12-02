"""Referee check 5/6: the record's Test GL-W (NOTE s.6.4; working/GLW_PROTOCOL.txt R2) has D5 flat first at starts far from
B1 in the same content, Lambda_b and lambda_N: c = lambda_N A^2 + lambda_P P^2 + 2 s sqrt(lambda_N lambda_P) A P.
Here: (1) the same family in B1T's engine at W, with B1T's own outcome test, and with the referee's larger search on
the passes; M-distance of each point from B1. (2) the ray from B1 to (lambda_P, s) = (0.1, 1): is the passing set an
interval? (3) tolerances along the three physical bidoublet directions (P^2, AP, and both) with B1T's scan (five
bisections), in eps and as relative changes of the couplings.
Usage: python r3_glw.py -> r3_glw.json"""
import sys, json, time, math
sys.dont_write_bytecode = True
import numpy as np
from ref_lib import Ref, SETS, LB, STOP, RH
sys.stdout.reconfigure(encoding='utf-8')
R = Ref(); b = R.b; u = R.u; w = R.w
lamN, fm, pat = SETS['W']
C = w.C; idx = {}
for nm, nc in C.fields:
    o = C.off[nm]; idx[nm] = np.arange(o, o + 2 * nc)
iA = np.concatenate([idx['R'], idx['L']]); iP = idx['P']
A = lambda p: 0.5 * (p[iA] @ p[iA]); P = lambda p: 0.5 * (p[iP] @ p[iP])
cA2 = w.expand(lambda p: A(p) ** 2); cP2 = w.expand(lambda p: P(p) ** 2); cAP = w.expand(lambda p: A(p) * P(p))
print('cN = A^2 + P^2 + 2AP residual:', float(np.abs(cA2 + cP2 + 2 * cAP - b.cN).max()))
M = b.M; nN = b.nNM; basis = np.array(b.basis)


def coords(c):
    """c = r (cN + |cN|_M sum a_i e_i) + rest: returns r, a (20), eps = |a|, residual (parity-odd or outside)."""
    r = (c @ M @ b.cN) / nN ** 2
    a = (basis @ M @ c) / (r * nN)
    res = c - r * (b.cN + nN * (a @ basis))
    return r, a, float(np.linalg.norm(a)), float(np.sqrt(max(res @ M @ res, 0.0)) / nN)


def fam(lP, s, lN=1.0):
    return lN * cA2 + lP * cP2 + 2 * s * math.sqrt(lN * lP) * cAP


def outcome_c(c0, carried, rng, big=True):
    """B1T's outcome on a given start vector (same code path as b1t_lib.outcome), then the larger search on a pass."""
    v0 = u.LibI @ c0
    if v0.min() <= 0:
        return dict(out='UNBOUNDED-START')
    sol, L = R.flow(c0, fm, pat); xD = R.xD5(sol)
    if xD is None:
        ve = u.LibI @ sol.sol(float(sol.t[-1]))
        return dict(out='NOT-D5 (D5 never flat)' if (sol.status == 1 or ve.min() < 0) else 'NO-EXIT')
    for frac in (0.999, 0.9):
        val, x = b.neg_search(sol.sol(frac * xD), carried, rng)
        if x is not None:
            vp, xp = R.polish(sol.sol(frac * xD), x); lab, sig, _ = u.label(xp); carried.append(x)
            return dict(out='NOT-D5', frac=frac, label=lab, sig=sig, xD5=float(xD))
    o = dict(out='D5-FIRST', xD5=float(xD), mustar=LB * math.exp(-xD))
    if big:
        ls = R.lib_scan(sol, 0.999 * xD); o['scanmin'] = ls[0]
        for frac in (0.999, 0.9, 0.95, 0.6):
            val, x, n = R.big_search(sol.sol(frac * xD), rng, nlib=16, nrand=24, ncert=16)
            if val < STOP:
                vp, xp = R.polish(sol.sol(frac * xD), x); lab, sig, _ = u.label(xp)
                o.update(out='NOT-D5 (referee search only)', frac=frac, label=lab, sig=sig); break
        o['big'] = True
    return o


rng = np.random.default_rng(55); carried = []; out = {}
print('(1) the GL-W family at W (lambda_N = 1, (0.5, D)); eps = M-distance of the transverse part from B1, in units of |cN|_M')
for lP, s in ((1.0, 1.0), (0.1, 1.0), (0.1, 0.5), (0.03, 0.5), (0.03, 1.0), (0.3, 1.0), (0.01, 0.5), (0.1, 0.0), (1.0, 0.5), (0.5, 1.0), (2.0, 1.0)):
    c0 = fam(lP, s); r, a, eps, res = coords(c0); t0 = time.time()
    o = outcome_c(c0, carried, rng)
    dP = float((u.LibI[b.names.index('Phi_diag')] @ c0) / (u.LibI[b.names.index('Phi_diag')] @ b.cN) - 1)
    out[f'fam {lP} {s}'] = dict(r=float(r), eps=eps, res=res, dPhi=dP, **o)
    print(f'  lambda_P {lP:g} s {s:g}: radial factor {r:.3f}, eps {eps:.4f} (stable-space part {np.linalg.norm(a[18:]):.4f}), outside E {res:.1e}, '
          f'V(Phi_diag) change {dP:+.3f} -> {o["out"]} {o.get("label", "")} {o.get("sig", "")} mu* {o.get("mustar")} sec {time.time() - t0:.0f}', flush=True)

print('(2) the ray from B1 to (lambda_P, s) = (0.1, 1): c = cN + t (c1 - cN)')
c1 = fam(0.1, 1.0)
for t in (0.001, 0.003, 0.01, 0.03, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0):
    c0 = b.cN + t * (c1 - b.cN); r, a, eps, res = coords(c0); t0 = time.time()
    o = outcome_c(c0, carried, rng, big=False)
    out[f'ray {t}'] = dict(eps=eps, **o)
    print(f'  t {t:g}: eps {eps:.4e} -> {o["out"]} {o.get("label", "")} {o.get("sig", "")} mu* {o.get("mustar")} sec {time.time() - t0:.0f}', flush=True)

print('(3) tolerances along physical bidoublet directions (B1T start: c0 = cN + eps |cN|_M e, e M-unit, transverse)')


def unit(d):
    r, a, eps, res = coords(b.cN + 1e-3 * d)
    e = a @ basis; return e / math.sqrt(e @ M @ e), a / np.linalg.norm(a)


def scan(e):
    lo = hi = None; eps = 1e-4; trail = []
    while eps <= 10.0:
        o = b.outcome(lamN, e, eps, fm, pat, carried, rng); trail.append((eps, o['out']))
        if o['out'] == 'D5-FIRST':
            lo = (eps, o); eps *= 10.0
        else:
            hi = (eps, o); break
    if lo is None or hi is None:
        return dict(eps_star=None, trail=trail)
    x, y = math.log(lo[0]), math.log(hi[0])
    for _ in range(5):
        mid = math.exp(0.5 * (x + y)); o = b.outcome(lamN, e, mid, fm, pat, carried, rng); trail.append((mid, o['out']))
        if o['out'] == 'D5-FIRST':
            x = math.log(mid); lo = (mid, o)
        else:
            y = math.log(mid); hi = (mid, o)
    return dict(eps_star=lo[0], first_fail_eps=hi[0], first_fail=hi[1]['out'] + ' ' + str(hi[1].get('label')) + ' ' + str(hi[1].get('sig')), trail=trail)


for tag, d in (('-P^2 (bidoublet quartic down)', -cP2), ('+P^2', cP2), ('-AP (portal down)', -cAP), ('+AP', cAP),
               ('-(P^2 + 2AP) (towards lambda_P < 1 at s = 1, first order)', -(cP2 + cAP)), ('+(P^2 + 2AP)', cP2 + cAP)):
    e, a = unit(d); t0 = time.time(); sres = scan(e)
    es = sres['eps_star']
    # relative change of the couplings at eps*: project the start back on (A^2, P^2, AP)
    info = ''
    if es:
        c0 = b.start(lamN, e, es); X = np.array([cA2, cP2, cAP]).T
        co, *_ = np.linalg.lstsq(X, c0, rcond=None)
        info = f'start at eps* = {co[0]:.4f} A^2 + {co[1]:.4f} P^2 + 2 x {co[2] / 2:.4f} AP (fit residual {np.linalg.norm(X @ co - c0) / np.linalg.norm(c0):.1e})'
    out[f'dir {tag}'] = dict(a=[float(z) for z in a], **sres)
    print(f'  {tag}: eps* {es} first failure {sres.get("first_fail")} at {sres.get("first_fail_eps")}; {info}; sec {time.time() - t0:.0f}', flush=True)
json.dump(out, open(RH / 'r3_glw.json', 'w'))
