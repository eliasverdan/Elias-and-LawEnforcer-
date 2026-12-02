"""Referee check 5/6, addendum to r3: r3's D5-FIRST outcomes used B1T's test and the larger sign search, and both are blind
to D5 turning into a saddle (r7, r8b). Here the saddle check (L-BFGS from D5 with kicks, at x = x_D5 exactly) is run on
every D5-FIRST point of r3: the GL-W family, the segment from B1 to (0.1, 1), and the last passes of the scans along
the physical bidoublet directions (with interior points where the last pass turns out to be a saddle).
Usage: python r3b_glw_saddle.py -> r3b_glw_saddle.json"""
import sys, json, time, math
sys.dont_write_bytecode = True
import numpy as np
from ref_lib import Ref, SETS, LB, STOP, RH
from iru_lib import fmin
sys.stdout.reconfigure(encoding='utf-8')
R = Ref(certs=False); b = R.b; u = R.u; w = R.w; n = u.n
lamN, fm, pat = SETS['W']
C = w.C; idx = {}
for nm, nc in C.fields:
    o = C.off[nm]; idx[nm] = np.arange(o, o + 2 * nc)
iA = np.concatenate([idx['R'], idx['L']]); iP = idx['P']
A = lambda p: 0.5 * (p[iA] @ p[iA]); P = lambda p: 0.5 * (p[iP] @ p[iP])
cA2 = w.expand(lambda p: A(p) ** 2); cP2 = w.expand(lambda p: P(p) ** 2); cAP = w.expand(lambda p: A(p) * P(p))
M = b.M; nN = b.nNM; basis = np.array(b.basis)
rng = np.random.default_rng(606)
D5R = u.spS[b.names.index('D5_R')]; D5L = u.spS[b.names.index('D5_L')]
blocks = {'all': np.arange(n), 'P': np.arange(120, 128), 'R': np.arange(0, 60), 'L': np.arange(60, 120)}


def fam(lP, s, lN=1.0):
    return lN * cA2 + lP * cP2 + 2 * s * math.sqrt(lN * lP) * cAP


def unit(d):
    c = b.cN + 1e-3 * d; r = (c @ M @ b.cN) / nN ** 2; a = (basis @ M @ c) / (r * nN); e = a @ basis
    return e / math.sqrt(e @ M @ e)


def saddle(c0):
    sol, L = R.flow(c0, fm, pat); xD = R.xD5(sol)
    if xD is None:
        return None
    c = sol.sol(xD); starts = []
    for base, other in ((D5R, 'L'), (D5L, 'R')):
        for blk in ('all', 'P', other, 'P'):
            k = np.zeros(n); k[blocks[blk]] = rng.normal(size=len(blocks[blk])); k -= (k @ base) * base
            starts.append(base + 1e-2 * k / np.linalg.norm(k))
    val, x = fmin(u, c, np.array(starts), gtol=1e-10, ftol=1e-15)[0]; lab, sig, info = u.label(x)
    return dict(value=float(val), label=lab, sig=sig, normP=float(info['normP']), xD5=float(xD), mustar=LB * math.exp(-xD), minimum=bool(val >= -1e-9 and lab == 'D5'))


out = {}
pts = [(f'family ({lP:g}, {s:g})', fam(lP, s)) for lP, s in ((0.5, 1.0), (2.0, 1.0), (0.3, 1.0), (1.0, 0.5), (0.1, 1.0), (0.1, 0.5), (0.03, 0.5), (1.0, 0.0), (1.0, 0.8), (0.2, 1.0), (0.2, 0.5))]
c1 = fam(0.1, 1.0)
pts += [(f'segment t = {t:g}', b.cN + t * (c1 - b.cN)) for t in (0.03, 0.1, 0.2, 0.4, 0.6, 0.8)]
for tag, d, epss in (('-P^2', -cP2, (5.6234e-3,)), ('+P^2', cP2, (0.1, 1.0, 10.0)), ('-AP', -cAP, (0.01, 0.03, 0.1, 0.2, 0.3924)), ('+AP', cAP, (1.3335e-2,)),
                     ('-(P^2 + AP)', -(cP2 + cAP), (0.02, 0.04, 0.075)), ('+(P^2 + AP)', cP2 + cAP, (0.05, 0.1, 0.1334))):
    e = unit(d)
    pts += [(f'direction {tag} eps {x:g}', b.start(lamN, e, x)) for x in epss]
for tag, c0 in pts:
    t0 = time.time(); s = saddle(c0); out[tag] = s
    if s is None:
        print(f'{tag}: no D5 zero', flush=True); continue
    print(f"{tag}: lowest value near D5 at x_D5 {s['value']:+.3e} ({s['label']} {s['sig']}; |P| {s['normP']:.4f}); mu* {s['mustar']:.3e}; "
          f"{'D5 IS A LOCAL MINIMUM' if s['minimum'] else '*** D5 IS A SADDLE: not D5-first ***'}; sec {time.time() - t0:.0f}", flush=True)
json.dump(out, open(RH / 'r3b_glw_saddle.json', 'w'))
