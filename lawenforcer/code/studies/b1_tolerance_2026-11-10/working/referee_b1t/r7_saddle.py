"""Referee check 1(b): a failure mode the fast test cannot see. If D5 turns into a saddle (a nearby mixed direction lies
slightly lower), the mixed direction is flat first, but at 0.999 x_D5 it is still positive unless it is deeper than
D5 by more than 0.24 % of the mean |V|. Here, for every direction of a set at B1T's last passing eps*: at x = x_D5
exactly, L-BFGS (gtol 1e-10) from D5_R and D5_L with small kicks (three Gaussian kicks of size 1e-2: all fields, the
bidoublet only, the other triplet only). D5 is a local minimum iff every polished value is >= -1e-9 (relative) and the
minimiser is labelled D5.
Usage: python r7_saddle.py [set] -> r7_saddle_<set>.json"""
import sys, json, time, math
sys.dont_write_bytecode = True
import numpy as np
from ref_lib import Ref, load_rows, SETS, RH
from iru_lib import fmin
sys.stdout.reconfigure(encoding='utf-8')
name = sys.argv[1] if len(sys.argv) > 1 else 'W'
R = Ref(certs=False); b = R.b; u = R.u; lamN, fm, pat = SETS[name]; rows = load_rows(name); n = u.n
rng = np.random.default_rng(31337); out = []; nsad = 0
D5R = u.spS[b.names.index('D5_R')]; D5L = u.spS[b.names.index('D5_L')]
blocks = {'all': np.arange(n), 'P': np.arange(120, 128), 'R': np.arange(0, 60), 'L': np.arange(60, 120)}
for dn, r in sorted(rows.items(), key=lambda q: q[1]['eps_star']):
    t0 = time.time(); sol, L = R.flow(b.start(lamN, R.dirs[dn], r['eps_star']), fm, pat); xD = R.xD5(sol)
    c = sol.sol(xD); worst = (0.0, 'D5', '')
    starts = []
    for base, other in ((D5R, 'L'), (D5L, 'R')):
        for blk in ('all', 'P', other):
            k = np.zeros(n); k[blocks[blk]] = rng.normal(size=len(blocks[blk])); k -= (k @ base) * base
            starts.append(base + 1e-2 * k / np.linalg.norm(k))
    res = fmin(u, c, np.array(starts), gtol=1e-10, ftol=1e-15)
    val, x = res[0]; lab, sig, info = u.label(x)
    sad = val < -1e-9
    nsad += sad
    out.append(dict(dir=dn, eps_star=r['eps_star'], value=float(val), label=lab, sig=sig, saddle=bool(sad), normP=info['normP'], normR=info['normR'], normL=info['normL']))
    print(f"{dn:5s} eps* {r['eps_star']:.3e}: lowest value near D5 at x_D5 {val:+.3e} ({lab} {sig}; |R| {info['normR']:.4f} |L| {info['normL']:.4f} |P| {info['normP']:.4f}) "
          f"{'*** D5 IS A SADDLE AT ITS OWN FLAT POINT ***' if sad else ''} sec {time.time() - t0:.0f}", flush=True)
print(f'{name}: D5 a saddle at x_D5 in {nsad} of {len(out)} recorded passes')
json.dump(out, open(RH / f'r7_saddle_{name}.json', 'w'))
