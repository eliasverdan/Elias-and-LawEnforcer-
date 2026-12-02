"""Referee check 6: what comes first when D5 fails? B1T's label is that of the vector at which the fast search STOPPED
(the first value below -1e-6), not of a minimum. Here, for every direction at W: at B1T's first failing eps, the
certificate is polished to a local minimum (gtol 1e-10) at the same point of the flow, together with the 11 special
directions and the 8 lowest library directions, and the lowest minimum is labelled.
Usage: python r4_labels.py [set] -> r4_labels_<set>.json"""
import sys, json, time, math
sys.dont_write_bytecode = True
import numpy as np
from ref_lib import Ref, load_rows, SETS, RH
from iru_lib import fmin
sys.stdout.reconfigure(encoding='utf-8')
name = sys.argv[1] if len(sys.argv) > 1 else 'W'
R = Ref(certs=False); b = R.b; u = R.u; lamN, fm, pat = SETS[name]; rows = load_rows(name)
out = []; chg = 0; cnt_old = {}; cnt_new = {}
for dn, r in sorted(rows.items(), key=lambda q: q[1]['eps_star']):
    ff = r['first_fail']
    old = ff['out'] if ff['out'] != 'NOT-D5' else f"{ff.get('label')} {ff.get('sig')}"
    cnt_old[old.split()[0] if ff['out'] == 'NOT-D5' else old] = cnt_old.get(old.split()[0] if ff['out'] == 'NOT-D5' else old, 0) + 1
    if ff['out'] != 'NOT-D5' or not r.get('cert') or 'negative direction' not in ff.get('why', ''):
        cnt_new[old] = cnt_new.get(old, 0) + 1
        out.append(dict(dir=dn, old=old, new=old)); continue
    frac = float(ff['why'].split()[3]); t0 = time.time()
    sol, L = R.flow(b.start(lamN, R.dirs[dn], ff['eps']), fm, pat); xD = R.xD5(sol); c = sol.sol(frac * xD)
    v = u.LibI @ c
    starts = [np.array(r['cert'])] + list(u.spS) + [u.LibX[i] for i in np.argsort(v)[:8]]
    res = fmin(u, c, np.array(starts), gtol=1e-10, ftol=1e-14)
    val, x = res[0]; lab, sig, info = u.label(x)
    vc, xc = fmin(u, c, [np.array(r['cert'])], gtol=1e-10, ftol=1e-14)[0]; labc, sigc, _ = u.label(xc)
    new = f'{lab} {sig}'; chg += (lab != ff.get('label'))
    cnt_new[lab] = cnt_new.get(lab, 0) + 1
    out.append(dict(dir=dn, eps=ff['eps'], frac=frac, old=old, new=new, value=float(val), cert_polished=f'{labc} {sigc}', cert_polished_value=float(vc),
                    normP=info['normP'], normR=info['normR'], normL=info['normL']))
    print(f"{dn:5s} eps {ff['eps']:.3e} at {frac} x_D5: B1T {old}  ->  lowest minimum {new} (value {val:.3e}; |R| {info['normR']:.3f} |L| {info['normL']:.3f} |P| {info['normP']:.3f}); "
          f"certificate polished alone: {labc} {sigc} ({vc:.3e}); sec {time.time() - t0:.0f}", flush=True)
print('B1T label counts:', cnt_old); print('referee label counts (lowest minimum at the failing point):', cnt_new); print('labels changed:', chg)
json.dump(out, open(RH / f'r4_labels_{name}.json', 'w'))
