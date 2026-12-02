"""GL-HE deviation D3: finer neighbourhood steps (x0.97, 0.99, 1.01, 1.03) in sAF, sAS, sFS along b_R6, and the S4
check (neutral boundary alone at sAF 1.1, sAS 0.9). Usage: python glhe_fine.py k m -> out/F_w<k>.jsonl"""
import sys, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
_a = sys.argv; sys.argv = [_a[0], 'none']
import glhe_run as GRN          # builds the 191 model, asserts the hash; stage 'none' runs nothing
sys.argv = _a
E = GRN.E; R = GRN.R; log = GRN.log
k, m = int(sys.argv[1]), int(sys.argv[2])
A = json.load(open(GRN.OUT / 'A.json')); bR6 = np.array(A['b_R6']); a = A['a']; sig = E.R6['sig']
jobs = [('S4check', par, f_) for par, f_ in (('sAF', 1.1), ('sAS', 0.9))]
jobs += [('fine', par, f_) for par in ('sAF', 'sAS', 'sFS') for f_ in (0.99, 1.01, 0.97, 1.03)]
jobs += [('pqfine', t, f_) for t in (84, 86, 85, 93) for f_ in (-0.001, 0.001, -0.01, 0.01)]   # D4
for ji, (kind, par, f_) in enumerate(jobs):
    if ji % m != k:
        continue
    t0 = time.time(); p = dict(E.P134)
    if kind != 'pqfine':
        p[par] = p[par] * f_
    if kind == 'pqfine':
        b = bR6.copy(); b[par - E.NN] += f_ * np.abs(bR6).max()
        rec = GRN.solve_dir(p, b, sig, 0.7 * a, 1.3 * a, E.R6['y'], E.R6['s'], f'F{ji}')
        if rec.get('fail') in ('nobracket', 'S4', 'noconv', 'fit-out'):
            rec2 = GRN.solve_dir(p, b, sig, 0.4 * a, 1.8 * a, E.R6['y'], E.R6['s'], f'F{ji}')
            rec2['first_fail'] = rec.get('fail'); rec = rec2
    elif kind == 'S4check':
        su = R.ev.up(E.ST, E.R6['y'], E.R6['s'])
        sd = R.hs.run_down(su, E.c0_L1(R, p), E.LB, E.ST.mend)
        rec = dict(status=int(sd.status), runaway_event=bool(len(sd.t_events[0])), maxc=float(np.abs(sd.y).max()),
                   t_end=float(sd.t[-1]))
        r = R.at(E.ST, E.LB, E.c0_L1(R, p), E.R6['y'], E.R6['s'], want_gw=False)
        rec['adm'] = r['adm']; rec['runaway'] = r.get('runaway')
    else:
        rec = GRN.solve_dir(p, bR6, sig, 0.7 * a, 1.3 * a, E.R6['y'], E.R6['s'], f'F{ji}')
        if rec.get('fail') in ('nobracket', 'S4', 'noconv', 'fit-out'):
            rec2 = GRN.solve_dir(p, bR6, sig, 0.4 * a, 1.8 * a, E.R6['y'], E.R6['s'], f'F{ji}')
            rec2['first_fail'] = rec.get('fail'); rec = rec2
    line = dict(kind=kind, par=par, f=f_, p=p, rec=rec, sec=time.time() - t0)
    with open(GRN.OUT / f'F_w{k}.jsonl', 'a') as fh:
        fh.write(json.dumps(E.clean(line)) + '\n')
    log(f'F {kind} {par} {f_}', GRN.summary(rec) if kind != 'S4check' else rec)
