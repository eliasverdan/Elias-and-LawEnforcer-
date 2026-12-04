"""Referee script 4: local rank of the 18 pulls w.r.t. the free coordinates at stored solutions (are exact solutions
isolated?), and the note's quoted ranges in sections 1-3, 7, 9 from the jsonl files."""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
import pt_models as P
import numpy as np
T = P.T
data = {o: T.data_at(T.MR, o, 'SK', None, True) for o in ('NO', 'IO')}
load = lambda n: [json.loads(l) for l in open(W / n, encoding='utf-8')]
FREE = {'H': [0, 1, 2, 3, 5, 7, 9, 11, 13, 15, 17, 19, 20, 22, 24, 26, 27, 29, 31],
        'HZ': [0, 1, 2, 3, 5, 7, 9, 11, 13, 15, 17, 19, 20, 24, 26, 27, 29, 31],
        'HA': [0, 1, 2, 3, 9, 13, 15, 17, 19, 20, 22, 24, 26, 27, 29, 31]}
print('free coordinates:', {k: len(v) for k, v in FREE.items()})

def pulls(model, x, o):
    return T.residuals_batch(model, np.asarray(x)[None, :], data[o])[0][:T.NOBS]

def rank_at(model, x, o, free):
    x = np.asarray(x, float)
    J = []
    for i in free:
        h = 1e-6 * max(1.0, abs(x[i]))
        e = np.zeros_like(x); e[i] = h
        J.append((pulls(model, x + e, o) - pulls(model, x - e, o)) / (2 * h))
    J = np.array(J).T
    # also: are the other coordinates really inert?
    inert = 0.0
    for i in range(len(x)):
        if i in free: continue
        e = np.zeros_like(x); e[i] = 1e-3
        inert = max(inert, float(np.abs(pulls(model, x + e, o) - pulls(model, x - e, o)).max()))
    s = np.linalg.svd(J, compute_uv=False)
    return s, inert

for fn, prem, seeds in (('pth_jobs.jsonl', 'H', (9101, 9102, 9201)), ('pta_jobs.jsonl', 'HZ', (9501,)),
                        ('ptz_jobs.jsonl', 'HZ', (9506, 9508, 9509)), ('pta_jobs.jsonl', 'HA', (9301,))):
    for q in load(fn):
        if q['premise'] != prem or q['seed'] not in seeds: continue
        model = P.PTModel(premise=prem, form='V2')
        for r in q['top'][:2]:
            s, inert = rank_at(model, r['x'], q['ordering'], FREE[prem])
            print(f"{prem}-{q['ordering']} {q['seed']} chi2 {r['chi2']:.2g}: {len(FREE[prem])} free coords; singular values "
                  f"largest {s[0]:.2e}, three smallest {s[-3]:.2e} {s[-2]:.2e} {s[-1]:.2e}; rank(1e-8 rel) "
                  f"{int(np.sum(s > 1e-8 * s[0]))}; effect of the non-free coordinates on the pulls {inert:.1e}")

print()
print('--- quoted ranges ---')
for fn in ('pt_jobs.jsonl', 'pt_jobs_posthoc.jsonl', 'pth_jobs.jsonl', 'pta_jobs.jsonl'):
    for q in load(fn):
        good = [r for r in q['top'] if T.fit_label(r['chi2'], r['max_pull']) != 'POOR']
        b = q['top'][0]
        big = sorted(b['pulls'].items(), key=lambda kv: -abs(kv[1]))[:4]
        line = (f"{q['premise']:5s} {q['ordering']} {q['seed']} {q['label']:5s} chi2 {q['chi2']:.4g} pulls "
                f"{[(k, round(v, 1)) for k, v in big]} hist {[round(h, 2) for h in q['s2_history']][-4:]} capped {q['s2_capped']}")
        if good:
            ml = [r['m_lightest_eV'] for r in good]; dl = sorted(round(r['delta_pmns_deg'] % 360) for r in good)
            mb = [r['mbb_eV'] for r in good]
            line += (f"\n        non-POOR {len(good)}: ml {min(ml):.2e}-{max(ml):.2e}; mbb {min(mb):.1e}-{max(mb):.1e}; delta {dl}; "
                     f"chi2 max {max(r['chi2'] for r in good):.2g}; heavy(best) {[f'{m:.1e}' for m in b['heavy_masses_GeV']]}")
        print(line)
