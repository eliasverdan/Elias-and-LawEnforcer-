"""Test MPP decisive run (protocol s.2-5). Usage: python mpp_run.py <sigma|rlp> <worker> <nworkers>
Writes mpp_run_<tag>_w<worker>.json after every combo (resume: done combos skipped)."""
import sys, json, time, math
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import mpp_lib as P

H = P.assert_frozen()
print('frozen protocol prefix sha256', H, flush=True)
tag, WK, NW = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
COMBOS = [(p, f) for f in ('F:0.5', 'F:0.7', 'F:0.8', "F':0.5") for p in ('S', 'H', 'D')]
mine = [c for i, c in enumerate(COMBOS) if i % NW == WK]
fo = P.HERE / f'mpp_run_{tag}_w{WK}.json'
out = json.load(open(fo)) if fo.exists() else dict(sha=H, tag=tag, combos=[])
done = {(r['pat'], r['fit']) for r in out['combos']}
W = P.L.GLW(tag)
for pat, fl in mine:
    if (pat, fl) in done:
        continue
    t0 = time.time()
    fit = P.L.fit_by_label(fl)
    print(f'combo {pat} {fl}', flush=True)
    rts, fadm, vals = P.roots(W, pat, fit)
    rec = dict(pat=pat, fit=fl, f_adm=fadm, grid=vals, roots=rts, evals=[])
    if not rts:
        rec['word'] = 'NO-SOLUTION'
    else:
        for f in rts:
            e = P.evaluate(W, f, pat, fit)
            rec['evals'].append(e)
            print('  f* %.6g -> %s %s' % (f, e['word'], {k: e.get(k) for k in ('method', 'mustar', 'B', 'MWR_over_mR')}),
                  flush=True)
        rec['multi_root'] = len(rts) > 1
        rec['word'] = rec['evals'][0]['word'] if len(rts) == 1 else sorted(e['word'] for e in rec['evals'])
    rec['sec'] = round(time.time() - t0, 1)
    print('  word', rec['word'], '(%.0f s)' % rec['sec'], flush=True)
    out['combos'].append(P.L.jclean(rec))
    json.dump(out, open(fo, 'w'), indent=1)
print('done', flush=True)
