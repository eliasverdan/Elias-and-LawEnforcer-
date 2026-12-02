"""Test MPP variant readings at the central combo (H, F(0.5)) (protocol s.5, D1).
Usage: python mpp_variants.py <VN|scale>  -> mpp_variants_<which>.json"""
import sys, json, math
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import mpp_lib as P
print('sha', P.assert_frozen(), flush=True)
which = sys.argv[1]
W = P.L.GLW('sigma'); fit = P.L.fit_by_label('F:0.5'); out = {}
cases = [('VN', 'N', P.MPL)] if which == 'VN' else [('x10', 'D5', 10 * P.MPL), ('div10', 'D5', P.MPL / 10)]
for lab, mode, Lt in cases:
    print('variant', lab, mode, '%.3e' % Lt, flush=True)
    rts, fadm, vals = P.roots(W, 'H', fit, mode=mode, Ltop=Lt)
    rec = dict(mode=mode, Ltop=Lt, f_adm=fadm, roots=rts, grid=vals, evals=[])
    rec['evals'] = [P.evaluate(W, f, 'H', fit, Ltop=Lt) for f in rts]
    rec['word'] = [e['word'] for e in rec['evals']] or 'NO-SOLUTION'
    print('  ->', rec['word'], [e.get('MWR_over_mR') for e in rec['evals']], flush=True)
    out[lab] = P.L.jclean(rec)
json.dump(out, open(P.HERE / f'mpp_variants_{which}.json', 'w'), indent=1)
