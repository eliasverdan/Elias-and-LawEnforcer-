"""Summarise the FG run files into plain-text tables. Usage: py -3.11 fg_tables.py > fg_tables_output.txt"""
import json, pathlib, sys
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
def rows(fn):
    p = HERE / fn
    return [json.loads(l) for l in open(p, encoding='utf-8')] if p.exists() else []
for fn in ('run_CTRL_W1.jsonl', 'run_CTRL_GLS.jsonl', 'run_F2.jsonl', 'run_F3.jsonl', 'run_F3W.jsonl', 'run_GLSW.jsonl'):
    R = rows(fn)
    if not R: continue
    print(f'== {fn}')
    print(f"{'label':6s} {'Lb':>9s} {'lam':>4s} {'pat':>9s} {'first(lib)':>14s} {'mu*':>11s} {'M_WR':>11s} {'v':>10s} {'B':>9s} {'glob_rel':>9s} stab  minimiser norms / true-first")
    for r in R:
        if not r['admissible']:
            print(r['label'], r['Lb'], r['lam'], 'inadmissible'); continue
        gw = r.get('GW') or {}
        gm = r.get('global_minimiser', {})
        norms = ' '.join(f"{k[6:]}={v:.3f}" for k, v in gm.items() if k.startswith('norm2_') and v > 1e-6)
        tf = f" TRUE-FIRST mu* {r['true_first_mustar']:.4e} {r['true_first_info']}" if 'true_first_mustar' in r else ''
        mu = r.get('true_first_mustar', r.get('lib_mustar', float('nan')))
        print(f"{r['label']:6s} {r['Lb']:9.2e} {r['lam']:4.2g} {r['pattern']+' '+str(r['fmax']):>9s} {str(r['lib_first']):>14s} "
              f"{mu:11.5e} {gw.get('MWR', float('nan')):11.5e} {gw.get('v', float('nan')):10.4e} {gw.get('B', float('nan')):9.3e} "
              f"{r.get('global_min_rel', float('nan')):+9.1e} {gm.get('stab', '-')!s:4s} {norms}{tf}"
              + (f"  sphHessD5 {r['sph_hess_D5'][0]:+.4f}" if 'sph_hess_D5' in r else ''))
for fn in ('cone_F1.jsonl',):
    R = rows(fn)
    if not R: continue
    print(f'== {fn}  (beta in units of 1 per e-fold; beta = dV4/dln mu along unit cone directions at Lambda_b = 1e16)')
    for r in R:
        d = r['deepest']
        print(f"lam {r['lam']:4.2g} {r['pattern']} {r['fmax']:<7g} {r['fit']:4s} beta_cone [{r['beta_min']:+.4e}, {r['beta_max']:+.4e}] "
              f"random max {r['random']['max']:+.3e} min {r['random']['min']:+.3e} pos {r['random']['frac_positive']:.3f} | "
              f"argmax stab {r['argmax_info']['stab']} (su4 {r['argmax_info']['stab_su4']}, L {r['argmax_info']['stab_su2L']}, R {r['argmax_info']['stab_su2R']}) "
              f"norms " + ' '.join(f"{k[6:]}={v:.3f}" for k, v in r['argmax_info'].items() if k.startswith('norm2_') and v > 1e-4)
              + f" | deepest v/Lb {d['v_over_Lb']:.3f} stab {d['info']['stab']} (su4 {d['info']['stab_su4']}, L {d['info']['stab_su2L']}, R {d['info']['stab_su2R']}) norms "
              + ' '.join(f"{k[6:]}={v:.3f}" for k, v in d['info'].items() if k.startswith('norm2_') and v > 1e-4)
              + f" | gradchk {r['grad_check']:.1e}")
