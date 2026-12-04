"""RR5 summary of the tolerance records (reads tol_<set>.jsonl and rr5_setup.json only; no engine).
Usage: python rr5_summary.py > rr5_summary_run<N>_output.txt"""
import json, glob, pathlib, sys
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
SP = ('D5_R', 'Sinv_R', 'S8_R', 'Phi_diag', 'Phi_up', 'Sig15_up', 'Sig15_diag', 'Sig_oct', 'Sig_LQ1')
setup = json.load(open(HERE / 'rr5_setup.json'))


def word(x):
    return 'B1T-REGION' if x >= 1e-2 else ('B1T-NARROW' if x >= 1e-4 else 'B1T-RAY')


for f in sorted(glob.glob(str(HERE / 'tol_*.jsonl'))):
    rows = [json.loads(l) for l in open(f, encoding='utf-8') if l.strip()]
    if not rows:
        continue
    nm = rows[0]['set']; P = setup['points'][nm]
    print(f"== {nm}: lambda_N {P['lamN']:g}, Lambda_b {P['Lb']:.6e} GeV; mu*(eps = 0) {rows[0]['mustar0']:.5e} GeV; directions resolved {len(rows)}")
    for r in rows:
        ff = r['first_fail']; t = r['transl_last_pass']; tf = r['transl_first_fail']
        kind = None if ff is None else (ff['out'] + ' ' + str(ff.get('label', '')) + ' ' + str(ff.get('sig', '')) + (' [library: ' + ff['lib'] + ']' if ff.get('lib') else ''))
        print(f"   {r['dir']:16s} eps* {r['eps_star'] if r['eps_star'] is None else format(r['eps_star'], '.4e')}  first failure "
              f"{None if ff is None else format(ff['eps'], '.4e')}  {kind}")
        if t:
            print(f"        lambda_N eps* {r['lamN'] * r['eps_star']:.3e}; mu*/mu*(0) at the last pass {r['mustar_last_pass'] / r['mustar0']:.4f}; runs {len(r['trail'])}; sec {r['sec']}")
            lN = r['lamN']; ac = t.get('along_cert'); af = tf.get('along_cert') if tf else None
            fm = (lambda x: 'none' if x is None else format(x, '+.4%')) if lN < 100 else (lambda x: 'none' if x is None else format(x, '+.3e') + ' (x lambda_N: ' + format(lN * x, '+.3%') + ')')
            print(f"        start against neutral at the last pass: along the certificate {fm(ac)} (at the first failure {fm(af)}); "
                  + ', '.join(f"{k} {fm(t['special'][k])}" for k in SP) + f"; rms over random {fm(t['rms_random'])}; Euclidean {fm(t['euclid'])}")
            if tf:
                print(f"        at the first failure: " + ', '.join(f"{k} {fm(tf['special'][k])}" for k in SP) + f"; Euclidean {fm(tf['euclid'])}")
        print(f"        trail {[(format(x, '.3e'), o) for x, o in r['trail']]}")
    ok = [r for r in rows if r['eps_star']]
    if ok:
        m = min(ok, key=lambda r: r['eps_star'])
        print(f"   eps_min({nm}) = {m['eps_star']:.4e} (direction {m['dir']}) on {len(rows)} directions; lambda_N eps_min = {m['lamN'] * m['eps_star']:.3e}; "
              f"thresholds unchanged: {word(m['eps_star'])}; below eps_0: {sum(r['below_eps0'] for r in rows)}; above 10: {sum(r['above_10'] for r in rows)}")
