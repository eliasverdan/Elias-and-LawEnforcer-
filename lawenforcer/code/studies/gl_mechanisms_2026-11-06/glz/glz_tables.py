"""GL-Z tables for the report (reads glz_run_*_w*.jsonl; no computation). Per job and grid point: the status, f_i(m_R),
y_3, s_3 (and y_t^max for Z-F), the stop scale over Lambda_b, the stop's most negative basis elements, the first
negative probe and its scale over Lambda_b; for W1/extended points mu*, B and M_WR/m_R.
Usage: python glz_tables.py [SET ...]   (default REF)"""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glz_lib as Z
H = Z.assert_frozen()
SETS = sys.argv[1:] or ['REF']
TERMS = None


def term_name(i):
    global TERMS
    if TERMS is None:
        import pickle
        TERMS = pickle.load(open(Z.gr.gm.BASIS_FILE, 'rb'))
    sl = TERMS[i][0]
    return ''.join(f + ('+' if cj else '') for f, cj in sl)


for SET in SETS:
    for f in sorted(HERE.glob(f'glz_run_{SET}_w*.jsonl')):
        for l in open(f, encoding='utf-8'):
            r = json.loads(l)
            assert r['protocol_sha256'] == H
            print('=' * 140)
            print(f"{r['key']}  fit values {r.get('fit_values')}")
            print(f"  W1 windows {r['windows']['W1']} {r['words']['W1']}; ext {r['windows']['ext']} {r['words']['ext']}; "
                  f"2mu {r['windows']['mu2']}")
            print('   Lambda_b    status        f1(m_R) f2(m_R) f3(m_R)  y3(m_R)  s3(m_R)  ytmax   stop/Lb  stop elements'
                  '                       first neg probe (mu/Lb)        W1/ext values')
            for g, st in zip(r['grid'], r['status']):
                if not g['traj_ok']:
                    print(f"   {g['Lb']:.3e}  {st:12s}  shooting {g['shoot']}")
                    continue
                gw = g['gw']
                ytm = math.hypot(g['y3_mR'], Z.KQ * g['s3_mR'])
                stop = gw.get('mu_stop', None)
                sr = f"{stop / g['Lb']:.4f}" if (stop and not gw.get('down_ok')) else '  -   '
                el = ','.join(f"{term_name(i)}:{v:.1e}" for i, v in (gw.get('stop_elements') or [])[:2])
                fp = gw.get('first_neg_probe')
                fps = f"{','.join(fp['probes'][:2])} ({fp['mu'] / g['Lb']:.3f})" if fp else '-'
                val = ''
                if gw.get('w1'):
                    val = f"mu* {gw['mustar']:.3e} B {gw['B']:.3e} M/m_R {gw['MWR'] / Z.MR:.4f}"
                elif gw.get('MWR_ext') is not None:
                    val = f"ext M/m_R {gw['MWR_ext'] / Z.MR:.4f} B(m_R) {gw['B_mR']:.3e}"
                elif 'B_mR' in gw:
                    val = f"lam_D5(m_R) {gw['lam_end']:.3e} B(m_R) {gw['B_mR']:.3e}"
                fm = g['f_mR']
                print(f"   {g['Lb']:.3e}  {st:12s}  {fm[0]:7.4f} {fm[1]:7.4f} {fm[2]:7.4f}  {g['y3_mR']:7.4f}  "
                      f"{g['s3_mR']:7.4f}  {ytm:6.4f}  {sr}  {el:34s}  {fps:32s} {val}")
