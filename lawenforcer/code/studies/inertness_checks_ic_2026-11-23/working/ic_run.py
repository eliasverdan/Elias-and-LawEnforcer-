"""Check IC (PROTOCOL_IC.txt, frozen; prefix sha256 fadbeabb...cb73). Runs controls or variants.

Usage: py -3.11 ic_run.py <name> [<name> ...]     names: C1 C2 O1 Z85 Z93 T1 T1b T2 T2b T2c T3 T4 T4b
Expected (protocol s.4): all variants PASS; M_h with dK1 in 123.5-125.5 GeV.
Read-only imports of GL-JN4's engine (gljn4_eng: record3, solve3, order_starts, bvec, c0_of, hess_at) in BV's path
order. Writes only to working/out/.
"""
import hashlib, json, math, pathlib, sys, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
MARK = b'----- marker: everything above this line is frozen -----'
PREFIX = 'fadbeabbea628db0c61e4396d83c6faad232d638f2707b53d19587b41cfdcb73'
_b = (HERE.parent / 'PROTOCOL_IC.txt').read_bytes()
assert hashlib.sha256(_b[:_b.index(MARK)]).hexdigest() == PREFIX, 'PROTOCOL_IC changed'
J1 = NOTES / 'gl_joint_nt_2026-11-10'; J2 = NOTES / 'gl_joint_nt2_2026-11-11'
J3 = NOTES / 'gl_joint_nt3_2026-11-11'; J4 = NOTES / 'gl_joint_nt4_2026-11-11'
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
for p in (J1 / 'working' / 'referee_gljn', J1 / 'gljn', J2 / 'gljn2', J2 / 'working' / 'referee_gljn2',
          J3 / 'working' / 'referee_gljn3', GLMF / 'glhe', J4 / 'gljn4'):
    sys.path.insert(0, str(p))
import numpy as np
import glhe_lib as HE
R = HE.make_HR('191')
import gljn4_common as C4
import gljn4_eng as E4
EN = E4.EN; E2 = E4.E2; gr = E4.gr; NN = HE.NN
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
SRC4 = [84, 85, 86, 93]
FULL = {'O1', 'Z85', 'Z93', 'T2c', 'T1b', 'C2'}


def log(*a):
    print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True)


def clean(x):
    return C4.clean(x)


K1 = C4.load(J4 / 'gljn4' / 'out' / 'S2_c1_it1.json')
FIN = E4._base_of(K1['final_boundary']); F_IN = [float(x) for x in K1['f_in']]
A = EN.point_A(R); SIG = A['sig']
ROWS = {}
for ln in (J4 / 'working' / 'referee_gljn4' / 'out' / 'a02_partB_rows_run1.jsonl').read_text(encoding='utf-8').splitlines():
    if ln.strip():
        q = json.loads(ln); ROWS[q['tag'].split()[0]] = q


def src108(b4):
    v = np.zeros(HE.KTOT - NN)
    for j, x in zip(SRC4, b4):
        v[j - NN] = float(x)
    return v.tolist()


def variant(name):
    """the base boundary (before the re-solve) and a start (a, y, s)."""
    fb = dict(FIN); fb['p'] = dict(FIN['p']); fb['retuned'] = []
    st = (FIN['a'], FIN['y'], FIN['s'])
    if name in ('C1', 'C2'):
        return fb, st, False
    if name == 'O1':
        d = C4.load(J4 / 'gljn4' / 'out' / 'RULE_opp.json')
        fb.update(bhat_src=[float(x) for x in d['b_src']], sign=-1.0, t84=1.0)
        return fb, st, True
    if name in ('Z85', 'Z93'):
        b = list(FIN['bhat_src']); b[int(name[1:]) - NN] = 0.0
        fb.update(bhat_src=b)
        return fb, st, True
    q = ROWS[name]
    fb.update(bhat_src=src108(q['b']), sign=1.0, t84=1.0)
    return fb, tuple(q['x']), True


def order(fb, everyfourth):
    r = HE.evaluate(R, E4.c0_of(R, fb), fb['y'], fb['s'], want_gw=True)
    ce = np.asarray(r['gw']['c_e'])
    starts, dbl, nL2 = E4.order_starts(R, r, SIG)
    fv = gr.FastVS(R.S, ce)
    todo = [i for i in range(len(starts)) if (not everyfourth or i % 4 == 0)]
    rows = []
    for i in todo:
        nm, grp, x0, ft = starts[i]
        t1 = time.time()
        v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=ft)[0]
        info = gr.orbit_info_S(R.S, x)
        rows.append(dict(i=i, name=nm, group=grp, value=float(v), isD5=bool(gr.is_D5_S(info)),
                         side=('R' if info['normR'] >= info['normL'] else 'L'), sec=round(time.time() - t1, 1)))
        log(f"  [{i:3d}] {grp:8s} {nm}: V {v:+.4e} D5 {rows[-1]['isD5']} ({rows[-1]['side']}) [{rows[-1]['sec']:.0f} s]")
    low = min(rows, key=lambda z: z['value'])
    nd = [z['value'] for z in rows if not z['isD5']]
    return dict(n_starts=len(starts), n_run=len(rows), rows=rows, lowest=low, OR=bool(low['isD5']),
                lowest_nonD5=(min(nd) if nd else None),
                V_D5=float(fv.val_grad(R.S.nD5[None, :])[0][0]))


def run(name):
    f = OUT / f'IC_{name}.json'
    if f.exists():
        log(f'{f.name} exists'); return
    t0 = time.time()
    EN.restore_setting(); EN.set_majorana(F_IN)
    out = dict(name=name, prefix=PREFIX, utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
               code=hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
    try:
        fb, st, resolve = variant(name)
        if name == 'C2':
            r = HE.evaluate(R, E4.c0_of(R, fb), fb['y'], fb['s'], want_gw=True)
            ce = np.asarray(r['gw']['c_e']); starts, _, _ = E4.order_starts(R, r, SIG); fv = gr.FastVS(R.S, ce)
            old = {}
            for p in sorted((J4 / 'gljn4' / 'out').glob('O_c1_it1_part*of2_run1.jsonl')):
                for ln in p.read_text(encoding='utf-8').splitlines():
                    if ln.strip():
                        q = json.loads(ln); old[q['i']] = q['value']
            dev = []
            for i in range(8):
                nm, grp, x0, ft = starts[i]
                v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=ft)[0]
                dev.append(abs(float(v) - old[i])); log(f'  C2 start {i}: {v:+.10e} stored {old[i]:+.10e}')
            out.update(dev=dev, PASS=bool(max(dev) <= 1e-9))
        else:
            if resolve:
                sol = E4.solve3(R, fb['p'], E4.bvec(fb), SIG, st, log=None)
                out['solve'] = {k: v for k, v in sol.items() if k != 'c0'}
                if 'fail' in sol:
                    out.update(PASS=False, reason='fit does not close'); raise RuntimeError('no fit')
                fb.update(a=sol['a'], y=sol['y'], s=sol['s'])
            rec = E4.record3(R, {}, fb, SIG, log=log)
            out['boundary'] = dict(bhat_src4=[fb['bhat_src'][j - NN] for j in SRC4], sign=fb.get('sign', 1.0),
                                   a=fb['a'], y=fb['y'], s=fb['s'])
            out['record'] = rec
            out['brief'] = E4.brief(rec, fb)
            log(out['brief'])
            flags = dict(F=bool(rec.get('N3_selfcons')), N1=bool(rec.get('N1')), N2_hess=bool(rec.get('N2_hess')),
                         N3=bool(rec.get('N3')), N4=bool(rec.get('N4')), parity_ok=bool(rec.get('parity_ok')))
            if name == 'C1':
                kf = K1['final']
                out.update(dMh=abs(rec['Mh_dK1'] - kf['Mh_dK1']), dk=abs(rec['MWR_over_mR'] - kf['MWR_over_mR']),
                           flags=flags, flags_stored={k: bool(kf.get(k)) for k in ('N1', 'N2_hess', 'N3', 'N4')})
                out['PASS'] = bool(out['dMh'] <= 1e-6 and out['dk'] <= 1e-9 and all(
                    flags[k] == out['flags_stored'][k] for k in ('N1', 'N2_hess', 'N3', 'N4')))
            else:
                o = order(fb, name not in FULL) if rec.get('gw_ok') else dict(OR=False, note='no GW point')
                flags['OR'] = bool(o['OR'])
                out.update(order=o, flags=flags, PASS=bool(all(flags.values())),
                           Mh_dK1=rec.get('Mh_dK1'), k=rec.get('MWR_over_mR'), iv=(rec.get('iv_full') or {}).get('CW'))
    except Exception as e:
        out.setdefault('PASS', False); out['error'] = repr(e)
        log('ERROR', repr(e))
    finally:
        EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    C4.dump(f, out)
    log(f"=== {name}: PASS {out.get('PASS')} flags {out.get('flags')} M_h(dK1) {out.get('Mh_dK1')} [{out['sec']} s]")


for nm in sys.argv[1:]:
    run(nm)
