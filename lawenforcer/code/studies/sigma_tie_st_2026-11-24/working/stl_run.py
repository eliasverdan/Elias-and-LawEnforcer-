"""Check ST-L (PROTOCOL_STL.txt). Check IC's own procedure applied to item I1 (lambda_N): K1's weights pF/lambda_N
= 0.3, pS/lambda_N = 0.9 and K1's PQ direction held, (a, y, s) re-solved, the record, ORDER, and K1's own limits
(gljn4_eng.margin3) at four values across the X1 band.

Usage: py -3.11 stl_run.py <name> [<name> ...]
  controls (run BEFORE the freeze; they need no witness): C1 C2 C3 C4
  variants (refuse to run without FREEZE_WITNESS_STL.txt matching the protocol):
           L03 L055 L17 L3        the record and ORDER
           M03 M055 M17 M3        margin3 at the solved boundary of L03 ... L3 (each run after its L job)
Expected (protocol s.4, written before the first variant run): the six flags hold at all four points; D5 first at
both ends (80 %); lambda_N = 3 leaves the window on the scale row at 0.5 m_R, lambda_N = 0.3 stays inside.
Read-only imports of GL-JN4's engine, in Check IC's path order. Writes only to working/out/ (STL_*.json). No results
are kept in this file.
"""
import hashlib, json, pathlib, sys, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
MARK = b'----- marker: everything above this line is frozen -----'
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
EN = E4.EN; gr = E4.gr; NN = HE.NN
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
CTX = {}

W = (0.3, 0.9)                              # K1's weights pF / lambda_N and pS / lambda_N
SPEC = {k: (v, W[0] * v, W[1] * v) for k, v in dict(L03=0.3, L055=0.55, L17=1.7, L3=3.0).items()}
BASE = (1.0, 0.3, 0.9)
FULL_ORDER = {'L03', 'L3'}
FOURTH_ORDER = {'L055', 'L17'}
MARGIN = dict(M03='L03', M055='L055', M17='L17', M3='L3')


def log(*a):
    print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True)


def prefix():
    """the frozen prefix hash; None before the freeze (controls only)."""
    w = HERE.parent / 'FREEZE_WITNESS_STL.txt'; pr = HERE.parent / 'PROTOCOL_STL.txt'
    if not (w.exists() and pr.exists()):
        return None
    b = pr.read_bytes(); h = hashlib.sha256(b[:b.index(MARK)]).hexdigest()
    assert h in w.read_text(encoding='utf-8'), 'PROTOCOL_STL changed'
    return h


K1 = C4.load(J4 / 'gljn4' / 'out' / 'S2_c1_it1.json')
FIN = E4._base_of(K1['final_boundary']); F_IN = [float(x) for x in K1['f_in']]
A = EN.point_A(R); SIG = A['sig']
X_K1 = (FIN['a'], FIN['y'], FIN['s'])


def provenance():
    out = {}
    for m in list(sys.modules.values()):
        f = getattr(m, '__file__', None)
        if f and str(NOTES.parent) in str(pathlib.Path(f).resolve()):
            q = pathlib.Path(f).resolve()
            out[str(q.relative_to(NOTES.parent)).replace('\\', '/')] = hashlib.sha256(q.read_bytes()).hexdigest()
    return out


def pdict(spec):
    lA, pF, pS = spec
    return dict(pF=float(pF), q=float(pS) / float(pF), sAF=1.0, sAS=1.0, sFS=1.0)


def boundary(spec, x):
    """K1's boundary record (its direction, t84 = 1, tied completion) with the variant's L1 numbers and (a, y, s)."""
    fb = dict(FIN); fb['p'] = pdict(spec); fb['retuned'] = []
    fb.update(a=float(x[0]), y=float(x[1]), s=float(x[2]))
    return fb


def cont_solve(spec0, x0, spec1):
    """the third-family fit at spec1 on K1's direction by continuation from the solution x0 at spec0, along the
    straight line in the logs; the step is halved at a failed solve (at most 5 halvings)."""
    l0 = np.log(np.array(spec0, float)); l1 = np.log(np.array(spec1, float))
    b = E4.bvec(FIN)
    x = tuple(float(q) for q in x0); t = 0.0; step = 1.0; halv = 0; path = []; sol = None
    while t < 1.0 - 1e-12:
        tn = min(1.0, t + step)
        sp = tuple(float(q) for q in np.exp(l0 + tn * (l1 - l0))) if tn < 1.0 else tuple(float(q) for q in spec1)
        HE.LN = sp[0]
        s_ = E4.solve3(R, pdict(sp), b, SIG, x, log=None)
        if 'fail' in s_:
            path.append(dict(t=tn, spec=sp, fail=s_['fail']))
            log(f'   continuation: t {tn:.4f} FAILED ({s_["fail"]}); step halved')
            step *= 0.5; halv += 1
            if halv > 5:
                return None, path
            continue
        sol = {k: v for k, v in s_.items() if k != 'c0'}
        x = (sol['a'], sol['y'], sol['s']); t = tn
        path.append(dict(t=tn, spec=sp, a=x[0], y=x[1], s=x[2], RG=sol['RG']))
        log(f'   continuation: t {tn:.4f} lA {sp[0]:.4g} pF {sp[1]:.4g} pS {sp[2]:.4g} -> a {x[0]:.8f} y {x[1]:.8f} '
            f's {x[2]:.8f}')
    return sol, path


def order_rows(fb, idx_of):
    r = HE.evaluate(R, E4.c0_of(R, fb), fb['y'], fb['s'], want_gw=True)
    ce = np.asarray(r['gw']['c_e'])
    starts, dbl, nL2 = E4.order_starts(R, r, SIG)
    fv = gr.FastVS(R.S, ce)
    rows = []
    for i in [k for k in range(len(starts)) if idx_of(k)]:
        nm, grp, x0, ft = starts[i]
        t1 = time.time()
        v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=ft)[0]
        info = gr.orbit_info_S(R.S, x)
        d5 = bool(gr.is_D5_S(info)); row = dict(i=i, name=nm, group=grp)
        if not d5 and abs(float(v) - float(fv.val_grad(R.S.nD5[None, :])[0][0])) < 1e-9:
            # an end within 1e-9 of V(D5) that misses the flag is continued with tighter tolerances before it is
            # classified (Check ST's deviation D1; both stops are stored)
            v2, x2 = gr.sphere_min_lbfgs(fv, np.array([x]), gtol=1e-14, ftol=1e-22)[0]
            row['first_stop'] = dict(value=float(v), isD5=False)
            v, x = v2, x2; info = gr.orbit_info_S(R.S, x); d5 = bool(gr.is_D5_S(info))
        row.update(value=float(v), isD5=d5, side=('R' if info['normR'] >= info['normL'] else 'L'),
                   sec=round(time.time() - t1, 1))
        rows.append(row)
        log(f"  [{i:3d}] {grp:8s} {nm}: V {row['value']:+.4e} D5 {row['isD5']} ({row['side']}) [{row['sec']:.0f} s]")
    low = min(rows, key=lambda z: z['value'])
    nd = [z['value'] for z in rows if not z['isD5']]
    return dict(n_starts=len(starts), n_run=len(rows), rows=rows, lowest=low, OR=bool(low['isD5']),
                lowest_nonD5=(min(nd) if nd else None), conv=r['gw'].get('conv'),
                V_D5=float(fv.val_grad(R.S.nD5[None, :])[0][0]))


def record_flags(spec, fb):
    HE.LN = float(spec[0])
    rec = E4.record3(R, CTX, fb, SIG, log=log)
    flags = dict(F=bool(rec.get('N3_selfcons')), N1=bool(rec.get('N1')), N2_hess=bool(rec.get('N2_hess')),
                 N3=bool(rec.get('N3')), N4=bool(rec.get('N4')), parity_ok=bool(rec.get('parity_ok')))
    return rec, flags


def margin_at(spec, fb):
    HE.LN = float(spec[0])
    m = E4.margin3(R, fb, SIG, log, v47=('V4', 'V5', 'V6', 'V7'), do_scale=True)
    return json.loads(json.dumps(m, default=float))


def control(name, out):
    HE.LN = 1.0
    fbK = dict(FIN); fbK['p'] = dict(FIN['p']); fbK['retuned'] = []
    if name == 'C1':
        rec, flags = record_flags(BASE, fbK)
        kf = K1['final']; stored = {k: bool(kf.get(k)) for k in ('N1', 'N2_hess', 'N3', 'N4')}
        stored['parity_ok'] = bool(K1['flags'].get('parity_ok'))
        out.update(brief=E4.brief(rec, fbK), dMh=abs(rec['Mh_dK1'] - kf['Mh_dK1']),
                   dk=abs(rec['MWR_over_mR'] - kf['MWR_over_mR']), flags=flags, flags_stored=stored)
        out['PASS'] = bool(out['dMh'] <= 1e-6 and out['dk'] <= 1e-9 and flags['F']
                           and all(flags[k] == stored[k] for k in stored))
    elif name == 'C2':
        old = {}
        for p in sorted((J4 / 'gljn4' / 'out').glob('O_c1_it1_part*of2_run1.jsonl')):
            for ln in p.read_text(encoding='utf-8').splitlines():
                if ln.strip():
                    q = json.loads(ln); old[q['i']] = q['value']
        o = order_rows(fbK, lambda k: k < 8)
        dev = [abs(z['value'] - old[z['i']]) for z in o['rows']]
        out.update(dev=dev, PASS=bool(max(dev) <= 1e-9))
    elif name == 'C3':
        m = margin_at(BASE, fbK)
        st = json.loads((J4 / 'gljn4' / 'out' / 'M_c1_it1.json').read_text(encoding='utf-8'))
        dV = {k: abs(m['V'][k]['Mh'] - st['V'][k]['Mh']) for k in ('V0', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6', 'V7')}
        dS = [abs(a['Mh_B_mu'] - b['Mh_B_mu']) for a, b in zip(m['scale'], st['scale'])]
        out.update(dV=dV, dScale=dS, N3R=m.get('N3R'), N3R_stored=st.get('N3R'),
                   PASS=bool(max(dV.values()) <= 1e-6 and max(dS) <= 1e-6 and m.get('N3R') == st.get('N3R')))
        log(f'  C3: dV {dV}; dScale {dS}')
    elif name == 'C4':
        # the solve only, against the Check ST referee's post-hoc held-direction points (another code; no record here)
        rows = []
        for tag, rf in (('L03', 'REF_L03K.json'), ('L3', 'REF_L3K.json')):
            ref = json.loads((HERE / 'referee_st' / 'out' / rf).read_text(encoding='utf-8'))['solve']
            sol, path = cont_solve(BASE, X_K1, SPEC[tag])
            row = dict(tag=tag, mine=sol, referee={k: ref[k] for k in ('a', 'y', 's')})
            row['dev'] = None if sol is None else [abs(sol[k] - ref[k]) for k in ('a', 'y', 's')]
            rows.append(row); log(f"  C4 {tag}: dev (a, y, s) {row['dev']}")
        out.update(rows=rows, PASS=bool(all(q['dev'] is not None and max(q['dev']) <= 1e-7 for q in rows)))


def variant(name, out):
    spec = SPEC[name]
    out['spec'] = dict(lA=spec[0], pF=spec[1], pS=spec[2], q=pdict(spec)['q'])
    sol, path = cont_solve(BASE, X_K1, spec)
    out['continuation'] = path
    if sol is None:
        out.update(PASS=False, FLAGS_HOLD=False, flags=dict(F=False),
                   reason='the fit does not close (continuation exhausted)'); return
    out['solve'] = sol
    fb = boundary(spec, (sol['a'], sol['y'], sol['s']))
    rec, flags = record_flags(spec, fb)
    lo = rec.get('lowE') or {}; mj = rec.get('majorana') or {}
    out.update(boundary=dict(a=fb['a'], y=fb['y'], s=fb['s']), record=rec, brief=E4.brief(rec, fb),
               Mh_dK1=rec.get('Mh_dK1'), Mh=rec.get('Mh'), k=rec.get('MWR_over_mR'),
               iv=(rec.get('iv_full') or {}).get('CW'), tb=lo.get('tb'), Enorm=lo.get('Enorm'),
               E_ud=float(lo['E'][0][1]) if lo.get('E') else None, M_i=mj.get('M'), conv=rec.get('conv'))
    log(out['brief'])
    six = bool(all(flags.values()))
    out['FLAGS_HOLD'] = six
    if six:
        HE.LN = float(spec[0])
        o = order_rows(fb, (lambda k: k % 4 == 0) if name in FOURTH_ORDER else (lambda k: True))
        flags['OR'] = bool(o['OR']); out['order'] = o
    else:
        flags['OR'] = None; out['order'] = dict(OR=None, note='not run: another flag fails')
    out['PASS'] = bool(six and flags['OR'])
    out['flags'] = flags


def margin(name, out):
    src = MARGIN[name]; spec = SPEC[src]
    f = OUT / f'STL_{src}.json'
    assert f.exists(), f'{src} has not been run'
    d = json.loads(f.read_text(encoding='utf-8'))
    out['spec'] = dict(lA=spec[0], pF=spec[1], pS=spec[2]); out['src'] = f.name
    if not d.get('boundary'):
        out.update(STANDING=False, reason=f'{src} has no solved boundary'); return
    bd = d['boundary']
    fb = boundary(spec, (bd['a'], bd['y'], bd['s']))
    m = margin_at(spec, fb)
    out['margin'] = m
    V = m['V']
    out['V'] = {k: V[k].get('Mh') for k in V}
    out['scale_B_mu'] = [(q['x'], q['Mh_B_mu']) for q in m['scale']]
    out['scale_B_held'] = [(q['x'], q['Mh_B_held']) for q in m['scale']]
    row_in = bool(all(C4.in_window(q['Mh_B_mu'], C4.MH_WINDOW) for q in m['scale']))
    out.update(N3R=bool(m.get('N3R')), N3R_inner=bool(m.get('N3R_inner')), N3R_outer=bool(m.get('N3R_outer')),
               N3R_defined=bool(m.get('N3R_defined')), ROW_IN=row_in, STANDING=bool(m.get('N3R') and row_in))
    log(f"  {name}: N3R {out['N3R']} (inner {out['N3R_inner']}, outer {out['N3R_outer']}); scale row inside the "
        f"window {row_in}")


def run(name):
    f = OUT / f'STL_{name}.json'
    if f.exists():
        log(f'{f.name} exists'); return
    pre = prefix()
    assert name.startswith('C') or pre is not None, 'variants need the freeze witness'
    t0 = time.time()
    EN.restore_setting(); EN.set_majorana(F_IN); HE.LN = 1.0
    out = dict(name=name, prefix=pre, utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
               code=hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
    try:
        if name.startswith('C'):
            control(name, out)
        elif name in MARGIN:
            margin(name, out)
        else:
            variant(name, out)
    except Exception as e:
        import traceback
        out.setdefault('PASS', False); out['error'] = repr(e); out['traceback'] = traceback.format_exc()
        log('ERROR', repr(e))
    finally:
        EN.restore_setting(); HE.LN = 1.0
    out['sec'] = round(time.time() - t0, 1)
    out['provenance'] = provenance()
    C4.dump(f, out)
    log(f"=== {name}: PASS {out.get('PASS')} FLAGS_HOLD {out.get('FLAGS_HOLD')} flags {out.get('flags')} M_h(dK1) "
        f"{out.get('Mh_dK1')} k {out.get('k')} STANDING {out.get('STANDING')} [{out['sec']} s]")


for nm in sys.argv[1:]:
    run(nm)
