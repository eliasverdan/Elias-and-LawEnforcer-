"""Check ST (PROTOCOL_ST.txt, frozen; the prefix hash is read from FREEZE_WITNESS_ST.txt and asserted).

Usage: py -3.11 st_run.py <name> [<name> ...]
  controls: C1 C2 C3 C4
  variants: T1 T2 W070 W080 W110 W125 W140 L03 L05 L2 L3 L03r L3r
Expected (protocol s.4, written before the first run): T1 closes with M_WR/m_R 1.18-1.34 and M_h with dK1
124.9-126.8 GeV and passes (55 %); the width map holds at pS 0.8 and 1.1; L3 passes (45 %), L03 passes (30 %).
Read-only imports of GL-JN4's engine, in Check IC's path order. Writes only to working/out/. No results are kept in
this file.
"""
import hashlib, json, math, pathlib, sys, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
MARK = b'----- marker: everything above this line is frozen -----'
_b = (HERE.parent / 'PROTOCOL_ST.txt').read_bytes()
PREFIX = hashlib.sha256(_b[:_b.index(MARK)]).hexdigest()
assert PREFIX in (HERE.parent / 'FREEZE_WITNESS_ST.txt').read_text(encoding='utf-8'), 'PROTOCOL_ST changed'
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
CTX = {}                                   # the parity control's point cache (independent of the couplings)

# (lA, pF, pS) of each variant (protocol s.1)
SPEC = dict(T1=(1.0, 0.3, 1.0),
            W070=(1.0, 0.3, 0.7), W080=(1.0, 0.3, 0.8), W110=(1.0, 0.3, 1.1), W125=(1.0, 0.3, 1.25),
            W140=(1.0, 0.3, 1.4),
            L03=(0.3, 0.09, 0.3), L05=(0.5, 0.15, 0.5), L2=(2.0, 0.6, 2.0), L3=(3.0, 0.9, 3.0))
RETUNE = dict(T2='T1', L03r='L03', L3r='L3')
BASE = (1.0, 0.3, 0.9)                     # K1
FULL_ORDER = {'T1', 'T2', 'L03', 'L3', 'L03r', 'L3r'}
FOURTH_ORDER = {'L05', 'L2'}
MH_SLOPE = -16.0                           # GeV per decade of pF (GL-SQ's rows), the secant's first step


def log(*a):
    print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True)


K1 = C4.load(J4 / 'gljn4' / 'out' / 'S2_c1_it1.json')
FIN = E4._base_of(K1['final_boundary']); F_IN = [float(x) for x in K1['f_in']]
MH_K1 = float(K1['final']['Mh_dK1'])
A = EN.point_A(R); SIG = A['sig']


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
    fb = dict(FIN); fb['p'] = pdict(spec); fb['retuned'] = []
    fb.update(a=float(x[0]), y=float(x[1]), s=float(x[2]))
    return fb


def square_res(spec):
    """ST-C4: the PQ-neutral part of the boundary against the expansion of the square."""
    lA, pF, pS = spec
    HE.LN = float(lA)
    c = np.asarray(HE.c0_L1(R, pdict(spec)), float)[:NN]
    sq = (lA * R.A2 + pF * R.F2 + pS * R.S2 + 2 * math.sqrt(lA * pF) * R.AF + 2 * math.sqrt(lA * pS) * R.AS
          + 2 * math.sqrt(pF * pS) * R.FS)
    return float(np.abs(c - np.asarray(sq, float)[:NN]).max())


def cont_solve(spec0, x0, spec1):
    """the third-family fit at spec1 by continuation from the solution x0 at spec0, along the straight line in the
    logs; the step is halved at a failed solve (at most 5 halvings). Returns (sol or None, path)."""
    l0 = np.log(np.array(spec0, float)); l1 = np.log(np.array(spec1, float))
    b = E4.bvec(FIN)
    x = tuple(float(q) for q in x0); t = 0.0; step = 1.0; halv = 0; path = []; sol = None
    if np.allclose(l0, l1, rtol=0, atol=1e-15):
        return dict(a=x[0], y=x[1], s=x[2], zero_length=True), path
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


def record_at(spec, x):
    """the record and the six flags at the solved boundary."""
    HE.LN = float(spec[0])
    fb = boundary(spec, x)
    rec = E4.record3(R, CTX, fb, SIG, log=log)
    flags = dict(F=bool(rec.get('N3_selfcons')), N1=bool(rec.get('N1')), N2_hess=bool(rec.get('N2_hess')),
                 N3=bool(rec.get('N3')), N4=bool(rec.get('N4')), parity_ok=bool(rec.get('parity_ok')))
    return fb, rec, flags


def summarise(out, spec, fb, rec, flags):
    lo = rec.get('lowE') or {}; mj = rec.get('majorana') or {}; d = rec.get('dk1') or {}
    out.update(spec=dict(lA=spec[0], pF=spec[1], pS=spec[2], q=fb['p']['q']), sq_res=square_res(spec),
               boundary=dict(a=fb['a'], y=fb['y'], s=fb['s']), record=rec, brief=E4.brief(rec, fb), flags=flags,
               Mh_dK1=rec.get('Mh_dK1'), Mh=rec.get('Mh'), k=rec.get('MWR_over_mR'),
               iv=(rec.get('iv_full') or {}).get('CW'), tb=lo.get('tb'), Enorm=lo.get('Enorm'), M_i=mj.get('M'),
               long_lived=d.get('long_lived'), window=rec.get('N3_window'))
    HE.LN = float(spec[0])


def finish(out, name, fb, flags):
    """ORDER where the protocol runs it, and the pass word."""
    if name.startswith('W'):
        out.update(FLAGS_HOLD=bool(all(flags.values())), PASS=None)
        return
    if all(flags.values()):
        HE.LN = float(out['spec']['lA'])
        o = order(fb, name in FOURTH_ORDER)
        flags['OR'] = bool(o['OR']); out['order'] = o
    else:
        flags['OR'] = None; out['order'] = dict(OR=None, note='not run: another flag fails')
    out.update(flags=flags, PASS=bool(all(bool(v) for v in flags.values())))


def control(name, out):
    if name == 'C1':
        HE.LN = 1.0
        sol, path = cont_solve(BASE, (FIN['a'], FIN['y'], FIN['s']), BASE)
        assert sol.get('zero_length')
        fb = dict(FIN); fb['p'] = dict(FIN['p']); fb['retuned'] = []
        rec = E4.record3(R, CTX, fb, SIG, log=log)
        flags = dict(N1=bool(rec.get('N1')), N2_hess=bool(rec.get('N2_hess')), N3=bool(rec.get('N3')),
                     N4=bool(rec.get('N4')))
        kf = K1['final']
        out.update(brief=E4.brief(rec, fb), dMh=abs(rec['Mh_dK1'] - kf['Mh_dK1']),
                   dk=abs(rec['MWR_over_mR'] - kf['MWR_over_mR']), flags=flags,
                   flags_stored={k: bool(kf.get(k)) for k in flags}, parity_ok=bool(rec.get('parity_ok')))
        out['PASS'] = bool(out['dMh'] <= 1e-6 and out['dk'] <= 1e-9 and flags == out['flags_stored'])
    elif name == 'C2':
        HE.LN = 1.0
        fb = dict(FIN); fb['p'] = dict(FIN['p'])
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
    elif name == 'C3':
        EN.restore_setting()                       # the engine's stored setting (0.4 D), as GL-SQ's job 45 used
        row = None
        for f in sorted((GLMF / 'glsq' / 'out').glob('run_w[01].jsonl')):
            for ln in f.read_text(encoding='utf-8').splitlines():
                if ln.strip():
                    q = json.loads(ln)
                    if q['job'] == 45:
                        row = q
        pt = row['pt']; assert pt['LN'] == 3.0 and pt['fm'] == 0.4 and pt['pat'] == 'D' and pt['sig'] == 1
        Aj = json.load(open(GLMF / 'glhe' / 'out' / 'A.json'))
        b = np.zeros(HE.KTOT - NN)
        for k in (85, 93):
            b[k - NN] = float(Aj['b_nonzero'][str(k)])
        b[84 - NN] = row['b84']; b[86 - NN] = row['b86']
        HE.LN = 3.0
        c0 = HE.c0_L1(R, dict(pF=pt['pF'], q=pt['q'], sAF=1.0, sAS=1.0, sFS=1.0), b)
        rec = HE.full_record(R, c0, 1, row['y'], row['s'], 'stc3', do_order=False)
        mh = (rec.get('match') or {}).get('Mh')
        out.update(row=dict(MWR=row['MWR'], Mh=row['Mh']), got=dict(MWR=rec.get('MWR_over_mR'), Mh=mh),
                   dMWR=abs(rec['MWR_over_mR'] - row['MWR']), dMh=abs(mh - row['Mh']))
        HE.LN = 1.0
        c1 = HE.c0_L1(R, dict(pF=pt['pF'], q=pt['q'], sAF=1.0, sAS=1.0, sFS=1.0), b)
        out['c0_changes_with_LN'] = float(np.abs(np.asarray(c0) - np.asarray(c1)).max())
        out['PASS'] = bool(out['dMWR'] <= 1e-6 and out['dMh'] <= 1e-4 and out['c0_changes_with_LN'] > 0.1)
        log(f"  C3: M_WR/m_R {rec.get('MWR_over_mR')} stored {row['MWR']}; M_h {mh} stored {row['Mh']}")
    elif name == 'C4':
        res = {k: square_res(v) for k, v in SPEC.items()}
        res['K1'] = square_res(BASE)
        out.update(sq_res=res, PASS=bool(max(res.values()) <= 1e-12))
        log('  C4:', res)


def variant(name, out):
    spec = SPEC[name]
    sol, path = cont_solve(BASE, (FIN['a'], FIN['y'], FIN['s']), spec)
    out['continuation'] = path
    if sol is None:
        out.update(spec=dict(lA=spec[0], pF=spec[1], pS=spec[2]), PASS=(None if name.startswith('W') else False),
                   FLAGS_HOLD=(False if name.startswith('W') else None),
                   flags=dict(F=False), reason='the fit does not close (continuation exhausted)')
        return
    out['solve'] = sol
    fb, rec, flags = record_at(spec, (sol['a'], sol['y'], sol['s']))
    summarise(out, spec, fb, rec, flags)
    log(out['brief'])
    finish(out, name, fb, flags)


def retune(name, out):
    """T2 / L03r / L3r: pF moved at fixed lA and pS = lA until M_h with dK1 equals K1's within 0.05 GeV."""
    src = RETUNE[name]
    f = OUT / f'ST_{src}.json'
    assert f.exists(), f'{src} has not been run'
    d = C4.load(f)
    if d.get('PASS'):
        out.update(entered=False, PASS=None, note=f'{src} passes; the re-tune is not entered')
        return
    out['entered'] = True
    lA = SPEC[src][0]; lo, hi = 0.1 * lA, 1.0 * lA
    trials = []

    def trial(pF, spec0, x0):
        spec = (lA, float(pF), lA)
        sol, path = cont_solve(spec0, x0, spec)
        if sol is None:
            trials.append(dict(pF=float(pF), fail='the fit does not close')); return None
        fb, rec, flags = record_at(spec, (sol['a'], sol['y'], sol['s']))
        t = dict(pF=float(pF), a=sol['a'], y=sol['y'], s=sol['s'], Mh_dK1=rec.get('Mh_dK1'),
                 k=rec.get('MWR_over_mR'), flags=flags)
        trials.append(t)
        log(f"  trial pF {pF:.6f}: M_h(dK1) {t['Mh_dK1']} k {t['k']} flags {flags}")
        return spec, (sol['a'], sol['y'], sol['s']), fb, rec, flags

    # the first point: the source variant itself where it has a solution, else K1
    if d.get('boundary') and d.get('Mh_dK1') is not None:
        p0 = SPEC[src][1]; m0 = float(d['Mh_dK1']); s0 = SPEC[src]
        x0 = (d['boundary']['a'], d['boundary']['y'], d['boundary']['s'])
    else:
        r0 = trial(0.3 * lA, BASE, (FIN['a'], FIN['y'], FIN['s']))
        if r0 is None or trials[-1]['Mh_dK1'] is None:
            out.update(trials=trials, PASS=False, reason='no starting point with a matched M_h'); return
        p0 = trials[-1]['pF']; m0 = float(trials[-1]['Mh_dK1']); s0, x0 = r0[0], r0[1]
    p1 = min(hi, max(lo, p0 * 10 ** ((MH_K1 - m0) / MH_SLOPE)))
    best = None
    for it in range(6):
        r1 = trial(p1, s0, x0)
        if r1 is None or trials[-1]['Mh_dK1'] is None:
            p1 = math.sqrt(p0 * p1)                  # halve the step in ln pF
            continue
        m1 = float(trials[-1]['Mh_dK1'])
        if abs(m1 - MH_K1) <= 0.05:
            best = r1; break
        slope = (m1 - m0) / (math.log(p1) - math.log(p0)) if p1 != p0 else None
        p0, m0, s0, x0 = p1, m1, r1[0], r1[1]
        if not slope:
            break
        p1 = min(hi, max(lo, math.exp(math.log(p0) + (MH_K1 - m0) / slope)))
        if p1 == p0:
            break
    out['trials'] = trials
    if best is None:
        out.update(PASS=False, reason='the re-tune did not reach K1\'s M_h within 0.05 GeV in 6 trials')
        return
    spec, x, fb, rec, flags = best
    summarise(out, spec, fb, rec, flags)
    log(out['brief'])
    finish(out, name, fb, flags)


def run(name):
    f = OUT / f'ST_{name}.json'
    if f.exists():
        log(f'{f.name} exists'); return
    t0 = time.time()
    EN.restore_setting(); EN.set_majorana(F_IN); HE.LN = 1.0
    out = dict(name=name, prefix=PREFIX, utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
               code=hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
    try:
        if name.startswith('C'):
            control(name, out)
        elif name in RETUNE:
            retune(name, out)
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
        f"{out.get('Mh_dK1')} k {out.get('k')} [{out['sec']} s]")


for nm in sys.argv[1:]:
    run(nm)
