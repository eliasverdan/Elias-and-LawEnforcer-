"""Check ST-R (PROTOCOL_STR.txt, frozen; the prefix hash is read from FREEZE_WITNESS_STR.txt and asserted).

Usage: py -3.11 str_run.py <name> [<name> ...]
  controls: C1 C2 C3
  variants: R070 R080 R100 R110 R125 R140 K03 K3
Expected (protocol s.4, written before the first run): the rule holds at all eight boundaries; M_h under the rule
rises with pS at about half the held-direction slope (RULE-REDUCES, 60 %); R100 passes (75 %); a in 0.85-1.10.
Read-only imports of GL-JN4's engine and rule, in Check IC's path order. Writes only to working/out/ (STR_*.json).
No results are kept in this file.
"""
import hashlib, json, math, pathlib, sys, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
MARK = b'----- marker: everything above this line is frozen -----'
_b = (HERE.parent / 'PROTOCOL_STR.txt').read_bytes()
PREFIX = hashlib.sha256(_b[:_b.index(MARK)]).hexdigest()
assert PREFIX in (HERE.parent / 'FREEZE_WITNESS_STR.txt').read_text(encoding='utf-8'), 'PROTOCOL_STR changed'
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
import gljn4_rule as RU
EN = E4.EN; gr = E4.gr; NN = HE.NN
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
CTX = {}

SPEC = dict(R070=(1.0, 0.3, 0.7), R080=(1.0, 0.3, 0.8), R100=(1.0, 0.3, 1.0), R110=(1.0, 0.3, 1.1),
            R125=(1.0, 0.3, 1.25), R140=(1.0, 0.3, 1.4), K03=(0.3, 0.09, 0.27), K3=(3.0, 0.9, 2.7))
BASE = (1.0, 0.3, 0.9)
ORDER_AT = {'R100', 'R070', 'R140'}


def log(*a):
    print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True)


K1 = C4.load(J4 / 'gljn4' / 'out' / 'S2_c1_it1.json')
FIN = E4._base_of(K1['final_boundary']); F_IN = [float(x) for x in K1['f_in']]
A = EN.point_A(R); SIG = A['sig']
B_K1 = E4.bvec(FIN)                                    # K1's completed direction (108)
RULE_K1 = C4.load(J4 / 'gljn4' / 'out' / 'RULE_tied.json')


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


def rule_at(lA, p):
    """the stage-A rule on the tied vectors (sign +1) at the boundary (lA, p): gljn4_rule.rule's assembly with p in
    place of P134. GL-HE's setting otherwise (asserted)."""
    t0 = time.time()
    EN.restore_setting()
    st = HE.ST
    assert abs(st.fm - 0.4) < 1e-15 and st.pat == 'D' and HE.LB == 1.5e15, (st.fm, st.pat, HE.LB)
    HE.LN = float(lA)
    y, s = float(HE.R6['y']), float(HE.R6['s'])
    cols = [E4.u_vec(j, 1.0, True) for j in RU.SUB]
    rsp = RU.response(R, p, y, s, cols)
    ER6 = RU.r6_target(R, p)
    b, sv, rank, res = RU.solve_direction(rsp['J'], ER6)
    bsrc = np.zeros(HE.KTOT - NN)
    for i, j in enumerate(RU.SUB):
        bsrc[j - NN] = b[i]
    bfull = E4.complete(bsrc, 1.0)
    bk = np.array(RULE_K1['b'], float)
    return dict(p=dict(p), lA=float(lA), y=y, s=s, J_sv=sv.tolist(), J_rank=rank, J_cond=float(sv[0] / sv[-1]),
                residual=res, lin=rsp['lin'], E_R6=np.asarray(ER6).tolist(),
                E_R6_norm=float(np.linalg.norm(np.asarray(ER6))), b=b.tolist(), b_src=bsrc.tolist(),
                b84_over_b86=float(b[0] / b[2]), cos_to_K1=float(b @ bk / (np.linalg.norm(b) * np.linalg.norm(bk))),
                norm_ratio_to_K1=float(np.linalg.norm(b) / np.linalg.norm(bk)),
                ok=bool(rank == 4 and res <= C4.RULE_RES_TOL), sec=round(time.time() - t0, 1)), bfull


def cont_solve(spec0, b0, x0, spec1, b1):
    """the third-family fit at (spec1, direction b1) by continuation from the solution x0 at (spec0, b0): straight in
    the logs of the boundary, linear in the direction; the step is halved at a failed solve (at most 5 halvings)."""
    l0 = np.log(np.array(spec0, float)); l1 = np.log(np.array(spec1, float))
    b0 = np.asarray(b0, float); b1 = np.asarray(b1, float)
    x = tuple(float(q) for q in x0); t = 0.0; step = 1.0; halv = 0; path = []; sol = None
    if np.allclose(l0, l1, rtol=0, atol=1e-15) and np.abs(b1 - b0).max() == 0.0:
        return dict(a=x[0], y=x[1], s=x[2], zero_length=True), path
    while t < 1.0 - 1e-12:
        tn = min(1.0, t + step)
        sp = tuple(float(q) for q in np.exp(l0 + tn * (l1 - l0))) if tn < 1.0 else tuple(float(q) for q in spec1)
        bt = b0 + tn * (b1 - b0) if tn < 1.0 else b1
        HE.LN = sp[0]
        s_ = E4.solve3(R, pdict(sp), bt, SIG, x, log=None)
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


def boundary(p, bsrc, x):
    fb = dict(FIN); fb['p'] = dict(p); fb['retuned'] = []
    fb.update(bhat_src=[float(q) for q in bsrc], t84=1.0, sign=1.0, completed=True,
              a=float(x[0]), y=float(x[1]), s=float(x[2]))
    return fb


def order(fb):
    r = HE.evaluate(R, E4.c0_of(R, fb), fb['y'], fb['s'], want_gw=True)
    ce = np.asarray(r['gw']['c_e'])
    starts, dbl, nL2 = E4.order_starts(R, r, SIG)
    fv = gr.FastVS(R.S, ce)
    rows = []
    for i in range(len(starts)):
        nm, grp, x0, ft = starts[i]
        t1 = time.time()
        v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=ft)[0]
        info = gr.orbit_info_S(R.S, x)
        d5 = bool(gr.is_D5_S(info))
        if not d5 and abs(float(v)) < 1e-9:
            # Check ST's deviation D1: an end within 1e-9 of D5 that misses the flag is continued with tighter
            # tolerances before it is classified (both stops are stored)
            v2, x2 = gr.sphere_min_lbfgs(fv, np.array([x]), gtol=1e-14, ftol=1e-22)[0]
            info2 = gr.orbit_info_S(R.S, x2)
            rows.append(dict(i=i, name=nm, group=grp, value=float(v2), isD5=bool(gr.is_D5_S(info2)),
                             first_stop=dict(value=float(v), isD5=False),
                             side=('R' if info2['normR'] >= info2['normL'] else 'L'), sec=round(time.time() - t1, 1)))
        else:
            rows.append(dict(i=i, name=nm, group=grp, value=float(v), isD5=d5,
                             side=('R' if info['normR'] >= info['normL'] else 'L'), sec=round(time.time() - t1, 1)))
        log(f"  [{i:3d}] {grp:8s} {nm}: V {rows[-1]['value']:+.4e} D5 {rows[-1]['isD5']} ({rows[-1]['side']}) "
            f"[{rows[-1]['sec']:.0f} s]")
    low = min(rows, key=lambda z: z['value'])
    nd = [z['value'] for z in rows if not z['isD5']]
    return dict(n_starts=len(starts), n_run=len(rows), rows=rows, lowest=low, OR=bool(low['isD5']),
                lowest_nonD5=(min(nd) if nd else None),
                V_D5=float(fv.val_grad(R.S.nD5[None, :])[0][0]))


def record_flags(fb, lA):
    HE.LN = float(lA)
    rec = E4.record3(R, CTX, fb, SIG, log=log)
    flags = dict(F=bool(rec.get('N3_selfcons')), N1=bool(rec.get('N1')), N2_hess=bool(rec.get('N2_hess')),
                 N3=bool(rec.get('N3')), N4=bool(rec.get('N4')), parity_ok=bool(rec.get('parity_ok')))
    return rec, flags


def control(name, out):
    rl, bfull = rule_at(1.0, dict(HE.P134))
    if name == 'C1':
        db = float(np.abs(np.array(rl['b']) - np.array(RULE_K1['b'])).max())
        dE = float(np.abs(np.array(rl['E_R6']) - np.array(RULE_K1['E_R6'])).max())
        dfull = float(np.abs(bfull - np.array(RULE_K1['b_full'])).max())
        out.update(rule=rl, db=db, dE=dE, dfull=dfull,
                   PASS=bool(db <= 1e-12 and dE <= 1e-14 and rl['J_rank'] == 4 and dfull <= 1e-12))
        log(f"  C1: max |b' - stored| {db:.2e}; max |E_R6 - stored| {dE:.2e}; rank {rl['J_rank']}")
    elif name == 'C2':
        EN.set_majorana(F_IN); HE.LN = 1.0
        sol, path = cont_solve(BASE, B_K1, (FIN['a'], FIN['y'], FIN['s']), BASE, B_K1)
        assert sol.get('zero_length')
        fb = boundary(dict(HE.P134), rl['b_src'], (FIN['a'], FIN['y'], FIN['s']))
        out['direction_dev'] = float(np.abs(E4.bvec(fb) - B_K1).max())
        rec, flags = record_flags(fb, 1.0)
        kf = K1['final']; stored = {k: bool(kf.get(k)) for k in ('N1', 'N2_hess', 'N3', 'N4')}
        stored['parity_ok'] = bool(K1['flags'].get('parity_ok'))
        out.update(brief=E4.brief(rec, fb), dMh=abs(rec['Mh_dK1'] - kf['Mh_dK1']),
                   dk=abs(rec['MWR_over_mR'] - kf['MWR_over_mR']), flags=flags, flags_stored=stored)
        out['PASS'] = bool(out['dMh'] <= 1e-6 and out['dk'] <= 1e-9 and flags['F']
                           and all(flags[k] == stored[k] for k in stored))
    elif name == 'C3':
        EN.set_majorana(F_IN); HE.LN = 1.0
        sol, path = cont_solve(BASE, B_K1, (FIN['a'], FIN['y'], FIN['s']), BASE, 1.1 * B_K1)
        out.update(path=path, da=abs(sol['a'] - FIN['a'] / 1.1), dy=abs(sol['y'] - FIN['y']),
                   ds=abs(sol['s'] - FIN['s']))
        out['PASS'] = bool(out['da'] <= 1e-8 and out['dy'] <= 1e-9 and out['ds'] <= 1e-9)
        log(f"  C3: da {out['da']:.2e} dy {out['dy']:.2e} ds {out['ds']:.2e}")


def variant(name, out):
    spec = SPEC[name]; p = pdict(spec)
    out['spec'] = dict(lA=spec[0], pF=spec[1], pS=spec[2], q=p['q'])
    rl, bfull = rule_at(spec[0], p)
    out['rule'] = rl
    log(f"  rule at {spec}: rank {rl['J_rank']} cond {rl['J_cond']:.3f} residual {rl['residual']:.2e} |E_R6| "
        f"{rl['E_R6_norm']:.5f} b84/b86 {rl['b84_over_b86']:.6f} cos to K1 {rl['cos_to_K1']:.8f} norm ratio "
        f"{rl['norm_ratio_to_K1']:.5f} -> {'ok' if rl['ok'] else 'FAILED'}")
    if not rl['ok']:
        out.update(PASS=False, flags=dict(F=False), reason='the rule fails at this boundary'); return
    EN.set_majorana(F_IN)
    sol, path = cont_solve(BASE, B_K1, (FIN['a'], FIN['y'], FIN['s']), spec, bfull)
    out['continuation'] = path
    if sol is None:
        out.update(PASS=False, flags=dict(F=False), reason='the fit does not close (continuation exhausted)'); return
    out['solve'] = sol
    fb = boundary(p, rl['b_src'], (sol['a'], sol['y'], sol['s']))
    assert float(np.abs(E4.bvec(fb) - bfull).max()) < 1e-15
    rec, flags = record_flags(fb, spec[0])
    lo = rec.get('lowE') or {}; mj = rec.get('majorana') or {}
    out.update(boundary=dict(a=fb['a'], y=fb['y'], s=fb['s']), record=rec, brief=E4.brief(rec, fb),
               Mh_dK1=rec.get('Mh_dK1'), Mh=rec.get('Mh'), k=rec.get('MWR_over_mR'),
               iv=(rec.get('iv_full') or {}).get('CW'), tb=lo.get('tb'), Enorm=lo.get('Enorm'), M_i=mj.get('M'),
               conv=rec.get('conv'))
    log(out['brief'])
    six = bool(all(flags.values()))
    out['FLAGS_HOLD'] = six
    if name in ORDER_AT:
        if six:
            HE.LN = float(spec[0])
            o = order(fb); flags['OR'] = bool(o['OR']); out['order'] = o
        else:
            flags['OR'] = None; out['order'] = dict(OR=None, note='not run: another flag fails')
        out['PASS'] = bool(all(bool(v) for v in flags.values()))
    else:
        out['PASS'] = None
    out['flags'] = flags


def run(name):
    f = OUT / f'STR_{name}.json'
    if f.exists():
        log(f'{f.name} exists'); return
    t0 = time.time()
    EN.restore_setting(); HE.LN = 1.0
    out = dict(name=name, prefix=PREFIX, utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
               code=hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
    try:
        if name.startswith('C'):
            control(name, out)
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
        f"{out.get('Mh_dK1')} k {out.get('k')} a {(out.get('boundary') or {}).get('a')} [{out['sec']} s]")


for nm in sys.argv[1:]:
    run(nm)
