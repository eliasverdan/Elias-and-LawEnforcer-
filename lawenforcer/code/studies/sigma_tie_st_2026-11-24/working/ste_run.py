"""Check ST-E (PROTOCOL_STE.txt). The benchmark's boundary varied with the mixing entry E_ud(m_R) held at K1's value.

Usage: py -3.11 ste_run.py <name> [<name> ...]
  controls (run BEFORE the freeze; they need no witness): C1 C2 C3
  variants (refuse to run without FREEZE_WITNESS_STE.txt matching the protocol):
           E070 E080 E100 E110 E125 E140   KE03 KE3   FE020 FE045
Expected (protocol s.4, written before the first variant run): M_h with dK1 within about 1 GeV of K1's across the
pS map; D5 first at every map point (60 %); lambda_N moves M_h by about -3.3 GeV per decade at fixed mixing.
Read-only imports of GL-JN4's engine, in Check IC's path order. Writes only to working/out/ (STE_*.json). No results
are kept in this file.
"""
import hashlib, json, math, pathlib, sys, time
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
from scipy.optimize import root
import glhe_lib as HE
R = HE.make_HR('191')
import gljn4_common as C4
import gljn4_eng as E4
EN = E4.EN; gr = E4.gr; NN = HE.NN
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
CTX = {}

SPEC = dict(E070=(1.0, 0.3, 0.7), E080=(1.0, 0.3, 0.8), E100=(1.0, 0.3, 1.0), E110=(1.0, 0.3, 1.1),
            E125=(1.0, 0.3, 1.25), E140=(1.0, 0.3, 1.4),
            KE03=(0.3, 0.09, 0.27), KE3=(3.0, 0.9, 2.7),
            FE020=(1.0, 0.2, 0.9), FE045=(1.0, 0.45, 0.9))
BASE = (1.0, 0.3, 0.9)
FULL_ORDER = {'E070', 'E100', 'E140', 'KE03', 'KE3'}
FOURTH_ORDER = {'E080', 'E110', 'E125'}


def log(*a):
    print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True)


def prefix():
    """the frozen prefix hash; None before the freeze (controls only)."""
    w = HERE.parent / 'FREEZE_WITNESS_STE.txt'; pr = HERE.parent / 'PROTOCOL_STE.txt'
    if not (w.exists() and pr.exists()):
        return None
    b = pr.read_bytes(); h = hashlib.sha256(b[:b.index(MARK)]).hexdigest()
    assert h in w.read_text(encoding='utf-8'), 'PROTOCOL_STE changed'
    return h


K1 = C4.load(J4 / 'gljn4' / 'out' / 'S2_c1_it1.json')
FIN = E4._base_of(K1['final_boundary']); F_IN = [float(x) for x in K1['f_in']]
A = EN.point_A(R); SIG = A['sig']
E_TGT = float(K1['final']['lowE']['E'][0][1])            # K1's stored mixing entry E_ud(m_R) (row u = Phi, column d = Sigma)
X_K1 = (FIN['a'], FIN['y'], FIN['s'], 1.0)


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
    """K1's boundary record with the variant's L1 numbers, the b84 factor t84 = x[3] (its partner follows through
    the completion in gljn4_eng.bvec) and (a, y, s) = x[:3]."""
    fb = dict(FIN); fb['p'] = pdict(spec); fb['retuned'] = []
    fb.update(t84=float(x[3]), sign=1.0, completed=True, a=float(x[0]), y=float(x[1]), s=float(x[2]))
    return fb


def res4(spec, x):
    """the four equations: the engine's fit conditions (y_fit = y, s_fit = s, RG = 0) and E_ud(m_R) = K1's."""
    HE.LN = float(spec[0])
    fb = boundary(spec, x)
    r = HE.evaluate(R, E4.c0_of(R, fb), fb['y'], fb['s'], want_gw=False)
    if not r['adm']:
        return None
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], SIG)
    return np.array([lf['y'] - fb['y'], lf['s'] - fb['s'], lf['RG'], float(np.real(np.asarray(r['E']))[0, 1]) - E_TGT])


SCALE = np.array([1.0, 100.0, 1.0, 10.0])


def solve4_at(spec, x0):
    def f(x):
        r = res4(spec, x)
        return np.array([1e3] * 4) if r is None else r * SCALE
    sol = root(f, np.array(x0, float), method='hybr', options=dict(xtol=1e-13, factor=0.1))
    r = res4(spec, sol.x)
    ok = bool(r is not None and np.abs(r).max() <= 1e-10)
    return dict(a=float(sol.x[0]), y=float(sol.x[1]), s=float(sol.x[2]), t84=float(sol.x[3]),
                resid=(None if r is None else [float(q) for q in r]), nfev=int(sol.nfev), ok=ok)


def cont_solve(spec0, x0, spec1):
    """(a, y, s, t84) at spec1 by continuation from the solution x0 at spec0 along the straight line in the logs of
    (lA, pF, pS); the step is halved at a failed solve (at most 5 halvings)."""
    l0 = np.log(np.array(spec0, float)); l1 = np.log(np.array(spec1, float))
    x = tuple(float(q) for q in x0); t = 0.0; step = 1.0; halv = 0; path = []; sol = None
    while t < 1.0 - 1e-12:
        tn = min(1.0, t + step)
        sp = tuple(float(q) for q in np.exp(l0 + tn * (l1 - l0))) if tn < 1.0 else tuple(float(q) for q in spec1)
        s_ = solve4_at(sp, x)
        if not s_['ok']:
            path.append(dict(t=tn, spec=sp, fail=True, resid=s_['resid']))
            log(f'   continuation: t {tn:.4f} FAILED (resid {s_["resid"]}); step halved')
            step *= 0.5; halv += 1
            if halv > 5:
                return None, path
            continue
        sol = s_; x = (sol['a'], sol['y'], sol['s'], sol['t84']); t = tn
        path.append(dict(t=tn, spec=sp, a=x[0], y=x[1], s=x[2], t84=x[3]))
        log(f'   continuation: t {tn:.4f} lA {sp[0]:.4g} pF {sp[1]:.4g} pS {sp[2]:.4g} -> a {x[0]:.8f} y {x[1]:.8f} '
            f's {x[2]:.8f} t84 {x[3]:.8f} [nfev {sol["nfev"]}]')
    return sol, path


def order(fb, everyfourth):
    r = HE.evaluate(R, E4.c0_of(R, fb), fb['y'], fb['s'], want_gw=True)
    ce = np.asarray(r['gw']['c_e'])
    starts, dbl, nL2 = E4.order_starts(R, r, SIG)
    fv = gr.FastVS(R.S, ce)
    rows = []
    for i in [k for k in range(len(starts)) if (not everyfourth or k % 4 == 0)]:
        nm, grp, x0, ft = starts[i]
        t1 = time.time()
        v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=ft)[0]
        info = gr.orbit_info_S(R.S, x)
        d5 = bool(gr.is_D5_S(info)); row = dict(i=i, name=nm, group=grp)
        if not d5 and abs(float(v)) < 1e-9:
            # an end within 1e-9 of D5 that misses the flag is continued with tighter tolerances before it is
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
                lowest_nonD5=(min(nd) if nd else None),
                V_D5=float(fv.val_grad(R.S.nD5[None, :])[0][0]))


def record_flags(spec, fb):
    HE.LN = float(spec[0])
    rec = E4.record3(R, CTX, fb, SIG, log=log)
    flags = dict(F=bool(rec.get('N3_selfcons')), N1=bool(rec.get('N1')), N2_hess=bool(rec.get('N2_hess')),
                 N3=bool(rec.get('N3')), N4=bool(rec.get('N4')), parity_ok=bool(rec.get('parity_ok')))
    return rec, flags


def control(name, out):
    EN.set_majorana(F_IN); HE.LN = 1.0
    if name == 'C1':
        s_ = solve4_at(BASE, (1.1 * FIN['a'], FIN['y'], FIN['s'], 1.1))
        dev = [abs(s_['a'] - FIN['a']), abs(s_['y'] - FIN['y']), abs(s_['s'] - FIN['s']), abs(s_['t84'] - 1.0)]
        r0 = res4(BASE, X_K1)
        out.update(solve=s_, dev=dev, resid_at_K1=[float(q) for q in r0],
                   PASS=bool(s_['ok'] and max(dev) <= 1e-7 and np.abs(r0).max() <= 1e-8))
        log(f"  C1: solve from (1.1 a, y, s, 1.1): dev {dev}; residuals at K1's stored point {r0.tolist()}")
    elif name == 'C2':
        fb = boundary(BASE, X_K1); fb['p'] = dict(FIN['p'])
        rec, flags = record_flags(BASE, fb)
        kf = K1['final']; stored = {k: bool(kf.get(k)) for k in ('N1', 'N2_hess', 'N3', 'N4')}
        stored['parity_ok'] = bool(K1['flags'].get('parity_ok'))
        out.update(brief=E4.brief(rec, fb), dMh=abs(rec['Mh_dK1'] - kf['Mh_dK1']),
                   dk=abs(rec['MWR_over_mR'] - kf['MWR_over_mR']), flags=flags, flags_stored=stored,
                   dE=abs(float(rec['lowE']['E'][0][1]) - E_TGT))
        out['PASS'] = bool(out['dMh'] <= 1e-6 and out['dk'] <= 1e-9 and flags['F']
                           and all(flags[k] == stored[k] for k in stored))
    elif name == 'C3':
        # the solve only, against the referee's post-hoc mixing-held points (another code; no record here)
        rows = []
        for tag, spec in (('E070', SPEC['E070']), ('E100', SPEC['E100']), ('E140', SPEC['E140'])):
            ref = json.loads((HERE / 'referee_str' / 'out' / f'REFSTR_{tag}.json').read_text(encoding='utf-8'))['solve']
            sol, path = cont_solve(BASE, X_K1, spec)
            row = dict(tag=tag, mine=sol, referee={k: ref[k] for k in ('a', 'y', 's', 't84')})
            row['dev'] = (None if sol is None else
                          [abs(sol[k] - ref[k]) for k in ('a', 'y', 's', 't84')])
            rows.append(row); log(f"  C3 {tag}: dev (a, y, s, t84) {row['dev']}")
        out.update(rows=rows, PASS=bool(all(q['dev'] is not None and max(q['dev']) <= 1e-7 for q in rows)))


def variant(name, out):
    spec = SPEC[name]
    out['spec'] = dict(lA=spec[0], pF=spec[1], pS=spec[2], q=pdict(spec)['q'])
    EN.set_majorana(F_IN)
    sol, path = cont_solve(BASE, X_K1, spec)
    out['continuation'] = path
    if sol is None:
        out.update(PASS=False, FLAGS_HOLD=False, flags=dict(F=False),
                   reason='no solution with the mixing held (continuation exhausted)'); return
    out['solve'] = sol
    fb = boundary(spec, (sol['a'], sol['y'], sol['s'], sol['t84']))
    rec, flags = record_flags(spec, fb)
    lo = rec.get('lowE') or {}; mj = rec.get('majorana') or {}
    b = E4.bvec(fb)
    out.update(boundary=dict(a=fb['a'], y=fb['y'], s=fb['s'], t84=fb['t84']), record=rec, brief=E4.brief(rec, fb),
               b84_over_b86=float(b[84 - NN] / b[86 - NN]),
               Mh_dK1=rec.get('Mh_dK1'), Mh=rec.get('Mh'), k=rec.get('MWR_over_mR'),
               iv=(rec.get('iv_full') or {}).get('CW'), tb=lo.get('tb'), Enorm=lo.get('Enorm'),
               E_ud=float(lo['E'][0][1]) if lo.get('E') else None, M_i=mj.get('M'), conv=rec.get('conv'))
    log(out['brief'])
    six = bool(all(flags.values())) and abs(out['E_ud'] - E_TGT) <= 1e-9
    out['FLAGS_HOLD'] = six
    if name in FULL_ORDER or name in FOURTH_ORDER:
        if six:
            HE.LN = float(spec[0])
            o = order(fb, name in FOURTH_ORDER); flags['OR'] = bool(o['OR']); out['order'] = o
        else:
            flags['OR'] = None; out['order'] = dict(OR=None, note='not run: another flag fails')
        out['PASS'] = bool(six and flags['OR'])
    else:
        out['PASS'] = None
    out['flags'] = flags


def run(name):
    f = OUT / f'STE_{name}.json'
    if f.exists():
        log(f'{f.name} exists'); return
    pre = prefix()
    assert name.startswith('C') or pre is not None, 'variants need the freeze witness'
    t0 = time.time()
    EN.restore_setting(); HE.LN = 1.0
    out = dict(name=name, prefix=pre, utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
               code=hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest(), E_target=E_TGT)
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
        f"{out.get('Mh_dK1')} k {out.get('k')} t84 {(out.get('boundary') or {}).get('t84')} [{out['sec']} s]")


for nm in sys.argv[1:]:
    run(nm)
