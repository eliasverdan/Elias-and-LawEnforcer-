"""Referee of Check ST-L and Audit AA-R: independent recomputation (post hoc; outside the frozen protocols).
Does NOT import stl_run.py or aar_run.py. The engine (GL-JN4's) is imported read-only. The boundary is assembled
from glhr_lib's R.c0 with (lambda_N, pF, pS) as numbers and my own tied completion; glhe_lib.LN is poisoned (777)
in the modes 'solve' and 'order'. Mode 'margin' calls the engine's margin3 (which needs the engine's own boundary
route); there the engine's boundary is asserted equal to mine.

Usage (py -3.11 ref_aar.py <mode> ...):
  solve <tag> <lN>                 the third-family fit at (lN, 0.3 lN, 0.9 lN) on K1's direction, directly at the
                                   target boundary (no continuation): MINPACK lm on (y_fit - y, s_fit - s, RG) from
                                   two displaced starts, and a nested solve (my own damped fixed point in (y, s) at
                                   fixed a; brentq on RG(a)); then the record (gljn2_eng.record2 + parity control).
  margin <tag> <kind> <src> [x_min] gljn4_eng.margin3 (V0-V3 and the scale row; no V4-V7) at a stored solution.
                                   kind = STL | IC | STE. x_min: also recompute the 0.5 m_R row with run_below's
                                   lower end at x_min and tighter tolerances (numerical sensitivity of the row).
  order <tag> <kind> <src> <seed> <max_sec> <min_starts> <where>
                                   my own ORDER starts (none of order_starts'); where = gw (the record's c_e) or
                                   cross (EXT points: the scale below m_R where the D5 quartic crosses zero).
Writes only to this folder (out/)."""
import json, math, pathlib, sys, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
J1 = NOTES / 'gl_joint_nt_2026-11-10'; J2 = NOTES / 'gl_joint_nt2_2026-11-11'
J3 = NOTES / 'gl_joint_nt3_2026-11-11'; J4 = NOTES / 'gl_joint_nt4_2026-11-11'
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
for p in (J1 / 'working' / 'referee_gljn', J1 / 'gljn', J2 / 'gljn2', J2 / 'working' / 'referee_gljn2',
          J3 / 'working' / 'referee_gljn3', GLMF / 'glhe', J4 / 'gljn4'):
    sys.path.insert(0, str(p))
import numpy as np
from scipy.optimize import root, brentq
import glhe_lib as HE
R = HE.make_HR('191')
import gljn4_eng as E4
EN = E4.EN; E2 = E4.E2; gr = E4.gr; RF = E4.RF; C4 = E4.C4; NN = HE.NN; MR = HE.MR
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
SRCDIR = dict(STL=NOTES / 'sigma_tie_st_2026-11-24' / 'working' / 'out',
              STE=NOTES / 'sigma_tie_st_2026-11-24' / 'working' / 'out',
              IC=NOTES / 'inertness_checks_ic_2026-11-23' / 'working' / 'out')


def log(*a):
    print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True)


K1 = json.loads((J4 / 'gljn4' / 'out' / 'S2_c1_it1.json').read_text(encoding='utf-8'))
FB = K1['final_boundary']; F_IN = [float(x) for x in K1['f_in']]
AJ = json.load(open(GLMF / 'glhe' / 'out' / 'A.json')); SIG = int(AJ['sig'])
A_K1, Y_K1, S_K1 = float(FB['a']), float(FB['y']), float(FB['s'])
SUB = (84, 85, 86, 93)
PARTNER = {84: {125: 0.5}, 85: {127: 1.0, 128: -1.0}, 86: {127: 1.0}, 93: {136: 1.0}}
SRC_K1 = {j: float(FB['bhat_src'][j - NN]) for j in SUB}


def uvec(j, sign=1.0):
    u = np.zeros(HE.KTOT - NN); u[j - NN] = 1.0
    for k, w in PARTNER[j].items():
        u[k - NN] += sign * w
    return u


def direction(src=None, t84=1.0, sign=1.0):
    src = SRC_K1 if src is None else src
    return sum((t84 if j == 84 else 1.0) * src[j] * uvec(j, sign) for j in SUB)


assert np.abs(direction() - np.array(FB['bhat'], float)).max() < 1e-15


def c0_own(spec, charged):
    lA, pF, pS = spec
    c = np.array(R.c0(lA, pF, pS, math.sqrt(lA * pF), math.sqrt(lA * pS), math.sqrt(pF * pS)), float)
    assert len(c) == HE.KTOT
    c[NN:] = np.asarray(charged, float)
    return c


def set_k1():
    EN.restore_setting(); st = EN.set_majorana(F_IN)
    assert HE.ST is st and HE.LB == 1.5e15
    return st


NEV = [0]


def ev(spec, a, y, s, d):
    NEV[0] += 1
    r = HE.evaluate(R, c0_own(spec, a * d), y, s, want_gw=False)
    if not r['adm']:
        return None
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], SIG)
    return dict(f=np.array([lf['y'] - y, lf['s'] - s, lf['RG']]), E=np.real(np.asarray(r['E'])), tb=float(lf['tb']),
                yfit=float(lf['y']), sfit=float(lf['s']), RG=float(lf['RG']))


def own_fp(spec, a, d, y, s, tol=1e-13, itmax=60, damp=0.8):
    """my own damped fixed point in (y, s) at fixed amplitude."""
    for it in range(itmax):
        e = ev(spec, a, y, s, d)
        if e is None:
            return None
        if abs(e['f'][0]) + abs(e['f'][1]) < tol:
            return dict(y=y, s=s, RG=e['RG'], it=it, E=e['E'], tb=e['tb'])
        w = damp if it < 8 else 1.0
        y, s = y + w * e['f'][0], s + w * e['f'][1]
    return None


def record(spec, charged, y, s):
    c0 = c0_own(spec, charged)
    rec = E2.record2(R, c0, SIG, y, s, log=log)
    r = HE.evaluate(R, c0, y, s, want_gw=True)
    par = E4.run_parity(R, {}, c0, r, log, 'ref', sign=1.0)
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], SIG)
    d = rec.get('dk1') or {}; h = rec.get('hess') or {}; mj = rec.get('majorana') or {}; b = rec.get('base') or {}
    mt = b.get('match') or {}; gw = b.get('GW') or {}
    return dict(Mh=rec.get('Mh'), Mh_dK1=rec.get('Mh_dK1'), k=rec.get('MWR_over_mR'), conv=rec.get('conv'),
                iv=(rec.get('iv_full') or {}).get('CW'), tb=float(lf['tb']), Enorm=float(lf['Enorm']),
                E=np.real(np.asarray(r['E'])).tolist(), hess_low=h.get('lowest_nonzero'), M_i=mj.get('M'),
                dK1=d.get('dK1'), dK1_over_K=d.get('dK1_over_K'), lam_dK1=d.get('lam_dK1'),
                lam_mR=mt.get('lam_mR'), K=mt.get('K'), Lam_h=mt.get('Lam_h'), B=gw.get('B'), v=gw.get('v'),
                mu_e=gw.get('mu_e'), long_lived=d.get('long_lived'), LN_poison=HE.LN,
                flags=dict(F=bool(rec.get('N3_selfcons')), N1=bool(rec.get('N1')), N2_hess=bool(rec.get('N2_hess')),
                           N3=bool(rec.get('N3')), N4=bool(rec.get('N4')), parity_ok=bool(par['ok'])))


def solve(tag, lN):
    HE.LN = 777.0
    spec = (lN, 0.3 * lN, 0.9 * lN); d = direction(); t0 = time.time(); set_k1()
    f = OUT / f'REFAAR_solve_{tag}.json'
    out = dict(tag=tag, spec=spec)
    chk = json.loads((SRCDIR['STL'] / f'STL_{tag}.json').read_text(encoding='utf-8'))
    cb = chk['boundary']; out['check'] = dict(a=cb['a'], y=cb['y'], s=cb['s'], Mh_dK1=chk['Mh_dK1'], k=chk['k'])

    def res3(x):
        e = ev(spec, x[0], x[1], x[2], d)
        if e is None:
            return np.array([1e3] * 3)
        return np.array([e['f'][0], e['f'][1] * 50.0, e['f'][2]])
    out['lm'] = []
    for x0 in ((0.80 * A_K1, Y_K1 + 0.04, 1.3 * S_K1), (1.25 * A_K1, Y_K1 - 0.04, 0.7 * S_K1)):
        n0 = NEV[0]
        sol = root(res3, np.array(x0), method='lm', options=dict(xtol=1e-14, ftol=1e-14, eps=1e-7))
        fr = res3(sol.x)
        row = dict(start=list(x0), x=[float(q) for q in sol.x], resid=float(np.abs(fr).max()), nev=NEV[0] - n0,
                   dev_from_check=[float(sol.x[0] - cb['a']), float(sol.x[1] - cb['y']), float(sol.x[2] - cb['s'])])
        out['lm'].append(row)
        log(f"{tag}: lm from {x0}: x {sol.x.tolist()} resid {row['resid']:.1e} dev from the check "
            f"{np.abs(row['dev_from_check']).max():.2e} [{time.time() - t0:.0f} s, {NEV[0]} ev]")
        f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    # nested: RG(a) with my fixed point in (y, s); scan then brentq on every sign change
    grid = [0.6, 0.75, 0.9, 1.0, 1.1, 1.3, 1.6]
    scan = []; ys = (Y_K1, S_K1)
    for g in grid:
        fp = own_fp(spec, g * A_K1, d, *ys)
        if fp is None:
            fp = own_fp(spec, g * A_K1, d, Y_K1, S_K1, damp=0.5)
        if fp is None:
            scan.append(dict(g=g, fail=True)); log(f'{tag}: scan a = {g} a_K1: fixed point FAILED'); continue
        ys = (fp['y'], fp['s'])
        scan.append(dict(g=g, a=g * A_K1, y=fp['y'], s=fp['s'], RG=fp['RG'], tb=fp['tb']))
        log(f"{tag}: scan a = {g:.2f} a_K1: y {fp['y']:.8f} s {fp['s']:.8f} RG {fp['RG']:+.5e} tb {fp['tb']:.4f} "
            f"[{time.time() - t0:.0f} s, {NEV[0]} ev]")
    out['scan'] = scan
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    ok = [q for q in scan if not q.get('fail')]
    roots = []
    for lo, hi in zip(ok[:-1], ok[1:]):
        if lo['RG'] * hi['RG'] < 0:
            st_ = [(lo['y'], lo['s'])]; last = {}

            def g(a):
                fp = own_fp(spec, a, d, *st_[0])
                assert fp is not None
                st_[0] = (fp['y'], fp['s']); last['fp'] = fp
                return fp['RG']
            ar = brentq(g, lo['a'], hi['a'], xtol=1e-13, rtol=1e-14)
            fp = own_fp(spec, ar, d, *st_[0])
            roots.append(dict(a=float(ar), y=fp['y'], s=fp['s'], RG=fp['RG'], bracket=[lo['g'], hi['g']],
                              dev_from_check=[float(ar - cb['a']), float(fp['y'] - cb['y']),
                                              float(fp['s'] - cb['s'])],
                              E=fp['E'].tolist(), tb=fp['tb']))
            log(f"{tag}: nested ROOT in a/a_K1 [{lo['g']}, {hi['g']}]: a {ar:.12f} y {fp['y']:.12f} "
                f"s {fp['s']:.12f} RG "
                f"{fp['RG']:+.1e} dev from the check {np.abs(roots[-1]['dev_from_check']).max():.2e}")
    out['roots_nested'] = roots; out['n_sign_changes'] = len(roots)
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    x = out['lm'][0]['x'] if out['lm'][0]['resid'] < 1e-9 else [roots[0]['a'], roots[0]['y'], roots[0]['s']]
    out['record_at'] = x
    out['record'] = record(spec, x[0] * d, x[1], x[2])
    q = out['record']
    out['dMh_dK1'] = q['Mh_dK1'] - chk['Mh_dK1']; out['dk'] = q['k'] - chk['k']
    log(f"=== {tag}: {spec}: a {x[0]:.10f} y {x[1]:.10f} s {x[2]:.10f} M_h(dK1) {q['Mh_dK1']} (check "
        f"{chk['Mh_dK1']}; diff {out['dMh_dK1']:+.2e}) M_h {q['Mh']} k {q['k']} (diff {out['dk']:+.2e}) "
        f"tb {q['tb']:.5f} "
        f"dK1/K {q['dK1_over_K']} {q['conv']} flags {q['flags']}")
    out['sec'] = round(time.time() - t0, 1); out['nev'] = NEV[0]
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    EN.restore_setting()


def load_point(kind, name):
    """(spec, a, y, s, charged direction, sign, the check's own numbers) from a stored file, read as data."""
    d = json.loads((SRCDIR[kind] / name).read_text(encoding='utf-8'))
    b = d['boundary']
    if kind == 'IC':
        src = {j: float(x) for j, x in zip(SUB, b['bhat_src4'])}
        sign = float(b['sign'])
        return (1.0, 0.3, 0.9), b['a'], b['y'], b['s'], direction(src, 1.0, sign), sign, src, 1.0, d
    sp = d['spec']
    t = float(b.get('t84', 1.0))
    return (sp['lA'], sp['pF'], sp['pS']), b['a'], b['y'], b['s'], direction(None, t, 1.0), 1.0, SRC_K1, t, d


def margin(tag, kind, name, x_min=None):
    spec, a, y, s, dvec, sign, src, t84, d = load_point(kind, name); set_k1(); t0 = time.time()
    fb = dict(E4._base_of(FB)); fb['p'] = dict(pF=spec[1], q=spec[2] / spec[1], sAF=1.0, sAS=1.0, sFS=1.0)
    bh = np.zeros(HE.KTOT - NN)
    for j in SUB:
        bh[j - NN] = src[j]
    fb.update(bhat_src=bh.tolist(), t84=float(t84), sign=float(sign), completed=True, a=float(a), y=float(y),
              s=float(s), retuned=[])
    HE.LN = float(spec[0])
    dc = float(np.abs(E4.c0_of(R, fb) - c0_own(spec, a * dvec)).max())
    log(f'{tag}: engine boundary minus mine: {dc:.2e}')
    assert dc < 1e-13
    out = dict(tag=tag, src=name, spec=spec, a=a, y=y, s=s, t84=t84, sign=sign, dc0=dc)
    try:
        m = E4.margin3(R, fb, SIG, log, v47=(), do_scale=True)
        out['V'] = {k: (v.get('Mh'), v.get('usable')) for k, v in m['V'].items()}
        out['scale'] = [dict(x=q['x'], Mh_B_mu=q['Mh_B_mu'], Mh_B_held=q['Mh_B_held'], B_mu=q['B_mu'], dK1=q['dK1'],
                             K=q['K'], Lh=q['Lh'], Mh_noK1=q['Mh_noK1']) for q in m['scale']]
        out['k'] = m['k']; out['conv'] = m['conv']
        log(f"=== {tag}: " + ' '.join(f"{k} {v.get('Mh')}" + ('' if v.get('usable', True) else '(unusable)')
                                   for k, v in m['V'].items()))
        log("    scale B(mu'): " + ' '.join(f"{q['x']:.2f}:{q['Mh_B_mu']:.4f}" for q in m['scale']))
        log('    scale B held: ' + ' '.join(f"{q['x']:.2f}:{q['Mh_B_held']:.4f}" for q in m['scale']))
        C4.dump(OUT / f'REFAAR_margin_{tag}.json', out)
        if x_min is not None:
            # numerical sensitivity of the 0.5 m_R entry: the downward run redone with another lower end and
            # tighter tolerances (my own integration, not ref_lib.run_below), and x just beside 0.5
            from scipy.integrate import solve_ivp
            st = HE.ST; hs = R.hs
            c0 = E4.c0_of(R, fb); r = HE.evaluate(R, c0, y, s, want_gw=True)
            g_m, fam_m = hs.unpack(r['su'].sol(math.log(st.mend)))
            su = hs.run_up(st.fm, st.pat, fam_m[2]['y'], fam_m[2]['s'], x_min * st.mend, g0=st.g0, mR=st.mend)
            rows = []
            for rtol, atol, meth in ((1e-9, 1e-13, 'RK45'), (1e-11, 1e-14, 'DOP853'), (1e-12, 1e-15, 'LSODA')):
                sc = solve_ivp(lambda t, c: hs.FB.beta(c, su.sol(t)), (math.log(st.mend), math.log(x_min * st.mend)),
                               np.asarray(r['c_m'], float), method=meth, rtol=rtol, atol=atol, dense_output=True)
                for x in (0.5, 0.505, 0.51):
                    o = RF.own_matching(R, r, t=math.log(x * MR), below=(su, sc), modes=('proj',))
                    pl = o['plane']; e = o['modes']['proj']
                    ab = RF.own_AB(R, o['_c'], o['_g'], o['_fam'])
                    lam_B = (4 * (pl['Lh'] - (pl['K'] + e['dK1']) ** 2 / (4 * ab['B'])) + o['tree']['dl']
                             + e['dl_1loop'])
                    mh = RF.mh_of(lam_B, o['mu'])[0]
                    rows.append(dict(method=meth, rtol=rtol, x_min=x_min, x=x, Mh_B_mu=mh, B_mu=float(ab['B']),
                                     dl_1loop=e['dl_1loop'], dl_1loop_spread=e.get('dl_1loop_spread'),
                                     dK1_spread=e.get('dK1_spread')))
                    log(f"    sensitivity {meth} rtol {rtol:g} x_min {x_min}: x {x}: M_h {mh:.6f} (spreads "
                        f"{e.get('dl_1loop_spread')}, {e.get('dK1_spread')})")
            out['sensitivity'] = rows
    finally:
        HE.LN = 1.0
    out['sec'] = round(time.time() - t0, 1)
    C4.dump(OUT / f'REFAAR_margin_{tag}.json', out)
    EN.restore_setting()


MODES = ('full', 'RL', 'PS', 'kickS5', 'RLP', 'kickP8', 'S', 'RLS', 'kickS5m', 'P', 'RLPS', 'kickL6', 'RS', 'LP',
         'kickP8m', 'full', 'RP', 'LS', 'kickS12', 'RL2')


def order(tag, kind, name, seed, max_sec, min_starts, where):
    HE.LN = 777.0
    spec, a, y, s, dvec, sign, src, t84, d = load_point(kind, name); st = set_k1(); t0 = time.time()
    r = HE.evaluate(R, c0_own(spec, a * dvec), y, s, want_gw=True)
    S = R.S; C = S.C; n = S.nD5; nL = S.sp['D5_L']
    info0 = dict(conv=r['gw']['conv'], mu_e_over_mR=float(r['gw']['mu_e'] / st.mend),
                 lam_D5_at_mR=float(np.asarray(r['c_m']) @ S.vD5))
    if where == 'gw':
        ce = np.asarray(r['gw']['c_e'])
    else:
        below = RF.run_below(R, r, x_min=0.45)
        fD = lambda tt: float(below[1].sol(tt) @ S.vD5)
        ts = np.linspace(math.log(st.mend), math.log(0.45 * st.mend), 80)
        vals = [fD(tt) for tt in ts]; tstar = None
        for k in range(1, len(ts)):
            if vals[k - 1] > 0 >= vals[k]:
                tstar = brentq(fD, ts[k], ts[k - 1], xtol=1e-13); break
        assert tstar is not None, 'no crossing of the D5 quartic above 0.45 m_R'
        ce = np.asarray(below[1].sol(tstar))
        info0.update(mu_star_over_mR=float(math.exp(tstar) / st.mend))
    fv = gr.FastVS(S, ce)
    blk = {nm: np.arange(C.off[nm], C.off[nm] + 2 * C.nc[nm]) for nm in ('R', 'L', 'P', 'S')}
    vD5 = float(fv.val_grad(n[None, :])[0][0]); vL = float(fv.val_grad(nL[None, :])[0][0])
    log(f'{tag}: {where}: {info0}; V(D5) {vD5:+.6e} V(mirror) {vL:+.6e} [{time.time() - t0:.0f} s]')
    rng = np.random.default_rng(seed); rows = []; j = 0
    fn = OUT / f'REFAAR_order_{tag}.json'

    def start(mode):
        x = np.zeros(C.n)
        if mode == 'full':
            x = rng.normal(size=C.n)
        elif mode.startswith('kick'):                    # kickS5 = D5 + 0.5 random Sigma; ...m: from the mirror
            b = mode[4]; w = float(mode[5:].rstrip('m')) / 10.0
            base = nL if mode.endswith('m') else n
            k = np.zeros(C.n); k[blk[b]] = rng.normal(size=len(blk[b])); x = base + w * k / np.linalg.norm(k)
        elif mode == 'RL2':                              # unequal random triplets plus a small random doublet part
            for b, w in (('R', 1.0), ('L', 0.45), ('P', 0.25), ('S', 0.25)):
                k = rng.normal(size=len(blk[b])); x[blk[b]] = w * k / np.linalg.norm(k)
        else:                                            # block letters, random weights in (0.4, 1), random in each
            for b in mode:
                k = rng.normal(size=len(blk[b])); x[blk[b]] = rng.uniform(0.4, 1.0) * k / np.linalg.norm(k)
        return x / np.linalg.norm(x)
    while time.time() - t0 < max_sec or len(rows) < min_starts:
        mode = MODES[j % len(MODES)]; x0 = start(mode); t1 = time.time()
        v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=1e-14)[0]
        info = gr.orbit_info_S(S, x); d5 = bool(gr.is_D5_S(info)); first = None
        if not d5 and abs(float(v) - vD5) < 1e-8:
            first = float(v)
            v, x = gr.sphere_min_lbfgs(fv, np.array([x]), gtol=1e-14, ftol=1e-22)[0]
            info = gr.orbit_info_S(S, x); d5 = bool(gr.is_D5_S(info))
        rows.append(dict(j=j, mode=mode, value=float(v), isD5=d5, normR=info['normR'], normL=info['normL'],
                         normP=info['normP'], normS=info['normS'], stab=info['stab'], first_stop=first,
                         v_start=float(fv.val_grad(x0[None, :])[0][0]), sec=round(time.time() - t1, 1)))
        q = rows[-1]
        log(f"  [{j}] {mode:8s} V {v:+.6e} (V - V_D5 {v - vD5:+.3e}) D5 {q['isD5']} |R| {q['normR']:.4f} |L| "
            f"{q['normL']:.4f} |P| {q['normP']:.4f} |S| {q['normS']:.4f} stab {q['stab']} [{q['sec']:.0f} s]")
        fn.write_text(json.dumps(dict(tag=tag, src=name, where=where, seed=seed, info=info0, V_D5=vD5, V_D5L=vL,
                                      rows=rows, sec=round(time.time() - t0, 1)), indent=1), encoding='utf-8')
        j += 1
        if len(rows) >= min_starts and time.time() - t0 >= max_sec:
            break
        if time.time() - t0 > 3.0 * max_sec:
            break
    nd = [z['value'] for z in rows if not z['isD5']]
    log(f"=== {tag} ({where}): {len(rows)} starts; V_D5 {vD5:+.6e}; lowest {min(z['value'] for z in rows):+.6e}; "
        f"below V_D5 - 1e-9: {sum(z['value'] < vD5 - 1e-9 for z in rows)}; D5 ends {sum(z['isD5'] for z in rows)}; "
        f"lowest non-D5 {min(nd) if nd else None} (gap {(min(nd) - vD5) if nd else None}) [{time.time() - t0:.0f} s]")
    EN.restore_setting()


def signflip(tag):
    """D2 on Audit AA's own statement: K1's four source couplings held as numbers (the PQ direction at Lambda_b),
    the partners completed with the OPPOSITE sign, (a, y, s) re-solved (lm from three starts), then the record.
    Check IC's O1 instead takes the rule's opposite-sign direction (b84/b86 lower by 50 %)."""
    HE.LN = 777.0
    spec = (1.0, 0.3, 0.9); d = direction(None, 1.0, -1.0); t0 = time.time(); set_k1()
    f = OUT / f'REFAAR_sign_{tag}.json'
    out = dict(tag=tag, spec=spec, sign=-1.0, src=SRC_K1)

    def res3(x):
        e = ev(spec, x[0], x[1], x[2], d)
        if e is None:
            return np.array([1e3] * 3)
        return np.array([e['f'][0], e['f'][1] * 50.0, e['f'][2]])
    out['lm'] = []
    for x0 in ((A_K1, Y_K1, S_K1), (1.7 * A_K1, Y_K1, S_K1), (0.6 * A_K1, Y_K1, S_K1)):
        sol = root(res3, np.array(x0), method='lm', options=dict(xtol=1e-14, ftol=1e-14, eps=1e-7))
        fr = res3(sol.x); e = ev(spec, sol.x[0], sol.x[1], sol.x[2], d)
        row = dict(start=list(x0), x=[float(q) for q in sol.x], resid=float(np.abs(fr).max()),
                   E=(None if e is None else e['E'].tolist()), tb=(None if e is None else e['tb']))
        out['lm'].append(row)
        log(f"{tag}: lm from {x0}: x {sol.x.tolist()} resid {row['resid']:.1e} E_ud "
            f"{None if e is None else e['E'][0, 1]} E_00 {None if e is None else e['E'][0, 0]} tb {row['tb']} "
            f"[{time.time() - t0:.0f} s]")
        f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    good = [q for q in out['lm'] if q['resid'] < 1e-9]
    seen = []
    for q in good:
        if any(abs(q['x'][0] - z['x'][0]) < 1e-7 for z in seen):
            continue
        seen.append(q)
        c0 = c0_own(spec, q['x'][0] * d)
        rec = E2.record2(R, c0, SIG, q['x'][1], q['x'][2], log=log)
        dk = rec.get('dk1') or {}
        q['record'] = dict(Mh=rec.get('Mh'), Mh_dK1=rec.get('Mh_dK1'), k=rec.get('MWR_over_mR'), conv=rec.get('conv'),
                           adm=rec.get('adm'), gw_ok=rec.get('gw_ok'), dK1_over_K=dk.get('dK1_over_K'),
                           flags=dict(F=bool(rec.get('N3_selfcons')), N1=bool(rec.get('N1')),
                                      N2_hess=bool(rec.get('N2_hess')), N3=bool(rec.get('N3')),
                                      N4=bool(rec.get('N4'))))
        log(f"=== {tag}: opposite sign on K1's direction: a {q['x'][0]:.8f} y {q['x'][1]:.8f} s {q['x'][2]:.8f} -> "
            f"{q['record']}")
        f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    out['sec'] = round(time.time() - t0, 1)
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    EN.restore_setting()


if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'sign':
        signflip(sys.argv[2])
    elif m == 'solve':
        solve(sys.argv[2], float(sys.argv[3]))
    elif m == 'margin':
        margin(sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5]) if len(sys.argv) > 5 else None)
    elif m == 'order':
        order(sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7]),
              sys.argv[8])
