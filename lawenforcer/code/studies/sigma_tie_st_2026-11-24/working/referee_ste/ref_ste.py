"""Referee of Check ST-E: independent recomputation (post hoc; outside the frozen protocol).
Does NOT import ste_run.py. The boundary is assembled from glhr_lib's R.c0 with (lA, pF, pS) as numbers and my own
tied completion; glhe_lib.LN is poisoned (777) in every mode except 'margin' (which calls the engine's margin3 and
therefore needs the engine's own boundary route; there c0 is asserted equal to mine).

Usage (py -3.11 ref_ste.py <mode> ...):
  solve <tag> <lA> <pF> <pS> [dial]   (a, y, s, t) with the fit closed and E_ud(m_R) = K1's, three ways:
                                      (1) nested: my Newton on (a, y, s) at fixed t, a scan of g(t) = E_ud - target
                                          over t in [0.5, 2] and brentq on every sign change;
                                      (2) MINPACK lm (not hybr) on the four equations from two displaced starts;
                                      (3) the inner fit from other amplitudes / Yukawas at the root t (other fit roots);
                                      then the record (gljn2_eng.record2 + the parity control). dial = 84 (default), 85,
                                      86 or 93: the source entry (with its partners) that carries the factor t.
  margin <tag> <src json> [V..]       gljn4_eng.margin3 (scale row, V0-V3, and the listed V4..V7) at the solved point
  order <tag> <src json> <seed> <max_sec> <where> <mode> [...]  my ORDER starts; where = 'gw' (the record's c_e) or
                                      'below' (EXT points: the scale below m_R where the D5 quartic crosses zero on the
                                      engine's one-loop running continued downwards, ref_lib.run_below)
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
STOUT = HERE.parent / 'out'


def log(*a):
    print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True)


K1 = json.loads((J4 / 'gljn4' / 'out' / 'S2_c1_it1.json').read_text(encoding='utf-8'))
FB = K1['final_boundary']; F_IN = [float(x) for x in K1['f_in']]
AJ = json.load(open(GLMF / 'glhe' / 'out' / 'A.json')); SIG = int(AJ['sig'])
A_K1, Y_K1, S_K1 = float(FB['a']), float(FB['y']), float(FB['s'])
E_K1 = np.array(K1['final']['lowE']['E'], float)
TGT = float(E_K1[0, 1])
SUB = (84, 85, 86, 93)
PARTNER = {84: {125: 0.5}, 85: {127: 1.0, 128: -1.0}, 86: {127: 1.0}, 93: {136: 1.0}}   # tied sign +1
SRC = {j: float(FB['bhat_src'][j - NN]) for j in SUB}


def uvec(j):
    u = np.zeros(HE.KTOT - NN); u[j - NN] = 1.0
    for k, w in PARTNER[j].items():
        u[k - NN] += w
    return u


U = {j: uvec(j) for j in SUB}
assert np.abs(sum(SRC[j] * U[j] for j in SUB) - np.array(FB['bhat'], float)).max() < 1e-15


def direction(t, dial=84):
    return sum((t if j == dial else 1.0) * SRC[j] * U[j] for j in SUB)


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


def ev(spec, a, y, s, t, dial=84):
    NEV[0] += 1
    r = HE.evaluate(R, c0_own(spec, a * direction(t, dial)), y, s, want_gw=False)
    if not r['adm']:
        return None
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], SIG)
    E = np.real(np.asarray(r['E']))
    return dict(f=np.array([lf['y'] - y, lf['s'] - s, lf['RG']]), E=E, tb=float(lf['tb']), Enorm=float(lf['Enorm']))


def inner(spec, t, x0, dial=84, tol=1e-12, itmax=30):
    """my Newton on (a, y, s) at fixed t: finite-difference Jacobian, Broyden updates, the Jacobian rebuilt when the
    residual does not fall by 5; steps limited to 20 % of a, 0.1 in y, 0.003 in s. Returns (x, e, ok)."""
    x = np.array(x0, float)
    e = ev(spec, x[0], x[1], x[2], t, dial)
    if e is None:
        return x, None, False
    r = e['f']; J = None
    lim = np.array([0.2 * abs(x[0]), 0.1, 0.003])
    for it in range(itmax):
        if np.abs(r).max() < tol:
            return x, e, True
        if J is None:
            h = np.array([1e-4 * x[0], 1e-5, 1e-6]); J = np.zeros((3, 3))
            for j in range(3):
                xp = x.copy(); xp[j] += h[j]; ep = ev(spec, xp[0], xp[1], xp[2], t, dial)
                if ep is None:
                    return x, e, False
                J[:, j] = (ep['f'] - r) / h[j]
        dx = np.linalg.solve(J, -r)
        dx = dx / max(1.0, float(np.abs(dx / lim).max()))
        lam = 1.0; en = None
        for _ in range(6):
            xn = x + lam * dx; en = ev(spec, xn[0], xn[1], xn[2], t, dial)
            if en is not None:
                break
            lam *= 0.5
        if en is None:
            return x, e, False
        rn = en['f']; s_ = xn - x
        if np.abs(rn).max() > 0.2 * np.abs(r).max():
            Jn = None                                   # rebuild at the new point
        else:
            Jn = J + np.outer((rn - r) - J @ s_, s_) / (s_ @ s_)
        x, r, e, J = xn, rn, en, Jn
    return x, e, bool(np.abs(r).max() < 1e-9)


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
                dK1=d.get('dK1'), dK1_over_K=d.get('dK1_over_K'), dl_cubic=d.get('dl_cubic'), lam_dK1=d.get('lam_dK1'),
                lam_mR=mt.get('lam_mR'), K=mt.get('K'), Lam_h=mt.get('Lam_h'), B=gw.get('B'), v=gw.get('v'),
                A=gw.get('A'), mu_e=gw.get('mu_e'), heavy_min=d.get('heavy_min'),
                long_lived=d.get('long_lived'), setting=rec.get('setting'), LN_poison=HE.LN,
                flags=dict(F=bool(rec.get('N3_selfcons')), N1=bool(rec.get('N1')), N2_hess=bool(rec.get('N2_hess')),
                           N3=bool(rec.get('N3')), N4=bool(rec.get('N4')), parity_ok=bool(par['ok'])))


def solve(tag, lA, pF, pS, dial=84, grid=None, do_record=True, quick=False):
    """quick (added for the dial spot check, after the first three runs): a short grid, no lm, no other inner starts."""
    HE.LN = 777.0
    f = OUT / f'REFSTE_{tag}.json'
    spec = (lA, pF, pS); t0 = time.time(); set_k1()
    out = dict(tag=tag, spec=dict(lA=lA, pF=pF, pS=pS), dial=dial, target=TGT)
    # (1) nested scan
    grid = grid or [1.0, 0.8, 0.65, 0.5, 1.25, 1.5, 1.75, 2.0]
    rows = {}
    x = np.array([A_K1, Y_K1, S_K1]); x1 = None
    for t in grid:
        if t == 1.25 and x1 is not None:
            x = x1.copy()                               # the upward leg restarts from t = 1
        xs, e, ok = inner(spec, t, x, dial)
        if ok:
            rows[t] = dict(t=t, a=float(xs[0]), y=float(xs[1]), s=float(xs[2]), g=float(e['E'][0, 1] - TGT),
                           E=e['E'].tolist(), tb=e['tb'])
            x = xs
            if t == 1.0:
                x1 = xs.copy()
            log(f"{tag}: scan t {t:.3f}: a {xs[0]:.8f} y {xs[1]:.8f} s {xs[2]:.8f} tb {e['tb']:.5f} E_ud - target "
                f"{rows[t]['g']:+.6e} E00 {e['E'][0, 0]:+.4e} [{time.time() - t0:.0f} s, {NEV[0]} ev]")
        else:
            rows[t] = dict(t=t, fail=True)
            log(f'{tag}: scan t {t:.3f}: inner solve FAILED')
    out['scan'] = [rows[t] for t in sorted(rows)]
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    ts = [t for t in sorted(rows) if not rows[t].get('fail')]
    roots = []
    for t_lo, t_hi in zip(ts[:-1], ts[1:]):
        if rows[t_lo]['g'] * rows[t_hi]['g'] < 0:
            cache = {}
            xw = [np.array([rows[t_lo][k] for k in ('a', 'y', 's')])]

            def g(t):
                xs, e, ok = inner(spec, t, xw[0], dial)
                assert ok, 'inner failed inside a bracket'
                xw[0] = xs; cache[t] = (xs, e)
                return float(e['E'][0, 1] - TGT)
            tr = brentq(g, t_lo, t_hi, xtol=1e-13, rtol=1e-14)
            xs, e, ok = inner(spec, tr, xw[0], dial, tol=1e-13)
            roots.append(dict(t=float(tr), a=float(xs[0]), y=float(xs[1]), s=float(xs[2]),
                              resid=[float(q) for q in e['f']] + [float(e['E'][0, 1] - TGT)], E=e['E'].tolist(),
                              tb=e['tb'], Enorm=e['Enorm'], bracket=[t_lo, t_hi]))
            log(f"{tag}: ROOT in [{t_lo}, {t_hi}]: t {tr:.12f} a {xs[0]:.12f} y {xs[1]:.12f} s {xs[2]:.12f} resid "
                f"{np.abs(roots[-1]['resid']).max():.1e} [{time.time() - t0:.0f} s, {NEV[0]} ev]")
    out['roots_nested'] = roots
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    if not roots:
        log(f'{tag}: no sign change of E_ud - target on the grid'); return
    rt = min(roots, key=lambda q: abs(q['t'] - 1.0))
    # (2) MINPACK lm on the four equations from two displaced starts
    def res4(x):
        e = ev(spec, x[0], x[1], x[2], x[3], dial)
        if e is None:
            return np.array([1e3] * 4)
        return np.array([e['f'][0], e['f'][1] * 50.0, e['f'][2], (e['E'][0, 1] - TGT) * 30.0])
    out['lm'] = []
    for x0 in (() if quick else ((0.9 * A_K1, Y_K1 + 0.03, 1.2 * S_K1, 0.6), (1.1 * A_K1, Y_K1 - 0.03, 0.8 * S_K1, 1.9))):
        n0 = NEV[0]
        sol = root(res4, np.array(x0), method='lm', options=dict(xtol=1e-14, ftol=1e-14, eps=1e-7))
        fr = res4(sol.x)
        out['lm'].append(dict(start=list(x0), x=[float(q) for q in sol.x], resid=float(np.abs(fr).max()),
                              nev=NEV[0] - n0, dev_from_nested=[float(sol.x[0] - rt['a']), float(sol.x[1] - rt['y']),
                                                                 float(sol.x[2] - rt['s']), float(sol.x[3] - rt['t'])]))
        log(f"{tag}: lm from {x0}: x {sol.x.tolist()} resid {np.abs(fr).max():.1e} dev from nested "
            f"{np.abs(out['lm'][-1]['dev_from_nested']).max():.1e} [{time.time() - t0:.0f} s, {NEV[0]} ev]")
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    # (3) the inner fit at the root t from other starts: another root of the three fit conditions?
    out['inner_alt'] = []
    for x0 in (() if quick else ((0.6 * rt['a'], rt['y'], rt['s']), (1.5 * rt['a'], rt['y'], rt['s']),
                                 (rt['a'], rt['y'] + 0.08, 0.5 * rt['s']), (rt['a'], rt['y'] - 0.08, 2.0 * rt['s']))):
        xs, e, ok = inner(spec, rt['t'], x0, dial)
        out['inner_alt'].append(dict(start=list(x0), ok=bool(ok), x=[float(q) for q in xs],
                                     dev=[float(xs[0] - rt['a']), float(xs[1] - rt['y']), float(xs[2] - rt['s'])],
                                     g=(None if e is None else float(e['E'][0, 1] - TGT))))
        log(f"{tag}: inner from {x0}: ok {ok} x {xs.tolist()} dev {np.abs(out['inner_alt'][-1]['dev']).max():.1e}")
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    if do_record:
        out['record'] = record(spec, rt['a'] * direction(rt['t'], dial), rt['y'], rt['s'])
        q = out['record']
        log(f"=== {tag}: {spec} dial {dial}: t {rt['t']:.8f} a {rt['a']:.8f} y {rt['y']:.8f} M_h(dK1) {q['Mh_dK1']} "
            f"M_h {q['Mh']} k {q['k']} tb {q['tb']:.4f} dK1/K {q['dK1_over_K']} {q['conv']} flags {q['flags']}")
    out['sec'] = round(time.time() - t0, 1); out['nev'] = NEV[0]
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    EN.restore_setting()


def load_point(name):
    """(spec, a, y, s, t) from one of my REFSTE files (nested root nearest 1) or from the check's STE file (as data)."""
    p = OUT / name
    if p.exists():
        d = json.loads(p.read_text(encoding='utf-8'))
        rt = min(d['roots_nested'], key=lambda q: abs(q['t'] - 1.0))
        return (d['spec']['lA'], d['spec']['pF'], d['spec']['pS']), rt['a'], rt['y'], rt['s'], rt['t']
    d = json.loads((STOUT / name).read_text(encoding='utf-8'))
    b = d['boundary']
    return (d['spec']['lA'], d['spec']['pF'], d['spec']['pS']), b['a'], b['y'], b['s'], b['t84']


def margin(tag, name, vs):
    spec, a, y, s, t = load_point(name); st = set_k1(); t0 = time.time()
    fb = dict(E4._base_of(FB)); fb['p'] = dict(pF=spec[1], q=spec[2] / spec[1], sAF=1.0, sAS=1.0, sFS=1.0)
    fb.update(t84=float(t), sign=1.0, completed=True, a=float(a), y=float(y), s=float(s), retuned=[])
    HE.LN = float(spec[0])
    dc = float(np.abs(E4.c0_of(R, fb) - c0_own(spec, a * direction(t))).max())
    log(f'{tag}: engine boundary minus mine: {dc:.2e}')
    assert dc < 1e-13
    out = dict(tag=tag, src=name, spec=spec, a=a, y=y, s=s, t84=t, dc0=dc)
    try:
        m = E4.margin3(R, fb, SIG, log, v47=tuple(vs), do_scale=True)
    finally:
        HE.LN = 1.0
    out['margin'] = C4.clean(m) if hasattr(C4, 'clean') else m
    out['sec'] = round(time.time() - t0, 1)
    C4.dump(OUT / f'REFMARGIN_{tag}.json', out)
    V = m['V']
    log(f"=== {tag}: " + ' '.join(f"{k} {v.get('Mh')}" + ('' if v.get('usable', True) else '(unusable)')
                               for k, v in V.items()))
    log('    scale B held: ' + ' '.join(f"{q['x']:.2f}:{q['Mh_B_held']:.3f}" for q in m['scale']))
    log('    scale B(mu\'): ' + ' '.join(f"{q['x']:.2f}:{q['Mh_B_mu']:.3f}" for q in m['scale']))
    log('    scale dK1:    ' + ' '.join(f"{q['x']:.2f}:{q['dK1']:+.3e}" for q in m['scale']))
    log('    scale no dK1: ' + ' '.join(f"{q['x']:.2f}:{q['Mh_noK1']:.3f}" for q in m['scale']))
    EN.restore_setting()


def order(tag, name, seed, max_sec, where, modes):
    HE.LN = 777.0
    spec, a, y, s, t = load_point(name); st = set_k1(); t0 = time.time()
    r = HE.evaluate(R, c0_own(spec, a * direction(t)), y, s, want_gw=True)
    S = R.S; C = S.C; n = S.nD5; nL = S.sp['D5_L']
    info0 = dict(conv=r['gw']['conv'], mu_e=float(r['gw']['mu_e']))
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
        info0.update(tstar=float(tstar), mu_star_over_mR=float(math.exp(tstar) / st.mend), lam_D5_at_mR=vals[0])
    fv = gr.FastVS(S, ce)
    blk = {nm: np.arange(C.off[nm], C.off[nm] + 2 * C.nc[nm]) for nm in ('R', 'L', 'P', 'S')}
    vD5 = float(fv.val_grad(n[None, :])[0][0]); vL = float(fv.val_grad(nL[None, :])[0][0])
    log(f'{tag}: {where}: {info0}; V(D5) {vD5:+.4e} V(mirror) {vL:+.4e} [{time.time() - t0:.0f} s]')
    rng = np.random.default_rng(seed); rows = []; j = 0
    fn = OUT / f'REFORDER_{tag}.json'

    def start(mode):
        x = np.zeros(C.n)
        if mode == 'full':
            x = rng.normal(size=C.n)
        elif mode.startswith('kick'):                    # kickS3 = D5 + 0.3 random Sigma; kickP10 = D5 + 1.0 random Phi
            b = mode[4]; w = float(mode[5:].rstrip('m')) / 10.0     # (fixed after run 1: 'kickS3m' crashed here)
            base = nL if mode.endswith('m') else n
            k = np.zeros(C.n); k[blk[b]] = rng.normal(size=len(blk[b])); x = base + w * k / np.linalg.norm(k)
        else:                                            # a string of block letters, equal weights, random in each
            for b in mode:
                k = rng.normal(size=len(blk[b])); x[blk[b]] = k / np.linalg.norm(k)
        return x / np.linalg.norm(x)
    while time.time() - t0 < max_sec:
        mode = modes[j % len(modes)]; x0 = start(mode); t1 = time.time()
        v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=1e-14)[0]
        info = gr.orbit_info_S(S, x)
        rows.append(dict(j=j, mode=mode, value=float(v), isD5=bool(gr.is_D5_S(info)), normR=info['normR'],
                         normL=info['normL'], normP=info['normP'], normS=info['normS'], stab=info['stab'],
                         v_start=float(fv.val_grad(x0[None, :])[0][0]), sec=round(time.time() - t1, 1)))
        q = rows[-1]
        log(f"  [{j}] {mode:7s} V {v:+.6e} (V - V_D5 {v - vD5:+.3e}) D5 {q['isD5']} |R| {q['normR']:.4f} |L| "
            f"{q['normL']:.4f} |P| {q['normP']:.4f} |S| {q['normS']:.4f} stab {q['stab']} [{q['sec']:.0f} s]")
        fn.write_text(json.dumps(dict(tag=tag, src=name, where=where, seed=seed, info=info0, V_D5=vD5, V_D5L=vL,
                                      rows=rows, sec=round(time.time() - t0, 1)), indent=1), encoding='utf-8')
        j += 1
    nd = [z['value'] for z in rows if not z['isD5']]
    log(f"=== {tag} ({where}): {len(rows)} starts; V_D5 {vD5:+.4e}; lowest {min(z['value'] for z in rows):+.4e}; "
        f"below V_D5 - 1e-9: {sum(z['value'] < vD5 - 1e-9 for z in rows)}; D5 ends {sum(z['isD5'] for z in rows)}; "
        f"lowest non-D5 {min(nd) if nd else None} [{time.time() - t0:.0f} s]")
    EN.restore_setting()


if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'solve':
        dial = int(sys.argv[6]) if len(sys.argv) > 6 else 84
        quick = len(sys.argv) > 7 and sys.argv[7] == 'quick'
        solve(sys.argv[2], *(float(q) for q in sys.argv[3:6]), dial=dial, quick=quick,
              grid=([1.0, 1.25, 1.5, 1.75] if quick else None))
    elif m == 'margin':
        margin(sys.argv[2], sys.argv[3], sys.argv[4:])
    elif m == 'order':
        order(sys.argv[2], sys.argv[3], int(sys.argv[4]), float(sys.argv[5]), sys.argv[6], sys.argv[7:])
