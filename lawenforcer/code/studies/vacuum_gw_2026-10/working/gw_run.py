"""Gildener-Weinberg end-to-end test (GW_FROZEN.txt): driver.

Usage: python gw_run.py <run_id> [phase ...]
  phases, in order: K (K1-K6, K8), T1 (grid, bisection, K7), Q4, T2 (grid, bisection), Q5, LABELS; default: all.
  Writes gw_run<id>.json; a present file is resumed (completed tasks are kept). stdout is captured by the caller to
  gw_run<id>_output.txt.
"""
import os
import sys
os.environ.setdefault('OPENBLAS_NUM_THREADS', '12')
os.environ.setdefault('OMP_NUM_THREADS', os.environ['OPENBLAS_NUM_THREADS'])
import json  # noqa: E402
import time  # noqa: E402
import pathlib  # noqa: E402
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
import gw_common as GC  # noqa: E402
import e2e_common as EC  # noqa: E402
from ro_common import PI16  # noqa: E402

RUN = sys.argv[1] if len(sys.argv) > 1 else 'dev'
PHASES = sys.argv[2:] or ['K', 'T1', 'Q4', 'T2', 'Q5', 'LABELS']
JS = HERE/f'gw_run{RUN}.json'
T0 = time.time()
OUT = json.loads(JS.read_text(encoding='utf-8')) if JS.exists() else {}
OUT.setdefault('checks', {})
OUT.setdefault('T1', {})
OUT.setdefault('Q4', {})
OUT.setdefault('T2', {})
OUT['protocol_sha256'] = GC.SHA


def dump():
    JS.write_text(json.dumps(GC.jsonable(OUT), indent=1), encoding='utf-8')


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def check(name, ok, detail=''):
    OUT['checks'][name] = dict(ok=bool(ok), detail=str(detail))
    print(('[PASS] ' if ok else '[FAIL] ') + name + ' | ' + str(detail), flush=True)
    dump()
    return bool(ok)


def stop_if_failed():
    bad = [k for k, v in OUT['checks'].items() if not v['ok']]
    if bad:
        OUT['verdict'] = 'VALIDATION-FAILED'
        dump()
        log(f'VALIDATION-FAILED: {bad}; stopping')
        sys.exit(2)


def key(k):
    return f'{k:.6f}'


# ---------------------------------------------------------------- K
def phase_K():
    log(f"=== K: validation (OPENBLAS threads {os.environ.get('OPENBLAS_NUM_THREADS')}; numpy {np.__version__} from "
        f"{np.__file__}; protocol sha256 {GC.SHA}) ===")
    E = GC.setup_engine()
    log(f"engine built; Yukawa conjugation choice {E['choice']}")
    rng = np.random.default_rng(7)
    # K1
    errs = {}
    for k in (0.98, 1.07, 1.14):
        L = GC.Hblock(E['lam_spec'] + k*E['lam_X'])
        e = []
        for _ in range(5):
            q = rng.normal(size=72)*0.1
            a = GC.quartic(q, L)[0]
            b = EC.V_tree(q, 0.0, k)
            e.append(abs(a - b)/abs(b))
        errs[k] = max(e)
        del L
    check('K1 lam0(kappa) H block = V_tree(m0^2 = 0) at 5 random q, kappa 0.98, 1.07, 1.14', max(errs.values()) < 1e-10,
          f'max rel {max(errs.values()):.2e}')
    # K2 (and the T1 tensors)
    k2 = GC.build_T1(E, log)
    check('K2 beta quadratic in kappa (direct beta at 0.5 vs P + 0.5 Q + 0.25 R)', k2 < 1e-10, f'max rel {k2:.2e}')
    # K3
    M = GC.load_T1()
    k = 1.07
    L3 = M['LS'] + k*M['LX'] + GC.T_R*(M['P'] + k*M['Q'] + k*k*M['R'])/PI16
    v3 = 4*GC.R_of(GC.QD5, L3)
    ref3 = 0.021958906536294443
    check('K3 T1 at kappa 1.07, t = ln(M_N/Lambda): 4 R(QD5) = A4 Q_D5 0.021958906536294443', abs(v3 - ref3)/ref3 < 1e-8,
          f'{v3!r} (rel {abs(v3 - ref3)/ref3:.1e})')
    # K4
    fl = GC.Flow(E, 1.07)
    for _ in range(4):
        fl.step(GC.T_R/4)
    LH4 = GC.Hblock(fl.lam)
    C4 = EC.unitT(sum(np.outer(EC._e(2*c), EC._e(2*c)) for c in range(4)))
    qC4 = EC.q_of_H(C4)
    got = dict(Q_D5=GC.quartic(GC.QD5, LH4)[0], Q_C4=GC.quartic(qC4, LH4)[0], g0=fl.g[0], g1=fl.g[1], g2=fl.g[2],
               yM=GC.yM_of(fl.Y))
    ref = dict(Q_D5=0.03945475431209107, Q_C4=0.17539651311198476, g0=0.5490903632409262, g1=0.5407112187553652,
               g2=0.5285376158756918, yM=1.3996589550296121)
    rel = {n: abs(got[n] - ref[n])/abs(ref[n]) for n in ref}
    check('K4 T2: 4 RK4 steps to ln(M_N/Lambda) at kappa 1.07 reproduce r7 (Q_D5, Q_C4, g, yM)', max(rel.values()) < 1e-8,
          f"got {got}; max rel {max(rel.values()):.1e}")
    pot2 = GC.PotT2(LH4, GC.Pblock(fl.lam), GC.T_R, fl.g, GC.yM_of(fl.Y))
    del fl
    # K5
    L0 = GC.Hblock(E['lam_spec'] + 1.07*E['lam_X'])
    LP0 = GC.Pblock(E['lam_spec'] + 1.07*E['lam_X'])
    mu2 = 0.02
    e5 = {}
    for _ in range(5):
        q = rng.normal(size=72)*0.1
        pairs = {
            'hloop': (GC.hloop(q, L0, mu2), EC.hloop_part(q, 0.0, 1.07, mu2)),
            'vec': (GC.vec_piece(q, mu2, E['g0'][0], E['g0'][2]), EC.vec_part(q, mu2)),
            'ferm': (GC.ferm_piece(q, mu2, GC.yM_of(E['Y0'])), EC.ferm_part(q, mu2)),
            'phi': (GC.phi_piece(q, mu2, LP0), EC.phi_part(q, mu2, 0.0)),
        }
        for n, (a, b) in pairs.items():
            ev = abs(a[0] - b[0])/max(abs(b[0]), 1e-300)
            eg = float(np.max(np.abs(a[1] - b[1]))/max(np.max(np.abs(b[1])), 1e-300))
            e5[n] = max(e5.get(n, 0.0), ev, eg)
    check('K5 T1/T2 loop pieces at t = 0 = e2e_common pieces (values and gradients, 5 random q)', max(e5.values()) < 1e-10,
          f'max rel by piece {dict((k_, f"{v:.1e}") for k_, v in e5.items())}')
    # K6
    pot1 = GC.PotT1(L3, GC.T_R)
    pts = [rng.normal(size=72)*0.1 for _ in range(3)]
    qw = rng.normal(size=72)
    qw = qw*(1.05/(EC.YM*np.max(np.linalg.svd(EC.H_of(qw), compute_uv=False))))
    pts.append(qw)
    e6 = {}
    for name, f in (('T1', pot1), ('T2', pot2), ('R', lambda q: GC.R_and_grad(q, L3))):
        worst = 0.0
        for q in pts:
            g = f(q)[1]
            for _ in range(6):
                d = rng.normal(size=72)
                d /= np.linalg.norm(d)
                hh = 1e-6*np.linalg.norm(q)
                fd = (f(q + hh*d)[0] - f(q - hh*d)[0])/(2*hh)
                an = float(g @ d)
                worst = max(worst, abs(fd - an)/max(abs(an), abs(fd), 1e-300))
        e6[name] = worst
    check('K6 analytic gradients (T1, T2, R) = central differences, 4 points (one beyond the wall) x 6 directions',
          max(e6.values()) < 1e-6, f'max rel {dict((k_, f"{v:.1e}") for k_, v in e6.items())}')
    del pot1, pot2, L3, LH4
    # K8
    r107 = GC.R_of(GC.QD5, L0)
    s107, _ = GC.sphere_min(L0, abs(r107))
    pred107 = (1 - 7*1.07/8)/(4*EC.B)
    dE = abs(GC.R_of(GC.QE, L0) - r107)
    L98 = GC.Hblock(E['lam_spec'] + 0.98*E['lam_X'])
    s98, _ = GC.sphere_min(L98, abs(GC.R_of(GC.QD5, L98)))
    pred98 = 1/(32*EC.B)
    cm, wm = s98['cls']['colour_marg'], s98['cls']['weak_marg']
    ok8 = (abs(s107['Rmin'] - pred107)/pred107 < 1e-8 and s107['cls']['rank_one'] and dE < 1e-12
           and abs(s98['Rmin'] - pred98)/pred98 < 1e-8 and max(abs(x - 0.25) for x in cm) < 1e-6
           and max(abs(x - 0.5) for x in wm) < 1e-6)
    check('K8 sphere multi-start at t = 0 finds the tree minimum (1.07: rank one, degenerate; 0.98: spread)', ok8,
          f"1.07: Rmin {s107['Rmin']:.12e} vs {pred107:.12e}, rank one {s107['cls']['rank_one']}, |R(E)-R(D5)| {dE:.1e}; "
          f"0.98: Rmin {s98['Rmin']:.12e} vs {pred98:.12e}, colour {cm}, weak {wm}")
    # timing of one T1 evaluation (reported)
    q = rng.normal(size=72)*0.05
    p = GC.PotT1(L0, -2.0)
    t1 = time.time()
    for _ in range(20):
        p(q)
    OUT['timing_T1_eval_s'] = (time.time() - t1)/20
    log(f"one T1 V_eff evaluation: {OUT['timing_T1_eval_s']*1e3:.1f} ms")
    dump()
    stop_if_failed()


# ---------------------------------------------------------------- pools and bisection
def run_pool(fn, args, workers, threads, store, label):
    from concurrent.futures import ProcessPoolExecutor
    os.environ['OPENBLAS_NUM_THREADS'] = str(threads)
    os.environ['OMP_NUM_THREADS'] = str(threads)
    todo = [a for a in args if key(a[0]) not in store]
    if not todo:
        return
    log(f'{label}: {len(todo)} tasks on {workers} workers x {threads} threads')
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(fn, *a): a for a in todo}
        from concurrent.futures import as_completed
        for f in as_completed(futs):
            r = f.result()
            store[key(r['kappa'])] = r
            dump()
            log(f'{label} ' + summary(r))


def summary(r):
    s = f"k={r['kappa']:.5f}: {r.get('reason')}"
    if 't_D5' in r:
        s += f" t_D5={r['t_D5']:+.5f} (mu*/mu0 {r['mu_star']:.4e})"
    f = r.get('first')
    if f:
        s += f" | first: Rmin {f['Rmin']:+.3e} [{f['start']}] R_E-R_D5 {f['R_E'] - f['R_D5']:+.3e}"
    if r.get('other_cls'):
        c = r['other_cls']
        s += f" | other: rank1 {c['rank_one']} sigma {c['sigma_ratios'][:4]} colour {c['colour_marg']} weak {c['weak_marg']}"
    rg = r.get('radial')
    if rg and rg.get('rho') is not None:
        s += f" | rho* {rg['rho']:.5e} V {rg['V']:+.4e} d2 {rg['d2']:+.3e} interior {rg['interior']}"
        if r.get('M_N_GeV'):
            s += f" M_N {r['M_N_GeV']:.4e} GeV"
    a = r.get('arena')
    if a:
        bn = a['best_nonD5']
        s += f" | arena {a['n_D5']}/{a['n']} on D5, bad {a['n_bad']}"
        if bn:
            s += (f"; best non-D5 {bn['start']} dV/|V| {bn['dV_rel']:+.3e} rank1 {bn['cls']['rank_one']} "
                  f"sigma {bn['cls']['sigma_ratios'][:4]} wall {bn['cls']['wall']}")
    s += f" | {r.get('seconds')} s"
    return s


def bisect_phase(fn, store, tol, workers, threads, label, extra=()):
    for rnd in range(12):
        ks = sorted(float(k) for k in store)
        pend = []
        for a, b in zip(ks[:-1], ks[1:]):
            if store[key(a)]['D7'] != store[key(b)]['D7'] and b - a > tol + 1e-12:
                pend.append(round((a + b)/2, 7))
        if not pend:
            return
        run_pool(fn, [(k,) + tuple(extra) for k in pend], workers, threads, store, f'{label} bisect {rnd + 1}')


def intervals(store):
    ks = sorted(float(k) for k in store)
    out, i = [], 0
    while i < len(ks):
        if store[key(ks[i])]['D7']:
            j = i
            while j + 1 < len(ks) and store[key(ks[j + 1])]['D7']:
                j += 1
            out.append(dict(low=ks[i], high=ks[j], width=ks[j] - ks[i],
                            fails_below=(ks[i - 1] if i > 0 else None), fails_above=(ks[j + 1] if j + 1 < len(ks) else None),
                            reason_below=(store[key(ks[i - 1])]['reason'] if i > 0 else None),
                            reason_above=(store[key(ks[j + 1])]['reason'] if j + 1 < len(ks) else None)))
            i = j + 1
        else:
            i += 1
    return out


# ---------------------------------------------------------------- phases
def phase_T1():
    log('=== T1: one-step treatment ===')
    if not (GC.SCR/'T1_LS.npy').exists():
        log('T1 tensors missing; run phase K first')
        sys.exit(3)
    run_pool(GC.task_T1, [(k, abs(k - GC.KAP_REF) < 1e-12) for k in GC.T1_GRID], 3, 4, OUT['T1'], 'T1')
    bisect_phase(GC.task_T1, OUT['T1'], GC.T1_TOL, 3, 4, 'T1', extra=(False,))
    r = OUT['T1'].get(key(GC.KAP_REF))
    if r and r.get('radial') and r.get('analytic') and r['analytic'].get('rho'):
        a, n = r['analytic']['rho'], r['radial']['rho']
        check('K7 T1 kappa_ref: numerical rho* = analytic GW radius', abs(n - a)/a < 1e-6, f'{n!r} vs {a!r} (rel {abs(n - a)/a:.1e})')
    else:
        check('K7 T1 kappa_ref: numerical rho* = analytic GW radius', False, f'no GW point at kappa_ref ({r and r.get("reason")})')
    stop_if_failed()
    OUT['T1_intervals'] = intervals(OUT['T1'])
    dump()
    log(f"T1 intervals: {OUT['T1_intervals']}")


def phase_Q4():
    log('=== Q4: fixed order with no mass term (reported) ===')
    run_pool(GC.task_Q4, [(k,) for k in GC.T1_GRID], 3, 4, OUT['Q4'], 'Q4')
    OUT['Q4_intervals'] = intervals(OUT['Q4'])
    dump()


def phase_T2():
    log('=== T2: resummed treatment ===')
    run_pool(GC.task_T2, [(k, GC.H_STEP, 16, abs(k - GC.KAP_REF) < 1e-12) for k in GC.T2_GRID], 2, 6, OUT['T2'], 'T2')
    bisect_phase(GC.task_T2, OUT['T2'], GC.T2_TOL, 2, 6, 'T2', extra=(GC.H_STEP, 16, False))
    OUT['T2_intervals'] = intervals(OUT['T2'])
    dump()
    log(f"T2 intervals: {OUT['T2_intervals']}")


def phase_Q5():
    log('=== Q5: diagnostics at kappa_ref (reported) ===')
    os.environ['OPENBLAS_NUM_THREADS'] = '12'
    q5 = OUT.setdefault('Q5', {})
    if 'step_check' not in q5:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=1) as ex:
            r = ex.submit(GC.task_T2_tD5_only, GC.KAP_REF, -0.25).result()
        ref = OUT['T2'].get(key(GC.KAP_REF), {}).get('t_D5')
        q5['step_check'] = dict(h_025=r, t_D5_h05=ref, dt=(None if ref is None or r['t_D5'] is None else r['t_D5'] - ref))
        dump()
    sc = q5['step_check']
    log(f"step check: t_D5(h=-0.25) {sc['h_025']['t_D5']} vs t_D5(h=-0.5) {sc['t_D5_h05']}; dt {sc['dt']}")
    for tr in ('T1', 'T2'):
        pts = sorted((float(k), v['M_N_GeV']) for k, v in OUT[tr].items() if v.get('M_N_GeV'))
        target = EC.MN_GEV
        kx = None
        for (k1, m1), (k2, m2) in zip(pts[:-1], pts[1:]):
            if (m1 - target)*(m2 - target) <= 0 and m1 != m2:
                kx = k1 + (np.log(target) - np.log(m1))*(k2 - k1)/(np.log(m2) - np.log(m1))
                break
        q5[f'kappa_for_M_N_{tr}'] = kx
        log(f'{tr}: kappa at which M_N = 1.479e14 GeV: {kx}')
    dump()


def phase_LABELS():
    log('=== LABELS ===')
    lab = {}
    for tr in ('T1', 'T2'):
        iv = intervals(OUT[tr])
        inside = [x for x in iv if x['low'] - 1e-12 <= GC.KAP_REF <= x['high'] + 1e-12]
        lab[tr] = dict(intervals=iv, kref_inside=bool(inside and inside[0]['width'] >= 0.005),
                       kref_D7=bool(OUT[tr].get(key(GC.KAP_REF), {}).get('D7')))
    n_in = sum(lab[t]['kref_inside'] for t in ('T1', 'T2'))
    any_iv = any(lab[t]['intervals'] for t in ('T1', 'T2'))
    label = ('INSIDE' if n_in == 2 else 'TREATMENT-DEPENDENT' if n_in == 1 else 'OUTSIDE' if any_iv else 'NO-BAND')
    OUT['labels'] = lab
    OUT['verdict'] = label
    dump()
    log(f'VERDICT (frozen rule): {label}; T1 {lab["T1"]}; T2 {lab["T2"]}')


if __name__ == '__main__':
    log(f'gw_run {RUN}: phases {PHASES}')
    for ph in PHASES:
        {'K': phase_K, 'T1': phase_T1, 'Q4': phase_Q4, 'T2': phase_T2, 'Q5': phase_Q5, 'LABELS': phase_LABELS}[ph]()
    log('done')
