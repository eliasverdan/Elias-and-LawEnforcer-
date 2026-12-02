"""Full-density exchange test, steps 2 and 3 (S23_FROZEN.txt): driver.

Usage: python fd23_run.py <run_id> [phase ...]
  phases, in order: K (validation), GRID (the frozen grid), BISECT (transitions of PHI0, FIRSTD5, PHISTABLE and
  TUNEDOK), LABELS; default: all. Writes fd23_run<id>.json; a present file is resumed (completed tasks are kept).
  stdout is captured by the caller to fd23_run<id>_output.txt.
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
import fd23_common as F23  # noqa: E402
import numpy as np  # noqa: E402
FD, BC, GC, EC = F23.FD, F23.BC, F23.GC, F23.EC

RUN = sys.argv[1] if len(sys.argv) > 1 else 'dev'
PHASES = sys.argv[2:] or ['K', 'GRID', 'BISECT', 'LABELS']
JS = HERE/f'fd23_run{RUN}.json'
T0 = time.time()
OUT = json.loads(JS.read_text(encoding='utf-8')) if JS.exists() else {}
OUT.setdefault('checks', {})
OUT.setdefault('T2', {})
OUT['protocol_sha256'] = F23.S23_SHA
OUT['frozen'] = F23.S23_FROZEN
BDRUN = json.loads((BC.HERE/'bd_run1.json').read_text(encoding='utf-8'))
WORKERS, THREADS = 1, 12
FLAGS = ('PHI0', 'FIRSTD5', 'PHISTABLE', 'TUNEDOK')


def dump():
    JS.write_text(json.dumps(F23.jsonable(OUT), indent=1), encoding='utf-8')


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


# ---------------------------------------------------------------- K (validation, S23 K1-K5)
def phase_K():
    log(f"=== K: validation (OPENBLAS threads {os.environ.get('OPENBLAS_NUM_THREADS')}; numpy {np.__version__}; "
        f"protocol sha256 {F23.S23_SHA}; frozen {F23.S23_FROZEN}) ===")
    E = BC.setup()
    Y0, eng, g0 = E['Y0'], E['eng'], E['g0']
    lam_spec = E['lam_spec']
    lam_X_rec = E['lam_X']
    del E
    # K1: the exchange tensor of this module against step 1's construction
    lXF = F23.exchange_tensor(Y0)
    rng = np.random.default_rng(31)
    k1 = 0.0
    for _ in range(10):
        x = rng.normal(size=80)
        k1 = max(k1, abs(FD.V4(lXF, x) - FD.W_F_direct(x, Y0))/abs(FD.W_F_direct(x, Y0)))
    s1 = json.loads((HERE/'fd_step1_run1.json').read_text(encoding='utf-8'))
    px = FD.portal_summary(FD.K_phi(lXF))
    dk = max(abs(px['k_u'] - s1['portal_exchange_per_kappa']['k_u']), abs(px['k_d'] - s1['portal_exchange_per_kappa']['k_d']))
    check('K1 exchange tensor = W_F (10 points) and = step 1 portal', k1 <= 1e-12 and dk <= 1e-12*abs(px['k_u']),
          f'W_F rel {k1:.2e}; portal diff {dk:.2e}')
    # K5: odd-phi blocks of lam_FD(kappa_ref) vanish
    lam = lam_spec + F23.KAP_REF*lXF
    del lXF
    mx = float(np.max(np.abs(lam)))
    o1 = float(np.max(np.abs(lam[:72, :72, :72, 72:])))/mx
    o3 = float(np.max(np.abs(lam[:72, 72:, 72:, 72:])))/mx
    check('K5 odd-phi blocks of lam_FD(kappa_ref) vanish', max(o1, o3) <= 1e-15, f'HHHphi {o1:.1e}, Hphiphiphi {o3:.1e}')
    del lam
    # K2: one RK4 step against bd_common.rk4m_step (record model, kappa_ref, M(0) = P_phi)
    lam0 = lam_spec + F23.KAP_REF*lam_X_rec
    del lam_spec, lam_X_rec
    l1, Y1, g1, m1, od = BC.rk4m_step(eng, lam0, Y0, g0, np.array([0.0, 0.0, 1.0]), F23.H_STEP)
    l2, Y2, g2, M2 = F23.rk4M_step(eng, lam0, Y0, g0, BC.PPHI.copy(), F23.H_STEP)
    same = bool(np.array_equal(l1, l2) and np.array_equal(Y1, Y2) and np.array_equal(g1, g2))
    mb = np.array([np.trace(P @ M2)/np.trace(P) for P in (BC.P10, BC.P6, BC.PPHI)])
    dmb = float(np.max(np.abs(mb - m1))/np.max(np.abs(m1)))
    check('K2 rk4M_step = rk4m_step on (lam, Y, g) bitwise; block projections of M = block masses', same and dmb <= 1e-12,
          f'identical {same}; block rel diff {dmb:.1e}; bd closure {od:.1e}')
    del l1, l2
    # K3, K4: the record model's D5 crossing at kappa_ref and its GW point against the bidoublet test's run 1
    ref = BDRUN['T2'][key(F23.KAP_REF)]['b']
    S = dict(eng=eng, Y0=Y0, g0=g0, lam0=lam0)
    fl = F23.FlowFD(S, M0=BC.PPHI.copy())
    del S
    prev = None
    while True:
        Rd = BC.R80(F23.XD5, BC.Lmat(fl.lam))
        if prev is not None and Rd <= 0:
            st = F23.crossing_D5_fd(eng, prev, fl.t - prev[4], Rd)
            break
        prev = (fl.lam, fl.Y, fl.g, fl.M, fl.t, None, None, Rd)
        fl.step(F23.H_STEP)
        log(f'K3 flow node t={fl.t:+.2f}')
    lam_c, Y_c, g_c, M_c, t_c = st[0], st[1], st[2], st[3], st[4]
    u_c = np.array([np.trace(P @ M_c)/np.trace(P) for P in (BC.P10, BC.P6, BC.PPHI)])
    du = float(np.max(np.abs(u_c - np.array(ref['u'])))/np.max(np.abs(ref['u'])))
    check('K3 record model: t_D5 and u(t_D5) = bidoublet test run 1 (kappa_ref)',
          abs(t_c - ref['t_D5']) <= 1e-12 and du <= 1e-10, f't_D5 {t_c!r} vs {ref["t_D5"]!r}; u rel {du:.1e}')
    p, _, _ = F23.d5_point_fd(BC.Lsparse(lam_c), Y_c, g_c, t_c, Y0, hessians=False)
    dr = abs(p['radial']['rho_eq'] - ref['ref']['rho_eq'])/ref['ref']['rho_eq']
    dV = abs(p['radial']['V'] - ref['ref']['V'])/abs(ref['ref']['V'])
    check('K4 record model: the D5 GW point at t_D5 = bidoublet test run 1 (kappa_ref)', dr <= 1e-10 and dV <= 1e-10,
          f'rho rel {dr:.1e}, V rel {dV:.1e}')
    stop_if_failed()


# ---------------------------------------------------------------- the tasks
def run_pool(args, label):
    """One subprocess (fd23_task.py) per kappa, at most WORKERS at a time; results come back through files."""
    import subprocess
    todo = [a for a in args if key(a[0]) not in OUT['T2']]
    if not todo:
        return
    log(f'{label}: {len(todo)} tasks on {WORKERS} worker(s) x {THREADS} threads: {[a[0] for a in todo]}')
    env = dict(os.environ, OPENBLAS_NUM_THREADS=str(THREADS), OMP_NUM_THREADS=str(THREADS))
    rdir = F23.SCR/'fd23_task_results'
    rdir.mkdir(parents=True, exist_ok=True)
    (rdir/'keep.txt').write_text('placeholder: keeps this directory non-empty\n', encoding='ascii')
    pending, running = list(todo), {}
    while pending or running:
        while pending and len(running) < WORKERS:
            a = pending.pop(0)
            f = rdir/f'run{RUN}_{key(a[0])}.json'
            if f.exists():
                f.unlink()
            p = subprocess.Popen([sys.executable, str(HERE/'fd23_task.py'), repr(float(a[0])), '1' if a[1] else '0',
                                  str(f)], env=env)
            running[p] = (a, f)
        time.sleep(10)
        for p in list(running):
            if p.poll() is None:
                continue
            a, f = running.pop(p)
            if p.returncode != 0 or not f.exists():
                log(f'{label}: task kappa {a[0]} FAILED (exit code {p.returncode}); not stored')
                OUT.setdefault('failed_tasks', []).append(dict(kappa=a[0], label=label, exit=p.returncode))
                dump()
                continue
            r = json.loads(f.read_text(encoding='utf-8'))
            OUT['T2'][key(r['kappa'])] = r
            dump()
            log(f'{label} ' + summary(r))


def summary(r):
    a, b = r['a'], r['b']
    s = f"k={r['kappa']:.5f} | (a) {a.get('reason')}"
    if 't1' in a:
        s += f" t1={a['t1']:+.5f} first D5 {r['FIRSTD5']}"
    if a.get('vacuum'):
        v = a['vacuum']
        s += f" vacuum {v['label']} phi share {v['cls']['phi_share']:.4f} V {v['V']:+.4e}"
    if a.get('arena'):
        s += f" arena bad {a['arena']['n_bad']}/{a['arena']['n']}"
    s += f" | t_D5={b.get('t_D5')} PHISTABLE {r['PHISTABLE']} | (t) {b.get('reason')}"
    if b.get('m_tune') is not None:
        s += f" m_tune {b['m_tune']:+.4e} induced m_D5^2 {b['induced']['m_D5']:+.3e}"
    s += f" | {r.get('seconds')} s"
    return s


def phase_GRID():
    log('=== GRID: the frozen grid (kappa_ref first) ===')
    order = [F23.KAP_REF] + [k for k in F23.GRID if abs(k - F23.KAP_REF) > 1e-12]
    run_pool([(k, True) for k in order], 'GRID')


def phase_BISECT():
    log('=== BISECT: transitions of ' + ', '.join(FLAGS) + ' ===')
    for rnd in range(12):
        ks = sorted(float(k) for k in OUT['T2'])
        pend = []
        for a, b in zip(ks[:-1], ks[1:]):
            ra, rb = OUT['T2'][key(a)], OUT['T2'][key(b)]
            if any(ra[f] != rb[f] for f in FLAGS) and b - a > F23.K_TOL + 1e-12:
                pend.append(round((a + b)/2, 7))
        if not pend:
            return
        run_pool([(k, False) for k in pend], f'BISECT {rnd + 1}')


def intervals(flag):
    ks = sorted(float(k) for k in OUT['T2'])
    out, i = [], 0
    while i < len(ks):
        if OUT['T2'][key(ks[i])][flag]:
            j = i
            while j + 1 < len(ks) and OUT['T2'][key(ks[j + 1])][flag]:
                j += 1
            out.append(dict(low=ks[i], high=ks[j], width=ks[j] - ks[i],
                            fails_below=(ks[i - 1] if i > 0 else None), fails_above=(ks[j + 1] if j + 1 < len(ks) else None)))
            i = j + 1
        else:
            i += 1
    return out


def phase_LABELS():
    log('=== LABELS ===')
    missing = [k for k in F23.GRID if key(k) not in OUT['T2']]
    if missing:
        OUT['verdict'] = 'INCOMPLETE'
        dump()
        log(f'grid points missing {missing}: no verdict')
        sys.exit(4)
    res = {}
    for flag, case, names in (('PHI0', 'step2', ('PHI0-KEPT', 'PHI0-ELSEWHERE', 'PHI0-NOWHERE')),
                              ('TUNEDOK', 'step3', ('TUNABLE', 'TUNABLE-ELSEWHERE', 'NOT-TUNABLE'))):
        iv = intervals(flag)
        inside = [x for x in iv if x['low'] - 1e-12 <= F23.KAP_REF <= x['high'] + 1e-12]
        if inside and inside[0]['width'] >= 0.005:
            v = names[0]
        elif iv:
            v = names[1]
        else:
            v = names[2]
        res[case] = dict(intervals=iv, verdict=v)
    res['reported'] = {f: intervals(f) for f in ('FIRSTD5', 'PHISTABLE')}
    OUT['labels'] = res
    OUT['verdict'] = {c: res[c]['verdict'] for c in ('step2', 'step3')}
    dump()
    log(f"VERDICTS (frozen rules): step 2 {res['step2']['verdict']} {res['step2']['intervals']}; step 3 "
        f"{res['step3']['verdict']} {res['step3']['intervals']}; FIRSTD5 {res['reported']['FIRSTD5']}; PHISTABLE "
        f"{res['reported']['PHISTABLE']}")


if __name__ == '__main__':
    log(f'fd23_run {RUN}: phases {PHASES}')
    if not F23.S23_FROZEN and any(p != 'K' for p in PHASES):
        log('the protocol is not frozen (S23_SHA placeholder): only phase K may run')
        sys.exit(3)
    for ph in PHASES:
        {'K': phase_K, 'GRID': phase_GRID, 'BISECT': phase_BISECT, 'LABELS': phase_LABELS}[ph]()
    log('done')
