"""The su(16) Gildener-Weinberg race on the 80 fields (RACE_FROZEN.txt): driver.

Usage: python race_run.py <run_id> [phase ...]
  phases, in order: K (validation, R7), GRID (R4's grid), BISECT (R4), VERDICT (R3, R5); default: all.
  DEV (a code check before the freeze: one task at kappa = 1.065, above the grid, plus the R6 helpers on the tree state)
  is run only when named.
  Writes race_run<id>.json; a present file is resumed (completed tasks are kept). stdout is captured by the caller to
  race_run<id>_output.txt.
"""
import os
import sys
os.environ.setdefault('OPENBLAS_NUM_THREADS', '12')
os.environ.setdefault('OMP_NUM_THREADS', os.environ['OPENBLAS_NUM_THREADS'])
import gc  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import pathlib  # noqa: E402
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import race_common as RC  # noqa: E402
import numpy as np  # noqa: E402
BC, S16, FD = RC.BC, RC.S16, RC.FD

RUN = sys.argv[1] if len(sys.argv) > 1 else 'dev'
PHASES = sys.argv[2:] or ['K', 'GRID', 'BISECT', 'VERDICT']
JS = HERE/f'race_run{RUN}.json'
T0 = time.time()
OUT = json.loads(JS.read_text(encoding='utf-8')) if JS.exists() else {}
OUT.setdefault('checks', {})
OUT.setdefault('T2', {})
OUT['protocol_sha256'] = RC.SHA
OUT['frozen'] = RC.FROZEN
BD_RUN1 = RC.NOTES/'vacuum_gw_bidoublet_2026-10'/'working'/'bd_run1.json'
WORKERS, THREADS = 2, 6
KAP_DEV = 1.065
key = RC.key


def dump():
    JS.write_text(json.dumps(BC.jsonable(OUT), indent=1), encoding='utf-8')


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


def relmax(got, ref):
    return max(abs(got[n] - ref[n])/abs(ref[n]) for n in ref)


# ---------------------------------------------------------------- K (validation, R7)
def phase_K():
    log(f"=== K: validation (OPENBLAS threads {os.environ.get('OPENBLAS_NUM_THREADS')}; numpy {np.__version__} from "
        f"{np.__file__}; protocol sha256 {RC.SHA}; frozen {RC.FROZEN}; scratch {BC.SCR}) ===")
    E = BC.setup()
    t_ = time.time()
    lX = S16.su16_exchange(E['Y0'])
    log(f"engine and lam_X16 built (lam_X16 in {time.time() - t_:.0f} s)")
    # KR1: the su(16) check's tree at kappa = 1.01
    lam = E['lam_spec'] + 1.01*lX
    L = BC.Lsparse(lam)
    p = BC.plane80(lam)
    ps = FD.portal_summary(FD.K_phi(lam))
    got = dict(R_D5=BC.R80(RC.XD5, L), R_E=BC.R80(RC.XE, L), R_spread=BC.R80(RC.XSP, L), k_u=ps['k_u'], k_d=ps['k_d'],
               Q=p['Q'], d_u=p['d'])
    ref = dict(R_D5=3.042618742062494e-02, R_E=3.042618742062494e-02, R_spread=3.543755946637500e-02,
               k_u=0.277773193393, k_d=0.2892277580689999, Q=0.12170474968249977, d_u=0.03543755946637498)
    r1 = relmax(got, ref)
    check('KR1 the tree at mu0, kappa 1.01, reproduces the su(16) check (R_D5, R_E, R_spread, k_u, k_d, Q, d_u)',
          r1 < 1e-9, f'got {got}; max rel {r1:.1e}; plane margin {p["k"]/4 - p["Q"]/4 - p["d"]:+.6e}')
    del lam, L
    # KR2: at kappa = 1 the tree quartic is O(80)-symmetric, R80 = g^2/8 = 1/(64 b)
    lam = E['lam_spec'] + 1.0*lX
    L = BC.Lsparse(lam)
    rng = np.random.default_rng(7)
    R0 = 1/(64*S16.B)
    errs = [abs(BC.R80(rng.normal(size=80), L) - R0)/R0 for _ in range(20)]
    check('KR2 kappa = 1: R80 = g^2/8 on 20 random 80-directions', max(errs) < 1e-12,
          f'g^2/8 = {R0:.15e}; max rel {max(errs):.1e}')
    del lam, L, lX
    gc.collect()
    # KR3: one h = -0.5 step of the bidoublet model reproduces bd_run1.json's T2 node at kappa 1.07, t = -0.5
    fl = BC.Flow80(E, 1.07)
    t_ = time.time()
    fl.step(BC.H_STEP)
    dt = time.time() - t_
    node = json.loads(BD_RUN1.read_text(encoding='utf-8'))['T2'][key(1.07)]['nodes'][1]
    got = dict(R_D5=BC.R80(BC.XD5, BC.Lmat(fl.lam)), k=BC.plane80(fl.lam)['k'])
    ref = dict(R_D5=node['R_D5'], k=node['plane']['k'])
    r3 = relmax(got, ref)
    check('KR3 one h = -0.5 step of the bidoublet model (kappa 1.07) reproduces bd_run1.json T2 node t = -0.5',
          abs(fl.t - node['t']) < 1e-15 and r3 < 1e-12,
          f't {fl.t} vs {node["t"]}; got {got}; ref {ref}; max rel {r3:.1e}; RK4 step {dt:.0f} s')
    OUT['timing'] = dict(rk4_step_seconds=dt, threads=os.environ.get('OPENBLAS_NUM_THREADS'))
    del fl, E
    gc.collect()
    dump()
    stop_if_failed()


# ---------------------------------------------------------------- tasks
def run_pool(kaps, label):
    """One subprocess (race_task.py) per kappa, at most WORKERS at a time; results come back through files."""
    import subprocess
    todo = [k for k in kaps if key(k) not in OUT['T2']]
    if not todo:
        return
    log(f'{label}: {len(todo)} tasks on {WORKERS} workers x {THREADS} threads: {todo}')
    env = dict(os.environ, OPENBLAS_NUM_THREADS=str(THREADS), OMP_NUM_THREADS=str(THREADS))
    rdir = BC.SCR/'race_task_results'
    rdir.mkdir(parents=True, exist_ok=True)
    pending, running = list(todo), {}
    while pending or running:
        while pending and len(running) < WORKERS:
            k = pending.pop(0)
            f = rdir/f'run{RUN}_{key(k)}.json'
            if f.exists():
                f.unlink()
            p = subprocess.Popen([sys.executable, str(HERE/'race_task.py'), repr(float(k)), str(f)], env=env)
            running[p] = (k, f)
        time.sleep(10)
        for p in list(running):
            if p.poll() is None:
                continue
            k, f = running.pop(p)
            if p.returncode != 0 or not f.exists():
                log(f'{label}: task kappa {k} FAILED (exit code {p.returncode}); not stored')
                OUT.setdefault('failed_tasks', []).append(dict(kappa=k, label=label, exit=p.returncode))
                dump()
                continue
            r = json.loads(f.read_text(encoding='utf-8'))
            OUT['T2'][key(r['kappa'])] = r
            dump()
            log(f'{label} ' + summary(r))


def summary(r):
    a, d = r['a'], r['d5']
    s = f"k={r['kappa']:.6f} | {r['label']} | (a) {a.get('reason')}"
    if 't1' in a:
        s += f" t1={a['t1']:+.5f}"
    if a.get('flat'):
        s += f" flat phi share {a['flat']['phi_share']:.4f}"
    if a.get('vacuum'):
        v = a['vacuum']
        s += f" | vacuum {v['label']} phi share {v['cls']['phi_share']:.4f} V {v['V']:+.4e}"
    if a.get('arena'):
        s += f" arena {a['arena']['n_orbit']}/{a['arena']['n']} on orbit, bad {a['arena']['n_bad']}"
    if a.get('plane_t1'):
        s += f" | margin(t1) {a['plane_t1']['margin']:+.3e}"
    if a.get('portals_t1'):
        s += f" k_u {a['portals_t1']['k_u']:+.4f} k_d {a['portals_t1']['k_d']:+.4f}"
    if a.get('rg_identity_t1'):
        s += f" RG rel {a['rg_identity_t1']['rel']:.1e}"
    s += f" | D5 {d.get('reason')}"
    if 't_D5' in d:
        s += f" t_D5={d['t_D5']:+.5f}"
    s += f" | {r.get('seconds')} s"
    return s


def phase_GRID():
    log('=== GRID: R4 (the longest flows first) ===')
    run_pool(list(RC.GRID), 'GRID')


def phase_BISECT():
    log('=== BISECT: R4 (where D5-GW changes, to 1e-3, at most 4 rounds) ===')
    for rnd in range(RC.MAX_ROUNDS):
        ks = sorted(float(k) for k in OUT['T2'])
        pend = []
        for a, b in zip(ks[:-1], ks[1:]):
            if OUT['T2'][key(a)]['D5GW'] != OUT['T2'][key(b)]['D5GW'] and b - a > RC.K_TOL + 1e-12:
                pend.append(round((a + b)/2, 7))
        if not pend:
            return
        run_pool(pend, f'BISECT {rnd + 1}')


def phase_VERDICT():
    log('=== VERDICT: R3 labels and R5 ===')
    missing = [k for k in RC.GRID if key(k) not in OUT['T2']]
    rows = []
    for k in sorted(float(x) for x in OUT['T2']):
        r = OUT['T2'][key(k)]
        a, d = r['a'], r['d5']
        rows.append(dict(kappa=k, label=r['label'], reason=a.get('reason'), t1=a.get('t1'),
                         flat_phi_share=(a.get('flat') or {}).get('phi_share'),
                         vacuum=(a.get('vacuum') or {}).get('label'),
                         vacuum_phi_share=((a.get('vacuum') or {}).get('cls') or {}).get('phi_share'),
                         margin_t1=(a.get('plane_t1') or {}).get('margin'),
                         k_u_t1=(a.get('portals_t1') or {}).get('k_u'), k_d_t1=(a.get('portals_t1') or {}).get('k_d'),
                         E_minus_D5_t1=(a.get('slice_t1') or {}).get('orientation_E_minus_D5'),
                         rg_rel_t1=(a.get('rg_identity_t1') or {}).get('rel'), d5=d.get('reason'), t_D5=d.get('t_D5'),
                         rg_rel_tD5=(d.get('rg_identity') or {}).get('rel')))
        log(f"  {summary(r)}")
    OUT['labels'] = rows
    if missing:
        OUT['verdict'] = 'INCOMPLETE'
        OUT['missing_grid'] = missing
        log(f'VERDICT: INCOMPLETE (grid points without a result: {missing})')
    else:
        v, iv = RC.verdict(OUT['T2'])
        OUT['verdict'] = v
        OUT['intervals'] = iv
        log(f'VERDICT: {v}; D5-GW intervals {iv}')
    dump()


# ---------------------------------------------------------------- DEV (before the freeze; not cited)
def phase_DEV():
    log(f'=== DEV: the R6 helpers on the tree state, then one task at kappa = {KAP_DEV} (above the grid) ===')
    E = BC.setup()
    lX = S16.su16_exchange(E['Y0'])
    lam = E['lam_spec'] + 1.02*lX
    st = (lam, E['Y0'], E['g0'], np.zeros(3), 0.0)
    t_ = time.time()
    rg = RC.rg_identity(E['eng'], st, RC.ND5, E['Y0'])
    log(f'rg_identity at t = 0 along D5 (R != 0, so not an identity check): {rg} ({time.time() - t_:.0f} s)')
    x = 0.05*RC.ND5
    t_ = time.time()
    ve = RC.vacuum_extras(st, x, E['Y0'])
    log(f'vacuum_extras at 0.05 ND5, t = 0: eig/s^2 {np.round(ve["phi_hess_eig_over_s2"], 6).tolist()}, up shares '
        f'{np.round(ve["up_share"], 6).tolist()} ({time.time() - t_:.0f} s)')
    log(f'plane_ext {RC.plane_ext(lam)}; portals k_u {RC.portals(lam)["k_u"]:.6f} k_d {RC.portals(lam)["k_d"]:.6f}; '
        f'slice {RC.slice_values(lam)}')
    OUT['dev_helpers'] = dict(rg=rg, vacuum_extras=ve)
    del E, lX, lam, st
    gc.collect()
    dump()
    run_pool([KAP_DEV], 'DEV')


if __name__ == '__main__':
    for ph in PHASES:
        globals()[f'phase_{ph}']()
    log('done')
