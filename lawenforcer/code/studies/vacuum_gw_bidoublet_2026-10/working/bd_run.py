"""Bidoublet follow-up to the Gildener-Weinberg vacuum test (BD_FROZEN.txt): driver.

Usage: python bd_run.py <run_id> [phase ...]
  phases, in order: K (validation), GRID (the frozen T2 grid), BISECT (transitions of PHI0 and D7b), KR (checks of the
  kappa_ref task against the parent and its referee), DIAG (reported diagnostics), LABELS; default: all.
  Writes bd_run<id>.json; a present file is resumed (completed tasks are kept). stdout is captured by the caller to
  bd_run<id>_output.txt.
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
import bd_common as BC  # noqa: E402
import numpy as np  # noqa: E402
import gw_common as GC  # noqa: E402
import e2e_common as EC  # noqa: E402
from ro_common import PI16, vector_mass2  # noqa: E402

RUN = sys.argv[1] if len(sys.argv) > 1 else 'dev'
PHASES = sys.argv[2:] or ['K', 'GRID', 'BISECT', 'KR', 'DIAG', 'LABELS']
JS = HERE/f'bd_run{RUN}.json'
T0 = time.time()
OUT = json.loads(JS.read_text(encoding='utf-8')) if JS.exists() else {}
OUT.setdefault('checks', {})
OUT.setdefault('T2', {})
OUT['protocol_sha256'] = BC.SHA
OUT['frozen'] = BC.FROZEN
PARENT = json.loads((BC.GW/'gw_run1.json').read_text(encoding='utf-8'))
WORKERS, THREADS = 2, 6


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


def key(k):
    return f'{k:.6f}'


# ---------------------------------------------------------------- K (validation)
def phase_K():
    log(f"=== K: validation (OPENBLAS threads {os.environ.get('OPENBLAS_NUM_THREADS')}; numpy {np.__version__} from "
        f"{np.__file__}; protocol sha256 {BC.SHA}; frozen {BC.FROZEN}) ===")
    E = BC.setup()
    log(f"engine built; Yukawa conjugation choice {E['choice']}")
    rng = np.random.default_rng(7)
    kap = 1.07
    lam0 = E['lam_spec'] + kap*E['lam_X']
    Y0, g0, eng = E['Y0'], E['g0'], E['eng']
    # K8: the tree doublet kernel
    w = E['K0_eig']
    kerPhi = []
    G5 = EC.H_of(BC.QD5) @ EC.H_of(BC.QD5).conj().T
    wB, UB = np.linalg.eigh(EC.Bc_of(G5))
    for j in range(E['ker'].shape[1]):
        Phi = BC.phi_mat(E['ker'][:, j])
        kerPhi.append(float(np.linalg.norm(Phi @ UB[:, 0])**2/np.linalg.norm(Phi)**2))
    ok8 = (E['ker'].shape[1] == 4 and np.max(np.abs(w[:4])) < 1e-12 and np.max(np.abs(w[4:] - 1/(2*EC.B))) < 1e-12
           and min(kerPhi) > 1 - 1e-12)
    check('K8 tree K_phi(QD5): eigenvalues 0 (x4) and 1/(2b) (x4); the kernel is the light-R doublet', ok8,
          f'eigenvalues {np.round(w, 12).tolist()}; kernel |Phi|^2 share in the light R direction {kerPhi}')
    # the 4-step flow to T_R with m(0) = (1, 1, 0), step 1 also with gw_common.rk4_step
    hR = GC.T_R/4
    la, Ya, ga = GC.rk4_step(eng, lam0, Y0, g0, hR)
    fl = BC.Flow80(E, kap, m0=(1.0, 1.0, 0.0))
    fl.step(hR)
    d1 = max(float(np.max(np.abs(la - fl.lam))), float(np.max(np.abs(Ya - fl.Y))), float(np.max(np.abs(ga - fl.g))))
    del la, Ya
    for _ in range(3):
        fl.step(hR)
    LH4 = GC.Hblock(fl.lam)
    C4 = EC.unitT(sum(np.outer(EC._e(2*c), EC._e(2*c)) for c in range(4)))
    qC4 = EC.q_of_H(C4)
    got = dict(Q_D5=GC.quartic(GC.QD5, LH4)[0], Q_C4=GC.quartic(qC4, LH4)[0], g0=fl.g[0], g1=fl.g[1], g2=fl.g[2],
               yM=GC.yM_of(fl.Y), u10=fl.m[0], u6=fl.m[1], uphi=fl.m[2])
    ref = dict(Q_D5=0.03945475431209107, Q_C4=0.17539651311198476, g0=0.5490903632409262, g1=0.5407112187553652,
               g2=0.5285376158756918, yM=1.3996589550296121, u10=0.7570089283209309, u6=0.6876522628478402,
               uphi=-0.34195880601936407)
    rel = {n: abs(got[n] - ref[n])/abs(ref[n]) for n in ref}
    check('K2 the RK4 step with masses: step 1 identical to gw_common.rk4_step; 4 steps to ln(M_N/Lambda) at kappa 1.07 '
          'reproduce the parent K4 (Q_D5, Q_C4, g, yM) and e2e referee r7 (u, from m(0) = (1, 1, 0)); closure',
          d1 == 0.0 and max(rel.values()) < 1e-8 and fl.offd < 1e-10,
          f'step-1 max |diff| {d1:.1e}; got {got}; max rel {max(rel.values()):.1e}; closure residual {fl.offd:.1e}')
    # K1: Pot80 at phi = 0 and M2 = 0 against the parent's PotT2, at t = 0 and at T_R
    e1 = {}
    for name, (lam, Y, g, t) in (('t=0', (lam0, Y0, g0, 0.0)), ('T_R', (fl.lam, fl.Y, fl.g, GC.T_R))):
        pot = BC.Pot80(lam, Y, g, t, Y0)
        p2 = GC.PotT2(GC.Hblock(lam), GC.Pblock(lam), t, g, GC.yM_of(Y))
        ev = eg = 0.0
        for _ in range(5):
            q = rng.normal(size=72)*0.1
            a, gA = pot(np.concatenate([q, np.zeros(8)]))
            b, gB = p2(q)
            ev = max(ev, abs(a - b)/abs(b))
            eg = max(eg, float(np.max(np.abs(gA[:72] - gB))/np.max(np.abs(gB))),
                     float(np.max(np.abs(gA[72:]))/np.max(np.abs(gB))))
        e1[name] = max(ev, eg)
    check('K1 Pot80 at phi = 0 with M2 = 0 = the parent PotT2 (values and gradients, 5 random q, t = 0 and T_R)',
          max(e1.values()) < 1e-10, f'max rel {dict((k_, f"{v:.1e}") for k_, v in e1.items())}')
    # K3, K4, K5 at T_R
    potR = BC.Pot80(fl.lam, fl.Y, fl.g, GC.T_R, Y0)
    potM = BC.Pot80(fl.lam, fl.Y, fl.g, GC.T_R, Y0, M2=BC.M2_of(np.array([-3e-3, 2e-3, 1e-2])))
    LR = BC.Lmat(fl.lam)
    Xr = rng.normal(size=(80, 20))*0.15
    Xr[:, -1] *= 6.0
    e3 = {}
    for name, f in (('Veff', potR), ('Veff+M2', potM), ('R80', lambda x: BC.R80g(x, LR))):
        w_ = 0.0
        for i in (0, 1, 2, 19):
            x = Xr[:, i]
            gx = f(x)[1]
            for _ in range(6):
                d = rng.normal(size=80)
                d /= np.linalg.norm(d)
                hh = 1e-6*np.linalg.norm(x)
                fd = (f(x + hh*d)[0] - f(x - hh*d)[0])/(2*hh)
                an = float(gx @ d)
                w_ = max(w_, abs(fd - an)/max(abs(an), abs(fd), 1e-300))
        e3[name] = w_
    check('K3 analytic gradients (Veff, Veff with M2, R80) = central differences, 4 points (phi != 0, one beyond the '
          'wall) x 6 directions, at T_R', max(e3.values()) < 1e-6, f'max rel {dict((k_, f"{v:.1e}") for k_, v in e3.items())}')
    Vb, Gb = potM.batch(Xr)
    ev = eg = 0.0
    for i in range(20):
        a, gA = potM(Xr[:, i])
        ev = max(ev, abs(a - Vb[i])/max(abs(a), 1e-300))
        eg = max(eg, float(np.max(np.abs(gA - Gb[:, i]))/np.max(np.abs(gA))))
    potD = BC.Pot80(BC.Lmat(fl.lam), fl.Y, fl.g, GC.T_R, Y0, M2=BC.M2_of(np.array([-3e-3, 2e-3, 1e-2])))
    es = 0.0
    for i in range(20):
        a, gA = potM(Xr[:, i])
        b, gB = potD(Xr[:, i])
        es = max(es, abs(a - b)/max(abs(b), 1e-300), float(np.max(np.abs(gA - gB))/np.max(np.abs(gB))))
    gap = BC.GAP_LOG[-1] if BC.GAP_LOG else {}
    check('K4 batched evaluation = single-point evaluation (20 points, M2 != 0); the sparse quartic of D3 = the dense one',
          max(ev, eg) < 1e-11 and es < 1e-13 and not gap.get('dense', True),
          f'value rel {ev:.1e}, gradient rel {eg:.1e}; sparse vs dense rel {es:.1e}; sparse gap {gap}')
    del potD
    x = Xr[:, 0]
    S = (LR @ np.kron(x, x)).reshape(80, 80)/2
    Hfd = np.zeros((80, 80))
    h = 1e-5
    for a in range(80):
        e = np.zeros(80)
        e[a] = h
        Hfd[:, a] = (BC.quartic80(x + e, LR)[1] - BC.quartic80(x - e, LR)[1])/(2*h)
    es = float(np.max(np.abs(S - Hfd))/np.max(np.abs(S)))
    wv = potR.w[:, None]*np.einsum('xab,b->xa', BC.THETA, x)
    evv = float(np.max(np.abs(wv @ wv.T - vector_mass2(BC.MODEL, fl.g, x)))/np.max(np.abs(wv @ wv.T)))
    q = rng.normal(size=72)
    M = np.tensordot(np.concatenate([q, np.zeros(8)]), fl.Y, axes=(0, 0))
    ef = max(float(np.max(np.abs(M[8:, 8:] - GC.yM_of(fl.Y)*EC.H_of(q)))), float(np.max(np.abs(M[:8, :]))),
             float(np.max(np.abs(M[:, :8]))))
    qw = rng.normal(size=72)
    qw *= 1.05/(EC.YM*np.max(np.linalg.svd(EC.H_of(qw), compute_uv=False)))
    a, gA = BC.wall80(np.concatenate([qw, np.zeros(8)]), Y0)
    b, gB = EC.wall_part(qw, 1.0)
    ew = max(abs(a - b)/abs(b), float(np.max(np.abs(gA[:72] - gB))/np.max(np.abs(gB))))
    odd = max(float(np.max(np.abs(fl.lam[:72, :72, :72, 72:]))), float(np.max(np.abs(fl.lam[:72, 72:, 72:, 72:]))))
    LD = BC.Lmat(fl.lam)
    asym = float(np.max(np.abs(LD - LD.T))/np.max(np.abs(LD)))
    del LD
    check('K5 mass matrices at T_R: scalar = FD Hessian of V_4; vector = ro_common.vector_mass2; fermion at phi = 0 = '
          'yM(t) H in the R block; wall at phi = 0 = e2e wall_part; the odd-phi blocks of lam vanish',
          es < 1e-7 and evv < 1e-12 and ef < 1e-13 and ew < 1e-12 and odd < 1e-14,
          f'scalar {es:.1e}, vector {evv:.1e}, fermion {ef:.1e}, wall {ew:.1e}, odd blocks {odd:.1e}; '
          f'(reported) the (ab)<->(cd) asymmetry of the run quartic {asym:.1e}')
    del potR, potM, LR
    # K6: the tree minimum on the 80-sphere at t = 0
    L0 = BC.Lmat(lam0)
    ss = BC.sphere_starts(E['ker'])
    R0 = BC.R80(BC.XD5, L0)
    fs = BC.sphere_min80(L0, ss, abs(R0), Y0)
    Rd = BC.R80(np.concatenate([np.zeros(72), E['ker'][:, 0]]), L0)
    pred = R0*Rd/(R0 + Rd)
    c = fs['cls']
    ok6 = (abs(fs['Rmin'] - pred)/pred < 1e-8 and abs(c['phi_share'] - R0/(R0 + Rd)) < 1e-6 and c['H']['D5_orbit']
           and c.get('phi_in_light_R', 0) > 1 - 1e-8)
    check('K6 the 80-sphere multi-start at t = 0 (kappa 1.07) finds the tree minimum R_D5 R_d/(R_D5 + R_d), with phi '
          'share R_D5/(R_D5 + R_d), the H part on D5\'s orbit and phi in the light-R doublet', ok6,
          f"Rmin {fs['Rmin']:.12e} vs {pred:.12e}; phi share {c['phi_share']:.8f} vs {R0/(R0 + Rd):.8f}; H {c['H']}; "
          f"light-R share {c.get('phi_in_light_R')}")
    # K7: the batched optimiser plus polish against direct L-BFGS-B (t = 0 potential, mu = 1)
    pot1 = BC.Pot80(lam0, Y0, g0, 0.0, Y0)
    r = BC.radial80(pot1, BC.ND5, 1.0)
    xr = r['s']*BC.ND5
    st = BC.arena_starts(xr, E['ker'])
    sub = [st[i] for i in (0, 3, 10, 30, 60, 85, 95, 100, 110, 119)]
    X0 = np.array([s_[1] for s_ in sub]).T
    scale = abs(r['V'])

    def fg(X):
        V, G = pot1.batch(X)
        return V/scale, G/scale
    Xb, Fb, Gb_, info = BC.lbfgs_batch(fg, X0, iters=400, step0=1e-2*r['s'])
    same, worst = 0, 0.0
    rows = []
    for i, s_ in enumerate(sub):
        Vp, xp, _ = BC.polish(pot1, Xb[:, i], scale)
        Vd, xd, _ = BC.polish(pot1, s_[1], scale)
        so = BC.same_orbit80(xp, xd)
        rows.append((s_[0], Vp, Vd, so))
        if so:
            same += 1
            worst = max(worst, abs(Vp - Vd)/scale)
    check('K7 batched L-BFGS + polish = direct L-BFGS-B (10 arena starts, t = 0 potential at kappa 1.07): the same orbit '
          'in >= 8 of 10, the same value (1e-9 of the depth) where it is', same >= 8 and worst < 1e-9,
          f'same orbit {same}/10, worst |dV|/|V*| {worst:.1e}; batch {info["iterations"]} iterations, '
          f'{int(info["converged"].sum())} converged; rows {[(n_, f"{a_:+.6e}", f"{b_:+.6e}", s__) for n_, a_, b_, s__ in rows]}')
    OUT['K7_rows'] = rows
    dump()
    stop_if_failed()


# ---------------------------------------------------------------- pools and bisection
def _task(kap, diag, save):
    os.environ['OPENBLAS_NUM_THREADS'] = str(THREADS)
    return BC.task_bd(kap, diag, save)


def run_pool(args, label):
    """N2: one subprocess (bd_task.py) per kappa, at most WORKERS at a time; results come back through files."""
    import subprocess
    todo = [a for a in args if key(a[0]) not in OUT['T2']]
    if not todo:
        return
    log(f'{label}: {len(todo)} tasks on {WORKERS} workers x {THREADS} threads: {[a[0] for a in todo]}')
    env = dict(os.environ, OPENBLAS_NUM_THREADS=str(THREADS), OMP_NUM_THREADS=str(THREADS))
    rdir = BC.SCR/'bd_task_results'
    rdir.mkdir(parents=True, exist_ok=True)
    pending, running = list(todo), {}
    while pending or running:
        while pending and len(running) < WORKERS:
            a = pending.pop(0)
            f = rdir/f'run{RUN}_{key(a[0])}.json'
            if f.exists():
                f.unlink()
            p = subprocess.Popen([sys.executable, str(HERE/'bd_task.py'), repr(float(a[0])), '1' if a[1] else '0',
                                  '1' if a[2] else '0', str(f)], env=env)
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
            if abs(r['kappa'] - BC.KAP_REF) < 1e-12 and not kr_checks():
                for q in running:
                    q.kill()
                stop_if_failed()


def summary(r):
    a, b = r['a'], r['b']
    s = f"k={r['kappa']:.5f} | (a) {a.get('reason')}"
    if 't1' in a:
        s += f" t1={a['t1']:+.5f}"
    if a.get('vacuum'):
        v = a['vacuum']
        s += (f" vacuum {v['label']} phi share {v['cls']['phi_share']:.4f} V {v['V']:+.4e} |phi| "
              f"{v['scales']['phi_GeV']:.3e} GeV")
    if a.get('arena'):
        s += f" arena {a['arena']['n_orbit']}/{a['arena']['n']} on orbit, bad {a['arena']['n_bad']}"
    s += f" | (b) {b.get('reason')}"
    if 't_D5' in b:
        s += f" t_D5={b['t_D5']:+.5f}"
    if b.get('m_th') is not None:
        s += f" m_th {b['m_th']:.4e} at_th {b['at_th']['label']}"
    if b.get('m_sc') is not None:
        s += f" m_sc {b['m_sc']:.4e}"
    s += f" | {r.get('seconds')} s"
    return s


def phase_GRID():
    log('=== GRID: the frozen T2 grid (kappa_ref first, then the longest flows) ===')
    order = [BC.KAP_REF] + [k for k in BC.GRID if abs(k - BC.KAP_REF) > 1e-12]
    run_pool([(k, abs(k - BC.KAP_REF) < 1e-12, abs(k - BC.KAP_REF) < 1e-12) for k in order], 'GRID')


def phase_BISECT():
    log('=== BISECT: transitions of PHI0 (a) and D7b (b) ===')
    for rnd in range(12):
        ks = sorted(float(k) for k in OUT['T2'])
        pend = []
        for a, b in zip(ks[:-1], ks[1:]):
            ra, rb = OUT['T2'][key(a)], OUT['T2'][key(b)]
            if (ra['PHI0'] != rb['PHI0'] or ra['D7b'] != rb['D7b']) and b - a > BC.K_TOL + 1e-12:
                pend.append(round((a + b)/2, 7))
        if not pend:
            return
        run_pool([(k, False, False) for k in pend], f'BISECT {rnd + 1}')


def phase_KR():
    log('=== KR: the kappa_ref task against the parent and its referee ===')
    kr_checks()
    stop_if_failed()


def kr_checks():
    r = OUT['T2'].get(key(BC.KAP_REF))
    if r is None:
        return check('KR kappa_ref task present', False, 'missing')
    b = r['b']
    par = PARENT['T2'][key(BC.KAP_REF)]
    if not all(k_ in b for k_ in ('t_D5', 'ref', 'plane', 'full_sphere_at_tD5')):
        return check('KR the kappa_ref task reached D5\'s crossing and its reference point', False,
                     f"case (b) reason {b.get('reason')}")
    check('KR1 t_D5 = the parent T2 crossing (|dt| < 1e-9)', abs(b['t_D5'] - par['t_D5']) < 1e-9,
          f"{b['t_D5']!r} vs {par['t_D5']!r}")
    rr = b['ref']
    e_r = abs(rr['rho_eq'] - par['radial']['rho'])/par['radial']['rho']
    e_v = abs(rr['V'] - par['radial']['V'])/abs(par['radial']['V'])
    check('KR2 the reference GW point (phi = 0, M2 = 0) = the parent rho*, V* (rel 1e-6)', max(e_r, e_v) < 1e-6,
          f"rho {rr['rho_eq']!r} vs {par['radial']['rho']!r}; V {rr['V']!r} vs {par['radial']['V']!r}")
    pl = b['plane']
    check('KR3 the portal eigenvalues along D5 at t_D5 = referee r4b (-0.340049, +1.015086; abs 1e-5)',
          abs(pl['k'] + 0.340049) < 1e-5 and abs(pl['k_hi'] - 1.015086) < 1e-5, f"{pl['k']!r}, {pl['k_hi']!r}")
    fs = b['full_sphere_at_tD5']
    check('KR4 the full 80-sphere minimum at t_D5 = referee r4c (-1.9068e-2, rel 1e-3; phi share 0.449 +- 0.01)',
          abs(fs['Rmin'] + 1.9068e-2)/1.9068e-2 < 1e-3 and abs(fs['cls']['phi_share'] - 0.449) < 0.01,
          f"{fs['Rmin']!r}, phi share {fs['cls']['phi_share']!r}")
    return all(OUT['checks'][k]['ok'] for k in OUT['checks'] if k.startswith('KR'))


def phase_DIAG():
    log('=== DIAG (reported): the portal slope at mu0 across kappa; scale variation at kappa_ref ===')
    D = OUT.setdefault('DIAG', {})
    if 'kprime' not in D:
        E = BC.setup()
        eng = E['eng']
        ls, lx = E['lam_spec'], E['lam_X']

        def portal_beta(lam):
            dl, _, _ = eng.beta(lam, E['Y0'], E['g0'])
            out = (GC.Pblock(dl) @ np.kron(BC.QD5, BC.QD5)).reshape(8, 8)/2
            del dl
            return out
        P = portal_beta(ls)
        bp = portal_beta(ls + lx)
        bm = portal_beta(ls - lx)
        Qb, Rb = (bp - bm)/2, (bp + bm)/2 - P
        ker = E['ker']
        rows = []
        for k in np.round(np.arange(0.95, 1.1501, 0.005), 4):
            Kp = (P + k*Qb + k*k*Rb)/PI16
            w = np.linalg.eigvalsh(ker.T @ Kp @ ker)
            rows.append(dict(kappa=float(k), dk_dt_min=float(w[0]), dk_dt_max=float(w[-1])))
        D['kprime'] = rows
        dump()
        log(f"portal slope dk/dt at mu0 on the light doublet (k(t) ~ t dk/dt): min over kappa "
            f"{min(r_['dk_dt_min'] for r_ in rows):+.5f}, max {max(r_['dk_dt_max'] for r_ in rows):+.5f}")
        del E, ls, lx
    for case in ('a', 'b'):
        if f'scale_{case}' in D:
            continue
        f = BC.SCR/(f'bd_lam_t1_{BC.KAP_REF:.6f}.npz' if case == 'a' else f'bd_lam_tD5_{BC.KAP_REF:.6f}.npz')
        r = OUT['T2'].get(key(BC.KAP_REF), {})
        if not f.exists() or not r:
            log(f'scale variation ({case}): no saved state; skipped')
            continue
        Z = np.load(f)
        lam, Y, g, m, t = Z['lam'], Z['Y'], Z['g'], Z['m'], float(Z['t'])
        E = BC.setup()
        eng, Y0, ker = E['eng'], E['Y0'], E['ker']
        del E
        res = {}
        for dt in (0.5, -0.5):
            la, Ya, ga, ma, _ = BC.rk4m_step(eng, lam, Y, g, m, dt)
            mu = float(np.exp(t + dt))
            if case == 'a' and r['a'].get('x_vac') is not None:
                pot = BC.Pot80(la, Ya, ga, t + dt, Y0)
                nhat = np.array(r['a']['x_vac'])
                nhat /= np.linalg.norm(nhat)
                res[f'{dt:+.1f}'] = dict(radial=BC.radial80(pot, nhat, mu), analytic=BC.gw_analytic80(pot, nhat, mu))
            elif case == 'b' and r['b'].get('m_sc') is not None:
                pot0 = BC.Pot80(la, Ya, ga, t + dt, Y0)
                ref = BC.radial80(pot0, BC.ND5, mu)
                p = BC.d5_point(la, Ya, ga, t + dt, Y0, ma, r['b']['m_sc'], ker, False)
                p2 = BC.d5_point(la, Ya, ga, t + dt, Y0, ma, 1.05*r['b']['m_sc'], ker, False)
                res[f'{dt:+.1f}'] = dict(ref=ref, at_m_sc=p, at_105_m_sc=p2)
            del la
        D[f'scale_{case}'] = res
        dump()
        log(f'scale variation ({case}) done')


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
    missing = [k for k in BC.GRID if key(k) not in OUT['T2']]
    if missing:
        OUT['verdict'] = 'INCOMPLETE'
        dump()
        log(f'grid points missing {missing}: no verdict')
        sys.exit(4)
    res = {}
    for flag, case, names in (('PHI0', 'a', ('PHI0-KEPT', 'PHI0-ELSEWHERE', 'PHI0-NOWHERE')),
                              ('D7b', 'b', ('RESCUED', 'RESCUED-ELSEWHERE', 'NOT-RESCUED'))):
        iv = intervals(flag)
        inside = [x for x in iv if x['low'] - 1e-12 <= BC.KAP_REF <= x['high'] + 1e-12]
        if inside and inside[0]['width'] >= 0.005:
            v = names[0]
        elif iv:
            v = names[1]
        else:
            v = names[2]
        res[case] = dict(intervals=iv, verdict=v, kref=OUT['T2'].get(key(BC.KAP_REF), {}).get(case, {}).get('reason'))
    OUT['labels'] = res
    OUT['verdict'] = {c: res[c]['verdict'] for c in res}
    dump()
    log(f"VERDICTS (frozen rules): (a) {res['a']['verdict']} {res['a']['intervals']}; (b) {res['b']['verdict']} "
        f"{res['b']['intervals']}")


if __name__ == '__main__':
    log(f'bd_run {RUN}: phases {PHASES}')
    if not BC.FROZEN and any(p != 'K' for p in PHASES):
        log('the protocol is not frozen (PREFIX_SHA placeholder): only phase K may run')
        sys.exit(3)
    for ph in PHASES:
        {'K': phase_K, 'GRID': phase_GRID, 'BISECT': phase_BISECT, 'KR': phase_KR, 'DIAG': phase_DIAG,
         'LABELS': phase_LABELS}[ph]()
    log('done')
