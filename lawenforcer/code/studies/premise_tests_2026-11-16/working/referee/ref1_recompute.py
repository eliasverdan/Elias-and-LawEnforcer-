"""Referee script 1: recompute chi2 from stored vectors with an independent driver; Hermiticity; arg det;
parameter counts (Jacobian rank); PT-Z solution counts; the lepton-conjugation mirror."""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
import pt_models as P
import numpy as np
T = P.T
np.set_printoptions(linewidth=200)

data = {o: T.data_at(T.MR, o, 'SK', None, True) for o in ('NO', 'IO')}


def my_chi2(model, x, ordr):
    """own driver: engine's observables(), own pulls"""
    obs, ext = model.observables(np.asarray(x, float)[None, :], ordr)
    d = data[ordr]
    pull = (obs[0] - d['vals']) / d['sig']
    k = T.K_CKM_DELTA
    dd = (obs[0, k] - d['vals'][k] + math.pi) % (2 * math.pi) - math.pi
    pull[k] = dd / d['sig'][k]
    RK = d['run']['R_kappa']
    return float(np.sum(pull ** 2)), pull, ext, RK


def load(name):
    return [json.loads(l) for l in open(W / name, encoding='utf-8')]


print('=== A. chi2 recomputation for every stored fit (all jobs, all top-20) ===')
worst_abs = 0.0
for fn in ('pt_jobs.jsonl', 'pt_jobs_posthoc.jsonl', 'pth_jobs.jsonl', 'pta_jobs.jsonl', 'ptz_jobs.jsonl'):
    for q in load(fn):
        model = P.PTModel(premise=q['premise'], form='V2')
        devs, herm, th, viol = [], [], [], []
        for r in q['top']:
            c2, pull, ext, RK = my_chi2(model, r['x'], q['ordering'])
            devs.append(abs(c2 - r['chi2']) / max(1e-12, abs(r['chi2'])) if r['chi2'] > 1e-6 else abs(c2 - r['chi2']))
            mm = ext['mm']
            hm = max(float(np.abs(mm[k][0] - mm[k][0].conj().T).max() / np.abs(mm[k][0]).max())
                     for k in ('Mu', 'Md', 'Me', 'MD'))
            herm.append(hm)
            th.append(float(np.angle(np.linalg.det(mm['Mu'][0]) * np.linalg.det(mm['Md'][0]))))
            viol.append(float(ext['viol'][0]))
        c0, _, _, _ = my_chi2(model, q['top'][0]['x'], q['ordering'])
        th = np.array(th)
        d0 = np.minimum(np.abs(th), np.abs(np.abs(th) - math.pi))
        print(f"{fn:22s} {q['premise']:5s} {q['ordering']} {q['seed']} {q['label']:10s} stored chi2 {q['chi2']:.6g} "
              f"mine {c0:.6g} | max dev over top-{len(q['top'])}: {max(devs):.1e} | non-Hermiticity max {max(herm):.1e} "
              f"| dist(theta_tree,{{0,pi}}) max {d0.max():.1e} | |theta| range {np.abs(th).min():.3g}-{np.abs(th).max():.3g}"
              f" | viol max {max(viol):.1e}")

print()
print('=== B. parameter counts: rank of d(Mu,Md,Me,MD,mlight)/dX at random points ===')
rng = np.random.default_rng(11)
for prem in ('Mb', 'Ma', 'CP', 'CPx0', 'H', 'HA', 'HZ'):
    model = P.PTModel(premise=prem, form='V2')
    ranks = []
    for _ in range(6):
        x = np.empty(33)
        x[0:3] = rng.uniform(-6, 2, 3)
        x[3:15] = rng.uniform(-14, 14, 12)
        x[15] = rng.uniform(1, 5); x[16] = rng.uniform(-3, 3)
        x[17:19] = rng.uniform(-3, 3, 2)
        x[19:21] = rng.uniform(-2, 2, 2)
        x[21:27] = rng.uniform(-14, 14, 6)
        x[27:33] = rng.uniform(-3, 3, 6)

        def flat(xx):
            mm = model.matrices(xx[None, :])
            v = np.concatenate([mm[k][0].ravel() for k in ('Mu', 'Md', 'Me', 'MD', 'mlight')])
            sc = np.concatenate([np.full(9, np.abs(mm[k][0]).max()) for k in ('Mu', 'Md', 'Me', 'MD', 'mlight')])
            v = v / sc
            return np.concatenate([v.real, v.imag])
        J = []
        for i in range(33):
            e = np.zeros(33); e[i] = 1e-6
            J.append((flat(x + e) - flat(x - e)) / 2e-6)
        J = np.array(J).T
        s = np.linalg.svd(J, compute_uv=False)
        ranks.append(int(np.sum(s > 1e-7 * s[0])))
    print(f"   premise {prem:5s}: Jacobian rank at 6 random points {ranks}")
print('   (note stated counts: Mb 29, Ma 23, CP 24, CPx 23, H 19, HA 16, HZ 18)')

print()
print('=== C. PT-Z2: distinct solutions and ALLOWED, from ptz_jobs.jsonl (my own implementation of PROTOCOL_PTZ) ===')
D3 = {'NO': (124.0, 364.0), 'IO': (201.0, 335.0)}
MLMAX = {'NO': 0.023, 'IO': 0.024}
sv = lambda M: float(np.linalg.svd(M, compute_uv=False)[0])


def in_range(d, lo, hi):
    d = d % 360.0
    return any(lo <= d + 360 * k <= hi for k in (-1, 0, 1))


def completion(mm):
    g = {k: mm[k][0] for k in ('Mu', 'Md', 'Me', 'MD', 'H', 'F', 'G')}
    rr, ss, v126 = float(np.real(mm['r'][0])), float(np.real(mm['s'][0])), float(mm['v126'][0])
    Ad, Bd = (3 * g['Md'] + g['Me']) / 4, (g['Md'] - g['Me']) / 4
    Au, Bu = (3 * g['Mu'] + g['MD']) / 4, (g['Mu'] - g['MD']) / 4
    room = T.VH ** 2 - v126 ** 2 * (1 + (rr * ss) ** 2)
    if room <= 0:
        return None
    kd = math.sqrt(room / (1 + rr ** 2))
    ys = [sv(Ad / kd), sv(Au / (abs(rr) * kd)), sv(Bd / v126), sv(Bu / (abs(rr * ss) * v126)), sv(g['F'] / v126)]
    Gp = g['G'].imag
    i0 = float(np.real(np.trace(g['F'] @ g['F'] @ (g['H'] @ Gp - Gp @ g['H']))))
    i0n = i0 / (sv(g['F']) ** 2 * sv(g['H']) * max(sv(Gp), 1e-300))
    return dict(ys=ys, i0n=i0n, rr=rr, ss=ss, v126=v126, kd=kd)


tot = {'NO': [0, 0], 'IO': [0, 0]}
allsol = {'NO': [], 'IO': []}
for q in load('ptz_jobs.jsonl') + [z for z in load('pta_jobs.jsonl') if z['premise'] == 'HZ']:
    model = P.PTModel(premise='HZ', form='V2')
    sols = []
    nclip = 0
    for r in sorted(q['top'], key=lambda r: r['chi2']):
        if T.fit_label(r['chi2'], r['max_pull']) == 'POOR':
            continue
        x = np.asarray(r['x'])
        Xc = model._constrain(x)[0]
        clipped = abs(Xc[22] - model.lb[22]) < 1e-9 or abs(Xc[22] - model.ub[22]) < 1e-9
        nclip += clipped
        ml, dl = r['m_lightest_eV'], r['delta_pmns_deg'] % 360
        if any(abs(ml - s['ml']) <= 0.05 * max(ml, s['ml']) and
               abs((dl - s['dl'] + 180) % 360 - 180) <= 10 for s in sols):
            continue
        mm = model.matrices(x[None, :])
        c = completion(mm)
        why = []
        if not in_range(dl, *D3[q['ordering']]):
            why.append('phase')
        if ml > MLMAX[q['ordering']]:
            why.append('mass')
        if c is None:
            why.append('no completion')
        elif max(c['ys']) > T.YUK_PERT:
            why.append('Yukawa')
        if c is not None and abs(c['i0n']) > 1e-9:
            why.append('I0 not zero')
        mirror_ok = in_range(-dl, *D3[q['ordering']])
        sols.append(dict(ml=ml, dl=dl, chi2=r['chi2'], why=why, ymax=max(c['ys']) if c else float('nan'),
                         mirror_ok=mirror_ok, seed=q['seed'], mbb=r['mbb_eV'], heavy=r['heavy_masses_GeV'], x=x,
                         r=c['rr'] if c else None))
    na = sum(1 for s in sols if not s['why'])
    src = 'PTZ2' if q['seed'] >= 9503 else 'PT-Z(sec 9)'
    print(f"  {src} HZ-{q['ordering']} seed {q['seed']} ({q['label']}): non-POOR in top-20 "
          f"{sum(T.fit_label(r['chi2'], r['max_pull']) != 'POOR' for r in q['top'])}, distinct {len(sols)}, "
          f"ALLOWED {na}, clipped {nclip}")
    for s in sols:
        print(f"      chi2 {s['chi2']:.3g} ml {s['ml']:.3e} delta {s['dl']:.0f} ymax {s['ymax']:.2f} r {s['r']:.1f} -> "
              f"{'ALLOWED' if not s['why'] else ';'.join(s['why'])}"
              f"{'' if not s['why'] or s['why'] != ['phase'] else '   [mirror delta %.0f in range: %s]' % ((-s['dl']) % 360, s['mirror_ok'])}")
    if q['seed'] >= 9503:
        tot[q['ordering']][0] += len(sols); tot[q['ordering']][1] += na
        allsol[q['ordering']] += sols
print('  totals (PT-Z2 jobs only):', tot)
for o in ('NO', 'IO'):
    # cross-job duplicates: same ml within 5 % and delta within 10 deg, or delta mirrored
    S = allsol[o]
    uniq, uniq_m = [], []
    for s in S:
        if not any(abs(s['ml'] - u['ml']) <= 0.05 * max(s['ml'], u['ml']) and abs((s['dl'] - u['dl'] + 180) % 360 - 180) <= 10
                   for u in uniq):
            uniq.append(s)
        if not any(abs(s['ml'] - u['ml']) <= 0.05 * max(s['ml'], u['ml']) and
                   min(abs((s['dl'] - u['dl'] + 180) % 360 - 180), abs((s['dl'] + u['dl'] + 180) % 360 - 180)) <= 10
                   for u in uniq_m):
            uniq_m.append(s)
    al = [s for s in S if not s['why']]
    only_phase = [s for s in S if s['why'] == ['phase']]
    print(f"  {o}: listed {len(S)}; distinct across jobs {len(uniq)}; distinct up to the lepton mirror {len(uniq_m)}; "
          f"ALLOWED {len(al)}; failing on phase alone {len(only_phase)}, of which mirror inside 3 sigma "
          f"{sum(s['mirror_ok'] for s in only_phase)}")
    if al:
        print(f"     ALLOWED: ml {min(s['ml'] for s in al):.2e}-{max(s['ml'] for s in al):.2e}, mbb "
              f"{min(s['mbb'] for s in al):.1e}-{max(s['mbb'] for s in al):.1e}, delta {sorted(round(s['dl']) for s in al)}, "
              f"lightest heavy {min(min(s['heavy']) for s in al):.1e}-{max(min(s['heavy']) for s in al):.1e}; "
              f"chi2 {min(s['chi2'] for s in al):.1e}-{max(s['chi2'] for s in al):.2f}; "
              f"exact (chi2<1e-6): {[(s['seed'], round(s['dl'])) for s in al if s['chi2'] < 1e-6]}")

print()
print('=== D. the lepton-conjugation mirror: t_e -> -t_e, t_D -> -t_D (coordinates 29, 31) ===')
for fn, prem, seed in (('pta_jobs.jsonl', 'HZ', 9501), ('ptz_jobs.jsonl', 'HZ', 9505), ('pth_jobs.jsonl', 'H', 9101),
                       ('pth_jobs.jsonl', 'H', 9201)):
    q = next(z for z in load(fn) if z['premise'] == prem and z['seed'] == seed)
    model = P.PTModel(premise=prem, form='V2')
    x = np.asarray(q['top'][0]['x'], float)
    c2, pull, ext, RK = my_chi2(model, x, q['ordering'])
    xm = x.copy(); xm[29] = -xm[29]; xm[31] = -xm[31]
    c2m, pullm, extm, _ = my_chi2(model, xm, q['ordering'])
    d1, d2 = math.degrees(ext['dpmns'][0]) % 360, math.degrees(extm['dpmns'][0]) % 360
    ml1 = float(np.min(ext['mnu'][0]) / RK * 1e9); ml2 = float(np.min(extm['mnu'][0]) / RK * 1e9)
    cm = completion(extm['mm'])
    print(f"  {prem}-{q['ordering']} seed {seed}: chi2 {c2:.3g} -> mirror {c2m:.3g}; delta_PMNS {d1:.2f} -> {d2:.2f} deg; "
          f"m_lightest {ml1:.4e} -> {ml2:.4e} eV; m_bb {ext['mbb'][0] / RK * 1e9:.3e} -> {extm['mbb'][0] / RK * 1e9:.3e}; "
          f"max|pull| {np.abs(pullm).max():.2e}; viol {float(extm['viol'][0]):.1e}; I0n {cm['i0n']:.1e}; "
          f"ymax {max(cm['ys']):.2f}; in NuFIT 3 sigma: {in_range(d2, *D3[q['ordering']])}")
