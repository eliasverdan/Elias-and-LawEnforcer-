"""GL-EB E-3 (decisive run; protocol ../working/GLEB_PROTOCOL.txt s.3.3): the strong limit in the charged sector, at the
headline point H* (selection rule s.3.3, from out/E2_P*.jsonl).
Usage: python gleb_e3.py <part>
  part LN   : (a) lambda_N in {1e3, 1e5} at H*'s direction, amplitude re-solved, full record -> out/E3_LN.jsonl
  part ATT  : (b) the attractor test: E(m_R) for all 108 single charged invariants (lambda_N 1e4), 8 random directions
              and H*'s direction (lambda_N 1e3, 1e4, 1e5); overlaps; singular values -> out/E3_ATT.json
  part ONE  : (c) one-amplitude directions: the 7 real E-feeding single invariants, both signs (GL-HE stage B at B1):
              linear screen of RG on 40 amplitudes, exact refinement of sign changes, full record -> out/E3_ONE.jsonl
Printed output gleb_e3_<part>_run<N>_output.txt."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gleb_lib as EB
HASH = EB.assert_frozen()
EB.AMP_XTOL = EB.AMP_XTOL_D2     # D2 (protocol): amplitude brentq xtol 1e-7 in E-3 and E-4
log = EB.log
part = sys.argv[1]
OUT = HERE / 'out'
Hrec = EB.headline(OUT)
log(f'GL-EB E-3 {part}; protocol {HASH[:16]}; headline H*: {Hrec["point"]} {Hrec["kind"]} tan b target '
    f'{Hrec["tb_target"]} -> {EB.summary(Hrec["rec"])}')
k = {'P1': 0, 'P2': 1}[Hrec['point']]
name, lab, st, Lb, sig = EB.corner_points()[k]
CT = EB.Controlled()
n = EB.NN
bhat = np.zeros(EB.KTOT - n)
for j, v in zip(CT.SUB, Hrec['bhat']):
    bhat[j - n] = v
aH = Hrec['rec']['a']; yH, sH = Hrec['rec']['y'], Hrec['rec']['s']

if part == 'LN':
    fout = open(OUT / 'E3_LN.jsonl', 'a', encoding='utf-8')
    for lN in (1e3, 1e5):
        t0 = time.time()
        ac = aH * (lN / EB.LN) ** (3 / 64)
        rec = EB.solve_direction(CT, st, Lb, lN, bhat, sig, yH, sH, a_center=ac, logf=log)
        line = dict(lN=lN, a_center=ac, rec=rec, a_H=aH, sec=time.time() - t0)
        fout.write(json.dumps(EB.clean(line)) + '\n'); fout.flush()
        log(f'  lambda_N {lN:.0e}: {EB.summary(rec)} ({time.time() - t0:.0f} s)')

elif part == 'ATT':
    t0 = time.time()
    res = dict(point=Hrec['point'], y=yH, s=sH, Lb=Lb)
    r0 = CT.evaluate(st, Lb, CT.c0(EB.LN), yH, sH, want_gw=False)
    E0 = np.asarray(r0['E']).reshape(-1)
    single = np.zeros((4, EB.KTOT - n), complex)
    for i in range(EB.KTOT - n):
        b = np.zeros(EB.KTOT - n); b[i] = EB.EPSJ
        Ei, _ = CT.E_of_b(st, Lb, EB.LN, yH, sH, b)
        single[:, i] = (Ei.reshape(-1) - E0) / EB.EPSJ
        if i % 20 == 0:
            log(f'  single {i + n}: |E|/b {np.linalg.norm(single[:, i]):.4e} ({time.time() - t0:.0f} s)')
    res['E0_at_zero_b'] = float(np.abs(E0).max())
    res['single'] = single
    Jr = np.concatenate([single.real, single.imag], axis=0)
    res['J108_sv'] = np.linalg.svd(Jr, compute_uv=False).tolist()
    rng = np.random.default_rng(EB.ATTR_SEED)
    dirs = [('H*', bhat / np.linalg.norm(bhat))] + [(f'rand{q}', v / np.linalg.norm(v)) for q, v in
                                                     enumerate(rng.normal(size=(EB.ATTR_NRAND, EB.KTOT - n)))]
    pats = {}
    for lN in EB.LN_SET:
        rz = CT.evaluate(st, Lb, CT.c0(lN), yH, sH, want_gw=False)
        Ez = np.asarray(rz['E']).reshape(-1)
        for nm, v in dirs:
            Eb, _ = CT.E_of_b(st, Lb, lN, yH, sH, EB.EPSJ * v)
            pats[(nm, lN)] = (Eb.reshape(-1) - Ez) / EB.EPSJ
        log(f'  directions at lambda_N {lN:.0e} done ({time.time() - t0:.0f} s)')
    res['dirs'] = {nm: v.tolist() for nm, v in dirs}
    res['patterns'] = {f'{nm}|{lN:.0e}': p for (nm, lN), p in pats.items()}
    # the linear prediction check: E(H*) = single @ bhat_normalised at lambda_N = 1e4
    res['linear_check'] = float(np.linalg.norm(single @ dirs[0][1] - pats[('H*', 1e4)]) / np.linalg.norm(pats[('H*', 1e4)]))

    def ov(a, b):
        return float(abs(np.vdot(a, b)) / (np.linalg.norm(a) * np.linalg.norm(b)))
    norms = np.linalg.norm(single, axis=0)
    feed = [i for i in range(EB.KTOT - n) if norms[i] >= EB.ATTR_FEED * norms.max()]
    res['feeding_singles'] = [int(i + n) for i in feed]
    for lN in EB.LN_SET:
        S_ = [pats[(nm, lN)] for nm, _ in dirs]
        if lN == 1e4:
            S_ += [single[:, i] for i in feed]
        O = [ov(a, b) for i_, a in enumerate(S_) for b in S_[i_ + 1:]]
        res[f'overlap_min_{lN:.0e}'] = float(min(O)); res[f'overlap_median_{lN:.0e}'] = float(np.median(O))
        res[f'nset_{lN:.0e}'] = len(S_)
    res['pattern_convergence'] = {nm: dict(ov_1e3_1e4=ov(pats[(nm, 1e3)], pats[(nm, 1e4)]),
                                           ov_1e5_1e4=ov(pats[(nm, 1e5)], pats[(nm, 1e4)]),
                                           ratio_1e5_1e4=float(np.linalg.norm(pats[(nm, 1e5)]) / np.linalg.norm(pats[(nm, 1e4)])),
                                           ratio_1e4_1e3=float(np.linalg.norm(pats[(nm, 1e4)]) / np.linalg.norm(pats[(nm, 1e3)])))
                                  for nm, _ in dirs}
    res['ATTRACTOR'] = bool(res['overlap_min_1e+04'] >= EB.ATTR_OVERLAP and res['overlap_min_1e+05'] >= EB.ATTR_OVERLAP)
    res['sec'] = time.time() - t0
    json.dump(EB.clean(res), open(OUT / 'E3_ATT.json', 'w'), indent=1)
    log('  ATT', {k_: res[k_] for k_ in res if k_.startswith('overlap') or k_ in ('ATTRACTOR', 'linear_check', 'J108_sv')})
    log('  pattern convergence', res['pattern_convergence'])

elif part == 'ONE':
    fout = open(OUT / 'E3_ONE.jsonl', 'a', encoding='utf-8')
    rsp = CT.response(st, Lb, EB.LN, yH, sH, CT.JSET, eps=EB.EPSJ, full_dc=True)
    J, D = rsp['J'], rsp['D']; cm0 = np.asarray(rsp['r0']['c_m'])
    EH = Hrec['rec']['Enorm']
    for i, j in enumerate(CT.JSET):
        for sg in (1, -1):
            t0 = time.time()
            a0 = EH / max(np.linalg.norm(J[:, i]), 1e-12)
            amps = sg * a0 * np.geomspace(0.05, 20, 40)
            scr = []
            for a in amps:
                c = cm0 + a * D[:, i]
                Mu, Md, Em, _ = EB.VE.M4_parts(CT.R, c)
                lf = EB.light_fit(Mu, Md, Em, sig, st.yt, st.yb, st.ytau)
                scr.append((float(a), lf['RG'], lf['y'], lf['s'], lf['Enorm']))
            roots = [(a1, a2) for (a1, g1, *_), (a2, g2, *_) in zip(scr[:-1], scr[1:])
                     if np.isfinite(g1) and np.isfinite(g2) and g1 * g2 < 0]
            # D4: refine only sign changes whose two screen ends lie in the fit domain (0 < y < 3.5, |s| < 3.5); a
            # sign change across a pole of the fit (y -> infinity, then a sign flip of y) is recorded, not refined
            inside = lambda p: 0 < p[2] < 3.5 and abs(p[3]) < 3.5
            real = [(a1, a2) for (a1, g1, y1, s1, *_), (a2, g2, y2, s2, *_) in zip(scr[:-1], scr[1:])
                    if np.isfinite(g1) and np.isfinite(g2) and g1 * g2 < 0 and inside((a1, g1, y1, s1)) and inside((a2, g2, y2, s2))]
            line = dict(j=j, sign=sg, a0=a0, screen=scr, roots_screen=roots, roots_in_domain=real, recs=[])
            for (a1, a2) in (real if EB.D4_ONE_FILTER else roots)[:3]:
                lo, hi = (a1, a2) if abs(a1) < abs(a2) else (a2, a1)
                bd = np.zeros(EB.KTOT - n); bd[j - n] = 1.0
                mid = 0.5 * (a1 + a2)
                rec = EB.solve_direction(CT, st, Lb, EB.LN, sg * bd, sig, yH, sH, a_center=abs(mid), logf=log)
                line['recs'].append(rec)
                log(f'  ONE j {j} sign {sg}: {EB.summary(rec)}')
            line['sec'] = time.time() - t0
            fout.write(json.dumps(EB.clean(line)) + '\n'); fout.flush()
            log(f'  ONE j {j} sign {sg}: {len(roots)} screen sign changes ({time.time() - t0:.0f} s)')
log('done')
