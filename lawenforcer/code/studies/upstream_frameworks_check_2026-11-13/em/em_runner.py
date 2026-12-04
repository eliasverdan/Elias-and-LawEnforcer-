"""Test EM: runner for the E1 variants not completed by em_main.py / em_main_part2.py / em_supp.py, which were stopped by
hand while inside angle-averaged variants (each objective evaluation costs 7 single-angle evaluations; with four
processes sharing the machine one averaged variant had not finished after more than an hour).
Usage: python -E em_runner.py <declared|supp> <C1|C2> <P1|P2> [N for single-angle variants, default 1024]
 - declared: the protocol's 10 starts (lam = 0, the E2 minimiser if it exists, random N(0, 2^2)), box 100.
 - supp: the 5 structured starts of EM_PROTOCOL_CORRECTIONS.txt C2, box 1e4.
REDUCTION (protocol section 5 allows it, stated here): for the angle-averaged variants ('avg') the optimisation and
replication samples are N = 256 instead of 1024 (same seeds); the evaluation sample stays N = 2048. Single-angle
variants are unchanged (1024 / 2048 / 1024). Variants already present with status ok in the earlier result files of
the same mode are skipped. The solver code is the same as in em_main.py / em_supp.py.
Output: em_run_<mode>_<ch>_<gp>.json and stdout.
"""
import glob, json, sys, time
import numpy as np
import em_lib as L
import em_solve as S

mode, ch, gp = sys.argv[1:4]
T0 = time.time()
N_EVAL = 2048
rng = np.random.default_rng({'declared': 2026111380, 'supp': 2026111390}[mode] + {'C1': 0, 'C2': 1}[ch] + {'P1': 0, 'P2': 2}[gp])
NS = int(sys.argv[4]) if len(sys.argv) > 4 else 1024      # optional reduced N for single-angle variants (stated in the report)
SFX = f'_n{NS}' if NS != 1024 else ''
OUT = f'em_run_{mode}_{ch}_{gp}{SFX}.json'
BOX = 100.0 if mode == 'declared' else 1e4


class FastEngine:                                  # copied from em_main.py
    def __init__(self, e):
        self.e = e; self.n = e.n; self.d = e.d
        self.Wf = e.W.reshape(e.n, e.W.shape[1], e.d * e.d)

    def per_sample(self, x):
        return self.e.per_sample(x)

    def val_grad(self, x):
        d, n = self.d, self.n
        A = np.tensordot(self.Wf, x, axes=([1], [0])).reshape(n, d, d)
        Ah = A.conj().transpose(0, 2, 1)
        AhA = Ah @ A
        N2 = np.einsum('sii->s', AhA).real
        N4 = (AhA.real ** 2 + AhA.imag ** 2).sum(axis=(1, 2))
        C = (A @ AhA).reshape(n, d * d, 1)
        dN4 = 4.0 * (self.Wf @ C.conj())[:, :, 0].real
        dN2 = 2.0 * (self.Wf @ A.conj().reshape(n, d * d, 1))[:, :, 0].real
        f = d / (d - 1.0) * (1.0 - N4 / N2 ** 2)
        g = -d / (d - 1.0) * (dN4 / (N2 ** 2)[:, None] - 2.0 * (N4 / N2 ** 3)[:, None] * dN2)
        return f.mean(), g.mean(axis=0)


def fast(ch, which, n):
    return FastEngine(S.engine(ch, which, n))


def load(files):
    d = {}
    for fn in files:
        try:
            d.update({k: v for k, v in json.load(open(fn))['variants'].items() if v.get('status') == 'ok'})
        except Exception as ex:
            print('could not read', fn, ex)
    return d


DECF = ['em_main_results.json', 'em_main_part2_results.json'] + sorted(glob.glob('em_run_declared_*.json'))
SUPF = ['em_supp_results_C1.json', 'em_supp_results_C2.json'] + sorted(glob.glob('em_run_supp_*.json'))
DEC = load(DECF)
DONE = DEC if mode == 'declared' else load(SUPF)
E2RES = json.load(open('em_main_results.json'))['variants']
F = S.ST['F']
cuts = [np.vstack([np.load(fn) for fn in glob.glob('em_*cuts*.npy')] + [S.ST['hull']])]
results = {'meta': {'mode': mode, 'box': BOX, 'N_OPT': {'single': 1024, 'avg': 256}, 'N_EVAL': N_EVAL}, 'variants': {}}
ANGLE_SPECS = [(f'{c:+.1f}', [c]) for c in L.COS_GRID] + [('avg', list(L.COS_GRID))]
g4, gR = L.G_POINTS[gp]; rr = gR / g4; r2 = rr * rr
pj = lambda v: v - S.ETA_A * (S.ETA_A @ v) / (S.ETA_A @ S.ETA_A)

for aname, angles in ANGLE_SPECS:
    key = f'{ch}|E1|{gp}|{aname}'
    if key in DONE:
        print(f'{key:18s} already done, skipped', flush=True)
        continue
    t0 = time.time()
    n_opt = 256 if aname == 'avg' else NS
    f = S.make_obj('E1', ch, angles, 1.0, rr, fast(ch, 'opt', n_opt))
    dec = DEC.get(key, {})
    if mode == 'declared':
        e2 = E2RES.get(f'{ch}|E2|{gp}|{aname}', {})
        le2 = [np.array(e2['free']['lam'])] if 'free' in e2 else []
        starts = [np.zeros(5)] + le2 + list(rng.normal(size=(9 - len(le2), 5)) * 2.0)
    else:
        if ch == 'C1':
            k = float(np.mean([L.a_t(c) - c for c in angles])); c1, c3 = -k, -2 * k * r2
        else:
            k = float(np.mean([L.a_t(c) + L.b_u(c) for c in angles])); c1, c3 = k, 2 * k * r2
        base = c1 * F[:, 1] + c3 * F[:, 2]
        gmin = max(0.0, float(np.max(-(cuts[0] @ base))))
        starts = [base + (gmin + m * k) * F[:, 0] for m in (0.5, 1.5, 5.0, 15.0, 50.0)]
    free = S.solve(f, cuts[0], starts, rng, tol_same=1e-7, box=BOX)
    rec = {'status': free['status'], 'n_opt': n_opt}
    if free['status'] != 'ok':
        results['variants'][key] = rec
        print(f'{key:18s} status: {free["status"]}', flush=True)
        json.dump(results, open(OUT, 'w'), indent=1); continue
    cuts[0] = free['cuts']
    lam = free['lam']
    if mode == 'declared':
        cstarts = [pj(lam), np.zeros(5)] + [pj(v) for v in rng.normal(size=(4, 5)) * 2.0]
    else:
        cstarts = [pj(lam), pj(starts[1]), pj(starts[3])]
        if 'lam' in dec.get('con', {}):
            cstarts.append(np.array(dec['con']['lam']))
        if 'lam' in dec.get('free', {}):
            cstarts.append(pj(np.array(dec['free']['lam'])))
    con = S.solve(f, cuts[0], cstarts, rng, eq=S.ETA_A, tol_same=1e-7, box=BOX)
    rec.update({'free': {**S.describe(lam), 'val_opt': free['val'], 'n_same': free['n_same'], 'n_starts': free['n_starts'],
                         'n_feasible': free['n_feasible'], 'bb_min': free['bb_min'], 'on_box': free['on_box'],
                         'on_bb_boundary': free['on_bb_boundary'], 'cut_rounds': free['rounds'],
                         'mins': [{'val': m['val'], 'count': m['count'], **S.describe(m['lam'])} for m in free['mins']]},
                'gauge_only_opt': float(f(np.zeros(5))[0])})
    ev = fast(ch, 'eval', N_EVAL)
    pm = S.per_sample(ch, angles, 1.0, rr, lam, ev)
    p0 = S.per_sample(ch, angles, 1.0, rr, np.zeros(5), ev)
    rec['free']['val_eval'] = [float(pm.mean()), float(pm.std() / np.sqrt(len(pm)))]
    rec['gauge_only_eval'] = [float(p0.mean()), float(p0.std() / np.sqrt(len(p0)))]
    if con['status'] == 'ok':
        cuts[0] = con['cuts']
        rec['con'] = {**S.describe(con['lam']), 'val_opt': con['val'], 'n_same': con['n_same'], 'n_starts': con['n_starts'],
                      'bb_min': con['bb_min'], 'on_box': con['on_box'], 'on_bb_boundary': con['on_bb_boundary'],
                      'mins': [{'val': m['val'], 'count': m['count'], **S.describe(m['lam'])} for m in con['mins']]}
        rec['depth_opt'] = con['val'] - free['val']
        pc = S.per_sample(ch, angles, 1.0, rr, con['lam'], ev)
        dd = pc - pm
        rec['con']['val_eval'] = [float(pc.mean()), float(pc.std() / np.sqrt(len(pc)))]
        rec['depth_eval'] = [float(dd.mean()), float(dd.std() / np.sqrt(len(dd)))]
    else:
        rec['con'] = {'status': con['status']}
    fr = S.make_obj('E1', ch, angles, 1.0, rr, fast(ch, 'rep', n_opt))
    r = S.slsqp(fr, cuts[0], lam, box=BOX)
    rec['rep'] = {**S.describe(r.x), 'val': float(r.fun), 'd_eta_A': float(abs(S.ETA_A @ r.x - S.ETA_A @ lam)),
                  'd_eta_B': float(abs(S.ETA_B @ r.x - S.ETA_B @ lam)), 'feasible': bool((cuts[0] @ r.x).min() > -1e-8)}
    rec['seconds'] = time.time() - t0
    results['variants'][key] = rec
    fr_ = rec['free']
    print(f"{key:18s} [{mode}] min {fr_['val_opt']:.6f} (gauge only {rec['gauge_only_opt']:.6f}) eta_A {fr_['eta_A']:+.5f} "
          f"eta_B {fr_['eta_B']:+.5f} gam {fr_['gam_c1_c3_c13_c5'][0]:.2f} same {fr_['n_same']}/{fr_['n_starts']} nmin {len(fr_['mins'])} "
          f"bbmin {fr_['bb_min']:+.1e} box {fr_['on_box']} "
          + (f"depth_eval {rec['depth_eval'][0]:.3e}+-{rec['depth_eval'][1]:.1e} " if 'depth_eval' in rec else 'con: ' + str(rec['con'].get('status')) + ' ')
          + f"d_eta {rec['rep']['d_eta_A']:.1e} [{rec['seconds']:.0f} s, total {time.time() - T0:.0f} s]", flush=True)
    json.dump(results, open(OUT, 'w'), indent=1)
np.save(f'em_run_cuts_{mode}_{ch}_{gp}{SFX}.npy', cuts[0])
print(f'done ({time.time() - T0:.0f} s)')
