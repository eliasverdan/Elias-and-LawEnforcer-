"""Test EM main run (EM_PROTOCOL.txt sections 5, 7). Output: em_main_log.txt (stdout), em_main_results.json (rewritten
after every variant, so partial results survive)."""
import json, sys, time
import numpy as np
import em_lib as L
import em_solve as S

T0 = time.time()
N_OPT, N_EVAL, N_REP = 1024, 2048, 1024
rng = np.random.default_rng(2026111350)
D = L.D


class FastEngine:
    """Same mathematics as em_lib.E1Engine.val_grad, with BLAS matmul; checked against it below."""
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


# engine equivalence check
_e = S.engine('C1', 'opt', N_OPT); _f = FastEngine(_e)
_x = L.xvec('C1', 0.3, 1.0, 0.9, rng.normal(size=5))
_a, _b = _e.val_grad(_x), _f.val_grad(_x)
print(f'fast engine against em_lib.E1Engine: value diff {abs(_a[0] - _b[0]):.1e}, gradient diff {np.abs(_a[1] - _b[1]).max():.1e}', flush=True)
assert abs(_a[0] - _b[0]) < 1e-12 and np.abs(_a[1] - _b[1]).max() < 1e-12
_t = time.time(); [_f.val_grad(_x) for _ in range(5)]; print(f'time per E1 value+gradient at N = {N_OPT}: {(time.time() - _t) / 5 * 1e3:.0f} ms', flush=True)

results = {'meta': {'N_OPT': N_OPT, 'N_EVAL': N_EVAL, 'N_REP': N_REP, 'cos_grid': L.COS_GRID, 'g_points': L.G_POINTS,
                    'protocol_sha256': open('EM_PROTOCOL.sha256').read().split()[0]}, 'variants': {}, 'scan': {}}
cuts = [np.array(S.ST['hull'])]
ANGLE_SPECS = [(f'{c:+.1f}', [c]) for c in L.COS_GRID] + [('avg', list(L.COS_GRID))]


def units(gp):
    g4, gR = L.G_POINTS[gp]
    return 1.0, gR / g4                       # couplings in units of g4 (lam in units of g4^2)


def run_variant(ch, meas, gp, aname, angles, lam_e2=None):
    key = f'{ch}|{meas}|{gp}|{aname}'
    g4, gR = units(gp)
    t0 = time.time()
    eng = fast(ch, 'opt', N_OPT) if meas == 'E1' else None
    f = S.make_obj(meas, ch, angles, g4, gR, eng)
    tol = 1e-7 if meas == 'E1' else 1e-10
    starts = [np.zeros(5)] + ([lam_e2] if lam_e2 is not None else []) + list(rng.normal(size=(8, 5)) * 2.0)
    free = S.solve(f, cuts[0], starts, rng, tol_same=tol)
    rec = {'status': free['status']}
    if free['status'] != 'ok':
        results['variants'][key] = rec; return rec
    cuts[0] = free['cuts']
    lam = free['lam']
    proj = lam - S.ETA_A * (S.ETA_A @ lam) / (S.ETA_A @ S.ETA_A)
    cstarts = [proj, np.zeros(5)] + [v - S.ETA_A * (S.ETA_A @ v) / (S.ETA_A @ S.ETA_A) for v in rng.normal(size=(4, 5)) * 2.0]
    con = S.solve(f, cuts[0], cstarts, rng, eq=S.ETA_A, tol_same=tol)
    rec.update({'free': {**S.describe(lam), 'val_opt': free['val'], 'n_same': free['n_same'], 'n_starts': free['n_starts'],
                         'n_feasible': free['n_feasible'], 'bb_min': free['bb_min'], 'on_box': free['on_box'],
                         'on_bb_boundary': free['on_bb_boundary'], 'cut_rounds': free['rounds'],
                         'mins': [{'val': m['val'], 'count': m['count'], **S.describe(m['lam'])} for m in free['mins']]},
                'gauge_only_opt': float(f(np.zeros(5))[0])})
    if con['status'] == 'ok':
        cuts[0] = con['cuts']
        rec['con'] = {**S.describe(con['lam']), 'val_opt': con['val'], 'n_same': con['n_same'], 'n_starts': con['n_starts'],
                      'bb_min': con['bb_min'], 'on_box': con['on_box'], 'on_bb_boundary': con['on_bb_boundary'],
                      'mins': [{'val': m['val'], 'count': m['count'], **S.describe(m['lam'])} for m in con['mins']]}
        rec['depth_opt'] = con['val'] - free['val']
    else:
        rec['con'] = {'status': con['status']}
    if meas == 'E1':
        ev = fast(ch, 'eval', N_EVAL)
        pm = S.per_sample(ch, angles, g4, gR, lam, ev)
        p0 = S.per_sample(ch, angles, g4, gR, np.zeros(5), ev)
        rec['free']['val_eval'] = [float(pm.mean()), float(pm.std() / np.sqrt(len(pm)))]
        rec['gauge_only_eval'] = [float(p0.mean()), float(p0.std() / np.sqrt(len(p0)))]
        dd = p0 - pm
        rec['gain_vs_gauge_only_eval'] = [float(dd.mean()), float(dd.std() / np.sqrt(len(dd)))]
        if con['status'] == 'ok':
            pc = S.per_sample(ch, angles, g4, gR, con['lam'], ev)
            dd = pc - pm
            rec['con']['val_eval'] = [float(pc.mean()), float(pc.std() / np.sqrt(len(pc)))]
            rec['depth_eval'] = [float(dd.mean()), float(dd.std() / np.sqrt(len(dd)))]
        fr = S.make_obj(meas, ch, angles, g4, gR, fast(ch, 'rep', N_REP))
        r = S.slsqp(fr, cuts[0], lam)
        rec['rep'] = {**S.describe(r.x), 'val': float(r.fun), 'd_eta_A': float(abs(S.ETA_A @ r.x - S.ETA_A @ lam)),
                      'd_eta_B': float(abs(S.ETA_B @ r.x - S.ETA_B @ lam)), 'feasible': bool((cuts[0] @ r.x).min() > -1e-8)}
    rec['seconds'] = time.time() - t0
    results['variants'][key] = rec
    fr_ = rec['free']
    print(f"{key:18s} min {fr_['val_opt']:.6f} (gauge only {rec['gauge_only_opt']:.6f}) eta_A {fr_['eta_A']:+.5f} eta_B {fr_['eta_B']:+.5f} "
          f"same {fr_['n_same']}/{fr_['n_starts']} nmin {len(fr_['mins'])} bbmin {fr_['bb_min']:+.1e} box {fr_['on_box']} "
          f"depth_opt {rec.get('depth_opt', float('nan')):.3e} "
          + (f"depth_eval {rec['depth_eval'][0]:.3e}+-{rec['depth_eval'][1]:.1e} d_eta {rec['rep']['d_eta_A']:.1e} " if 'depth_eval' in rec else '')
          + f"[{rec['seconds']:.0f} s, total {time.time() - T0:.0f} s]", flush=True)
    json.dump(results, open('em_main_results.json', 'w'), indent=1)
    return rec


order = [(ch, gp) for ch in ('C1', 'C2') for gp in ('P1', 'P2')]
for ch, gp in order:
    for aname, angles in ANGLE_SPECS:
        run_variant(ch, 'E2', gp, aname, angles)
for ch, gp in order:
    for aname, angles in ANGLE_SPECS:
        le2 = np.array(results['variants'][f'{ch}|E2|{gp}|{aname}']['free']['lam'])
        run_variant(ch, 'E1', gp, aname, angles, lam_e2=le2)

# one-parameter scans through eta_A = 0 (protocol section 5), cos theta = 0, P1
f151 = -S.ST['F'][:, 1]                                  # N151 in the pp coordinates; direction of c1 is -f151
for ch in ('C1', 'C2'):
    for meas in ('E1', 'E2'):
        key = f'{ch}|{meas}|P1|+0.0'
        v = results['variants'][key]
        if 'con' not in v or 'lam' not in v['con']:
            continue
        lc = np.array(v['con']['lam'])
        eng = fast(ch, 'eval', N_EVAL) if meas == 'E1' else None
        f = S.make_obj(meas, ch, [0.0], 1.0, 1.0, eng)
        rows = []
        for s in np.arange(-2.0, 2.0001, 0.25):
            lam = lc + s * (-f151)
            bb = float((cuts[0] @ lam).min())
            rows.append([float(s), float(S.ETA_A @ lam), float(f(lam)[0]), bb])
        results['scan'][key] = rows
        print(f'scan {key}: (s, eta_A, measure, min of lam.x over the cuts)')
        for r in rows:
            print('    %+.2f  %+.4f  %.6f  %+.4f' % tuple(r))
json.dump(results, open('em_main_results.json', 'w'), indent=1)
np.save('em_main_cuts.npy', cuts[0])
print(f'done ({time.time() - T0:.0f} s)')
