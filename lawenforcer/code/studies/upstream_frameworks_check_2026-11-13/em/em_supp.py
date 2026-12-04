"""Test EM, SUPPLEMENTARY STARTS (added after the main run; see the correction appended to EM_PROTOCOL.txt).
Reason: in C1|E1|P1|+0.6 all 10 declared starts agreed on a minimum (0.8077) that is not global: at the other angles the
minimum 0.5616 is reached on the family V4 = gam t^2 + (closed-form moment-map term), with gam beyond the reach of
starts drawn from N(0, 2^2). The declared convergence criterion did not catch this. Here every E1 variant is
re-minimised from 5 structured starts on that family, with the box widened to |lam| <= 1e4, the same objective, cuts,
bounded-below verification, evaluation and replication samples. Nothing else is changed.
Output: em_supp_log.txt, em_supp_results.json."""
import json, sys, time
import numpy as np
import em_lib as L
import em_solve as S

T0 = time.time()
N_OPT, N_EVAL, N_REP = 1024, 2048, 1024
BOX = 1e4
rng = np.random.default_rng(2026111370)
D = L.D
OUT = 'em_supp_results_%s.json' % ('_'.join(sys.argv[1:]) or 'all')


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


DEC = dict(json.load(open('em_main_results.json'))['variants'])
DEC.update(json.load(open('em_main_part2_results.json'))['variants'])
F = S.ST['F']
import os
cuts = [np.vstack([np.load('em_main_part2_cuts.npy'), S.ST['hull']]) if os.path.exists('em_main_part2_cuts.npy') else np.array(S.ST['hull'])]
results = {'meta': {'box': BOX, 'seed': 2026111370}, 'variants': {}}
ANGLE_SPECS = [(f'{c:+.1f}', [c]) for c in L.COS_GRID] + [('avg', list(L.COS_GRID))]
only = sys.argv[1:]                                   # optional channel filter

for ch in ('C1', 'C2'):
    if only and ch not in only:
        continue
    for gp in ('P1', 'P2'):
        g4, gR = L.G_POINTS[gp]; rr = gR / g4; r2 = rr * rr
        for aname, angles in ANGLE_SPECS:
            key = f'{ch}|E1|{gp}|{aname}'
            t0 = time.time()
            dec = DEC.get(key, {})
            if ch == 'C1':
                k = float(np.mean([L.a_t(c) - c for c in angles])); c1, c3 = -k, -2 * k * r2
            else:
                k = float(np.mean([L.a_t(c) + L.b_u(c) for c in angles])); c1, c3 = k, 2 * k * r2
            base = c1 * F[:, 1] + c3 * F[:, 2]
            gmin = max(0.0, float(np.max(-(cuts[0] @ base))))        # t^2 has x-sum 1: lam.x = gam + base.x
            starts = [base + (gmin + m * k) * F[:, 0] for m in (0.5, 1.5, 5.0, 15.0, 50.0)]
            f = S.make_obj('E1', ch, angles, 1.0, rr, fast(ch, 'opt', N_OPT))
            free = S.solve(f, cuts[0], starts, rng, tol_same=1e-7, box=BOX)
            rec = {'status': free['status'], 'declared_val_opt': dec.get('free', {}).get('val_opt')}
            if free['status'] != 'ok':
                results['variants'][key] = rec
                print(f'{key:18s} status: {free["status"]}', flush=True)
                json.dump(results, open(OUT, 'w'), indent=1); continue
            cuts[0] = free['cuts']
            lam = free['lam']
            pj = lambda v: v - S.ETA_A * (S.ETA_A @ v) / (S.ETA_A @ S.ETA_A)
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
            fr = S.make_obj('E1', ch, angles, 1.0, rr, fast(ch, 'rep', N_REP))
            r = S.slsqp(fr, cuts[0], lam, box=BOX)
            rec['rep'] = {**S.describe(r.x), 'val': float(r.fun), 'd_eta_A': float(abs(S.ETA_A @ r.x - S.ETA_A @ lam)),
                          'd_eta_B': float(abs(S.ETA_B @ r.x - S.ETA_B @ lam)), 'feasible': bool((cuts[0] @ r.x).min() > -1e-8)}
            rec['seconds'] = time.time() - t0
            results['variants'][key] = rec
            fr_ = rec['free']
            dv = rec['declared_val_opt']
            print(f"{key:18s} supp min {fr_['val_opt']:.6f} (declared {dv if dv is None else round(dv, 6)}) eta_A {fr_['eta_A']:+.5f} "
                  f"eta_B {fr_['eta_B']:+.5f} gam {fr_['gam_c1_c3_c13_c5'][0]:.2f} same {fr_['n_same']}/{fr_['n_starts']} nmin {len(fr_['mins'])} "
                  f"bbmin {fr_['bb_min']:+.1e} box {fr_['on_box']} "
                  + (f"depth_eval {rec['depth_eval'][0]:.3e}+-{rec['depth_eval'][1]:.1e} " if 'depth_eval' in rec else 'con: ' + str(rec['con'].get('status')) + ' ')
                  + f"d_eta {rec['rep']['d_eta_A']:.1e} [{rec['seconds']:.0f} s, total {time.time() - T0:.0f} s]", flush=True)
            json.dump(results, open(OUT, 'w'), indent=1)
np.save('em_supp_cuts_%s.npy' % ('_'.join(sys.argv[1:]) or 'all'), cuts[0])
print(f'done ({time.time() - T0:.0f} s)')
