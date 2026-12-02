"""bau_edge_controls.py -- controls C0-C3 of Test BAU-E (frozen protocol
SR/RESULTS_2026-09-29_testBAU-E_edge_followup.md, sec. 2).  Run first: python bau_edge_controls.py --run N.
C1 re-evaluates the run-1 strict passes unchanged (no new T0 quantity); C2 and C3 use synthetic textures."""
import json
import math
import time
import multiprocessing

import bau_edge_common as E
from bau_edge_common import B, np, say, hdr

N_SYN = 20


def synth(rng, hist):
    """A synthetic type-I texture; Dirac masses log-uniform in [1, 100] GeV (H1 histories) or [0.3, 10] GeV (H2
    histories), so that heavy states often fall near the tail thresholds."""
    lo, hi = (0.0, 2.0) if hist.startswith('H1') else (-0.5, 1.0)
    D = np.sort(10 ** rng.uniform(lo, hi, 3))
    V = B.haar_unitary(rng)
    U = B.haar_unitary(rng)
    m = np.sort(10 ** rng.uniform(-12.5, -10.5, 3))
    return U @ np.diag(m) @ U.T, V, D


def _eval_synth(hist, k_ctrl):
    rng = np.random.default_rng(E.S_CTRL_E + 10 * k_ctrl)
    outs = []
    for _ in range(N_SYN):
        mh, V, D = synth(rng, hist)
        outs.append(B.exact_from_mhat(mh, V, D, ('I',), (0, 0, 0), hist, False, apply_cap=False, bands=False,
                                      options=False))
    return outs


def c2_task(task):
    """In a worker: TAIL_Z = z; the exact evaluator's tail set against {M/T_c > z or M > m_R/3}."""
    z, hist = task
    B.TAIL_Z = z
    try:
        seen = B.TAIL_Z
        T_c = B.HISTORIES[hist]['T_c']
        bad = cover = 0
        for o in _eval_synth(hist, 2):
            M = o['M']
            exp = sorted(i for i in range(3) if M[i] / T_c > z or M[i] > B.TAIL_M)
            bad += int(sorted(o['tail']) != exp)
            cover += int(any(1.0 < M[i] / T_c <= 3.0 for i in range(3)))
        return z, hist, seen, bad, cover
    finally:
        B.TAIL_Z = 3.0


def c3_task(task):
    """In a worker: E2 history at factor f with TAIL_Z = 3/f; tail = run-1 classification, staged = M/T_c,scaled <= 30."""
    f, hist = task
    B.TAIL_Z = 3.0 / f
    try:
        name = E.hname(hist, f)
        T_orig = B.HISTORIES[hist]['T_c']
        T_s = B.HISTORIES[name]['T_c']
        bad_t = bad_s = 0
        for o in _eval_synth(name, 3):
            M = o['M']
            exp_t = sorted(i for i in range(3) if M[i] / T_orig > 3.0 or M[i] > B.TAIL_M)
            exp_s = [i for i in (2, 1, 0) if M[i] / T_s <= B.ZMAX_STAGE]
            bad_t += int(sorted(o['tail']) != exp_t)
            bad_s += int(list(o['staged']) != exp_s)
        return f, hist, abs(T_s / T_orig - f), bad_t, bad_s
    finally:
        B.TAIL_Z = 3.0


def _rel(a, b):
    if isinstance(a, str) or isinstance(b, str) or not (math.isfinite(a) and math.isfinite(b)):
        return 0.0 if a == b else 1.0
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def main():
    ctx = E.startup('controls')
    res = {'C0': ctx['pins']}
    run1 = json.loads(E.RUN1_JSON.read_text(encoding='utf-8'))
    c1_tasks, ref = [], {}
    for hist in ('H1', 'H2'):
        for k, e in enumerate(E.strict_points(run1['cards']['T0-P(real)|' + hist])):
            key = ('C1', hist, k)
            ref[key] = E._numeric(e)
            c1_tasks.append((key, hist, e['u'], int(e['cls']), (1.0,), {}))
    ctx_mp = multiprocessing.get_context('spawn')
    with ctx_mp.Pool(E.NPROC, initializer=E.worker_init, initargs=(None,)) as pool:
        hdr('C1 reproduction of the run-1 strict passes (%d points)' % len(c1_tasks))
        t0 = time.time()
        worst, bad_flag, errors = 0.0, 0, 0
        for key, rows in pool.imap_unordered(E.e2_point, c1_tasks):
            if isinstance(rows, dict):
                errors += 1
                say('   error %s: %s' % (key, rows['error'][:300]))
                continue
            r, e = rows[0], ref[key]
            d = max(_rel(r[k], e[k]) for k in ('R_lo', 'R_hi', 'R_core_lo', 'R_c'))
            worst = max(worst, d)
            bad_flag += int(not r['strict'])
        ok1 = errors == 0 and worst <= 1e-9 and bad_flag == 0 and len(c1_tasks) == 31
        say('C1 reproduction: %d points (7 H1 + 24 H2 expected), worst relative deviation of R_lo, R_hi, R_core_lo, '
            'R_c %.1e, strict flags lost %d, errors %d -> %s [%.0f s]'
            % (len(c1_tasks), worst, bad_flag, errors, 'PASS' if ok1 else 'FAIL', time.time() - t0))
        res['C1'] = dict(pass_=bool(ok1), n=len(c1_tasks), worst=worst, flags_lost=bad_flag, errors=errors)

        hdr('C2 tail override inside worker processes')
        rows2 = pool.map(c2_task, [(z, h) for z in (1.0, 2.0, 3.0) for h in ('H1', 'H2')])
        ok2 = all(seen == z and bad == 0 for z, h, seen, bad, cover in rows2) and \
            all(cover >= 5 for z, h, seen, bad, cover in rows2)
        for z, h, seen, bad, cover in rows2:
            say('   z_tail %g %s: constant in the worker %g ; tail-set mismatches %d/%d ; spectra with a state at '
                '1 < z_start <= 3: %d' % (z, h, seen, bad, N_SYN, cover))
        say('C2 tail override: %s' % ('PASS' if ok2 else 'FAIL'))
        res['C2'] = dict(pass_=bool(ok2), rows=rows2)

        hdr('C3 temperature bookkeeping of the E2 histories')
        rows3 = pool.map(c3_task, [(f, h) for f in E.FACTORS for h in ('H1', 'H2')])
        ok3 = all(dt < 1e-12 and bt == 0 and bs == 0 for f, h, dt, bt, bs in rows3)
        for f, h, dt, bt, bs in rows3:
            say('   factor %.4f %s: central temperature scale error %.1e ; tail mismatches %d/%d ; staged mismatches '
                '%d/%d' % (f, h, dt, bt, N_SYN, bs, N_SYN))
        say('C3 temperature bookkeeping: %s' % ('PASS' if ok3 else 'FAIL'))
        res['C3'] = dict(pass_=bool(ok3), rows=rows3)
    controls = {k: dict(v, **{'pass': bool(v.pop('pass_'))}) for k, v in res.items()}
    allp = all(v['pass'] for v in controls.values())
    hdr('controls: %s' % ('ALL PASS' if allp else 'FAILED: ' + ', '.join(k for k, v in controls.items()
                                                                     if not v['pass']) + ' -> Test BAU-E: BROKEN'))
    E.save(ctx, dict(controls=controls, all_pass=allp))


if __name__ == '__main__':
    main()
