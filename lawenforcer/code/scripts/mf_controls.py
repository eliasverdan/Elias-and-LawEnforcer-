"""mf_controls.py -- controls of Test MF-PR (protocol sec. 5). K-MF1 modular forms and A4 invariants; K-MF2 P-covariance
and Hermiticity; K-MF3 search reach (planted points). Writes results/mf_controls_runN_output.txt and .json."""
import sys
import json
import math
import pathlib
import argparse
import multiprocessing as mp
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ty_common as T  # noqa: E402
import mf_common as M  # noqa: E402
import mf_frozen as F  # noqa: E402
import numpy as np  # noqa: E402

K3_PLANTS = [('NO', 9101, 'random'), ('IO', 9201, 'random'),
             ('NO', 9111, 'fit'), ('NO', 9112, 'fit'), ('NO', 9113, 'fit'),
             ('IO', 9211, 'fit'), ('IO', 9212, 'fit'), ('IO', 9213, 'fit')]
PRIMARY = dict(form='W4', tilde=False)
PLANT_BUDGET = dict(M.BUDGET, n_starts=400, rounds_max=3)


def kmf1(say):
    inv = M.invariant_check()
    ser, con = 0.0, 0.0
    for tau in (1.7j, 0.21 + 1.13j, -0.4 + 0.95j):
        q = np.exp(2j * np.pi * tau)
        y = M.Y2(tau)
        s = [1 + 12 * q + 36 * q ** 2 + 12 * q ** 3 + 84 * q ** 4 + 72 * q ** 5,
             -6 * q ** (1 / 3) * (1 + 7 * q + 8 * q ** 2 + 18 * q ** 3 + 14 * q ** 4),
             -18 * q ** (2 / 3) * (1 + 2 * q + 5 * q ** 2 + 4 * q ** 3 + 8 * q ** 4)]
        if tau.imag > 1.1:
            ser = max(ser, max(abs(y[i] - s[i]) / abs(s[i]) for i in range(3)))
        con = max(con, abs(y[1] ** 2 + 2 * y[0] * y[2]))
    tr = 0.0
    for tau in (0.1 + 1.2j, -0.3 + 0.9j, 0.45 + 1.6j, 0.0 + 1.0j):
        tr = max(tr, np.max(np.abs(M.Y2(-1 / tau) - tau ** 2 * M.RHO_S @ M.Y2(tau))),
                 np.max(np.abs(M.Y2(tau + 1) - M.RHO_T @ M.Y2(tau))))
    tr4 = 0.0
    for tau in (0.2 + 1.1j, -0.35 + 0.95j):
        s1, s1p, t3 = M.Y4(tau)
        a1, a1p, a3 = M.Y4(-1 / tau)
        b1, b1p, b3 = M.Y4(tau + 1)
        # 1: S -> 1, T -> 1 ; 1': S -> 1, T -> omega ; 3: rho(S), rho(T)
        tr4 = max(tr4, abs(a1 - tau ** 4 * s1), abs(a1p - tau ** 4 * s1p),
                  np.max(np.abs(a3 - tau ** 4 * M.RHO_S @ t3)), abs(b1 - s1), abs(b1p - M.OMEGA * s1p),
                  np.max(np.abs(b3 - M.RHO_T @ t3)))
    ok = inv < 1e-12 and ser < 1e-10 and con < 1e-12 and tr < 1e-12 and tr4 < 1e-10
    say('K-MF1: A4 invariance %.1e ; q-series (to q^4) %.1e ; Y2^2+2Y1Y3 %.1e ; S,T law weight 2 %.1e ; weight 4 %.1e -> %s'
        % (inv, ser, con, tr, tr4, 'PASS' if ok else 'FAIL'))
    return dict(ok=bool(ok), inv=inv, series=ser, constraint=con, transf2=tr, transf4=tr4)


def kmf2(say, n=200, seed=11):
    rng = np.random.default_rng(seed)
    worst_cov, worst_herm = 0.0, 0.0
    for form in ('W2', 'W4'):
        m = M.ModelMF(form=form)
        for _ in range(n):
            x = M.start(m, rng)
            mm = m.matrices(x)
            x2 = x.copy()
            x2[m.i_tau] = -x[m.i_tau]                             # tau -> -tau*
            mm2 = m.matrices(x2)
            for k in ('Yp', 'Ypt', 'Ys', 'Yst'):
                worst_cov = max(worst_cov, np.max(np.abs(mm[k] - mm2[k].conj().T)) / max(np.max(np.abs(mm[k])), 1e-300))
            worst_cov = max(worst_cov, np.max(np.abs(mm['f'] - mm2['f'].conj())) / max(np.max(np.abs(mm['f'])), 1e-300))
            x3 = x.copy()
            x3[m.i_tau] = 0.0                                      # on the imaginary axis: Hermitian, P unbroken
            mm3 = m.matrices(x3)
            for k in ('Mu', 'Md', 'Me', 'MD'):
                worst_herm = max(worst_herm, np.max(np.abs(mm3[k] - mm3[k].conj().T))
                                 / max(np.max(np.abs(mm3[k])), 1e-300))
    ok = worst_cov < 1e-12 and worst_herm < 1e-12
    say('K-MF2: P-covariance M(tau) = M(-tau*)^dag (Dirac), f(tau) = f(-tau*)^* (Majorana): %.1e ; Hermitian at Re tau = 0: '
        '%.1e -> %s' % (worst_cov, worst_herm, 'PASS' if ok else 'FAIL'))
    return dict(ok=bool(ok), cov=worst_cov, herm=worst_herm)


def plant(model, data, seed, ordering, max_tries=20000):
    """A planted point: random parameters (start()) with finite observables, admissible, dm21/|dm3l| < 0.1 and all
    masses distinct by >1%; synthetic data = its observables with the real data's relative errors."""
    rng = np.random.default_rng(seed)
    for t in range(max_tries):
        x = M.start(model, rng)
        try:
            obs, ext, mm = model.observables(x, ordering)
        except Exception:
            continue
        if not np.all(np.isfinite(obs)) or mm['viol'] > 0 or ext['takagi_res'][0] > 1e-8:
            continue
        if obs[16] <= 0 or abs(obs[17]) <= 0 or obs[16] / abs(obs[17]) > 0.1:
            continue
        if any(np.any(np.diff(np.sort(obs[i:i + 3])) < 0.01 * np.sort(obs[i:i + 3])[1:]) for i in (0, 3, 6)):
            continue                                    # masses distinct by > 1 % within each sector
        rel = np.abs(data['sig'] / data['vals'])
        syn = dict(data, vals=obs.copy(), sig=np.abs(obs) * rel, ordering=ordering)
        syn['sig'][T.K_CKM_DELTA] = data['sig'][T.K_CKM_DELTA]
        return x, syn, t + 1
    return None


def plant_fit(pool, model, data, seed, ordering, attempts=4):
    """Referee M5: a data-like plant. Fit the model to a generic hierarchical synthetic target (mf_common.
    synthetic_target; no real data); the best admissible point is the plant and its exact observables the synthetic
    data. The construction fit uses loose errors (30 % of each value; a plant need only be a hierarchical point of the
    model). Accepted if its loose chi2 to the target is below 200, every intra-sector mass ratio (m1/m3, m2/m3 in u,
    d, e) is within a factor 3 of the target's, |sin delta_CKM| > 0.3 and it is admissible (incl. thetabar = 0). The
    recovery test then uses the real data's relative errors. Plants come from the same search, so recovering them
    tests re-findability in basins that search can reach, not reach into unexplored regions."""
    rng = np.random.default_rng(seed)
    for att in range(attempts):
        tgt = M.synthetic_target(data, ordering, rng)
        # referee (MF4) M3: masses in log space (sigma_ln = ln 2), other entries 30 %, delta_CKM 0.5 rad
        tgt = dict(tgt, sig=0.3 * np.abs(tgt['vals']), logmass=True, sig_ln=math.log(2.0))
        tgt['sig'][T.K_CKM_DELTA] = 0.5
        gs = M.search(pool, model, tgt, seed * 100 + att, PLANT_BUDGET, log=lambda s: None)
        b = gs['best_admissible']
        if b is None or b['chi2'] > 200:
            continue
        obs, ext, mm = model.observables(b['x'], ordering)
        tv = tgt['vals']
        ratios_ok = all(1 / 3 <= (obs[i + j] / obs[i + 2]) / (tv[i + j] / tv[i + 2]) <= 3
                        for i in (0, 3, 6) for j in (0, 1))
        cp_ok = abs(math.sin(obs[T.K_CKM_DELTA])) > 0.3
        if not np.all(np.isfinite(obs)) or not ratios_ok or not cp_ok or not M.admissible(b) \
                or obs[16] <= 0 or obs[16] / abs(obs[17]) > 0.1:
            continue
        rel = np.abs(data['sig'] / data['vals'])
        syn = dict(data, vals=obs.copy(), sig=np.abs(obs) * rel, ordering=ordering)
        syn['sig'][T.K_CKM_DELTA] = data['sig'][T.K_CKM_DELTA]
        return b['x'], syn, att + 1, b['chi2']
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run', type=int, default=1)
    ap.add_argument('--dry', action='store_true')
    ap.add_argument('--fast', action='store_true')
    args = ap.parse_args()
    ctx = F.startup('mf_controls', args.run, __file__, dry=args.dry)
    say = ctx['say']
    rec = dict(kmf1=kmf1(say), kmf2=kmf2(say))
    data = T.data_at(T.MR, 'NO', 'SK')
    budget = dict(M.BUDGET, n_starts=200, rounds_max=2) if args.fast else M.BUDGET
    plants = [K3_PLANTS[0], K3_PLANTS[2]] if args.fast else K3_PLANTS
    out = []
    with mp.Pool(F.N_WORKERS) as pool:
        for ordering, seed, kind in plants:
            model = M.ModelMF(**PRIMARY)
            d = T.data_at(T.MR, ordering, 'SK')
            if kind == 'random':
                p = plant(model, d, seed, ordering)
                extra = {}
            else:
                p = plant_fit(pool, model, d, seed, ordering)
                extra = {} if p is None else dict(attempt=p[2], chi2_to_target=p[3])
            if p is None:
                say('  plant %s %d (%s): none constructed' % (ordering, seed, kind))
                out.append(dict(ordering=ordering, seed=seed, kind=kind, constructed=False))
                continue
            xp, syn = p[0], p[1]
            gs = M.search(pool, model, syn, seed * 10, budget, log=say)
            b = gs['best_admissible']
            ok = b is not None and b['chi2'] < 0.1
            v = syn['vals']
            say('  plant %s %d (%s; tau %.3f%+.3fi; m_u/m_t %.1e m_d/m_b %.1e m_e/m_tau %.1e%s): best chi2 %s, '
                '%.0f s -> %s' % (ordering, seed, kind, xp[model.i_tau], xp[model.i_tau + 1], v[0] / v[2], v[3] / v[5],
                                  v[6] / v[8], (', chi2 to target %.1f' % extra['chi2_to_target']) if extra else '',
                                  '%.3g' % b['chi2'] if b else 'none', gs['elapsed'],
                                  'RECOVERED' if ok else 'NOT RECOVERED'))
            out.append(dict(ordering=ordering, seed=seed, kind=kind, constructed=True,
                            chi2=(b['chi2'] if b else math.inf), ok=ok, elapsed=gs['elapsed'], **extra))
    built = [c for c in out if c['constructed']]
    n_ok = sum(c['ok'] for c in built)
    k3ok = n_ok == len(built) and len(built) >= (2 if args.fast else 6) and \
        sum(1 for c in built if c['kind'] == 'fit') >= (1 if args.fast else 4)
    say('K-MF3: %d of %d constructed plants recovered -> %s' % (n_ok, len(built), 'PASS' if k3ok else 'FAIL'))
    rec['kmf3'] = dict(ok=bool(k3ok), n_ok=n_ok, n_built=len(built), plants=out)
    rec['ok'] = bool(rec['kmf1']['ok'] and rec['kmf2']['ok'])
    rec['k3_ok'] = bool(k3ok)
    say('controls: K-MF1 %s, K-MF2 %s -> %s ; K-MF3 %s' % ('PASS' if rec['kmf1']['ok'] else 'FAIL',
                                                         'PASS' if rec['kmf2']['ok'] else 'FAIL',
                                                         'ALL PASS' if rec['ok'] else 'FAILED',
                                                         'PASS' if k3ok else 'FAIL'))
    F.save(ctx, rec)


if __name__ == '__main__':
    main()
