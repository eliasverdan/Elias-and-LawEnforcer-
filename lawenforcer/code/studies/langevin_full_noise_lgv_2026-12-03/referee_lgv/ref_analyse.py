"""Referee LGV: analyse the referee's passage times (ref_lgv_*.json): empirical survival, LGV's tail estimator (mean excess
beyond the median), a late-tail estimator (beyond the 90th percentile), empirical S at 100/150/200/238, plateau needed for
p = 1e-2, 1e-3 (N_C = 62); and the spread of LGV's estimator over random 64-walker subsamples (how thin is 'p = 5.3e-3')."""
import json, math, pathlib, sys
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
NC = 62.0


def est(p, q, n_all, N_end):
    """exponential tail beyond the q-quantile (censored at N_end)."""
    Ns = np.sort(np.where(np.isnan(p), np.inf, p))
    thr = float(Ns[int(math.floor(q * (n_all - 1)))])
    tl = Ns[Ns > thr]; unc = tl[np.isfinite(tl)]
    tau = float(np.sum(np.minimum(tl, N_end) - thr) / max(unc.size, 1))
    S = tl.size / n_all
    pS = S * math.exp(-(300 - NC - thr) / tau)
    need = {e: thr + tau * math.log(S / e) + NC for e in (1e-2, 1e-3)}
    return dict(thr=thr, tau=tau, tau_err=tau / math.sqrt(max(unc.size, 1)), n_tail=int(unc.size), p238=pS, need=need)


rows = []
for fn in sorted(HERE.glob('ref_lgv_*.json')):
    r = json.loads(fn.read_text())
    p = np.array([np.nan if z is None else z for z in r['passage']], float)
    n = p.size; N_end = r['N_end']
    S = {N: float(np.mean(~(p <= N))) for N in (50, 100, 150, 200, 238, 300)}
    e50 = est(p, 0.5, n, N_end); e90 = est(p, 0.9, n, N_end)
    print(f"{fn.stem}: n {n}, reached {int(np.sum(~np.isnan(p)))}, median {np.nanmedian(p):.1f}, p90 {np.nanpercentile(p, 90):.1f}, "
          f"p99 {np.nanpercentile(p, 99):.1f}, max {np.nanmax(p):.1f}; D5 share {r['D5_share']:.3f}; excursions d>0.5s0 {r['n_excursion']}; "
          f"max d {r['dmax_pre_max']:.3f}")
    print('    empirical S(N): ' + ', '.join(f'{N}: {v:.4f} ({int(round(v * n))})' for N, v in S.items()))
    for lab, e in (('median-tail (LGV estimator)', e50), ('p90-tail', e90)):
        print(f"    {lab}: thr {e['thr']:.1f}, tau {e['tau']:.1f} +- {e['tau_err']:.1f} ({e['n_tail']} walkers), p(238) {e['p238']:.2e}, "
              f"plateau for 1e-2 / 1e-3: {e['need'][1e-2]:.0f} / {e['need'][1e-3]:.0f}")
    if n >= 512:
        rng = np.random.default_rng(5)
        ps = []; needs = []
        for _ in range(4000):
            sub = rng.choice(p, 64, replace=False)
            e = est(sub, 0.5, 64, N_end); ps.append(e['p238']); needs.append(e['need'][1e-2])
        ps = np.array(ps); needs = np.array(needs)
        print(f"    LGV estimator on random 64-walker subsamples: p(238) median {np.median(ps):.2e}, 16-84% "
              f"[{np.percentile(ps, 16):.2e}, {np.percentile(ps, 84):.2e}], fraction > 1e-2: {np.mean(ps > 1e-2):.3f}; "
              f"plateau(1e-2) median {np.median(needs):.0f}, 16-84% [{np.percentile(needs, 16):.0f}, {np.percentile(needs, 84):.0f}]")
