"""Test THM: M_t* and its error budget (PROTOCOL_THM s.2-s.3). Two worker processes.
EXPECTED (written before first run): central M_t* ~172.34 (frozen xi; 172.37 with F2+F3 xi); k-spread < 0.1 GeV;
mu^2 range < 0.1 GeV; alpha_s slope ~ +0.1 GeV per 0.0009; M_h slope ~ +0.05 GeV per 0.11 GeV.
Usage: py -3.11 -u thm_budget.py > thm_budget_run1_output.txt"""
import sys
sys.dont_write_bytecode = True
import math, time, pathlib, multiprocessing as mp
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

TASKS = {
    'central': dict(),
    'k0.5': dict(k=0.5), 'k2': dict(k=2.0),
    'xi_corr_k0.5': dict(k=0.5, dxi='corr'), 'xi_corr_k1': dict(k=1.0, dxi='corr'), 'xi_corr_k2': dict(k=2.0, dxi='corr'),
    'mu2_q': dict(kmu2=0.25), 'mu2_4': dict(kmu2=4.0),
    'lamth_up': dict(Mh=125.20 + 0.0003 / 0.00206), 'lamth_dn': dict(Mh=125.20 - 0.0003 / 0.00206),
    'Mh_p1': dict(Mh=125.31), 'Mh_m1': dict(Mh=125.09), 'Mh_p2': dict(Mh=125.42), 'Mh_m2': dict(Mh=124.98),
    'als_m2': dict(als=0.1162), 'als_m1': dict(als=0.1171), 'als_p1': dict(als=0.1189), 'als_p2': dict(als=0.1198),
    'Ne50': dict(Bc=150.0), 'Ne70': dict(Bc=210.0),
    'xi_p01': dict(dxi=0.01),
}


def work(item):
    import thm_lib as T
    name, kw = item
    kw = dict(kw)
    if kw.get('dxi') == 'corr':
        kw['dxi'] = T.XI_SHIFT[kw.get('k', 1.0)]
    t = time.time()
    m = T.mt_star(**kw)
    return name, kw, m, time.time() - t


if __name__ == '__main__':
    import os
    os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
    import thm_lib as T
    t0 = time.time()
    res = {}
    with mp.Pool(2) as pool:
        for name, kw, m, dt in pool.imap_unordered(work, list(TASKS.items())):
            res[name] = dict(kw=kw, Mt_star=m)
            print(f'[{time.time() - t0:6.0f} s] {name:14s} {kw} -> M_t* {m:.4f} GeV ({dt:.0f} s)', flush=True)
            T.save(T.OUT / 'thm_budget.json', res)
    # slope d ln H_max / d M_t at the central point, and the C3 cross-check
    c = res['central']['Mt_star']
    h0, sc = T.hmax_ii(1.0, c)
    hp, _ = T.hmax_ii(1.0, c + 0.1)
    hm, _ = T.hmax_ii(1.0, c - 0.1)
    slope = (math.log(hp) - math.log(hm)) / 0.2
    res['C3'] = dict(H_max_at_Mt_star=h0, ratio=h0 / T.H_K1, PASS=bool(abs(h0 / T.H_K1 - 1) < 0.01), flags=sc['flags'])
    res['slope_dlnH_dMt'] = slope
    # one-loop xi running size (for E7): xi(mu_m) - xi(1e10 GeV)
    p = T.prof_ii(1.0, c)
    res['xi_run'] = dict(xi_mu_m=p.xi_x, xi_1e10=float(p.at(math.log(1e10))['xi']))
    print(f'C3: H_max at M_t* = {h0:.4e} ({h0 / T.H_K1:.4f} H_K1) PASS {res["C3"]["PASS"]}; d lnH/dM_t = {slope:.3f}/GeV; '
          f'xi run {res["xi_run"]}', flush=True)
    res['sec'] = time.time() - t0
    T.save(T.OUT / 'thm_budget.json', res)
    print('done', flush=True)
