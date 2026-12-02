"""Task B: first-flat direction with one-loop and with two-loop running, from a norm-only start at Lambda_b.
Modes:  1L = one-loop gauge + one-loop Yukawa + one-loop quartics (the record's set-up; W1 engine);
        2L = two-loop gauge (GL-C coefficients) + one-loop Yukawa + two-loop quartics (GL-C functional as a polynomial
             on the 13-dim subspace), coupled integration, the two-loop flow started directly at Lambda_b.
        (2Lq = one-loop gauge + two-loop quartics, information only, without global search.)
Usage: py -3.11 taskB.py <worker index> <number of workers>   -> taskB_out/<point>.json, log on stdout."""
import sys, math, time, json, os
import numpy as np
import tl_paths
import glc_common as G
import tl_common as T

sys.stdout.reconfigure(encoding='utf-8')
OUT = tl_paths.HERE / 'taskB_out'; OUT.mkdir(exist_ok=True)
POINTS = [(Lb, lam, pat, fm) for Lb in (1e16, 1e17) for lam in (1.0, 0.3, 0.1, 0.03)
          for (pat, fm) in (('D', 0.3), ('D', 0.5681), ('S', 1e-5))]


def analyse(m, poly, Lb, lamN, pat, fm, mode, lib0, n_random=30, n_each=2, seed=0, search=True, log=print, c0=None,
            t_lo_ext=3.0):
    w = m.w; C = m.C; B = w.M.B
    t1 = time.time()
    fam0 = T.fam0_of(fm, pat)
    tb = math.log(Lb); tlo = math.log(T.MR) - t_lo_ext
    gy = T.GY(m, fam0, loops=(2 if mode == '2L' else 1), t_hi=tb + 1e-9, t_lo=tlo)
    c0 = lamN * w.cN if c0 is None else c0
    fl = T.Flow(m, gy, c0, tb, tlo, two=(mode in ('2L', '2Lq')), poly=poly)
    lib = dict(lib0)
    out = dict(Lb=Lb, lamN=lamN, pat=pat, fmax=fm, mode=mode, blew=bool(fl.blew), t_end=fl.t_end)
    for it in range(6):
        names = list(lib); IV = np.array([B.val(lib[k]) for k in names])
        ts, name = T.first_flat(fl, IV, names)
        if ts is None:
            out['fail'] = f'no zero down to mu = {math.exp(fl.t_end):.3e} GeV'
            return out
        cs = fl.c(ts)
        if not search:
            break
        res = T.global_search(m, cs, lib, n_random=n_random, n_each=n_each, seed=seed + it)
        scale = max(np.abs(cs).max(), 1e-6)
        if res[0][0] < -1e-7 * scale:
            key = f'found#{it}({res[0][1]})'
            lib[key] = res[0][2]
            log(f'   iter {it}: library-first {name} at mu {math.exp(ts):.4e}, search found V = {res[0][0]:.3e}: {T.fmt(C, res[0][2])}')
            continue
        break
    xf = lib[name]
    g, fam = gy.at(ts)
    out.update(t_star=ts, mu_star=math.exp(ts), first=name, first_is_D5=bool(T.is_D5(C, xf)), first_desc=T.fmt(C, xf),
               g_star=g, fam_star=fam, g_b=gy.at(tb)[0], fam_b=gy.at(tb)[1])
    wt, v = T.tangent_hessian(m, cs, xf)
    hs = T.hess_summary(wt)
    out['hess'] = hs; out['V_first'] = float(v)
    names = list(lib); IV = np.array([B.val(lib[k]) for k in names])
    vals = IV @ cs
    out['lib_values'] = {k: float(x) for k, x in zip(names, vals)}
    comp = [(float(x), k) for k, x in zip(names, vals) if not T.is_D5(C, lib[k])]
    comp.sort()
    out['lib_best_nonD5'] = comp[:4]
    # one-loop CW data at D5 (W1/GL-C assembly), for the control against the record's M_WR
    if out['first_is_D5']:
        A_, B_, msmin, bp = m.cw_AB(cs, g, fam)
        out['B'] = B_; out['A'] = A_
        if B_ > 0:
            vv = math.exp(ts - A_ / (2 * B_) - 0.25); out['MWR'] = m.MWR_at(vv, g)
    if search:
        mins = T.cluster_minima(m, res)
        out['global_min'] = dict(V=float(res[0][0]), D5=bool(T.is_D5(C, res[0][2])), desc=T.fmt(C, res[0][2]))
        out['frac_D5'] = float(np.mean([T.is_D5(C, x) for _, _, x, _ in res]))
        out['nstarts'] = len(res)
        out['minima'] = [dict(V=o['V'], count=o['count'], D5=o['D5'], desc=o['desc']) for o in mins]
        non = [o for o in mins if not o['D5']]
        if non:
            o = non[0]
            wt2, _ = T.tangent_hessian(m, cs, o['x'])
            out['best_nonD5'] = dict(V=o['V'], desc=o['desc'], count=o['count'], hess=T.hess_summary(wt2))
        # Hessian at the global minimiser
        wt3, v3 = T.tangent_hessian(m, cs, res[0][2])
        out['hess_globalmin'] = T.hess_summary(wt3)
        # just below mu*
        cb = fl.c(ts - 0.05)
        resb = T.global_search(m, cb, lib, n_random=max(10, n_random // 2), n_each=1, seed=seed + 100)
        out['below'] = dict(V=float(resb[0][0]), D5=bool(T.is_D5(C, resb[0][2])), desc=T.fmt(C, resb[0][2]))
    out['time'] = time.time() - t1
    return out


def tag(Lb, lam, pat, fm):
    return f'Lb{Lb:.0e}_lam{lam:g}_{pat}{fm:g}'


if __name__ == '__main__':
    iw = int(sys.argv[1]); nw = int(sys.argv[2])
    t0 = time.time()
    m = T.model(); poly = T.Poly()
    lib0 = T.library(m.C)
    for ip, (Lb, lam, pat, fm) in enumerate(POINTS):
        if ip % nw != iw:
            continue
        fn = OUT / (tag(Lb, lam, pat, fm) + '.json')
        if fn.exists():
            continue
        rec = {}
        for mode in ('1L', '2L', '2Lq'):
            o = analyse(m, poly, Lb, lam, pat, fm, mode, lib0, search=(mode != '2Lq'))
            rec[mode] = o
            if 'fail' in o:
                print(f'[{tag(Lb, lam, pat, fm)}] {mode}: FAIL {o["fail"]}', flush=True); continue
            s = (f'[{tag(Lb, lam, pat, fm)}] {mode}: mu* {o["mu_star"]:.4e} first {o["first"]} (D5 {o["first_is_D5"]}); '
                 f'Hess min {o["hess"]["min"]:.2e} zero {o["hess"]["nzero"]} smallest+ {o["hess"]["smallest_pos"]:.4e}; '
                 f'lib best non-D5 {o["lib_best_nonD5"][0][0]:.4e} ({o["lib_best_nonD5"][0][1]})')
            if 'global_min' in o:
                s += (f'; global min V {o["global_min"]["V"]:.2e} D5 {o["global_min"]["D5"]}; frac D5 {o["frac_D5"]:.2f} of {o["nstarts"]}; '
                      f'best non-D5 min {o.get("best_nonD5", {}).get("V", float("nan")):.4e} [{o.get("best_nonD5", {}).get("desc", "")}]; '
                      f'below: D5 {o["below"]["D5"]} V {o["below"]["V"]:.3e}')
            if 'MWR' in o:
                s += f'; B {o["B"]:.4e} M_WR {o["MWR"]:.4e}'
            s += f'; {o.get("time", 0):.0f} s'
            print(s, flush=True)
        json.dump(rec, open(fn, 'w'), indent=1, default=lambda o_: o_.tolist() if hasattr(o_, 'tolist') else str(o_))
    print(f'worker {iw} done in {time.time() - t0:.0f} s')
