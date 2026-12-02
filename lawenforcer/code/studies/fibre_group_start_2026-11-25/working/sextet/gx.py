# Selection analysis for one parameter point (adapted from rg/gwlib.py).
import numpy as np, time
import rx
from rx import Run, LIB, find_mustar, global_search, GW, fmt_desc, is_D5, ivals, MR, pattern, unbroken_dim

def fS_for(mode, fT0):
    """mode: 'B2'/'S1' (no sextet Yukawa), 'S2R' (fS=fT at m_R), 'S2R0' (fS=0), 'S2RLb' (fS=fT at Lambda_b)"""
    if mode in ('S2R', 'S2RLb'): return np.array(fT0, float)
    return np.zeros(3)

def make_run(Lb, lamN, fT0, mode, **kw):
    return Run(Lb, lamN, fT0, fS0=fS_for(mode, fT0), fs_at_Lb=(mode == 'S2RLb'), **kw)

def analyse(Lb, lamN, fT0, mode, n_random=40, n_each=3, seed=0, below=0.05, log=print, quick=False, dirs=None, **kw):
    t0 = time.time()
    run = make_run(Lb, lamN, fT0, mode, **kw)
    out = dict(Lb=Lb, lamN=lamN, fT0=np.array(fT0), mode=mode, ok=run.ok)
    if not run.ok:
        out['fail'] = run.fail; log("  RUN FAILED: "+run.fail); return out
    out['u_b'] = run.u(run.tb); out['u_0'] = run.u0
    dirs = dict(LIB) if dirs is None else dict(dirs)
    v0 = ivals(np.array(list(dirs.values()))) @ run.c0
    if np.min(v0) <= 0: out['fail'] = 'V4 not positive at Lambda_b'
    for it in range(8):
        ts, name = find_mustar(run, dirs)
        if ts is None:
            out['fail'] = 'no zero crossing down to mu=%.3e' % (MR*np.exp(run.tend)); log("  "+out['fail']); out['run'] = run; return out
        cs = run.c(ts)
        res = global_search(cs, n_random=(8 if (quick and it == 0) else n_random), n_each=(1 if (quick and it == 0) else n_each), seed=seed+it)
        vmin, nm, xmin = res[0]
        scale = max(np.max(np.abs(cs)), 1e-6)
        if vmin < -1e-7*scale:
            dirs['found#%d(%s)' % (it, nm)] = xmin
            log("  iter %d: at t=%.4f library-first '%s' but search found lower V=%.3e from '%s': %s" % (it, ts, name, vmin, nm, fmt_desc(xmin)))
            continue
        break
    out.update(t_star=ts, mu_star=MR*np.exp(ts), first=name, vmin_at_star=vmin, x_first=dirs[name], dirs_used=dirs)
    g4s, g2s, fTs, fSs, ys = run.cpl(ts)
    out['u_star'] = run.u(ts)
    xf = dirs[name]
    out['first_is_D5'] = bool(is_D5(xf)); out['first_desc'] = fmt_desc(xf); out['first_unbroken_dim'] = unbroken_dim(xf)
    gw = GW(cs, xf, g4s, g2s, fTs, fSs, ys)
    out['gw'] = gw
    wt = gw['hess_tangent']
    out['hess_min'] = wt[0]; out['n_zero'] = int(np.sum(np.abs(wt) < 1e-8*max(1, np.max(np.abs(wt)))))-1
    pos = wt[wt > 1e-8*np.max(np.abs(wt))]
    out['hess_smallest_pos'] = pos[0] if len(pos) else np.nan
    out['frac_starts_to_D5'] = np.mean([is_D5(x) for v, nm, x in res])
    nonD5 = [(v, nm, x) for v, nm, x in res if not is_D5(x)]
    out['best_nonD5_at_star'] = (nonD5[0][0], nonD5[0][1], fmt_desc(nonD5[0][2])) if nonD5 else None
    # library values at mu*: nearest sextet-containing competitor
    names = list(dirs); vals = ivals(np.array([dirs[k] for k in names])) @ cs
    order = np.argsort(vals)
    out['lib_lowest'] = [(names[j], vals[j]) for j in order[:6]]
    sx = [(names[j], vals[j]) for j in order if (rx.sext_frac(dirs[names[j]])[0]+rx.sext_frac(dirs[names[j]])[1]+rx.sext_frac(dirs[names[j]])[2]) > 1e-3]
    out['lib_lowest_sextet'] = sx[:3]
    if below:
        cb = run.c(ts-below)
        resb = global_search(cb, n_random=n_random, n_each=n_each, seed=seed+100)
        out['below'] = (resb[0][0], resb[0][1], fmt_desc(resb[0][2]), bool(is_D5(resb[0][2])))
    if gw['B'] > 0:
        lnr = -0.5-gw['A']/gw['B']
        phi = MR*np.exp(ts)*np.exp(0.5*lnr)
        out['phi_min'] = phi; out['M_WR'] = g2s*phi/np.sqrt(2)
    out['time'] = time.time()-t0
    return out

def summary(o):
    if 'mu_star' not in o: return "FAIL: %s" % o.get('fail')
    gw = o['gw']
    s = "mu*=%.4e GeV first='%s' D5=%s (unbroken dim %d) | global min at mu*: V=%.2e, %.0f%% of starts -> D5" % (
        o['mu_star'], o['first'], o['first_is_D5'], o['first_unbroken_dim'], o['vmin_at_star'], 100*o['frac_starts_to_D5'])
    s += "\n      Hessian(tangent): min %.3e, zero modes %d, smallest positive %.3e" % (o['hess_min'], o['n_zero'], o['hess_smallest_pos'])
    if 'sext_block_eigs' in gw: s += "\n      sextet-block Hessian eigenvalues: min %.4e max %.4e" % (gw['sext_block_eigs'][0], gw['sext_block_eigs'][-1])
    s += "\n      B=%.4e (S %.3e, V %.3e, F %.3e)" % (gw['B'], gw['BS'], gw['BV'], gw['BF'])
    if o.get('best_nonD5_at_star'): s += "\n      best non-D5 local min at mu*: V=%.3e [%s] %s" % o['best_nonD5_at_star']
    s += "\n      library lowest: " + "; ".join("%s %.3e" % (n, v) for n, v in o['lib_lowest'][:4])
    if o.get('lib_lowest_sextet'): s += "\n      lowest sextet-containing library dirs: " + "; ".join("%s %.3e" % (n, v) for n, v in o['lib_lowest_sextet'])
    if 'below' in o: s += "\n      just below mu*: lowest V=%.3e from '%s' D5=%s" % (o['below'][0], o['below'][1], o['below'][3])
    if 'M_WR' in o: s += "\n      radiative minimum: <phi>=%.4e GeV, M_WR=%.4e GeV (= %.3f m_R)" % (o['phi_min'], o['M_WR'], o['M_WR']/MR)
    u = o['u_star']; ub = o['u_b']
    s += "\n      couplings at mu*: %s ; at Lambda_b: %s ; %.0fs" % (np.round(u, 4), np.round(ub, 4), o.get('time', 0))
    return s

def probe(Lb, lamN, fT0, mode, dirs, **kw):
    """library-only first-flat detection (cheap)."""
    run = make_run(Lb, lamN, fT0, mode, **kw)
    if not run.ok: return dict(status='runfail', run=run)
    ts, name = find_mustar(run, dirs)
    if ts is None: return dict(status='nocross', run=run)
    g4s, g2s, fTs, fSs, ys = run.cpl(ts)
    gw = GW(run.c(ts), dirs[name], g4s, g2s, fTs, fSs, ys)
    sc = np.max(np.abs(gw['hess_tangent']))
    return dict(status='ok', t=ts, mu=MR*np.exp(ts), first=name, d5=bool(is_D5(dirs[name])), run=run,
                hmin=gw['hess_tangent'][0], saddle=gw['hess_tangent'][0] < -1e-7*sc, B=gw['B'], gw=gw)
