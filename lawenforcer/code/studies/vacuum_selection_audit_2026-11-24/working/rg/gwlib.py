# Selection analysis for one parameter point.
import numpy as np, time
import rge
from rge import Run, LIB, find_mustar, global_search, GW, fmt_desc, is_D5, ivals, MR, pattern

def analyse(Lb, lamN, f0, g4=rge.G4_0, g2=rge.G2_0, y=rge.Y_0, extra=None, n_random=40, n_each=3, seed=0,
            below=0.05, log=print, tmin=-12.0, quick=False, c_start=None, shift=0.0):
    """returns dict with mu*, selected direction, GW data. extra = vector added to c at Lambda_b."""
    t0 = time.time()
    run = Run(Lb, lamN, f0, g4=g4, g2=g2, y=y, extra=extra, tmin=tmin, c_start=c_start, shift=shift)
    out = dict(Lb=Lb, lamN=lamN, f0=np.array(f0), ok=run.ok)
    if not run.ok:
        out['fail'] = run.fail; log("  RUN FAILED: "+run.fail); return out
    ub = run.u(run.tb); out['u_b'] = ub
    dirs = dict(LIB)
    # is the start itself positive?
    v0 = ivals(np.array(list(dirs.values()))) @ run.c0
    if np.min(v0) <= 0:
        out['fail'] = 'V4 not positive at Lambda_b along '+list(dirs)[int(np.argmin(v0))]
    for it in range(8):
        ts, name = find_mustar(run, dirs)
        if ts is None:
            out['fail'] = 'no zero crossing down to t=%.2f (mu=%.3e); quartic run ended at t=%.2f' % (run.tend, MR*np.exp(run.tend), run.tend)
            log("  "+out['fail']); out['run'] = run; return out
        cs = run.c(ts)
        if quick and it == 0:
            res = global_search(cs, n_random=8, n_each=1, seed=seed)
        else:
            res = global_search(cs, n_random=n_random, n_each=n_each, seed=seed+it)
        vmin, nm, xmin = res[0]
        scale = max(np.max(np.abs(cs)), 1e-6)
        if vmin < -1e-7*scale:
            dirs['found#%d(%s)' % (it, nm)] = xmin
            log("  iter %d: at t=%.4f library-first '%s' but search found lower V=%.3e from '%s': %s" % (it, ts, name, vmin, nm, fmt_desc(xmin)))
            continue
        break
    out.update(t_star=ts, mu_star=MR*np.exp(ts), first=name, vmin_at_star=vmin, x_first=dirs[name], run=run)
    u = run.u(ts); g4s, g2s, fs, ys = u[0], u[1], u[2:5], u[5]
    out['u_star'] = u
    xf = dirs[name]
    out['first_is_D5'] = bool(is_D5(xf))
    gw = GW(cs, xf, g4s, g2s, fs, ys)
    out['gw'] = gw
    wt = gw['hess_tangent']
    out['hess_min'] = wt[0]; out['n_zero'] = int(np.sum(np.abs(wt) < 1e-8*max(1, np.max(np.abs(wt)))))-1  # minus the radial zero of the projector
    pos = wt[wt > 1e-8*np.max(np.abs(wt))]
    out['hess_smallest_pos'] = pos[0] if len(pos) else np.nan; out['hess_max'] = wt[-1]
    # distinct local minima found at t*
    out['minima_at_star'] = [(v, nm, fmt_desc(x), is_D5(x)) for v, nm, x in res[:1]]
    nonD5 = [(v, nm, x) for v, nm, x in res if not is_D5(x)]
    out['best_nonD5_at_star'] = (nonD5[0][0], nonD5[0][1], fmt_desc(nonD5[0][2])) if nonD5 else None
    out['frac_starts_to_D5'] = np.mean([is_D5(x) for v, nm, x in res])
    # just below mu*
    if below:
        cb = run.c(ts-below)
        resb = global_search(cb, n_random=n_random, n_each=n_each, seed=seed+100)
        out['below'] = (resb[0][0], resb[0][1], fmt_desc(resb[0][2]), bool(is_D5(resb[0][2])))
    # radiative minimum along the flat direction (GW): ln(phi^2/mu*^2) = -1/2 - A/B
    if gw['B'] > 0:
        lnr = -0.5-gw['A']/gw['B']
        phi = MR*np.exp(ts)*np.exp(0.5*lnr)
        out['phi_min'] = phi
        # W_R: the vector eigenvalue g2^2/2 (unit norm) -> M = g2*phi/sqrt2
        out['M_WR'] = g2s*phi/np.sqrt(2)
        out['M_LQ'] = g4s*phi/np.sqrt(2)
        out['M_Zp'] = np.sqrt(3*g4s**2+2*g2s**2)*phi/np.sqrt(2)
    out['time'] = time.time()-t0
    return out

def summary(o):
    if 'mu_star' not in o: return "FAIL: %s" % o.get('fail')
    gw = o['gw']
    s = "mu*=%.4e GeV (t*=%.3f) first='%s' D5=%s | global min at mu*: V=%.2e, %.0f%% of starts -> D5 orbit" % (
        o['mu_star'], o['t_star'], o['first'], o['first_is_D5'], o['vmin_at_star'], 100*o['frac_starts_to_D5'])
    s += "\n      Hessian(tangent) at first dir: min %.3e, zero modes %d, smallest positive %.3e, max %.3e" % (o['hess_min'], o['n_zero'], o['hess_smallest_pos'], o['hess_max'])
    s += "\n      B=%.4e (scalar %.3e, vector %.3e, fermion %.3e)" % (gw['B'], gw['BS'], gw['BV'], gw['BF'])
    if o.get('best_nonD5_at_star'): s += "\n      best non-D5 local min at mu*: V=%.3e [%s] %s" % o['best_nonD5_at_star']
    if 'below' in o: s += "\n      just below mu*: lowest V=%.3e from '%s' D5=%s : %s" % (o['below'][0], o['below'][1], o['below'][3], o['below'][2])
    if 'M_WR' in o: s += "\n      radiative minimum: <phi>=%.4e GeV, M_WR=%.4e, M_LQ=%.4e, M_Z'=%.4e GeV" % (o['phi_min'], o['M_WR'], o['M_LQ'], o['M_Zp'])
    s += "\n      couplings at mu*: g4=%.4f g2=%.4f f=%s y=%.4f ; at Lambda_b: g4=%.4f g2=%.4f f=%s y=%.4f ; %.0fs" % (
        o['u_star'][0], o['u_star'][1], np.round(o['u_star'][2:5], 4), o['u_star'][5], o['u_b'][0], o['u_b'][1], np.round(o['u_b'][2:5], 4), o['u_b'][5], o.get('time', 0))
    return s

def d5_crossing(run):
    """scale at which V along D5 first reaches zero, and GW data there (independently of whether D5 is first)."""
    ts, name = find_mustar(run, {'D5': rge.XD5})
    if ts is None: return None
    u = run.u(ts)
    gw = GW(run.c(ts), rge.XD5, u[0], u[1], u[2:5], u[5])
    return dict(t=ts, mu=MR*np.exp(ts), B=gw['B'], hess_min=gw['hess_tangent'][0], hess=gw['hess_tangent'], gw=gw)

def quick(Lb, lamN, f0, **kw):
    kw.setdefault('n_random', 16); kw.setdefault('n_each', 1); kw.setdefault('below', None)
    kw.setdefault('log', lambda s: None)
    return analyse(Lb, lamN, f0, **kw)
