# Referee job Q9 / Q10: the second doublet's share of the one-loop matching at K1's final point; the matching with
# the fit range in b shortened and lengthened; the sAF interval's arithmetic from the stored five points.
import importlib, math, time, json
import rf3_lib as F3
importlib.reload(F3)
import rg2_lib as RG2
S = R.S; C = S.C
d3 = F3.load(F3.J3 / 'gljn3' / 'out' / 'S2_c1_it1.json'); fb = d3['final_boundary']; fin = d3['final']
p = fb['p']; a, y, s = fb['a'], fb['y'], fb['s']; sig = 1
bc = F3.complete(np.array(fb['bhat_src'], float), +1)
res = dict(job=JOBNAME, run=RUN)
RG2.setting(d3['f_in'])
try:
    r = HE.evaluate(R, HE.c0_L1(R, p, a * bc), y, s, want_gw=True)
    gw = RG2.gw_own(R, r)
    m = RG2.matching(R, r, sig=sig, conv='M1', gw=gw, modes=('proj',))
    W = m['_W']; li = m['_light']; pl = m['plane']; tr = m['tree']; Bg = m['B']; v = m['v']; mu = HE.ST.mend
    wD = np.array(li['wD']); res['doublet_levels_Vpp'] = wD[:12].tolist()
    gap = float(wD[4] - wD[0]) if li['deg'] == 4 else None
    mH2 = math.sqrt(gap) * v
    res.update(gap=gap, mH2=mH2, mH2_over_mR=mH2 / mu, v=v, mu=mu, heavy_min=W.heavy_min, counts=W.counts)
    log(f"light level {wD[0]:.7f} (deg {li['deg']}), next doublet level {wD[4]:.7f}: gap {gap:.6f}; m_H2 = sqrt(gap) v = "
        f"{mH2:.4e} GeV = {mH2 / mu:.4f} m_R; heavy_min of the loop {W.heavy_min:.6f}; counts {W.counts}")

    def lam_of(Wx, ts=None, deg=3):
        kw = {} if ts is None else dict(ts=ts)
        c2, c4 = Wx.b_coefs(1.0, 'proj', deg=deg, **kw)
        d1 = 4 * c4 / Wx.v ** 4
        D = []
        for da in (1.5e-3, 3e-3):
            p2, _ = Wx.b_coefs(1 + da, 'proj', deg=deg, **kw); m2, _ = Wx.b_coefs(1 - da, 'proj', deg=deg, **kw)
            D.append((p2 - m2) / (2 * da))
        DR = (4 * D[0] - D[1]) / 3
        dk = float((DR / (2 * Wx.v ** 4)).sum())
        lam = 4 * (pl['Lh'] - (pl['K'] + dk) ** 2 / (4 * Bg)) + tr['dl'] + float(d1.sum())
        return dict(dl1=float(d1.sum()), dl1_scalar=float(d1[0]), dK1=dk, lam=lam, Mh=RG2.sm_side(lam, mu)['Mh'])
    base = lam_of(W)
    res['base'] = base
    log(f"base (projected, own loop): dl1 {base['dl1']:+.6e} (scalars {base['dl1_scalar']:+.6e}) dK1 {base['dK1']:+.6e} "
        f"lam {base['lam']:+.8f} M_h {base['Mh']:.6f} (record {fin['Mh_dK1']:.6f})")
    # the second doublet's four states taken out of the heavy scalar set
    Ms0 = W.Ms(1.0, 0.0) / v ** 2
    wq = np.array([float(q @ Ms0 @ q) for q in W.Q.T])
    sel = np.abs(wq - gap) < 1e-6
    res['n_H2_states'] = int(sel.sum())
    Qfull = W.Q.copy()
    W.Q = Qfull[:, ~sel]
    no = lam_of(W)
    W.Q = Qfull
    res['without_H2'] = no
    res['H2_share'] = dict(dl1=base['dl1'] - no['dl1'], dK1=base['dK1'] - no['dK1'], lam=base['lam'] - no['lam'],
                           Mh=base['Mh'] - no['Mh'])
    log(f"second doublet ({int(sel.sum())} real states at {gap:.6f}) taken out of the loop: dl1 {no['dl1']:+.6e} dK1 "
        f"{no['dK1']:+.6e} lam {no['lam']:+.8f} M_h {no['Mh']:.6f}; its share: {res['H2_share']}")
    # the same share when the loop scale of those states is their own mass: only the logarithm changes
    L2 = math.log(mu ** 2 / mH2 ** 2)
    res['log_mR2_over_mH2'] = L2
    Wm = RG2.Loop(R, gw['M1']['c'] if False else r['sd'].sol(math.log(mu)), *R.hs.unpack(r['su'].sol(math.log(mu))), v,
                  li['r'], li['lam_h'], mH2)
    b2 = lam_of(Wm)
    Qf2 = Wm.Q.copy(); w2 = np.array([float(q @ (Wm.Ms(1.0, 0.0) / v ** 2) @ q) for q in Qf2.T])
    Wm.Q = Qf2[:, ~(np.abs(w2 - gap) < 1e-6)]
    n2 = lam_of(Wm)
    res['H2_share_at_own_scale'] = dict(dl1=b2['dl1'] - n2['dl1'], dK1=b2['dK1'] - n2['dK1'])
    lam_alt = 4 * (pl['Lh'] - (pl['K'] + base['dK1'] - res['H2_share']['dK1'] + res['H2_share_at_own_scale']['dK1']) ** 2
                   / (4 * Bg)) + tr['dl'] + base['dl1'] - res['H2_share']['dl1'] + res['H2_share_at_own_scale']['dl1']
    res['H2_at_own_scale'] = dict(lam=lam_alt, Mh=RG2.sm_side(lam_alt, mu)['Mh'])
    res['H2_at_own_scale']['dMh'] = res['H2_at_own_scale']['Mh'] - base['Mh']
    log(f"ln(m_R^2/m_H2^2) = {L2:.3f}; the second doublet's share with its own mass as the loop scale: "
        f"{res['H2_share_at_own_scale']}; M_h then {res['H2_at_own_scale']['Mh']:.6f} (shift {res['H2_at_own_scale']['dMh']:+.4f} GeV)")
    # fit range in b
    res['range'] = {}
    for nm, ts in (('default 0.008-0.050', None), ('half 0.004-0.025', tuple(0.5 * t for t in (0.008, 0.014, 0.020, 0.026, 0.032, 0.038, 0.044, 0.050))),
                   ('double 0.016-0.100', tuple(2.0 * t for t in (0.008, 0.014, 0.020, 0.026, 0.032, 0.038, 0.044, 0.050))),
                   ('quarter 0.002-0.0125', tuple(0.25 * t for t in (0.008, 0.014, 0.020, 0.026, 0.032, 0.038, 0.044, 0.050)))):
        o = {}
        for mode in ('proj', 'exact'):
            kw = {} if ts is None else dict(ts=ts)
            c2, c4 = W.b_coefs(1.0, mode, **kw)
            d1 = 4 * c4 / v ** 4
            D = []
            for da in (1.5e-3, 3e-3):
                p2, _ = W.b_coefs(1 + da, mode, **kw); m2, _ = W.b_coefs(1 - da, mode, **kw)
                D.append((p2 - m2) / (2 * da))
            dk = float((((4 * D[0] - D[1]) / 3) / (2 * v ** 4)).sum())
            lam = 4 * (pl['Lh'] - (pl['K'] + dk) ** 2 / (4 * Bg)) + tr['dl'] + float(d1.sum())
            o[mode] = dict(dl1=float(d1.sum()), dK1=dk, lam=lam, Mh=RG2.sm_side(lam, mu)['Mh'])
        res['range'][nm] = o
        log(f"fit range in b {nm}: projected M_h {o['proj']['Mh']} exact {o['exact']['Mh']}")
    # level crossing scale: where the light level and the second doublet meet along b at a = 1 (exact spectra)
    Ms_b = lambda b: np.linalg.eigvalsh(W.Ms(1.0, b) / v ** 2)
    D = list(R.H.DOUB)
    lev = []
    for b in (0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.07, 0.1):
        M = W.Ms(1.0, b) / v ** 2
        wl = np.linalg.eigvalsh(M)
        small = np.sort(np.abs(wl))[:26]
        lev.append(dict(b=b, small=small.tolist()))
        log(f"  b {b:.3f}: smallest |m^2|/v^2 of the full scalar matrix: {['%.5f' % q for q in small[10:26]]}")
    res['levels_along_b'] = lev
finally:
    RG2.restore()
# the sAF interval from the stored five points (Q10)
F = F3.load(F3.J3 / 'gljn3' / 'out' / 'F_c1_it1.json')
pts = sorted([(q['sAF'], q['Mh_dK1']) for q in F['points']])
xs = np.array([q[0] for q in pts]); ys = np.array([q[1] for q in pts])
def edge(target):
    for i in range(len(xs) - 1):
        if (ys[i] - target) * (ys[i + 1] - target) <= 0:
            xl = xs[i] + (target - ys[i]) * (xs[i + 1] - xs[i]) / (ys[i + 1] - ys[i])
            idx = np.argsort(np.abs(xs - xl))[:3]
            co = np.polyfit(xs[idx], ys[idx], 2)
            rts = [float(z.real) for z in np.roots([co[0], co[1], co[2] - target]) if abs(z.imag) < 1e-12 and xs[i] - 1e-12 <= z.real <= xs[i + 1] + 1e-12]
            cub = np.polyfit(xs - xs[2], ys, 4)
            rc = [float(z.real) + xs[2] for z in np.roots(cub - np.array([0, 0, 0, 0, target])) if abs(z.imag) < 1e-10 and xs[i] <= z.real + xs[2] <= xs[i + 1]]
            return dict(linear=float(xl), quadratic=rts, quartic_through_all_five=rc)
res['interval'] = dict(points=pts, edge_128p2=edge(128.2), edge_122p2=edge(122.2),
                       slope_central=float((ys[3] - ys[1]) / (xs[3] - xs[1])), builder=F.get('interval'),
                       dlnMh_dlnsAF=float((ys[3] - ys[1]) / (xs[3] - xs[1]) * xs[2] / ys[2]),
                       dlna_dlnsAF=None)
log('sAF interval from the stored five points:', res['interval'])
F3.dump(OUT / f'a05_seconddoublet_run{RUN}.json', res)
log('written')
