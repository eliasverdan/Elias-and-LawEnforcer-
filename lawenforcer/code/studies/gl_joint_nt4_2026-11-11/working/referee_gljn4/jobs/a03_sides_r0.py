# Referee job Q2 (which term of the running mixes 125 into 84 and 136 into 93) and Q8 (side read-outs at K1,
# iteration 1): the second doublet's share of the matching; the scale row with B recomputed, through rg2_lib (the
# test's row goes through ref_lib); the b84 factor beyond 1.10; the deeper doublet point's arithmetic.
import importlib, math, time, json
import rf4_lib as F4
importlib.reload(F4)
import rf3_lib as F3
import rg2_lib as RG2
import ref_lib as RF
S = R.S; C = S.C; B = S.M.B
K16 = 16 * math.pi ** 2
res = dict(job=JOBNAME, run=RUN)
p = dict(HE.P134); sig = 1
d4 = F4.load(F4.BOUT / 'S2_c1_it1.json'); fb = d4['final_boundary']; fin = d4['final']
b4 = np.array([fb['bhat'][j - F4.NN] for j in F4.SRC]); a, y, s = fb['a'], fb['y'], fb['s']

# ---- 1. the mixing terms of the one-loop beta function at the boundary (zero charged couplings)
c0 = np.asarray(HE.c0_L1(R, p), float)
Gm = S.Gm
res['Gm_shape'] = list(Gm.shape)
blk = {nm: np.arange(C.off[nm], C.off[nm] + 2 * C.nc[nm]) for nm in ('R', 'L', 'P', 'S')}
rng = np.random.default_rng(5512087)
def content(k):
    """the smallest sets of fields on which invariant k does not vanish (random points on those fields only)."""
    out = []
    names = ['R', 'L', 'P', 'S']
    import itertools
    for n_ in (1, 2, 3, 4):
        for sub in itertools.combinations(names, n_):
            if any(set(q) <= set(sub) for q in out):
                continue
            x = np.zeros(C.n)
            for nm in sub:
                x[blk[nm]] = rng.normal(size=len(blk[nm]))
            if abs(float(np.asarray(B.val(x))[k])) > 1e-9 * float(np.linalg.norm(x)) ** 4:
                out.append(''.join(sub))
    return out
res['content'] = {str(k): content(k) for k in F4.SRC + F4.PART}
log('field content of the eight charged invariants:', res['content'])
res['mixing'] = {}
for (m_, l_) in ((84, 125), (125, 84), (93, 136), (136, 93), (84, 84), (125, 125), (93, 93), (136, 136), (86, 127), (127, 86),
                 (85, 127), (85, 128), (86, 128)):
    vec = 0.5 * (Gm[m_, :, l_] + Gm[m_, l_, :])
    prod = vec * c0
    idx = np.argsort(-np.abs(prod))[:6]
    tot = float(prod.sum()) / K16
    ent = dict(rate_from_quartics=tot, terms=[dict(k=int(k), coef=float(vec[k]), c0=float(c0[k]), product=float(prod[k]),
                                                   content=content(int(k))) for k in idx if abs(prod[k]) > 1e-12])
    res['mixing'][f'{m_}<-{l_}'] = ent
    log(f"d beta_{m_} / d c_{l_} from the quartic term at Lambda_b: {tot:+.6f}; terms {ent['terms']}")
L_ = math.log(HE.LB / HE.ST.mend)
res['ln_Lb_over_mR'] = L_
log(f'ln(Lambda_b / m_R) = {L_:.4f}')
F4.dump(OUT / f'a03_mixing_run{RUN}.json', res)

# ---- 2. K1 final point: the second doublet's share, the scale rows, the deeper point
RG2.setting(d4['f_in'])
try:
    bdir = F4.tied(b4, 1.0)
    r = F4.ev(HE, R, p, a * bdir, y, s, gw=True)
    gw = RG2.gw_own(R, r)
    m = RG2.matching(R, r, sig=sig, conv='M1', gw=gw, modes=('proj',))
    W = m['_W']; li = m['_light']; pl = m['plane']; tr = m['tree']; Bg = m['B']; v = m['v']; mu = HE.ST.mend
    wD = np.array(li['wD']); gap = float(wD[4] - wD[0]) if li['deg'] == 4 else None
    mH2 = math.sqrt(gap) * v
    res.update(gap=gap, mH2=mH2, mH2_over_mR=mH2 / mu, v=v, mu=mu, K=pl['K'], Lh=pl['Lh'], B=Bg)
    log(f"light level {wD[0]:.7f} (deg {li['deg']}), next doublet level {wD[4]:.7f}: gap {gap:.6f}; m_H2 = sqrt(gap) v = "
        f"{mH2:.4e} GeV = {mH2 / mu:.4f} m_R")

    def lam_of(Wx):
        c2, c4 = Wx.b_coefs(1.0, 'proj', deg=3)
        d1 = 4 * c4 / Wx.v ** 4
        D = []
        for da in (1.5e-3, 3e-3):
            p2, _ = Wx.b_coefs(1 + da, 'proj', deg=3); m2, _ = Wx.b_coefs(1 - da, 'proj', deg=3)
            D.append((p2 - m2) / (2 * da))
        DR = (4 * D[0] - D[1]) / 3
        dk = float((DR / (2 * Wx.v ** 4)).sum())
        lam = 4 * (pl['Lh'] - (pl['K'] + dk) ** 2 / (4 * Bg)) + tr['dl'] + float(d1.sum())
        return dict(dl1=float(d1.sum()), dK1=dk, lam=lam, Mh=RG2.sm_side(lam, mu)['Mh'])
    base = lam_of(W)
    Ms0 = W.Ms(1.0, 0.0) / v ** 2
    wq = np.array([float(q @ Ms0 @ q) for q in W.Q.T])
    sel = np.abs(wq - gap) < 1e-6
    Qfull = W.Q.copy(); W.Q = Qfull[:, ~sel]
    no = lam_of(W); W.Q = Qfull
    res['second_doublet'] = dict(base=base, without=no, n_states=int(sel.sum()),
                                 share=dict(dl1=base['dl1'] - no['dl1'], dK1=base['dK1'] - no['dK1'],
                                            lam=base['lam'] - no['lam'], Mh=base['Mh'] - no['Mh']))
    log(f"base (own loop, projected) M_h {base['Mh']:.6f} (record {fin['Mh_dK1']:.6f}); the second doublet "
        f"({int(sel.sum())} real states) taken out of the loop: M_h {no['Mh']:.6f}; its share {res['second_doublet']['share']}")
    Wm = RG2.Loop(R, r['sd'].sol(math.log(mu)), *R.hs.unpack(r['su'].sol(math.log(mu))), v, li['r'], li['lam_h'], mH2)
    b2 = lam_of(Wm)
    Qf2 = Wm.Q.copy(); w2 = np.array([float(q @ (Wm.Ms(1.0, 0.0) / v ** 2) @ q) for q in Qf2.T])
    Wm.Q = Qf2[:, ~(np.abs(w2 - gap) < 1e-6)]
    n2 = lam_of(Wm)
    sh2 = dict(dl1=b2['dl1'] - n2['dl1'], dK1=b2['dK1'] - n2['dK1'])
    lam_alt = 4 * (pl['Lh'] - (pl['K'] + base['dK1'] - res['second_doublet']['share']['dK1'] + sh2['dK1']) ** 2
                   / (4 * Bg)) + tr['dl'] + base['dl1'] - res['second_doublet']['share']['dl1'] + sh2['dl1']
    res['second_doublet']['at_own_scale'] = dict(share=sh2, lam=lam_alt, Mh=RG2.sm_side(lam_alt, mu)['Mh'],
                                                 dMh=RG2.sm_side(lam_alt, mu)['Mh'] - base['Mh'])
    log(f"with the second doublet's own mass as its loop scale: M_h shift {res['second_doublet']['at_own_scale']['dMh']:+.4f} GeV")
    # tree-level estimate of what integrating the second doublet at its own mass instead of at m_R would do: the
    # running of lambda between m_H2 and m_R with one more doublet is not in the SM two-loop run below m_R
    res['deeper_point'] = dict(ratio=(pl['K'] ** 2 / (4 * pl['Lh'])) / (Bg / 2),
                               ratio_with_dK1=((pl['K'] + base['dK1']) ** 2 / (4 * pl['Lh'])) / (Bg / 2),
                               lam=base['lam'], fubini=8 * math.pi ** 2 / (3 * abs(base['lam'])),
                               needed=4 * math.log(6.62e41 * mu))
    log('deeper doublet point (arithmetic from own K, Lh, B, dK1):', res['deeper_point'])
    # scale rows through rg2_lib
    below = RF.run_below(R, r, x_min=0.45)
    rows = []
    for x in (0.5, 0.7, 1.0, 1.5, 2.0):
        t = math.log(x * mu); mux = x * mu
        if x < 1:
            c = below[1].sol(t); g, fam = R.hs.unpack(below[0].sol(t))
        else:
            c = r['sd'].sol(t); g, fam = R.hs.unpack(r['su'].sol(t))
        lx = RG2.light_own(R, c, sig); px = RG2.plane_own(R, c, lx['r'], lx['Vpp']); tx = RG2.tree_own(R, c, lx['r'], lx['lam_h'], lx['Vpp'])
        Wx = RG2.Loop(R, c, g, fam, v, lx['r'], lx['lam_h'], mux)
        d1, _ = Wx.thresholds('proj'); k1, _ = Wx.dK1('proj'); dk = float(k1.sum())
        A_, B_, _ = RG2.AB(R, c, g, fam)
        lamH = 4 * (px['Lh'] - (px['K'] + dk) ** 2 / (4 * Bg)) + tx['dl'] + float(d1.sum())
        lamB = 4 * (px['Lh'] - (px['K'] + dk) ** 2 / (4 * B_)) + tx['dl'] + float(d1.sum())
        row = dict(x=x, B_mu=B_, Mh_B_held=RG2.sm_side(lamH, mux)['Mh'], Mh_B_mu=RG2.sm_side(lamB, mux)['Mh'])
        rows.append(row)
        log(f"  scale x {x:.2f}: B held {row['Mh_B_held']:.6f} | B(mu') {B_:.6e} -> {row['Mh_B_mu']:.6f}")
    res['scale_rows'] = rows
    res['scale_rows_builder'] = F4.load(F4.BOUT / 'M_c1_it1.json').get('scale')
    F4.dump(OUT / f'a03_sides_part_run{RUN}.json', res)
    # the b84 factor beyond the builder's last point
    res['fine84'] = []
    x0 = (a, y, s)
    for fac in (1.10, 1.12, 1.14, 0.91):
        bf = b4.copy(); bf[0] *= fac
        t1 = time.time()
        xx, ok, hist = F3.newton_own(HE, R, p, F4.tied(bf, 1.0), sig, (x0[0] * (1 + 1.5 * (fac - 1)), x0[1], x0[2]))
        ent = dict(factor=fac, ok=ok, a=float(xx[0]))
        if ok:
            rec = F4.record(HE, R, RG2, p, xx[0] * F4.tied(bf, 1.0), float(xx[1]), float(xx[2]), sig)
            ent.update(Mh_dK1=rec['Mh_dK1'], tb=rec['tb'], k=rec['k'], long_lived=rec['long_lived'], RG=rec['RG'])
        res['fine84'].append(ent)
        log(f"  b84 factor {fac}: ok {ok} a {xx[0]:.6f} M_h with dK1 {ent.get('Mh_dK1')} long-lived {ent.get('long_lived')} "
            f"[{time.time() - t1:.0f} s]")
finally:
    RG2.restore()
F4.dump(OUT / f'a03_sides_run{RUN}.json', res)
log('written')
