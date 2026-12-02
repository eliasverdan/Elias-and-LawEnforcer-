# Referee job g08 (Q12): the Higgs mass, at iteration 0 (couplings sqrt2 M_i / v_A, A's boundary, the amplitude and
# (y, s) re-solved by an own secant iteration, own matching in the engine's convention), at the pool's points that
# OTHER reasonable rules would have picked: the 0.2409 point nearest a target of 0.30 (new BF Q), the fit with BR
# < 1e-2 nearest 0.40 (f_3 0.1921, new FREE P), and the nearest fit for a target of 0.45-0.50 (f_3 0.4551, new BF Q).
# A reading for Q12, not a run of the chain: no closure, no ORDER, no neutrino side in the point's own frame.
import math, json, time, importlib
import rg2_lib as RL2
importlib.reload(RL2)
t00 = time.time()
A = json.load(open(HE.GLMF / 'glhe' / 'out' / 'A.json'))
p = dict(HE.P134); bhat = np.array(A['b_R6'], float); aA = A['a']; yA = A['y']; sA = A['s']
pool = json.loads((HERE / 'out' / 'rg2_pool_run1.json').read_text(encoding='utf-8'))['ranked']
vA = 132670765110289.45
want = [('T=0.30: 0.2409 (new BF Q)', lambda q: q['origin'] == 'new BF Q' and abs(q['f3'] - 0.240855) < 2e-6),
        ('K4 if its range began at 0.19: 0.1921', lambda q: abs(q['f3'] - 0.192078) < 2e-6),
        ('T=0.45-0.50: 0.4551 (new BF Q)', lambda q: q['origin'] == 'new BF Q' and abs(q['f3'] - 0.455092) < 2e-6)]
out = {}


def solve0(log):
    hist = []

    def F(a, ys):
        lf, r = HE.fixed_point(R, HE.c0_L1(R, p, a * bhat), 1, ys[0], ys[1], tol=1e-11)
        if lf is None:
            lf, r = HE.fixed_point(R, HE.c0_L1(R, p, a * bhat), 1, yA, sA, tol=1e-11)
        if lf is None:
            raise RuntimeError('fixed point failed at a %r: %r' % (a, r))
        hist.append((a, lf['RG']))
        return lf['RG'], (lf['y'], lf['s'])
    f0, ys = F(aA, (yA, sA))
    a1 = aA - f0 / 0.2485
    a1 = min(max(a1, 0.7 * aA), 1.3 * aA)
    f1, ys = F(a1, ys)
    aa, ff = [aA, a1], [f0, f1]
    for it in range(14):
        if abs(ff[-1]) < 3e-12:
            break
        an = aa[-1] - ff[-1] * (aa[-1] - aa[-2]) / (ff[-1] - ff[-2])
        an = min(max(an, 0.4 * aA), 1.8 * aA)
        fn, ys = F(an, ys)
        aa.append(an); ff.append(fn)
    return aa[-1], ys, ff[-1], hist


try:
    for name, sel in want:
        t0 = time.time()
        q = [x for x in pool if sel(x)]
        assert len(q) == 1, (name, len(q))
        q = q[0]
        f = [math.sqrt(2) * m / vA for m in q['M']]
        RL2.restore(); RL2.setting(f)
        a, ys, res, hist = solve0(log)
        r = HE.evaluate(R, HE.c0_L1(R, p, a * bhat), ys[0], ys[1], want_gw=True)
        gw = RL2.gw_own(R, r)
        conv = 'M1' if 'M1' in gw else 'EXT'
        m = RL2.matching(R, r, sig=1, conv=conv, gw=gw, modes=('proj', 'exact'))
        mm = m['modes']
        hs_ = RL2.hessian_own(R, gw[conv]['c'])
        ent = dict(f=f, BR=q['BR'], a=a, y=ys[0], s=ys[1], RG=res, strict_RG=hist[0][1], conv=conv, k=m['k'], v=m['v'],
                   Mh=mm['proj']['Mh'], Mh_dK1=mm['proj']['Mh_dK1'], Mh_dK1_exact=mm['exact']['Mh_dK1'],
                   long_lived=mm['proj']['sm']['long_lived'], hess=dict(nzero=hs_['nzero'], n_neg=hs_['n_neg'],
                                                                        low=hs_['lowest_nonzero']))
        out[name] = ent
        log(f"{name}: f {f} BR {q['BR']:.4e}; RG at A's boundary {hist[0][1]:+.3e}; a {a:.8f} (A {aA:.8f}) in "
            f"{len(hist)} fixed points, RG {res:+.1e}; conv {conv} k {m['k']:.6f}; M_h {mm['proj']['Mh']:.4f}, with dK1 "
            f"{mm['proj']['Mh_dK1']:.4f} (exact spectra {mm['exact']['Mh_dK1']:.4f}); long-lived {ent['long_lived']}; Hessian "
            f"zero modes {hs_['nzero']}, negative {hs_['n_neg']}, lowest non-zero {hs_['lowest_nonzero']:.6f} "
            f"[{time.time() - t0:.0f} s]")
        RL2.dump(OUT / f"g08_variants_{len(out)}_run{RUN}.json", out)
finally:
    RL2.restore()
log(f'g08 done in {time.time() - t00:.0f} s')
