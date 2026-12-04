"""Referee 2, check C: a cheap search tailored to the aligned form (own 16-parameter fitter, not the engine).
 T1  many starts (half 'diagonal-informed': h, f solved from the down and charged-lepton masses on the diagonal,
     r from m_t; half log-uniform), every sign sector of F, G', s, t sampled; short fit, then a long polish of the best.
 T2  starts at the magnitudes of the known chi2 5.93 point with every sign assignment and every position of the
     minus sign of H.
Usage: python -u r2_search.py MODE CLASS NSTART SEED  (MODE T1|T2; CLASS ppm|ppp; sII fixed -1), NO, record windows,
NuFIT 6.0. Every end point with chi2 <= 12 is re-evaluated with the engine."""
import sys, json, math, time, itertools, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent))
import r2_own as O
import numpy as np
T = O.T
F0, S0 = O.F0, O.S0
_D = {}


def _data():
    if 'v' not in _D:
        _D['v'], _D['s'], _D['d'] = O.data('NO')
    return _D['v'], _D['s']


def task(args):
    p0, signs, nfev, jac, sII = args
    vals, sig = _data()
    p, c2, viol, mp = O.fit(np.asarray(p0), vals, sig, signs=signs, sII=sII, max_nfev=nfev, jac=jac)
    return p.tolist(), c2, viol, mp


def starts_T1(n, seed, signs):
    vals, _ = _data()
    mt, md, me = vals[2], vals[3:6], vals[6:9]
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < n:
        p = np.zeros(16)
        if rng.uniform() < 0.5:
            a = md * rng.choice([-1.0, 1.0], 3); b = me * rng.choice([-1.0, 1.0], 3)
            h = (3 * a + b) / 4; f = (a - b) / 4
            h = h * np.exp(0.7 * rng.normal(size=3)); f = f * np.exp(0.7 * rng.normal(size=3))
            perm = rng.permutation(3); h, f = h[perm], f[perm]
            neg = int((h < 0).sum())
            want = int(sum(1 for s in signs if s < 0))
            if want == 1:
                if neg == 2:
                    h, f = -h, -f
                    neg = 1
                if neg != 1:
                    continue
                k = int(np.where(h < 0)[0][0]); order = [i for i in range(3) if i != k] + [k]
                h, f = h[order], f[order]
            else:
                if neg == 3:
                    h, f = -h, -f
                    neg = 0
                if neg != 0:
                    continue
            habs = np.abs(h)
        else:
            habs = np.exp(rng.uniform(math.log(1e-4), math.log(3.0), 3))
            f = np.exp(rng.uniform(math.log(1e-4), math.log(3.0), 3)) * rng.choice([-1.0, 1.0], 3)
            h = habs * np.array(signs, float)
        s = math.exp(rng.uniform(math.log(0.05), math.log(20.0))) * rng.choice([-1.0, 1.0])
        r = mt / max(np.max(np.abs(h + s * f)), 1e-12)
        g = np.exp(rng.uniform(math.log(1e-5), math.log(0.1), 3)) * rng.choice([-1.0, 1.0], 3)
        t = np.exp(rng.uniform(math.log(0.1), math.log(100.0), 3)) * rng.choice([-1.0, 1.0], 3)
        p[0:3] = np.log(habs); p[3:6] = np.arcsinh(f / F0); p[6:9] = np.arcsinh(g / F0)
        p[9] = math.log(min(max(r, 1e-2), 1e4)); p[10] = math.asinh(s / S0); p[11:14] = np.arcsinh(t / S0)
        p[14] = rng.normal(0, 2.0); p[15] = rng.choice([-10.0, 0.0, 10.0]) + rng.normal(0, 1.0)
        out.append(p)
    return out


def starts_T2(seed):
    ph = [json.loads(l) for l in open(HERE.parent / 'pta2_posthoc.jsonl')]
    p = O.from_engine(ph[0]['x'])
    rng = np.random.default_rng(seed)
    out = []
    for pos in range(3):
        order = {0: [2, 1, 0], 1: [0, 2, 1], 2: [0, 1, 2]}[pos]      # which |h|, |f| magnitude sits on the minus family (index 2)
        for sf in itertools.product([-1, 1], repeat=3):
            for sg in itertools.product([-1, 1], repeat=3):
                for ss, stu, stD in itertools.product([-1, 1], repeat=3):
                    q = p.copy()
                    q[0:3] = p[0:3][order]
                    q[3:6] = np.abs(p[3:6][order]) * np.array(sf)
                    q[6:9] = np.abs(p[6:9]) * np.array(sg)
                    q[10] = abs(p[10]) * ss; q[11] = abs(p[11]) * stu; q[13] = abs(p[13]) * stD
                    q = q + 0.02 * rng.normal(size=16)
                    out.append(q)
    return out


def main():
    mode, cls, n, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    signs = (1, 1, -1) if cls == 'ppm' else (1, 1, 1)
    sII = float(sys.argv[5]) if len(sys.argv) > 5 else -1.0
    from concurrent.futures import ProcessPoolExecutor
    t0 = time.time()
    vals, sig = _data()
    st = starts_T1(n, seed, signs) if mode == 'T1' else starts_T2(seed)
    print(f'{mode} class {cls} sII {sII:+.0f}: {len(st)} starts, seed {seed}', flush=True)
    with ProcessPoolExecutor(11) as ex:
        nf1 = 150 if mode == 'T1' else 300
        r1 = list(ex.map(task, [(q.tolist(), signs, nf1, '2-point', sII) for q in st], chunksize=8))
        c1 = np.array([r[1] + (1e6 if r[2] > 0.01 else 0) for r in r1])
        print(f'  stage a ({nf1} iterations): quantiles of chi2 (0, 1, 10, 50 %) {np.quantile(c1, [0, .01, .1, .5]).round(2).tolist()}; '
              f'<= 9: {int((c1 <= 9).sum())}; <= 30: {int((c1 <= 30).sum())}; <= 100: {int((c1 <= 100).sum())}  ({time.time()-t0:.0f} s)', flush=True)
        idx = np.argsort(c1)[:(220 if mode == 'T1' else 130)]
        r2 = list(ex.map(task, [(r1[i][0], signs, 1500, '3-point', sII) for i in idx], chunksize=2))
    c2 = np.array([r[1] + (1e6 if r[2] > 0.01 else 0) for r in r2])
    print(f'  stage b (polish of the best, 1500 iterations, 3-point): sorted chi2 head {np.sort(c2)[:25].round(3).tolist()}  ({time.time()-t0:.0f} s)', flush=True)
    import pta2_models as A
    model = A.SignModel(premise='HA', form='V2', signs=signs, sII=sII, scales='programme')
    d60 = _D['d']
    seen = []
    for i in np.argsort(c2):
        if c2[i] > 12:
            break
        p = np.array(r2[i][0])
        sm = T.summary(model, O.to_engine(p), d60)
        key = (round(sm['chi2'], 2), round(math.log10(sm['m_lightest_low_eV']), 2))
        dup = key in seen
        seen.append(key)
        b = O.build(p, signs=signs, sII=sII)
        rec = dict(mode=mode, cls=cls, seed=seed, sII=sII, chi2_own=float(r2[i][1]), chi2_engine=sm['chi2'], max_pull=sm['max_pull'],
                   viol=sm['viol'], label=T.fit_label(sm['chi2'], sm['max_pull']), delta=sm['delta_pmns_deg'],
                   m_lightest=sm['m_lightest_low_eV'], vt_over_lo=b['vt'] / O.VT_BAND[0], v126=b['v126'],
                   h=b['h'].tolist(), f=b['f'].tolist(), g=b['g'].tolist(), r=b['r'], s=b['s'], tu=b['tu'], te=b['te'],
                   tD=b['tD'], x=O.to_engine(p).tolist(), pulls=sm['pulls'])
        with open(HERE / 'r2_search_hits.jsonl', 'a') as fh:
            fh.write(json.dumps(rec) + '\n')
        if not dup:
            print(f"  HIT chi2 own {r2[i][1]:.4f} engine {sm['chi2']:.4f} max pull {sm['max_pull']:.2f} {rec['label']}; delta {sm['delta_pmns_deg']:.1f}; "
                  f"m_light {sm['m_lightest_low_eV']:.3e}; vt/lo {rec['vt_over_lo']:.4f}; H {np.round(b['h'],5).tolist()} F {np.round(b['f'],5).tolist()} "
                  f"G' {np.round(b['g'],6).tolist()} r {b['r']:.4g} s {b['s']:.4g} tu {b['tu']:.4g} te {b['te']:.4g} tD {b['tD']:.4g}", flush=True)
    print(f'  end points with chi2 <= 9 (admissible): {int((c2 <= 9).sum())} of {len(c2)} polished; <= 12: {int((c2 <= 12).sum())}; '
          f'distinct (chi2, m_lightest) keys <= 12: {len(set(seen))}; total {time.time()-t0:.0f} s', flush=True)


if __name__ == '__main__':
    main()
