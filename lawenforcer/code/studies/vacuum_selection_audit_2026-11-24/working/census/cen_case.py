"""cen_case.py -- one census entry: (group, highest weight) -> Casimir verdict, crossing LP, multistart, orbit description."""
import json, os, sys, time
from fractions import Fraction
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cen_lie import group, build_rep, check_rep, structure_constants
from cen_core import (Engine, spectrum_string, channel_samples, channel_raw, tabulate, span_rank, weights_of, span_lp, rat, exact_certificate,
                      real_structure, real_engine, stabiliser)

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cen_results')
os.makedirs(OUT, exist_ok=True)
FCACHE = {}
SMALLEST = {'A': lambda n: [1] + [0] * (n - 1), 'B': lambda n: [1] + [0] * (n - 1), 'C': lambda n: [1] + [0] * (n - 1),
            'D': lambda n: [1] + [0] * (n - 1), 'E': lambda n: [1] + [0] * (n - 1), 'G': lambda n: [1, 0],
            'F': lambda n: [0, 0, 0, 1]}


def fconst(typ, n):
    if (typ, n) not in FCACHE:
        rs = group(typ, n)
        rep = build_rep(rs, SMALLEST[typ](n))
        FCACHE[(typ, n)] = structure_constants(rep['Ts'], rep['kappa'])
    return FCACHE[(typ, n)]


def fstr(x):
    return str(Fraction(x)) if isinstance(x, Fraction) else f'{x:.6g}'


def ratlist(v):
    out = []
    for x in v:
        r = rat(x, 5000)
        out.append(str(r) if r is not None else f'{x:.8g}')
    return out


def describe(eng, H, f, es=None, et=None):
    H = H / np.linalg.norm(H)
    F, _, M = eng.F_grad(H)
    spec, nzero = spectrum_string(M)
    st = stabiliser(M, f)
    out = dict(F=F, spectrum=spec, unbroken=nzero, subgroup=st['name'], mu2=eng.moment2(H))
    if es is not None:
        p, q = weights_of(eng, H, es, et)
        out['p'] = [float(x) for x in p]
        if q is not None:
            out['q'] = [float(x) for x in q]
    return out


def sample_vectors(d, n, rng, real, special):
    Hs = []
    for i in range(n):
        H = rng.normal(size=d) + (0 if real else 1j * rng.normal(size=d))
        if i % 3 == 1:
            mask = rng.random(d) < min(1.0, 3.0 / d)
            mask[rng.integers(d)] = True
            H = H * mask
        if i % 3 == 2 and special is not None:
            H = special + rng.choice([0.05, 0.3, 1.0]) * H / np.linalg.norm(H)
        Hs.append(H / np.linalg.norm(H))
    return Hs


def analyse_engine(eng, f, CA, hwvec, nstart, seedvecs, log, real, extra_samples=12, maxsamples=None, do_lp=True, seed=1):
    rng = np.random.default_rng(seed)
    d = eng.d
    res = {}
    t0 = time.time()
    gen = [rng.normal(size=d) + (0 if real else 1j * rng.normal(size=d)) for _ in range(2)]
    raws = [channel_raw(eng, H) for H in gen]
    Hall = list(gen)
    es, P0, et, Q0 = tabulate(raws, real)
    ns, nt = len(es), (0 if real else len(et))
    nsamp = ns + nt + extra_samples
    if maxsamples:
        nsamp = min(nsamp, maxsamples)
    k = es ** 2 + 0.25 * CA * es
    res.update(es=es.tolist(), k=k.tolist(), et=(None if real else et.tolist()), ns=ns, nt=nt)
    log(f'   s-channel w_R: {ratlist(es)}')
    log(f'   k_R = w^2 + C_A w/4: {ratlist(k)}')
    if not real:
        log(f'   t-channel eigenvalues: {ratlist(et)}')
    Fh = eng.F(hwvec)
    res['F_ref'] = Fh
    top = int(np.argmax(es))
    if do_lp:
        # adaptive sampling: add vectors until the affine span of the invariant vectors z = (p, q) has stabilised
        while True:
            new = sample_vectors(d, 8, rng, real, hwvec)
            raws += [channel_raw(eng, H) for H in new]
            Hall += new
            es2, P, et2, Q = tabulate(raws, real)
            assert len(es2) == ns and (real or len(et2) == nt), 'new eigenvalues appeared in sampling'
            Zt = P if real else np.hstack([P, Q])
            r_now = span_rank(Zt)
            if len(Hall) >= r_now + 9 or len(Hall) >= nsamp + 2:
                break
        Fs = np.array([eng.F(H) for H in Hall])
        res['resF'] = float(np.abs(P @ k - Fs).max())
        Z = P if real else np.hstack([P, Q])
        c = np.concatenate([k, np.zeros(Z.shape[1] - ns)])
        lpmax, zstar, mult, r, smin, gap = span_lp(Z, c)
        res.update(lp=lpmax, lp_p=zstar[:ns].tolist(), span_rank=r, span_smin=smin, span_gap=gap, nsamples=len(Z))
        # verify the dual identity on fresh vectors
        fresh = sample_vectors(d, 6, rng, real, hwvec)
        worst = 0.0
        for H in fresh:
            p, q = weights_of(eng, H, es, et)
            z = p if real else np.concatenate([p, q])
            worst = max(worst, abs(lpmax - eng.F(H) - mult @ z))
        res['dual_resid'] = float(worst)
        res['dual_mult'] = mult.tolist()
        log(f'   F = k.p residual {res["resF"]:.1e}; invariant span rank {r} (n_s = {ns}, n_t = {nt}); LP bound {lpmax:.8f}; '
            f'dual identity residual on fresh vectors {worst:.1e}')
        log(f'   LP optimum p = {np.round(zstar[:ns], 6).tolist()}')
        # crossing matrix
        if not real:
            rankP = int(np.linalg.matrix_rank(P, tol=1e-8))
            X, *_ = np.linalg.lstsq(P, Q, rcond=None)
            X = X.T
            resX = float(np.abs(P @ X.T - Q).max())
            res.update(rankP=rankP, resX=resX)
            res['crossing_exists'] = bool(rankP == ns and resX < 1e-8)
            if res['crossing_exists']:
                res['X'] = X.tolist()
            log(f'   crossing: rank of p-samples {rankP}/{ns}, fit residual {resX:.1e} -> '
                + ('q = X p holds' if res['crossing_exists'] else 'q is NOT a linear function of the Casimir weights p (span LP used)'))
    # multistart
    t1 = time.time()
    ms = eng.maximise(nstart=nstart, seeds=seedvecs)
    Fs_ms = np.array([m[0] for m in ms])
    res['ms_max'] = float(Fs_ms[0])
    res['ms_ends'] = sorted(set(np.round(Fs_ms, 6).tolist()), reverse=True)[:8]
    res['ms_nstart'] = nstart
    res['ms_hits'] = int(np.sum(np.abs(Fs_ms - Fs_ms[0]) < 1e-7 * abs(Fs_ms[0])))
    res['ref'] = describe(eng, hwvec, f, es, et if not real else None)
    res['max'] = describe(eng, ms[0][1], f, es, et if not real else None)
    res['top'] = top
    res['time'] = time.time() - t0
    return res, ms


def run_case(typ, n, lam, label, nstart=None, do_real=True, do_lp=True, maxsamples=None, quiet=False, save=True):
    lines = []

    def log(s):
        lines.append(s)
        if not quiet:
            print(s, flush=True)
    t0 = time.time()
    rs = group(typ, n)
    rep = build_rep(rs, lam)
    d = rep['d']
    ck = check_rep(rep, npairs=4)
    CA, CV, lam2 = float(rs.CA), float(rep['CV']), float(rep['lam2'])
    if nstart is None:
        nstart = 24 if d <= 60 else (12 if d <= 250 else 10)
    log(f'=== {label}: {typ}{n} {tuple(lam)}  dim {d}  {rep["reality"]}  C_V = {rep["CV"]}  |lam|^2 = {rep["lam2"]}  C_A = {rs.CA} '
        f'(checks: Chevalley {rep["chev_err"]:.0e}, Casimir {ck["cas_err"]:.0e}, closure {ck["closure_err"]:.0e})')
    f = fconst(typ, n)
    eng = Engine(rep['Ts'])
    # check that the cached structure constants fit this representation
    a, b = 0 + rs.n, 1 + rs.n
    C = (rep['Ts'][a] @ rep['Ts'][b] - rep['Ts'][b] @ rep['Ts'][a])
    rec = sum((1j * f[a, b, c]) * rep['Ts'][c] for c in range(len(rep['Ts'])) if abs(f[a, b, c]) > 1e-12)
    ferr = abs(C - rec).max() if not np.isscalar(rec) else abs(C).max()
    assert ferr < 1e-8, f'structure constants mismatch {ferr}'
    out = dict(label=label, typ=typ, n=n, lam=list(lam), dim=d, reality=rep['reality'], CV=str(rep['CV']), lam2=str(rep['lam2']),
               CA=str(rs.CA), dimG=rs.dimG)
    Fhw_exact = rep['lam2'] ** 2 + rs.CA * rep['lam2'] / 4
    out['F_hw_exact'] = str(Fhw_exact)
    hw = rep['hw']
    seeds = [hw] * max(2, nstart // 6)
    res, ms = analyse_engine(eng, f, CA, hw, nstart, seeds, log, real=False, do_lp=do_lp, maxsamples=maxsamples)
    Fh = res['F_ref']
    assert abs(Fh - float(Fhw_exact)) < 1e-8 * max(1, Fh), (Fh, Fhw_exact)
    k = np.array(res['k']); top = res['top']
    cas_ok = bool(k[top] >= k.max() - 1e-9 * max(1.0, abs(k).max()))
    res['casimir'] = cas_ok
    ratio_ms = res['ms_max'] / Fh
    status = None
    if cas_ok:
        status = 'PROVED-CASIMIR'
    elif ratio_ms > 1 + 1e-7:
        status = 'REFUTED'
    elif do_lp and res['lp'] <= Fh * (1 + 1e-7):
        status = 'PROVED-LP'
    else:
        status = 'NUMERICAL'
    # exact certificate
    if do_lp and status in ('PROVED-LP', 'PROVED-CASIMIR') and res.get('crossing_exists'):
        kf = [rat(x, 5000) for x in k]
        Xf = [[rat(x, 10 ** 6, 1e-9) for x in row] for row in res['X']]
        if all(x is not None for x in kf) and all(x is not None for row in Xf for x in row):
            colsum = all(sum(Xf[S][R] for S in range(len(Xf))) == 1 for R in range(len(kf)))
            ok, beta, alpha, strict = exact_certificate(kf, Xf, top)
            res['exact_cert'] = dict(ok=bool(ok), colsum=bool(colsum), strict=bool(strict),
                                     beta=({str(S): str(v) for S, v in beta.items()} if ok else None),
                                     alpha=([str(a) for a in alpha] if ok else None),
                                     k=[str(x) for x in kf], X=[[str(x) for x in row] for row in Xf])
            log(f'   exact certificate (rational X, column sums = 1: {colsum}): ' + (f'OK, strict = {strict}; beta = '
                + str({S: str(v) for S, v in beta.items() if v != 0}) + '; alpha = ' + str([str(a) for a in alpha]) if ok else 'not found'))
        else:
            res['exact_cert'] = dict(ok=False, reason='rationalisation failed')
            log('   exact certificate: rationalisation of X or k failed')
    res['status'] = status
    res['max_proved_lp'] = bool(do_lp and res['lp'] <= res['ms_max'] * (1 + 1e-7))
    out['complex'] = res
    log(f'   Casimir criterion: {"HOLDS" if cas_ok else "fails"}   LP/F(hw) = {res.get("lp", float("nan")) / Fh:.6f}   '
        f'multistart max/F(hw) = {ratio_ms:.8f}  ({res["ms_hits"]}/{nstart} starts at the top; end values {res["ms_ends"][:5]})')
    log(f'   hw : F = {Fh:.6f}  unbroken {res["ref"]["unbroken"]} [{res["ref"]["subgroup"]}]  masses: {res["ref"]["spectrum"]}')
    log(f'   max: F = {res["ms_max"]:.6f}  unbroken {res["max"]["unbroken"]} [{res["max"]["subgroup"]}]  |mu|^2/|lam|^2 = '
        f'{res["max"]["mu2"] / lam2:.4f}  masses: {res["max"]["spectrum"]}')
    log(f'   p(max) = {np.round(res["max"]["p"], 5).tolist()}')
    log(f'   STATUS (complex field): {status}' + ('  (the maximum value is proved by the LP)' if res['max_proved_lp'] and status == 'REFUTED' else '')
        + f'   [{time.time() - t0:.1f}s]')
    if rep['reality'] == 'real' and do_real:
        t1 = time.time()
        U, S, err = real_structure(eng, CV)
        engr, werr = real_engine(eng, U)
        cat = 2 * np.real(U.conj().T @ hw)
        cat = cat / np.linalg.norm(cat)
        seeds = [cat] * max(2, nstart // 6)
        rr, msr = analyse_engine(engr, f, CA, cat, nstart, seeds, log, real=True, do_lp=do_lp, maxsamples=maxsamples)
        rr['real_struct_err'] = max(err, werr)
        lp_tight = bool(do_lp and rr['lp'] <= rr['ms_max'] * (1 + 1e-7))
        rr['lp_tight'] = lp_tight
        rr['status'] = 'REAL-MAX-PROVED-LP' if lp_tight else 'REAL-MAX-NUMERICAL'
        rr['cat_is_max'] = bool(rr['ms_max'] <= rr['F_ref'] * (1 + 1e-7))
        out['real'] = rr
        log(f'   -- real field (real-structure error {max(err, werr):.0e}); reference = real part of the highest-weight vector')
        log(f'   LP/max = {rr.get("lp", float("nan")) / rr["ms_max"]:.6f}   max/F(Re hw) = {rr["ms_max"] / rr["F_ref"]:.6f}   '
            f'max/F(complex hw) = {rr["ms_max"] / Fh:.6f}  ({rr["ms_hits"]}/{nstart} at top; ends {rr["ms_ends"][:5]})')
        log(f'   Re hw: F = {rr["F_ref"]:.6f}  unbroken {rr["ref"]["unbroken"]} [{rr["ref"]["subgroup"]}]  masses: {rr["ref"]["spectrum"]}')
        log(f'   max  : F = {rr["ms_max"]:.6f}  unbroken {rr["max"]["unbroken"]} [{rr["max"]["subgroup"]}]  masses: {rr["max"]["spectrum"]}')
        log(f'   p(max) = {np.round(rr["max"]["p"], 5).tolist()}')
        log(f'   STATUS (real field): {rr["status"]}; Re(hw) is the maximiser: {rr["cat_is_max"]}   [{time.time() - t1:.1f}s]')
    out['log'] = lines
    out['time'] = time.time() - t0
    if save:
        fn = os.path.join(OUT, label.replace(' ', '_').replace('/', '-').replace('^', '').replace('(', '').replace(')', '').replace(',', '') + '.json')
        with open(fn, 'w') as fh:
            json.dump(out, fh, indent=1, default=str)
    return out


if __name__ == '__main__':
    # quick self-test on known cases
    run_case('D', 5, (0, 0, 0, 0, 1), 'SO10 16', save=False)
    run_case('A', 3, (0, 1, 0), 'SU4 6', save=False)
    run_case('A', 2, (2, 0), 'SU3 6', save=False)
    run_case('A', 4, (1, 0, 0, 1), 'SU5 24', save=False)
