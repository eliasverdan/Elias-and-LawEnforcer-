"""GL-HE decisive run (protocol ../working/GLHE_PROTOCOL.txt s.3). Usage: python glhe_run.py <stage> [k m]
  stage A : linear response J at idx 134 / R6 (y, s); the R6-pattern boundary b_R6 (min-norm); exact amplitude solve
            and full C1-C4 record. Writes out/A.json.
  stage B k m : single-invariant directions (E-feeding set), worker k of m: linear screen of RG(a), exact refine,
            full records. Appends out/B_w<k>.jsonl.
  stage C k m : neighbourhood (10 perturbed L1 boundaries) x directions {b_R6, B's C1-C3 directions}; and the PQ
            tuning perturbations of b_R6 (top-4 components +-10 % of max|b|). Appends out/C_w<k>.jsonl."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glhe_lib as E
HASH = E.assert_frozen()
RL = E.RL; G = E.G; gr = E.gr
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
stage = sys.argv[1]
k, m = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (0, 1)
log = lambda *a: print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True)
n = E.NN
R = E.make_HR('191')
CTRL = json.load(open(HERE / 'glhe_controls_output.json'))
# E-feeding invariants with a REAL tree-level E at n_D5 (the 'im' ones give i x a real pattern: same spectrum after
# rephasing the down components; excluded, protocol s.3.1)
JSET = sorted(int(j) for j, v in CTRL['K6']['patterns'].items() if np.abs(np.array(v['E'])[..., 0]).max() > 1e-12)
assert JSET == [84, 85, 86, 90, 93, 94, 96], JSET
EPSJ = 1e-3


def vecE(Em):
    return np.real(np.asarray(Em)).reshape(-1)


def response(p, y, s):
    """J[:, i] = d vec E(m_R) / d b_{JSET[i]} (finite difference, eps 1e-3, at fixed (y, s)); also the full
    d c_m / d b (191 x m) for the linear screen, and a linearity check at 2 eps for the largest column."""
    c00 = E.c0_L1(R, p)
    r0 = E.evaluate(R, c00, y, s, want_gw=False)
    J = np.zeros((4, len(JSET))); D = np.zeros((E.KTOT, len(JSET))); imag = 0.0
    for i, j in enumerate(JSET):
        b = np.zeros(E.KTOT - n); b[j - n] = EPSJ
        r1 = E.evaluate(R, E.c0_L1(R, p, b), y, s, want_gw=False)
        J[:, i] = (vecE(r1['E']) - vecE(r0['E'])) / EPSJ
        D[:, i] = (np.asarray(r1['c_m']) - np.asarray(r0['c_m'])) / EPSJ
        imag = max(imag, float(np.abs(np.imag(r1['E'])).max()))
    i = int(np.argmax(np.linalg.norm(J, axis=0))); j = JSET[i]
    b = np.zeros(E.KTOT - n); b[j - n] = 2 * EPSJ
    r2 = E.evaluate(R, E.c0_L1(R, p, b), y, s, want_gw=False)
    lin = float(np.abs((vecE(r2['E']) - vecE(r0['E'])) / (2 * EPSJ) - J[:, i]).max() / np.abs(J[:, i]).max())
    return dict(J=J, D=D, c_m0=np.asarray(r0['c_m']), imag=imag, lin=lin, r0=r0)


def screen(rsp, bvec_dir, sig, amps):
    """linear screen: c_m(a) = c_m0 + a D bdir (blocks at the base (y, s)); RG of the controlled fit per amplitude."""
    out = []
    for a in amps:
        c = rsp['c_m0'] + a * (rsp['D'] @ np.asarray(bvec_dir)[np.array(JSET) - n])   # D1: D has JSET columns
        Mu, Md, Em, _ = E.M4_parts(R, c)
        lf = E.light_fit(Mu, Md, Em, sig)
        out.append((a, lf['RG'], lf['y'], lf['s'], lf['Enorm']))
    return out


def solve_dir(p, bfull, sig, a_lo, a_hi, y0, s0, key):
    """exact amplitude solve along b = a bfull (108-vector) and the full record."""
    try:
        a, ys = E.solve_amp(R, p, bfull, sig, a_lo, a_hi, y0, s0, log=log)
    except ValueError as e:
        return dict(fail=str(e))
    if a is None:
        return dict(fail='nobracket', info=ys)
    c0 = E.c0_L1(R, p, a * bfull)
    lf, r = E.fixed_point(R, c0, sig, *ys, tol=1e-11)
    if lf is None:
        return dict(fail='fp-final ' + str(r), a=a)
    rec = E.full_record(R, c0, sig, lf['y'], lf['s'], key)
    rec['a'] = a; rec['b_nonzero'] = {int(n + i): float(a * v) for i, v in enumerate(bfull) if v != 0}
    return rec


def summary(rec):
    mt = rec.get('match', {})
    return dict(a=rec.get('a'), y=rec.get('y'), s=rec.get('s'), tb=rec.get('tb'), E=rec.get('Enorm'), S3=rec.get('S3'),
                ORDER=rec.get('ORDER'), band=rec.get('band'), MWR=rec.get('MWR_over_mR'), Mh=mt.get('Mh'),
                lam=mt.get('lam_mR'), C4=rec.get('C4'), all=rec.get('all'), fail=rec.get('fail'))


def r6_target(p):
    """GL-HR's declared E at R6 (rank one, model G), on this model with zero charged couplings."""
    r = E.evaluate(R, E.c0_L1(R, p), E.R6['y'], E.R6['s'], want_gw=False)
    le = RL.light_eval(np.real(r['Mu']), np.real(r['Md']), E.R6['y'], E.R6['s'], E.R6['sig'])
    LS, u0 = G.light_from(R.hs, r['bl'], le['d'], math.atan(le['tb']), E.R6['y'], E.R6['s'])
    return np.real(LS['M4'][:2, 2:])


if stage == 'A':
    t0 = time.time(); p = E.P134; sig = E.R6['sig']
    rsp = response(p, E.R6['y'], E.R6['s'])
    ER6 = r6_target(p)
    J = rsp['J']; sv = np.linalg.svd(J, compute_uv=False)
    rank = int((sv > 1e-8 * sv[0]).sum())
    SUB = [84, 85, 86, 93]                      # one invariant per E entry (protocol s.3.2)
    cols = [JSET.index(j) for j in SUB]
    bsub, *_ = np.linalg.lstsq(J[:, cols], ER6.reshape(-1), rcond=None)
    res = float(np.linalg.norm(J[:, cols] @ bsub - ER6.reshape(-1)) / np.linalg.norm(ER6))
    bfull = np.zeros(E.KTOT - n)
    for i, j in enumerate(SUB):
        bfull[j - n] = bsub[i]
    log('A: J sv', sv, 'rank', rank, 'residual', res, 'lin', rsp['lin'], 'imag', rsp['imag'])
    scr = screen(rsp, bfull, sig, np.linspace(0.6, 1.4, 17))
    log('A screen', [(round(a, 3), round(g, 5)) for a, g, *_ in scr])
    rec = solve_dir(p, bfull, sig, 0.7, 1.3, E.R6['y'], E.R6['s'], 'A')
    rec.update(ER6=ER6.tolist(), J=J.tolist(), J_sv=sv.tolist(), J_rank=rank, lstsq_res=res, JSET=JSET,
               b_R6=bfull.tolist(), lin=rsp['lin'], screen=scr, sec_total=time.time() - t0)
    json.dump(E.clean(rec), open(OUT / 'A.json', 'w'), indent=1)
    np.save(OUT / 'A_D.npy', rsp['D'])
    log('A result', summary(rec))

elif stage == 'B':
    p = E.P134; sig = E.R6['sig']
    A = json.load(open(OUT / 'A.json'))
    D = np.load(OUT / 'A_D.npy')
    rsp = dict(D=D, c_m0=np.asarray(E.evaluate(R, E.c0_L1(R, p), E.R6['y'], E.R6['s'], want_gw=False)['c_m']))
    J = np.array(A['J'])
    for i, j in enumerate(JSET):
        if i % m != k:
            continue
        for sg in (1, -1):
            t0 = time.time()
            bdir = np.zeros(E.KTOT - n); bdir[j - n] = 1.0
            a0 = 0.029 / max(np.linalg.norm(J[:, i]), 1e-12)
            amps = sg * a0 * np.geomspace(0.05, 20, 40)
            scr = screen(rsp, bdir, sig, amps)
            roots = []
            for (a1, g1, *_), (a2, g2, *_) in zip(scr[:-1], scr[1:]):
                if np.isfinite(g1) and np.isfinite(g2) and g1 * g2 < 0:
                    roots.append((a1, a2))
            line = dict(j=j, sign=sg, a0=a0, screen=scr, roots_screen=roots, recs=[])
            for (a1, a2) in roots[:3]:
                lo, hi = (a1, a2) if a1 < a2 else (a2, a1)
                rec = solve_dir(p, bdir, sig, lo - 0.3 * abs(hi - lo), hi + 0.3 * abs(hi - lo), E.R6['y'], E.R6['s'], f'B{j}')
                line['recs'].append(rec)
                log(f'B j {j} sign {sg}', summary(rec))
            line['sec'] = time.time() - t0
            with open(OUT / f'B_w{k}.jsonl', 'a') as f:
                f.write(json.dumps(E.clean(line)) + '\n')
            log(f'B j {j} sign {sg}: {len(roots)} screen roots, {line["sec"]:.0f} s')

elif stage == 'C':
    A = json.load(open(OUT / 'A.json'))
    bR6 = np.array(A['b_R6']); sig = E.R6['sig']
    dirs = [('R6', bR6, A.get('a', 1.0))]
    for f in sorted(OUT.glob('B_w*.jsonl')):
        for l in open(f):
            d = json.loads(l)
            for rec in d['recs']:
                if rec.get('S3') and (rec.get('ORDER') or {}).get('ok') and rec.get('band'):
                    bd = np.zeros(E.KTOT - n); bd[d['j'] - n] = 1.0
                    dirs.append((f'B{d["j"]}{"+" if d["sign"] > 0 else "-"}', bd, rec['a']))
    jobs = []
    for nm, b, a in dirs:
        for par in ('pF', 'q', 'sAF', 'sAS', 'sFS'):
            for f_ in (0.9, 1.1):
                p = dict(E.P134); p[par] = p[par] * f_
                jobs.append(('nbhd', nm, par, f_, p, b, a))
    top = np.argsort(-np.abs(bR6))[:4]
    for t in top:
        for f_ in (-0.1, 0.1):
            b = bR6.copy(); b[t] += f_ * np.abs(bR6).max()
            jobs.append(('pq', 'R6', int(t + n), f_, dict(E.P134), b, A.get('a', 1.0)))
    for ji, (kind, nm, par, f_, p, b, a) in enumerate(jobs):
        if ji % m != k:
            continue
        t0 = time.time()
        rec = solve_dir(p, b, sig, 0.7 * a, 1.3 * a, E.R6['y'], E.R6['s'], f'C{ji}')
        if rec.get('fail') == 'nobracket':
            rec = solve_dir(p, b, sig, 0.4 * a, 1.8 * a, E.R6['y'], E.R6['s'], f'C{ji}')
        line = dict(kind=kind, dir=nm, par=par, f=f_, p=p, rec=rec, sec=time.time() - t0)
        with open(OUT / f'C_w{k}.jsonl', 'a') as fh:
            fh.write(json.dumps(E.clean(line)) + '\n')
        log(f'C {kind} {nm} {par} {f_}', summary(rec))
