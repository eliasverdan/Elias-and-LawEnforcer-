"""RR5 main run (protocol s.4 items 3 to 8), one process.
Usage: python rr5_main.py <minutes of wall time for the whole job> > rr5_main_run<N>_output.txt
Writes rr5_cache.npz (library), rr5_setup.npz (metric, directions), rr5_setup.json, tol_<set>.jsonl (one record per
direction; resume: finished directions are skipped), kfull.json."""
import sys, json, time, math
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq
import rr5_lib as L
import rr5_fast as F
GL = L.GL; GR = L.GR

T_START = time.time(); BUDGET = float(sys.argv[1]) * 60.0
left = lambda: BUDGET - (time.time() - T_START)
H = L.assert_frozen(); print('protocol sha256', H, flush=True)
LC, LHI, LLO = 1.955459415233829e15, 2.3757876717689065e15, 1.6111058204546362e15
REC = {'CL': 5.552651077221298e13, 'EL': 6.824479026365223e13}       # GL-W's recorded mu* (glw_windows.json)

# ------------------------------------------------------------------ library
b = L.RR5(need_cache=False); S = b.S
if not L.CACHE.exists():
    t0 = time.time(); names, LibX, LibI = L.build_library(S)
    np.savez(L.CACHE, LibX=LibX, LibI=LibI, spnames=np.array(names))
    print(f'library built: {LibX.shape}, {LibI.shape} in {time.time() - t0:.0f} s', flush=True)
b = L.RR5(); S = b.S
chk = max(np.abs(S.M.B.val(b.LibX[j]) - b.LibI[j]).max() for j in (0, 7, 19, 20, 5000, 20019))
print(f'K-lib (i): batch invariants against GL-S Basis.val at 6 library points: max difference {chk:.1e}', flush=True)

# ------------------------------------------------------------------ K-M, directions
b.setup_metric()
ok_M = bool(b.M_eigs[0] > 0 and b.sv[1] >= 1e6 * max(b.sv[0], 1e-300) and b.sym_res < 1e-9 and b.n_un == b.nE - 3 and b.n_st == 2
            and abs(b.a0 - 512.0) < 1e-8 * 512)
print(f'K-M: dim E {b.nE}; closure of E under Gm {b.closure_res:.1e}; M_E eigenvalues {b.M_eigs[0]:.3e} to {b.M_eigs[-1]:.3e}; sqrt of the three smallest '
      f'eigenvalues of the normal matrix {b.sv[0]:.2e}, {b.sv[1]:.2e}, {b.sv[2]:.2e}; symmetry residual {b.sym_res:.1e}; M.L asymmetry {b.S_asym:.1e}; '
      f'a0 {b.a0:.10f}; spectrum at cN in E: 24/512 x {b.n_un}, 528/512 x {b.n_st}, others {sorted(set(np.round(b.lam, 6)) - {round(24 / 512, 6), round(528 / 512, 6)})}; '
      f'|cN|_M {b.nNM:.6g}; |cN| {np.linalg.norm(b.cN):.6g}: {"PASS" if ok_M else "FAIL"}', flush=True)
if not ok_M:
    print('K-M FAILED: stop (protocol s.3.4)'); sys.exit(1)
NAMED = b.named_directions(); RAND = b.random_directions()
print('named directions in order (name, linear sensitivity s, V_cN on xi):', flush=True)
for nm, e, s in NAMED:
    xi = nm.split(':')[1]; j = b.spnames.index(xi) if xi in b.spnames else b.iD5[0]
    print(f'   {nm:20s} s {s:.5f}   I.cN {b.LibI[j] @ b.cN:.5f}   |e|_M {b.mnorm(e):.6f}  e.M.cN {e @ b.M @ b.cN:+.1e}', flush=True)
ov = np.array([[e1 @ b.M @ e2 for _, e2, _ in NAMED] for _, e1, _ in NAMED])
print('M-overlaps of the named directions:\n' + np.array2string(ov, precision=2, suppress_small=True, max_line_width=200), flush=True)
sl = np.array([b.dual_un(I)[1] / (I @ b.cN) for I in b.LibI[b.nsp:]])
print(f'linear sensitivity over the 20000 random library directions: max {sl.max():.5f}, median {np.median(sl):.5f}', flush=True)
np.savez(L.HERE / 'rr5_setup.npz', M=b.M, ME=b.ME, Q=b.Q, basis_un=b.basis_un, basis_st=b.basis_st, lam=b.lam,
         named=np.array([e for _, e, _ in NAMED]), named_names=np.array([n for n, _, _ in NAMED]), named_s=np.array([s for _, _, s in NAMED]),
         rand=np.array([e for _, e in RAND]))
EMAP = {n: e for n, e, _ in NAMED}; EMAP.update(dict(RAND))

# ------------------------------------------------------------------ fast potential (K-lib ii)
t0 = time.time(); STK = F.Stack(S); print(f'linear FastVS stack built in {time.time() - t0:.0f} s, {STK.nbytes / 1e9:.2f} GB', flush=True)
rngk = np.random.default_rng(5); ck = rngk.normal(size=S.K); X = rngk.normal(size=(3, b.n))
t0 = time.time(); f1 = GR.FastVS(S, ck); tb1 = time.time() - t0; t0 = time.time(); f2 = STK.fv(ck); tb2 = time.time() - t0
V1, G1 = f1.val_grad(X); V2, G2 = f2.val_grad(X); del f1, f2
kl = max(np.abs(V1 - V2).max() / np.abs(V1).max(), np.abs(G1 - G2).max() / np.abs(G1).max())
print(f'K-lib (ii): linear FastVS against GL-S FastVS, random couplings, 3 points: max relative difference {kl:.1e} '
      f'(builds {tb1:.1f} s and {tb2:.1f} s): {"PASS" if kl < 1e-10 and chk < 1e-12 else "FAIL"}', flush=True)
assert kl < 1e-10 and chk < 1e-12


def fmin_fast(c, starts, gtol=1e-7, ftol=1e-11, stop_below=None):    # RR5.fmin with the linear build
    c = c / np.abs(b.LibI @ c).mean()
    fv = STK.fv(c); out = []
    for s in np.atleast_2d(starts):
        v, x = L._lbfgs_one(fv, s, gtol, ftol, stop_below)
        out.append((v, x))
        if stop_below is not None and v < stop_below:
            break
    out.sort(key=lambda z: z[0])
    return out


b.fmin = fmin_fast

# ------------------------------------------------------------------ the points and K-0
su = b.up(); glw = b.glw
pts = {}
for nmL, nm1, Lb in (('CL', 'C1', LC), ('EL', 'E1', LHI), ('LOL', 'E0', LLO)):
    p = glw.point(su, Lb, 1e4); mu = p['mustar']

    def g(lnL, mu=mu):
        q = glw.point(su, math.exp(lnL), 1.0)
        return (math.log(q['mustar']) if q['crossing'] else math.log(L.MR) - 1.0) - math.log(mu)
    lnL1 = brentq(g, math.log(0.55 * Lb), math.log(Lb), xtol=1e-9)
    q = glw.point(su, math.exp(lnL1), 1.0)
    pts[nmL] = dict(lamN=1e4, Lb=Lb, mustar_glw=mu, MWR_glw=p['MWR'], B=p['B'])
    pts[nm1] = dict(lamN=1.0, Lb=math.exp(lnL1), mustar_glw=q['mustar'], MWR_glw=q['MWR'], B=q['B'])
    print(f"{nmL}: lambda_N 1e4, Lambda_b {Lb:.9e}: GL-W point mu* {mu:.8e}, M_WR {p['MWR']:.8e} ({p['MWR'] / L.MR:.4f} m_R), B {p['B']:.6f}"
          + (f" | recorded mu* {REC[nmL]:.8e} (rel {mu / REC[nmL] - 1:+.1e})" if nmL in REC else ''), flush=True)
    print(f"{nm1}: lambda_N 1, Lambda_b = Lambda_1 = {math.exp(lnL1):.9e} ({math.exp(lnL1) / Lb:.5f} of the limit point's; one-loop estimate "
          f"{math.exp(-16 * math.pi**2 / 512):.5f}): GL-W point mu* {q['mustar']:.8e}, M_WR {q['MWR']:.8e} ({q['MWR'] / L.MR:.4f} m_R), B {q['B']:.6f}", flush=True)
K0 = {}
for nm in ('C1', 'CL', 'E1'):
    P = pts[nm]; t0 = time.time(); o = b.outcome(P['lamN'], P['Lb'], NAMED[0][1], 0.0, [], np.random.default_rng(1))
    K0[nm] = o; P['mustar0'] = o.get('mustar'); P['xD5_0'] = o.get('xD5')
    rel = (o['mustar'] / P['mustar_glw'] - 1) if o.get('mustar') else None
    print(f"K-0 {nm}: {o['out']} mu* {o.get('mustar')} x_D5 {o.get('xD5')} (against GL-W's method 1 at this point: {rel if rel is None else format(rel, '+.1e')}) "
          f"sec {time.time() - t0:.0f}: {'PASS' if o['out'] == 'D5-FIRST' and abs(rel) < 0.01 else 'FAIL'}", flush=True)
json.dump(dict(points=pts, K0={k: {a: v for a, v in o.items() if a != 'cert'} for k, o in K0.items()}, K_M=ok_M, nNM=b.nNM,
               named=[(n, s) for n, _, s in NAMED]), open(L.HERE / 'rr5_setup.json', 'w'), indent=1, default=float)
print(f'setup done at {(time.time() - T_START) / 60:.1f} min', flush=True)


# ------------------------------------------------------------------ tolerance (b1t_run.py's loop, D1 a, b)
def translations(P, e, eps, cert):
    f = eps * b.nNM
    sp = {nm: float(f * (b.LibI[j] @ e) / (b.LibI[j] @ b.cN)) for j, nm in enumerate(b.spnames)}
    rnd = f * (b.LibI[b.nsp:] @ e) / (b.LibI[b.nsp:] @ b.cN)
    out = dict(special=sp, rms_random=float(np.sqrt((rnd**2).mean())), euclid=float(f * np.linalg.norm(e) / np.linalg.norm(b.cN)))
    if cert is not None:
        I = S.M.B.val(np.array(cert)); out['along_cert'] = float(f * (I @ e) / (I @ b.cN))
    return out


def tolerance(setname, dn, carried, rng):
    P = pts[setname]; lamN, Lb = P['lamN'], P['Lb']; e = EMAP[dn]
    eps0 = 1e-9 if lamN > 100 else 1e-6; eps = 1e-7 if lamN > 100 else 1e-3
    t0 = time.time(); trail = []; lo = None; hi = None

    def run(x):
        t1 = time.time(); o = b.outcome(lamN, Lb, e, x, carried, rng); trail.append((x, o))
        print(f"      {setname} {dn} eps {x:.4e}: {o['out']} {o.get('label', '')} {o.get('sig', '')} {o.get('why', '')} mu* {o.get('mustar')} ({time.time() - t1:.0f} s)", flush=True)
        return o
    while eps <= 10.0 * (1 + 1e-9):
        o = run(eps)
        if o['out'] == 'D5-FIRST':
            lo = (eps, o); eps *= 10.0
        elif lo is None and eps > eps0 * (1 + 1e-9):
            top = eps; eps = eps0; hi_top = (top, o); found = False
            while eps < top * (1 - 1e-9):
                o2 = run(eps)
                if o2['out'] == 'D5-FIRST':
                    lo = (eps, o2); eps *= 10.0
                else:
                    hi = (eps, o2); found = True; break
            if not found:
                hi = hi_top
            break
        else:
            hi = (eps, o); break
    if lo is not None and hi is not None:
        a, c = math.log(lo[0]), math.log(hi[0])
        for _ in range(3):
            mid = math.exp(0.5 * (a + c)); o = run(mid)
            if o['out'] == 'D5-FIRST':
                a = math.log(mid); lo = (mid, o)
            else:
                c = math.log(mid); hi = (mid, o)
    cert = None if hi is None else hi[1].get('cert')
    rec = dict(set=setname, dir=dn, lamN=lamN, Lb=Lb, eps_star=(lo[0] if lo else None), below_eps0=(lo is None), above_10=(hi is None),
               mustar_last_pass=(lo[1].get('mustar') if lo else None), mustar0=P.get('mustar0'),
               first_fail=(None if hi is None else dict(eps=hi[0], **{k: v for k, v in hi[1].items() if k != 'cert'})), cert=cert,
               transl_last_pass=(translations(P, e, lo[0], cert) if lo else None),
               transl_first_fail=(translations(P, e, hi[0], cert) if hi else None),
               trail=[(x, o['out']) for x, o in trail], sec=round(time.time() - t0, 1))
    return rec


def load(setname):
    fp = L.HERE / f'tol_{setname}.jsonl'
    return {json.loads(l)['dir']: json.loads(l) for l in open(fp, encoding='utf-8') if l.strip()} if fp.exists() else {}


def run_set(setname, dirs, minutes, seed):
    if not pts[setname].get('mustar0'):
        print(f'   {setname}: NO-B1-VACUUM (eps = 0 is not D5-FIRST): set dropped', flush=True); return {}
    done = load(setname); fout = open(L.HERE / f'tol_{setname}.jsonl', 'a', encoding='utf-8')
    carried = [np.array(r['cert']) for r in done.values() if r.get('cert')]; rng = np.random.default_rng(seed); t0 = time.time()
    for dn in dirs:
        if dn in done:
            continue
        if time.time() - t0 > minutes * 60 or left() < 240:
            print(f'   {setname}: budget reached, not started: {dn}', flush=True); continue
        rec = tolerance(setname, dn, carried, rng); fout.write(json.dumps(rec) + '\n'); fout.flush(); done[dn] = rec
        ff = rec['first_fail']
        print(f"{setname} {dn}: eps* {rec['eps_star']} first fail {None if ff is None else (ff['eps'], ff['out'], ff.get('label'), ff.get('sig'))} "
              f"mu*/mu*(0) {None if not rec['mustar_last_pass'] else rec['mustar_last_pass'] / rec['mustar0']} runs {len(rec['trail'])} sec {rec['sec']} "
              f"| at the last pass: along the certificate {None if not rec['transl_last_pass'] else rec['transl_last_pass'].get('along_cert')}", flush=True)
    return done


named_names = [n for n, _, _ in NAMED]
print('=== C1: named directions', flush=True)
D = run_set('C1', named_names[:6], 28, 901)
print('=== C1: random directions', flush=True)
D = run_set('C1', ['r1', 'r2'], 9, 902)
res = sorted([r for r in D.values() if r['eps_star'] and r['dir'] in named_names], key=lambda r: r['eps_star'])
tight = [r['dir'] for r in res[:3]]
print('the three named directions with the smallest eps* at C1:', tight, flush=True)
print('=== CL', flush=True); DL = run_set('CL', tight, 13, 903)
print('=== E1', flush=True); DE = run_set('E1', tight, 12, 904)

# ------------------------------------------------------------------ K-full (reduced): GL-W's multistart at the D5 zero
if res and left() > 330:
    r = res[0]; P = pts['C1']; e = EMAP[r['dir']]; out = []
    for fac, expect in ((1 / 1.5, True), (1.5, False)):
        eps = r['eps_star'] * fac; c0 = b.start(P['lamN'], e, eps); sol, Lx = b.flow(c0, P['Lb']); xend = float(sol.t[-1])
        grid = np.unique(np.concatenate([[0.0], np.geomspace(1e-9, xend, 400)])); vD = lambda x: float((b.ID5 @ sol.sol(x)).min())
        vals = np.array([vD(x) for x in grid]); k = np.nonzero(vals <= 0)[0]; t0 = time.time()
        if not len(k):
            lab = dict(flat_first=None, note='no D5 zero above m_R')
        else:
            xD = brentq(vD, grid[k[0] - 1], grid[k[0]], xtol=1e-14, rtol=1e-12)
            ff = GL.flat_first(glw, sol.sol(xD)); lab = dict(flat_first=ff['flat_first'], minV=ff['minV'], second=ff['second'], info=ff['info'],
                                                             D5_up_to_doublets=ff['D5_up_to_doublets'], xD5=float(xD))
        agree = (lab['flat_first'] is True) == expect
        out.append(dict(dir=r['dir'], eps=eps, expect_D5=expect, agree=bool(agree), **lab))
        print(f"K-full {r['dir']} eps {eps:.3e} (eps* x {fac:.3f}): GL-W multistart at the D5 zero: {lab}; expected {'flat first' if expect else 'not'}: "
              f"{'agree' if agree else 'DISAGREE'}; sec {time.time() - t0:.0f}", flush=True)
        if left() < 200:
            break
    json.dump(out, open(L.HERE / 'kfull.json', 'w'), indent=1, default=float)
else:
    print('K-full: not run (no time left)', flush=True)

# ------------------------------------------------------------------ extras, only if time is left (protocol s.4 item 8)
if left() > 420:
    P = pts['EL']; o = b.outcome(P['lamN'], P['Lb'], NAMED[0][1], 0.0, [], np.random.default_rng(1)); P['mustar0'] = o.get('mustar')
    print(f"K-0 EL: {o['out']} mu* {o.get('mustar')} (recorded {REC['EL']:.8e})", flush=True)
    if o['out'] == 'D5-FIRST':
        print('=== EL', flush=True); run_set('EL', tight[:1], 6, 905)
if left() > 300:
    P = pts['E0']; o = b.outcome(P['lamN'], P['Lb'], NAMED[0][1], 0.0, [], np.random.default_rng(1)); P['mustar0'] = o.get('mustar')
    print(f"K-0 E0: {o['out']} mu* {o.get('mustar')}", flush=True)
    if o['out'] == 'D5-FIRST':
        print('=== E0 (lower edge, up:D5 only)', flush=True); run_set('E0', ['up:D5'], 5, 906)
if left() > 300:
    print('=== C1: further named directions', flush=True); run_set('C1', named_names[6:], left() / 60 - 4, 907)
print(f'done at {(time.time() - T_START) / 60:.1f} min', flush=True)
