"""Test GL-JN3, engine side (machinery; rules and labels are in ../working/GLJN3_PROTOCOL.txt).

Read-only imports (never edited; sha256 in gljn3_common.SOURCES): GL-JN2's gljn2_eng (record2, hess_check, summary,
sm_side, other_convention) and through it GL-JN's gljn_eng (record, set_majorana, restore_setting, point_A, dk1),
GL-JN's referee library ref_lib (own_matching, own_AB, run_below, mh_of) and GL-HE's engine. None of GL-JN's or
GL-JN2's decisive drivers is called (they assert their own freeze and write into their own folders).
Copied from Check PP with changes (sources and sha256 in gljn3_common.COPIED): complete, the parity tools, hess_at,
order_starts, plane_scan (pp_lib.py); lf_at, resid3, newton3 (pp_diag.py).

What is here:
- complete / bvec: the boundary direction with the parity partners at tied coefficients;
- parity_data, par_res, run_parity: the parity control (V o P = V) at Lambda_b, m_R and the GW scale;
- newton3, solve3: the third-family fit solved by Newton on (a, y, s), confirmed by the engine's own fixed point;
- record3: GL-JN2's record with the parity control, the mirror image's Hessian and the second doublet's level;
- retune_sAF, core3, s2: the chain S2a / S2b (GL-JN's rule, with solve3 in place of the bracketing solve);
- order_job: ORDER from 44 starts, kicked, mirror-image and mixed starts; fine_job: the sAF interval;
- margin3, margin_job: the Higgs mass in V0-V7 and the scale rows; controls: the pre-freeze controls."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
import gljn3_common as C3
import gljn2_eng as E2                    # GL-JN2 (read-only): record2, hess_check, summary, sm_side, ...

EN = E2.EN; HE = E2.HE; gr = E2.gr; G = E2.G; RF = E2.RF; L = E2.L
MR = HE.MR
NN = HE.NN
SRC = (84, 85, 86, 93)
PART = (125, 127, 128, 136)
PINS = ('gljn3/gljn3_eng.py', 'gljn3/gljn3_server.py')
OUT = C3.OUT


# ------------------------------------------------------------------------------------------- the completed boundary
def complete(bhat):
    """b_hat' : the parity partners with the tied coefficients (brief s.1; verified in control C3):
    b125 = 0.5 b84, b127 = b85 + b86, b128 = -b85, b136 = b93. b_hat has length 108 (basis indices 83..190)."""
    b = np.array(bhat, float).copy()
    i = lambda k: k - NN
    nz = sorted(int(k) + NN for k in np.where(b != 0)[0])
    assert nz == list(SRC), 'unexpected non-zero entries: %s' % nz
    b[i(125)] = 0.5 * b[i(84)]
    b[i(127)] = b[i(85)] + b[i(86)]
    b[i(128)] = -b[i(85)]
    b[i(136)] = b[i(93)]
    return b


def nonzero(b):
    return {str(int(k) + NN): float(b[k]) for k in np.where(np.asarray(b) != 0)[0]}


def bvec(fb):
    """the direction that multiplies the amplitude: the four source entries, completed unless fb['completed'] is
    False (the stored, parity-breaking boundary: controls and dry runs only)."""
    b = np.array(fb['bhat_src'], float)
    return complete(b) if fb.get('completed', True) else b


def c0_of(R, fb, a=None, p=None):
    return HE.c0_L1(R, fb['p'] if p is None else p, (fb['a'] if a is None else a) * bvec(fb))


# ------------------------------------------------------------------------------------------- the parity control
def parity_data(R, CTX, npts=60):
    """unit-sphere field points (seed C3.PAR_SEED), their parity images (the engine's own Content.parity), and the 191
    basis invariants at both (the engine's own Basis.val). Cached per worker. Pm (I_k o P = sum_j Pm[k, j] I_j) is
    read from control C3's output if it exists."""
    if 'par' not in CTX:
        S = R.S; C = S.C; B = S.M.B
        rng = np.random.default_rng(C3.PAR_SEED)
        pts = rng.normal(size=(npts, C.n)); pts /= np.linalg.norm(pts, axis=1, keepdims=True)
        ppts = np.array([C.parity(p) for p in pts])
        CTX['par'] = dict(pts=pts, ppts=ppts, V0=np.array([B.val(p) for p in pts]),
                          VP=np.array([B.val(p) for p in ppts]))
    if 'Pm' not in CTX['par']:
        f = sorted(OUT.glob('C3_Pm_run*.npz'))
        if f:
            CTX['par']['Pm'] = np.load(f[-1])['Pm']
    return CTX['par']


def par_res(R, CTX, c):
    """max |V(P phi) - V(phi)| over the unit-sphere points for the quartic c.I (with max |V| there), and
    max |c Pm - c| on the coefficients if Pm is known."""
    pd = parity_data(R, CTX); c = np.asarray(c, float)
    v0 = pd['V0'] @ c; vp = pd['VP'] @ c
    out = dict(dV_max=float(np.abs(vp - v0).max()), V_max=float(np.abs(v0).max()), n_pts=int(len(v0)))
    if 'Pm' in pd:
        d = c @ pd['Pm'] - c
        out.update(dc_max=float(np.abs(d).max()), dc_at=int(np.argmax(np.abs(d))), c_max=float(np.abs(c).max()))
    return out


def run_parity(R, CTX, c0, r, log=None, tag=''):
    """the parity control of one record: the boundary quartic at Lambda_b, and after the engine's own running at m_R
    and at the GW scale; g_L - g_R on the run."""
    st = HE.ST
    out = dict(at_Lb=par_res(R, CTX, c0), at_mR=par_res(R, CTX, r['c_m']))
    if 'gw' in r:
        out['at_mu_e'] = par_res(R, CTX, r['gw']['c_e'])
    ts = np.linspace(math.log(st.mend), math.log(HE.LB), 9)
    gs = [R.hs.unpack(r['su'].sol(t))[0] for t in ts]
    out['gL_minus_gR_max'] = float(max(abs(g['L'] - g['R']) for g in gs))
    out['ok'] = bool(out['at_Lb']['dV_max'] <= C3.PAR_TOL)
    if log:
        log(f"   parity {tag}: max |V(P phi) - V(phi)| on the unit sphere: Lambda_b {out['at_Lb']['dV_max']:.3e} (max "
            f"|V| {out['at_Lb']['V_max']:.3e}; |c Pm - c| {out['at_Lb'].get('dc_max')}), m_R "
            f"{out['at_mR']['dV_max']:.3e}, mu_e {out.get('at_mu_e', {}).get('dV_max')}; max |g_L - g_R| "
            f"{out['gL_minus_gR_max']:.2e} -> {'ok' if out['ok'] else 'NOT INVARIANT'}")
    return out


def hess_at(R, ce, n):
    """the spherical Hessian of the quartic at the unit vector n (gradient and Hessian from the basis), with the zero
    modes counted against rank(T n) + 1; as gljn2_eng.hess_check, at any point (used at the mirror image of D5)."""
    S = R.S; C = S.C; ce = np.asarray(ce)
    Vpp = np.tensordot(ce, np.array(S.M.B.hess(n)), axes=1); g = ce @ np.array(S.M.B.grad(n))
    P = np.eye(C.n) - np.outer(n, n)
    Hs = P @ (0.5 * (Vpp + Vpp.T) - (g @ n) * np.eye(C.n)) @ P
    w, U = np.linalg.eigh(0.5 * (Hs + Hs.T))
    Tn = C.t @ n
    rankT = int(np.linalg.matrix_rank(Tn, tol=1e-9))
    zero = np.abs(w) < 1e-9
    nz = w[~zero]
    Ug, sv, _ = np.linalg.svd(np.concatenate([Tn.T, n[:, None]], axis=1), full_matrices=False)
    Ug = Ug[:, sv > 1e-9 * sv.max()]
    Z = U[:, zero]
    return dict(V=float(ce @ np.asarray(S.M.B.val(n))), grad_tan=float(np.linalg.norm(P @ g)), nzero=int(zero.sum()),
                rankT=rankT, n_neg=int((w < -1e-9).sum()), lowest_nonzero=float(nz.min()),
                zres=float(np.linalg.norm(Z - Ug @ (Ug.T @ Z))), low=[float(x) for x in nz[:12]])


# ------------------------------------------------------------------------------------------- the Newton solve
def lf_at(R, p, b, a, y, s, sig):
    r = HE.evaluate(R, HE.c0_L1(R, p, a * np.asarray(b, float)), y, s, want_gw=False)
    if not r['adm']:
        return None, r
    return HE.light_fit(r['Mu'], r['Md'], r['E'], sig), r


def resid3(lf, y, s, delta=0.0):
    """the three third-family equations with the INPUT (y, s) on the computed light state (smooth in (a, y, s)):
    sin(beta) d_Phi (y - y_fit), sin(beta) d_Sigma (s - s_fit), and the top equation with the input (y, s) for the
    target YT + delta. All three vanish exactly where the engine's conditions hold (y_fit = y, s_fit = s,
    RG = delta)."""
    tb = lf['tb']; cb = 1.0 / math.sqrt(1.0 + tb * tb); sb = tb * cb
    d = lf['d']; u = lf['u']
    return np.array([sb * d[0] * (y - lf['y']), sb * d[1] * (s - lf['s']),
                     cb * (y * u[0] + HE.KQ * s * u[1]) - HE.YT - delta])


def newton3(R, p, b, sig, x0, log=None, delta=0.0, itmax=20, tol=2e-11):
    """Newton on (a, y, s) for resid3 = 0 (finite-difference Jacobian at the first two steps, Broyden updates after);
    steps limited to 15 % of a, 0.08 in y, 0.002 in s; halved if the residual grows. Check PP's pp_diag.newton3 with
    the target shift delta added."""
    def f(x):
        lf, _ = lf_at(R, p, b, x[0], x[1], x[2], sig)
        return None if lf is None else resid3(lf, x[1], x[2], delta)
    x = np.array(x0, float); r = f(x); hist = []
    if r is None:
        return x, hist, False
    lim = np.array([0.15 * x[0], 0.08, 0.002]); J = None
    for it in range(itmax):
        hist.append(dict(it=it, a=float(x[0]), y=float(x[1]), s=float(x[2]), r=r.tolist()))
        if log:
            log(f'   newton {it}: a {x[0]:.10f} y {x[1]:.10f} s {x[2]:.10f} resid {r[0]:+.3e} {r[1]:+.3e} {r[2]:+.3e}')
        if np.abs(r).max() < tol:
            return x, hist, True
        if J is None or it < 2:
            h = np.array([2e-4 * x[0], 2e-5, 2e-6]); J = np.zeros((3, 3))
            for j in range(3):
                xp = x.copy(); xp[j] += h[j]; rp = f(xp)
                if rp is None:
                    return x, hist, False
                J[:, j] = (rp - r) / h[j]
        dx = np.linalg.solve(J, -r)
        sc = max(1.0, float(np.abs(dx / lim).max())); dx = dx / sc
        lam = 1.0; xn = None; rn = None
        for _ in range(6):
            xn = x + lam * dx; rn = f(xn)
            if rn is not None and (sc > 1 or np.abs(rn).max() < np.abs(r).max()):
                break
            lam *= 0.5
        else:
            return x, hist, False
        s_ = xn - x; yv = rn - r
        if it >= 1:
            J = J + np.outer(yv - J @ s_, s_) / (s_ @ s_)
        x, r = xn, rn
    hist.append(dict(it=itmax, a=float(x[0]), y=float(x[1]), s=float(x[2]), r=r.tolist()))
    return x, hist, bool(np.abs(r).max() < 1e-8)


def solve3(R, p, b, sig, start, log=None, delta=0.0, alt=True):
    """the third-family fit on the direction b: Newton from start = (a, y, s); if it fails and alt, from 0.6 and 1.5
    times the start amplitude. A solution is accepted only if the engine's own fixed point (HE.fixed_point, tol
    1e-11, as gljn_eng.solve ends) converges from the Newton point; its (y, s) and RG are returned.
    Returns dict(a, y, s, RG, c0, ...) or dict(fail=...)."""
    a0, y0, s0 = (float(q) for q in start)
    tries = [(a0, y0, s0)] + ([(0.6 * a0, y0, s0), (1.5 * a0, y0, s0)] if alt else [])
    last = None
    for k, x0 in enumerate(tries):
        x, hist, ok = newton3(R, p, b, sig, x0, log=log, delta=delta)
        if not ok:
            last = dict(fail='newton', start=list(x0), steps=len(hist)); continue
        a = float(x[0]); c0 = HE.c0_L1(R, p, a * np.asarray(b, float))
        lf, r = HE.fixed_point(R, c0, sig, float(x[1]), float(x[2]), tol=1e-11)
        if lf is None:
            last = dict(fail='fp-final ' + str(r), a=a, start=list(x0)); continue
        return dict(a=a, y=float(lf['y']), s=float(lf['s']), RG=float(lf['RG']), RG_minus_delta=float(lf['RG'] - delta),
                    c0=c0, fp_iters=int(lf['iters']), newton_steps=len(hist), newton_resid=hist[-1]['r'],
                    start=list(x0), start_index=k,
                    newton_minus_fp=[float(lf['y'] - x[1]), float(lf['s'] - x[2])])
    return last


def closes(R, fb, sig):
    """the engine's closure test S3 at an untouched boundary (the third-family residuals; no record)."""
    r = HE.evaluate(R, c0_of(R, fb), fb['y'], fb['s'], want_gw=False)
    if not r['adm']:
        return dict(adm=False, S3=False)
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
    dy, ds = lf['y'] - fb['y'], lf['s'] - fb['s']
    return dict(adm=True, RG=float(lf['RG']), dy=float(dy), ds=float(ds), tb=float(lf['tb']),
                S3=bool(abs(lf['RG']) < 1e-4 and abs(dy) + abs(ds) < 1e-6))


# ------------------------------------------------------------------------------------------- one record
def record3(R, CTX, fb, sig, log=None):
    """GL-JN2's record (gljn2_eng.record2: GL-JN's record without its multistart, the Hessian check, N3 on the window
    122.2-128.2) at the boundary fb, plus: the parity control, the Hessian at the mirror image of D5, the second
    doublet's level."""
    c0 = c0_of(R, fb)
    rec = E2.record2(R, c0, sig, fb['y'], fb['s'], log=log)
    rec['boundary'] = dict(p=dict(fb['p']), a=fb['a'], completed=bool(fb.get('completed', True)),
                           b_nonzero=nonzero(fb['a'] * bvec(fb)))
    if not rec.get('adm'):
        rec['parity_ok'] = False
        return rec
    r = HE.evaluate(R, c0, fb['y'], fb['s'], want_gw=True)
    rec['parity'] = run_parity(R, CTX, c0, r, log, 'of this record')
    rec['parity_ok'] = bool(rec['parity']['ok'])
    m4 = rec['base'].get('M4_eig')
    if m4:
        rec['second_doublet'] = dict(M4_eig=[float(x) for x in m4], gap=float(m4[1] - m4[0]))
    if rec.get('gw_ok'):
        ce = r['gw']['c_e']
        hm = hess_at(R, ce, R.S.sp['D5_L'])
        rec['hess_mirror'] = hm
        if log:
            log(f"   mirror image of D5: V {hm['V']:+.3e}; zero modes {hm['nzero']} (rank {hm['rankT']} + 1), negative "
                f"{hm['n_neg']}, lowest non-zero {hm['lowest_nonzero']:+.7f}; second doublet above the light one "
                f"{rec.get('second_doublet', {}).get('gap')}")
    return rec


def brief(rec, fb=None):
    """one line of the numbers the report uses."""
    if not rec.get('adm'):
        return 'INADMISSIBLE'
    b = rec['base']; gw = b['GW']; d = rec.get('dk1') or {}; h = rec.get('hess') or {}; iv = rec.get('iv_full') or {}
    lv = rec.get('L_levels') or {}; stb = d.get('stability') or {}; yk = rec['yuk']; mj = rec.get('majorana') or {}
    t2 = (rec.get('typeII') or {}).get('at_mR') or {}
    pre = '' if fb is None else f"sAF {fb['p']['sAF']:.6f} a {fb['a']:.10f} "
    return (pre + f"y {rec['y']:.10f} s {rec['s']:.10f} tb {yk['tb']:.6f} | {rec['conv']} k {rec['MWR_over_mR']:.10f} v "
            f"{gw['v']:.8e} M_WR {gw['MWR']:.8e} B {gw['B']:.7e} | RG {yk['RG']:+.2e} fit "
            f"{abs(yk['dy']) + abs(yk['ds']):.1e} S3 {rec['N3_selfcons']} | M_h {rec.get('Mh')} with dK1 "
            f"{rec.get('Mh_dK1')} long-lived {d.get('long_lived')} margin {stb.get('margin_min')} | (iv) "
            f"{iv.get('CW')} | Delta_L M/M_WR {lv.get('six_M_over_MWR')} | type II c {(t2.get('c_eng') or [None])[0]} "
            f"| Hessian zero modes {h.get('nzero')} (rank {h.get('rankT')} + 1) negative {h.get('n_neg')} lowest "
            f"non-zero {h.get('lowest_nonzero')} | Lam_h min {b.get('Lh_min')} | M_i {mj.get('M')} f(mu_e) "
            f"{mj.get('f_mu_e')} | parity {rec.get('parity_ok')} | N1 {rec.get('N1')} N2_hess {rec.get('N2_hess')} N3 "
            f"{rec.get('N3')} N4 {rec.get('N4')}")


# ------------------------------------------------------------------------------------------- S2b (GL-JN's rule)
def saf_trial(R, fb, sig, x, start, log=None, tag=''):
    """one trial of the sAF search: sAF = x on fb's direction, (a, y, s) re-solved (solve3) from start, then GL-JN's
    quick record (the matching with dK1; no ORDER, no (iv), no type II). Returns the trial dict (with '_sol', '_p')
    or a dict with 'fail'."""
    p = dict(fb['p']); p['sAF'] = float(x)
    t0 = time.time()
    sol = solve3(R, p, bvec(fb), sig, (start['a'], start['y'], start['s']))
    if 'fail' in sol:
        if log:
            log(f'    {tag}sAF {x:.6f}: no solution of the fit ({sol["fail"]})')
        return dict(sAF=float(x), fail=str(sol['fail']))
    q = EN.record(R, sol['c0'], sig, sol['y'], sol['s'], do_order=False, do_iv=False, do_t2=False)
    yk = q.get('yuk') or {}
    t = dict(sAF=float(x), a=sol['a'], y=sol['y'], s=sol['s'], Mh=q.get('Mh'), Mh_dK1=q.get('Mh_dK1'),
             N1=q.get('N1'), S3=q.get('N3_selfcons'), long_lived=q.get('N3_longlived'), k=q.get('MWR_over_mR'),
             tb=yk.get('tb'), RG=yk.get('RG'), fp_iters=sol['fp_iters'], newton_steps=sol['newton_steps'],
             start_index=sol['start_index'], sec=round(time.time() - t0, 1))
    t['_sol'] = sol; t['_p'] = p
    if log:
        log(f"    {tag}sAF {x:.6f}: a {t['a']:.8f} y {t['y']:.8f} s {t['s']:.8f} k {t['k']} M_h {t['Mh']} with dK1 "
            f"{t['Mh_dK1']} N1 {t['N1']} S3 {t['S3']} long-lived {t['long_lived']} [{t['sec']:.0f} s]")
    return t


def _pub(t):
    return {k: v for k, v in t.items() if not k.startswith('_')}


def retune_sAF(R, fb, sig, log, budget, first=None, target=None, tol=None):
    """S2b for one direction: sAF alone moved until |M_h (with dK1) - 125| <= 1 GeV with the third-family fit closed;
    a and (y, s) re-solved at every trial. GL-JN's gljn_s2.retune_sAF step for step (secant from the base sAF with
    GL-HE's slope -400 GeV per unit, at most four secant trials; then the grid outwards with bisection on a sign
    change), with solve3 in place of the bracketing solve. first = the base point if it is already solved (GL-JN's
    function re-solves at the base value as its first trial; here that record is at hand and is not repeated).
    Returns (trial or None, list of trials)."""
    target = C3.MH_TARGET if target is None else target
    tol = C3.MH_TOL if tol is None else tol
    trials = []

    def trial(x, start):
        if budget['n'] <= 0 or time.time() > budget['t_end']:
            return None
        budget['n'] -= 1
        t = saf_trial(R, fb, sig, x, start, log)
        trials.append(t)
        return None if 'fail' in t else t

    def good(t):
        return bool(t is not None and t['Mh_dK1'] is not None and abs(t['Mh_dK1'] - target) <= tol and t['S3'])

    def usable(t):
        return t is not None and t.get('Mh_dK1') is not None

    start = dict(a=fb['a'], y=fb['y'], s=fb['s'])
    x0 = float(fb['p']['sAF'])
    t0 = first if first is not None else trial(x0, start)
    pts = [t0] if usable(t0) else []
    if good(t0):
        return t0, trials
    if pts:                                               # secant
        x1 = min(max(x0 + (pts[0]['Mh_dK1'] - target) / C3.SAF_SLOPE, C3.SAF_BOUNDS[0]), C3.SAF_BOUNDS[1])
        for _ in range(4):
            if abs(x1 - pts[-1]['sAF']) < 1e-9:
                break
            t1 = trial(x1, dict(a=pts[-1]['a'], y=pts[-1]['y'], s=pts[-1]['s']))
            if not usable(t1):
                break
            pts.append(t1)
            if good(t1):
                return t1, trials
            a_, b_ = pts[-2], pts[-1]
            if abs(b_['Mh_dK1'] - a_['Mh_dK1']) < 1e-9:
                break
            x1 = b_['sAF'] + (target - b_['Mh_dK1']) * (b_['sAF'] - a_['sAF']) / (b_['Mh_dK1'] - a_['Mh_dK1'])
            x1 = min(max(x1, C3.SAF_BOUNDS[0]), C3.SAF_BOUNDS[1])
    for x in C3.SAF_GRID:                                 # grid outwards, bisection on a sign change
        if any(abs(x - q['sAF']) < 1e-9 for q in trials) or any(abs(x - q['sAF']) < 1e-9 for q in pts):
            continue
        near = min(pts, key=lambda q: abs(q['sAF'] - x)) if pts else None
        st = start if near is None else dict(a=near['a'], y=near['y'], s=near['s'])
        t = trial(x, st)
        if not usable(t):
            continue
        pts.append(t)
        if good(t):
            return t, trials
        srt = sorted(pts, key=lambda q: q['sAF'])
        for u, w in zip(srt[:-1], srt[1:]):
            if (u['Mh_dK1'] - target) * (w['Mh_dK1'] - target) < 0:
                lo, hi = u, w
                for _ in range(8):
                    xm = lo['sAF'] + (target - lo['Mh_dK1']) * (hi['sAF'] - lo['sAF']) / (hi['Mh_dK1'] - lo['Mh_dK1'])
                    tm = trial(xm, dict(a=lo['a'], y=lo['y'], s=lo['s']))
                    if not usable(tm):
                        break
                    pts.append(tm)
                    if good(tm):
                        return tm, trials
                    if (tm['Mh_dK1'] - target) * (lo['Mh_dK1'] - target) < 0:
                        hi = tm
                    else:
                        lo = tm
                break
    return None, trials


def _fb_out(fb, retuned):
    return dict(p=dict(fb['p']), bhat_src=np.asarray(fb['bhat_src'], float).tolist(), bhat=bvec(fb).tolist(),
                completed=bool(fb.get('completed', True)), a=fb['a'], y=fb['y'], s=fb['s'], retuned=list(retuned),
                Lb=float(HE.LB), b_nonzero=nonzero(fb['a'] * bvec(fb)))


def core3(R, CTX, base, sig, log, out, s2b_target=None, s2b_budget=None, force_s2b=False):
    """The chain for one base boundary at the current Majorana setting (protocol s.3.5):
    S2a strict (the closure test at the untouched base point; the record only if it closes), S2a solved (solve3, then
    the record), S2b (sAF, then b84 with its partner tied). Fills out (strict, solve, solved, S2b, final, retuned,
    final_boundary, flags)."""
    fb = dict(base); retuned = list(base['retuned'])
    cl = closes(R, fb, sig)
    out['strict'] = cl
    log(f"S2a strict: the untouched base point (sAF {fb['p']['sAF']:.6f}, a {fb['a']:.10f}): closure test {cl}")
    final = None
    if cl.get('S3'):
        log('  the third-family fit closes as it is: the record here')
        final = record3(R, CTX, fb, sig, log=log)
        out['strict_record'] = final
    else:
        log('S2a solved: (y, s) and the amplitude a re-solved (Newton, then the engine fixed point); L1 numbers and the '
            'direction held')
        sol = solve3(R, fb['p'], bvec(fb), sig, (fb['a'], fb['y'], fb['s']), log=log)
        out['solve'] = {k: v for k, v in sol.items() if k != 'c0'}
        if 'fail' in sol:
            log(f'  no solution of the fit: {out["solve"]}; the record at the untouched point')
            final = record3(R, CTX, fb, sig, log=log)
            out['strict_record'] = final
        else:
            log(f"  a {sol['a']:.10f} (base {base['a']:.10f}) y {sol['y']:.10f} s {sol['s']:.10f} RG {sol['RG']:+.2e}; "
                f"Newton steps {sol['newton_steps']} from start {sol['start_index']}; engine fixed point after "
                f"{sol['fp_iters']} iterations (moved (y, s) by {sol['newton_minus_fp']})")
            fb.update(a=sol['a'], y=sol['y'], s=sol['s'])
            final = record3(R, CTX, fb, sig, log=log)
            out['solved'] = final
            if 'a' not in retuned:
                retuned.append('a')
    log('  ' + brief(final, fb))
    if (final.get('N1') and final.get('N2_hess') and not final.get('N3')) or (force_s2b and final.get('N1')):
        budget = dict(n=C3.BUDGET_TRIALS, t_end=time.time() + C3.BUDGET_SEC) if s2b_budget is None else s2b_budget
        log('S2b: N1 and the Hessian check hold, N3 fails -> sAF alone')
        got = None
        first = dict(sAF=float(fb['p']['sAF']), a=fb['a'], y=fb['y'], s=fb['s'], Mh=final.get('Mh'),
                     Mh_dK1=final.get('Mh_dK1'), N1=final.get('N1'), S3=final.get('N3_selfcons'),
                     long_lived=final.get('N3_longlived'), k=final.get('MWR_over_mR'), base=True)
        pt, trials = retune_sAF(R, fb, sig, log, budget, first=first, target=s2b_target)
        out['S2b'] = dict(base_point=first, sAF_trials=[_pub(t) for t in trials])
        if pt is not None and not pt.get('base'):
            fb1 = dict(fb); fb1['p'] = pt['_p']; fb1.update(a=pt['_sol']['a'], y=pt['_sol']['y'], s=pt['_sol']['s'])
            rec = record3(R, CTX, fb1, sig, log=log)
            log('  sAF point: ' + brief(rec, fb1))
            out['S2b']['sAF_record'] = rec
            if rec['N1'] and rec['N2_hess'] and rec['N3']:
                got = (rec, fb1, ['sAF'])
        if got is None and not force_s2b:
            log('S2b: sAF alone fails -> b84 as well (its partner b125 tied)')
            out['S2b']['b84'] = []
            for t84 in C3.T84:
                fb2 = dict(fb); bs = np.array(fb['bhat_src'], float).copy(); bs[84 - NN] *= t84
                fb2['bhat_src'] = bs.tolist()
                pt, trials = retune_sAF(R, fb2, sig, log, budget, target=s2b_target)
                ent = dict(t84=t84, sAF_trials=[_pub(t) for t in trials])
                if pt is not None:
                    fb3 = dict(fb2); fb3['p'] = pt['_p']
                    fb3.update(a=pt['_sol']['a'], y=pt['_sol']['y'], s=pt['_sol']['s'])
                    rec = record3(R, CTX, fb3, sig, log=log)
                    log(f'  b84 x {t84}: ' + brief(rec, fb3))
                    ent['record'] = rec
                    if rec['N1'] and rec['N2_hess'] and rec['N3']:
                        got = (rec, fb3, ['sAF', 'b84'])
                out['S2b']['b84'].append(ent)
                if got is not None:
                    break
        out['S2b']['budget_left'] = dict(n=budget['n'], sec=budget['t_end'] - time.time())
        out['S2b']['exhausted'] = bool(budget['n'] <= 0 or time.time() > budget['t_end'])
        out['S2b']['success'] = got is not None
        if got is not None:
            final = got[0]; fb = got[1]
            for x in ['a'] + got[2]:
                if x not in retuned:
                    retuned.append(x)
    out['final'] = final
    out['retuned'] = retuned
    out['final_boundary'] = _fb_out(fb, retuned)
    out['flags'] = {k: final.get(k) for k in ('N1', 'N2_hess', 'N3', 'N4', 'parity_ok')}
    return out


def _base_of(pb):
    return dict(p=dict(pb['p']), bhat_src=[float(x) for x in pb['bhat_src']], a=float(pb['a']), y=float(pb['y']),
                s=float(pb['s']), retuned=list(pb['retuned']), completed=bool(pb.get('completed', True)))


def s2(R, CTX, log, run, cand, it, dry=False):
    """decisive: the chain for candidate cand at iteration it on the COMPLETED boundary. Output
    out/S2_c<cand>_it<it>.json. dry=True (controls only, before the freeze): the same chain on the STORED boundary of
    point A at iteration 0 (it reproduces GL-JN2's S2_c<cand>_it0), output out/dry_S2_c<cand>_it0_run<run>.json."""
    h = 'DRY-NOT-A-RESULT' if dry else C3.assert_frozen(PINS, C3.ENGINE_SOURCES)
    name = (f'dry_S2_c{cand}_it{it}_run{run}') if dry else f'S2_c{cand}_it{it}'
    if (OUT / f'{name}.json').exists():
        log(f'{name}.json exists: nothing to do'); return None
    c = C3.candidates()[cand]
    A = EN.point_A(R); sig = A['sig']
    out = dict(cand=cand, it=it, utc=C3.utc(), frozen_prefix_sha256=h, dry=dry,
               fit=dict(M=c['M'], ang=c['ang'], BR=c['BR'], role=c['role'], origin=c['origin'], vt=c['vt']))
    if it == 0:
        f_in = [float(x) for x in c['f']]
        base = dict(p=dict(A['p']), bhat_src=[float(x) for x in A['bhat']], a=float(A['a']), y=float(A['y']),
                    s=float(A['s']), retuned=[], completed=not dry)
    else:
        assert not dry
        s3p = C3.load(OUT / f'S3_c{cand}_it{it - 1}.json')
        f_in = [float(x) for x in s3p['f_need']]
        base = _base_of(C3.load(OUT / f'S2_c{cand}_it{it - 1}.json')['final_boundary'])
    EN.restore_setting()
    EN.set_majorana(f_in)
    log(f'{name}: candidate {cand} ({c["role"]}), M {c["M"]}; Majorana couplings at m_R set to {f_in}; base sAF '
        f'{base["p"]["sAF"]}, re-tuned so far {base["retuned"]}; completed boundary {base["completed"]}; Lambda_b '
        f'{HE.LB:.6e}')
    out['f_in'] = f_in
    t0 = time.time()
    try:
        core3(R, CTX, base, sig, log, out)
        log(f'{name} FINAL (re-tuned {out["retuned"]}): ' + brief(out['final'], out['final_boundary']))
    finally:
        EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    C3.dump(OUT / f'{name}.json', out)
    return out


# ------------------------------------------------------------------------------------------- ORDER
def order_starts(R, r, sig):
    """the list of starts (name, group, vector, ftol), the same in every worker: GL-S's 44 (11 special + 9 Sigma +
    24 random, this test's seed), kicked starts at D5 and at its mirror image, mirror images of the displaced
    starts, and mixed starts with both triplets non-zero, with and without a doublet. After Check PP's
    pp_lib.order_starts, with this test's seeds and the group 'mixed0' (no doublet) added."""
    S = R.S; C = S.C; n = S.nD5; nL = S.sp['D5_L']
    starts = []
    sp = dict(S.sp); sg = gr.sigma_starts(S)
    for k, v in sp.items():
        starts.append((k, 'flat', v, 1e-14))
    for k, v in sg.items():
        starts.append((k, 'flat', v, 1e-14))
    rng = np.random.default_rng(C3.ORDER_SEED)
    for j in range(C3.ORDER_NRAND):
        starts.append((f'random{j}', 'flat', rng.normal(size=C.n), 1e-14))
    assert len(starts) == 44, len(starts)
    rng = np.random.default_rng(C3.KICK_SEED)
    blk = {'all': np.arange(C.n)}
    for nm in ('R', 'L', 'P', 'S'):
        blk[nm] = np.arange(C.off[nm], C.off[nm] + 2 * C.nc[nm])
    for base, tag, reps in ((n, 'kickD5', 2), (nL, 'kickD5L', 1)):
        for nm, idx in blk.items():
            for j in range(reps):
                k = np.zeros(C.n); k[idx] = rng.normal(size=len(idx)); k -= (k @ base) * base
                starts.append((f'{tag}_{nm}{j}', tag, base + 1e-2 * k / np.linalg.norm(k), 1e-15))
    for k in ('D5_R+Phi_up', 'D5_R+Phi_dn'):
        starts.append(('P(' + k + ')', 'mirror', C.parity(sp[k]), 1e-14))
    for k in ('D5_R+Sig15_up', 'D5_R+Sig_LQ1', 'D5_R+Sig_oct'):
        starts.append(('P(' + k + ')', 'mirror', C.parity(sg[k]), 1e-14))
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
    rl = R.H.real_dir(lf['h'].astype(complex)); rl = rl / np.linalg.norm(rl)
    u = lambda x: x / np.linalg.norm(x)
    dbl = dict(Phi_up=u(sp['Phi_up']), Phi_dn=u(sp['Phi_dn']), Phi_diag=u(sp['Phi_diag']), Sig15_up=u(sg['Sig15_up']),
               light=rl)
    e = lambda i, a: np.eye(8)[2 * i + a]
    nL2 = u(C.assemble({'L': np.outer(e(0, 1), e(0, 1)).reshape(4, 2, 4, 2).astype(complex)}))
    for nm, d in dbl.items():
        starts.append((f'D5_R+D5_L+0.3 {nm}', 'mixed', (n + nL) / math.sqrt(2) + 0.3 * d, 1e-14))
    for nm in ('Phi_up', 'Phi_dn', 'light'):
        starts.append((f'D5_R+0.5 D5_L+0.5 {nm}', 'mixed', n + 0.5 * nL + 0.5 * dbl[nm], 1e-14))
        starts.append((f'D5_R+D5_L+1.0 {nm}', 'mixed', n + nL + dbl[nm], 1e-14))
    for nm in ('Phi_up', 'Phi_dn'):
        starts.append((f'D5_R+D5_L(colour 0, weak 1)+0.5 {nm}', 'mixed', n + nL2 + 0.5 * dbl[nm], 1e-14))
    rng = np.random.default_rng(C3.MIX_SEED)
    D = list(R.H.DOUB)
    for j in range(6):
        x = np.zeros(C.n)
        for idx in (blk['R'], blk['L'], np.array(D)):
            k = rng.normal(size=len(idx)); x[idx] = k / np.linalg.norm(k)
        starts.append((f'random R + random L + random doublet {j}', 'mixed', x, 1e-14))
    # both triplets, no doublet
    starts.append(('D5_R+0.5 D5_L', 'mixed0', n + 0.5 * nL, 1e-14))
    starts.append(('0.5 D5_R+D5_L', 'mixed0', 0.5 * n + nL, 1e-14))
    starts.append(('D5_R+D5_L(colour 0, weak 1)', 'mixed0', n + nL2, 1e-14))
    starts.append(('D5_R+0.5 D5_L(colour 0, weak 1)', 'mixed0', n + 0.5 * nL2, 1e-14))
    for j in range(4):
        x = np.zeros(C.n)
        for idx in (blk['R'], blk['L']):
            k = rng.normal(size=len(idx)); x[idx] = k / np.linalg.norm(k)
        starts.append((f'random R + random L {j}', 'mixed0', x, 1e-14))
    return [(nm, grp, v / np.linalg.norm(v), ft) for nm, grp, v, ft in starts], dbl, nL2


def plane_scan(R, fv, dbl, nL2, log=None):
    """V on the unit sphere of span(D5_R, D5_L or a second Delta_L orientation, one doublet direction): a grid in the
    two angles; the lowest value and where (all three non-zero only in the interior). Reported, never decisive."""
    S = R.S; n = S.nD5; res = []
    t0 = time.time()
    fv.val_grad(np.array([n] * 40))
    per = (time.time() - t0) / 40
    ng = 21 if 20 * 21 * 21 * per < 240 else 11
    if log:
        log(f'   plane scan: {per * 1e3:.1f} ms per evaluation -> grid {ng} x {ng}')
    th = np.linspace(0, math.pi / 2, ng)
    for lname, nl in (('D5_L', S.sp['D5_L']), ('D5_L(colour 0, weak 1)', nL2)):
        for dname, d in dbl.items():
            for sgn in (1.0, -1.0):
                T, Ph = np.meshgrid(th, th, indexing='ij')
                a = np.cos(T) * np.cos(Ph); b = sgn * np.sin(T) * np.cos(Ph); cc = np.sin(Ph)
                X = a.ravel()[:, None] * n[None, :] + b.ravel()[:, None] * nl[None, :] + cc.ravel()[:, None] * d[None, :]
                X /= np.linalg.norm(X, axis=1, keepdims=True)
                v = np.concatenate([fv.val_grad(X[i:i + 200])[0] for i in range(0, len(X), 200)])
                inter = (np.abs(a.ravel()) > 1e-9) & (np.abs(b.ravel()) > 1e-9) & (np.abs(cc.ravel()) > 1e-9)
                k = int(np.argmin(v)); ki = int(np.argmin(np.where(inter, v, np.inf)))
                arc = v.reshape(ng, ng)[:, 0]
                res.append(dict(L=lname, doublet=dname, sign_L=sgn, min=float(v[k]),
                                at=(float(a.ravel()[k]), float(b.ravel()[k]), float(cc.ravel()[k])),
                                min_interior=float(v[ki]), arc_R_to_L_max=float(arc.max()),
                                arc_R_to_L_min=float(arc.min()), n_negative=int((v < -1e-9).sum())))
    if log:
        log(f"   plane scan: {len(res)} planes; lowest {min(x['min'] for x in res):+.3e}; lowest interior "
            f"{min(x['min_interior'] for x in res):+.3e}; points below -1e-9: {sum(x['n_negative'] for x in res)}; "
            f"arc D5 -> mirror max {max(x['arc_R_to_L_max'] for x in res):+.4e}")
    return res


def order_job(R, CTX, log, run, cand, it, part, nparts, dry=False, only=None, do_scan=None):
    """decisive: ORDER at the final boundary of out/S2_c<cand>_it<it>.json: every start with index % nparts == part.
    One line per start in out/O_c<cand>_it<it>_part<part>of<nparts>_run<run>.jsonl as it finishes; rows of earlier
    (killed) runs of the same part are read and not repeated; the summary in the .json of the same name.
    dry=True (controls only): the starts listed in only, at out/dry_S2_c<cand>_it<it>_run<run>.json."""
    h = 'DRY-NOT-A-RESULT' if dry else C3.assert_frozen(PINS, C3.ENGINE_SOURCES)
    src = (f'dry_S2_c{cand}_it{it}_run{run}.json') if dry else f'S2_c{cand}_it{it}.json'
    d = C3.load(OUT / src); fb = _base_of(d['final_boundary']); fin = d['final']
    stem0 = ('dry_' if dry else '') + f'O_c{cand}_it{it}_part{part}of{nparts}'
    stem = f'{stem0}_run{run}'
    assert not (OUT / (stem + '.jsonl')).exists() and not (OUT / (stem + '.json')).exists()
    if not dry and any(OUT.glob(stem0 + '_run*.json')):
        log(f'{stem0}: a summary of an earlier run exists: nothing to do'); return None
    out = dict(cand=cand, it=it, part=part, nparts=nparts, utc=C3.utc(), frozen_prefix_sha256=h, s2=src,
               f_in=d['f_in'], seeds=dict(order=C3.ORDER_SEED, nrand=C3.ORDER_NRAND, kick=C3.KICK_SEED,
                                          mix=C3.MIX_SEED))
    if not (fin.get('adm') and fin.get('gw_ok')):
        out.update(note='no GW point', rows=[])
        C3.dump(OUT / (stem + '.json'), out); return out
    A = EN.point_A(R); sig = A['sig']
    EN.restore_setting(); EN.set_majorana(d['f_in']); t0 = time.time()
    S = R.S
    try:
        r = HE.evaluate(R, c0_of(R, fb), fb['y'], fb['s'], want_gw=True)
        ce = np.asarray(r['gw']['c_e'])
        starts, dbl, nL2 = order_starts(R, r, sig)
        fv = gr.FastVS(S, ce)
        n = S.nD5; nL = S.sp['D5_L']
        vD5 = float(fv.val_grad(n[None, :])[0][0]); vD5L = float(fv.val_grad(nL[None, :])[0][0])
        hess = E2.hess_check(R, ce); hm = hess_at(R, ce, nL)
        todo = [i for i in range(len(starts)) if i % nparts == part and (only is None or i in only)]
        old = {}
        for f in sorted(OUT.glob(stem0 + '_run*.jsonl')):
            for ln in f.read_text(encoding='utf-8').splitlines():
                if ln.strip():
                    q = json.loads(ln); old[q['i']] = dict(q, from_run=f.name)
        log(f"ORDER c{cand} it{it} part {part} of {nparts}: {len(starts)} starts in all, {len(todo)} here "
            f"({len([i for i in todo if i in old])} already done in an earlier run); evaluator built "
            f"[{time.time() - t0:.0f} s]; V(D5) {vD5:+.3e} V(mirror) {vD5L:+.3e}; mu_e {r['gw']['mu_e']:.8e}; Hessian "
            f"at D5: zero modes {hess['nzero']} (rank {hess['rankT']} + 1) negative {hess['n_neg']} lowest non-zero "
            f"{hess['lowest_nonzero']} ok {hess['ok']}; at the mirror: zero modes {hm['nzero']} negative {hm['n_neg']} "
            f"lowest non-zero {hm['lowest_nonzero']}")
        rows = []
        fh = open(OUT / (stem + '.jsonl'), 'w', encoding='utf-8', newline='\n', buffering=1)
        for i in todo:
            nm, grp, x0, ft = starts[i]
            if i in old:
                rows.append(old[i]); continue
            t1 = time.time()
            v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=ft)[0]
            info = gr.orbit_info_S(S, x)
            row = dict(i=i, name=nm, group=grp, value=float(v), isD5=bool(gr.is_D5_S(info)),
                       side=('R' if info['normR'] >= info['normL'] else 'L'), normR=info['normR'], normL=info['normL'],
                       normP=info['normP'], normS=info['normS'], rankR=info['rankR'], rankL=info['rankL'],
                       stab=info['stab'], v_start=float(fv.val_grad(x0[None, :])[0][0]), sec=round(time.time() - t1, 1))
            rows.append(row); fh.write(json.dumps(row) + '\n')
            log(f"  [{i:2d}] {grp:8s} {nm}: V {v:+.3e} D5 {row['isD5']} ({row['side']}) |R| {info['normR']:.4f} |L| "
                f"{info['normL']:.4f} |P| {info['normP']:.4f} |S| {info['normS']:.4f} stab {info['stab']} "
                f"[{row['sec']:.0f} s]")
        fh.close()
        out.update(n_starts=len(starts), names=[(i, s_[0], s_[1]) for i, s_ in enumerate(starts)], rows=rows,
                   V_D5=vD5, V_D5L=vD5L, hess=hess, hess_mirror=hm, Lh_min=fin['base'].get('Lh_min'),
                   mu_e=r['gw']['mu_e'], ce_check=float(np.sum(ce * np.arange(len(ce)))),
                   parity_at_mu_e=par_res(R, CTX, ce))
        if (do_scan if do_scan is not None else (part == 0 and not dry)):
            try:
                out['plane_scan'] = plane_scan(R, fv, dbl, nL2, log=log)
            except Exception as e:                   # reported, never decisive
                out['plane_scan'] = dict(error=repr(e))
                log(f'   plane scan failed: {e!r}')
        out['sec'] = round(time.time() - t0, 1)
        C3.dump(OUT / (stem + '.json'), out)
        log(f"ORDER c{cand} it{it} part {part}: lowest {min(x['value'] for x in rows):+.3e}; ends that are not D5 "
            f"or its mirror: {len([1 for x in rows if not x['isD5']])}, their lowest "
            f"{min([x['value'] for x in rows if not x['isD5']] or [float('nan')]):+.3e} [{out['sec']} s]")
    finally:
        EN.restore_setting()
    return out


# ------------------------------------------------------------------------------------------- the sAF interval
def _edge(pts, target):
    """the sAF at which M_h (with dK1) crosses target: quadratic through the three points nearest the crossing if it
    is bracketed by two neighbouring points; else None."""
    srt = sorted(pts, key=lambda q: q['sAF'])
    for u, w in zip(srt[:-1], srt[1:]):
        if (u['Mh_dK1'] - target) * (w['Mh_dK1'] - target) <= 0:
            xl = u['sAF'] + (target - u['Mh_dK1']) * (w['sAF'] - u['sAF']) / (w['Mh_dK1'] - u['Mh_dK1'])
            near = sorted(srt, key=lambda q: abs(q['sAF'] - xl))[:3]
            co = np.polyfit([q['sAF'] for q in near], [q['Mh_dK1'] for q in near], 2)
            rts = [float(z.real) for z in np.roots([co[0], co[1], co[2] - target]) if abs(z.imag) < 1e-12]
            rts = [z for z in rts if u['sAF'] - 1e-12 <= z <= w['sAF'] + 1e-12]
            return dict(sAF=(rts[0] if rts else float(xl)), linear=float(xl), between=(u['sAF'], w['sAF']),
                        quadratic=bool(rts))
    return None


def fine_job(R, CTX, log, run, cand, it):
    """reported: how finely sAF must be set at the final boundary of out/S2_c<cand>_it<it>.json. Extra solves at
    sAF* + C3.FINE_STEPS (the fit re-solved at each; GL-JN's quick record), one more at +-C3.FINE_EXTRA on a side
    whose window edge is not bracketed. Output out/F_c<cand>_it<it>.json."""
    h = C3.assert_frozen(PINS, C3.ENGINE_SOURCES)
    name = f'F_c{cand}_it{it}'
    if (OUT / f'{name}.json').exists():
        log(f'{name}.json exists: nothing to do'); return None
    d = C3.load(OUT / f'S2_c{cand}_it{it}.json'); fb = _base_of(d['final_boundary']); fin = d['final']
    A = EN.point_A(R); sig = A['sig']
    EN.restore_setting(); EN.set_majorana(d['f_in']); t0 = time.time()
    x0 = float(fb['p']['sAF'])
    base = dict(sAF=x0, a=fb['a'], y=fb['y'], s=fb['s'], Mh=fin.get('Mh'), Mh_dK1=fin.get('Mh_dK1'),
                N1=fin.get('N1'), S3=fin.get('N3_selfcons'), long_lived=fin.get('N3_longlived'),
                k=fin.get('MWR_over_mR'), base=True)
    out = dict(cand=cand, it=it, utc=C3.utc(), frozen_prefix_sha256=h, f_in=d['f_in'], base=base, trials=[])
    pts = [base]
    try:
        def add(x):
            near = min(pts, key=lambda q: abs(q['sAF'] - x))
            t = saf_trial(R, fb, sig, x, near, log, tag='fine: ')
            out['trials'].append(_pub(t))
            if 'fail' not in t and t.get('Mh_dK1') is not None:
                pts.append(t)
        for dx in sorted(C3.FINE_STEPS, key=abs):
            add(x0 + dx)
        lo, hi = C3.MH_WINDOW
        for target, key in ((lo, 'edge_low_Mh'), (hi, 'edge_high_Mh')):
            e = _edge(pts, target)
            if e is None and len(pts) >= 2:
                srt = sorted(pts, key=lambda q: q['sAF'])
                rising = srt[-1]['Mh_dK1'] > srt[0]['Mh_dK1']
                up = (target > max(q['Mh_dK1'] for q in pts))
                sgn = 1.0 if (up == rising) else -1.0
                add(x0 + sgn * C3.FINE_EXTRA)
                e = _edge(pts, target)
            out[key] = e
        srt = sorted(pts, key=lambda q: q['sAF'])
        pm = [q for q in srt if abs(abs(q['sAF'] - x0) - 0.005) < 1e-9]
        if len(pm) == 2:
            out['slope_central'] = (pm[1]['Mh_dK1'] - pm[0]['Mh_dK1']) / (pm[1]['sAF'] - pm[0]['sAF'])
        co = np.polyfit([q['sAF'] - x0 for q in srt], [q['Mh_dK1'] for q in srt], min(2, len(srt) - 1))
        out['slope_fit'] = float(co[-2]); out['curvature_fit'] = float(2 * co[0]) if len(co) == 3 else None
        el, eh = out.get('edge_low_Mh'), out.get('edge_high_Mh')
        if el and eh:
            a_, b_ = sorted((el['sAF'], eh['sAF']))
            out['interval'] = dict(sAF_min=a_, sAF_max=b_, width=b_ - a_, below=x0 - a_, above=b_ - x0)
        out['points'] = [_pub(q) for q in srt]
        out['all_ok_in_window'] = bool(all(q.get('N1') and q.get('S3') and q.get('long_lived') for q in srt
                                           if C3.in_window(q.get('Mh_dK1'))))
        log(f"fine c{cand} it{it}: sAF* {x0:.6f} M_h(dK1) {base['Mh_dK1']}; slope (central, +-0.005) "
            f"{out.get('slope_central')} GeV per unit, fit {out['slope_fit']:.2f}; window edges at sAF "
            f"{None if not eh else eh['sAF']} (128.2) and {None if not el else el['sAF']} (122.2); interval "
            f"{out.get('interval')}; N1, S3 and long-lived at every point inside the window: {out['all_ok_in_window']}")
    finally:
        EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    C3.dump(OUT / f'{name}.json', out)
    return out


# ------------------------------------------------------------------------------------------- the Higgs margin
def _mode3(om, mode, mu):
    e = om['modes'][mode]
    sm = E2.sm_side(e['lam_dK1'], mu)
    usable = bool(e['dl_1loop_spread'] < C3.V2_SPREAD_DL and e.get('dK1_spread', 0.0) < C3.V2_SPREAD_DK)
    return dict(Mh=sm['Mh'], Mh_noK1=e['Mh'], lam=e['lam_dK1'], dK1=e.get('dK1'), dl_1loop=e['dl_1loop'],
                dl_1loop_parts=e['dl_1loop_parts'], dl_1loop_spread=e['dl_1loop_spread'],
                dK1_spread=e.get('dK1_spread'), usable=usable, long_lived=sm['long_lived'],
                stability=sm['stability'])


def margin3(R, fb, sig, log, v47=('V4', 'V5', 'V6', 'V7'), do_scale=True):
    """The Higgs mass with dK1 at the boundary fb at the current Majorana setting, as GL-JN2's gljn2_eng.margin
    (V0 frozen convention; V1 the engine's other GW convention; V2 exact heavy spectra; V3 both; V4-V7 M_t +-0.30 GeV
    and alpha_s +-0.0009 with the SM side and the top Yukawa target moved together and the fit re-solved; the two
    matching-scale tables), with two changes: the re-solve for a shifted top Yukawa target is solve3 with delta
    (Newton) instead of the bracketing solve, and the exact-spectra variants carry their fit spreads and a flag
    'usable' (C3.V2_SPREAD_DL, C3.V2_SPREAD_DK)."""
    st = HE.ST; t0 = time.time()
    p = fb['p']; b = bvec(fb)
    c0 = c0_of(R, fb); y, s = fb['y'], fb['s']
    base = HE.full_record(R, c0, sig, y, s, 'gljn3', do_order=False, do_iv=False)
    mt = base['match']
    r = HE.evaluate(R, c0, y, s, want_gw=True)
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
    gw = r['gw']
    dk = EN.dk1(R, r, lf, mt['lam_mR'], mt['K'], st)
    V = {}
    out = dict(conv=gw['conv'], k=base['MWR_over_mR'], v=gw['v'], B=gw['B'], RG=base['RG'], S3=base['S3'],
               a=fb['a'], y=y, s=s, sAF=p['sAF'], f=[st.fm * x for x in gr.PATS[st.pat]],
               M4_eig=[float(x) for x in lf['M4_eig']], second_doublet_gap=float(lf['gap']))
    sm0 = E2.sm_side(dk['lam_dK1'], st.mend)
    V['V0'] = dict(Mh=dk['Mh_dK1'], lam=dk['lam_dK1'], long_lived=dk['long_lived'], stability=dk['stability'],
                   Mh_noK1=mt['Mh'], Mh_own_sm=sm0['Mh'], usable=True,
                   what='frozen convention (%s), projected spectra' % gw['conv'])
    if log:
        log(f"V0 {dk['Mh_dK1']:.6f} (without dK1 {mt['Mh']:.6f}; lambda {dk['lam_dK1']:+.9f}; conv {gw['conv']}; k "
            f"{base['MWR_over_mR']:.9f}; RG {base['RG']:+.2e}); second doublet above the light one {lf['gap']:.6f}")
    om = RF.own_matching(R, r)
    out['w8'] = om.get('w8'); out['wD_low'] = om.get('wD_low')
    V['V0_own'] = _mode3(om, 'proj', st.mend)
    V['V2'] = dict(_mode3(om, 'exact', st.mend), what='exact heavy spectra in the thresholds and dK1')
    out['own_minus_engine'] = V['V0_own']['Mh'] - dk['Mh_dK1']
    oc = E2.other_convention(R, r)
    out['other_convention'] = oc
    if oc is not None:
        om2 = RF.own_matching(R, r, Bgw=oc['B'], v=oc['v'])
        V['V1'] = dict(_mode3(om2, 'proj', st.mend), what='the other GW convention (%s), projected spectra' % oc['conv'])
        V['V3'] = dict(_mode3(om2, 'exact', st.mend), what='the other GW convention and exact spectra')
        om3 = RF.own_matching(R, r, Bgw=oc['B'], modes=('proj',))
        out['V1_v_held'] = om3['modes']['proj']['Mh_dK1']
    else:
        V['V1'] = dict(Mh=None, long_lived=False, usable=False, what='the other GW convention: none found')
        V['V3'] = dict(Mh=None, long_lived=False, usable=False, what='the other GW convention: none found')
    if log:
        log(f"own projected {V['V0_own']['Mh']:.6f} (own - engine {out['own_minus_engine']:+.2e}); V1 {V['V1']['Mh']} "
            f"({None if oc is None else oc['conv']}); V2 {V['V2']['Mh']} (usable {V['V2']['usable']}; fit spreads "
            f"{V['V2']['dl_1loop_spread']:.2e}, {V['V2']['dK1_spread']:.2e}); V3 {V['V3']['Mh']} (usable "
            f"{V['V3'].get('usable')}) [{time.time() - t0:.0f} s]")
    K, Lh, Bg = mt['K'], mt['Lam_h'], gw['B']
    lam = dk['lam_dK1']; Kc = K + dk['dK1']
    out['doublet_point'] = dict(K=K, dK1=dk['dK1'], Lam_h=Lh, B=Bg, depth_doublet=K * K / (4 * Lh), depth_D5=Bg / 2,
                                ratio=(K * K / (4 * Lh)) / (Bg / 2), ratio_with_dK1=(Kc * Kc / (4 * Lh)) / (Bg / 2),
                                h2_over_v2=K / (2 * Lh), lam_mR=lam, tree_quartic=4 * (Lh - K * K / (4 * Bg)),
                                fubini=(8 * math.pi ** 2 / (3 * abs(lam))) if lam < 0 else None,
                                needed_at_mR=4 * math.log(6.62e41 * st.mend))
    if do_scale:
        below = RF.run_below(R, r, x_min=0.45)
        tab = []
        for x in C3.SCALE_X:
            o = RF.own_matching(R, r, t=math.log(x * MR), below=below, modes=('proj',))
            pl = o['plane']; e = o['modes']['proj']
            ab = RF.own_AB(R, o['_c'], o['_g'], o['_fam'])
            lam_B = 4 * (pl['Lh'] - (pl['K'] + e['dK1']) ** 2 / (4 * ab['B'])) + o['tree']['dl'] + e['dl_1loop']
            tab.append(dict(x=x, K=pl['K'], Lh=pl['Lh'], dK1=e['dK1'], Mh_noK1=e['Mh'], Mh_B_held=e['Mh_dK1'],
                            B_mu=float(ab['B']), Mh_B_mu=RF.mh_of(lam_B, o['mu'])[0]))
            if log:
                log(f"  scale x {x:.2f}: B held {e['Mh_dK1']} | B(mu') {ab['B']:.5e} -> {tab[-1]['Mh_B_mu']}")
        out['scale'] = tab
    if v47:
        yt0 = E2.sm_side(lam, st.mend)['yt']
        out['yt_sm_central'] = yt0
        allv = dict(V4=(C3.MT0 + C3.DMT, C3.ALS0), V5=(C3.MT0 - C3.DMT, C3.ALS0), V6=(C3.MT0, C3.ALS0 + C3.DALS),
                    V7=(C3.MT0, C3.ALS0 - C3.DALS))
        for nm in v47:
            Mt, als = allv[nm]
            t1 = time.time()
            smv = E2.sm_side(lam, st.mend, Mt=Mt, als=als)
            delta = smv['yt'] - yt0
            ent = dict(Mt=Mt, als=als, delta_yt=delta, Mh_SM_side_only=smv['Mh'], usable=True,
                       what='M_t %.2f GeV, alpha_s %.4f: SM side and top Yukawa target, fit re-solved' % (Mt, als))
            sol = solve3(R, p, b, sig, (fb['a'], y, s), delta=delta)
            if 'fail' in sol:
                ent.update(Mh=None, long_lived=False, usable=False, fail=sol['fail'])
            else:
                cv = sol['c0']
                bv = HE.full_record(R, cv, sig, sol['y'], sol['s'], 'gljn3', do_order=False, do_iv=False)
                rv = HE.evaluate(R, cv, sol['y'], sol['s'], want_gw=True)
                lfv = HE.light_fit(rv['Mu'], rv['Md'], rv['E'], sig)
                dkv = EN.dk1(R, rv, lfv, bv['match']['lam_mR'], bv['match']['K'], st)
                smx = E2.sm_side(dkv['lam_dK1'], st.mend, Mt=Mt, als=als)
                ent.update(Mh=smx['Mh'], lam=dkv['lam_dK1'], long_lived=smx['long_lived'], stability=smx['stability'],
                           a=sol['a'], y=sol['y'], s=sol['s'], RG_minus_delta=sol['RG_minus_delta'],
                           fp_iters=sol['fp_iters'], conv=bv['GW']['conv'], k=bv['MWR_over_mR'], band=bv['band'],
                           Mh_central_SM=dkv['Mh_dK1'])
            V[nm] = ent
            if log:
                log(f"{nm} (M_t {Mt:.2f}, alpha_s {als:.4f}): delta y_t {delta:+.6f}; SM side alone {smv['Mh']}; "
                    f"re-solved a {ent.get('a')} (RG - delta {ent.get('RG_minus_delta')}) -> M_h {ent.get('Mh')} "
                    f"long-lived {ent.get('long_lived')} [{time.time() - t1:.0f} s]")
    out['V'] = V
    n04 = ('V0', 'V1', 'V2', 'V3'); n47 = ('V4', 'V5', 'V6', 'V7')
    have = all(nm in V and V[nm].get('Mh') is not None and V[nm].get('usable') for nm in n04 + n47)
    out['N3R_inner'] = bool(all(nm in V and V[nm].get('usable') and C3.in_window(V[nm].get('Mh'), C3.MH_ROOM)
                                and V[nm].get('long_lived') for nm in n04))
    out['N3R_outer'] = bool(all(nm in V and C3.in_window(V[nm].get('Mh'), C3.MH_WINDOW) and V[nm].get('long_lived')
                                for nm in n47))
    out['N3R_defined'] = bool(have)
    out['N3R'] = bool(have and out['N3R_inner'] and out['N3R_outer'])
    # the same over the usable variants only (reported beside N3R when an exact-spectra variant is unusable)
    us = [nm for nm in n04 if nm in V and V[nm].get('usable') and V[nm].get('Mh') is not None]
    out['N3R_usable_only'] = dict(variants=us, inner=bool(all(C3.in_window(V[nm]['Mh'], C3.MH_ROOM)
                                                              and V[nm].get('long_lived') for nm in us)),
                                  outer=out['N3R_outer'])
    out['sec'] = round(time.time() - t0, 1)
    return out


def margin_job(R, CTX, log, run, cand, it):
    """reported: the Higgs margin at the final boundary of out/S2_c<cand>_it<it>.json. Output
    out/M_c<cand>_it<it>.json."""
    h = C3.assert_frozen(PINS, C3.ENGINE_SOURCES)
    name = f'M_c{cand}_it{it}'
    if (OUT / f'{name}.json').exists():
        log(f'{name}.json exists: nothing to do'); return None
    d = C3.load(OUT / f'S2_c{cand}_it{it}.json'); fb = _base_of(d['final_boundary']); fin = d['final']
    out = dict(cand=cand, it=it, utc=C3.utc(), frozen_prefix_sha256=h, f_in=d['f_in'])
    if not (fin.get('adm') and fin.get('gw_ok') and fin.get('N3_selfcons')):
        out.update(N3R=False, N3R_defined=False, note='no consistent point (no GW point or the fit does not close)')
        C3.dump(OUT / f'{name}.json', out); return out
    A = EN.point_A(R)
    EN.restore_setting(); EN.set_majorana(d['f_in'])
    try:
        out.update(margin3(R, fb, A['sig'], log))
        out['V0_stored'] = fin.get('Mh_dK1')
        log(f"{name}: N3R {out['N3R']} (inner {out['N3R_inner']}, outer {out['N3R_outer']}, defined "
            f"{out['N3R_defined']}; over the usable variants {out['N3R_usable_only']}); "
            + ' '.join(f"{k} {v.get('Mh')}" for k, v in out['V'].items()))
    finally:
        EN.restore_setting()
    C3.dump(OUT / f'{name}.json', out)
    return out


# ------------------------------------------------------------------------------------------- controls (before the freeze)
def _stored_K1():
    d = C3.load(C3.J2OUT / 'S2_c1_it1.json'); pb = d['final_boundary']
    fb = dict(p=dict(pb['p']), bhat_src=[float(x) for x in pb['bhat']], a=float(pb['a']), y=float(pb['y']),
              s=float(pb['s']), retuned=list(pb['retuned']), completed=False)
    return d, fb


def control_C1(R, CTX, log, run):
    """C1: GL-JN2's stored K1 record (iteration 1) reproduced with the stored, parity-breaking boundary; and the
    margin machinery there (V0-V3 and V4 with the Newton re-solve) against GL-JN2's stored M_c1_it1.json."""
    C3.check_sources(C3.ENGINE_SOURCES)
    d, fb = _stored_K1(); fin = d['final']; A = EN.point_A(R); sig = A['sig']
    out = dict(utc=C3.utc()); t0 = time.time()
    EN.restore_setting(); EN.set_majorana(d['f_in'])
    try:
        rec = record3(R, CTX, fb, sig, log=log)
        log('C1: ' + brief(rec, fb))
        dev = dict(Mh=rec['Mh'] - fin['Mh'], Mh_dK1=rec['Mh_dK1'] - fin['Mh_dK1'],
                   k=rec['MWR_over_mR'] / fin['MWR_over_mR'] - 1, iv=rec['iv_full']['CW'] / fin['iv_full']['CW'] - 1,
                   hess=rec['hess']['lowest_nonzero'] / fin['hess']['lowest_nonzero'] - 1,
                   v=rec['base']['GW']['v'] / fin['base']['GW']['v'] - 1,
                   six=rec['L_levels']['six'] / fin['L_levels']['six'] - 1)
        ok = bool(abs(dev['Mh']) < 1e-5 and abs(dev['Mh_dK1']) < 1e-5
                  and all(abs(v) < 1e-7 for k, v in dev.items() if k not in ('Mh', 'Mh_dK1'))
                  and rec['hess']['nzero'] == 10 and rec['hess']['rankT'] == 9 and rec['N1'] and rec['N2_hess']
                  and rec['N3'] and rec['N4'] and abs(rec['Mh_dK1'] - 124.922427) < 1e-5)
        out.update(rec=rec, dev=dev, ok_record=ok, parity_stored_boundary=rec['parity'])
        log(f"C1: deviations from the stored record {dev} -> {'PASS' if ok else 'FAIL'} [{time.time() - t0:.0f} s]; "
            f"the stored boundary is NOT parity-invariant: {rec['parity']['at_Lb']['dV_max']:.3e} at Lambda_b")
        mg = margin3(R, fb, sig, log, v47=('V4',), do_scale=False)
        st = C3.load(C3.J2OUT / 'M_c1_it1.json')['V']
        dv = {k: mg['V'][k]['Mh'] - st[k]['Mh'] for k in ('V0', 'V1', 'V2', 'V3', 'V4')}
        da = mg['V']['V4']['a'] / st['V4']['a'] - 1
        okm = bool(all(abs(v) < 1e-4 for v in dv.values()) and abs(da) < 1e-7 and mg['V']['V2']['usable']
                   and mg['V']['V3']['usable'])
        out.update(margin=mg, margin_dev=dv, V4_a_dev=da, ok_margin=okm)
        log(f"C1: margin minus GL-JN2's stored M_c1_it1 (GeV) {dv}; V4's re-solved amplitude (Newton) against the "
            f"stored one (bracketing solve) {da:+.2e}; exact spectra usable {mg['V']['V2']['usable']} (spreads "
            f"{mg['V']['V2']['dl_1loop_spread']:.2e}, {mg['V']['V2']['dK1_spread']:.2e}); second doublet above the "
            f"light one {mg['second_doublet_gap']:.6f} -> {'PASS' if okm else 'FAIL'} [{time.time() - t0:.0f} s]")
    finally:
        EN.restore_setting()
    out['ok'] = bool(out.get('ok_record') and out.get('ok_margin'))
    out['sec'] = round(time.time() - t0, 1)
    C3.dump(OUT / f'C1_run{run}.json', out)
    log(f"CONTROL C1: {'PASS' if out['ok'] else 'FAIL'}")
    return out


def control_C3(R, CTX, log, run):
    """C3: the parity images of I_84, I_85, I_86, I_93 with the engine's own basis evaluator and the engine's own
    parity map on this test's own random points; the completed boundary's invariance at A and at K1; the Yukawa
    side. After Check PP's pp_lib.c1_job."""
    S = R.S; C = S.C; B = S.M.B; K = S.K; t0 = time.time()
    seed = C3.PAR_SEED + 1000
    out = dict(utc=C3.utc(), seed=seed)
    rng = np.random.default_rng(seed)
    NP = 440
    pts = rng.normal(size=(NP, C.n))
    ppts = np.array([C.parity(p) for p in pts])
    out['P2_coords'] = float(max(np.abs(C.parity(q) - p).max() for p, q in zip(pts[:20], ppts[:20])))
    V0 = np.array([B.val(p) for p in pts]); VP = np.array([B.val(p) for p in ppts])
    log(f'C3: {NP} points, {K} invariants at the points and at their parity images [{time.time() - t0:.0f} s]; P^2 = 1 '
        f'on the coordinates to {out["P2_coords"]:.1e}')
    X, *_ = np.linalg.lstsq(V0, VP, rcond=None)
    Pm = X.T
    out['closure_res'] = float(np.abs(V0 @ X - VP).max() / np.abs(VP).max())
    out['P2_basis'] = float(np.abs(Pm @ Pm - np.eye(K)).max())
    log(f"   P closes on the {K} (residual {out['closure_res']:.1e}); |Pm^2 - 1| {out['P2_basis']:.1e}")
    rel = {
        '84': ('I_84 o P = 0.5 I_125', VP[:, 84] - 0.5 * V0[:, 125], VP[:, 84]),
        '85': ('I_85 o P = I_127 - I_128', VP[:, 85] - (V0[:, 127] - V0[:, 128]), VP[:, 85]),
        '86': ('I_86 o P = I_127', VP[:, 86] - V0[:, 127], VP[:, 86]),
        '93': ('I_93 o P = I_136', VP[:, 93] - V0[:, 136], VP[:, 93]),
        '125': ('I_125 o P = 2 I_84', VP[:, 125] - 2 * V0[:, 84], VP[:, 125]),
        '127': ('I_127 o P = I_86', VP[:, 127] - V0[:, 86], VP[:, 127]),
        '128': ('I_128 o P = I_86 - I_85', VP[:, 128] - (V0[:, 86] - V0[:, 85]), VP[:, 128]),
        '136': ('I_136 o P = I_93', VP[:, 136] - V0[:, 93], VP[:, 136]),
    }
    out['relations'] = {}
    for k, (txt, dd, ref) in rel.items():
        res = float(np.abs(dd).max() / np.abs(ref).max())
        out['relations'][k] = dict(text=txt, residual=res)
        log(f'   {txt}: residual {res:.1e}')
    out['relations_ok'] = bool(all(v['residual'] < 1e-10 for v in out['relations'].values()))
    try:
        PmPP = np.load(C3.PPOUT / 'C1_Pm_run1.npz')['Pm']
        out['Pm_minus_PP'] = float(np.abs(Pm - PmPP).max())
    except Exception as e:
        out['Pm_minus_PP'] = repr(e)
    np.savez(OUT / f'C3_Pm_run{run}.npz', Pm=Pm)
    if 'par' in CTX:
        CTX['par'].pop('Pm', None)
    A = EN.point_A(R)
    d, fbK = _stored_K1()
    nrm4 = np.linalg.norm(pts, axis=1) ** 4
    out['boundary'] = {}
    for name, p, bh, a in (('A', dict(A['p']), np.array(A['bhat'], float), float(A['a'])),
                           ('K1', fbK['p'], np.array(fbK['bhat_src'], float), fbK['a'])):
        b = a * bh; bp = a * complete(bh)
        c = HE.c0_L1(R, p, b); cp = HE.c0_L1(R, p, bp); cn = HE.c0_L1(R, p, None)
        ent = dict(b_nonzero=nonzero(b), b_completed_nonzero=nonzero(bp),
                   changed_at=[int(k) for k in np.where(c != cp)[0]], neutral=par_res(R, CTX, cn),
                   stored=par_res(R, CTX, c), completed=par_res(R, CTX, cp),
                   completed_440pts_unit_sphere=float(np.abs((VP @ cp - V0 @ cp) / nrm4).max()),
                   stored_440pts_unit_sphere=float(np.abs((VP @ c - V0 @ c) / nrm4).max()))
        ent['ok'] = bool(ent['completed']['dV_max'] < 1e-12 and ent['completed_440pts_unit_sphere'] < 1e-12
                         and ent['completed']['dc_max'] < 1e-12 and ent['changed_at'] == list(PART))
        out['boundary'][name] = ent
        log(f"   {name}: b {ent['b_nonzero']} -> b' {ent['b_completed_nonzero']}; entries changed {ent['changed_at']}; "
            f"max |V(P phi) - V(phi)| on the unit sphere: neutral part {ent['neutral']['dV_max']:.2e}, stored "
            f"{ent['stored']['dV_max']:.3e} ({ent['stored_440pts_unit_sphere']:.3e} on the 440 points), completed "
            f"{ent['completed']['dV_max']:.2e} ({ent['completed_440pts_unit_sphere']:.2e}); |c Pm - c|: stored "
            f"{ent['stored']['dc_max']:.3e}, completed {ent['completed']['dc_max']:.2e} -> "
            f"{'PASS' if ent['ok'] else 'FAIL'}")
    Xs = np.zeros((16, 16)); Xs[:8, 8:] = np.eye(8); Xs[8:, :8] = np.eye(8)
    yk = {}
    for nm, fn in S.M.ys.items():
        w = 0.0; sc_ = 0.0
        for p, q in zip(pts[:12], ppts[:12]):
            M0 = fn(p); M1 = fn(q)
            w = max(w, float(np.abs(M1 - Xs @ M0.conj() @ Xs).max())); sc_ = max(sc_, float(np.abs(M0).max()))
        yk[nm] = w / sc_
    out['yukawa_covariance'] = yk
    out['ok'] = bool(out['relations_ok'] and all(v['ok'] for v in out['boundary'].values())
                     and max(yk.values()) < 1e-12 and out['closure_res'] < 1e-10)
    out['sec'] = round(time.time() - t0, 1)
    log(f"C3: relations {out['relations_ok']}; completed boundaries invariant "
        f"{[v['ok'] for v in out['boundary'].values()]}; Yukawa side {yk}; |Pm - Check PP's Pm| "
        f"{out['Pm_minus_PP']} -> CONTROL C3: {'PASS' if out['ok'] else 'FAIL'} [{out['sec']} s]")
    C3.dump(OUT / f'C3_run{run}.json', out)
    return out


def control_C2C4(R, CTX, log, run):
    """C2: Check PP's re-solved K1 record reproduced (the completed boundary at K1's stored iteration-1 Majorana
    couplings; solve3 from the stored (a, y, s); record3). C4: solve3 returns the stored (a, y, s) on the stored
    boundary from a displaced start, and the root of C2 from two other starts on the completed one."""
    C3.check_sources(C3.ENGINE_SOURCES)
    d, fbs = _stored_K1(); A = EN.point_A(R); sig = A['sig']
    pp = C3.load(C3.PPOUT / 'S2_K1_run1.json')
    out = dict(utc=C3.utc()); t0 = time.time()
    EN.restore_setting(); EN.set_majorana(d['f_in'])
    try:
        fb = dict(fbs); fb['completed'] = True
        log('C2: solve3 on the completed boundary from the stored (a, y, s)')
        sol = solve3(R, fb['p'], bvec(fb), sig, (fb['a'], fb['y'], fb['s']), log=log, alt=False)
        out['C2_solve'] = {k: v for k, v in sol.items() if k != 'c0'}
        assert 'fail' not in sol, sol
        fb.update(a=sol['a'], y=sol['y'], s=sol['s'])
        rec = record3(R, CTX, fb, sig, log=log)
        log('C2: ' + brief(rec, fb))
        pf = pp['final']; ps = pp['solve']
        dev = dict(a=sol['a'] / ps['a'] - 1, y=sol['y'] / ps['y'] - 1, s=sol['s'] / ps['s'] - 1,
                   Mh=rec['Mh'] - pf['Mh'], Mh_dK1=rec['Mh_dK1'] - pf['Mh_dK1'],
                   k=rec['MWR_over_mR'] / pf['MWR_over_mR'] - 1, iv=rec['iv_full']['CW'] / pf['iv_full']['CW'] - 1,
                   hess=rec['hess']['lowest_nonzero'] / pf['hess']['lowest_nonzero'] - 1)
        bq = dict(a=sol['a'] - 0.6038048133, Mh=rec['Mh'] - 117.355640, Mh_dK1=rec['Mh_dK1'] - 115.650206,
                  k=rec['MWR_over_mR'] - 1.1417500433)
        ok2 = bool(abs(dev['Mh']) < 1e-5 and abs(dev['Mh_dK1']) < 1e-5
                   and all(abs(v) < 1e-7 for k, v in dev.items() if k not in ('Mh', 'Mh_dK1'))
                   and abs(bq['a']) < 1e-9 and abs(bq['Mh']) < 1e-5 and abs(bq['Mh_dK1']) < 1e-5 and abs(bq['k']) < 1e-9
                   and rec['N3_selfcons'] and rec['parity_ok'] and rec['N1'] and rec['N2_hess'] and not rec['N3'])
        out.update(C2_rec=rec, C2_dev_vs_PP=dev, C2_dev_vs_brief=bq, C2_ok=ok2)
        log(f"C2: deviations from Check PP's stored record {dev}; from the brief's numbers {bq}; the engine's closure "
            f"flag S3 {rec['N3_selfcons']}, fixed point after {sol['fp_iters']} iterations; parity control "
            f"{rec['parity_ok']} -> CONTROL C2: {'PASS' if ok2 else 'FAIL'} [{time.time() - t0:.0f} s]")
        root = (sol['a'], sol['y'], sol['s'])
        log('C4a: solve3 on the STORED boundary from (0.8 a, y + 0.03, 1.2 s)')
        s4 = solve3(R, fbs['p'], bvec(fbs), sig, (0.8 * fbs['a'], fbs['y'] + 0.03, 1.2 * fbs['s']), log=log, alt=False)
        out['C4a'] = {k: v for k, v in s4.items() if k != 'c0'}
        d4 = [s4['a'] / fbs['a'] - 1, s4['y'] / fbs['y'] - 1, s4['s'] / fbs['s'] - 1] if 'fail' not in s4 else None
        ok4a = bool(d4 is not None and max(abs(x) for x in d4) < 1e-8)
        out.update(C4a_dev=d4, C4a_ok=ok4a)
        log(f"C4a: relative deviation from the stored (a, y, s) {d4} -> {'PASS' if ok4a else 'FAIL'}")
        out['C4b'] = []
        for xs in (0.45, 1.5):
            log(f'C4b: solve3 on the completed boundary from ({xs} a_stored, stored y, stored s)')
            s5 = solve3(R, fb['p'], bvec(fb), sig, (xs * fbs['a'], fbs['y'], fbs['s']), log=log, alt=False)
            e = {k: v for k, v in s5.items() if k != 'c0'}
            e['dev'] = [s5['a'] / root[0] - 1, s5['y'] / root[1] - 1, s5['s'] / root[2] - 1] if 'fail' not in s5 else None
            e['start_factor'] = xs
            out['C4b'].append(e)
            log(f"   -> relative deviation from C2's root {e['dev']}")
        ok4b = bool(all(e['dev'] is not None and max(abs(x) for x in e['dev']) < 1e-8 for e in out['C4b']))
        out['C4b_ok'] = ok4b
        log(f"CONTROL C4: {'PASS' if (ok4a and ok4b) else 'FAIL'} [{time.time() - t0:.0f} s]")
    finally:
        EN.restore_setting()
    out['ok'] = bool(out.get('C2_ok') and out.get('C4a_ok') and out.get('C4b_ok'))
    out['sec'] = round(time.time() - t0, 1)
    C3.dump(OUT / f'C2C4_run{run}.json', out)
    return out


def control_C6(R, CTX, log, run):
    """C6 (plumbing; not a result): the chain driver on the STORED boundary for K1 at iteration 0 must reproduce
    GL-JN2's S2_c1_it0 final record (there the bracketing solve, here Newton); then one S2b trial on that boundary
    with a shifted target (the trial's code path), and the ORDER driver on four starts."""
    C3.check_sources(C3.ENGINE_SOURCES)
    t0 = time.time(); out = dict(utc=C3.utc())
    o = s2(R, CTX, log, run, 1, 0, dry=True)
    st = C3.load(C3.J2OUT / 'S2_c1_it0.json'); sf = st['final']; fin = o['final']
    dev = dict(a=o['final_boundary']['a'] / st['final_boundary']['a'] - 1, Mh=fin['Mh'] - sf['Mh'],
               Mh_dK1=fin['Mh_dK1'] - sf['Mh_dK1'], k=fin['MWR_over_mR'] / sf['MWR_over_mR'] - 1,
               iv=fin['iv_full']['CW'] / sf['iv_full']['CW'] - 1)
    ok = bool(abs(dev['a']) < 1e-7 and abs(dev['Mh']) < 1e-4 and abs(dev['Mh_dK1']) < 1e-4 and abs(dev['k']) < 1e-7
              and abs(dev['iv']) < 1e-6 and o['retuned'] == ['a'] and 'S2b' not in o
              and fin['N1'] and fin['N2_hess'] and fin['N3'] and fin['N4'])
    out.update(chain_dev=dev, chain_ok=ok)
    log(f"C6: the chain on the stored boundary against GL-JN2's S2_c1_it0: {dev} -> {'PASS' if ok else 'FAIL'}")
    A = EN.point_A(R); sig = A['sig']
    EN.restore_setting(); EN.set_majorana(o['f_in'])
    try:
        fb = _base_of(o['final_boundary'])
        first = dict(sAF=float(fb['p']['sAF']), a=fb['a'], y=fb['y'], s=fb['s'], Mh_dK1=fin['Mh_dK1'],
                     S3=fin['N3_selfcons'], base=True)
        budget = dict(n=1, t_end=time.time() + 900)
        pt, trials = retune_sAF(R, fb, sig, log, budget, first=first, target=fin['Mh_dK1'] + 2.0)
        t = trials[0] if trials else {}
        okb = bool(len(trials) == 1 and 'fail' not in t and t.get('S3') and t.get('Mh_dK1') is not None
                   and t['Mh_dK1'] > fin['Mh_dK1'] and abs(t['sAF'] - (1.0 - 2.0 / 400.0)) < 1e-12)
        out.update(s2b_trial=_pub(t), s2b_ok=okb,
                   s2b_slope=None if not okb else (t['Mh_dK1'] - fin['Mh_dK1']) / (t['sAF'] - 1.0))
        log(f"C6: one S2b trial on the stored boundary (target +2 GeV): {_pub(t)}; slope {out['s2b_slope']} GeV per "
            f"unit of sAF -> {'PASS' if okb else 'FAIL'}")
    finally:
        EN.restore_setting()
    oo = order_job(R, CTX, log, run, 1, 0, 0, 1, dry=True, only=(0, 20, 44, 59, 70, 85))
    oko = bool(oo is not None and len(oo['rows']) == 6 and oo['hess']['ok'] and min(x['value'] for x in oo['rows']) > -1e-9)
    out.update(order_rows=[(x['name'], x['value'], x['isD5'], x['side']) for x in oo['rows']], order_ok=oko)
    log(f"C6: the ORDER driver on six starts at the stored boundary: {out['order_rows']} -> "
        f"{'PASS' if oko else 'FAIL'}")
    out['ok'] = bool(ok and okb and oko)
    out['sec'] = round(time.time() - t0, 1)
    C3.dump(OUT / f'C6_run{run}.json', out)
    log(f"CONTROL C6: {'PASS' if out['ok'] else 'FAIL'} [{out['sec']} s]")
    return out
