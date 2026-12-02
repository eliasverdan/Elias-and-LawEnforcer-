"""Test GL-JN4, engine side (machinery; rules and labels are in ../working/GLJN4_PROTOCOL.txt).

A copy of GL-JN3's gljn3_eng.py (N/gl_joint_nt3_2026-11-11/gljn3/, sha256 d3defbdc...f84e; its lines 1-922, the
controls left out) with these changes: the completion carries a sign (complete, bvec) and a factor t84 on the b84
component; the parity control uses the engine's map, the GL-JN3 referee's own map and, for the opposite sign, the
referee's P_(pi/2); the fallback stage is S2c (the factor t84, sAF untouched) in place of S2b (sAF); iteration 0
takes its direction from the rule's output (gljn4_rule.py); ORDER has twelve more starts (both triplets non-zero and
unequal) and this test's seeds; every output carries the code hashes; the sAF interval job is gone (its successor is
gljn4_extra.fine84_job).

Read-only imports (never edited; sha256 in gljn4_common.SOURCES): GL-JN2's gljn2_eng (record2, hess_check, summary,
sm_side, other_convention) and through it GL-JN's gljn_eng (record, set_majorana, restore_setting, point_A, dk1),
GL-JN's referee library ref_lib (own_matching, own_AB, run_below, mh_of), the GL-JN3 referee's rf3_lib
(own_parity_matrix, pq_matrix) and GL-HE's engine. No decisive driver of an earlier test is called.

What is here:
- complete / bvec: the boundary direction with the parity partners at tied coefficients (sign +1) or opposite ones;
- parity_data, par_res, run_parity: the parity control (V o P = V) at Lambda_b, m_R and the GW scale;
- newton3, solve3: the third-family fit solved by Newton on (a, y, s), confirmed by the engine's own fixed point;
- record3: GL-JN2's record with the parity control, the mirror image's Hessian and the second doublet's level;
- retune_t84, core3, s2: the chain S2a / S2c (GL-JN's search rule on the factor t84, with solve3);
- order_job: ORDER from 103 starts; margin3, margin_job: the Higgs mass in V0-V7 and the scale rows."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
import gljn4_common as C4
import gljn2_eng as E2                    # GL-JN2 (read-only): record2, hess_check, summary, sm_side, ...
import rf3_lib as F3                      # the GL-JN3 referee's library (read-only): own parity map, PQ rotation

EN = E2.EN; HE = E2.HE; gr = E2.gr; G = E2.G; RF = E2.RF; L = E2.L
MR = HE.MR
NN = HE.NN
SRC = C4.SRC
PART = C4.PART
PINS = ('gljn4/gljn4_eng.py', 'gljn4/gljn4_rule.py', 'gljn4/gljn4_server.py')
OUT = C4.OUT
# the tied vectors: u_j = e_j + sum_k TIED[j][k] e_k (brief s.3; the relations are verified in control C4)
TIED = {84: {125: 0.5}, 85: {127: 1.0, 128: -1.0}, 86: {127: 1.0}, 93: {136: 1.0}}


# ------------------------------------------------------------------------------------------- the completed boundary
def u_vec(j, sign=1.0, tied=True):
    """the 108-vector u_j = e_j + sign * (its partner terms); tied=False: e_j alone."""
    b = np.zeros(HE.KTOT - NN); b[j - NN] = 1.0
    if tied:
        for k, w in TIED[j].items():
            b[k - NN] += sign * w
    return b


def complete(bhat, sign=1.0):
    """b_hat' : the parity partners with the tied coefficients (brief s.3; verified in control C4):
    b125 = 0.5 b84, b127 = b85 + b86, b128 = -b85, b136 = b93, all four times sign (+1 the tied-sign real
    completion, -1 the opposite-sign one). b_hat has length 108 (basis indices 83..190). Equal to
    sum_j b_j u_vec(j, sign)."""
    b = np.array(bhat, float).copy()
    i = lambda k: k - NN
    nz = sorted(int(k) + NN for k in np.where(b != 0)[0])
    assert set(nz) <= set(SRC), 'unexpected non-zero entries: %s' % nz
    b[i(125)] = sign * 0.5 * b[i(84)]
    b[i(127)] = sign * (b[i(85)] + b[i(86)])
    b[i(128)] = -sign * b[i(85)]
    b[i(136)] = sign * b[i(93)]
    return b


def nonzero(b):
    return {str(int(k) + NN): float(b[k]) for k in np.where(np.asarray(b) != 0)[0]}


def bvec(fb):
    """the direction that multiplies the amplitude: the four source entries (the b84 one times fb['t84'], default 1),
    completed with the sign fb['sign'] (default +1) unless fb['completed'] is False (the stored, parity-breaking
    boundary: controls only)."""
    b = np.array(fb['bhat_src'], float)
    b[84 - NN] *= float(fb.get('t84', 1.0))
    return complete(b, float(fb.get('sign', 1.0))) if fb.get('completed', True) else b


def c0_of(R, fb, a=None, p=None):
    return HE.c0_L1(R, fb['p'] if p is None else p, (fb['a'] if a is None else a) * bvec(fb))


# ------------------------------------------------------------------------------------------- the parity control
def parity_data(R, CTX, npts=60):
    """unit-sphere field points (seed C4.PAR_SEED) and the 191 basis invariants (the engine's own Basis.val) at the
    points and at their images under three maps: the engine's own parity (Content.parity; VP), the GL-JN3 referee's
    own parity matrix written from the definition (rf3_lib.own_parity_matrix; VO), and the referee's P_(pi/2) =
    parity after a PQ rotation by pi/2 (VH; the parity of the opposite-sign completion). Cached per worker."""
    if 'par' not in CTX:
        S = R.S; C = S.C; B = S.M.B
        rng = np.random.default_rng(C4.PAR_SEED)
        pts = rng.normal(size=(npts, C.n)); pts /= np.linalg.norm(pts, axis=1, keepdims=True)
        ppts = np.array([C.parity(p) for p in pts])
        Pown = F3.own_parity_matrix(C); U = F3.pq_matrix(C, math.pi / 2)
        val = lambda X: np.array([B.val(p) for p in X])
        CTX['par'] = dict(pts=pts, ppts=ppts, V0=val(pts), VP=val(ppts), VO=val(pts @ Pown.T),
                          VH=val(pts @ (Pown @ U).T), map_diff=float(np.abs(ppts - pts @ Pown.T).max()))
    return CTX['par']


def par_res(R, CTX, c, sign=1.0):
    """max |V(T phi) - V(phi)| over the unit-sphere points for the quartic c.I, for T = the engine's parity (dV_P),
    the referee's own parity matrix (dV_Pown) and P_(pi/2) (dV_Phalf), with max |V| there. dV_max is the one the
    control uses: the larger of the first two for sign +1, the third for sign -1."""
    pd = parity_data(R, CTX); c = np.asarray(c, float)
    v0 = pd['V0'] @ c
    out = dict(dV_P=float(np.abs(pd['VP'] @ c - v0).max()), dV_Pown=float(np.abs(pd['VO'] @ c - v0).max()),
               dV_Phalf=float(np.abs(pd['VH'] @ c - v0).max()), V_max=float(np.abs(v0).max()), n_pts=int(len(v0)),
               map_diff=pd['map_diff'])
    out['dV_max'] = out['dV_Phalf'] if sign < 0 else max(out['dV_P'], out['dV_Pown'])
    return out


def run_parity(R, CTX, c0, r, log=None, tag='', sign=1.0):
    """the parity control of one record: the boundary quartic at Lambda_b, and after the engine's own running at m_R
    and at the GW scale; g_L - g_R on the run. sign -1: the control is under P_(pi/2)."""
    st = HE.ST
    out = dict(sign=float(sign), at_Lb=par_res(R, CTX, c0, sign), at_mR=par_res(R, CTX, r['c_m'], sign))
    if 'gw' in r:
        out['at_mu_e'] = par_res(R, CTX, r['gw']['c_e'], sign)
    ts = np.linspace(math.log(st.mend), math.log(HE.LB), 9)
    gs = [R.hs.unpack(r['su'].sol(t))[0] for t in ts]
    out['gL_minus_gR_max'] = float(max(abs(g['L'] - g['R']) for g in gs))
    out['ok'] = bool(out['at_Lb']['dV_max'] <= C4.PAR_TOL)
    if log:
        q = out['at_Lb']
        log(f"   parity {tag} (sign {sign:+.0f}): max |V(T phi) - V(phi)| on the unit sphere at Lambda_b: engine P "
            f"{q['dV_P']:.3e}, own P {q['dV_Pown']:.3e}, P_(pi/2) {q['dV_Phalf']:.3e} (max |V| {q['V_max']:.3e}); the "
            f"control's map at m_R {out['at_mR']['dV_max']:.3e}, at mu_e {out.get('at_mu_e', {}).get('dV_max')}; max "
            f"|g_L - g_R| {out['gL_minus_gR_max']:.2e} -> {'ok' if out['ok'] else 'NOT INVARIANT'}")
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
def low_energy(r, sig):
    """the low-energy read-out of one engine evaluation: E(m_R) entry by entry (GL-HE's convention, vec E row-major),
    the eight charged coefficients at m_R, and the light state (tan beta, the second doublet's level, |E|)."""
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
    cm = np.asarray(r['c_m'], float)
    return dict(E=np.real(np.asarray(r['E'])).tolist(), E_imag=float(np.abs(np.imag(np.asarray(r['E']))).max()),
                c_mR={str(k): float(cm[k]) for k in SRC + PART}, tb=float(lf['tb']), gap=float(lf['gap']),
                Enorm=float(lf['Enorm']), lam_h=float(lf['lam_h']), u=[float(x) for x in lf['u']],
                d=[float(x) for x in lf['d']], y_fit=float(lf['y']), s_fit=float(lf['s']), RG=float(lf['RG']))


def record3(R, CTX, fb, sig, log=None):
    """GL-JN2's record (gljn2_eng.record2: GL-JN's record without its multistart, the Hessian check, N3 on the window
    122.2-128.2) at the boundary fb, plus: the parity control, the Hessian at the mirror image of D5, the second
    doublet's level."""
    c0 = c0_of(R, fb)
    rec = E2.record2(R, c0, sig, fb['y'], fb['s'], log=log)
    rec['boundary'] = dict(p=dict(fb['p']), a=fb['a'], completed=bool(fb.get('completed', True)),
                           sign=float(fb.get('sign', 1.0)), t84=float(fb.get('t84', 1.0)),
                           b_nonzero=nonzero(fb['a'] * bvec(fb)))
    if not rec.get('adm'):
        rec['parity_ok'] = False
        return rec
    r = HE.evaluate(R, c0, fb['y'], fb['s'], want_gw=True)
    rec['parity'] = run_parity(R, CTX, c0, r, log, 'of this record', sign=float(fb.get('sign', 1.0)))
    rec['parity_ok'] = bool(rec['parity']['ok'])
    rec['lowE'] = low_energy(r, sig)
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
    pre = '' if fb is None else (f"sAF {fb['p']['sAF']:.6f} t84 {float(fb.get('t84', 1.0)):.8f} sign "
                                 f"{float(fb.get('sign', 1.0)):+.0f} a {fb['a']:.10f} ")
    return (pre + f"y {rec['y']:.10f} s {rec['s']:.10f} tb {yk['tb']:.6f} | {rec['conv']} k {rec['MWR_over_mR']:.10f} v "
            f"{gw['v']:.8e} M_WR {gw['MWR']:.8e} B {gw['B']:.7e} | RG {yk['RG']:+.2e} fit "
            f"{abs(yk['dy']) + abs(yk['ds']):.1e} S3 {rec['N3_selfcons']} | M_h {rec.get('Mh')} with dK1 "
            f"{rec.get('Mh_dK1')} long-lived {d.get('long_lived')} margin {stb.get('margin_min')} | (iv) "
            f"{iv.get('CW')} | Delta_L M/M_WR {lv.get('six_M_over_MWR')} | type II c {(t2.get('c_eng') or [None])[0]} "
            f"| Hessian zero modes {h.get('nzero')} (rank {h.get('rankT')} + 1) negative {h.get('n_neg')} lowest "
            f"non-zero {h.get('lowest_nonzero')} | Lam_h min {b.get('Lh_min')} | M_i {mj.get('M')} f(mu_e) "
            f"{mj.get('f_mu_e')} | parity {rec.get('parity_ok')} | N1 {rec.get('N1')} N2_hess {rec.get('N2_hess')} N3 "
            f"{rec.get('N3')} N4 {rec.get('N4')}")


# ------------------------------------------------------------------------------------------- S2c (GL-JN's search rule)
def t84_trial(R, fb, sig, x, start, log=None, tag=''):
    """one trial of S2c: the b84 component of fb's source direction times x (its partner b125 follows through the
    completion), (a, y, s) re-solved (solve3) from start, then GL-JN's quick record (the matching with dK1; no ORDER,
    no (iv), no type II). sAF and every other number are untouched. Returns the trial dict (with '_sol') or a dict
    with 'fail'."""
    fbt = dict(fb); fbt['t84'] = float(x)
    t0 = time.time()
    sol = solve3(R, fb['p'], bvec(fbt), sig, (start['a'], start['y'], start['s']))
    if 'fail' in sol:
        if log:
            log(f'    {tag}t84 {x:.6f}: no solution of the fit ({sol["fail"]})')
        return dict(t84=float(x), fail=str(sol['fail']))
    q = EN.record(R, sol['c0'], sig, sol['y'], sol['s'], do_order=False, do_iv=False, do_t2=False)
    yk = q.get('yuk') or {}
    t = dict(t84=float(x), a=sol['a'], y=sol['y'], s=sol['s'], Mh=q.get('Mh'), Mh_dK1=q.get('Mh_dK1'),
             N1=q.get('N1'), S3=q.get('N3_selfcons'), long_lived=q.get('N3_longlived'), k=q.get('MWR_over_mR'),
             tb=yk.get('tb'), RG=yk.get('RG'), fp_iters=sol['fp_iters'], newton_steps=sol['newton_steps'],
             start_index=sol['start_index'], sec=round(time.time() - t0, 1))
    t['_sol'] = sol
    if log:
        log(f"    {tag}t84 {x:.6f}: a {t['a']:.8f} y {t['y']:.8f} s {t['s']:.8f} k {t['k']} M_h {t['Mh']} with dK1 "
            f"{t['Mh_dK1']} N1 {t['N1']} S3 {t['S3']} long-lived {t['long_lived']} [{t['sec']:.0f} s]")
    return t


def _pub(t):
    return {k: v for k, v in t.items() if not k.startswith('_')}


def retune_t84(R, fb, sig, log, budget, first=None, target=None, tol=None):
    """S2c: the factor t84 on the b84 component alone (partner tied) moved until |M_h (with dK1) - 125| <= 1 GeV with
    the third-family fit closed; a and (y, s) re-solved at every trial; sAF untouched. GL-JN's gljn_s2.retune_sAF
    step for step with t84 in place of sAF (as GL-JN3's retune_sAF): secant from the base value with the first-step
    slope C4.T84_SLOPE (GeV per unit of t84), at most four secant trials; then the grid C4.T84_GRID with bisection on
    a sign change (at most eight steps); t84 kept in C4.T84_BOUNDS. first = the base point if it is already solved.
    Returns (trial or None, list of trials)."""
    target = C4.MH_TARGET if target is None else target
    tol = C4.MH_TOL if tol is None else tol
    lo_b, hi_b = C4.T84_BOUNDS
    trials = []

    def trial(x, start):
        if budget['n'] <= 0 or time.time() > budget['t_end']:
            return None
        budget['n'] -= 1
        t = t84_trial(R, fb, sig, x, start, log)
        trials.append(t)
        return None if 'fail' in t else t

    def good(t):
        return bool(t is not None and t['Mh_dK1'] is not None and abs(t['Mh_dK1'] - target) <= tol and t['S3'])

    def usable(t):
        return t is not None and t.get('Mh_dK1') is not None

    start = dict(a=fb['a'], y=fb['y'], s=fb['s'])
    x0 = float(fb.get('t84', 1.0))
    t0 = first if first is not None else trial(x0, start)
    pts = [t0] if usable(t0) else []
    if good(t0):
        return t0, trials
    if pts:                                               # secant
        x1 = min(max(x0 + (target - pts[0]['Mh_dK1']) / C4.T84_SLOPE, lo_b), hi_b)
        for _ in range(4):
            if abs(x1 - pts[-1]['t84']) < 1e-9:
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
            x1 = b_['t84'] + (target - b_['Mh_dK1']) * (b_['t84'] - a_['t84']) / (b_['Mh_dK1'] - a_['Mh_dK1'])
            x1 = min(max(x1, lo_b), hi_b)
    for x in C4.T84_GRID:                                 # grid outwards, bisection on a sign change
        if any(abs(x - q['t84']) < 1e-9 for q in trials) or any(abs(x - q['t84']) < 1e-9 for q in pts):
            continue
        near = min(pts, key=lambda q: abs(q['t84'] - x)) if pts else None
        st = start if near is None else dict(a=near['a'], y=near['y'], s=near['s'])
        t = trial(x, st)
        if not usable(t):
            continue
        pts.append(t)
        if good(t):
            return t, trials
        srt = sorted(pts, key=lambda q: q['t84'])
        for u, w in zip(srt[:-1], srt[1:]):
            if (u['Mh_dK1'] - target) * (w['Mh_dK1'] - target) < 0:
                lo, hi = u, w
                for _ in range(8):
                    xm = lo['t84'] + (target - lo['Mh_dK1']) * (hi['t84'] - lo['t84']) / (hi['Mh_dK1'] - lo['Mh_dK1'])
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
    return dict(p=dict(fb['p']), bhat_src=np.asarray(fb['bhat_src'], float).tolist(), t84=float(fb.get('t84', 1.0)),
                sign=float(fb.get('sign', 1.0)), bhat=bvec(fb).tolist(), completed=bool(fb.get('completed', True)),
                a=fb['a'], y=fb['y'], s=fb['s'], retuned=list(retuned), Lb=float(HE.LB),
                direction=fb.get('direction'), b_nonzero=nonzero(fb['a'] * bvec(fb)))


def core3(R, CTX, base, sig, log, out, s2c_target=None, s2c_budget=None):
    """The chain for one base boundary at the current Majorana setting (protocol s.3.5):
    S2a strict (the closure test at the untouched base point; the record only if it closes), S2a solved (solve3, then
    the record), S2c (the factor t84 on the b84 component with its partner tied; sAF untouched). Fills out (strict,
    solve, solved, S2c, final, retuned, final_boundary, flags)."""
    fb = dict(base); retuned = list(base['retuned'])
    cl = closes(R, fb, sig)
    out['strict'] = cl
    log(f"S2a strict: the untouched base point (sAF {fb['p']['sAF']:.6f}, t84 {float(fb.get('t84', 1.0)):.8f}, a "
        f"{fb['a']:.10f}): closure test {cl}")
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
    out['solved_boundary'] = _fb_out(fb, retuned)
    log('  ' + brief(final, fb))
    if final.get('N1') and final.get('N2_hess') and not final.get('N3'):
        budget = dict(n=C4.BUDGET_TRIALS, t_end=time.time() + C4.BUDGET_SEC) if s2c_budget is None else s2c_budget
        log('S2c: N1 and the Hessian check hold, N3 fails -> the factor t84 on the b84 component (partner tied); sAF '
            'and every other number untouched')
        got = None
        first = dict(t84=float(fb.get('t84', 1.0)), a=fb['a'], y=fb['y'], s=fb['s'], Mh=final.get('Mh'),
                     Mh_dK1=final.get('Mh_dK1'), N1=final.get('N1'), S3=final.get('N3_selfcons'),
                     long_lived=final.get('N3_longlived'), k=final.get('MWR_over_mR'), base=True)
        pt, trials = retune_t84(R, fb, sig, log, budget, first=first, target=s2c_target)
        out['S2c'] = dict(base_point=first, trials=[_pub(t) for t in trials])
        if pt is not None and not pt.get('base'):
            fb1 = dict(fb); fb1['t84'] = float(pt['t84'])
            fb1.update(a=pt['_sol']['a'], y=pt['_sol']['y'], s=pt['_sol']['s'])
            rec = record3(R, CTX, fb1, sig, log=log)
            log('  t84 point: ' + brief(rec, fb1))
            out['S2c']['record'] = rec
            if rec['N1'] and rec['N2_hess'] and rec['N3']:
                got = (rec, fb1)
        out['S2c']['budget_left'] = dict(n=budget['n'], sec=budget['t_end'] - time.time())
        out['S2c']['exhausted'] = bool(budget['n'] <= 0 or time.time() > budget['t_end'])
        out['S2c']['success'] = got is not None
        if got is not None:
            final = got[0]; fb = got[1]
            for x in ('a', 't84'):
                if x not in retuned:
                    retuned.append(x)
    out['final'] = final
    out['retuned'] = retuned
    out['final_boundary'] = _fb_out(fb, retuned)
    out['flags'] = {k: final.get(k) for k in ('N1', 'N2_hess', 'N3', 'N4', 'parity_ok')}
    return out


def _base_of(pb):
    return dict(p=dict(pb['p']), bhat_src=[float(x) for x in pb['bhat_src']], t84=float(pb.get('t84', 1.0)),
                sign=float(pb.get('sign', 1.0)), a=float(pb['a']), y=float(pb['y']), s=float(pb['s']),
                retuned=list(pb['retuned']), completed=bool(pb.get('completed', True)), direction=pb.get('direction'))


def rule_direction(sign=1.0):
    """the direction of iteration 0, from the stored output of the rule (gljn4_rule.rule_job): the four source
    coefficients b' as a 108-vector, or point A's stored direction if the rule failed (protocol s.3.3)."""
    f = OUT / ('RULE_tied.json' if sign > 0 else 'RULE_opp.json')
    d = C4.load(f)
    info = dict(file=f.name, sha256=C4.sha256_file(f), ok=bool(d['ok']), frozen_prefix_sha256=d['frozen_prefix_sha256'])
    if d['ok']:
        return [float(x) for x in d['b_src']], 'rule', info
    A = C4.load(C4.GLMF / 'glhe' / 'out' / 'A.json')
    return [float(x) for x in A['b_R6']], 'A (the rule failed)', info


def s2(R, CTX, log, run, cand, it, dry_base=None, dry_f=None, dry_tag=None, dry_kw=None):
    """decisive: the chain for candidate cand at iteration it on the tied-sign real completion, the direction of
    iteration 0 from the rule's stored output. Output out/S2_c<cand>_it<it>.json.
    dry_base (controls only, before the freeze): the same chain at the given base boundary with the Majorana
    couplings dry_f; output out/dry_S2_<dry_tag>_run<run>.json."""
    dry = dry_base is not None
    h = 'DRY-NOT-A-RESULT' if dry else C4.assert_frozen(PINS, C4.ENGINE_SOURCES)
    name = (f'dry_S2_{dry_tag}_run{run}') if dry else f'S2_c{cand}_it{it}'
    if (OUT / f'{name}.json').exists():
        log(f'{name}.json exists: nothing to do'); return None
    c = C4.candidates()[cand]
    A = EN.point_A(R); sig = A['sig']
    out = dict(cand=cand, it=it, utc=C4.utc(), frozen_prefix_sha256=h, dry=dry, code=C4.code_hashes(),
               fit=dict(M=c['M'], ang=c['ang'], BR=c['BR'], role=c['role'], origin=c['origin'], vt=c['vt']))
    if dry:
        f_in = [float(x) for x in dry_f]
        base = _base_of(dry_base)
    elif it == 0:
        f_in = [float(x) for x in c['f']]
        bsrc, direction, info = rule_direction(+1.0)
        assert info['frozen_prefix_sha256'] == h, 'the rule output belongs to another freeze'
        out['rule'] = info
        base = dict(p=dict(A['p']), bhat_src=bsrc, t84=1.0, sign=1.0, a=float(A['a']), y=float(A['y']),
                    s=float(A['s']), retuned=[], completed=True, direction=direction)
    else:
        s3p = C4.load(OUT / f'S3_c{cand}_it{it - 1}.json')
        f_in = [float(x) for x in s3p['f_need']]
        base = _base_of(C4.load(OUT / f'S2_c{cand}_it{it - 1}.json')['final_boundary'])
    EN.restore_setting()
    EN.set_majorana(f_in)
    log(f'{name}: candidate {cand} ({c["role"]}), M {c["M"]}; Majorana couplings at m_R set to {f_in}; direction '
        f'{base.get("direction")}; base sAF {base["p"]["sAF"]}, t84 {base["t84"]}, sign {base["sign"]:+.0f}; re-tuned so '
        f'far {base["retuned"]}; completed boundary {base["completed"]}; Lambda_b {HE.LB:.6e}; code {out["code"]}')
    out['f_in'] = f_in
    t0 = time.time()
    try:
        core3(R, CTX, base, sig, log, out, **(dry_kw or {}))
        log(f'{name} FINAL (re-tuned {out["retuned"]}): ' + brief(out['final'], out['final_boundary']))
    finally:
        EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    C4.dump(OUT / f'{name}.json', out)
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
    rng = np.random.default_rng(C4.ORDER_SEED)
    for j in range(C4.ORDER_NRAND):
        starts.append((f'random{j}', 'flat', rng.normal(size=C.n), 1e-14))
    assert len(starts) == 44, len(starts)
    rng = np.random.default_rng(C4.KICK_SEED)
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
    rng = np.random.default_rng(C4.MIX_SEED)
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
    # new in GL-JN4 (the GL-JN3 referee's Q5): both triplets non-zero and UNEQUAL, no doublet (twelve starts)
    for wR, wL in ((1.0, 0.3), (1.0, 0.7), (0.3, 1.0), (0.7, 1.0)):
        starts.append((f'{wR} D5_R+{wL} D5_L', 'uneq', wR * n + wL * nL, 1e-14))
    for wL in (0.3, 0.7):
        starts.append((f'D5_R+{wL} D5_L(colour 0, weak 1)', 'uneq', n + wL * nL2, 1e-14))
    rng = np.random.default_rng(C4.UNEQ_SEED)
    for j, (wR, wL) in enumerate(((1.0, 0.3), (1.0, 0.6), (1.0, 0.8), (0.3, 1.0), (0.6, 1.0), (0.8, 1.0))):
        x = np.zeros(C.n)
        for idx, w in ((blk['R'], wR), (blk['L'], wL)):
            k = rng.normal(size=len(idx)); x[idx] = w * k / np.linalg.norm(k)
        starts.append((f'{wR} random R + {wL} random L {j}', 'uneq', x, 1e-14))
    assert len(starts) == C4.N_STARTS, len(starts)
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


def order_job(R, CTX, log, run, cand, it, part, nparts, dry_src=None, only=None, do_scan=None):
    """decisive: ORDER at the final boundary of out/S2_c<cand>_it<it>.json: every start with index % nparts == part.
    One line per start in out/O_c<cand>_it<it>_part<part>of<nparts>_run<run>.jsonl as it finishes; rows of earlier
    (killed) runs of the same part are read and not repeated; the summary in the .json of the same name.
    dry_src (controls only): the starts listed in only, at the final boundary of the dry chain file out/<dry_src>."""
    dry = dry_src is not None
    h = 'DRY-NOT-A-RESULT' if dry else C4.assert_frozen(PINS, C4.ENGINE_SOURCES)
    src = dry_src if dry else f'S2_c{cand}_it{it}.json'
    d = C4.load(OUT / src); fb = _base_of(d['final_boundary']); fin = d['final']
    stem0 = ('dry_' if dry else '') + f'O_c{cand}_it{it}_part{part}of{nparts}'
    stem = f'{stem0}_run{run}'
    assert not (OUT / (stem + '.jsonl')).exists() and not (OUT / (stem + '.json')).exists()
    if not dry and any(OUT.glob(stem0 + '_run*.json')):
        log(f'{stem0}: a summary of an earlier run exists: nothing to do'); return None
    out = dict(cand=cand, it=it, part=part, nparts=nparts, utc=C4.utc(), frozen_prefix_sha256=h, s2=src,
               code=C4.code_hashes(), f_in=d['f_in'],
               seeds=dict(order=C4.ORDER_SEED, nrand=C4.ORDER_NRAND, kick=C4.KICK_SEED, mix=C4.MIX_SEED,
                          uneq=C4.UNEQ_SEED))
    if not (fin.get('adm') and fin.get('gw_ok')):
        out.update(note='no GW point', rows=[])
        C4.dump(OUT / (stem + '.json'), out); return out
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
                   parity_at_mu_e=par_res(R, CTX, ce, float(fb.get('sign', 1.0))))
        if (do_scan if do_scan is not None else (part == 0 and not dry)):
            try:
                out['plane_scan'] = plane_scan(R, fv, dbl, nL2, log=log)
            except Exception as e:                   # reported, never decisive
                out['plane_scan'] = dict(error=repr(e))
                log(f'   plane scan failed: {e!r}')
        out['sec'] = round(time.time() - t0, 1)
        C4.dump(OUT / (stem + '.json'), out)
        log(f"ORDER c{cand} it{it} part {part}: lowest {min(x['value'] for x in rows):+.3e}; ends that are not D5 "
            f"or its mirror: {len([1 for x in rows if not x['isD5']])}, their lowest "
            f"{min([x['value'] for x in rows if not x['isD5']] or [float('nan')]):+.3e} [{out['sec']} s]")
    finally:
        EN.restore_setting()
    return out


# ------------------------------------------------------------------------------------------- the Higgs margin
def _mode3(om, mode, mu):
    e = om['modes'][mode]
    sm = E2.sm_side(e['lam_dK1'], mu)
    usable = bool(e['dl_1loop_spread'] < C4.V2_SPREAD_DL and e.get('dK1_spread', 0.0) < C4.V2_SPREAD_DK)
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
    'usable' (C4.V2_SPREAD_DL, C4.V2_SPREAD_DK)."""
    st = HE.ST; t0 = time.time()
    p = fb['p']; b = bvec(fb)
    c0 = c0_of(R, fb); y, s = fb['y'], fb['s']
    base = HE.full_record(R, c0, sig, y, s, 'gljn4', do_order=False, do_iv=False)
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
        for x in C4.SCALE_X:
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
        allv = dict(V4=(C4.MT0 + C4.DMT, C4.ALS0), V5=(C4.MT0 - C4.DMT, C4.ALS0), V6=(C4.MT0, C4.ALS0 + C4.DALS),
                    V7=(C4.MT0, C4.ALS0 - C4.DALS))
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
                bv = HE.full_record(R, cv, sig, sol['y'], sol['s'], 'gljn4', do_order=False, do_iv=False)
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
    out['N3R_inner'] = bool(all(nm in V and V[nm].get('usable') and C4.in_window(V[nm].get('Mh'), C4.MH_ROOM)
                                and V[nm].get('long_lived') for nm in n04))
    out['N3R_outer'] = bool(all(nm in V and C4.in_window(V[nm].get('Mh'), C4.MH_WINDOW) and V[nm].get('long_lived')
                                for nm in n47))
    out['N3R_defined'] = bool(have)
    out['N3R'] = bool(have and out['N3R_inner'] and out['N3R_outer'])
    # the same over the usable variants only (reported beside N3R when an exact-spectra variant is unusable)
    us = [nm for nm in n04 if nm in V and V[nm].get('usable') and V[nm].get('Mh') is not None]
    out['N3R_usable_only'] = dict(variants=us, inner=bool(all(C4.in_window(V[nm]['Mh'], C4.MH_ROOM)
                                                              and V[nm].get('long_lived') for nm in us)),
                                  outer=out['N3R_outer'])
    out['sec'] = round(time.time() - t0, 1)
    return out


def margin_job(R, CTX, log, run, cand, it):
    """reported: the Higgs margin at the final boundary of out/S2_c<cand>_it<it>.json. Output
    out/M_c<cand>_it<it>.json."""
    h = C4.assert_frozen(PINS, C4.ENGINE_SOURCES)
    name = f'M_c{cand}_it{it}'
    if (OUT / f'{name}.json').exists():
        log(f'{name}.json exists: nothing to do'); return None
    d = C4.load(OUT / f'S2_c{cand}_it{it}.json'); fb = _base_of(d['final_boundary']); fin = d['final']
    out = dict(cand=cand, it=it, utc=C4.utc(), frozen_prefix_sha256=h, code=C4.code_hashes(), f_in=d['f_in'])
    if not (fin.get('adm') and fin.get('gw_ok') and fin.get('N3_selfcons')):
        out.update(N3R=False, N3R_defined=False, note='no consistent point (no GW point or the fit does not close)')
        C4.dump(OUT / f'{name}.json', out); return out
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
    C4.dump(OUT / f'{name}.json', out)
    return out

