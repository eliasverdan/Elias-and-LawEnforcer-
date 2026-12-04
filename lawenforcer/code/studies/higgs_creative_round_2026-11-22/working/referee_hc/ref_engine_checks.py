"""Referee checks R-E (creative round HC) with the record's engine, imported read-only (glhs_lib and through it
glh_lib, gls_rg, glw_lib, betacore). Nothing outside working/referee_hc/ is written.

Part 1, normalisation:
 - S.cN . B.val(x) = |x|^4 / 4 (the 1/4 that ks1_run.W_coef's "c - 4 lam cN" assumes);
 - B.grad and B.hess against central differences of B.val / B.grad;
 - W1's FastVS (used by Stage 2's multistart and cuts) against c . B.val on a sparse c.
Part 2, r_C (K-S1 Stage 1) with a different angle set (8 angles, one beyond pi/2), my own assembly of the conditions
 (value rows plus gradient rows projected off the plane), thresholds 1e-6 and 1e-12, and a row-normalised variant;
 at record solutions 19 (HSM t0*, tan b 0.1, sig -1 = Stage 2's solution 1), 1 (smallest kept singular value) and 25
 (GL-HS B1 w0, first); plus solution 2 with its 3.6e-6 sigma_u admixture set to exactly zero.
Part 3, beta_K at a K = 0 point (QC1, GL-HS B1 w0 first solution, matching scale):
 - QC1's uniform GLH.AP shift: beta_K from glw FastBeta and from GLS.beta_c (independent code of the same formula);
 - a targeted shift: minimum-norm delta c whose Hessian at D5 changes only the 16 colour-singlet doublet coordinates
   (by -2 K_full each), with lam_D5 and Lam_h held; beta_K there;
 - at the targeted point, the full one-loop scalon-h^2 slope from V1_full: M2(phi) = d^2 V1 / db^2 at phi n,
   M2 = phi^2 (a2 + b2 ln phi^2); K_eff(1-loop) = K + (a2 + b2 (1 + L0)) / 2 with L0 = ln v^2 (mu = matching scale),
   against the RG-improved K(v) + beta_K/2 = K + beta_K (1 + L0)/2.
Part 4, Stage 2-3 at solution 1 (HSM t0*, tan b 0.1, sig -1) recomputed:
 - the first LP solved again with ks1_run's construction (no cut was needed there);
 - isotropy of V_4 on the plane; the lowest up and down doublet levels at D5 against lam_h = 4 lam_D5;
 - depths at t = 0, 0.5236, 1.0996, pi/2 from a direct evaluation of the tree potential plus glhs_lib.V1_full at
   three field values per ray (scaling checked), against the stored scan.

EXPECTED OUTCOME (written before the first run):
 - Part 1: all three agreements better than 1e-8 relative.
 - Part 2: r_C = 14 at the three solutions for both thresholds and the row-normalised variant, with a gap of at least
   eight decades; with the sigma_u admixture removed, r_C drops below 14 (my guess 10-13).
 - Part 3: uniform shift reproduces QC1 (0.00392) in both codes to 1e-10; the targeted shift is representable
   (residual < 1e-8 of the target) and gives |beta_K| between 0.002 and 0.012, so |K_eff| stays below 0.01, far
   from the window's 0.025-0.030; b2 agrees with beta_K to about 10 %; |a2|/2 is at most a few times beta_K/2.
 - Part 4: the LP reproduces the stored size 1.2685e-2; V_4 is isotropic on the plane to 1e-12; the lowest up and down
   levels both equal 4 lam_D5 = 0.00783 (two degenerate light doublets once E vanishes); depths agree with the stored
   scan to 1e-6 relative, D(pi/2)/D(0) = 2.287.
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import linprog

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
GLHS_DIR = NOTES / 'gl_mechanisms_2026-11-06' / 'glhs'
HSM_OUT = NOTES / 'higgs_meeting_point_2026-11-21' / 'working' / 'out'
KOUT = HERE.parent / 'K' / 'out'
sys.path.insert(0, str(GLHS_DIR))
import glhs_lib as G   # noqa: E402

T0 = time.time()
hs = G.HS(); S = hs.S; H = hs.H; C = hs.C; B = S.M.B; gr = G.gr
n = np.array(S.nD5, float); n = n / np.linalg.norm(n)
VN = B.val(n); CN = np.array(S.cN, float)
print(f'HS built ({time.time() - T0:.0f} s)', flush=True)
RES = {}


def log(k, v):
    RES[k] = v
    print(k, json.dumps(G.clean(v)), flush=True)


# ------------------------------------------------------------------------------------------------ solutions
def load_solutions():
    sols = []
    for fn, tag in ((HSM_OUT / '1e-05H_mpsc_t0.jsonl', 'HSM_t0'), (HSM_OUT / '1e-05H_mpsc_t1.jsonl', 'HSM_t1')):
        setting = None
        for line in open(fn, encoding='utf-8'):
            r = json.loads(line)
            if r.get('kind') == 'setting':
                setting = r
            elif r.get('kind') == 'solution' and r.get('self_consistent'):
                sols.append(dict(src=tag, rec=r, setting=setting))
    for fn in (GLHS_DIR / 'out' / 'B1_w0.jsonl', GLHS_DIR / 'out' / 'B1_w1.jsonl'):
        for line in open(fn, encoding='utf-8'):
            r = json.loads(line)
            if r.get('kind') == 'solution' and r.get('self_consistent'):
                sols.append(dict(src='GLHS_' + fn.stem, rec=r, setting=None))
    return sols


def h_of(rec, u0=None):
    b = rec['beta']; u0 = rec['u0'] if u0 is None else u0; d = rec['d']
    return np.array([math.cos(b) * u0[0], math.cos(b) * u0[1], math.sin(b) * d[0], math.sin(b) * d[1]], complex)


def setting_of(sol):
    if sol['src'].startswith('HSM'):
        st_ = sol['setting']
        st = G.Setting(st_['case'][0], st_['case'][1], mend=st_['mend'], g0=st_['g0'], yt=st_['yt'], yb=st_['yb'],
                       ytau=st_['ytau'], label=st_['setting'])
        return st, float(sol['rec'].get('lN', st_['lN']))
    return G.Setting(1e-5, 'H', label='m_R'), 1e4


SOLS = load_solutions()
rng0 = np.random.default_rng(424242)

# ------------------------------------------------------------------------------------------------ Part 1
try:
    out = {}
    xs = [rng0.normal(size=C.n) for _ in range(3)]
    out['cN_quarter'] = max(abs(float(CN @ B.val(x)) - float(x @ x) ** 2 / 4) / (float(x @ x) ** 2 / 4) for x in xs)
    c = rng0.normal(size=len(VN)); x = xs[0] / np.linalg.norm(xs[0]); e = rng0.normal(size=C.n); e /= np.linalg.norm(e)
    hstep = 1e-5
    fd = (c @ B.val(x + hstep * e) - c @ B.val(x - hstep * e)) / (2 * hstep)
    an = float(c @ B.grad(x) @ e)
    out['grad_fd_rel'] = abs(fd - an) / abs(an)
    gd = (c @ B.grad(x + hstep * e) - c @ B.grad(x - hstep * e)) / (2 * hstep)
    Hx = np.tensordot(c, np.array(B.hess(x)), axes=1)
    out['hess_fd_rel'] = float(np.linalg.norm(gd - Hx @ e) / np.linalg.norm(Hx @ e))
    cs = np.zeros(len(VN)); idx = rng0.choice(len(VN), 5, replace=False); cs[idx] = rng0.normal(size=5)
    fv = gr.FastVS(S, cs)
    vF = float(fv.val_grad(x[None, :])[0][0]); vB = float(cs @ B.val(x))
    out['FastVS_vs_val_rel'] = abs(vF - vB) / max(abs(vB), 1e-300)
    out['sec'] = round(time.time() - T0, 1)
    log('part1', out)
except Exception as exc:
    log('part1_error', repr(exc))


# ------------------------------------------------------------------------------------------------ Part 2
def conds(r, angles):
    """value rows W_m(x) and gradient rows projected off span(n, r); W = V_4 - lam_D5 (x.x)^2."""
    rows_v, rows_g = [], []
    P = np.eye(C.n) - np.outer(n, n) - np.outer(r, r) / float(r @ r)
    for t in angles:
        x = math.cos(t) * n + math.sin(t) * r
        xx = float(x @ x)
        rows_v.append(B.val(x) - VN * xx * xx)
        Gm = np.array(B.grad(x)) - 4.0 * xx * np.outer(VN, x)        # (83, 248)
        rows_g.extend(list((Gm @ P).T))
    return np.array(rows_v), np.array(rows_g)


ANG2 = (0.05, 0.27, 0.52, 0.77, 1.02, 1.27, 1.52, 2.2)
try:
    out = {}
    for i in (19, 1, 25, 2):
        rec = SOLS[i]['rec']
        variants = {'as_recorded': h_of(rec)}
        if i == 2:
            variants = {'as_recorded': h_of(rec), 'sigma_u_zeroed': h_of(rec, u0=[1.0, 0.0])}
        for nm, h in variants.items():
            r = H.real_dir(h)
            Mv, Mg = conds(r, ANG2)
            M = np.vstack([Mv, Mg])
            sv = np.linalg.svd(M, compute_uv=False); sv = sv / sv[0]
            Mn = M[np.linalg.norm(M, axis=1) > 1e-12 * np.abs(M).max()]
            Mn = Mn / np.linalg.norm(Mn, axis=1)[:, None]
            svn = np.linalg.svd(Mn, compute_uv=False); svn = svn / svn[0]
            out[f'{i}_{nm}'] = dict(src=SOLS[i]['src'], tanb=rec['tanb'], u0=rec['u0'] if nm == 'as_recorded' else [1.0, 0.0],
                                    r_1e6=int((sv > 1e-6).sum()), r_1e12=int((sv > 1e-12).sum()),
                                    r_rownorm_1e9=int((svn > 1e-9).sum()), r_values_only=int(np.linalg.matrix_rank(Mv, tol=1e-9 * np.abs(Mv).max())),
                                    sv_around=[float(s) for s in sv[10:17]])
    out['sec'] = round(time.time() - T0, 1)
    log('part2', out)
except Exception as exc:
    log('part2_error', repr(exc))

# ------------------------------------------------------------------------------------------------ Part 3
try:
    out = {}
    sol = SOLS[25]; rec = sol['rec']
    st, lN = setting_of(sol)
    ev = G.Evaluator(hs)
    rr = ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
    c_m = np.array(rr['c_m'], float); bl = rr['bl']
    LS, u0 = G.light_from(hs, bl, np.array(rec['d'], float), rec['beta'], rec['y'], rec['s'])
    h = LS['h']; r = H.real_dir(h)
    (lD, Kp, Lh), _ = H.plane(c_m, r)
    blk = lambda bb: np.block([[bb['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), bb['Md']]])
    hbd = float(np.real(h.conj() @ blk(bl) @ h))
    K_full = Kp + (LS['lam'] - hbd) / 2
    tm = math.log(st.mend); v_gy = rr['su'].sol(tm); g_m, fam_m = hs.unpack(v_gy)
    out.update(K_full=K_full, K_plane=Kp, Lam_h=Lh, Enorm=LS['Enorm'])
    # uniform shift (QC1)
    c1 = c_m - 4.0 * K_full * np.array(H.AP, float)
    bFB = hs.FB.beta(c1, v_gy); bGL = S.beta_c(c1, g_m, fam_m)
    out['uniform_beta_K_FastBeta'] = float(H.plane(bFB, r)[0][1])
    out['uniform_beta_K_GLS'] = float(H.plane(bGL, r)[0][1])
    out['FastBeta_vs_GLS_maxrel'] = float(np.abs(bFB - bGL).max() / np.abs(bGL).max())
    # targeted shift
    HD = np.array(S.H_D5)                                   # (83, 248, 248)
    iu = np.triu_indices(C.n)
    Amat = HD[:, iu[0], iu[1]].T                            # (n(n+1)/2, 83)
    T = np.zeros((C.n, C.n))
    for i_ in H.DOUB:
        T[i_, i_] = -2.0 * K_full
    tvec = T[iu]
    Lrow = np.array([H.plane(np.eye(len(VN))[m], r)[0][2] for m in range(len(VN))])
    Arows = np.vstack([Amat, VN[None, :], Lrow[None, :]])
    bvec = np.concatenate([tvec, [0.0, 0.0]])
    probes = [p / np.linalg.norm(p) for p in np.random.default_rng(64).normal(size=(64, C.n))]
    w = np.sqrt((np.array([B.val(p) for p in probes]) ** 2).mean(axis=0)); w[w == 0] = 1.0
    sol_, *_ = np.linalg.lstsq(Arows / w[None, :], bvec, rcond=None)
    dct = sol_ / w
    resid = float(np.linalg.norm(Arows @ dct - bvec) / np.linalg.norm(bvec))
    c2 = c_m + dct
    bl2 = hs.blocks(c2)
    LS2, _ = G.light_from(hs, bl2, np.array(rec['d'], float), rec['beta'], rec['y'], rec['s'])
    (lD2, Kp2, Lh2), _ = H.plane(c2, r)
    hbd2 = float(np.real(LS2['h'].conj() @ blk(bl2) @ LS2['h']))
    K2 = Kp2 + (LS2['lam'] - hbd2) / 2
    an0 = S.analyze(c_m); an2 = S.analyze(c2)
    b2v = hs.FB.beta(c2, v_gy)
    bK2 = float(H.plane(b2v, r)[0][1])
    out.update(targeted_resid=resid, targeted_size_rel=float((w * np.abs(dct)).sum() / (w * np.abs(c_m)).sum()),
               targeted_K_after=K2, targeted_Lam_h=Lh2, targeted_lamD5_change=float(dct @ VN),
               lam_col_before=an0['lam_col'], lam_col_after=an2['lam_col'], min_PS_after=an2['min_PS'],
               targeted_beta_K=bK2, targeted_Keff_RG_half=bK2 / 2, h_overlap=float(abs(LS2['h'].conj() @ h)))
    # full one-loop slope at the targeted point
    lamD = float(c2 @ S.vD5); A2_, B2_, _ = S.cw_AB(c2, g_m, fam_m)
    L0 = -(lamD + A2_) / B2_ - 0.5
    out.update(targeted_B=float(B2_), targeted_L0=L0)

    def M2(phi, rel=0.01):
        f = lambda b: G.V1_full(hs, phi * n + b * r, c2, g_m, fam_m, 1.0)
        dl = rel * phi
        f0, f1, f2 = f(0.0), f(dl), f(2 * dl)
        return (16 * (f1 - f0) - (f2 - f0)) / (6 * dl * dl)
    m_a = M2(1.0); m_b = M2(math.exp(0.5))
    a2 = m_a; b2 = m_b / math.e - m_a
    m_a2 = M2(1.0, rel=0.02)
    out.update(M2_phi1=m_a, M2_phi1_rel002=m_a2, a2=a2, b2=b2,
               Keff_full_1loop=K2 + 0.5 * (a2 + b2 * (1 + L0)),
               Keff_RG_improved=K2 + 0.5 * bK2 * (1 + L0))
    out['sec'] = round(time.time() - T0, 1)
    log('part3', out)
except Exception as exc:
    import traceback
    traceback.print_exc()
    log('part3_error', repr(exc))

# ------------------------------------------------------------------------------------------------ Part 4
TS = (0.1, 0.35, 0.6, 0.85, 1.1, 1.35)


def cond_matrix(r):
    rows = []
    for t in TS:
        x = math.cos(t) * n + math.sin(t) * r
        xx = float(x @ x)
        v = B.val(x)
        g = np.array(B.grad(x))
        rows.append(v - VN * xx * xx)
        Gm = g - 4.0 * xx * np.outer(VN, x)
        rows.extend(list(Gm.T))
    return np.array(rows)


try:
    out = {}
    sol = [s for s in SOLS if s['src'] == 'HSM_t1' and abs(s['rec']['tanb'] - 0.1) < 1e-6 and s['rec']['sig'] == -1][0]
    rec = sol['rec']; st, lN = setting_of(sol)
    ev = G.Evaluator(hs)
    rr = ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
    gw = rr['gw']; c_e = np.array(gw['c_e'], float); bl = rr['bl']
    LS, u0 = G.light_from(hs, bl, np.array(rec['d'], float), rec['beta'], rec['y'], rec['s'])
    h = LS['h']; r = H.real_dir(h)
    M = cond_matrix(r)
    U, sv, Vt = np.linalg.svd(M, full_matrices=False)
    k = int((sv > 1e-9 * sv[0]).sum())
    Aeq_cone = Vt[:k]
    probes = [p / np.linalg.norm(p) for p in np.random.default_rng(64).normal(size=(64, C.n))]
    w = np.sqrt((np.array([B.val(p) for p in probes]) ** 2).mean(axis=0)); w[w == 0] = 1.0
    nb = len(c_e)
    Aeq = np.vstack([np.hstack([Aeq_cone, -Aeq_cone]), np.hstack([VN, -VN])[None, :]])
    beq = np.concatenate([-(Aeq_cone @ c_e), [0.0]])
    lp = linprog(np.concatenate([w, w]), A_eq=Aeq, b_eq=beq, bounds=(0, None), method='highs')
    delta = lp.x[:nb] - lp.x[nb:]
    c_new = c_e + delta
    size = float((w * np.abs(delta)).sum() / (w * np.abs(c_e)).sum())
    stored = json.loads((KOUT / 'ks1_stage2_1.json').read_text(encoding='utf-8'))
    lam = float(c_new @ VN)
    iso = [abs(float(c_new @ B.val(math.cos(t) * n + math.sin(t) * r)) - lam) for t in (0.3, 0.9, 1.4)]
    blN = hs.blocks(c_new)
    wu = np.linalg.eigvalsh(np.real(blN['Mu'])); wd = np.linalg.eigvalsh(np.real(blN['Md']))
    out.update(r_C=k, lp_status=int(lp.status), size=size, size_stored=stored['delta_size'], lam_D5=lam,
               iso_maxdev=max(iso), up_levels=wu.tolist(), down_levels=wd.tolist(), four_lam=4 * lam,
               cone_res=float(np.linalg.norm(M @ c_new) / np.linalg.norm(M @ c_e)))
    g_e, fam_e = hs.unpack(rr['su'].sol(gw['t_e']))
    sc = stored['stage3a']['scan']
    picks = {0: 0.0, 10: sc[10]['t'], 21: sc[21]['t'], 30: math.pi / 2}
    deps = {}
    for kk, t in picks.items():
        x = math.cos(t) * n + math.sin(t) * r
        lam_t = float(c_new @ B.val(x))
        V1 = {p: G.V1_full(hs, p * x, c_new, g_e, fam_e, 1.0) for p in (1.0, math.exp(0.5), 2.0)}
        A_t = V1[1.0]; B_t = V1[math.exp(0.5)] / math.e ** 2 - A_t
        scal = abs(V1[2.0] - 16 * (A_t + B_t * math.log(4.0))) / abs(V1[2.0])
        D_t = -(B_t / 2) * math.exp(-2 * (lam_t + A_t) / B_t - 1)
        deps[kk] = dict(t=t, A=A_t, B=B_t, lam=lam_t, D=D_t, scaling_dev=scal, A_stored=sc[kk]['A'], B_stored=sc[kk]['B'],
                        D_stored=sc[kk]['D'], D_rel=abs(D_t - sc[kk]['D']) / abs(sc[kk]['D']))
    out['depths'] = deps
    out['ratio_end_over_D5'] = deps[30]['D'] / deps[0]['D']
    out['sec'] = round(time.time() - T0, 1)
    log('part4', out)
except Exception as exc:
    import traceback
    traceback.print_exc()
    log('part4_error', repr(exc))

(HERE / 'ref_engine_checks.json').write_text(json.dumps(G.clean(RES), indent=1), encoding='utf-8')
print('done', round(time.time() - T0, 1))
