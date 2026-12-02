"""bnl_run.py -- Test BNL, Agent A, items A2-A5 (decisive in F, control in V).
For each texture and Majorana matrix: tree box on the arena, the one-loop CW Hessian on all Dirac directions
(scalar / vector / fermion by Daleckii-Krein), the leading log beta (+ legs), the readings (L) and (S), the N0 read-outs
(a), (b), (c), the split decomposition, perturbative control, the Lambda^2 (STr M^2) tilt, and the (iv) window (A5).
Usage: python bnl_run.py --arena F|V [--tex name,name] [--F F1_seesaw,...] [--tag run1]"""
import sys, math, json, time, pathlib, argparse
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import bnl_lib as L
import bnl_common as C

ap = argparse.ArgumentParser()
ap.add_argument('--arena', default='F')
ap.add_argument('--tex', default='all')
ap.add_argument('--F', default='all')
ap.add_argument('--tag', default='run1')
args = ap.parse_args()

g = C.Dt.G_R
TRS = (-2.0, -4.0, -6.0)
TR_REF = -4.0
YT, YB, YTAU = C.YT, C.YB, C.YTAU
OUTF = HERE / ('bnl_run_%s_%s.json' % (args.arena, args.tag))
RES = json.loads(OUTF.read_text(encoding='utf-8')) if OUTF.exists() else {}
t0 = time.time()


def p15(K, nf=3):
    m = 2 * nf
    B = K.reshape(4, m, 4, m).transpose(0, 2, 1, 3).copy()
    avg = sum(B[c, c] for c in range(4)) / 4
    for c in range(4):
        B[c, c] -= avg
    return B.transpose(0, 2, 1, 3).reshape(4 * m, 4 * m)


def ms_schemes(m2):
    return [('MS mu=m/2', L.Scheme('ms', mu2=m2 / 4, c=1.5), L.Scheme('ms', mu2=m2 / 4, c=5 / 6)),
            ('MS mu=m', L.Scheme('ms', mu2=m2, c=1.5), L.Scheme('ms', mu2=m2, c=5 / 6)),
            ('MS mu=2m', L.Scheme('ms', mu2=4 * m2, c=1.5), L.Scheme('ms', mu2=4 * m2, c=5 / 6)),
            ('DR mu=m', L.Scheme('ms', mu2=m2, c=1.5), L.Scheme('ms', mu2=m2, c=1.5))]


def cut_schemes(m2, tR):
    Lam2 = m2 * math.exp(-2 * tR)
    return [(nm + ' cutoff', L.Scheme(nm, Lam2=Lam2), L.Scheme(nm, Lam2=Lam2)) for nm in ('P1', 'P3a', 'P4')]


def clusters_summary(lv):
    return [dict(level=float('%.6g' % x['level']), mult=x['mult'], ytt=round(x['ytt'], 5), ybb=round(x['ybb'], 6),
                 ytautau=round(x['ytautau'], 6)) for x in lv]


def readout(Tot, ctx, with_vecs=False, tree=False):
    smax, KB = ctx['smax'], ctx['KB']
    T = Tot / smax
    TOL, RTOL = (1e-12, 0.0) if tree else (1e-12, 1e-9)
    lv = C.levels(T, KB, ctx['N0s'], tol=TOL, rtol=RTOL)
    out = dict(N0_singlet=clusters_summary(lv))
    low = lv[0]
    nxt = lv[1] if len(lv) > 1 else None
    out['lowest'] = clusters_summary([low])[0]
    out['next'] = clusters_summary([nxt])[0] if nxt else None
    out['a_top_lowest'] = bool(low['ytt'] >= 0.5 * YT)
    out['margin_next_minus_lowest'] = float(nxt['level'] - low['level']) if nxt else None
    tops = [x for x in lv if x['ytt'] >= 0.5 * YT]
    nons = [x for x in lv if x['ytt'] < 0.5 * YT]
    out['top_minus_lowest_nontop'] = float(tops[0]['level'] - nons[0]['level']) if (tops and nons) else None
    lvf = C.levels(T, KB, ctx['cs'], tol=TOL, rtol=RTOL)
    out['full_singlet_lowest'] = clusters_summary(lvf[:2])
    eo = np.linalg.eigvalsh(ctx['oc'] @ T @ ctx['oc'].T)
    el = np.linalg.eigvalsh(ctx['lq'] @ T @ ctx['lq'].T)
    et = np.linalg.eigvalsh(ctx['tr'] @ T @ ctx['tr'].T)
    out['octet_min'] = float(eo.min()); out['lq76_min'] = float(el.min()); out['all_triplet_min'] = float(et.min())
    out['b_margin'] = float(min(eo.min(), el.min()) - low['level'])
    out['c_ratios'] = [low['ybb'] / YB, low['ytautau'] / YTAU]
    out['c_ok'] = bool(0.1 <= low['ybb'] / YB <= 10 and 0.1 <= low['ytautau'] / YTAU <= 10)
    if with_vecs:
        return out, lv
    return out


def run_case(arena, tname, Ynu, Fname, F):
    Yu, Yd, Ye = C.base_yukawas()
    mats = L.arena_F_mats(Yu, Yd, Ynu, Ye) if arena == 'F' else L.arena_V_mats(Yu, Yd, Ynu, Ye)
    KB = L.orthoK(mats)
    sec = C.sectors(KB)
    mod = L.Model(KB, F, 3, g, math.sqrt(2) * g, math.sqrt(8) * g, phi_w=1.0)
    tA = time.time()
    mod.prepare_loop()
    B = mod.B
    cs, oc, lq, tr = sec['singlet'], sec['octet'], sec['lq76'], sec['triplet']
    Bs = cs @ B @ cs.T
    evs, Zs = np.linalg.eigh(Bs)
    smax = float(evs.max())
    rel = evs / smax
    if arena == 'F':
        selN0 = rel <= rel.min() + 1e-3
    else:
        selN0 = rel <= 1e-10
    N0s = (cs.T @ Zs[:, selN0]).T
    ctx = dict(smax=smax, KB=KB, N0s=N0s, cs=cs, oc=oc, lq=lq, tr=tr)
    res = dict(arena=arena, texture=tname, F=Fname, dim=len(KB), dims={k: int(len(v)) for k, v in sec.items() if k != 'casimir_values'},
               smax_abs=smax, N0_singlet_real_dim=int(selN0.sum()))
    res['tree'] = readout(B, ctx, tree=True)
    res['tree_coloured_max_level'] = [float(np.linalg.eigvalsh(oc @ B @ oc.T).max() / smax), float(np.linalg.eigvalsh(lq @ B @ lq.T).max() / smax)]
    # vector scale
    evV = np.linalg.eigvalsh(mod.MV0)
    m2 = float(mod.MV0[18, 18])
    res['m2_WR_abs'] = m2
    res['vector_masses2_over_m2'] = sorted(set(np.round(evV / m2, 6)))
    res['heavy_nu_masses_over_m'] = (np.linalg.svd(mod.M0, compute_uv=False)[:3] / math.sqrt(m2)).tolist()
    res['scalar_mass2_over_m2 (max D, max M, n zero D, n zero M)'] = [float(mod._sc[0].max() / m2), float(mod._sc[2].max() / m2), int(np.sum(mod._sc[0] == 0)), int(np.sum(mod._sc[2] == 0))]
    # leading log
    beta = mod.beta_LL()
    betaT = beta['scal'] + beta['vec'] + beta['ferm'] + beta['legs']
    Q2 = mod.lambda2_coeff()
    Q2T = Q2['scal'] + Q2['ferm'] + Q2['vec']
    floor = 1e-24 * m2
    # MS / DR hessians (t_R independent)
    H = {}
    for nm, s, sV in ms_schemes(m2):
        HS, HV, HF, info = mod.hess_cached(s, sV, floor)
        H[nm] = (HS, HV, HF)
    if not RES.get('_cache_check_done'):
        s = ms_schemes(m2)[1]
        HS2, info2 = mod.hess_scalar(s[1], floor)
        HV2 = mod.hess_vector(s[2], floor)
        HF2 = mod.hess_fermion(s[1], floor)
        res['cache_check_max_rel'] = [float(np.max(np.abs(HS2 - H['MS mu=m'][0])) / np.max(np.abs(HS2))),
                                      float(np.max(np.abs(HV2 - H['MS mu=m'][1])) / np.max(np.abs(HV2))),
                                      float(np.max(np.abs(HF2 - H['MS mu=m'][2])) / max(1e-300, np.max(np.abs(HF2))))]
        res['IR_coupling_max_light_pairs'] = info2['ir_coupling_max']
        RES['_cache_check_done'] = True
    # readings
    rd = {}
    for tR in TRS:
        LL = (tR / L.PI16) * betaT
        legsLL = (tR / L.PI16) * beta['legs']
        tots = {'L only': B + LL}
        for nm in H:
            tots[nm] = B + LL + sum(H[nm])
        for nm, s, sV in cut_schemes(m2, tR):
            HS, HV, HF, info = mod.hess_cached(s, sV, floor)
            tots[nm] = B + legsLL + HS + HV + HF
            if tR == TR_REF:
                H[nm] = (HS, HV, HF)
        rd[tR] = {nm: readout(T, ctx) for nm, T in tots.items()}
        if tR == TR_REF:
            TOTS_REF = tots
    res['readings'] = {str(k): v for k, v in rd.items()}
    # spreads at each t_R over (S)
    Snames = [nm for nm in rd[TR_REF] if nm != 'L only']
    spreads = {}
    for tR in TRS:
        def sp(key):
            vals = [rd[tR][nm][key] for nm in Snames if rd[tR][nm][key] is not None]
            return (float(min(vals)), float(max(vals)), float(max(vals) - min(vals))) if vals else None
        spreads[str(tR)] = dict(margin=sp('margin_next_minus_lowest'), top_minus_nontop=sp('top_minus_lowest_nontop'),
                                b_margin=sp('b_margin'),
                                a_all_schemes=[bool(rd[tR][nm]['a_top_lowest']) for nm in Snames],
                                S_names=Snames)
    res['spreads'] = spreads
    # perturbative control at t_R = -4: eigenvalue shifts on N0 (each sector sorted)
    def n0_eigs(T):
        out = []
        for cc in (N0s, oc, lq):
            out.append(np.linalg.eigvalsh(cc @ T @ cc.T))
        return out
    e_tree = n0_eigs(B)
    pc = {}
    for nm in ('L only', 'MS mu=m', 'DR mu=m'):
        e1 = n0_eigs(TOTS_REF[nm])
        pc[nm] = float(max(np.max(np.abs(a - b)) for a, b in zip(e1, e_tree)) / smax)
    res['perturbative_control_max_shift_over_smax_tR-4'] = pc
    # decomposition of the decisive split (reference MS mu=m, t_R = -4), on the reference eigenvectors
    ref_out, lv = readout(TOTS_REF['MS mu=m'], ctx, with_vecs=True)
    tops = [x for x in lv if x['ytt'] >= 0.5 * YT]
    nons = [x for x in lv if x['ytt'] < 0.5 * YT]
    if tops and nons:
        Vt, Vn = tops[0]['vecs'], nons[0]['vecs']
        f = TR_REF / L.PI16
        pieces = dict(tree=B, LL_scal=f * beta['scal'], LL_vec=f * beta['vec'], LL_ferm=f * beta['ferm'], LL_legs=f * beta['legs'],
                      fin_scal=H['MS mu=m'][0], fin_vec=H['MS mu=m'][1], fin_ferm=H['MS mu=m'][2])
        dec = {}
        for k_, P in pieces.items():
            dec[k_] = float((np.trace(Vn @ P @ Vn.T) / len(Vn) - np.trace(Vt @ P @ Vt.T) / len(Vt)) / smax)
        dec['sum (= lowest nontop - top level, >0 favours top lowest)'] = sum(dec.values())
        # pure ln mu^2 coefficient (A's leading log, no legs) on the same pair, per unit t (16pi^2 d/dt, / smax)
        for k_ in ('scal', 'vec', 'ferm', 'legs'):
            P = beta[k_]
            dec['beta_' + k_ + ' (nontop - top)/smax'] = float((np.trace(Vn @ P @ Vn.T) / len(Vn) - np.trace(Vt @ P @ Vt.T) / len(Vt)) / smax)
        dec['scal_s vs scal_t (nontop - top)/smax'] = [float((np.trace(Vn @ beta[k_] @ Vn.T) / len(Vn) - np.trace(Vt @ beta[k_] @ Vt.T) / len(Vt)) / smax) for k_ in ('scal_s', 'scal_t')]
        # Lambda^2 tilt on the pair: Lam^2/(32 pi^2) * Q2 difference / smax at t_R = -4
        Lam2 = m2 * math.exp(-2 * TR_REF)
        dec['Lambda2 term (P1/P3a coefficient) nontop - top, /smax, tR=-4'] = float(Lam2 / (32 * math.pi ** 2) * (np.trace(Vn @ Q2T @ Vn.T) / len(Vn) - np.trace(Vt @ Q2T @ Vt.T) / len(Vt)) / smax)
        res['split_decomposition_ref'] = dec
    # Lambda^2 coefficient on N0: spread
    q_n0 = np.linalg.eigvalsh(N0s @ Q2T @ N0s.T)
    q_oc = np.linalg.eigvalsh(oc @ Q2T @ oc.T); q_lq = np.linalg.eigvalsh(lq @ Q2T @ lq.T)
    Lam2 = m2 * math.exp(-2 * TR_REF)
    fac = Lam2 / (32 * math.pi ** 2) / smax
    res['Lambda2_coeff_STrM2_on_N0 (x Lam^2/32pi^2/smax at tR=-4)'] = dict(singlet=[float(q_n0.min() * fac), float(q_n0.max() * fac)],
                                                                          octet=[float(q_oc.min() * fac), float(q_oc.max() * fac)],
                                                                          lq76=[float(q_lq.min() * fac), float(q_lq.max() * fac)],
                                                                          pieces_singlet_range={k_: [float(np.linalg.eigvalsh(N0s @ Q2[k_] @ N0s.T).min() * fac), float(np.linalg.eigvalsh(N0s @ Q2[k_] @ N0s.T).max() * fac)] for k_ in Q2})
    # (iv) window A5 at t_R = -4: Tot + delta smax G15
    G15 = L.gram(np.array([p15(k) for k in KB]))
    dgrid = np.logspace(-8, 1, 181)
    win = {}
    a_ok = np.zeros((len(Snames), len(dgrid)), bool)
    b_ok = np.zeros((len(Snames), len(dgrid)), bool)
    marg = np.full((len(Snames), len(dgrid)), np.nan)
    for i, nm in enumerate(Snames):
        T0_ = TOTS_REF[nm]
        oc_min = rd[TR_REF][nm]['octet_min']; lq_min = rd[TR_REF][nm]['lq76_min']
        for j, d in enumerate(dgrid):
            T = (T0_ + d * smax * G15) / smax
            lvd = C.levels(T, KB, N0s, tol=1e-12, rtol=1e-9)
            low = lvd[0]
            a_ok[i, j] = low['ytt'] >= 0.5 * YT
            if len(lvd) > 1:
                marg[i, j] = lvd[1]['level'] - low['level']
            b_ok[i, j] = min(oc_min, lq_min) + d > low['level']
    iref = Snames.index('MS mu=m')
    spread_d = np.nanmax(marg, axis=0) - np.nanmin(marg, axis=0)
    robust = a_ok.all(axis=0) & b_ok.all(axis=0) & (marg[iref] > spread_d)
    refonly = a_ok[iref] & b_ok[iref]

    def intervals(mask):
        out, j = [], 0
        while j < len(mask):
            if mask[j]:
                k = j
                while k + 1 < len(mask) and mask[k + 1]:
                    k += 1
                out.append([float(dgrid[j]), float(dgrid[k]), float(dgrid[k] / dgrid[j])])
                j = k + 1
            else:
                j += 1
        return out
    win['grid'] = [float(dgrid[0]), float(dgrid[-1]), len(dgrid)]
    win['robust (all S: a and colour-above, ref margin > spread)'] = intervals(robust)
    win['reference MS mu=m only (a and colour-above)'] = intervals(refonly)
    win['per scheme a&b'] = {nm: intervals(a_ok[i] & b_ok[i]) for i, nm in enumerate(Snames)}
    res['iv_window_tR-4'] = win
    res['seconds'] = round(time.time() - tA, 1)
    return res


texs = C.textures()
Fs = C.majorana_matrices()
seltex = [t for t, _ in texs] if args.tex == 'all' else args.tex.split(',')
selF = [f for f, _ in Fs] if args.F == 'all' else args.F.split(',')
for Fname, F in Fs:
    if Fname not in selF:
        continue
    for tname, Ynu in texs:
        if tname not in seltex:
            continue
        key = '%s|%s|%s' % (args.arena, tname, Fname)
        if key in RES:
            print('skip', key, flush=True)
            continue
        r = run_case(args.arena, tname, Ynu, Fname, F)
        RES[key] = r
        OUTF.write_text(json.dumps(RES, indent=1, default=float), encoding='utf-8')
        ref = r['readings'][str(TR_REF)]
        line = dict(key=key, smax=round(r['smax_abs'], 5), N0dim=r['N0_singlet_real_dim'],
                    tree_low=r['tree']['lowest'], L4=ref['L only']['lowest'], L4_margin=ref['L only']['margin_next_minus_lowest'],
                    MS_m=ref['MS mu=m']['lowest'], MS_margin=ref['MS mu=m']['margin_next_minus_lowest'],
                    a_all=r['spreads'][str(TR_REF)]['a_all_schemes'], spread=r['spreads'][str(TR_REF)]['margin'],
                    b=r['spreads'][str(TR_REF)]['b_margin'], pc=r['perturbative_control_max_shift_over_smax_tR-4'],
                    dec=r.get('split_decomposition_ref'), win=r['iv_window_tR-4']['robust (all S: a and colour-above, ref margin > spread)'],
                    sec=r['seconds'])
        print(json.dumps(line, default=float), '%.0f s' % (time.time() - t0), flush=True)
print('DONE %.0f s' % (time.time() - t0), flush=True)
