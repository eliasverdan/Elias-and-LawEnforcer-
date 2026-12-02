# Referee job Q3 / Q4 / Q9 (all post hoc, indicative).
# Part A (Q3): is the light sector a function of E(m_R)? At K1's iteration-1 Majorana couplings: the untied boundary
#   with A's direction (GL-JN2's benchmark) as the reference U; then, on the tied and on the opposite-sign vectors,
#   the four coefficients that reproduce E_U(m_R) EXACTLY at U's (y, s); the record there against U's.
# Part B (Q4): the rule in other settings, each direction carried through the amplitude solve to M_h at K1.
# Part C (Q9): the opposite-sign rule and its S2a point with my completion.
import importlib, math, time, json
import rf4_lib as F4
importlib.reload(F4)
import rf3_lib as F3
import rg2_lib as RG2
S = R.S; C = S.C
p = dict(HE.P134); sig = 1
y6, s6 = float(HE.R6['y']), float(HE.R6['s'])
d41 = F4.load(F4.BOUT / 'S2_c1_it1.json'); d40 = F4.load(F4.BOUT / 'S2_c1_it0.json')
fK = d41['f_in']; f0 = d40['f_in']; fbK = d41['final_boundary']; finK = d41['final']
yK, sK = float(fbK['y']), float(fbK['s'])
bA = np.array(F4.load(F4.GLMF / 'glhe' / 'out' / 'A.json')['b_R6'], float)
b_A = np.array([bA[j - F4.NN] for j in F4.SRC])
res = dict(job=JOBNAME, run=RUN, fK=fK, f0=f0, b_A=b_A.tolist())


def newton(bdir, x0, tag):
    t1 = time.time()
    x, ok, hist = F3.newton_own(HE, R, p, bdir, sig, x0)
    if not ok:
        for fac in (0.8, 1.2):
            x, ok, hist = F3.newton_own(HE, R, p, bdir, sig, (fac * x0[0], x0[1], x0[2]))
            if ok:
                break
    log(f"  {tag}: Newton ok {ok} a {x[0]:.10f} y {x[1]:.10f} s {x[2]:.10f} ({len(hist)} steps) [{time.time() - t1:.0f} s]")
    return [float(q) for q in x], ok


def diff(r1, r0):
    d = {k: r1[k] - r0[k] for k in ('Mh', 'Mh_dK1', 'tb', 'k', 'B', 'v', 'K', 'Lh', 'dl_1loop', 'tree', 'dK1', 'lam_dK1',
                                    'two_field', 'gap', 'margin')}
    d['Mu_max'] = float(np.abs(np.array(r1['Mu']) - np.array(r0['Mu'])).max())
    d['Md_max'] = float(np.abs(np.array(r1['Md']) - np.array(r0['Md'])).max())
    d['E_rel'] = ((np.array(r1['E']) - np.array(r0['E'])) / np.array(r0['E'])).reshape(-1).tolist()
    d['v_rel'] = r1['v'] / r0['v'] - 1; d['B_rel'] = r1['B'] / r0['B'] - 1
    return d


# the rule's two directions in GL-HE's setting (own)
RG2.restore()
ER6, r00 = F4.target_r6(HE, R, p, y6, s6, sig)
b_rule = {}
for sgn in (1.0, -1.0, 0.0):
    J, D, _ = F4.response(HE, R, p, y6, s6, [F4.col(i, sgn) for i in range(4)], 1e-3, r0=r00)
    b_rule[sgn] = F4.lsq(J, ER6)[0]
    log(f'rule, sign {sgn:+.0f}, GL-HE setting: b {b_rule[sgn].tolist()} ratio to A {(b_rule[sgn] / b_A).tolist()}')
res['b_rule'] = {f'{k:+.0f}': v.tolist() for k, v in b_rule.items()}
res['ER6'] = ER6.tolist()

# =================================================================================================== Part A
log('=== Part A (Q3): the light sector as a function of E(m_R); all at K1 iteration-1 couplings')
RG2.setting(fK)
A_ = {}
try:
    bU = F4.tied(b_A, 0.0)
    xU, okU = newton(bU, (0.9716, 0.5267, 0.00607), 'U (untied, A direction)')
    recU = F4.record(HE, R, RG2, p, xU[0] * bU, xU[1], xU[2], sig, log=log)
    A_['U'] = dict(x=xU, ok=okU, rec=recU)
    EU = np.array(recU['E'])
    guess = {1.0: np.array([1.5, 3.4, 0.9956, 1.492]), -1.0: np.array([0.75, -1.447, 1.0045, 0.752])}
    for sgn in (1.0, -1.0):
        nm = 'tied' if sgn > 0 else 'opp'
        t1 = time.time()
        beta, okb, _ = F4.solve_E(HE, R, p, xU[1], xU[2], sgn, EU, xU[0] * b_A * guess[sgn], log=log)
        log(f"  {nm}: beta with E(m_R) = E_U exactly at U's (y, s): ok {okb} {beta.tolist()}; over a_U b_A "
            f"{(beta / (xU[0] * b_A)).tolist()} [{time.time() - t1:.0f} s]")
        rec1 = F4.record(HE, R, RG2, p, F4.tied(beta, sgn), xU[1], xU[2], sig, log=log)
        d1 = diff(rec1, recU)
        log(f"  {nm} exact-E point minus U (no re-solve): M_h {d1['Mh']:+.6f} with dK1 {d1['Mh_dK1']:+.6f} GeV; tan beta "
            f"{d1['tb']:+.2e}; k {d1['k']:+.2e}; B rel {d1['B_rel']:+.2e}; v rel {d1['v_rel']:+.2e}; K {d1['K']:+.2e}; Lh "
            f"{d1['Lh']:+.2e}; dl_1loop {d1['dl_1loop']:+.2e}; tree {d1['tree']:+.2e}; dK1 {d1['dK1']:+.2e}; max |dMu| "
            f"{d1['Mu_max']:.2e} |dMd| {d1['Md_max']:.2e}; closure dy {rec1['dy']:+.2e} ds {rec1['ds']:+.2e} RG {rec1['RG']:+.2e}")
        x2, ok2 = newton(F4.tied(beta, sgn), (1.0, xU[1], xU[2]), f'{nm} exact-E direction, fit closed')
        rec2 = F4.record(HE, R, RG2, p, x2[0] * F4.tied(beta, sgn), x2[1], x2[2], sig, log=log)
        d2 = diff(rec2, recU)
        log(f"  {nm} exact-E direction with the fit closed minus U: a factor {x2[0]:.8f}; M_h with dK1 {d2['Mh_dK1']:+.6f} "
            f"GeV; tan beta {d2['tb']:+.2e}; k {d2['k']:+.2e}; E rel {d2['E_rel']}")
        A_[nm] = dict(beta=beta.tolist(), ok=okb, beta_over_aU_bA=(beta / (xU[0] * b_A)).tolist(), rec_noresolve=rec1,
                      diff_noresolve=d1, x_closed=x2, ok_closed=ok2, rec_closed=rec2, diff_closed=d2)
        # the rule's point at the same couplings
        xr, okr = newton(F4.tied(b_rule[sgn], sgn), (0.97, 0.5265, 0.00608), f'{nm} rule direction')
        recr = F4.record(HE, R, RG2, p, xr[0] * F4.tied(b_rule[sgn], sgn), xr[1], xr[2], sig, log=log)
        dr = diff(recr, recU)
        log(f"  {nm} RULE point minus U: M_h with dK1 {dr['Mh_dK1']:+.6f} GeV; tan beta {dr['tb']:+.2e}; k {dr['k']:+.2e}; "
            f"E rel {dr['E_rel']}; a b / beta(exact E, closed) "
            f"{(xr[0] * b_rule[sgn] / (x2[0] * beta)).tolist()}")
        A_[nm].update(x_rule=xr, ok_rule=okr, rec_rule=recr, diff_rule=dr)
    res['A'] = A_
finally:
    RG2.restore()
F4.dump(OUT / f'a02_partA_run{RUN}.json', res)

# =================================================================================================== Part B
log('=== Part B (Q4): the rule in other settings; each direction through the amplitude solve at K1 (iteration-1 couplings)')
Bv = {}


def rule_in(tag, sgn, f, y, s, target='recomputed', nonlinear=False):
    """direction of the rule evaluated in the setting (f, y, s); target: 'recomputed' in that setting or an array."""
    try:
        if f is None:
            RG2.restore()
        else:
            RG2.setting(f)
        ER, r0 = F4.target_r6(HE, R, p, y, s, sig)
        t = ER if isinstance(target, str) else np.asarray(target)
        cols = [F4.col(i, sgn) for i in range(4)]
        J, D, _ = F4.response(HE, R, p, y, s, cols, 1e-3, r0=r0)
        b, sv, rr = F4.lsq(J, t)
        ent = dict(tag=tag, sign=sgn, f=f, y=y, s=s, target=np.asarray(t).tolist(), target_recomputed=ER.tolist(),
                   b_linear=b.tolist(), sv=sv.tolist(), residual=rr)
        if nonlinear:
            bn, okn, _ = F4.solve_E(HE, R, p, y, s, sgn, t, b)
            ent.update(b_nonlinear=bn.tolist(), ok_nonlinear=okn); b = bn
        ent['b'] = b.tolist()
        return ent
    finally:
        RG2.restore()


def carry(ent, x0=(0.97, 0.5265, 0.00608)):
    b = np.array(ent['b']); sgn = ent['sign']
    ref = b_rule[sgn]
    ent['ratio_to_GLHE_rule'] = (b / ref).tolist()
    ent['b84_over_b86_rel'] = float((b[0] / b[2]) / (ref[0] / ref[2]))
    RG2.setting(fK)
    try:
        x, ok = newton(F4.tied(b, sgn), x0, ent['tag'])
        ent.update(x=x, ok=ok)
        if ok:
            rec = F4.record(HE, R, RG2, p, x[0] * F4.tied(b, sgn), x[1], x[2], sig)
            ent['rec'] = rec
            ent['in_window'] = bool(122.2 <= rec['Mh_dK1'] <= 128.2)
            log(f"  {ent['tag']}: b/b(GL-HE rule) {ent['ratio_to_GLHE_rule']}; (b84/b86) rel {ent['b84_over_b86_rel']:.6f}; a "
                f"{x[0]:.8f}; tan beta {rec['tb']:.6f}; k {rec['k']:.8f}; M_h {rec['Mh']:.6f} / {rec['Mh_dK1']:.6f} with "
                f"dK1; in window {ent['in_window']}; long-lived {rec['long_lived']}; E {np.array(rec['E']).reshape(-1).tolist()}")
    finally:
        RG2.restore()
    return ent


todo = [
    ('T0 GL-HE setting (the test)', 1.0, None, y6, s6, 'recomputed', False),
    ('T1 K1 Majorana, R6 (y, s), target recomputed', 1.0, fK, y6, s6, 'recomputed', False),
    ('T1b K1 Majorana, R6 (y, s), GL-HE target', 1.0, fK, y6, s6, ER6, False),
    ('T2 K1 Majorana, K1 (y, s), target recomputed', 1.0, fK, yK, sK, 'recomputed', False),
    ('T2b K1 Majorana, K1 (y, s), GL-HE target', 1.0, fK, yK, sK, ER6, False),
    ('T2c GL-HE Majorana, K1 (y, s), target recomputed', 1.0, None, yK, sK, 'recomputed', False),
    ('T3 non-linear, GL-HE setting', 1.0, None, y6, s6, 'recomputed', True),
    ('T4 non-linear, K1 setting, target recomputed', 1.0, fK, yK, sK, 'recomputed', True),
    ('T4b non-linear, K1 setting, GL-HE target', 1.0, fK, yK, sK, ER6, True),
    ('U0 untied, GL-HE setting (point A direction)', 0.0, None, y6, s6, 'recomputed', False),
    ('U2 untied, K1 Majorana, K1 (y, s), target recomputed', 0.0, fK, yK, sK, 'recomputed', False),
    ('U3 untied, non-linear, GL-HE setting', 0.0, None, y6, s6, 'recomputed', True),
    ('U4 untied, non-linear, K1 setting, target recomputed', 0.0, fK, yK, sK, 'recomputed', True),
    ('O2 opposite, K1 Majorana, K1 (y, s), target recomputed', -1.0, fK, yK, sK, 'recomputed', False),
    ('O3 opposite, non-linear, GL-HE setting', -1.0, None, y6, s6, 'recomputed', True),
    ('O4 opposite, non-linear, K1 setting, target recomputed', -1.0, fK, yK, sK, 'recomputed', True),
]
fhB = open(OUT / f'a02_partB_rows_run{RUN}.jsonl', 'w', encoding='utf-8', newline='\n', buffering=1)
for (tag, sgn, f, y, s, tgt, nl) in todo:
    t1 = time.time()
    try:
        ent = rule_in(tag, sgn, f, y, s, tgt, nl)
        ent = carry(ent)
    except Exception as e_:
        ent = dict(tag=tag, error=repr(e_)); log(f'  {tag}: FAILED {e_!r}')
    ent['sec'] = round(time.time() - t1, 1)
    Bv[tag] = ent
    fhB.write(json.dumps(F4.clean(ent)) + '\n')
fhB.close()
res['B'] = Bv
F4.dump(OUT / f'a02_partAB_run{RUN}.json', res)

# =================================================================================================== Part C
log('=== Part C (Q9): the opposite-sign rule and its S2a point (my completion)')
Cc = {}
oth = F4.load(F4.BOUT / 'OTHER_c1_it0.json')
bo = b_rule[-1.0]
Cc['b_opp'] = bo.tolist(); Cc['b_opp_minus_builder_rel'] = (bo / np.array(F4.load(F4.BOUT / 'RULE_opp.json')['b']) - 1).tolist()
P = F3.own_parity_matrix(C); Uh = F3.pq_matrix(C, math.pi / 2)
pts = F3.sphere_points(C.n, 60, 90211412)
Bb = S.M.B
V0 = np.array([np.asarray(Bb.val(q)) for q in pts]); VP = np.array([np.asarray(Bb.val(P @ q)) for q in pts])
VH = np.array([np.asarray(Bb.val(P @ (Uh @ q))) for q in pts])
for tag, f, x0 in (('it0 couplings', f0, (0.9734003481, 0.5266185279, 0.0060717996)), ('it1 couplings of the tied K1', fK,
                                                                                    (0.975, 0.527, 0.00605))):
    RG2.setting(f)
    try:
        x, ok = newton(F4.tied(bo, -1.0), x0, 'opposite, ' + tag)
        rec, r, gw, m = F4.record(HE, R, RG2, p, x[0] * F4.tied(bo, -1.0), x[1], x[2], sig, log=log, full=True)
        h = RG2.hessian_own(R, gw['M1']['c'])
        try:
            iv = RG2.iv_own(R, gw['M1'], m['_light']['r'])
        except Exception as e_:
            iv = dict(error=repr(e_))
        cb = np.asarray(HE.c0_L1(R, p, x[0] * F4.tied(bo, -1.0)), float)
        par = dict(Lb_P=float(np.abs((VP - V0) @ cb).max()), Lb_Phalf=float(np.abs((VH - V0) @ cb).max()),
                   mR_Phalf=float(np.abs((VH - V0) @ np.asarray(r['c_m'], float)).max()),
                   GW_Phalf=float(np.abs((VH - V0) @ np.asarray(gw['M1']['c'], float)).max()))
        Cc[tag] = dict(f=f, x=x, ok=ok, rec=rec, hessian=h, iv=iv, parity=par,
                       b108=(x[0] * F4.tied(bo, -1.0)).tolist(), levels=h['levels'])
        log(f"  opposite, {tag}: a {x[0]:.10f} tan beta {rec['tb']:.6f} k {rec['k']:.10f} M_h {rec['Mh']:.6f} / "
            f"{rec['Mh_dK1']:.6f}; Hessian zero {h['nzero']} (rank {h['rankT']} + 1) negative {h['n_neg']} lowest non-zero "
            f"{h['lowest_nonzero']:.7f}; (iv) {iv.get('CW')}; parity {par}")
    finally:
        RG2.restore()
log(f"  builder's opposite S2a point (it0 couplings): a {oth['solve']['a']:.10f} M_h {oth['record']['Mh']:.6f} / "
    f"{oth['record']['Mh_dK1']:.6f} k {oth['record']['MWR_over_mR']:.10f}")
res['C'] = Cc
F4.dump(OUT / f'a02_construction_run{RUN}.json', res)
log('written')
