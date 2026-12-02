"""Referee check of W-E (and W-C) at chosen window points of GL-W, with the referee's own code (ref_lib.py).
Running with GL-S's own beta function (GLS.beta_c), own GW point, own classification of the Phi+Sigma block, own light
doublet and neutral direction, K and Lam_h from direct V_4 evaluations, the exact two-field minimum, a full-field tree
multistart (own starts), and the one-loop effective potential on the (D5, doublet) plane with the declared mass tuned at
one loop. Compared with GL-W's records (glw_points_out/*.jsonl).
Usage: python ref_we.py <set> > ref_we_<set>_output.txt ; appends to ref_we_<set>.jsonl"""
import sys, math, json, time, glob
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import ref_lib as R

SET = sys.argv[1] if len(sys.argv) > 1 else 'main'
GLW = R.GLMDIR / 'glw'
WIN = json.load(open(GLW / 'glw_windows.json'))
rec_glw = {}
for f in glob.glob(str(GLW / 'glw_points_out' / '*worker*.jsonl')):
    for l in open(f, encoding='utf-8'):
        q = json.loads(l)
        rec_glw.setdefault((tuple(q['case']), q['fit'], q['label']), {}).update(q)

POINTS = {
    'main': [([1e-5, 'H'], 'F:0.8', 'Lc'), ([0.5681, 'D'], 'F:0.8', 'Lc'), ([0.5681, 'S'], 'F:0.8', 'Lc'),
             ([0.5681, 'D'], 'F:0.7', 'Lc'), ([0.5681, 'D'], 'F:0.5', 'Lc'), ([1e-5, 'H'], 'F:0.8', 'LO')],
    'extra': [([0.5681, 'S'], 'F:0.7', 'Lc'), ([1e-5, 'H'], 'F:0.7', 'Lc'), ([0.5681, 'D'], 'F:0.8', 'HI'),
              ([0.5681, 'D'], "F':0.5", 'Lc')],
}[SET]
TREE = {'main': True, 'extra': False}[SET]

M = R.Model()
print('embedding checks', M.checks, flush=True)
fout = open(R.HERE / f'ref_we_{SET}.jsonl', 'a', encoding='utf-8')


def window_Lb(case, flab, label):
    for r in WIN['rows']:
        if r['case'] == case and r['fit'] == flab:
            w = r['window']
            return {'LO': w['L_lo_M1'] * 1.001, 'Lc': w['L_c'], 'HI': w['L_hi']}[label]


for case, flab, label in POINTS:
    t0 = time.time()
    Lb = window_Lb(case, flab, label)
    ft = R.fit(flab)
    su = M.up(case[0], case[1], ft, 3e16)
    sd = M.down(su, 1e4, Lb)
    G = M.gw(su, sd)
    out = dict(case=case, fit=flab, label=label, Lb=Lb, mu=G['mu'], B=G['B'], A=G['A'], v=G['v'], MWR=G['MWR'],
               crossing=G['crossing'])
    q = rec_glw.get((tuple(case), flab, label), {})
    gq = q.get('GW', {})
    out['glw_GW'] = {k: gq.get(k) for k in ('mustar', 'B', 'v', 'MWR')}
    print(f"== ({case[0]:g}, {case[1]}) {flab} {label} Lb {Lb:.6e}: mu* {G['mu']:.6e} (GL-W {gq.get('mustar', float('nan')):.6e}) "
          f"B {G['B']:.6f} ({gq.get('B', float('nan')):.6f}) v {G['v']:.6e} ({gq.get('v', float('nan')):.6e}) M_WR "
          f"{G['MWR']:.6e} ({gq.get('MWR', float('nan')):.6e}) [{time.time() - t0:.0f} s]", flush=True)
    c, g, fam = G['c'], G['g'], G['fam']
    # ---- W-C and the light doublet (own classification)
    sec = M.sectors(c)
    wc = q.get('WC', {}).get('mustar', {})
    out['WC'] = {k: sec[k] for k in ('lam_up', 'lam_dn', 'Delta_ii', 'lam_col', 'Delta_iv', 'which', 'lam_light', 'dimE',
                                     'q_null', 'q_next', 'frac_phi', 'frac_sig', 'PS_rest_coupling')}
    out['WC']['col_class'] = str(sec['col_class'])
    print(f"   W-C own: lam_up {sec['lam_up']:.8f} lam_dn {sec['lam_dn']:.8f} Delta_ii {sec['Delta_ii']:+.3e} "
          f"(GL-W {wc.get('Delta_ii', float('nan')):+.3e}); lam_col {sec['lam_col']:.6f} class {sec['col_class']} Delta_iv "
          f"{sec['Delta_iv']:+.6f} (GL-W {wc.get('Delta_iv', float('nan')):+.6f}); light {sec['which']} (GL-W "
          f"{q.get('WE', {}).get('light')}); dim E {sec['dimE']}; neutral null {sec['q_null']:.1e}, next {sec['q_next']:.3f}; "
          f"Phi/Sigma fractions of n_h {sec['frac_phi']:.6f}/{sec['frac_sig']:.6f}; PS-rest coupling {sec['PS_rest_coupling']:.1e}",
          flush=True)
    # ---- K, Lam_h by direct evaluation
    p, pres = M.plane_poly(c, sec['nh'])
    K, Lh, lamD5 = float(p[2]), float(p[4]), float(p[0])
    we = q.get('WE', {})
    out['plane_poly'] = [float(x) for x in p]; out['poly_res'] = pres
    print(f"   V_4(a n + b h) coefficients a^4 {p[0]:+.2e}, a^3b {p[1]:+.1e}, a^2b^2 K {K:.8f} (GL-W {we.get('K', float('nan')):.8f}; "
          f"lam/2 {sec['lam_light'] / 2:.8f}), ab^3 {p[3]:+.1e}, b^4 Lam_h {Lh:.8f} (GL-W {we.get('Lam_h', float('nan')):.8f}); "
          f"fit residual {pres:.1e}", flush=True)
    tf = R.two_field_min(G['B'], K, Lh)
    out['two_field'] = tf
    gtf = we.get('two_field', {})
    print(f"   two-field (exact reduction): global min a {tf['a_min']:.4f} b {tf['b_min']:.4f} V {tf['V_min']:+.6f} vs D5 "
          f"{tf['V_D5']:+.6f}; b-axis {tf['V_axis']:+.6f}; local quartic {tf['local']:+.5f}; stable {tf['D5_global']} "
          f"(GL-W stable {gtf.get('D5_global')}, V_min {gtf.get('V_min', float('nan')):+.6f})", flush=True)
    # ---- the fit's h (reading (a)), GL-W's construction of h, own evaluation
    oP, oS = M.C.off['P'], M.C.off['S']
    hv = np.zeros(M.n)
    hv[oP + 0] += math.cos(ft['beta']) * math.cos(ft['th_u']); hv[oS + 56 + 0] += math.cos(ft['beta']) * math.sin(ft['th_u'])
    hv[oP + 3] += math.sin(ft['beta']) * math.cos(ft['th_d']); hv[oS + 56 + 3] += math.sin(ft['beta']) * math.sin(ft['th_d'])
    hv /= np.linalg.norm(hv)
    pf, _ = M.plane_poly(c, hv)
    tff = R.two_field_min(G['B'], float(pf[2]), float(pf[4]))
    out['fit_h'] = dict(K=float(pf[2]), Lam_h=float(pf[4]), overlap_with_light=float(abs(hv @ sec['nh'])), two_field=tff)
    print(f"   fit's h: K {pf[2]:.5f} Lam_h {pf[4]:.5f}; overlap with the computed light direction {abs(hv @ sec['nh']):.4f}; "
          f"stable {tff['D5_global']} (V_min/V_D5 {tff['V_min'] / tff['V_D5']:.2f})", flush=True)
    # ---- full-field tree check (own multistart)
    if TREE and label == 'Lc' or (TREE and flab == 'F:0.8'):
        t1 = time.time()
        tc = R.tree_check(M, c, sec['E'], K)
        out['tree'] = tc
        gt = q.get('WE_tree', {})
        print(f"   tree full-field: F_min {tc['F_min']:+.6f} (Basis.val {tc['F_min_Basis']:+.6f}) vs pure doublet "
              f"{-K * K / (4 * Lh):+.6f} and D5 -B/2 {-G['B'] / 2:+.6f}; doublet fraction {tc['doublet_fraction']:.4f}; "
              f"lowest six {['%+.6f' % x for x in tc['F_sorted']]} ({tc['nstarts']} starts; GL-W F_min {gt.get('F_min', float('nan')):+.6f}) "
              f"[{time.time() - t1:.0f} s]", flush=True)
    # ---- one loop on the plane
    t1 = time.time()
    pl = R.Plane1L(M, c, g, fam, sec['nh'], sec['E'], G['v'], G['mu'])
    a_t, V_t = pl.d5_min(K)
    Kd, a0, V0, hist = pl.tune(K)
    gs = pl.global_scan(Kd)
    parts_d5 = pl.cw(a0, 0.0, Kd, parts=True)
    parts_ax = pl.cw(0.0, gs['b_axis_b'], Kd, parts=True)
    tree_ax = pl.tree(0.0, gs['b_axis_b'], Kd)
    # one-loop doublet mass at D5 relative to tree (delta in units of v^2, V'' convention)
    delta = -2 * (K * a0 * a0 - Kd)
    out['oneloop'] = dict(hess_check=pl.hess_check, poly_res=pl.poly_res, a_D5_treeKd=a_t, V_D5_treeKd=V_t, Kd=Kd, a0=a0,
                          V0=V0, tune_hist=hist, delta_doublet_mass2=delta, scan=gs, parts_D5=parts_d5,
                          parts_axis=parts_ax, tree_axis=tree_ax,
                          D5_global=bool(gs['V'] >= V0 - 1e-9 and abs(gs['a'] - a0) < 2e-2 and gs['b'] < 2e-2))
    print(f"   one loop (plane): Hessian check {pl.hess_check:.1e}; D5 min with tree-tuned mass a {a_t:.4f} V {V_t:+.6f} (-B/2 "
          f"{-G['B'] / 2:+.6f}); tuned at one loop Kd {Kd:.6f} (tree K {K:.6f}; one-loop doublet mass^2 shift {delta:+.5f} v^2); "
          f"D5 a {a0:.4f} V {V0:+.6f}; b-axis min b {gs['b_axis_b']:.4f} V {gs['b_axis_V']:+.6f} (tree part {tree_ax:+.6f}, CW S/V/F "
          f"{parts_ax['S']:+.6f}/{parts_ax['V']:+.6f}/{parts_ax['F']:+.6f}); global min a {gs['a']:.4f} b {gs['b']:.4f} V "
          f"{gs['V']:+.6f}; D5 global at one loop: {out['oneloop']['D5_global']} [{time.time() - t1:.0f} s]", flush=True)
    # one loop with the tree tuning (Kd = K), for comparison
    gs_t = pl.global_scan(K)
    out['oneloop']['scan_treeKd'] = gs_t
    print(f"   one loop with the tree-level tuning Kd = K: D5 V {V_t:+.6f}; b-axis V {gs_t['b_axis_V']:+.6f} at b "
          f"{gs_t['b_axis_b']:.4f}; global min a {gs_t['a']:.4f} b {gs_t['b']:.4f} V {gs_t['V']:+.6f}", flush=True)
    out['sec'] = round(time.time() - t0, 1)
    fout.write(json.dumps(out, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o)) + '\n'); fout.flush()
    print(f"   done in {out['sec']:.0f} s", flush=True)
print('ALL DONE', flush=True)
