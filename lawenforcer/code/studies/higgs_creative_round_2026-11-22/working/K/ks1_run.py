"""Kill test K-S1 (creative round HC). Protocol: PROTOCOL_KS1.txt (this folder), frozen 2026-11-22T01:38:36Z,
prefix sha256 694dd631...cf1b (FREEZE_WITNESS_KS1.txt). This script asserts that prefix and GL-HS's own.

Seed S1: at the vacuum's scale the quartic restricted to the plane C = span(n_D5, r_h) is isotropic,
V_4(a n + b r) = lam_D5 (a^2 + b^2)^2. With ORDER (W = V_4 - lam_D5 (x.x)^2 >= 0 everywhere) every point of C is a
global minimiser of W, so (C0) W = 0 and (C1) grad W = 0 on C. Both are linear in the 83 PQ-neutral coefficients.

EXPECTED OUTCOME (written before the first run; the protocol's Q1-Q5):
 - Stage 1: r_C at the fit's h is 6-12. At pure phi_u and at the identity direction it is <= 3. The controls pass:
   the norm is annihilated, and the plane coefficients match the records.
 - Stage 2: FEASIBLE at two or more of the three solutions. Where INFEASIBLE, the failing cut is a pure-Sigma or a
   pure-Phi direction.
 - Stage 3: D5 deepest on the cone. lambda(m_R) indication within +-0.03 of zero.
 - Overall label COUNT-RAISING (60 %); KILLED-ORDER 30 %.

Deviation D1 (DEVIATIONS_KS1.txt, after run 1): Stage 2's stop rule now follows the protocol (FEASIBLE only if the
multistart finds nothing below -1e-9; every violating minimiser becomes a cut).

Usage (py -3.11, from this folder):
  ks1_run.py stage1            all 46 solutions + comparison directions (no engine run needed)
  ks1_run.py stage2 <i>        i = 0, 1, 2: the three representative solutions (protocol Stage 2), then Stage 3 if
                               FEASIBLE
Records: out/ks1_stage1.json, out/ks1_stage2_<i>.json; stdout to ks1_*_run<k>_output.txt.
"""
import hashlib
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
sys.path.insert(0, str(GLHS_DIR))
import glhs_lib as G   # noqa: E402

MARK = b'----- marker: everything above this line is frozen -----'
OWN_PREFIX = '694dd631a33edab95f864fa4c8cbac686192ad1a9111028ca9844cd96c54cf1b'


def assert_own_frozen():
    b = (HERE / 'PROTOCOL_KS1.txt').read_bytes()
    h = hashlib.sha256(b[:b.index(MARK)]).hexdigest()
    assert h == OWN_PREFIX, 'PROTOCOL_KS1 prefix changed'
    w = (HERE / 'FREEZE_WITNESS_KS1.txt').read_text(encoding='utf-8')
    assert OWN_PREFIX in w
    return h


OWN = assert_own_frozen()
GLHS_FROZEN = G.assert_frozen()
gr = G.gr
(HERE / 'out').mkdir(exist_ok=True)

TS = (0.1, 0.35, 0.6, 0.85, 1.1, 1.35)
RANK_TOL = 1e-9

hs = G.HS(); S = hs.S; H = hs.H; C = hs.C; B = S.M.B
n = np.array(S.nD5, float); n = n / np.linalg.norm(n)
VN = B.val(n)
CN = np.array(S.cN, float)


def clean(x):
    return G.clean(x)


# ----------------------------------------------------------------------------------------------- solutions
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


def h_of(rec):
    b = rec['beta']; u0 = rec['u0']; d = rec['d']
    return np.array([math.cos(b) * u0[0], math.cos(b) * u0[1], math.sin(b) * d[0], math.sin(b) * d[1]], complex)


# ----------------------------------------------------------------------------------------------- Stage 1
def cond_matrix(r):
    """rows: W_m(x_k) and grad W_m(x_k) (248 components) at the six cone points; columns: the 83 basis elements."""
    rows = []
    for t in TS:
        x = math.cos(t) * n + math.sin(t) * r
        xx = float(x @ x)
        v = B.val(x)
        g = np.array(B.grad(x))                       # (83, 248)
        rows.append(v - VN * xx * xx)
        Gm = g - 4.0 * xx * np.outer(VN, x)
        rows.extend(list(Gm.T))
    return np.array(rows)


def rank_info(M):
    sv = np.linalg.svd(M, compute_uv=False)
    top = float(sv[0]) if len(sv) else 0.0
    out = dict(r_C=int((sv > RANK_TOL * top).sum()), r_1e6=int((sv > 1e-6 * top).sum()),
               r_1e3=int((sv > 1e-3 * top).sum()), sv_top=top, sv_rel=[float(s / top) for s in sv[:24]])
    return out


def stage1():
    t0 = time.time()
    sols = load_solutions()
    print(f'K-S1 stage 1; own prefix {OWN[:12]}..., GL-HS prefix {GLHS_FROZEN[:12]}...; {len(sols)} solutions')
    # control: the norm is annihilated
    rr = H.real_dir(np.array([1, 0, 0, 0], complex))
    M0 = cond_matrix(rr)
    ann = float(np.linalg.norm(M0 @ CN) / (np.linalg.norm(M0) * np.linalg.norm(CN)))
    print(f'control: |M cN| / (|M| |cN|) = {ann:.2e} (pass < 1e-10: {ann < 1e-10})')
    comps = {'pure_phi_u': [1, 0, 0, 0], 'pure_phi_d': [0, 0, 1, 0], 'identity_Phi': [2 ** -0.5, 0, 2 ** -0.5, 0],
             'pure_sigma_u': [0, 1, 0, 0]}
    rng = np.random.default_rng(2026)
    gvec = rng.normal(size=4); gvec /= np.linalg.norm(gvec)
    comps['generic_random'] = list(gvec)
    res = dict(control_norm_annihilated=ann, comparison={}, solutions=[])
    for nm, hv in comps.items():
        r = H.real_dir(np.array(hv, complex))
        info = rank_info(cond_matrix(r))
        res['comparison'][nm] = dict(h=list(map(float, hv)), **info)
        print(f'{nm:15s} r_C {info["r_C"]:3d}  (1e-6: {info["r_1e6"]}, 1e-3: {info["r_1e3"]})  sv_rel '
              + ' '.join(f'{s:.1e}' for s in info['sv_rel'][:14]), flush=True)
    for k, sol in enumerate(sols):
        rec = sol['rec']
        h = h_of(rec); r = H.real_dir(h)
        info = rank_info(cond_matrix(r))
        row = dict(i=k, src=sol['src'], point=rec.get('point'), tanb=rec['tanb'], sig=rec['sig'], u0=rec['u0'],
                   d=rec['d'], **info)
        res['solutions'].append(row)
        print(f'{k:2d} {sol["src"]:10s} tb {rec["tanb"]:.3g} sig {rec["sig"]:+d} u0 ({rec["u0"][0]:.4f},{rec["u0"][1]:.4f})'
              f' d ({rec["d"][0]:.4f},{rec["d"][1]:.4f})  r_C {info["r_C"]:3d} (1e-6: {info["r_1e6"]}, 1e-3: '
              f'{info["r_1e3"]})', flush=True)
    rs = [s['r_C'] for s in res['solutions']]
    res['summary'] = dict(r_C_min=min(rs), r_C_max=max(rs), sec=round(time.time() - t0, 1))
    print('summary:', res['summary'])
    (HERE / 'out' / 'ks1_stage1.json').write_text(json.dumps(clean(res), indent=1), encoding='utf-8')


# ----------------------------------------------------------------------------------------------- Stage 2
REP = [('HSM_t0', 0.2, 1), ('HSM_t1', 0.1, -1), ('GLHS_B1_w0', None, None)]


def pick(sols, i):
    src, tb, sig = REP[i]
    for s in sols:
        if s['src'] != src:
            continue
        if tb is None or (abs(s['rec']['tanb'] - tb) < 1e-6 and s['rec']['sig'] == sig):
            return s
    raise RuntimeError('representative solution not found')


def setting_of(sol):
    if sol['src'].startswith('HSM'):
        st_ = sol['setting']
        st = G.Setting(st_['case'][0], st_['case'][1], mend=st_['mend'], g0=st_['g0'], yt=st_['yt'], yb=st_['yb'],
                       ytau=st_['ytau'], label=st_['setting'])
        return st, float(sol['rec'].get('lN', st_['lN']))
    return G.Setting(1e-5, 'H', label='m_R'), 1e4


def sphere_min(c, nrand=6, seed=77):
    """gls_rg.flat_first's multistart (W1's D3 settings), returning every local minimum (value, unit vector)."""
    fv = gr.FastVS(S, c)
    rng = np.random.default_rng(seed)
    starts = list(S.sp.values()) + list(gr.sigma_starts(S).values()) + [rng.normal(size=C.n) for _ in range(nrand)]
    return gr.sphere_min_lbfgs(fv, np.array(starts), gtol=1e-10, ftol=1e-14)


def W_coef(c):
    lam = float(c @ VN)
    return c - 4.0 * lam * CN, lam


def depth_scan(c, g, fam, r, nt=31):
    out = []
    gg = {0: g['4'], 1: g['L'], 2: g['R']}
    Kc = 1 / (64 * math.pi ** 2)
    for t in np.linspace(0, math.pi / 2, nt):
        x = math.cos(t) * n + math.sin(t) * r
        Hs = np.tensordot(c, np.array(B.hess(x)), axes=1); ms = np.linalg.eigvalsh(Hs)
        MV = np.linalg.eigvalsh(C.mass2(x, gg))
        mf = []
        for cp in fam:
            MF = sum(cp[s] * S.M.ys[s](x) for s in S.names)
            mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)
        mf = np.array(mf)

        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-14]
            return mult * np.sum(m2 ** 2), mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
        bS, aS = part(ms, 1.5, 1); bV, aV = part(MV, 5 / 6, 3); bF, aF = part(mf, 1.5, -2)
        A = Kc * (aS + aV + aF); Bc = Kc * (bS + bV + bF)
        lam = float(c @ B.val(x))
        D = -(Bc / 2) * math.exp(-2 * (lam + A) / Bc - 1) if Bc > 0 else float('-inf')
        out.append(dict(t=float(t), A=float(A), B=float(Bc), lam=lam, D=D))
    return out


def stage2(i):
    t0 = time.time()
    sols = load_solutions()
    sol = pick(sols, i); rec = sol['rec']
    st, lN = setting_of(sol)
    print(f'K-S1 stage 2, solution {i}: {sol["src"]} tb {rec["tanb"]} sig {rec["sig"]} y {rec["y"]:.6f} s {rec["s"]:.6f}'
          f' Lb {rec["Lb"]:.6e} cfg {rec["cfg"]} lN {lN}', flush=True)
    ev = G.Evaluator(hs)
    rr = ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
    assert rr['adm'], 'solution not admissible on recomputation'
    gw = rr['gw']; c_e = np.array(gw['c_e'], float); c_m = np.array(rr['c_m'], float); bl = rr['bl']
    beta = rec['beta']; d = np.array(rec['d'], float)
    LS, u0 = G.light_from(hs, bl, d, beta, rec['y'], rec['s'])
    h = LS['h']; r = H.real_dir(h)
    out = dict(i=i, src=sol['src'], rec_point=rec.get('point'), tanb=rec['tanb'], sig=rec['sig'], conv=gw['conv'],
               mu_e=gw['mu_e'], mend=st.mend, B=gw['B'], v=gw['v'], MWR=gw['MWR'])
    # controls
    (lD, Kp, Lh), pres = H.plane(c_m, r)
    m = rec.get('match') or {}
    ctrl = dict(h_vs_record=float(np.linalg.norm(h - h_of(rec))), Lam_h=Lh, K_plane=Kp,
                Lam_h_rec=m.get('Lam_h'), K_plane_rec=m.get('K_plane'))
    if m.get('Lam_h') is not None:
        ctrl['Lam_h_rel'] = abs(Lh - m['Lam_h']) / abs(m['Lam_h'])
        ctrl['K_plane_rel'] = abs(Kp - m['K_plane']) / abs(m['K_plane'])
    cW, lam_e = W_coef(c_e)
    pol0 = sphere_min(cW)
    ctrl['B1_W_min'] = float(pol0[0][0]); ctrl['B1_W_min_info'] = gr.orbit_info_S(S, pol0[0][1])
    out['controls'] = ctrl
    print('controls:', json.dumps(clean(ctrl)), flush=True)
    # the cone conditions, reduced
    M = cond_matrix(r)
    U, sv, Vt = np.linalg.svd(M, full_matrices=False)
    k = int((sv > RANK_TOL * sv[0]).sum())
    Aeq_cone = Vt[:k]
    out['r_C'] = k
    out['cone_violation_at_ce'] = float(np.linalg.norm(M @ c_e))
    rng = np.random.default_rng(64)
    probes = [p / np.linalg.norm(p) for p in rng.normal(size=(64, C.n))]
    Vprobe = np.array([B.val(p) for p in probes])
    w = np.sqrt((Vprobe ** 2).mean(axis=0)); w[w == 0] = 1.0
    nb = len(c_e)
    cuts = []
    status = 'UNDECIDED'
    history = []
    c_new = None
    for it in range(40):
        # LP in (p, q) >= 0, delta = p - q
        cobj = np.concatenate([w, w])
        Aeq = np.vstack([np.hstack([Aeq_cone, -Aeq_cone]), np.hstack([VN, -VN])[None, :]])
        beq = np.concatenate([-(Aeq_cone @ c_e), [0.0]])
        if cuts:
            Wk = np.array([B.val(x) - VN for x in cuts])                 # W(n_k) = c . (val(n_k) - val(n))
            Aub = np.hstack([-Wk, Wk]); bub = Wk @ c_e - 1e-7
        else:
            Aub = None; bub = None
        lp = linprog(cobj, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=(0, None), method='highs')
        if lp.status == 2:
            status = 'INFEASIBLE'; history.append(dict(it=it, lp='infeasible', ncuts=len(cuts))); break
        if lp.status != 0:
            status = 'UNDECIDED'; history.append(dict(it=it, lp=f'status {lp.status}: {lp.message}', ncuts=len(cuts)))
            break
        delta = lp.x[:nb] - lp.x[nb:]
        c_new = c_e + delta
        cWn, lam_n = W_coef(c_new)
        pol = sphere_min(cWn)
        vmin = float(pol[0][0])
        new = []
        for val_, x in pol:                    # D1: every violating minimiser is a cut unless it repeats one
            if val_ < -1e-9:
                if all(abs(float(x @ y)) < 1 - 1e-9 for y in cuts + new):
                    new.append(x)
        size = float((w * np.abs(delta)).sum() / (w * np.abs(c_e)).sum())
        cone_res = float(np.linalg.norm(M @ c_new) / max(np.linalg.norm(M @ c_e), 1e-300))
        info0 = gr.orbit_info_S(S, pol[0][1])
        history.append(dict(it=it, minW=vmin, n_new_cuts=len(new), size=size, cone_res=cone_res, min_info=info0,
                            lam_D5=lam_n, sec=round(time.time() - t0, 1)))
        print(f'it {it:2d}: minW {vmin:+.3e}  new cuts {len(new)}  |delta|/|c| {size:.3e}  cone residual {cone_res:.1e}'
              f'  min at R {info0["normR"]:.3f} L {info0["normL"]:.3f} P {info0["normP"]:.3f} S {info0["normS"]:.3f}'
              f'  ({round(time.time() - t0)} s)', flush=True)
        if vmin >= -1e-9:                      # D1: the protocol's definition
            status = 'FEASIBLE'
            near0 = [(float(v_), gr.orbit_info_S(S, x)) for v_, x in pol if v_ < 1e-8]
            out['flat_minimisers'] = near0
            break
        if not new:                            # cannot happen while the LP holds W >= 1e-7 at the cuts
            status = 'UNDECIDED'
            history[-1]['note'] = 'violating minima repeat existing cuts'
            break
        cuts.extend(new)
    out['stage2'] = dict(status=status, history=history, ncuts=len(cuts),
                         cut_info=[gr.orbit_info_S(S, x) for x in cuts])
    print('Stage 2:', status, flush=True)
    if status == 'FEASIBLE' and c_new is not None:
        delta = c_new - c_e
        out['delta_size'] = float((w * np.abs(delta)).sum() / (w * np.abs(c_e)).sum())
        g_e, fam_e = hs.unpack(rr['su'].sol(gw['t_e']))
        A2, B2, parts = S.cw_AB(c_new, g_e, fam_e)
        out['B_deformed'] = float(B2); out['A_deformed'] = float(A2)
        sc = depth_scan(c_new, g_e, fam_e, r)
        Ds = [z['D'] for z in sc]
        kmin = int(np.argmin(Ds))
        out['stage3a'] = dict(scan=sc, deepest_t=sc[kmin]['t'], D5_wins=bool(kmin == 0),
                              D_ratio_end_over_D5=float(Ds[-1] / Ds[0]) if Ds[0] != 0 else None)
        print(f'Stage 3a: deepest at t = {sc[kmin]["t"]:.3f} ({"D5-WINS" if kmin == 0 else "CONE-LOST"});'
              f' D(pi/2)/D(0) = {out["stage3a"]["D_ratio_end_over_D5"]}', flush=True)
        # Stage 3(b): matching indication with c_m + delta
        try:
            cmn = c_m + delta
            bln = hs.blocks(cmn)
            LSn, u0n = G.light_from(hs, bln, d, beta, rec['y'], rec['s'])
            hn = LSn['h']; rn = H.real_dir(hn); En = LSn['M4'][:2, 2:]
            (lDn, Kpn, Lhn), _ = H.plane(cmn, rn)
            hbd = float(np.real(hn.conj() @ np.block([[bln['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), bln['Md']]]) @ hn))
            Kf = Kpn + (LSn['lam'] - hbd) / 2
            tm = math.log(st.mend)
            g_m, fam_m = hs.unpack(rr['su'].sol(tm))
            Am, Bm, _ = S.cw_AB(cmn, g_m, fam_m)
            lamD = float(cmn @ S.vD5)
            vv = math.exp(tm - (lamD + Am) / (2 * Bm) - 0.25) if Bm > 0 else None
            two = 4 * (Lhn - Kf * Kf / (4 * Bm))
            dl_mf, mfmin, _ = G.tree_multifield_E(hs, cmn, rn, LSn['lam'], hs.E_hess(En))
            V1, hmin = G.V1_heavy_E(hs, cmn, g_m, fam_m, vv, rn, LSn['lam'], st.mend, En)
            a4, sp = G.L.GLH.quartic_coef(V1, vv)
            lam = two + dl_mf + 4 * a4
            Mh, lMt = G.Mh_of_at(lam, st.mend)
            out['stage3b'] = dict(Lam_h=Lhn, K_plane=Kpn, K=Kf, lam_h=LSn['lam'], Enorm=LSn['Enorm'], B=Bm, v=vv,
                                  two_field=two, dl_mf=dl_mf, dl_1loop=4 * a4, dl_1loop_spread=4 * sp, lam_mR=lam,
                                  Mh=Mh, h_overlap=float(abs(hn.conj() @ h)), heavy_min=hmin, mf_heavy_min=mfmin)
            print('Stage 3b:', json.dumps(clean(out['stage3b'])), flush=True)
        except Exception as exc:                                     # reported, not hidden
            out['stage3b'] = dict(error=repr(exc))
            print('Stage 3b error:', repr(exc), flush=True)
    out['sec'] = round(time.time() - t0, 1)
    (HERE / 'out' / f'ks1_stage2_{i}.json').write_text(json.dumps(clean(out), indent=1), encoding='utf-8')
    print('done', out['sec'], 's')


if __name__ == '__main__':
    if sys.argv[1] == 'stage1':
        stage1()
    elif sys.argv[1] == 'stage2':
        stage2(int(sys.argv[2]))
