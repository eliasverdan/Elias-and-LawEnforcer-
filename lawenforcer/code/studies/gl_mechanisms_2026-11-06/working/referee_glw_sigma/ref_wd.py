"""Referee check of W-D (thresholds) and of W-E at the self-consistent points Lambda_b^sc, with the referee's own code.
Part SC (set 'sc'): for the F(0.8) R3 combos at GL-W's Lambda_b^sc: own GW point in the extended convention at m_R, own
  heavy spectrum (own embedding, own light doublet), own Hall matching -> m_R(own); own rematch at mu_m = m_R(own) (the
  record's SM couplings, the fit re-solved with y_t(mu_m), up-run from mu_m with GL-S's running) -> rho'; then W-E's
  two-field test, the full-field tree check and the one-loop plane at the rematched point (couplings at mu_m).
Part TH (set 'th'): own thresholds at window centres (D vector, m_R(own), u_match) against GL-W's records.
Usage: python ref_wd.py <set> > ref_wd_<set>_output.txt ; appends ref_wd_<set>.jsonl"""
import sys, math, json, time, glob
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq
import ref_lib as R
import glc_thresholds as GT                     # the record's SM running (Buttazzo inputs) only: GT.sm_solution()
from fields import SU4, SU2                      # W1's generator matrices (for the adjoint action of the vectors)

SET = sys.argv[1] if len(sys.argv) > 1 else 'sc'
GLW = R.GLMDIR / 'glw'
WIN = json.load(open(GLW / 'glw_windows.json'))
THR = {}
for f in glob.glob(str(GLW / 'glw_thr_out' / 'worker*.json')):
    for c in json.load(open(f))['combos']:
        THR[(tuple(c['case']), c['fit'])] = c
M = R.Model()
SM = GT.sm_solution()
fout = open(R.HERE / f'ref_wd_{SET}.jsonl', 'a', encoding='utf-8')

# ---------------- adjoint action (own) for the vector thresholds
def structure(gens):
    n = len(gens); f = np.zeros((n, n, n))
    for a in range(n):
        for b in range(n):
            Cm = gens[a] @ gens[b] - gens[b] @ gens[a]          # = i f_abc T_c, tr T_c T_d = delta/2
            for c in range(n):
                f[a, b, c] = (2 * np.trace(Cm @ gens[c]) / 1j).real
    return f
F4, F2 = structure(SU4), structure(SU2)
AD = np.zeros((21, 21, 21))                                      # ad(T_A)_{BC} = f_{ABC}
AD[:15, :15, :15] = F4; AD[15:18, 15:18, 15:18] = F2; AD[18:, 18:, 18:] = F2
ad3 = np.einsum('aA,ABC->aBC', M.su3_coef, AD[:15, :15, :15])
ad3 = np.array([np.pad(x, ((0, 6), (0, 6))) for x in ad3])
adL = AD[15:18]; adY = np.einsum('A,ABC->BC', M.y_coef, AD)
C3a = -np.einsum('aij,ajk->ik', ad3, ad3); CLa = -np.einsum('aij,ajk->ik', adL, adL); CYa = -adY @ adY


def vec_T(V):
    return np.array([3 / 5 * np.trace(V.T @ CYa @ V), np.trace(V.T @ CLa @ V) / 3, np.trace(V.T @ C3a @ V) / 8])


def spectrum(c, g, v, E_light, rtol=1e-7):
    n = M.nD5; C = M.C
    Vpp = np.tensordot(c, M.H_D5, axes=1); M2 = v * v * 0.5 * (Vpp + Vpp.T)
    Gs = np.array([t @ n for t in C.t]).T
    U, s, _ = np.linalg.svd(Gs, full_matrices=False); Gb = U[:, s > 1e-9 * s.max()]
    Q, _ = np.linalg.qr(np.concatenate([Gb, n[:, None], E_light], axis=1))
    Pc = np.eye(C.n) - Q @ Q.T
    w, Uc = np.linalg.eigh(0.5 * (Pc + Pc.T)); Bc = Uc[:, w > 0.5]
    ev, evec = np.linalg.eigh(Bc.T @ M2 @ Bc)
    gv = {0: g['4'], 1: g['L'], 2: g['R']}
    MV2 = C.mass2(v * n, gv); wv, Uv = np.linalg.eigh(MV2)
    MWR = M.mwr(v, g)
    cl = []; i = 0
    while i < len(ev):
        j = i + 1
        while j < len(ev) and abs(ev[j] - ev[i]) <= rtol * abs(ev[i]) + 1e-14 * MWR ** 2:
            j += 1
        Vs = Bc @ evec[:, i:j]
        cl.append(dict(m2=float(ev[i:j].mean()), dim=j - i, b=M.b_of(Vs)))
        i = j
    vc = []; i = 0
    while i < len(wv):
        j = i + 1
        while j < len(wv) and abs(wv[j] - wv[i]) <= 1e-8 * max(abs(wv[i]), 1e-30 * MWR ** 2) + 1e-12 * MWR ** 2:
            j += 1
        if wv[i] > 1e-10 * wv.max():
            Vs = Uv[:, i:j]
            vc.append(dict(m2=float(wv[i:j].mean()), dim=j - i, T=vec_T(Vs)))
        i = j
    return dict(clusters=cl, vectors=vc, MWR=MWR, ngold=int(Gb.shape[1]), nheavy=int(Bc.shape[1]))


def D_of(sp, ln_kappa=0.0):
    MWR = sp['MWR']; D = np.zeros(3)
    for e in sp['clusters']:
        D += -e['b'] / (2 * R.PI) * (0.5 * math.log(e['m2'] / MWR ** 2) - ln_kappa)
    for e in sp['vectors']:
        D += -e['T'] / (12 * R.PI) * (1 - 21 * (0.5 * math.log(e['m2'] / MWR ** 2) - ln_kappa))
    return D


def mR_from_D(D, ln_kappa=0.0):
    def f(t):
        a = 4 * R.PI / SM.sol(t)[:3] ** 2
        return (a[0] - D[0]) - 0.6 * (a[1] - D[1]) - 0.4 * (a[2] - D[2])
    tR = brentq(f, math.log(1e11), math.log(1e16), xtol=1e-13)
    a = 4 * R.PI / SM.sol(tR)[:3] ** 2
    return dict(MWR=math.exp(tR - ln_kappa), mu=math.exp(tR), g4=math.sqrt(4 * R.PI / (a[2] - D[2])),
                gL=math.sqrt(4 * R.PI / (a[1] - D[1])), yt=float(SM.sol(tR)[3]))


def own_threshold(G, label=''):
    sec = M.sectors(G['c'])
    sp = spectrum(G['c'], G['g'], G['v'], sec['E'])
    D = D_of(sp)
    r = mR_from_D(D)
    rk = [mR_from_D(D_of(sp, math.log(k)), math.log(k)) for k in (0.5, 2.0)]
    u_match = max(abs(math.log(x['MWR'] / r['MWR'])) for x in rk)
    dbl = [e for e in sp['clusters'] if np.allclose(e['b'] / (e['dim'] / 4), [0.1, 1 / 6, 0.0], atol=1e-9)]
    pc_dbl = max((abs(e['b'][0] - 0.6 * e['b'][1] - 0.4 * e['b'][2]) for e in dbl), default=None)
    vecs = [(round(math.sqrt(e['m2']) / sp['MWR'], 6), e['dim'], [round(x, 6) for x in e['T']]) for e in sp['vectors']]
    return sec, sp, D, r, u_match, dict(n_doublet_clusters=len(dbl), max_parity_comb_doublets=pc_dbl, vectors=vecs,
                                         ngold=sp['ngold'], nheavy=sp['nheavy'],
                                         min_m_over_MWR=min(math.sqrt(e['m2']) / sp['MWR'] for e in sp['clusters']))


if SET == 'sc':
    todo = [([1e-5, 'H'], 'F:0.8'), ([0.5681, 'D'], 'F:0.8'), ([0.5681, 'S'], 'F:0.8')]
    for case, flab in todo:
        t0 = time.time()
        rec = THR[(tuple(case), flab)]; s = rec['sc']; Lsc = s['Lb']
        ft = R.fit(flab)
        su = M.up(case[0], case[1], ft, 3e16)
        sd = M.down(su, 1e4, Lsc)
        G = M.gw(su, sd)
        sec, sp, D, r, um, info = own_threshold(G)
        print(f"== ({case[0]:g}, {case[1]}) {flab} at GL-W's Lambda_b^sc {Lsc:.6e}: first GW point crossing {G['crossing']}, "
              f"M_WR {G['MWR']:.6e}; own m_R(own) {r['MWR']:.6e} (GL-W {s['mR_own']:.6e}); D {np.round(D, 6).tolist()} "
              f"(GL-W {np.round(s['D'], 6).tolist()}); g4 {r['g4']:.6f} gL {r['gL']:.6f} yt {r['yt']:.6f} (GL-W {s['g4_match']:.6f} "
              f"{s['gL_match']:.6f} {s['yt_match']:.6f}); doublet clusters {info['n_doublet_clusters']} max parity comb "
              f"{info['max_parity_comb_doublets']:.1e}; vectors {info['vectors']} [{time.time() - t0:.0f} s]", flush=True)
        # rematch at mu_m
        mu_m = r['mu']
        ftm = R.fit(flab, yt=r['yt'])
        su1 = M.up(case[0], case[1], ftm, max(Lsc * 1.5, 5e16), g0={'4': r['g4'], 'L': r['gL'], 'R': r['gL']}, mR=mu_m)
        sd1 = M.down(su1, 1e4, Lsc, mend=mu_m)
        G1 = M.gw(su1, sd1, mend=mu_m)
        rho = G1['MWR'] / r['MWR']
        print(f"   rematch at mu_m {mu_m:.6e}: crossing' {G1['crossing']}, lambda_D5(mu_m) {G1['lam']:+.5f}, B' {G1['B']:.6f} "
              f"(GL-W {s['B_re']:.6f}), M_WR' {G1['MWR']:.6e} (GL-W {s['MWR_re']:.6e}), rho' {rho:.5f} (GL-W {s['rho_re']:.5f}) "
              f"[{time.time() - t0:.0f} s]", flush=True)
        out = dict(case=case, fit=flab, Lsc=Lsc, mR_own=r['MWR'], D=D.tolist(), g4=r['g4'], gL=r['gL'], yt=r['yt'],
                   MWR_re=G1['MWR'], rho_re=rho, B_re=G1['B'], lam_mu_m=G1['lam'], v_re=G1['v'])
        # W-E at the rematched point (couplings at mu_m; extended convention)
        c1, g1, fam1 = G1['c'], G1['g'], G1['fam']
        sec1 = M.sectors(c1)
        p, pres = M.plane_poly(c1, sec1['nh'])
        K, Lh = float(p[2]), float(p[4])
        tf = R.two_field_min(G1['B'], K, Lh)
        print(f"   W-E at the rematched point: light {sec1['which']} (Phi/Sigma {sec1['frac_phi']:.4f}/{sec1['frac_sig']:.4f}); "
              f"lam_up {sec1['lam_up']:.5f} lam_dn {sec1['lam_dn']:.5f}; Delta_iv {sec1['Delta_iv']:+.5f}; V_4 on the plane: a^4 "
              f"{p[0]:+.5f} (= lambda_D5(mu_m)), K {K:.5f}, Lam_h {Lh:.5f}, odd {p[1]:+.1e}/{p[3]:+.1e}; two-field: min a "
              f"{tf['a_min']:.4f} b {tf['b_min']:.4f} V {tf['V_min']:+.6f} vs D5 {tf['V_D5']:+.6f}; b-axis {tf['V_axis']:+.6f}; local "
              f"{tf['local']:+.5f}; STABLE {tf['D5_global']}", flush=True)
        out['WE'] = dict(which=sec1['which'], K=K, Lam_h=Lh, poly=p.tolist(), two_field=tf, Delta_iv=sec1['Delta_iv'],
                         Delta_ii=sec1['Delta_ii'], frac_phi=sec1['frac_phi'])
        tc = R.tree_check(M, c1, sec1['E'], K)
        print(f"   tree full-field at the rematched point: F_min {tc['F_min']:+.6f} (Basis {tc['F_min_Basis']:+.6f}) vs pure doublet "
              f"{-K * K / (4 * Lh):+.6f} and D5 {-G1['B'] / 2:+.6f}; doublet fraction {tc['doublet_fraction']:.4f}", flush=True)
        out['WE']['tree'] = tc
        pl = R.Plane1L(M, c1, g1, fam1, sec1['nh'], sec1['E'], G1['v'], G1['mu'])
        a_t, V_t = pl.d5_min(K)
        Kd, a0, V0, hist = pl.tune(K)
        gs = pl.global_scan(Kd)
        D5g = bool(gs['V'] >= V0 - 1e-9 and abs(gs['a'] - a0) < 2e-2 and gs['b'] < 2e-2)
        print(f"   one loop (plane, mu = mu_m): D5 with tree tuning a {a_t:.4f} V {V_t:+.6f}; tuned Kd {Kd:.6f} (K {K:.6f}); D5 a "
              f"{a0:.4f} V {V0:+.6f}; b-axis V {gs['b_axis_V']:+.6f} at b {gs['b_axis_b']:.4f}; global a {gs['a']:.4f} b {gs['b']:.4f} "
              f"V {gs['V']:+.6f}; D5 global {D5g}", flush=True)
        out['WE']['oneloop'] = dict(Kd=Kd, a0=a0, V0=V0, scan=gs, D5_global=D5g, V_D5_treeKd=V_t, hess_check=pl.hess_check)
        out['sec'] = round(time.time() - t0, 1)
        fout.write(json.dumps(out, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o)) + '\n'); fout.flush()
        print(f"   done in {out['sec']:.0f} s", flush=True)

if SET == 'th':
    todo = [([0.5681, 'D'], 'F:0.8', 'L_c'), ([1e-5, 'H'], 'F:0.5', 'L_c'), ([0.5681, 'S'], 'F:0.5', 'L_c'),
            ([0.5681, 'D'], "F':0.5", 'L_lo_M1')]
    for case, flab, nm in todo:
        t0 = time.time()
        rec = THR[(tuple(case), flab)]
        pt = [p for p in rec['points'] if p['name'] == nm][0]
        Lb = pt['Lb']
        ft = R.fit(flab)
        su = M.up(case[0], case[1], ft, 3e16)
        sd = M.down(su, 1e4, Lb)
        G = M.gw(su, sd)
        sec, sp, D, r, um, info = own_threshold(G)
        dD = D[0] - 0.6 * D[1] - 0.4 * D[2]; dDg = pt['D'][0] - 0.6 * pt['D'][1] - 0.4 * pt['D'][2]
        print(f"== ({case[0]:g}, {case[1]}) {flab} {nm} Lb {Lb:.6e}: M_WR {G['MWR']:.6e} (GL-W {pt['MWR']:.6e}); light {sec['which']} "
              f"(GL-W {pt['light']}); m_R(own) {r['MWR']:.6e} = {r['MWR'] / R.MR:.5f} m_R (GL-W {pt['mR_own']:.6e} = "
              f"{pt['mR_own_ratio']:.5f}); D {np.round(D, 6).tolist()} (GL-W {np.round(pt['D'], 6).tolist()}); parity combination "
              f"{dD:.6f} (GL-W {dDg:.6f}); u_match {um:.6f} (GL-W {pt.get('u_match', float('nan')):.6f}); heavy dims {info['nheavy']}, "
              f"Goldstones {info['ngold']}; doublet clusters {info['n_doublet_clusters']} (max parity comb "
              f"{info['max_parity_comb_doublets']:.1e}); lightest heavy {info['min_m_over_MWR']:.4f} M_WR; vectors {info['vectors']} "
              f"[{time.time() - t0:.0f} s]", flush=True)
        out = dict(case=case, fit=flab, name=nm, Lb=Lb, MWR=G['MWR'], mR_own=r['MWR'], D=D.tolist(), u_match=um, info=info,
                   clusters=[dict(m=math.sqrt(e['m2']) / sp['MWR'], dim=e['dim'], b=e['b'].tolist()) for e in sp['clusters']])
        fout.write(json.dumps(out, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o)) + '\n'); fout.flush()
print('ALL DONE', flush=True)
