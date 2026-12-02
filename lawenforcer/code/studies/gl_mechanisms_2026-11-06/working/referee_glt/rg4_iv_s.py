"""Referee checks 6 and 7 (GL-T), with the referee's own code (rg_lib).
(7) (iv): Delta_iv = lambda_col - lambda_light at m_R, tree and with the finite CW parts: d^2/dt^2 of the full one-loop
    potential of all 248 scalars (untuned, as GL-HS's iv_at), the vectors and the fermions along the lowest coloured
    state and along the light state, at phi = v n_D5. The P1 common mass term enters the scalar masses as -2 mu2:
    mu2 = the one-loop value (GL-T), 0 (the GW masses) and the tree value 2 lam_D5 v^2 (sign robustness).
(6) S1-S3 at window solutions: the light state, E, the eigenvalues of M4, the y_t, y_b, y_tau residuals, and the up/down
    level structure at the smallest-margin solution (f = 1e-5, tan b 0.02).
Usage: python rg4_iv_s.py"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import rg_lib as R

Mo = R.Model(); S = Mo.S; C = Mo.C
recs = []
for f in ('SCAN_w0.jsonl', 'SCAN_w1.jsonl', 'REFINE_w1.jsonl'):
    recs += [json.loads(l) for l in open(R.GLMF / 'glt' / 'out' / f, encoding='utf-8') if l.strip()]


def find(key, LbmR, sig, tb):
    return [r for r in recs if r.get('kind') == 'solution' and r['key'] == key and abs(r['Lb'] / R.MR - LbmR) < 3e-3
            and r['sig'] == sig and r.get('tb_grid') == tb and r.get('self_consistent') and 'iv' in r][0]


def zdir(z):
    r = np.zeros(Mo.N)
    for k in range(64):
        r[S.xi[k]] = z[k].real; r[S.yi[k]] = z[k].imag
    return r / np.linalg.norm(r)


def iv_own(P, m, h=0.01):
    # tree part
    col = {}
    for nm in ('LQ1_a0', 'LQ1_a1', 'LQ2_a0', 'LQ2_a1', 'oct_a0', 'oct_a1'):
        Q = S.sec[nm]; w, U = np.linalg.eigh(Q.conj().T @ P.Mh @ Q); col[nm] = (float(w[0]), Q @ U[:, 0])
    kc = min(col, key=lambda k: col[k][0]); lam_col, ucol = col[kc]
    lam_light = float(P.L['w4'][0])
    U4 = np.linalg.eigh(P.L['M4'])[1]
    ec = zdir(ucol); el = R.real_dir(Mo, U4[:, 0])
    lnfac = math.log(P.v ** 2 / P.mu ** 2)
    n = Mo.n

    def d2_along(e):
        He = Mo.Hq(P.c, e); Hne = 0.5 * (Mo.Hq(P.c, n + e) - P.Hn - He)
        def V1(t):
            phi = n + t * e
            Hs = P.Hn + t * t * He + 2 * t * Hne
            ms = np.linalg.eigvalsh(Hs - 2 * m * np.eye(Mo.N))
            mv = np.linalg.eigvalsh(C.mass2(phi, P.gg))
            mf = []
            for cp in P.fam:
                MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names); mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)
            return R.K64 * (R.fCW(ms, lnfac, 1.5) + 3 * R.fCW(mv, lnfac, 5 / 6) - 2 * R.fCW(np.array(mf), lnfac, 1.5))
        f0 = V1(0.0)
        sd = lambda hh: (V1(hh) - 2 * f0 + V1(-hh)) / hh ** 2
        a, b, c4 = sd(h), sd(2 * h), sd(0.5 * h)
        return (4 * a - b) / 3, (4 * c4 - a) / 3
    dcol, dcol_b = d2_along(ec); dl, dl_b = d2_along(el)
    return dict(sector=kc, lam_col=lam_col, lam_light=lam_light, tree=lam_col - lam_light, dcol=dcol, dlight=dl,
                CW=(lam_col + dcol) - (lam_light + dl), CW_halfstep=(lam_col + dcol_b) - (lam_light + dl_b))


out = {}
print('(7) (iv) at window solutions', flush=True)
for lab, key, LbmR, sig, tb in (('example (0.4, D) 7.139, +, tb 0.5', '0.4D_mR', 7.139, 1, 0.5),
                                ('smallest window Delta_iv (0.5681, D) 7.727, +, tb 0.5', '0.5681D_mR', 7.727, 1, 0.5),
                                ('(1e-5, H) 5.744, -, tb 0.02', '1e-05H_mR', 5.744, -1, 0.02)):
    rec = find(key, LbmR, sig, tb)
    t0 = time.time()
    P = R.P1Point(Mo, key, rec['Lb'], rec['y'], rec['s'], sig)
    m1 = rec['vac']['mu2'] / rec['v'] ** 2
    res = {}
    for nm, m in (('one-loop mu2 (GL-T)', m1), ('mu2 = 0', 0.0), ('tree mu2', 2 * P.lD)):
        res[nm] = iv_own(P, m)
    ivr = rec['iv']
    print(f'{lab}: record tree {ivr["Delta_iv_tree"]:+.6f} CW {ivr["Delta_iv_CW"]:+.6f} (dcol {ivr["dcol"]:+.6f}, dlight {ivr["dlight"]:+.6f}, '
          f'sector {ivr["col_sector"]})', flush=True)
    for nm, v in res.items():
        print(f'   own, {nm}: sector {v["sector"]} tree {v["tree"]:+.6f} dcol {v["dcol"]:+.6f} dlight {v["dlight"]:+.6f} CW {v["CW"]:+.6f} '
              f'(half step {v["CW_halfstep"]:+.6f})', flush=True)
    print(f'   ({time.time() - t0:.0f} s)', flush=True)
    out[lab] = dict(record=ivr, own=res)

print('(6) S1-S3 with own code', flush=True)
for lab, key, LbmR, sig, tb in (('example (0.4, D) 7.139, +, tb 0.5', '0.4D_mR', 7.139, 1, 0.5),
                                ('(1e-5, H) 5.744, +, tb 0.3', '1e-05H_mR', 5.744, 1, 0.3),
                                ('(1e-5, H) 5.744, +, tb 0.02 (smallest margin)', '1e-05H_mR', 5.744, 1, 0.02)):
    rec = find(key, LbmR, sig, tb)
    p = Mo.point(key, rec['Lb'], rec['y'], rec['s'])
    Mu, Md, Mh, Vpp = R.blocks(Mo, p['c'])
    L = R.light_state(Mu, Md, rec['y'], rec['s'], sig)
    wu = np.linalg.eigvalsh(Mu); wd = np.linalg.eigvalsh(Md)
    print(f'{lab}: own lam_h {L["lam"]:.10f} (record {rec["lam_h"]:.10f}); |E| {L["Enorm"]:.4e} (record {rec["Enorm"]:.4e}; S2 cap 0.01); '
          f'M4 eig {np.round(L["w4"], 9).tolist()}; lowest {L["lowest"]}; gap to the next {L["gap"]:.3e}; GL-HS margin {L["S1_margin_GLHS"]:.3e} '
          f'(record {rec["S1_margin"]:.3e})', flush=True)
    print(f'   R_G {L["RG"]:.2e}, y_b err {L["yb_err"]:.2e}, y_tau err {L["ytau_err"]:.2e}; tan b {L["tb"]:.6f}; up levels {np.round(wu, 10).tolist()} '
          f'down levels {np.round(wd, 10).tolist()}; wu0 - wd0 {wu[0] - wd[0]:.3e}; sigma_u {L["u0"][1] ** 2:.3e}', flush=True)
    out[lab] = dict(lam=L['lam'], Enorm=L['Enorm'], w4=L['w4'].tolist(), gap=L['gap'], margin=L['S1_margin_GLHS'], RG=L['RG'],
                    yb_err=L['yb_err'], ytau_err=L['ytau_err'], wu=wu.tolist(), wd=wd.tolist())

# the one-loop (heavy-loop) neutral doublet mass matrix at the smallest-margin window solution, against its S1 margin
print('(6b) one-loop doublet shift at the smallest-margin window solution', flush=True)
rec = find('1e-05H_mR', 5.744, 1, 0.02)
P = R.P1Point(Mo, '1e-05H_mR', rec['Lb'], rec['y'], rec['s'], 1)
HS_ = R.HeavySplit(P)
ray = R.solve_mu2(P, HS_, selfcons=True, mode='full')
m4 = ray['m']; D = Mo.DOUB; nD = len(D); xi = S.xi
NEU = [xi[0], xi[60], xi[3], xi[63]]; pos = [D.index(i) for i in NEU]


def W_at(x):
    phi = Mo.n.copy(); phi[D] += x
    Hs = Mo.Hq(P.c, phi) + float(phi @ (Mo.PR * phi)) * P.E1
    Hs = Hs.copy(); Hs[np.diag_indices_from(Hs)] += -2 * m4 + (2 * m4 - P.lam_h) * Mo.PD
    w, V = np.linalg.eigh(Hs)
    ovl = np.sum((HS_.zero.T @ V) ** 2, axis=0); heavy = np.argsort(-ovl)[HS_.nlight:]
    lnfac = math.log(P.v ** 2 / P.mu ** 2)
    mv, _, _ = R.HeavySplit.pick_heavy(C.mass2(phi, P.gg), HS_.Qv)
    return R.K64 * (R.fCW(w[heavy], lnfac, 1.5) + 3 * R.fCW(mv, lnfac, 5 / 6))          # no heavy fermions at f = 1e-5
hstep = 1e-3; W0 = W_at(np.zeros(nD)); Hm = np.zeros((4, 4))
for i in range(4):
    ei = np.eye(nD)[pos[i]] * hstep
    Hm[i, i] = (W_at(ei) - 2 * W0 + W_at(-ei)) / hstep ** 2
    for j in range(i + 1, 4):
        ej = np.eye(nD)[pos[j]] * hstep
        Hm[i, j] = Hm[j, i] = (W_at(ei + ej) - W_at(ei - ej) - W_at(-ei + ej) + W_at(-ei - ej)) / (4 * hstep ** 2)
Mt = P.hess_tree(1.0, 0.0, m4)[np.ix_(NEU, NEU)]
w_t = np.linalg.eigvalsh(Mt); w_1, U_1 = np.linalg.eigh(Mt + Hm)
hvec = P.rdir[NEU] / np.linalg.norm(P.rdir[NEU])
print(f'   S1 margin (record) {rec["S1_margin"]:.3e}; tree tuned levels {np.round(w_t, 9).tolist()}', flush=True)
print(f'   one-loop shift diag (up Phi, up Sigma, down Phi, down Sigma) {np.round(np.diag(Hm), 7).tolist()}; up-down Phi '
      f'{Hm[0, 0] - Hm[2, 2]:+.2e}, up-down Sigma {Hm[1, 1] - Hm[3, 3]:+.2e}', flush=True)
print(f'   tree + one loop, re-tuned: {np.round(w_1 - w_1[0], 7).tolist()}; overlap of the new lowest state with h {float((U_1[:, 0] @ hvec) ** 2):.6f}', flush=True)
out['doublet_1loop_tb002'] = dict(margin=rec['S1_margin'], tree=w_t.tolist(), shift=Hm.tolist(), retuned=(w_1 - w_1[0]).tolist(),
                                  overlap=float((U_1[:, 0] @ hvec) ** 2))
json.dump(R.G.clean(out), open(HERE / 'rg4_iv_s.json', 'w'), indent=1)
print('done', flush=True)
