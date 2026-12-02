"""Item 9 (continued): (iv) at the C1-C3 E-4 records with the referee's own code: lam_col from the full real
coloured Hessian (holomorphic parts included) and from the Hermitian sector blocks only (GL-HS's iv_at), lam_light the
lowest M4 state (E from c_e), CW parts by second derivatives of the full untuned one-loop potential at mu* (units mu* = 1).
Usage: python rb7c_iv_e4.py -> rb7c_iv_e4.jsonl"""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import rb_lib as R

HERE = pathlib.Path(__file__).resolve().parent
OUT = R.GLMF / 'gleb' / 'out'
S = R.build_model(); ix = R.Idx(S.C); be = R.Beta(S)
fo = HERE / 'rb7c_iv_e4.jsonl'
done = set()
if fo.exists():
    for l in open(fo):
        d = json.loads(l); done.add((d['P'], d['kind'], round(d['tb_target'], 8)))
xS, yS = ix.xS, ix.yS
cc = [k for k in range(60) if k not in (56, 57, 58, 59)]
Xi = [xS[k] for k in cc]; Yi = [yS[k] for k in cc]


def d2dir(c_e, g_e, fam_e, vr, e, hs=(0.02, 0.01)):
    Hn = np.tensordot(c_e, S.H_D5, axes=1); He = np.tensordot(c_e, np.array(S.M.B.hess(e)), axes=1)
    Hne = 0.5 * (np.tensordot(c_e, np.array(S.M.B.hess(S.nD5 + e)), axes=1) - Hn - He)
    gg = R.gdict(g_e)
    mvn = S.C.mass2(S.nD5, gg); mve = S.C.mass2(e, gg); mvne = 0.5 * (S.C.mass2(S.nD5 + e, gg) - mvn - mve)

    def f(t):
        ms = np.linalg.eigvalsh(vr * vr * Hn + t * t * He + 2 * vr * t * Hne)
        mv = np.linalg.eigvalsh(vr * vr * mvn + t * t * mve + 2 * vr * t * mvne)
        mf = R.fermion_m2(S, fam_e, vr * S.nD5 + t * e)
        return R.K64 * (R.part_cw(ms, 1.5, 1, 1.0) + R.part_cw(mv, 5 / 6, 3, 1.0) + R.part_cw(mf, 1.5, -2, 1.0))
    f0 = f(0.0)
    D = [(f(h * vr) - 2 * f0 + f(-h * vr)) / (h * vr) ** 2 for h in hs]
    return (4 * D[1] - D[0]) / 3 / vr ** 2


jobs = []
for fn in ('E4_w0.jsonl', 'E4_w1.jsonl', 'E4F_w0.jsonl', 'E4F_w1.jsonl'):
    for l in open(OUT / fn):
        d = json.loads(l)
        if d['rec'].get('C13'):
            jobs.append(dict(kind=f'{d["kind"]} {d["par"]} {d["step"]}', tb_target=0.0, Lb=d['Lb'], rec=d['rec'], all=d['rec'].get('all')))
for P in ('P1',):
    st = dict(fm=0.4, pat='D', mend=R.MR, g0=R.G0)
    for H in jobs:
        rc = H['rec']
        if (P, H['kind'], 0.0) in done:
            continue
        su = R.up_run(S, st, rc['y'], rc['s'], 1.05 * H['Lb'])
        c0 = 1e4 * S.cN.copy(); c0[R.NN:] = 0.0
        for k, v in rc['b_nonzero'].items():
            c0[int(k)] = float(v)
        sd = R.down_run(be, su, c0, H['Lb'], R.MR)
        gw = R.gw_point(S, sd, su, S.vD5)
        c_e = gw['c']; vr = gw['v'] / gw['mu']
        Vpe = np.tensordot(c_e, S.H_D5, axes=1)
        Mu, Md, E, _ = R.light_block(Vpe, ix)
        M4 = np.block([[np.real(Mu), np.real(E)], [np.real(E).T, np.real(Md)]])
        w4, U4 = np.linalg.eigh(M4)
        wc, Uc = np.linalg.eigh(Vpe[np.ix_(ix.COLB, ix.COLB)])
        Mh_c = 0.5 * (Vpe[np.ix_(Xi, Xi)] + Vpe[np.ix_(Yi, Yi)] + 1j * (Vpe[np.ix_(Yi, Xi)] - Vpe[np.ix_(Xi, Yi)]))
        Mhol_c = 0.5 * (Vpe[np.ix_(Xi, Xi)] - Vpe[np.ix_(Yi, Yi)] - 1j * (Vpe[np.ix_(Xi, Yi)] + Vpe[np.ix_(Yi, Xi)]))
        wh, Uh = np.linalg.eigh(Mh_c)
        ecf = np.zeros(S.C.n); ecf[ix.COLB] = Uc[:, 0]
        ech = np.zeros(S.C.n)
        for k, z in enumerate(Uh[:, 0]):
            ech[Xi[k]] = z.real; ech[Yi[k]] = z.imag
        ech /= np.linalg.norm(ech)
        el = R.real_dir(U4[:, 0], ix)
        dcf = d2dir(c_e, gw['g'], gw['fam'], vr, ecf); dch = d2dir(c_e, gw['g'], gw['fam'], vr, ech)
        dl = d2dir(c_e, gw['g'], gw['fam'], vr, el)
        o = dict(P=P, kind=H['kind'], tb_target=H['tb_target'], hol_col_max=float(np.abs(Mhol_c).max()),
                 lam_col_full=float(wc[0]), lam_col_herm=float(wh[0]), lam_light=float(w4[0]), dcol_full=dcf, dcol_herm=dch,
                 dlight=dl, tree_full=float(wc[0] - w4[0]), tree_herm=float(wh[0] - w4[0]),
                 CW_full=float(wc[0] + dcf - w4[0] - dl), CW_herm=float(wh[0] + dch - w4[0] - dl),
                 record_tree=rc['iv']['Delta_iv_tree'], record_CW=rc['iv']['Delta_iv_CW'], b=rc['b_nonzero'], feasible=H['all'])
        R.log(f'{P} {H["kind"]} (feasible {H["all"]}): coloured hol max {o["hol_col_max"]:.3e}; lam_col full {o["lam_col_full"]:.6f} '
              f'herm {o["lam_col_herm"]:.6f}; lam_light {o["lam_light"]:.6f}; Delta_iv tree {o["tree_full"]:+.5f} '
              f'(herm {o["tree_herm"]:+.5f}, record {o["record_tree"]:+.5f}); CW {o["CW_full"]:+.5f} (herm {o["CW_herm"]:+.5f}, '
              f'record {o["record_CW"]:+.5f})')
        with open(fo, 'a') as f:
            f.write(json.dumps(o) + '\n')
