"""Referee GL-M, check 5: V-2L (two-loop PS gauge terms with Sigma at all scales, Yukawa term Y4 = 7.5 f^2 + 4 y^2 +
15 s^2 per family and factor, one-loop step c T at M_b), with the referee's own coupled up-run (B matrix from
ref_coeffs.py), the down-run and GW scale of ref_window.py. Checks GL-M's set-V edges for P_A (1e-5, H) and (0.5681, D):
lambda_D5(m_R) at L_cross should vanish and M_WR(mu*) at L_hi should be 1.7 m_R; M_WR(2 mu*) at the 2 mu* edge likewise.
Also reports how far the V-2L gauge couplings differ from one loop at the window."""
import sys, math, json, importlib.util, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('rw', HERE / 'ref_window.py'); rw = importlib.util.module_from_spec(spec)
sys.argv = [sys.argv[0]]
spec.loader.exec_module(rw)
S = rw.S; K = rw.K; MR = rw.MR
B2 = np.array([[3551 / 6, 249 / 2, 249 / 2], [1245 / 2, 779 / 3, 48], [1245 / 2, 48, 779 / 3]])
Y4U = {'f': 7.5, 'y': 4.0, 's': 15.0}


class UpRun2:
    def __init__(self, fam0, Mb, c, top=5e15):
        names = S.names; self.names = names; nf = len(fam0)
        tR, tb, tt = math.log(MR), math.log(Mb), math.log(top)

        def unpack(v):
            return {'4': v[0], 'L': v[1], 'R': v[2]}, [{s: v[3 + len(names) * i + j] for j, s in enumerate(names)} for i in range(nf)]
        self.unpack = unpack

        def rhs(t, v, above):
            g, fam = unpack(v); gv = v[:3]
            bb = rw.B1L + (c * rw.TV if above else 0.0)
            y4 = sum(Y4U[s] * sum(cp[s] ** 2 for cp in fam) for s in names)
            dg = -bb * gv ** 3 / K + gv ** 3 * (B2 @ (gv * gv) - y4) / K ** 2
            _, dfam, _ = S.beta_gy(g, fam)
            return np.concatenate([dg, [d[s] for d in dfam for s in names]])
        y0 = np.concatenate([rw.G0, [fam0[i][s] for i in range(nf) for s in names]])
        s1 = solve_ivp(rhs, (tR, tb), y0, args=(False,), method='DOP853', rtol=1e-11, atol=1e-13, dense_output=True)
        s2 = solve_ivp(rhs, (tb, tt), s1.y[:, -1], args=(True,), method='DOP853', rtol=1e-11, atol=1e-13, dense_output=True)
        self.segs = [s1, s2]; self.tb = tb

    def v(self, t):
        return (self.segs[0] if t <= self.tb else self.segs[1]).sol(t)

    def g(self, t):
        return self.unpack(self.v(t))[0]

    def fam(self, t):
        return self.unpack(self.v(t))[1]


fit = rw.gr.fit_F(0.5)
REC = {(1e-5, 'H'): dict(L_cross=1455908344651356.8, L_hi=2071480505539734.8, L_hi2=1799351659778358.8),
       (0.5681, 'D'): dict(L_cross=1590940670163432.5, L_hi=2288742548113391.0, L_hi2=1987242498804212.0)}
out = {}
for (fm, pat), e in REC.items():
    fam = [{'f': fm * rw.PATS[pat][i], 'y': fit['y'] if i == 2 else 0.0, 's': fit['s'] if i == 2 else 0.0} for i in range(3)]
    up2 = UpRun2(fam, 1.003331e15, -2.5)
    up1 = rw.UpRun(fam, 1.003331e15, -2.5, top=5e15)
    gmb = up2.g(math.log(1.003331e15)); gw1 = up1.g(math.log(e['L_hi'])); gw2 = up2.g(math.log(e['L_hi']))
    a = rw.gw(up2, e['L_cross'] * 0.9999, 1e4); b = rw.gw(up2, e['L_cross'] * 1.0001, 1e4)
    c_hi = rw.gw(up2, e['L_hi'], 1e4); c_hi2 = rw.gw(up2, e['L_hi2'], 1e4)
    r = dict(case=(fm, pat), g_at_Mb=[gmb['4'], gmb['L']], g_at_Lhi_1loop=[gw1['4'], gw1['L']], g_at_Lhi_2loop=[gw2['4'], gw2['L']],
             lam_mR_below_edge=a['lam_mR'], lam_mR_above_edge=b['lam_mR'], MWR_at_Lhi_over_mR=c_hi['MWR'][1.0] / MR,
             MWR2_at_Lhi2_over_mR=c_hi2['MWR'][2.0] / MR)
    out[str((fm, pat))] = r
    print(json.dumps(r, default=float), flush=True)
json.dump(out, open(HERE / 'ref_v2l_output.json', 'w'), indent=1, default=float)
