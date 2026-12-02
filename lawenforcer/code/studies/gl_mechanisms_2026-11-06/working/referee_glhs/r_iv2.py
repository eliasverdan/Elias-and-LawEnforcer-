"""Referee GL-HS: (iv) (tree and CW, own code as r_iv.py) at given self-consistent family points, e.g. the tan b -> 1
pocket found by r_tb1.py (off the frozen tan b grid).
Usage: python r_iv2.py <setting> <point> <sig> <y> <s> [<y> <s> ...] -> printed output."""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import r_common as R

SET, PT, SIG = sys.argv[1], sys.argv[2], int(sys.argv[3])
pairs = [(float(sys.argv[i]), float(sys.argv[i + 1])) for i in range(4, len(sys.argv), 2)]
fm = float(SET.split('_')[0][:-1]); pat = SET.split('_')[0][-1]
mp = np.load(R.GLHS / 'maps' / f'{SET}_B1.npz', allow_pickle=True)
combos = mp['combos']; k = {'LO': 0, 'Lc': 1, 'HI': 2, 'SC': 0}[PT] if len(combos) == 3 else 0
Lb = float(combos[k][0])
P = R.Ref(fast=True); S = P.S; C = P.C; n = P.nD5
col = [4 + 4 * A + q for A in range(14) for q in range(4)]
for (y, s) in pairs:
    su, adm = P.up(fm, pat, y, s, Lb)
    sd = P.down(su, P.c0(1e4, 1.0, 1.0), Lb)
    cm = sd.sol(math.log(R.MR))
    Mu, Md, _ = P.blocks(cm); Mu, Md = np.real(Mu), np.real(Md)
    f = R.fit_G(y, s, SIG)
    w, U = np.linalg.eigh(Mu); u0 = U[:, 0] * (1 if y * U[0, 0] + R.KQ * s * U[1, 0] > 0 else -1)
    LS = R.light_state(Mu, Md, u0, f['d'], f['sb'], f['cb']); E = LS['E']
    gw = P.gw(sd, su)
    ce, g, fam, v, mue = gw['c_e'], gw['g'], gw['fam'], gw['v'], gw['mu_e']
    H = P.hess_D5(ce)
    M64 = np.zeros((64, 64), complex)
    for a in range(64):
        for b in range(64):
            xa, ya_, xb, yb_ = P.xi[a], P.yi[a], P.xi[b], P.yi[b]
            M64[a, b] = 0.5 * (H[xa, xb] + H[ya_, yb_] + 1j * (H[ya_, xb] - H[xa, yb_]))
    wc, Uc = np.linalg.eigh(M64[np.ix_(col, col)]); lam_col = float(wc[0])
    Mu_e, Md_e, _ = P.blocks(ce)
    M4e = np.block([[np.real(Mu_e), E], [E.T, np.real(Md_e)]]); we, Ue = np.linalg.eigh(M4e); lam_light = float(we[0])
    gg = {0: g['4'], 1: g['L'], 2: g['R']}
    def V1(phi):
        Hs = np.tensordot(ce, np.array(S.M.B.hess(phi)), axes=1); ms = np.linalg.eigvalsh(0.5 * (Hs + Hs.T))
        mv = np.linalg.eigvalsh(C.mass2(phi, gg)); mf = []
        for cp in fam:
            MF = sum(cp[q] * S.M.ys[q](phi) for q in S.names); mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)
        tot = 0.0
        for m2, cst, mult in ((ms, 1.5, 1.0), (mv, 5 / 6, 3.0), (np.array(mf), 1.5, -2.0)):
            m2 = m2[np.abs(m2) > 1e-30]; tot += mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
        return R.K64 * tot
    def zdir(z):
        rr = np.zeros(C.n)
        for q in range(64):
            rr[P.xi[q]] = z[q].real; rr[P.yi[q]] = z[q].imag
        return rr / np.linalg.norm(rr)
    vr = v / mue; phi0 = vr * n; hh = 0.02 * vr
    def d2(e):
        f0 = V1(phi0)
        a_ = (V1(phi0 + hh * e) - 2 * f0 + V1(phi0 - hh * e)) / hh ** 2
        b_ = (V1(phi0 + 2 * hh * e) - 2 * f0 + V1(phi0 - 2 * hh * e)) / (2 * hh) ** 2
        return (4 * a_ - b_) / 3
    zc = np.zeros(64, complex); zc[col] = Uc[:, 0]
    dcol = d2(zdir(zc)) / vr ** 2
    hl = Ue[:, 0]; dl = d2(P.real_dir(hl[:2], hl[2:])) / vr ** 2
    print(f"{SET} {PT} sig {SIG:+d} y {y:.5f} s {s:.5f}: tan b {f['tb']:.5f} |E| {LS['Enorm']:.4f} S1 {LS['S1']} | mu_e {mue:.3e} ({gw['conv']}) | "
          f"lambda_col {lam_col:.5f} lambda_light {lam_light:.5f} Delta_iv tree {lam_col - lam_light:+.5f}; CW parts {dcol:+.5f} / {dl:+.5f}; "
          f"Delta_iv CW {(lam_col + dcol) - (lam_light + dl):+.5f}", flush=True)
print('done')
