"""Referee GL-HS items 6 and 7: (iv) at one of the 19 with the referee's own code, and the survivor's own lowest states.
(iv): Delta_iv = lambda_col - lambda_light at mu_e (mu*), lambda_col the lowest eigenvalue of the (Phi + Sigma) mass
matrix on the 56 coloured complex components of Sigma (all SU(4) generators but T15), lambda_light the lowest eigenvalue
of M4(mu_e) with E held at its matching-scale value; tree, and with the finite CW parts (second derivatives of the full
one-loop potential at the GW vev along the real directions of the two states, Richardson h, 2h; own V_1).
Survivor: at F(0.8)'s own (y, |s|) the lowest up and down states and their compositions, at two survivor points.
Usage: python r_iv.py -> printed output."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import r_common as R

P = R.Ref(fast=True); S = P.S; C = P.C; n = P.nD5
# ---------------------------------------------------------------- (iv) at (1e-5, H) LO, branch +, tan b 0.8
rec = None
for line in open(R.GLHS / 'out' / 'B1_w0.jsonl', encoding='utf-8'):
    r = json.loads(line)
    if r.get('kind') == 'solution' and r['setting'] == '1e-05H_mR' and r['point'] == 'LO' and r['sig'] == 1 and \
       r['model'] == 'G' and r['tb_grid'] == 0.8 and r.get('self_consistent'):
        rec = r
y, s, Lb = rec['y'], rec['s'], rec['Lb']
su, adm = P.up(1e-5, 'H', y, s, Lb)
sd = P.down(su, P.c0(1e4, 1.0, 1.0), Lb)
cm = sd.sol(math.log(R.MR))
Mu, Md, _ = P.blocks(cm); Mu, Md = np.real(Mu), np.real(Md)
f = R.fit_G(y, s, 1)
w, U = np.linalg.eigh(Mu); u0 = U[:, 0] * (1 if y * U[0, 0] + R.KQ * s * U[1, 0] > 0 else -1)
LS = R.light_state(Mu, Md, u0, f['d'], f['sb'], f['cb'])
E = LS['E']
gw = P.gw(sd, su)
ce, g, fam, v, mue = gw['c_e'], gw['g'], gw['fam'], gw['v'], gw['mu_e']
H = P.hess_D5(ce)
# full 64 x 64 complex mass matrix of the Phi + Sigma components
idx = list(range(64))
M64 = np.zeros((64, 64), complex)
for a in idx:
    for b in idx:
        xa, ya_, xb, yb_ = P.xi[a], P.yi[a], P.xi[b], P.yi[b]
        M64[a, b] = 0.5 * (H[xa, xb] + H[ya_, yb_] + 1j * (H[ya_, xb] - H[xa, yb_]))
col = [4 + 4 * A + k for A in range(14) for k in range(4)]          # Sigma generators 0..13 (all but T15)
sing = [0, 1, 2, 3] + [4 + 4 * 14 + k for k in range(4)]
mix = float(np.abs(M64[np.ix_(col, sing)]).max())
wc, Uc = np.linalg.eigh(M64[np.ix_(col, col)])
lam_col = float(wc[0])
Mu_e, Md_e, _ = P.blocks(ce)
M4e = np.block([[np.real(Mu_e), E], [E.T, np.real(Md_e)]])
we, Ue = np.linalg.eigh(M4e)
lam_light = float(we[0])
print(f'(iv) at (1e-5, H) LO, branch +, tan b 0.8: mu_e {mue:.4e} ({gw["conv"]}), v {v:.4e}; coloured-singlet mixing in M64 {mix:.1e}')
print(f'  lambda_col {lam_col:.6f} (record {rec["iv"]["lam_col"]:.6f}); lambda_light {lam_light:.6f} (record {rec["iv"]["lam_light"]:.6f}); '
      f'Delta_iv tree {lam_col - lam_light:+.6f} (record {rec["iv"]["Delta_iv_tree"]:+.6f})', flush=True)

# CW parts: second derivatives of the full one-loop potential (MS-bar, Landau gauge) at the GW vev, units mu = mu_e
gg = {0: g['4'], 1: g['L'], 2: g['R']}
def V1(phi):
    Hs = np.tensordot(ce, np.array(S.M.B.hess(phi)), axes=1); ms = np.linalg.eigvalsh(0.5 * (Hs + Hs.T))
    mv = np.linalg.eigvalsh(C.mass2(phi, gg))
    mf = []
    for cp in fam:
        MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names); mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)
    tot = 0.0
    for m2, cst, mult in ((ms, 1.5, 1.0), (mv, 5 / 6, 3.0), (np.array(mf), 1.5, -2.0)):
        m2 = m2[np.abs(m2) > 1e-30]
        tot += mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
    return R.K64 * tot
def zdir(z):
    rr = np.zeros(C.n)
    for k in range(64):
        rr[P.xi[k]] = z[k].real; rr[P.yi[k]] = z[k].imag
    return rr / np.linalg.norm(rr)
vr = v / mue; phi0 = vr * n; hh = 0.02 * vr
def d2(e):
    f0 = V1(phi0)
    a = (V1(phi0 + hh * e) - 2 * f0 + V1(phi0 - hh * e)) / hh ** 2
    b = (V1(phi0 + 2 * hh * e) - 2 * f0 + V1(phi0 - 2 * hh * e)) / (2 * hh) ** 2
    return (4 * a - b) / 3
zc = np.zeros(64, complex); zc[col] = Uc[:, 0]
dcol = d2(zdir(zc)) / vr ** 2
hl = Ue[:, 0]
rl = P.real_dir(hl[:2], hl[2:])
dl = d2(rl) / vr ** 2
print(f'  CW: d lambda_col {dcol:+.6f} (record {rec["iv"]["dcol"]:+.6f}); d lambda_light {dl:+.6f} (record {rec["iv"]["dlight"]:+.6f}); '
      f'Delta_iv CW {(lam_col + dcol) - (lam_light + dl):+.6f} (record {rec["iv"]["Delta_iv_CW"]:+.6f})', flush=True)

# ---------------------------------------------------------------- survivor: F(0.8)'s own lowest states
F8 = R.gr.fit_F(0.8)
y8, s8 = F8['y'], abs(F8['s'])
print(f'survivor: F(0.8) (y, |s|) = ({y8:.6f}, {s8:.6f}), tan b {F8["tanb"]:.6f}; assumed h_u = cos th phi_u + sin th sigma_u with sin^2 th = 0.8')
for (case, Lb_) in (((1e-5, 'H'), 1.859906991590329e15), ((0.4, 'D'), 1.899131853457372e15), ((0.5681, 'S'), 1.926769e15)):
    su8, adm8 = P.up(case[0], case[1], y8, s8, Lb_)
    if not adm8:
        print(f'  {case}: inadmissible'); continue
    sd8 = P.down(su8, P.c0(1e4, 1.0, 1.0), Lb_)
    c8 = sd8.sol(math.log(R.MR))
    Mu8, Md8, _ = P.blocks(c8); Mu8, Md8 = np.real(Mu8), np.real(Md8)
    wu8, Uu8 = np.linalg.eigh(Mu8); wd8, Ud8 = np.linalg.eigh(Md8)
    low = 'up' if wu8[0] < wd8[0] else 'down'
    vlow = Uu8[:, 0] if low == 'up' else Ud8[:, 0]
    if low == 'up':
        mt = abs(y8 * vlow[0] + R.KQ * s8 * vlow[1]) * R.V_EW; mb = mtau = 0.0
    else:
        mt = 0.0; mb = abs(y8 * vlow[0] + R.KQ * s8 * vlow[1]) * R.V_EW; mtau = abs(y8 * vlow[0] + R.KL * s8 * vlow[1]) * R.V_EW
    # the fit's top residual with the computed up state at F(0.8)'s (y, s) and tan b
    cb8 = 1 / math.sqrt(1 + F8['tanb'] ** 2)
    RG8 = cb8 * abs(y8 * Uu8[0, 0] + R.KQ * s8 * Uu8[1, 0]) - R.YT
    print(f'  {case} Lambda_b {Lb_:.4e}: lowest {low}, Delta_ii {wu8[0] - wd8[0]:+.3e}; up state sigma share {Uu8[1, 0] ** 2:.2e}, '
          f'down state sigma share {Ud8[1, 0] ** 2:.2e}; a pure lowest state gives m_t {mt:.1f}, m_b {mb:.1f}, m_tau {mtau:.1f} GeV at m_R; '
          f'R_G with the computed up state {RG8:+.4f}', flush=True)
print('done')
