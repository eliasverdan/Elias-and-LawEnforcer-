"""Referee check R-C1 (creative round HC): candidate C1 at its own condition, with a targeted (ORDER-respecting)
deformation, at the GL-HS B1 w0 first solution (QC1's third representative), matching scale mu = m_R.

C1 tunes h massless at the D5 vev with the portal and no mass: 2 K + M2(v)/v^2 = 0, where M2(phi) is the one-loop
Cartesian h mass^2 along D5 (glhs_lib.V1_full). Then the full one-loop slope d(m_h^2/2)/d(phi^2) at v equals b2/2,
b2 the ln(phi^2) coefficient of M2 / phi^2 (= beta_K). Steps:
 1. the targeted shift of ref_engine_checks Part 3 (only the 16 colour-singlet doublet coordinates of the D5 Hessian
    move, lam_D5 and Lam_h held), scaled so that K_plane + E-part = K_C1 rather than 0; K_C1 from Part 3's a2, b2 and
    L0 (0.00625), then one refinement with a2, b2, L0 recomputed at the new point;
 2. beta_K (FastBeta), the full one-loop slope, the two-field quartic 4 (Lam_h - K_eff^2/(4B)) and its M_h
    (glhs_lib.Mh_of_at at m_R); for comparison the same for C2's point (K = 0 at m_R plus a residual mass), whose
    slope is K_eff = 0.0015 from Part 3.

EXPECTED OUTCOME (written before the first run): K_C1 about 0.006; beta_K about 0.015; K_eff = beta_K/2 about
0.0075-0.008 (a factor 3-4 below the window's 0.025-0.030); full one-loop slope within 10 % of beta_K/2; two-field
quartic about 0.072-0.074, M_h about 142-144 GeV (overshoot); C2's point about 145-146 GeV.
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
GLHS_DIR = NOTES / 'gl_mechanisms_2026-11-06' / 'glhs'
sys.path.insert(0, str(GLHS_DIR))
import glhs_lib as G   # noqa: E402

T0 = time.time()
hs = G.HS(); S = hs.S; H = hs.H; C = hs.C; B = S.M.B
n = np.array(S.nD5, float); n = n / np.linalg.norm(n)
VN = B.val(n)
rec = None
for line in open(GLHS_DIR / 'out' / 'B1_w0.jsonl', encoding='utf-8'):
    r_ = json.loads(line)
    if r_.get('kind') == 'solution' and r_.get('self_consistent'):
        rec = r_; break
st = G.Setting(1e-5, 'H', label='m_R'); lN = 1e4
ev = G.Evaluator(hs)
rr = ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
c_m = np.array(rr['c_m'], float); bl = rr['bl']
d = np.array(rec['d'], float)
LS, u0 = G.light_from(hs, bl, d, rec['beta'], rec['y'], rec['s'])
h = LS['h']; r = H.real_dir(h)
blk = lambda bb: np.block([[bb['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), bb['Md']]])
(lD, Kp, Lh), _ = H.plane(c_m, r)
K_full = Kp + (LS['lam'] - float(np.real(h.conj() @ blk(bl) @ h))) / 2
tm = math.log(st.mend); v_gy = rr['su'].sol(tm); g_m, fam_m = hs.unpack(v_gy)

HD = np.array(S.H_D5); iu = np.triu_indices(C.n)
Amat = HD[:, iu[0], iu[1]].T
Lrow = np.array([H.plane(np.eye(len(VN))[m], r)[0][2] for m in range(len(VN))])
probes = [p / np.linalg.norm(p) for p in np.random.default_rng(64).normal(size=(64, C.n))]
w = np.sqrt((np.array([B.val(p) for p in probes]) ** 2).mean(axis=0)); w[w == 0] = 1.0


def shifted(K_target):
    T = np.zeros((C.n, C.n))
    for i_ in H.DOUB:
        T[i_, i_] = -2.0 * (K_full - K_target)
    Arows = np.vstack([Amat, VN[None, :], Lrow[None, :]])
    bvec = np.concatenate([T[iu], [0.0, 0.0]])
    s_, *_ = np.linalg.lstsq(Arows / w[None, :], bvec, rcond=None)
    dct = s_ / w
    return c_m + dct, float(np.linalg.norm(Arows @ dct - bvec) / np.linalg.norm(bvec))


def point(c):
    bl_ = hs.blocks(c)
    LS_, _ = G.light_from(hs, bl_, d, rec['beta'], rec['y'], rec['s'])
    (lD_, Kp_, Lh_), _ = H.plane(c, r)
    K_ = Kp_ + (LS_['lam'] - float(np.real(LS_['h'].conj() @ blk(bl_) @ LS_['h']))) / 2
    bK = float(H.plane(hs.FB.beta(c, v_gy), r)[0][1])
    lamD = float(c @ S.vD5); A_, B_, _ = S.cw_AB(c, g_m, fam_m)
    L0 = -(lamD + A_) / B_ - 0.5

    def M2(phi, rel=0.01):
        f = lambda b: G.V1_full(hs, phi * n + b * r, c, g_m, fam_m, 1.0)
        dl = rel * phi; f0, f1, f2 = f(0.0), f(dl), f(2 * dl)
        return (16 * (f1 - f0) - (f2 - f0)) / (6 * dl * dl)
    a2 = M2(1.0); b2 = M2(math.exp(0.5)) / math.e - a2
    an = S.analyze(c)
    return dict(K=K_, Lam_h=Lh_, beta_K=bK, B=float(B_), L0=L0, a2=a2, b2=b2,
                mh2_over_v2_at_v=2 * K_ + a2 + b2 * L0, slope_full=K_ + 0.5 * (a2 + b2 * (1 + L0)),
                lam_col=an['lam_col'], min_PS=an['min_PS'])


out = {}
K_C1 = 0.00625
for it in range(2):
    c3, res = shifted(K_C1)
    p = point(c3)
    p['K_target'] = K_C1; p['resid'] = res
    out[f'iter{it}'] = p
    print(json.dumps(G.clean(p)), flush=True)
    K_C1 = p['K'] - 0.5 * p['mh2_over_v2_at_v']           # Newton step on 2K + a2 + b2 L0 = 0 (K enters linearly)
p = out['iter1']
Keff = p['slope_full']
lam2 = 4 * (p['Lam_h'] - Keff ** 2 / (4 * p['B']))
Mh, _ = G.Mh_of_at(lam2, st.mend)
out['C1'] = dict(K_eff_full=Keff, beta_K_half=p['beta_K'] / 2, two_field=lam2, Mh_two_field=Mh)
lamC2 = 4 * (Lh - 0.0015330650306381462 ** 2 / (4 * 0.00820216070153291))
out['C2'] = dict(K_eff_full=0.0015330650306381462, two_field=lamC2, Mh_two_field=G.Mh_of_at(lamC2, st.mend)[0])
out['window_K_eff'] = [0.025, 0.030]
out['sec'] = round(time.time() - T0, 1)
print(json.dumps(G.clean(out['C1'])), json.dumps(G.clean(out['C2'])), flush=True)
(HERE / 'ref_c1_point.json').write_text(json.dumps(G.clean(out), indent=1), encoding='utf-8')
print('done', out['sec'])
