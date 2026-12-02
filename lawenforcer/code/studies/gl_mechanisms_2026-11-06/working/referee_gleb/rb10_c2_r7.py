"""Items 8 and 1 (R7): (C2) the 191 model with zero charged couplings against GL-S's own 83-element model, both run by
the referee's integrator at H*'s (y, s) and Lambda_b: c(m_R) neutral parts and the doublet blocks; (R7) the O(b^2)
back-reaction at H*: c_m(b) - c_m(0) neutral part at b = b_H and b_H/2 (ratio 4 expected), the doublet blocks' shift,
and the light fit with the b = 0 blocks plus E(b_H) (A1 d). Usage: python rb10_c2_r7.py -> rb10_c2_r7.json"""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import rb_lib as R

HERE = pathlib.Path(__file__).resolve().parent
OUT = R.GLMF / 'gleb' / 'out'
H = [json.loads(l) for l in open(OUT / 'E2_P1.jsonl') if json.loads(l)['kind'] == 'H'][-1]
rc = H['rec']
st = dict(fm=0.4, pat='D', mend=R.MR, g0=R.G0)
S = R.build_model(); ix = R.Idx(S.C); be = R.Beta(S)
S83 = R.gr.GLS('sigma')                                  # GL-S's 83-element model (gls/), read-only
be83 = R.Beta(S83)
tm = math.log(R.MR)
su = R.up_run(S, st, rc['y'], rc['s'], 1.05 * H['Lb'])
res = {}
c0 = 1e4 * S.cN.copy(); c0[R.NN:] = 0.0
c0_83 = 1e4 * S83.cN.copy()
res['c0_neutral_vs_83'] = float(np.abs(c0[:R.NN] - c0_83).max() / np.abs(c0_83).max())
cm = R.down_run(be, su, c0, H['Lb'], R.MR).sol(tm)
cm83 = R.down_run(be83, su, c0_83, H['Lb'], R.MR).sol(tm)
res['C2_cm_neutral_rel'] = float(np.abs(cm[:R.NN] - cm83).max() / np.abs(cm83).max())
res['C2_cm_charged_max'] = float(np.abs(cm[R.NN:]).max())
B191 = R.light_block(np.tensordot(cm, S.H_D5, axes=1), ix)
B83 = R.light_block(np.tensordot(cm83, S83.H_D5, axes=1), R.Idx(S83.C))
res['C2_blocks_absdiff'] = float(max(np.abs(B191[0] - B83[0]).max(), np.abs(B191[1] - B83[1]).max()))
res['C2_E_191'] = float(np.abs(B191[2]).max())
print(f'(C2) c0 neutral vs 83: {res["c0_neutral_vs_83"]:.2e}; c(m_R) neutral rel {res["C2_cm_neutral_rel"]:.2e}; charged stay '
      f'{res["C2_cm_charged_max"]:.1e}; blocks {res["C2_blocks_absdiff"]:.2e}; E {res["C2_E_191"]:.1e}')
# R7: the back-reaction at H*
bH = {int(k): v for k, v in rc['b_nonzero'].items()}
out = {}
for f in (1.0, 0.5):
    c1 = c0.copy()
    for k, v in bH.items():
        c1[k] = f * v
    out[f] = R.down_run(be, su, c1, H['Lb'], R.MR).sol(tm)
dn1 = out[1.0][:R.NN] - cm[:R.NN]; dn5 = out[0.5][:R.NN] - cm[:R.NN]
res['R7_dneutral_max'] = float(np.abs(dn1).max()); res['R7_ratio'] = float(np.abs(dn1).max() / np.abs(dn5).max())
cmix = cm.copy(); cmix[:R.NN] += dn1                       # neutral back-reaction only
Bb = R.light_block(np.tensordot(out[1.0], S.H_D5, axes=1), ix)
Bn = R.light_block(np.tensordot(cmix, S.H_D5, axes=1), ix)
res['R7_block_shift_Mu'] = (np.real(Bn[0]) - np.real(B191[0])).tolist()
res['R7_block_shift_Md'] = (np.real(Bn[1]) - np.real(B191[1])).tolist()
lf_full = R.light_fit(Bb[0], Bb[1], Bb[2], rc['sig'])
lf_b0 = R.light_fit(B191[0], B191[1], Bb[2], rc['sig'])       # b = 0 blocks with E(b_H)
res['R7_fit_full'] = dict(tb=lf_full['tb'], RG=lf_full['RG'], y=lf_full['y'])
res['R7_fit_b0blocks'] = dict(tb=lf_b0['tb'], RG=lf_b0['RG'], y=lf_b0['y'])
print(f'(R7) max |dc neutral| at b_H {res["R7_dneutral_max"]:.3e}, ratio to b_H/2 {res["R7_ratio"]:.4f}; block shifts M_u '
      f'{np.round(res["R7_block_shift_Mu"], 6).tolist()} M_d {np.round(res["R7_block_shift_Md"], 6).tolist()}; fit with full '
      f'blocks tb {lf_full["tb"]:.6f} RG {lf_full["RG"]:+.2e}; with b = 0 blocks tb {lf_b0["tb"]:.6f} RG {lf_b0["RG"]:+.2e}')
R.jdump(res, HERE / 'rb10_c2_r7.json')
