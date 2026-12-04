"""Referee check 6: is the engine's Higgs read-out sign-safe? (found while reading member 6992 in ref_md_members.py)

glhe_lib.light_fit flips h's down part when d[0] YD < 0 and h's up part when y_t's combination is negative, and returns
that h; full_record (plane K, matching) and gljn_eng.dk1 then use it as the light direction. If exactly one flip occurs,
the returned h is not an eigenvector of M4. K1's boundary b and its negative -b are physically identical: the PQ
rotation by pi/2 (rf3_lib.pq_matrix, W1 charges) flips every |PQ| = 2 invariant (ref_md_engine R1) and fixes n_D5, and
the Yukawa side is PQ-exact. So every physical read-out must agree between b and -b.
Here, at K1's (a, y, s): for +b and -b, the Rayleigh quotient of light_fit's h on M4 against M4's lowest eigenvalue,
the plane K (full_record) against lam_h / 2, and M_h V0 / V0_own (the read-out md_common.higgs uses, None-safe).
EXPECTED (written before the run): +b reproduces K1 (V0 124.754); for -b light_fit's h is the flipped vector (quotient
lam_h + 4 cb sb |u E d|), the plane K about 0.042, and V0 far off while V0_own stays at about 124.75.
Usage: py -3.11 ref_md_sign.py   Output: ref_md_sign_output.txt (stdout), ref_md_sign.json (this folder).
"""
import json
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE.parent
sys.path.insert(0, str(WORK))
import md_common as M   # noqa: E402

t0 = time.time()
k = M.k1()
p, y0, s0, sig = k['p'], k['y'], k['s'], k['sig']
out = {}
for tag, sg in (('+b', 1.0), ('-b', -1.0)):
    c0 = M.HE.c0_L1(M.R, p, sg * k['a'] * k['b_dir'])
    r = M.HE.evaluate(M.R, c0, y0, s0, want_gw=True)
    lf = M.HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
    M4 = np.asarray(lf['M4'], float); h = np.asarray(lf['h'], float)
    w = np.linalg.eigvalsh(M4)
    rq = float(h @ M4 @ h / (h @ h))
    st = M.HE.ST
    base = M.HE.full_record(M.R, c0, sig, y0, s0, 'md', do_order=False, do_iv=False)
    mt = base['match']
    dk = M.EN.dk1(M.R, r, lf, mt['lam_mR'], mt['K'], st)
    om = M.RF.own_matching(M.R, r)
    e = om['modes']['proj']
    rec = dict(y_fit=lf['y'], s_fit=lf['s'], RG=lf['RG'], tb=lf['tb'], E=M.vecE(r['E']).tolist(), u=list(map(float, lf['u'])),
               d=list(map(float, lf['d'])), lam_h=float(w[0]), rayleigh_h=rq, K_plane=float(mt['K']), lam_h_half=float(w[0] / 2),
               plane_res=float(mt.get('plane_res', np.nan)), lam_mR_noK1=mt.get('lam_mR'), Mh_noK1=mt.get('Mh'),
               Mh_V0=dk.get('Mh_dK1'), lam_V0=dk.get('lam_dK1'), Mh_V0_own=e.get('Mh_dK1'), lam_own=e.get('lam_dK1'))
    out[tag] = rec
    print(f"{tag}: y_fit {lf['y']:.8f} s_fit {lf['s']:.8f} RG {lf['RG']:+.2e} tan b {lf['tb']:.6f}; E {np.round(rec['E'], 6).tolist()}; "
          f"u {np.round(rec['u'], 6).tolist()} d {np.round(rec['d'], 6).tolist()}; lowest M4 eigenvalue {w[0]:.6f}, Rayleigh "
          f"quotient of light_fit's h {rq:.6f}; plane K {mt['K']:.6f} vs lam_h/2 {w[0] / 2:.6f} (plane residual "
          f"{rec['plane_res']:.1e}); M_h V0 {rec['Mh_V0']} (lam {rec['lam_V0']}); V0_own {rec['Mh_V0_own']} (lam "
          f"{rec['lam_own']}); without dK1 {rec['Mh_noK1']}  ({time.time() - t0:.0f} s)", flush=True)
M.EN.restore_setting()
(HERE / 'ref_md_sign.json').write_text(json.dumps(M.clean(out), indent=1), encoding='utf-8')
print('done', flush=True)
