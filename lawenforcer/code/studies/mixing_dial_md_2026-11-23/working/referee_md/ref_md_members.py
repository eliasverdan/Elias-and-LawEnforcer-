"""Referee check 5 of Scoping MD's T: does "y in the y-window" mean "M_h in the Higgs window" off K1's line?

Four of T's 35 window members (ref_md_typ4 table; md_typ's seed 20261124 regenerated, sample indices below), chosen
along the spread of dlam = lam - lam_line(y) and of the Sigma_u share of u:
  6992 (dlam +0.00013, Sigma_u share 9.2e-4), 2100 (+0.00082, 5.9e-3), 3863 (+0.00387, 2.5e-2), 238 (+0.01106, 8.8e-2).
Each direction b = (W xi)[83:] is scaled to |E(m_R)| = 0.0283 at a = 1 (linear, as md_chains), signed as the
surrogate's root, and run through GL-JN4's solve3 (md_common.chain) from (|a_sur| / 0.0283, y_K1, s_K1); on a closed
fit: y, s, tan b, lam, gap, the Sigma_u share, M_h V0 and V0_own (md_common.higgs), long-lived.
EXPECTED (written before the run): the chains close near the surrogate's y (within ~0.003); M_h V0 tracks
124.754 + 322.6 (y - 0.526481) for 6992 and 2100 and falls below it as dlam grows (3863, 238), so that 238 at least
leaves the Higgs window although its y is inside the y-window.
Usage: py -3.11 ref_md_members.py   Output: ref_md_members_run<N>_output.txt (stdout), ref_md_members.json (this folder).
Run 1 (ref_md_members_output.txt) closed member 6992's chain and then crashed in md_common.higgs (Mh_dK1 None: no
electroweak vacuum); run 2 uses higgs_safe (no float() casts) and prints K1's reference values first.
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
z = np.load(M.OUT / 'md_space.npz')
J28 = z['J28']; W = z['W']
def higgs_safe(c0, y, s):
    """md_common.higgs without the float() casts (Mh is None when the matched lambda has no electroweak vacuum)."""
    st = M.HE.ST
    base = M.HE.full_record(M.R, c0, sig, y, s, 'md', do_order=False, do_iv=False)
    mt = base['match']
    r = M.HE.evaluate(M.R, c0, y, s, want_gw=True)
    lf = M.HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
    dk = M.EN.dk1(M.R, r, lf, mt['lam_mR'], mt['K'], st)
    om = M.RF.own_matching(M.R, r)
    e = om['modes']['proj']
    return dict(Mh_V0=dk.get('Mh_dK1'), lam_V0=dk.get('lam_dK1'), long_lived=dk.get('long_lived'),
                Mh_noK1=mt.get('Mh'), lam_mR_noK1=mt.get('lam_mR'), K_plane=mt.get('K'), Lam_h=mt.get('Lam_h'),
                two_field=mt.get('two_field'), Mh_V0_own=e.get('Mh_dK1'), lam_own=e.get('lam_dK1'),
                B=float(r['gw']['B']), v=float(r['gw']['v']), conv=r['gw']['conv'])


kref = M.E4.c0_of(M.R, k['fb'])
HREF = higgs_safe(kref, y0, s0)
print(f"K1 reference: M_h V0 {HREF['Mh_V0']} lam_V0 {HREF['lam_V0']} lam(m_R) without dK1 {HREF['lam_mR_noK1']} K_plane "
      f"{HREF['K_plane']} Lam_h {HREF['Lam_h']} B {HREF['B']}  ({time.time() - t0:.0f} s)", flush=True)
T4 = json.loads((HERE / 'ref_md_typ4.json').read_text(encoding='utf-8'))
T3 = json.loads((HERE / 'ref_md_typ3.json').read_text(encoding='utf-8'))
PICK = [6992, 2100, 3863, 238]
rows4 = {r['i']: r for r in T4['rows']}
rng = np.random.default_rng(20261124)
xis = {}
for i in range(max(PICK) + 1):
    xi = rng.normal(size=J28.shape[1])
    if i in PICK:
        xis[i] = xi
# the surrogate's signed amplitude for each pick: recomputed from the stored E/E01 and |E| (ref_md_typ4)
out = dict(picks=[])
for i in PICK:
    xi = xis[i]; e = J28 @ xi
    r4 = rows4[i]
    Eh = e / np.linalg.norm(e)
    Ew = np.array(r4['E_over_E01']); Ew = Ew / np.linalg.norm(Ew)
    sgn = 1.0 if float(Eh @ Ew) > 0 else -1.0       # the surrogate's root sign along J28 xi
    b = (W @ xi)[M.NN:] * (0.0283 / float(np.linalg.norm(e))) * sgn
    a0 = r4['Enorm'] / 0.0283
    y_pred = 124.754 + 322.6 * (r4['y'] - 0.526481)
    print(f'member {i}: surrogate y {r4["y"]:.5f} lam {r4["lam"]:.5f} (line {r4["lam_line"]:.5f}) Sigma_u share '
          f'{r4["u_sigma_share"]:.2e}; |b| {np.linalg.norm(b) * a0:.4f}; start a {a0:.4f}; M_h on the line at that y '
          f'{y_pred:.2f} GeV  ({time.time() - t0:.0f} s)', flush=True)
    res = M.chain(p, b, sig, (a0, y0, s0))
    rec = dict(i=i, surrogate=r4, start_a=a0, Mh_line_at_y_sur=y_pred)
    if res is None or 'fail' in res:
        rec['closed'] = False; rec['fail'] = res
        print(f'   no closed fit: {res}  ({time.time() - t0:.0f} s)', flush=True)
    else:
        lr = M.light_read(p, res['c0'], res['y'], res['s'], sig)
        u = np.asarray(lr['lf']['u'], float)
        rec.update(closed=True, a=res['a'], y=res['y'], s=res['s'], tb=lr['tb'], lam=lr['lam_h'], gap=lr['gap'],
                   u_sigma_share=float(u[1] ** 2), Enorm=lr['Enorm'], E=M.vecE(lr['E']).tolist(),
                   Mh_line_at_y=124.754 + 322.6 * (res['y'] - 0.526481),
                   y_in_window=bool(M.Y_WINDOW[0] <= res['y'] <= M.Y_WINDOW[1]))
        print(f"   closed: a {res['a']:.6f} y {res['y']:.6f} s {res['s']:.6f} tan b {lr['tb']:.5f} lam {lr['lam_h']:.5f} "
              f"gap {lr['gap']:.5f} Sigma_u share {u[1] ** 2:.2e} |E| {lr['Enorm']:.5f}; y in the y-window "
              f"{rec['y_in_window']}; the line's M_h at this y {rec['Mh_line_at_y']:.3f}  ({time.time() - t0:.0f} s)", flush=True)
        try:
            hg = higgs_safe(res['c0'], res['y'], res['s'])
        except Exception as exc:
            hg = dict(error=repr(exc))
        rec['higgs'] = hg
        mh = hg.get('Mh_V0')
        rec['Mh_in_window'] = bool(mh is not None and M.WINDOW[0] <= mh <= M.WINDOW[1])
        print(f"   Higgs: {hg}; M_h in the window {rec['Mh_in_window']}  ({time.time() - t0:.0f} s)", flush=True)
    out['picks'].append(rec)
    (HERE / 'ref_md_members.json').write_text(json.dumps(M.clean(out), indent=1), encoding='utf-8')
M.EN.restore_setting()
out['sec'] = round(time.time() - t0, 1)
(HERE / 'ref_md_members.json').write_text(json.dumps(M.clean(out), indent=1), encoding='utf-8')
print(f'done ({out["sec"]} s)', flush=True)
