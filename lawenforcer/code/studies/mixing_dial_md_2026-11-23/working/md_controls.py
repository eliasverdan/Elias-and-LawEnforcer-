"""Scoping MD, controls MD-C1, MD-C2 and MD-C3 (PROTOCOL_MD s.3).
 - MD-C1: K1 reproduced: the engine's V0 (GL-JN4's margin3 convention) within 1e-3 GeV of the stored 124.75414.
 - MD-C2: my response code, at GL-HE's own setting (Majorana 0.4 (1, 1, 1), R6's (y, s), P134) with GL-JN4's own step,
   reproduces GL-JN4's stored J (out/RULE_tied.json) to 1e-6 relative.
 - MD-C3: the theta-bar scoping's Pm, Cm (s1_Pm_Cm.npz, read-only) checked against the engine's own invariants and maps:
   I(P phi) = Pm I(phi) and I(CP phi) = Cm I(phi) to 1e-10 at 60 random points; the parity-even, CP-even, |PQ| = 2
   space has 28 dimensions; the partner relations of 84, 85, 86, 93; GL-JN4's four tied vectors lie in the space to
   1e-12.

EXPECTED OUTCOME (written before the first run): all three pass.

Usage: py -3.11 md_controls.py    Output: md_controls_run<N>_output.txt (stdout), out/md_controls.json.
"""
import json
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import md_common as M   # noqa: E402

out = dict(setup_sec=M.SETUP_SEC)
# ---------------------------------------------------------------- MD-C1
k = M.k1()
c0 = M.E4.c0_of(M.R, k['fb'])
h = M.higgs(c0, k['y'], k['s'], k['sig'])
stored = 124.75413983823896
out['C1'] = dict(Mh_V0=h['Mh_V0'], Mh_V0_own=h['Mh_V0_own'], stored=stored, diff=abs(h['Mh_V0'] - stored),
                 verdict='PASS' if abs(h['Mh_V0'] - stored) < 1e-3 else 'FAIL')
print(f"MD-C1: V0 {h['Mh_V0']:.9f} (own {h['Mh_V0_own']:.9f}) against stored {stored:.9f}: |diff| "
      f"{out['C1']['diff']:.1e} -> {out['C1']['verdict']}", flush=True)
# ---------------------------------------------------------------- MD-C2
M.EN.restore_setting()
st = M.HE.ST
assert abs(st.fm - 0.4) < 1e-15 and st.pat == 'D'
p6 = dict(M.HE.P134)
cols = [M.E4.u_vec(j) for j in M.SUB]
J, E0 = M.response(p6, float(M.HE.R6['y']), float(M.HE.R6['s']), cols, eps=M.C4.EPSJ, raw=True)
Jst = np.array(M.C4.load(M.J4 / 'gljn4' / 'out' / 'RULE_tied.json')['J'], float)
rel = float(np.abs(J - Jst).max() / np.abs(Jst).max())
out['C2'] = dict(J=J.tolist(), J_stored=Jst.tolist(), rel=rel, verdict='PASS' if rel < 1e-6 else 'FAIL')
print(f'MD-C2: response at GL-HE\'s setting vs RULE_tied.json: max rel {rel:.2e} -> {out["C2"]["verdict"]}', flush=True)
M.EN.set_majorana(k['f_in'])
# ---------------------------------------------------------------- MD-C3
z = np.load(M.TBW / 's1_Pm_Cm.npz')
Pm, Cm, pqs = z['Pm'], z['Cm'], z['pqs']
B = M.S.M.B; Cc = M.C
rng = np.random.default_rng(20261123)
pts = rng.normal(size=(60, Cc.n))
I0 = np.array([B.val(x) for x in pts])
IP = np.array([B.val(Cc.parity(x)) for x in pts])
resP = float(np.abs(IP - I0 @ Pm.T).max() / np.abs(IP).max())
try:
    def cp_image(x):
        return Cc.assemble({f: Cc.tensor(x, f).conj() for f in ('R', 'L', 'P', 'S')})
    IC = np.array([B.val(cp_image(x)) for x in pts])
    resC = float(np.abs(IC - I0 @ Cm.T).max() / np.abs(IC).max())
    cp_note = 'engine Content.tensor/assemble'
except AttributeError as exc:
    resC = None; cp_note = f'not available on the engine content: {exc!r}'
idx2 = np.where(np.abs(pqs) == 2)[0]
P2 = Pm[np.ix_(idx2, idx2)]; C2 = Cm[np.ix_(idx2, idx2)]
I2 = np.eye(len(idx2))
Q = ((I2 + P2.T) / 2) @ ((I2 + C2.T) / 2)
sv = np.linalg.svd(Q, compute_uv=False)
dim28 = int((sv > 1e-7).sum())
leak = float(np.abs(Pm[np.ix_(idx2, np.setdiff1d(np.arange(191), idx2))]).max())
img = {kk: {int(j): float(Pm[kk, j]) for j in np.where(np.abs(Pm[kk]) > 1e-8)[0]} for kk in M.SUB}
want = {84: {125: 0.5}, 85: {127: 1.0, 128: -1.0}, 86: {127: 1.0}, 93: {136: 1.0}}
img_ok = all(set(img[kk]) == set(want[kk]) and all(abs(img[kk][j] - w) < 1e-10 for j, w in want[kk].items()) for kk in M.SUB)
inspace = []
for j in M.SUB:
    u = np.zeros(191); u[M.NN:] = M.E4.u_vec(j)
    in_pq2 = float(np.abs(u[np.setdiff1d(np.arange(191), idx2)]).max())
    inspace.append(dict(j=j, Pinv=float(np.abs(u @ Pm - u).max()), CPinv=float(np.abs(Cm @ u - u).max()),
                        outside_pq2=in_pq2))
worst_in = max(max(q['Pinv'], q['CPinv'], q['outside_pq2']) for q in inspace)
ok3 = bool(resP < 1e-10 and (resC is not None and resC < 1e-10) and dim28 == 28 and img_ok and worst_in < 1e-12)
out['C3'] = dict(resP=resP, resC=resC, cp_note=cp_note, dim=dim28, pq2_leak=leak, images=img, images_ok=img_ok,
                 tied_in_space=inspace, verdict='PASS' if ok3 else 'FAIL')
print(f"MD-C3: I(P phi) = Pm I(phi) {resP:.1e}; I(CP phi) = Cm I(phi) {resC} ({cp_note}); dim(P+ CP+ |PQ| = 2) "
      f"{dim28}; |PQ| = 2 block closed under Pm (leak {leak:.1e}); partner images ok {img_ok}; tied vectors in the space "
      f"(worst {worst_in:.1e}) -> {out['C3']['verdict']}", flush=True)
M.EN.restore_setting()
M.dump('md_controls.json', out)
