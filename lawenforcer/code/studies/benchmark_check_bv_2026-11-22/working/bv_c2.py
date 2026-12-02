"""Check BV, control BV-C2 (PROTOCOL_BV s.3): computation CB's couplings code on GL-HE's 191 basis, with CB's
test_cb_couplings checks: the third tensor against exact differences of the basis Hessian (12 random columns), its total
symmetry, T.phi.phi.phi = 24 V0, quartic_AA against a rank-3 reference, quartic_AA(pp, pp) = 24 V0. Random couplings
(all 191 entries, the 108 PQ-charged ones included) at a random unit field.

EXPECTED OUTCOME (written before the first run): every check to 1e-10 relative (symmetry to 1e-12).

Usage: py -3.11 bv_c2.py    Output: bv_c2_run<N>_output.txt (stdout), out/bv_c2.json.
"""
import json
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bv_common as Bc   # noqa: E402

cp = Bc.cp; S = Bc.S; Bas = S.M.B
rng = np.random.default_rng(20261122191)
c = rng.normal(size=Bas.K)
phi = rng.normal(size=cp.n); phi /= np.linalg.norm(phi)
res = dict(K=int(Bas.K), n=int(cp.n), setup_sec=Bc.SETUP_SEC)
print(f'K = {Bas.K} basis terms, n = {cp.n}; setup {Bc.SETUP_SEC} s', flush=True)
t1 = time.time()
T = cp.third_tensor(c, phi)
print(f'third_tensor: {time.time() - t1:.1f} s', flush=True)
worst = 0.0
for k in rng.choice(cp.n, size=12, replace=False):
    e = np.zeros(cp.n); e[k] = 1.0
    col = 0.5 * (np.tensordot(c, np.array(Bas.hess(phi + e)), axes=1) - np.tensordot(c, np.array(Bas.hess(phi - e)), axes=1))
    worst = max(worst, float(np.abs(col - T[:, :, k]).max() / max(np.abs(col).max(), 1e-300)))
sym = max(float(np.abs(T - T.transpose(1, 0, 2)).max()), float(np.abs(T - T.transpose(0, 2, 1)).max()),
          float(np.abs(T - T.transpose(2, 1, 0)).max())) / np.abs(T).max()
V0 = float(c @ Bas.val(phi))
hom = float(np.einsum('abk,a,b,k->', T, phi, phi, phi))
t1 = time.time()
U = np.linalg.qr(rng.normal(size=(cp.n, 3)))[0]; w = rng.normal(size=3)
A2 = (U * w) @ U.T
X = rng.normal(size=(cp.n, cp.n)); A1 = 0.5 * (X + X.T)
q = cp.quartic_AA(c, A1, A2)
ref = sum(2 * w[kk] * float(np.trace(A1 @ np.tensordot(c, np.array(Bas.hess(U[:, kk])), axes=1))) for kk in range(3))
tq = time.time() - t1
Pp = np.outer(phi, phi)
q2 = cp.quartic_AA(c, Pp, Pp)
checks = dict(T_vs_hessian=worst, symmetry=sym, T_phi3_vs_24V0=abs(hom - 24 * V0) / abs(24 * V0),
              quartic_vs_ref=abs(q - ref) / abs(ref), quartic_pp_vs_24V0=abs(q2 - 24 * V0) / abs(24 * V0))
for kk, vv in checks.items():
    print(f'  {kk}: {vv:.2e}', flush=True)
print(f'  quartic_AA time {tq:.1f} s (first call, paths planned)', flush=True)
ok = (checks['T_vs_hessian'] < 1e-10 and checks['symmetry'] < 1e-12 and checks['T_phi3_vs_24V0'] < 1e-10
      and checks['quartic_vs_ref'] < 1e-10 and checks['quartic_pp_vs_24V0'] < 1e-10)
res.update(checks=checks, verdict='PASS' if ok else 'FAIL')
print(f'BV-C2: {res["verdict"]}', flush=True)
(HERE / 'out' / 'bv_c2.json').write_text(json.dumps(res, indent=1), encoding='utf-8')
