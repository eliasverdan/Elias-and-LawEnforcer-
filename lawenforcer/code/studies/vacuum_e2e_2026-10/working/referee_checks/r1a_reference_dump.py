"""Referee r1a: DATA DUMP ONLY (imports the code under review). Evaluates e2e_common's pieces at three seeded points so
that r1b (which does NOT import e2e_common) can compare its independent implementation against them."""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import numpy as np  # noqa: E402
import e2e_common as EC  # noqa: E402

rng = np.random.default_rng(424242)
cpR, cpA = EC.cfg_params('R'), EC.cfg_params('A')
r = cpR['r_w']
pts = {}
# generic complex symmetric point at |H| ~ r_w
X = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8))
pts['generic'] = 0.8*r*EC.unitT((X + X.T)/2)
# random rank-2 point
u, v = rng.normal(size=8) + 1j*rng.normal(size=8), rng.normal(size=8) + 1j*rng.normal(size=8)
pts['rank2'] = 1.1*r*EC.unitT(np.outer(u, u) + 0.6*np.outer(v, v))
# the colour-rank-4 decuplet at 0.9 r_w, slightly rotated by a random PS element
pts['C4ish'] = 0.9*r*EC.named_points()['C4_decuplet'] + 0.02*r*EC.unitT((X - X.T)/2 @ np.diag(np.arange(8)) @ ((X - X.T)/2).T)
pts['C4ish'] = (pts['C4ish'] + pts['C4ish'].T)/2
out = {}
for name, H in pts.items():
    q = EC.q_of_H(H)
    for kap, m0 in ((1.07, -2.924240534885352e-03), (1.03, 2.247109e-03)):
        p = EC.pieces(q, m0, kap, cpR)
        pA = EC.pieces(q, m0, kap, cpA)
        out[f'{name}|{kap}'] = dict(H_re=np.real(H).tolist(), H_im=np.imag(H).tolist(), m0sq=m0, kappa=kap,
                                     pieces_R=p, phi_A=pA['phi'],
                                     hess_eigs=np.linalg.eigvalsh(EC.hess_tree(q, m0, kap)).tolist(),
                                     vec_m2=np.linalg.eigvalsh(EC.GSQ*(np.einsum('xab,b->xa', EC.THH, q) @ np.einsum('xab,b->xa', EC.THH, q).T)).tolist())
(HERE/'r1a_reference_dump.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
for k, v in out.items():
    print(k, {kk: f'{vv:.12e}' for kk, vv in v['pieces_R'].items()}, f"phi_A {v['phi_A']:.12e}")
