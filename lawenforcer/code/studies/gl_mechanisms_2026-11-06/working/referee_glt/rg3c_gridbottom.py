"""Referee check 4c (GL-T): the grid bottoms, where GL-T's ORDER (b) failed. V_4(D5) against V_4 at the stabiliser-18
pure-Phi direction (Phi = 1) and at Phi_up, Phi_dn, at the composition GL-T's multistart used, for the four cases.
Usage: python rg3c_gridbottom.py"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import rg_lib as R

Mo = R.Model(); C = Mo.C; B = Mo.B
phi1 = C.assemble({'P': np.eye(2, dtype=complex)}); phi1 /= np.linalg.norm(phi1)
phiu = C.assemble({'P': np.array([[1, 0], [0, 0]], complex)}); phiu /= np.linalg.norm(phiu)
recs = []
for f in ('SCAN_w0.jsonl', 'SCAN_w1.jsonl'):
    recs += [json.loads(l) for l in open(R.GLMF / 'glt' / 'out' / f, encoding='utf-8') if l.strip()]
out = []
for r in recs:
    if r.get('kind') != 'search' or not r.get('ORDER') or r['ORDER'].get('isD5'):
        continue
    o = r['ORDER']; fs = o['from_sol']
    p = Mo.point(r['key'], r['Lb'], fs['y'], fs['s'])
    c = p['c']
    vD5 = float(c @ B.val(Mo.n)); vP1 = float(c @ B.val(phi1)); vPu = float(c @ B.val(phiu))
    print(f"{r['key']} {r['Lb'] / R.MR:.3f} m_R (y {fs['y']:.5f} s {fs['s']:.5f}): V_4(D5) {vD5:.6f} (GL-T {o['lamD5_at']:.6f}); "
          f"V_4(Phi=1) {vP1:.6f} (GL-T multistart minimum {o['minV']:.6f}, stabiliser {o['info']['stab']}); V_4(Phi_up) {vPu:.6f}; "
          f"Phi - D5 {vP1 - vD5:+.6f} ({(vP1 - vD5) / vD5 * 100:+.2f} %)", flush=True)
    out.append(dict(key=r['key'], Lb=r['Lb'], vD5=vD5, vPhi1=vP1, vPhiup=vPu, glt_minV=o['minV'], glt_lamD5=o['lamD5_at']))
json.dump(out, open(HERE / 'rg3c_gridbottom.json', 'w'), indent=1)
print('done', flush=True)
