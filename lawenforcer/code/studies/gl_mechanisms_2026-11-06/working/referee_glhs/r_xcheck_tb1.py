"""Referee GL-HS: cross-check of the tan b -> 1 pocket with GL-HS's own glhs_lib.conditions and GL-H's light_state
(read-only import), at the referee's exact blocks. Usage: python r_xcheck_tb1.py -> printed output."""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import r_common as R
sys.path.insert(0, str(R.GLHS))
import glhs_lib as G
P = R.Ref(fast=True)
mp = np.load(R.GLHS / 'maps' / '0.4D_mR_B1.npz', allow_pickle=True); Lb = float(mp['combos'][1][0])
for l in open(pathlib.Path(__file__).resolve().parent / 'r_tb1_0.4D_mR_Lc_-1.jsonl'):
    r = json.loads(l)
    if r['tanb'] not in (0.985, 0.99, 0.9965):
        continue
    y, s = r['y'], r['s']
    su, ok = P.up(0.4, 'D', y, s, Lb); sd = P.down(su, P.c0(1e4, 1.0, 1.0), Lb, nsave=200)
    Mu, Md, _ = P.blocks(sd.sol(math.log(R.MR)))
    c = G.conditions(tuple(np.array([x]) for x in (Mu[0, 0].real, Mu[1, 1].real, Mu[0, 1].real)),
                     tuple(np.array([x]) for x in (Md[0, 0].real, Md[1, 1].real, Md[0, 1].real)), np.array([y]), np.array([s]), -1)
    beta = math.atan(float(c['tb'][0])); d = np.array([float(c['cd'][0]), float(c['sd'][0])])
    w, U = np.linalg.eigh(np.real(Mu)); u0 = U[:, 0].astype(complex)
    LS = G.L.GLH.light_state(np.real(Mu).astype(complex), np.real(Md).astype(complex), u0, d, beta)
    print(f"tan b {r['tanb']}: glhs_lib.conditions: R_G {float(c['RG'][0]):+.2e}, S1 {bool(c['S1'][0])}, S1 margin {float(c['S1_margin'][0]):+.3e}, "
          f"|E| {float(c['Enorm'][0]):.4f}, lam {float(c['lam'][0]):.5f}; GL-H light_state: lam {LS['lam']:.5f}, lowest {LS['lowest']}, "
          f"|E| {LS['Enorm']:.4f}, eig {np.round(LS['eig'], 5).tolist()} (referee: lam {r['lam_h']:.5f}, |E| {r['E']:.4f}, S1 {r['S1']})", flush=True)
