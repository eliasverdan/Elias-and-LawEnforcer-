"""RR5 pre-freeze machinery probe: dimensions and timings only, at a point outside every evaluation set
(Lambda_b = 5e16 GeV, lambda_N = 0.05: GL-S's K4 and GL-W's K11 timing point class). No tolerance, no outcome at an
evaluation point, no metric number is printed. Usage: python rr5_probe.py > rr5_probe_run1_output.txt"""
import sys, time, math
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import rr5_lib as L

t0 = time.time(); b = L.RR5(need_cache=False); S = b.S
print(f'engine loaded in {time.time() - t0:.0f} s; n = {b.n}, K = {b.K}, dim E (parity-even) = {b.nE}', flush=True)
t0 = time.time(); names, LibX, LibI = L.build_library(S, nlib=400)
print(f'library of 400 random + {len(names)} special directions in {time.time() - t0:.1f} s', flush=True)
chk = max(np.abs(S.M.B.val(LibX[j]) - LibI[j]).max() for j in (0, 5, 25, 300))
print(f'batch invariants against GL-S Basis.val at 4 points: max difference {chk:.1e}', flush=True)
b.LibX = LibX; b.LibI = LibI; b.spnames = names; b.nsp = len(names)
b.iD5 = [names.index('D5_R'), names.index('D5_L')]; b.ID5 = LibI[b.iD5]
t0 = time.time(); su = b.up(); print(f'up-run to 3e16 in {time.time() - t0:.1f} s', flush=True)
t0 = time.time(); sol, Lx = b.flow(0.05 * b.cN, 5e16); print(f'LSODA flow (timing point) in {time.time() - t0:.1f} s, nfev {sol.nfev}', flush=True)
t0 = time.time(); sol2, Lx = b.flow(1e4 * b.cN, 5e16); print(f'LSODA flow at lambda_N = 1e4 (timing point) in {time.time() - t0:.1f} s, nfev {sol2.nfev}', flush=True)
c = sol.sol(0.5 * Lx)
rng = np.random.default_rng(3)
t0 = time.time(); fv = L.GR.FastVS(S, c / np.abs(LibI @ c).mean()); tb = time.time() - t0
t0 = time.time()
for s in rng.normal(size=(4, b.n)):
    L._lbfgs_one(fv, s, 1e-7, 1e-11, None)
tl = (time.time() - t0) / 4
print(f'FastVS build {tb:.1f} s; one L-BFGS run (gtol 1e-7, no early stop) {tl:.2f} s on average of 4', flush=True)
