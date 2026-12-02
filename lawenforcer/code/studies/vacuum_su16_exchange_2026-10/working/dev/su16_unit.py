"""Pre-freeze tests for su16_check.py. Random Yukawas for the tensor identity; the record's kappa = 0 tensor (lam_spec) for
the SU(2)_R rotation code and the H closed form. No quantity of the su(16) model is computed.
Usage: python dev/su16_unit.py > dev/su16_unit_run<k>_output.txt
"""
import sys
import time
import pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import su16_check as SC  # noqa: E402
import numpy as np  # noqa: E402
BC, FD, TV = SC.BC, SC.FD, SC.TV
T0 = time.time()
ok = True


def rep(name, val, tol):
    global ok
    good = bool(val <= tol)
    ok &= good
    print(f'{name}: {val:.3e} (tol {tol:.0e}) {"PASS" if good else "FAIL"}', flush=True)


rng = np.random.default_rng(11)
Z = rng.normal(size=(80, 16, 16)) + 1j*rng.normal(size=(80, 16, 16))
Y = (Z + np.swapaxes(Z, 1, 2))/2
lX = SC.su16_exchange(Y)
w = max(abs(FD.V4(lX, x) - SC.W16_direct(x, Y))/abs(SC.W16_direct(x, Y)) for x in rng.normal(size=(6, 80)))
rep('U1 su16_exchange = W16 from the matrices (random Y, 6 points)', w, 1e-12)
del lX
E = BC.setup()
lam = E['lam_spec']
h = 0.0
for _ in range(5):
    q = rng.normal(size=72)
    h = max(h, abs(FD.V4(lam, np.concatenate([q, np.zeros(8)])) - SC.H_closed(q, 0.0))/abs(SC.H_closed(q, 0.0)))
rep('U2 H closed form at kappa = 0 (record): (1/b) S', h, 1e-12)
L = BC.Lsparse(lam)
M2 = -0.3*SC.PH - 0.2*SC.PPHI
inv = 0.0
for _ in range(3):
    x = rng.normal(size=80)*0.1
    for X in SC.R_GEN:
        for th in (0.3, 1.1, np.pi):
            inv = max(inv, abs(SC.tree_V(L, M2, SC.rotation(X, th) @ x) - SC.tree_V(L, M2, x))/abs(SC.tree_V(L, M2, x)))
rep('U3 SU(2)_R invariance of the record tree potential with invariant masses', inv, 1e-12)
xr = SC.rotation(SC.R_GEN[0], np.pi) @ (SC.RHO*SC.XD5)
Hr = SC.EC.H_of(xr[:72])
G = Hr @ Hr.conj().T
Rdens = np.real(np.einsum('iaib->ab', G.reshape(4, 2, 4, 2)))
print('U4 the Weyl rotation of D5: R-index density', np.round(np.diag(Rdens), 8).tolist(), '(expected (0, rho^2): R down)')
ok &= bool(abs(Rdens[0, 0]) < 1e-12 and abs(Rdens[1, 1] - SC.RHO**2) < 1e-12)
print('generators of SU(2)_R:', SC.R_GEN)
print(f'ALL {"PASS" if ok else "FAIL"} [{time.time() - T0:.0f} s]')
