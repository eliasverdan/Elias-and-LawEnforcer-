"""Pre-freeze code tests for fd_common (step 1). Random Yukawas only: no quantity of the record's model is computed.
Usage: python dev/fd_unit.py > dev/fd_unit_run<k>_output.txt
"""
import sys
import time
import types
import pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import fd_common as FD  # noqa: E402
import numpy as np  # noqa: E402

t0 = time.time()
rng = np.random.default_rng(7)
n = 80
Z = rng.normal(size=(n, 16, 16)) + 1j*rng.normal(size=(n, 16, 16))
Y = (Z + np.swapaxes(Z, 1, 2))/2
print('S1 pinned:', FD.S1_FROZEN, '| B =', FD.B)
F = FD.step1_forms(Y)
print(f'forms built [{time.time() - t0:.1f} s]')
ok = True


def rep(name, val, tol):
    global ok
    good = bool(val <= tol)
    ok &= good
    print(f'{name}: {val:.3e} (tol {tol:.0e}) {"PASS" if good else "FAIL"}')


# U1: lam_of_form(T_full, b) equals the engine's three_channels(fermion_tensor(Y))/g^2
eng_like = types.SimpleNamespace(nS=n, nF=16)
ft = FD.Engine.fermion_tensor(eng_like, Y)
lam_e = FD.tc(ft)/FD.EC.GSQ
lam_f = FD.lam_of_form(F['T_full'], FD.B)
rep('U1 lam_of_form(T_full, b) vs engine', float(np.max(np.abs(lam_f - lam_e))/np.max(np.abs(lam_e))), 1e-12)
del ft, lam_e
# U2: T_J + T_JL + 2 T_O = T_full
d = F['T_J'] + F['T_JL'] + 2*F['T_O'] - F['T_full']
rep('U2 T_J + T_JL + 2 T_O - T_full', float(np.max(np.abs(d))/np.max(np.abs(F['T_full']))), 1e-12)
del d
# U3, U4, U5 at 5 random points
lamX = FD.lam_XF(F)
for i in range(5):
    x = rng.normal(size=n)
    P, J2, JL2, O2 = FD.trace_pieces_direct(x, Y)
    vals = [FD.form_value(F['T_full'], x), FD.form_value(F['T_J'], x), FD.form_value(F['T_JL'], x),
            2*FD.form_value(F['T_O'], x)]
    dirs = [P, J2, JL2, O2]
    rel = max(abs(a - b)/abs(b) for a, b in zip(vals, dirs))
    rep(f'U3 point {i}: forms vs matrix traces (full, J, J_L, 2 O O^dag)', rel, 1e-12)
    w1, w2 = FD.V4(lamX, x), FD.W_F_direct(x, Y)
    rep(f'U4 point {i}: V4(lam_XF) vs W_F direct', abs(w1 - w2)/abs(w2), 1e-12)
    v1, v2 = FD.V4(lam_f, x), FD.B*P
    rep(f'U5 point {i}: V4(lam_of_form(T_full, b)) vs b Tr(M^dag M)^2', abs(v1 - v2)/abs(v2), 1e-12)
# U6: K_phi is the phi Hessian of V4 at x = (q, 0)
q = rng.normal(size=72)
K = FD.K_phi(lamX, q)
x0 = np.concatenate([q, np.zeros(8)])
h = 1e-3
Hn = np.zeros((8, 8))
for a in range(8):
    for b_ in range(8):
        ea, eb = np.zeros(80), np.zeros(80)
        ea[72 + a] = h
        eb[72 + b_] = h
        Hn[a, b_] = (FD.V4(lamX, x0 + ea + eb) - FD.V4(lamX, x0 + ea - eb) - FD.V4(lamX, x0 - ea + eb)
                     + FD.V4(lamX, x0 - ea - eb))/(4*h*h)
rep('U6 K_phi vs finite-difference phi Hessian of V4', float(np.max(np.abs(K - Hn))/np.max(np.abs(K))), 1e-6)
ps = FD.portal_summary(K)
print('U6 portal_summary on a random tensor (no meaning):', {k: v for k, v in ps.items() if k != 'eig_all'})
# U7: the phi-sphere minimiser on lam_f (positive: b Tr (M^dag M)^2 >= 0)
m = FD.phi_quartic_min(lam_f, n_starts=200, n_polish=5)
nm = FD.phi_quartic_named(lam_f)
good = m['min'] <= min(nm.values()) + 1e-12 and m['min'] >= -1e-12
ok &= good
print(f"U7 phi-sphere min {m['min']:.6e} <= named {min(nm.values()):.6e} and >= 0: {'PASS' if good else 'FAIL'}")
print(f'ALL {"PASS" if ok else "FAIL"} [{time.time() - t0:.1f} s]')
