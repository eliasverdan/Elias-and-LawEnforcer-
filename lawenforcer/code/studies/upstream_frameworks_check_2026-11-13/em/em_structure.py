"""Test EM, step 0 (structure; before the protocol is frozen): the PS-invariant quartic basis of the complex (10,1,3),
the record's G-function invariants in that basis, the eta functionals, and the extreme points of the orbit space
(for the bounded-below test). Output: em_structure_output.txt (stdout), em_structure.npz.
"""
import sys, time
import numpy as np
from scipy.optimize import minimize
import em_lib as L

T0 = time.time()
rng = np.random.default_rng(2026111301)
checks = []


def check(name, cond, detail=''):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}  {detail}", flush=True)


D = L.D
# S1 representation
herm = max(np.abs(T - T.conj().T).max() for T in list(L.T4) + list(L.T2))
c4 = sum(T @ T for T in L.T4); c2 = sum(T @ T for T in L.T2)
check('S1 generators Hermitian; Casimirs 9/2 (SU(4), the 10) and 2 (SU(2), the 3) [classicality NOTE l.84]',
      herm < 1e-13 and np.abs(c4 - 4.5 * np.eye(D)).max() < 1e-12 and np.abs(c2 - 2 * np.eye(D)).max() < 1e-12,
      f'{herm:.1e}')
comm = max(np.abs(a @ b - b @ a).max() for a in L.T4 for b in L.T2)
f12 = np.abs(L.T2[0] @ L.T2[1] - L.T2[1] @ L.T2[0] - 1j * L.T2[2]).max()
check('S2 [SU(4), SU(2)] = 0 and [t1, t2] = i t3 in the 30', comm < 1e-13 and f12 < 1e-13, f'{comm:.1e} {f12:.1e}')

# S3 two-particle irreps
sym, asym, SW = L.two_particle_projectors()
exp_sym = [(12.0, 6.0), (12.0, 0.0), (6.0, 6.0), (6.0, 0.0), (8.0, 2.0)]
exp_asym = [(12.0, 2.0), (6.0, 2.0), (8.0, 6.0), (8.0, 0.0)]
ok = all(abs(s[1] - e[0]) < 1e-9 and abs(s[2] - e[1]) < 1e-9 for s, e in zip(sym + asym, exp_sym + exp_asym))
tot = sum(P for (P, _, _) in sym + asym)
check('S3 C^30 x C^30 = 5 symmetric + 4 antisymmetric PS irreps, multiplicity one each, Casimirs as expected',
      ok and np.abs(tot - np.eye(D * D)).max() < 1e-10,
      ' '.join(f'{n}:{s[1]:.3f},{s[2]:.3f}' for n, s in zip(L.NAMES + L.ASYM_NAMES, sym + asym)))
print('   => exactly 5 PS-invariant quartics Delta^2 Delta*^2 (Schur): J_R(z) = |P_R (z x z)|^2, R in', L.NAMES)
print('      [record count: gauge_loop_so77_2026-11-05/w1/invariants_run4_output.txt "type RRR~R~ ... rank 5"]')

# S4 the record's G-functions in the pp basis
Z = rng.normal(size=(60, D)) + 1j * rng.normal(size=(60, D))
Jm = np.array([L.jvec(z, sym) for z in Z])
Gm = np.array([L.gfun(z) for z in Z])
coef, res, rk, sv = np.linalg.lstsq(Jm, Gm, rcond=None)
fit = np.abs(Jm @ coef - Gm).max() / np.abs(Gm).max()
f_t, f_151, f_13, f_153, f_q = coef.T
check('S4 t^2, |G_(15,1)|^2, |G_(1,3)|^2, |G_(15,3)|^2, q are linear in the J_R', fit < 1e-11, f'{fit:.1e}')
for nm, f in zip(['t^2', 'N151', 'N13', 'N153', 'q'], coef.T):
    print(f'   {nm:5s} = ' + ' + '.join(f'{v:+.6f} J{n}' for v, n in zip(f, L.NAMES)))
t1 = np.abs(f_151 + f_13 + f_153 - (f_q - f_t / 8)).max()
check('S5 record T1: N151 + N13 + N153 = q - t^2/8 (o13_tilt_check.py l.11)', t1 < 1e-11, f'{t1:.1e}')
gd5 = L.gfun(L.Z_D5)
check('S6 record T2 at D5 (delta = 0): N151 = 3/8, N13 = 1/8, N153 = 3/8', np.abs(gd5[1:4] - [.375, .125, .375]).max() < 1e-12,
      str(gd5))
F = np.array([f_t, -f_151, -f_13, -f_153]).T                       # V4 = gam t^2 - c1 N151 - c3 N13 - c13 N153 + c5 I5
svF = np.linalg.svd(F, compute_uv=False)
check('S7 the four G-functions are independent on the decuplet (rank 4 of 5)', svF[-1] > 1e-6 * svF[0], str(svF))
gmet = np.diag(np.array(L.SYM_DIMS, float))                         # Frobenius metric of the tensors Y = sum lam_R P_R
u, s, vt = np.linalg.svd(F.T @ gmet)
nhat = vt[-1]
nhat = nhat / np.sqrt(nhat @ gmet @ nhat) * np.sqrt(D * (D + 1) / 2)   # normalised like t^2 (|P_sym|_F^2 = 465)
if nhat[np.argmax(np.abs(nhat))] < 0:
    nhat = -nhat
print('   I5 (Frobenius-orthogonal complement of the G-functions) = ' + ' + '.join(f'{v:+.6f} J{n}' for v, n in zip(nhat, L.NAMES)))
Minv = np.linalg.inv(np.column_stack([F, nhat]))                    # (gam, c1, c3, c13, c5) = Minv @ lam
eta_A = Minv[1] + 0.5 * Minv[2] - 1.5 * Minv[3]
xD5, xE, xS = L.jvec(L.Z_D5, sym), L.jvec(L.Z_EHAT, sym), L.jvec(L.Z_SINV, sym)
eta_B = 4.0 * (xE - xD5)
tilt_S = xS - xD5
print('   eta_A  (record formula c1 + c3/2 - 3 c13/2 on the G-part) = lam .', np.round(eta_A, 6))
print('   eta_B  = 4 [V4(Ehat) - V4(D5)] at unit norm                = lam .', np.round(eta_B, 6))
print('   x(D5) =', np.round(xD5, 6), ' x(Ehat) =', np.round(xE, 6), ' x(Sinv) =', np.round(xS, 6))
print(f'   decuplet weight of E = {L.E_DECUPLET_WEIGHT:.6f} (E is NOT in the (10,1,3): sextet weight {1 - L.E_DECUPLET_WEIGHT:.6f})')
# complement sensitivity: eta_A with I5 replaced by a single J_R axis
print('   complement sensitivity of eta_A (I5 := J_R instead of the Frobenius complement):')
alts = []
for r in range(5):
    e = np.zeros(5); e[r] = 1.0
    Mi = np.linalg.inv(np.column_stack([F, e]))
    ea = Mi[1] + 0.5 * Mi[2] - 1.5 * Mi[3]
    alts.append(ea)
    print(f'      I5 := J{L.NAMES[r]:8s}: eta = lam .', np.round(ea, 6))
# eta of a pure G-function potential: is eta_B proportional to eta_A on the G-span?
for nm, v in zip(['-N151', '-N13', '-N153', 't^2', 'I5'], [-f_151, -f_13, -f_153, f_t, nhat]):
    print(f'   on {nm:6s}: eta_A = {eta_A @ v:+.6f}  eta_B = {eta_B @ v:+.6f}  tilt_S = {tilt_S @ v:+.6f}')

# S8 PS invariance of the operators
ops = L.build_ops(sym)
E = np.eye(D)
worst = 0.0
for T in [L.T4[0], L.T4[7], L.T4[14], L.T2[0], L.T2[2]]:
    g1 = np.kron(T, E) - np.kron(E, T.T)          # particle x antiparticle
    g2 = np.kron(T, E) + np.kron(E, T)
    for O in ops['C1']:
        worst = max(worst, np.abs(O @ g1 - g1 @ O).max())
    for O in ops['C2']:
        worst = max(worst, np.abs(O @ g2 - g2 @ O).max())
check('S8 all gauge and contact operators commute with the PS generators (C1: T x 1 - 1 x T^T; C2: T x 1 + 1 x T)',
      worst < 1e-11, f'{worst:.1e}')
# S9 the symmetric part of gauge exchange is the moment map: sum_A (z^dag T z)^2 = 4 N151 (SU(4)), 8 N13 (SU(2))
z = Z[0]
mu4 = sum(np.real(np.vdot(z, T @ z)) ** 2 for T in L.T4); mu2 = sum(np.real(np.vdot(z, T @ z)) ** 2 for T in L.T2)
g = L.gfun(z)
check('S9 |mu_4|^2 = 4 N151 and |mu_R|^2 = 8 N13', abs(mu4 - 4 * g[1]) < 1e-9 * mu4 and abs(mu2 - 8 * g[2]) < 1e-9 * mu2,
      f'{mu4 / g[1]:.6f} {mu2 / g[2]:.6f}')

# S10 orbit space: extreme points of conv{x(z)} by support-function sampling
Pstack = np.array([P for (P, _, _) in sym])


def supp(w, z0):
    W = np.einsum('r,rab->ab', w, Pstack)
    def fg(v):
        z = v[:D] + 1j * v[D:]
        nz = np.vdot(z, z).real
        u = np.kron(z, z)
        Wu = W @ u
        num = np.vdot(u, Wu).real
        gz = 2.0 * (Wu.reshape(D, D) @ z.conj())            # d num / d z*
        gr = 2.0 * (gz / nz ** 2 - 2.0 * num / nz ** 3 * z) # d f / d z* times 2 -> real gradient
        return num / nz ** 2, np.concatenate([gr.real, gr.imag])
    r = minimize(fg, np.concatenate([z0.real, z0.imag]), jac=True, method='L-BFGS-B', options={'maxiter': 2000, 'gtol': 1e-11})
    z = r.x[:D] + 1j * r.x[D:]
    return r.fun, z / np.linalg.norm(z)


# gradient check
w = rng.normal(size=5); z0 = rng.normal(size=D) + 1j * rng.normal(size=D)
W = np.einsum('r,rab->ab', w, Pstack)
def f_only(z):
    u = np.kron(z, z); return np.vdot(u, W @ u).real / np.vdot(z, z).real ** 2
dz = rng.normal(size=D) + 1j * rng.normal(size=D); h = 1e-6
fd = (f_only(z0 + h * dz) - f_only(z0 - h * dz)) / (2 * h)
u0 = np.kron(z0, z0); nz = np.vdot(z0, z0).real; Wu = W @ u0; num = np.vdot(u0, Wu).real
gz = 2.0 * (Wu.reshape(D, D) @ z0.conj()); gr = 2.0 * (gz / nz ** 2 - 2.0 * num / nz ** 3 * z0)
an = (gr.real @ dz.real + gr.imag @ dz.imag)
check('S10a gradient of the support function', abs(fd - an) < 1e-6 * max(1, abs(fd)), f'{fd:.8f} {an:.8f}')

dirs = [np.eye(5)[r] * s for r in range(5) for s in (1, -1)]
dirs += [eta_A, -eta_A, eta_B, -eta_B]
dirs += list(rng.normal(size=(500, 5)))
pts = []
NST = 6
for k, w in enumerate(dirs):
    w = np.asarray(w, float)
    best = None
    for st in range(NST):
        z0 = rng.normal(size=D) + 1j * rng.normal(size=D)
        fval, z = supp(w, z0)
        if best is None or fval < best[0] - 1e-12:
            best = (fval, z)
    pts.append(L.jvec(best[1], sym))
    if k % 100 == 0:
        print(f'   support direction {k}/{len(dirs)}  ({time.time() - T0:.0f} s)', flush=True)
pts = np.array(pts)
# cluster
uniq = []
for p in pts:
    if not any(np.abs(p - q).max() < 1e-5 for q in uniq):
        uniq.append(p)
uniq = np.array(uniq)
print(f'S10 extreme points found: {len(uniq)} distinct (of {len(pts)} directions, {NST} starts each)')
if len(uniq) <= 40:
    for p in uniq:
        print('    x =', np.round(p, 6))
allx = np.vstack([uniq, xD5, xE, xS, Jm / (np.linalg.norm(Z, axis=1) ** 4)[:, None]])
np.savez('em_structure.npz', F=F, nhat=nhat, Minv=Minv, eta_A=eta_A, eta_B=eta_B, tilt_S=tilt_S, xD5=xD5, xE=xE, xS=xS,
         hull=allx, coefG=coef, alts=np.array(alts))
print(f'\n{sum(checks)}/{len(checks)} checks passed ({time.time() - T0:.0f} s)')
