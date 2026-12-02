"""Pre-freeze code tests for bd_common.py (no verdict-deciding quantity: tree tensors at t = 0, random points, and one
RK4 step of h = -0.01). Usage: python bd_unit.py
"""
import os
import sys
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '8')
os.environ.setdefault('OMP_NUM_THREADS', os.environ['OPENBLAS_NUM_THREADS'])
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import bd_common as BC  # noqa: E402
import numpy as np  # noqa: E402
import gw_common as GC  # noqa: E402
import e2e_common as EC  # noqa: E402
from ro_common import vector_mass2  # noqa: E402

T0 = time.time()


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


rng = np.random.default_rng(99)
E = BC.setup()
log(f"setup: Yukawa choice {E['choice']}; tree K_phi(QD5) eigenvalues {np.round(E['K0_eig'], 6).tolist()}; "
    f"kernel dim {E['ker'].shape[1]}")
kap = 1.07
lam0 = E['lam_spec'] + kap*E['lam_X']
Y0, g0 = E['Y0'], E['g0']
L0 = BC.Lmat(lam0)
# 1. block structure
odd = max(float(np.max(np.abs(lam0[:72, :72, :72, 72:]))), float(np.max(np.abs(lam0[:72, 72:, 72:, 72:]))))
log(f'odd-phi blocks of lam0 (HHH phi, H phi phi phi): max |.| = {odd:.1e}')
Pi = BC.P10 + BC.P6 + BC.PPHI
log(f'projectors: |P10+P6+Pphi - 1| {np.max(np.abs(Pi - np.eye(80))):.1e}; idempotent '
    f'{max(np.max(np.abs(P @ P - P)) for P in (BC.P10, BC.P6, BC.PPHI)):.1e}; ranks '
    f'{[round(float(np.trace(P))) for P in (BC.P10, BC.P6, BC.PPHI)]}; |P10 XD5 - XD5| {np.max(np.abs(BC.P10 @ BC.XD5 - BC.XD5)):.1e}')
# 2. Pot80 at phi = 0 vs the parent's PotT2 (t = ln 0.3)
t = float(np.log(0.3))
pot = BC.Pot80(lam0, Y0, g0, t, Y0)
p2 = GC.PotT2(GC.Hblock(lam0), GC.Pblock(lam0), t, g0, GC.yM_of(Y0))
ev, eg = 0.0, 0.0
for _ in range(5):
    q = rng.normal(size=72)*0.1
    a, ga = pot(np.concatenate([q, np.zeros(8)]))
    b, gb = p2(q)
    ev = max(ev, abs(a - b)/abs(b))
    eg = max(eg, float(np.max(np.abs(ga[:72] - gb))/np.max(np.abs(gb))), float(np.max(np.abs(ga[72:]))/np.max(np.abs(gb))))
log(f'Pot80(phi = 0) vs parent PotT2 at t = ln 0.3, 5 random q: value rel {ev:.1e}, gradient rel {eg:.1e}')
# 3. batch vs single, with a PS-invariant mass matrix
M2 = BC.M2_of(np.array([-3e-3, 2e-3, 1e-2]))
potm = BC.Pot80(lam0, Y0, g0, t, Y0, M2=M2)
Xr = rng.normal(size=(80, 20))*0.15
Xr[:, -1] *= 6.0      # one beyond the wall
Vb, Gb = potm.batch(Xr)
ev = eg = 0.0
for i in range(20):
    a, ga = potm(Xr[:, i])
    ev = max(ev, abs(a - Vb[i])/max(abs(a), 1e-300))
    eg = max(eg, float(np.max(np.abs(ga - Gb[:, i]))/np.max(np.abs(ga))))
log(f'batch vs single (20 random x, phi != 0, M2 != 0, one beyond the wall): value rel {ev:.1e}, gradient rel {eg:.1e}')
# 4. gradients vs central differences
worst = {}
for name, f in (('Veff M2=0', pot), ('Veff M2', potm), ('R80', lambda x: BC.R80g(x, L0))):
    w_ = 0.0
    for i in range(4):
        x = Xr[:, i] if i < 3 else Xr[:, -1]
        g = f(x)[1]
        for _ in range(6):
            d = rng.normal(size=80)
            d /= np.linalg.norm(d)
            hh = 1e-6*np.linalg.norm(x)
            fd = (f(x + hh*d)[0] - f(x - hh*d)[0])/(2*hh)
            an = float(g @ d)
            w_ = max(w_, abs(fd - an)/max(abs(an), abs(fd), 1e-300))
    worst[name] = w_
log(f'analytic gradients vs central differences (4 points x 6 directions): {dict((k, f"{v:.1e}") for k, v in worst.items())}')
# 5. mass matrices
x = Xr[:, 0]
S = (L0 @ np.kron(x, x)).reshape(80, 80)/2
Hfd = np.zeros((80, 80))
h = 1e-5
for a in range(80):
    e = np.zeros(80)
    e[a] = h
    Hfd[:, a] = (BC.quartic80(x + e, L0)[1] - BC.quartic80(x - e, L0)[1])/(2*h)
log(f'scalar mass matrix lam.(xx)/2 vs FD Hessian of V_4: rel {np.max(np.abs(S - Hfd))/np.max(np.abs(S)):.1e}')
wv = pot.w[:, None]*np.einsum('xab,b->xa', BC.THETA, x)
MV = wv @ wv.T
MV2 = vector_mass2(BC.MODEL, g0, x)
log(f'vector mass matrix vs ro_common.vector_mass2: rel {np.max(np.abs(MV - MV2))/np.max(np.abs(MV2)):.1e}')
# fermion: H-only part vs yM H; Dirac part with yD
q = rng.normal(size=72)
M = np.tensordot(np.concatenate([q, np.zeros(8)]), Y0, axes=(0, 0))
log(f'fermion mass matrix at phi = 0: |M[8:,8:] - yM H| {np.max(np.abs(M[8:, 8:] - EC.YM*EC.H_of(q))):.1e}, |rest| '
    f'{max(np.max(np.abs(M[:8, :])), np.max(np.abs(M[:, :8]))):.1e}')
# wall at phi = 0 vs e2e wall_part
qw = rng.normal(size=72)
qw *= 1.05/(EC.YM*np.max(np.linalg.svd(EC.H_of(qw), compute_uv=False)))
a, ga = BC.wall80(np.concatenate([qw, np.zeros(8)]), Y0)
b, gb = EC.wall_part(qw, 1.0)
log(f'wall at phi = 0 vs e2e wall_part (beyond the wall): value rel {abs(a - b)/abs(b):.1e}, gradient rel '
    f'{np.max(np.abs(ga[:72] - gb))/np.max(np.abs(gb)):.1e}')
# 6. tree doublet kernel: Phi structure
G = EC.H_of(BC.QD5) @ EC.H_of(BC.QD5).conj().T
w, U = np.linalg.eigh(EC.Bc_of(G))
log(f'B_c(G) at D5: eigenvalues {np.round(w, 6).tolist()}; kernel doublets: share of |Phi|^2 in the light R direction '
    f'{[round(float(np.linalg.norm(BC.phi_mat(E["ker"][:, j]) @ U[:, 0])**2), 8) for j in range(E["ker"].shape[1])]}')
# 7. one RK4 step: rk4m_step vs gw_common.rk4_step (h = -0.01), and the closure
t1 = time.time()
la, Ya, ga_ = GC.rk4_step(E['eng'], lam0, Y0, g0, -0.01)
log(f'gw_common.rk4_step h = -0.01: {time.time() - t1:.1f} s')
t1 = time.time()
lb, Yb, gb_, mb, od = BC.rk4m_step(E['eng'], lam0, Y0, g0, np.array([0.0, 0.0, 1.0]), -0.01)
log(f'rk4m_step h = -0.01: {time.time() - t1:.1f} s; |dlam| {np.max(np.abs(la - lb)):.1e}, |dY| {np.max(np.abs(Ya - Yb)):.1e}, '
    f'|dg| {np.max(np.abs(ga_ - gb_)):.1e}; m {mb.tolist()}; closure residual {od:.1e}')
del la, lb, Ya, Yb
# 8. timing
x = Xr[:, 1]
t1 = time.time()
for _ in range(10):
    pot(x)
ts = (time.time() - t1)/10
t1 = time.time()
for n in (32, 120):
    Xn = rng.normal(size=(80, n))*0.1
    t2 = time.time()
    pot.batch(Xn)
    log(f'batched evaluation of {n} points: {time.time() - t2:.2f} s')
log(f'single evaluation: {ts*1e3:.1f} ms')
# 9. the tree minimum on the 80-sphere at t = 0 (kappa 1.07)
ss = BC.sphere_starts(E['ker'])
R0 = BC.R80(BC.XD5, L0)
t1 = time.time()
fs = BC.sphere_min80(L0, ss, abs(R0), Y0)
e = np.concatenate([np.zeros(72), E['ker'][:, 0]])
Rd = BC.R80(e, L0)
pred = R0*Rd/(R0 + Rd)
log(f'tree 80-sphere minimum at kappa 1.07 ({time.time() - t1:.0f} s, {fs["n"]} starts): Rmin {fs["Rmin"]:.12e} vs '
    f'R_D5 R_d/(R_D5 + R_d) = {pred:.12e} (rel {abs(fs["Rmin"] - pred)/pred:.1e}); R_D5 {R0:.6e}, R_d {Rd:.6e}; '
    f'minimiser: phi share {fs["cls"]["phi_share"]:.6f} (pred {R0/(R0 + Rd):.6f}), H {fs["cls"]["H"]}, '
    f'phi in light R {fs["cls"].get("phi_in_light_R")}')
Rphi = [BC.R80(np.concatenate([np.zeros(72), w_/np.linalg.norm(w_)]), L0) for w_ in rng.normal(size=(50, 8))]
log(f'tree phi^4: R_phi over 50 random phi directions: min {min(Rphi):.10e} max {max(Rphi):.10e}')
# 10. batched L-BFGS vs scipy on the t = 0 potential (mu = 1) near the D5 ray
pot1 = BC.Pot80(lam0, Y0, g0, 0.0, Y0)
r = BC.radial80(pot1, BC.ND5, 1.0)
log(f't = 0 radial minimum on D5 (the parent Q4 point, reported there as rho* 0.3707, V -3.88e-4): rho {r["rho_eq"]:.6f}, '
    f'V {r["V"]:.6e}, GW {r["GW"]}')
xr = r['s']*BC.ND5
st = BC.arena_starts(xr, E['ker'])
sub = [st[i] for i in (0, 3, 10, 30, 60, 85, 95, 100, 110, 119)]
X0 = np.array([s[1] for s in sub]).T
scale = abs(r['V'])
t1 = time.time()
Xb, Fb, Gb, info = BC.lbfgs_batch(lambda X: tuple((v/scale if i == 0 else v/scale) for i, v in enumerate(pot1.batch(X))),
                                  X0, iters=400, step0=1e-2*r['s'])
log(f'batched L-BFGS on 10 starts: {time.time() - t1:.0f} s, {info}')
for i, s_ in enumerate(sub):
    Vp, xp, nitp = BC.polish(pot1, Xb[:, i], scale)
    Vd, xd, nitd = BC.polish(pot1, s_[1], scale)
    log(f'  {s_[0]:>22}: batch {Fb[i]*scale:+.10e} -> polished {Vp:+.10e} ({nitp} it) | direct scipy {Vd:+.10e} '
        f'({nitd} it) | same orbit {BC.same_orbit80(xp, xd)}; phi share {BC.classify80(xp, Y0)["phi_share"]:.2e}')
log('done')
