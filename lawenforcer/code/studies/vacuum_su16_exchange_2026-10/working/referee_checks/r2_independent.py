"""Referee r2: independent recomputation on the su(16) slice from the record's matrices (rcommon), then a comparison with
run 1's json and, last, with the test's own tensors.

A. Identities: my Y0 against the record's construction; Tr M^dag M = 4 g^2 |x|^2 as a quadratic form; W16 as the exchange
   of the traceless (su(16)-adjoint) projection of M^dag M (explicit 255-generator basis), with and without the singlet;
   the Majorana arena (P = 0_L + X) and ITER_05's -c (q - t^2/16); Tr D_E^2 = 2 Tr P and Tr D_E^4 = 2 Tr P^2.
B. Per kappa: R at D5, E, spread; eta_eff; my own 80-sphere minimum; portals by exact polarisation; the phi quartic
   (coordinates, random doublet directions, unitary, own phi-sphere minimum); Q, the tuned ratio, d_eff, the depths
   evaluated directly; the phi mass spectrum at D5; the SU(2)_R orbit; the whole rank-one (U(8)) orbit's lowest portal.
C. Unbroken algebras and electric charge at D5 and at the doublet-only vacuum.
D. Comparison with run 1's json; E. the test's tensors against my matrices.
Usage: python r2_independent.py > r2_independent_run<k>_output.txt
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rcommon as R  # noqa: E402  (ro_common first: numpy from scripts/_deps)
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
T0 = time.time()
OUT = {}
W = HERE.parent


def log(s):
    print(f'{s} [{time.time() - T0:.0f} s]', flush=True)


rng = np.random.default_rng(31415)
B, GSQ, RHO = R.B, R.GSQ, R.RHO
log(f'constants: g {R.G}, b {B!r}, yM^2 {R.YM**2:.12f} = 1/b {1/B:.12f}, rho* {RHO!r}; choice {R.CHOICE}, '
    f'residuals {R.RESID}')

# ---------------------------------------------------------------- A0. my batched value/gradient against the invariants
cg = dict(a2=0.7*B, a11=0.3*B, aO=-0.2*B, dl=0.05)
Z = rng.normal(size=(80, 3))*0.3
Vb, Gb = R.V4_grad_batch(Z, cg)
dv = max(abs(Vb[j] - R.V4(Z[:, j], cg))/abs(Vb[j]) for j in range(3))
gd = 0.0
for i in range(80):
    dz = np.zeros((80, 3))
    dz[i] = 1e-6
    Vp, _ = R.V4_grad_batch(Z + dz, cg)
    Vm, _ = R.V4_grad_batch(Z - dz, cg)
    gd = max(gd, float(np.max(np.abs((Vp - Vm)/2e-6 - Gb[i]))/np.max(np.abs(Gb))))
log(f'A0. batched V4 vs invariants {dv:.1e}; batched gradient vs central differences {gd:.1e} (aO, dl on)')
OUT['A0'] = dict(value=dv, grad=gd)

# ---------------------------------------------------------------- A1. my Y0 against the record's construction
sys.path.insert(0, str(W.parent.parent/'vacuum_e2e_2026-10'/'working'))
import e2e_common as EC  # noqa: E402  (record module; only its constants and MODEL are used here)
rng_r = np.random.default_rng(20261021)                 # gw_common.setup_engine's seed and loop order
choice = None
for cpj in (False, True):
    for ch in (False, True):
        r_ = R.RC.invariance_residual(EC.MODEL.build_Y(EC.G_COUP, EC.YM, cpj, ch), EC.MODEL.theta, EC.MODEL.tauF,
                                      rng_r)
        if r_ < 1e-9 and choice is None:
            choice = (cpj, ch)
Y0rec = EC.MODEL.build_Y(EC.G_COUP, EC.YM, *choice)
log(f'A1. record construction choice {choice}; my Y0 equals it bit for bit: {bool(np.array_equal(Y0rec, R.Y0))}; '
    f'record rho_tree {EC.cfg_params("R")["r_w"]!r} vs mine {RHO!r}; record b {EC.B!r}')
OUT['A1'] = dict(choice=list(choice), equal=bool(np.array_equal(Y0rec, R.Y0)))

# ---------------------------------------------------------------- A2. Tr M^dag M as a quadratic form
t16 = np.real(np.einsum('aji,bjk->abik', np.conj(R.Y0), R.Y0).trace(axis1=2, axis2=3))
t16 = (t16 + t16.T)/2
dev_t = float(np.max(np.abs(t16 - 4*GSQ*np.eye(80))))/(4*GSQ)
xs = rng.normal(size=(6, 80))
dev_x = max(abs(R.invariants(x)['TrP'] - 4*GSQ*(x @ x))/(4*GSQ*(x @ x)) for x in xs)
blocks = {nm: float(np.max(np.abs(np.diag(t16)[sl] - 4*GSQ)))/(4*GSQ) for nm, sl in (('H', slice(0, 72)),
                                                                                     ('phi', slice(72, 80)))}
log(f'A2. Tr M^dag M = x.t.x with max|t - 4 g^2 1|/(4 g^2) = {dev_t:.1e} (diagonal by block {blocks}); at random x '
    f'{dev_x:.1e}. 4 g^2 = {4*GSQ:.12f}')
OUT['A2'] = dict(dev_matrix=dev_t, dev_points=dev_x)

# ---------------------------------------------------------------- A3. W16 = exchange of the traceless projection
T16 = np.array(R.RC.su(16))                           # 255 Hermitian generators, Tr T^a T^b = delta/2
gram = np.real(np.einsum('aij,bji->ab', T16, T16))
log(f'A3. su(16) basis: {T16.shape[0]} generators, max|Tr T^a T^b - delta/2| = '
    f'{float(np.max(np.abs(gram - np.eye(255)/2))):.1e}, max|Tr T^a| = {float(np.max(np.abs(np.trace(T16, axis1=1, axis2=2)))):.1e}')
d3 = dict(proj=0.0, gens=0.0, singlet=0.0)
for x in rng.normal(size=(6, 80)):
    P = R.Pm(x)
    trP, trP2 = float(np.real(np.trace(P))), float(np.real(np.trace(P @ P)))
    W16 = -B*(trP2 - trP**2/16)
    P0 = P - trP/16*np.eye(16)
    d3['proj'] = max(d3['proj'], abs(-B*float(np.real(np.trace(P0 @ P0))) - W16)/abs(W16))
    ca = np.real(np.einsum('aij,ji->a', T16, P))
    d3['gens'] = max(d3['gens'], abs(-2*B*float(ca @ ca) - W16)/abs(W16))
    c0 = trP/np.sqrt(32)                              # T^0 = 1/sqrt 32: Tr T^0 T^0 = 1/2
    d3['singlet'] = max(d3['singlet'], abs(-2*B*(float(ca @ ca) + c0*c0) - (-B*trP2))/abs(B*trP2))
log(f'A3. W16 = -b |P - Tr P/16|^2 to {d3["proj"]:.1e}; = -2b sum_a (Tr T^a P)^2 over su(16) to {d3["gens"]:.1e}; '
    f'adding the u(1) singlet T^0 = 1/sqrt32 at the same coupling gives -b Tr P^2 (mode (d)) to {d3["singlet"]:.1e}')
OUT['A3'] = d3

# ---------------------------------------------------------------- A4. the Majorana arena and ITER_05's form
d4 = dict(blocks=0.0, X_vs_HH=0.0, W16_vs_S_T=0.0, c_iter=0.0)
for _ in range(6):
    q = rng.normal(size=72)
    x = np.concatenate([q, np.zeros(8)])
    P = R.Pm(x)
    H = R.H_of(q)
    X = P[8:, 8:]
    d4['blocks'] = max(d4['blocks'], float(np.max(np.abs(P[:8, :])))/float(np.max(np.abs(P))))
    cand = [R.YM**2*(H @ H.conj().T), R.YM**2*np.conj(H @ H.conj().T)]
    d4['X_vs_HH'] = max(d4['X_vs_HH'], min(float(np.max(np.abs(X - c_))) for c_ in cand)/float(np.max(np.abs(X))))
    iv = R.invariants(x)
    W16 = -B*(iv['TrP2'] - iv['TrP']**2/16)
    d4['W16_vs_S_T'] = max(d4['W16_vs_S_T'], abs(W16 + (iv['S'] - iv['T']**2/16)/B)/abs(W16))
    qq, tt = float(np.real(np.trace(X @ X))), float(np.real(np.trace(X)))
    d4['c_iter'] = max(d4['c_iter'], abs(W16 - (-B*(qq - tt*tt/16)))/abs(W16))
    sp = B*qq
    d4.setdefault('spec_vs_S_over_b', 0.0)
    d4['spec_vs_S_over_b'] = max(d4['spec_vs_S_over_b'], abs(sp - iv['S']/B)/abs(sp))
log(f'A4. at phi = 0: P_LL = P_LR = 0 to {d4["blocks"]:.1e}; P_RR = X = yM^2 (H H^dag) up to conjugation to '
    f'{d4["X_vs_HH"]:.1e}; W16 = -(1/b)(S - T^2/16) to {d4["W16_vs_S_T"]:.1e}; with q = Tr X^2, t = Tr X (the spectral '
    f'quartic is b q to {d4["spec_vs_S_over_b"]:.1e}): kappa W16 = -c (q - t^2/16) with c = kappa b, to {d4["c_iter"]:.1e}')
OUT['A4'] = d4

# ---------------------------------------------------------------- A5. the record's D_E
best = None
for cp in (False, True):
    for chh in (False, True):
        r2_, r4_ = [], []
        for _ in range(5):
            x = rng.normal(size=80)
            H, Phi = R.H_of(x[:72]), R.Phi_of(x[72:])
            D = R.RC.D_E((R.YD/np.sqrt(2))*(np.conj(Phi) if cp else Phi), R.YM*(np.conj(H) if chh else H))
            D2 = D @ D
            iv = R.invariants(x)
            r2_.append(float(np.real(np.trace(D2)))/iv['TrP'])
            r4_.append(float(np.real(np.trace(D2 @ D2)))/iv['TrP2'])
        spr = max(np.ptp(r2_), np.ptp(r4_))
        if best is None or spr < best[0]:
            best = (spr, cp, chh, r2_, r4_)
log(f'A5. D_E(phi = (yD/sqrt2){"conj " if best[1] else ""}Phi, H = yM {"conj " if best[2] else ""}H): Tr D_E^2/Tr P = '
    f'{np.round(best[3], 13).tolist()}, Tr D_E^4/Tr P^2 = {np.round(best[4], 13).tolist()}')
OUT['A5'] = dict(conj_phi=best[1], conj_H=best[2], r2=best[3], r4=best[4])

# ---------------------------------------------------------------- B. per kappa
KS = [0.99, 1.00, 1.01, 1.02, 1.03, 1.05, 1.06, 1.065, 1.07]


def Rq(x, c):
    return R.V4(x, c)/float(x @ x)**2


def sphere_min(c, n_rand=20, seed=0):
    rs = np.random.default_rng(seed)
    starts = [R.XD5, R.XE, R.XSP, R.XC4, R.E_U, R.E_UNI, R.XD5 + 0.3*R.E_U]
    for _ in range(n_rand):
        starts.append(rs.normal(size=80))
    for _ in range(10):                                  # random rank-one H plus a random phi part
        h = rs.normal(size=8) + 1j*rs.normal(size=8)
        x = R.x_of(H=R.unitT(np.outer(h, h)))
        x[72:] = rs.normal(size=8)*rs.uniform(0, 1)
        starts.append(x)

    def fun(z):
        V, Gr = R.V4_grad_batch(z[:, None], c)
        V, Gr = float(V[0]), Gr[:, 0]
        n2 = float(z @ z)
        return V/n2**2*1e2, (Gr/n2**2 - 4*V*z/n2**3)*1e2
    best_ = None
    for z0 in starts:
        r = minimize(fun, z0/np.linalg.norm(z0), jac=True, method='L-BFGS-B',
                     options=dict(maxiter=800, ftol=1e-15, gtol=1e-10))
        z = r.x/np.linalg.norm(r.x)
        val = Rq(z, c)
        if best_ is None or val < best_[0]:
            best_ = (val, z)
    return best_


def phi_sphere_min(c, n=30, seed=1):
    rs = np.random.default_rng(seed)
    best_ = None
    for _ in range(n):
        p0 = rs.normal(size=8)

        def f(pp):
            z = np.concatenate([np.zeros(72), pp/np.linalg.norm(pp)])
            return R.V4(z, c)
        r = minimize(f, p0, method='BFGS', options=dict(gtol=1e-12))
        z = np.concatenate([np.zeros(72), r.x/np.linalg.norm(r.x)])
        v = R.V4(z, c)
        if best_ is None or v < best_[0]:
            best_ = (v, z)
    return best_[0], np.linalg.svd(R.Phi_of(best_[1][72:]), compute_uv=False).tolist()


def unit_in(idx, rs):
    v = np.zeros(80)
    v[idx] = rs.normal(size=len(idx))
    return v/np.linalg.norm(v)


def lowest_portal_rank_one(c, n=300, seed=2):
    """The lowest eigenvalue of K(h) over rank-one unit-T H = h h^T: random h and a polish of the 5 lowest."""
    rs = np.random.default_rng(seed)

    def kmin(w):
        h = w[:8] + 1j*w[8:]
        xh = R.x_of(H=R.unitT(np.outer(h, h)))
        K = R.phi_hess(xh, c)
        return float(np.linalg.eigvalsh(K)[0])

    def rmarg(w):
        h = w[:8] + 1j*w[8:]
        h = h/np.linalg.norm(h)
        G = np.outer(h, h.conj())
        Gr = sum(G[2*cc:2*cc+2, 2*cc:2*cc+2] for cc in range(4))
        return float(np.linalg.eigvalsh(Gr)[-1])
    ws = [rs.normal(size=16) for _ in range(n)]
    vals = [(kmin(w), w) for w in ws]
    vals.sort(key=lambda z: z[0])
    best_ = vals[0]
    for v0, w0 in vals[:2]:
        r = minimize(kmin, w0, method='Nelder-Mead', options=dict(maxiter=2000, xatol=1e-10, fatol=1e-16))
        if r.fun < best_[0]:
            best_ = (float(r.fun), r.x)
    # formula check on 20 random h: lowest eigenvalue = [4(1 - kappa) r + kappa]/(8b) for kappa >= 1 (r = top R weight)
    fdev = 0.0
    kap = 16*c['a11']/B
    for w in ws[:20]:
        r_ = rmarg(w)
        pred = (4*(1 - kap)*max(r_, 1 - r_) + kap)/(8*B) if kap >= 1 else (4*(1 - kap)*min(r_, 1 - r_) + kap)/(8*B)
        fdev = max(fdev, abs(kmin(w) - pred)*8*B)
    return best_[0], rmarg(best_[1]), fdev


rows = []
for kap in KS:
    c = R.su16_coeffs(kap)
    Vf = lambda z, c=c: R.V4(z, c)  # noqa: E731
    RD5, RE, RSP = Rq(R.XD5, c), Rq(R.XE, c), Rq(R.XSP, c)
    sm = sphere_min(c)
    # analytic bound check at random points: R >= (1 - 15 kappa/16)/(4b) for kappa >= 1
    rb = min(Rq(z, c) for z in rng.normal(size=(200, 80))) - RD5 if kap >= 1 else None
    K = R.portal_matrix(Vf, R.XD5)
    ps = R.portal_summary(K)
    rs = np.random.default_rng(int(kap*1e4))
    d_coords_u = [Vf(np.eye(80)[i]) for i in R.PHI_U]
    d_coords_d = [Vf(np.eye(80)[i]) for i in R.PHI_D]
    d_rand_u = [Vf(unit_in(R.PHI_U, rs)) for _ in range(5)]
    d_rand_d = [Vf(unit_in(R.PHI_D, rs)) for _ in range(5)]
    d_uni = Vf(R.E_UNI)
    dmin, sv = phi_sphere_min(c)
    Q = Vf(R.XD5)
    ku, kd = ps['k_u'], ps['k_d']
    kl = min(ku, kd)
    du = d_coords_u[0]
    ratio = kl*kl/(16*Q*dmin)
    d_eff = du - kl*kl/(16*Q)
    mH2, mphi2 = -2*Q*RHO**2, -kl*RHO**2
    xd5 = RHO*R.XD5
    V_d5, g_d5 = R.tree_point(xd5, c, mH2, mphi2)
    Pd = -mphi2/(4*du)
    xdb = np.sqrt(Pd)*R.E_U
    V_db, g_db = R.tree_point(xdb, c, mH2, mphi2)
    Hs = R.hessian(xd5, c, mH2, mphi2)
    ephi = np.linalg.eigvalsh(Hs[72:, 72:])
    # SU(2)_R orbit (all three generators, three angles)
    orb = []
    for X in R.R_GEN:
        for th in (np.pi/4, np.pi/2, np.pi):
            xr = R.expm_gen(X, th) @ xd5
            Vr, _ = R.tree_point(xr, c, mH2, mphi2)
            er = np.linalg.eigvalsh(R.hessian(xr, c, mH2, mphi2)[72:, 72:])
            orb.append((abs(Vr - V_d5)/abs(V_d5), float(np.max(np.abs(np.sort(er) - np.sort(ephi))))))
    kmin_r1, rtop, fdev = lowest_portal_rank_one(c)
    row = dict(kappa=kap, R_D5=RD5, R_E=RE, R_spread=RSP, eta=RD5 - RE, sphere_min=sm[0],
               sphere_min_Hshare=float(sm[1][:72] @ sm[1][:72]), bound_margin=rb,
               k_u=ku, k_d=kd, k8u=8*B*ku, k8d=8*B*kd, k_spread=ps['spread'], mixing=ps['mixing'],
               d_coords_u=d_coords_u, d_coords_d=d_coords_d, d_rand_u=d_rand_u, d_rand_d=d_rand_d, d_uni=d_uni,
               d_min=dmin, sv=sv, Q=Q, ratio=ratio, d_eff=d_eff, V_D5=V_d5, V_D5_closed=-Q*RHO**4,
               grad_D5=float(np.max(np.abs(g_d5))), V_db=V_db, V_db_closed=-mphi2**2/(16*du), grad_db=float(np.max(np.abs(g_db))),
               phi_eig=ephi.tolist(), down_mass_closed=(kd - ku)*RHO**2, orbit_worst=[max(o_[0] for o_ in orb),
                                                                                   max(o_[1] for o_ in orb)],
               lowest_portal_rank_one=kmin_r1, lowest_portal_r=rtop, portal_formula_dev_8b=fdev)
    rows.append(row)
    log(f"B kappa {kap}: R(D5) {RD5:.9e} R(E) {RE:.9e} eta {RD5 - RE:+.1e} R(sp) {RSP:.9e}; my 80-sphere min {sm[0]:.9e} "
        f"(H share {row['sphere_min_Hshare']:.6f}; bound margin {rb if rb is None else '%.2e' % rb})")
    log(f"   8b k_u {8*B*ku:.13f} 8b k_d {8*B*kd:.13f} (spread {ps['spread']:.1e}, mixing {ps['mixing']:.1e}); d along the "
        f"4+4 coordinates {np.ptp(d_coords_u + d_coords_d):.1e} spread, value {du:.12f}; random doublet directions "
        f"{max(abs(np.array(d_rand_u + d_rand_d) - du)):.1e} off; unitary {d_uni:.12f}; phi-sphere min {dmin:.12f} sv "
        f"{np.round(sv, 6).tolist()}")
    log(f"   Q {Q:.10e}; ratio {ratio:.10f}; d_eff {d_eff:+.6e}; V(D5) {V_d5:.10e} (closed {-Q*RHO**4:.10e}, |grad| "
        f"{row['grad_D5']:.1e}); V(doublet) {V_db:.10e} (closed {-mphi2**2/(16*du):.10e}, |grad| {row['grad_db']:.1e})")
    log(f"   phi masses at D5 {np.round(ephi, 9).tolist()} (heavy closed {abs(kd - ku)*RHO**2:.6e}); SU(2)_R orbit: max |dV|/|V| "
        f"{row['orbit_worst'][0]:.1e}, max spectrum change {row['orbit_worst'][1]:.1e}; lowest portal over rank-one H "
        f"{kmin_r1:.12e} (8b x {8*B*kmin_r1:.10f}; r {rtop:.6f}) vs k_light {kl:.12e}; portal formula 4(1-k)r + k to "
        f"{fdev:.1e}")
OUT['B'] = rows

# ---------------------------------------------------------------- C. unbroken algebras and charge
c = R.su16_coeffs(1.03)
Q = R.V4(R.XD5, c)
ku = R.portal_summary(R.portal_matrix(lambda z: R.V4(z, c), R.XD5))['k_u']
du = R.V4(R.E_U, c)
Pd = ku*RHO**2/(4*du)
for nm, x in (('D5', RHO*R.XD5), ('doublet-only (E_U, kappa 1.03)', np.sqrt(Pd)*R.E_U)):
    ub = R.unbroken(x)
    qem = float(np.linalg.norm(R.Q_EM @ x))/float(np.linalg.norm(x))
    log(f'C. {nm}: unbroken dimension {ub["dim"]}, projection ranks {ub["per_factor"]}; |Q_EM x|/|x| = {qem:.1e}')
# a doublet vacuum with a generic SU(2)_L orientation: charge conserved by a conjugate of Q_EM
rs = np.random.default_rng(5)
v = np.zeros(80)
v[R.PHI_U] = rs.normal(size=4)
x = np.sqrt(Pd)*v/np.linalg.norm(v)
ub = R.unbroken(x)
Phi = R.Phi_of(x[72:])
U, s, Vh = np.linalg.svd(Phi)
log(f'C. generic up-type doublet: unbroken dimension {ub["dim"]} {ub["per_factor"]}; Phi singular values '
    f'{np.round(s, 8).tolist()}; |Q_EM x|/|x| = {float(np.linalg.norm(R.Q_EM @ x))/np.linalg.norm(x):.2e} (not zero: the '
    f'unbroken u(1) is a conjugate of Q_EM)')
# rotate by SU(2)_L to Phi proportional to E(2,0,0) up to phase: search over the SU(2)_L generators
from scipy.optimize import minimize as _min  # noqa: E402


def misalign(w):
    from scipy.linalg import expm
    Rm = expm(sum(w[i]*R.THETA[X] for i, X in enumerate(R.L_GEN)))
    return float(np.linalg.norm(R.Q_EM @ (Rm @ x)))**2
best_ = min((_min(misalign, rs.normal(size=3), method='BFGS', options=dict(gtol=1e-14)) for _ in range(6)),
            key=lambda r: r.fun)
log(f'C. after the best SU(2)_L rotation |Q_EM x| = {np.sqrt(best_.fun):.1e} (relative {np.sqrt(best_.fun)/np.linalg.norm(x):.1e})')
OUT['C'] = dict(generic_after_rotation=float(np.sqrt(best_.fun)/np.linalg.norm(x)))

# ---------------------------------------------------------------- D. against run 1's json
o = json.loads((W/'su16_check_run1.json').read_bytes())
dev = {}
for r in rows:
    w_ = [w for w in o['window'] if abs(w['kappa'] - r['kappa']) < 1e-12]
    g_ = [g for g in o['grid'] if abs(g['kappa'] - r['kappa']) < 1e-12]
    if w_:
        w_ = w_[0]
        for k1, k2 in (('R_D5', 'R_D5'), ('R_E', 'R_E'), ('R_spread', 'R_spread'), ('sphere_min', 'Rmin')):
            dev[k2] = max(dev.get(k2, 0.0), abs(r[k1] - w_[k2])/abs(w_[k2]))
    if g_:
        g_ = g_[0]
        for k1, k2 in (('k_u', 'k_u'), ('k_d', 'k_d'), ('Q', 'Q'), ('ratio', 'ratio'), ('d_min', 'd_min')):
            dev[k2] = max(dev.get(k2, 0.0), abs(r[k1] - g_[k2])/abs(g_[k2]))
        dev['d_u'] = max(dev.get('d_u', 0.0), abs(r['d_coords_u'][0] - g_['d_u'])/g_['d_u'])
        dev['d_unitary'] = max(dev.get('d_unitary', 0.0), abs(r['d_uni'] - g_['d_unitary'])/g_['d_unitary'])
        dev['d_eff'] = max(dev.get('d_eff', 0.0), abs(r['d_eff'] - g_['d_eff'])/max(abs(g_['d_eff']), 1e-3))
        pl = g_['plane_light']['points']
        dev['V_D5'] = max(dev.get('V_D5', 0.0), abs(r['V_D5'] - pl['D5']['V'])/abs(pl['D5']['V']))
        dev['V_db'] = max(dev.get('V_db', 0.0), abs(r['V_db'] - pl['doublet']['V'])/abs(pl['doublet']['V']))
log('D. my numbers against run 1 (max relative deviation): ' + ', '.join(f'{k} {v:.1e}' for k, v in dev.items()))
OUT['D'] = dev

# ---------------------------------------------------------------- E. the test's tensors against my matrices
sys.path.insert(0, str(W))
import su16_check as SC  # noqa: E402  (verifies the frozen prefixes on import)
E = SC.BC.setup()
lam_spec, Y0t = E['lam_spec'], E['Y0']
del E
log(f'E. engine Y0 equals mine: {bool(np.array_equal(Y0t, R.Y0))}')
lX = SC.su16_exchange(Y0t)
de = 0.0
for kap in (0.0, 1.0, 1.03):
    lam = lam_spec + kap*lX
    Lm = lam.reshape(6400, 6400)
    for z in rng.normal(size=(4, 80)):
        zz = np.kron(z, z)
        vt = float(zz @ (Lm @ zz))/24
        de = max(de, abs(vt - R.V4(z, R.su16_coeffs(kap)))/abs(vt))
    del lam, Lm
log(f'E. lam_spec + kappa lam_X16 (kappa = 0, 1, 1.03) against my matrix V4 at 12 random points: {de:.1e}')
OUT['E'] = de
(HERE/'r2_independent.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
