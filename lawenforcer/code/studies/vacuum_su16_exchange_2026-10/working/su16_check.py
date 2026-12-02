"""The su(16)-adjoint exchange on the full density M^dag M (SU16_FROZEN.txt): a tree-level check.

V_4 = b[(1 - kappa) Tr (M^dag M)^2 + (kappa/16) (Tr M^dag M)^2], with M = x.Y0 the 16 x 16 Weyl mass matrix: the record's
spectral quartic b Tr (M^dag M)^2 (lam_spec) plus kappa times W16 = -b[Tr (M^dag M)^2 - (Tr M^dag M)^2/16], the exchange of
the traceless (su(16)-adjoint) part of the whole 16-dim density, the vacuum-bit loop's I5-01b mode (b).
Usage: python su16_check.py > su16_check_run<k>_output.txt   (results su16_check_run<k>.json; k from SU16_RUN)
"""
import os
import sys
import json
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '12')
os.environ.setdefault('OMP_NUM_THREADS', os.environ['OPENBLAS_NUM_THREADS'])
HERE = pathlib.Path(__file__).resolve().parent
FDW = HERE.parents[1] / 'vacuum_gw_fulldensity_2026-10' / 'working'
if str(FDW) not in sys.path:
    sys.path.insert(0, str(FDW))
import tv_check as TV  # noqa: E402  (unchanged; it verifies TV_FROZEN.txt and, below it, the other frozen prefixes)
import numpy as np  # noqa: E402
F23, FD, BC, GC, EC = TV.F23, TV.FD, TV.BC, TV.GC, TV.EC

SU16_PROTOCOL = HERE/'SU16_FROZEN.txt'
SU16_SHA = '5d2854b620d519b58a5dff4d6c3010228af0d9602483c682dfd9edc63be559bc'
SU16_FROZEN = SU16_SHA != 'PLACEHOLDER'
SU16_SHA_NOW = FD.prefix_sha(SU16_PROTOCOL) if SU16_PROTOCOL.exists() else None
if SU16_FROZEN and SU16_SHA_NOW != SU16_SHA:
    raise RuntimeError(f'SU16_FROZEN.txt frozen prefix sha256 {SU16_SHA_NOW} != pinned {SU16_SHA}')

RUN = os.environ.get('SU16_RUN', '1')
B = FD.B
KG = [1.000, 1.01, 1.02, 1.03, 1.05, 1.06]                 # the brief's grid (portals, quartics, radial, orbit)
KW = [0.99, 1.00, 1.01, 1.03, 1.05, 1.06, 1.065, 1.07]     # the window scan
KM = [1.01, 1.03, 1.06]                                    # the 80-field multi-start
KAP_TOP = 16/15
TOL = 1e-9
RHO = TV.RHO_TREE
XD5 = BC.XD5
PH = TV.PH
PPHI = np.zeros((80, 80))
PPHI[72:, 72:] = np.eye(8)
E_U = TV.E_U
E_D = np.zeros(80)
E_D[F23.PHI_D[0]] = 1.0
XE = np.concatenate([EC.q_of_H(EC.named_points()['E']), np.zeros(8)])            # rank one, entangled (unit T)
XSP = np.concatenate([EC.q_of_H(EC.named_points()['spread']), np.zeros(8)])      # rank eight (unit T)
R_GEN = [X for X in range(len(BC.GRP)) if BC.GRP[X] == 2]                         # the SU(2)_R generators
T0 = time.time()


def log(s):
    print(f'{s} [{time.time() - T0:.0f} s]', flush=True)


# ---------------------------------------------------------------- the tensor (SU16 D1)
def su16_exchange(Y0):
    """lam_X16 = the tensor of W16 = -b[Tr (M^dag M)^2 - (Tr M^dag M)^2/16] (per unit kappa)."""
    S = FD.sym_blocks(Y0)
    t16 = np.real(np.einsum('abii->ab', S))
    T_full = FD.trace_form(S)
    del S
    lam = FD.lam_of_form(T_full, -B)
    del T_full
    lam += FD.lam_of_form(np.einsum('ab,cd->abcd', t16, t16), B/16)
    return lam


def W16_direct(x, Y0):
    P = FD.MdM(x, Y0)
    return float(-B*(np.real(np.trace(P @ P)) - np.real(np.trace(P))**2/16))


def H_closed(q, kap):
    H = EC.H_of(q)
    G = H @ H.conj().T
    S, T = float(np.real(np.trace(G @ G))), float(np.real(np.trace(G)))
    return ((1 - kap)*S + (kap/16)*T*T)/B


def rotation(X, th):
    from scipy.linalg import expm
    return expm(th*np.asarray(BC.THETA[X], float))


def tree_V(L, M2, x):
    V, G = TV.tree_batch(L, M2, x[:, None])
    return float(V[0])


# ---------------------------------------------------------------- the run
def main():
    if not SU16_FROZEN:
        raise SystemExit('SU16_FROZEN.txt is not pinned: refusing to run')
    out = dict(protocol_sha256=SU16_SHA, b=B, g=EC.G_COUP, rho_tree=RHO, checks={})
    E = BC.setup()
    Y0, lam_spec, ker = E['Y0'], E['lam_spec'], E['ker']
    del E
    lX = su16_exchange(Y0)
    log('su(16) exchange tensor built')
    rng = np.random.default_rng(20261021)
    # KS1-KS3
    ks1 = max(abs(FD.V4(lX, x) - W16_direct(x, Y0))/abs(W16_direct(x, Y0)) for x in rng.normal(size=(10, 80)))
    lam_ref = lam_spec + 1.03*lX
    ks3 = 0.0
    for _ in range(5):
        q = rng.normal(size=72)
        x = np.concatenate([q, np.zeros(8)])
        ks3 = max(ks3, abs(FD.V4(lam_ref, x) - H_closed(q, 1.03))/abs(H_closed(q, 1.03)))
    mx = float(np.max(np.abs(lam_ref)))
    odd = max(float(np.max(np.abs(lam_ref[:72, :72, :72, 72:]))), float(np.max(np.abs(lam_ref[:72, 72:, 72:, 72:]))))/mx
    del lam_ref
    out['checks'].update(KS1=ks1, KS3=ks3, KS5_odd_phi=odd)
    # W: the window and eta_eff
    ss54 = [s_ for s_ in BC.sphere_starts(ker)[:54]] + [('D5', XD5/np.linalg.norm(XD5)), ('E', XE/np.linalg.norm(XE)),
                                                        ('spread', XSP/np.linalg.norm(XSP))]
    wrows = []
    for kap in KW:
        lam = lam_spec + kap*lX
        L = BC.Lsparse(lam)
        del lam
        RD5, RE, RSP = BC.R80(XD5, L), BC.R80(XE, L), BC.R80(XSP, L)
        sm = BC.sphere_min80(L, ss54, max(abs(RD5), 1e-6), Y0)
        c = sm['cls']
        h = c.get('H') or {}
        if sm['Rmin'] < -1e-12*max(abs(RD5), abs(RSP)):
            lab = 'UNBOUNDED'
        elif abs(sm['Rmin'] - RD5) <= 1e-9*abs(RD5) and RD5 < RSP*(1 - 1e-9):
            lab = 'RANK-ONE'
        elif abs(RD5 - RSP) <= 1e-9*abs(RD5):
            lab = 'DEGENERATE'
        else:
            lab = 'NOT-RANK-ONE'
        wrows.append(dict(kappa=kap, R_D5=RD5, R_E=RE, R_spread=RSP, eta_eff_tree=RD5 - RE, Rmin=sm['Rmin'],
                          min_sigma_ratios=h.get('sigma_ratios'), min_rank_one=h.get('rank_one'), label=lab,
                          closed_rank_one=(1 - 15*kap/16)/(4*B), closed_spread=(2 - kap)/(64*B)))
        log(f"W kappa {kap}: R(D5) {RD5:.6e} R(E) {RE:.6e} (eta_eff {RD5 - RE:+.1e}) R(spread) {RSP:.6e}; H-sphere min "
            f"{sm['Rmin']:.6e} sigma {h.get('sigma_ratios')} -> {lab}")
    out['window'] = wrows
    # P, D, R, O on the brief's grid
    K_s = FD.K_phi(lam_spec)
    K_x = FD.K_phi(lX)
    s0, s1 = FD.portal_summary(K_s), FD.portal_summary(K_x)
    kf = (s0['k_u'] - s0['k_d'])/(s1['k_d'] - s1['k_u']) if abs(s1['k_d'] - s1['k_u']) > 1e-14 else None
    out['portal_spec'], out['portal_exchange_per_kappa'], out['kappa_flip'] = s0, s1, kf
    log(f"portals: spectral 8b k_u {8*B*s0['k_u']:.12f} 8b k_d {8*B*s0['k_d']:.3e}; exchange per kappa 8b k_u "
        f"{8*B*s1['k_u']:+.12f} 8b k_d {8*B*s1['k_d']:+.12f}; kappa_flip {kf}")
    grid = []
    for kap in KG:
        lam = lam_spec + kap*lX
        L = BC.Lsparse(lam)
        ps = FD.portal_summary(K_s + kap*K_x)
        ku, kd = ps['k_u'], ps['k_d']
        light = 'up' if ku < kd - 1e-14*abs(kd) else ('down' if kd < ku - 1e-14*abs(ku) else 'equal')
        kl, kh = min(ku, kd), max(ku, kd)
        mq = FD.phi_quartic_min(lam)
        nm = FD.phi_quartic_named(lam)
        del lam
        Q = 4*BC.R80(XD5, L)
        d1 = nm['phi_u'] if light in ('up', 'equal') else nm['phi_d']
        dmin = mq['min']
        mH2, mphi2 = -2*Q*RHO*RHO, -kl*RHO*RHO
        pl = TV.plane(Q, kl, d1, mH2, mphi2)
        plh = TV.plane(Q, kh, d1, mH2, mphi2)
        ratio1 = kl*kl/(16*Q*d1)
        ratio = kl*kl/(16*Q*dmin)
        lab = ('DOUBLET-DEEPER' if ratio > 1 + TOL else 'STABLE' if ratio < 1 - TOL else 'MARGINAL')
        # O: the SU(2)_R orbit under the tuning (common mass)
        M2 = mH2*PH + mphi2*PPHI
        xd5 = RHO*XD5
        Vd5 = tree_V(L, M2, xd5)
        orb = []
        for th in (np.pi/2, np.pi):
            Rm = rotation(R_GEN[0], th)
            xr = Rm @ xd5
            Vr = tree_V(L, M2, xr)
            Kr = (L @ np.kron(xr, xr)).reshape(80, 80)[72:, 72:]/2 + M2[72:, 72:]
            er = np.linalg.eigvalsh(Kr)
            orb.append(dict(theta=th, dV_rel=(Vr - Vd5)/abs(Vd5), phi_mass_eig_min=float(er[0]),
                            phi_mass_eig=er.tolist()))
        Kd = (L @ np.kron(xd5, xd5)).reshape(80, 80)[72:, 72:]/2 + M2[72:, 72:]
        ed = np.linalg.eigvalsh(Kd)
        tol_phi = 1e-9*max(abs(ed[-1]), 1e-300)
        orbit_ok = all(abs(o['dV_rel']) < 1e-12 and o['phi_mass_eig_min'] > -tol_phi for o in orb)
        grid.append(dict(kappa=kap, k_u=ku, k_d=kd, k_u_8b=8*B*ku, k_d_8b=8*B*kd, mixing=ps['mixing_rel'], light=light,
                         d_u=nm['phi_u'], d_d=nm['phi_d'], d_unitary=nm['unitary'], d_min=dmin, Phi_sv_at_min=mq['Phi_sv'],
                         Q=Q, mH2=mH2, mphi2=mphi2, ratio_light_plane=ratio1, ratio=ratio, radial=lab,
                         d_eff=d1 - kl*kl/(16*Q), plane_light=pl, plane_heavy=plh, phi_mass_at_D5=ed.tolist(),
                         orbit=orb, orbit_stable=bool(orbit_ok),
                         closed=dict(k_u_8b=4 - 3*kap, k_d_8b=kap, d_one=EC.GSQ/16*(4 - 2*kap), d_unitary=EC.GSQ/8,
                                     ratio=2*(4 - 3*kap)**2/((16 - 15*kap)*(4 - 2*kap)))))
        dvs = ', '.join(f"{o['dV_rel']:.1e}" for o in orb)
        mins = ', '.join(f"{o['phi_mass_eig_min']:.2e}" for o in orb)
        log(f"kappa {kap}: k_u {ku:.8f} k_d {kd:.8f} (8b: {8*B*ku:.6f}, {8*B*kd:.6f}; light {light}); d_u {nm['phi_u']:.8f} "
            f"d_d {nm['phi_d']:.8f} unitary {nm['unitary']:.8f} min {dmin:.8f} (sv {np.round(mq['Phi_sv'], 4).tolist()}); "
            f"Q {Q:.6e}; ratio {ratio:.6f} -> {lab}; d_eff {d1 - kl*kl/(16*Q):+.4e}; orbit stable {orbit_ok} "
            f"(dV {dvs}; phi mass min {mins}; at D5 {ed[0]:.2e})")
        del L
    out['grid'] = grid
    # KS4: SU(2)_R invariance of the tuned tree potential, at kappa_ref of the multi-start's middle point
    lam = lam_spec + 1.03*lX
    L = BC.Lsparse(lam)
    del lam
    g3 = [r for r in grid if abs(r['kappa'] - 1.03) < 1e-12][0]
    M2 = g3['mH2']*PH + g3['mphi2']*PPHI
    ks4 = 0.0
    for _ in range(4):
        x = rng.normal(size=80)*0.1
        for X in R_GEN:
            for th in (0.3, 1.1, np.pi):
                ks4 = max(ks4, abs(tree_V(L, M2, rotation(X, th) @ x) - tree_V(L, M2, x))/abs(tree_V(L, M2, x)))
    out['checks']['KS4'] = ks4
    del L
    # M: the 80-field tree multi-start
    mrows = []
    for kap in KM:
        g_ = [r for r in grid if abs(r['kappa'] - kap) < 1e-12][0]
        lam = lam_spec + kap*lX
        L = BC.Lsparse(lam)
        del lam
        M2 = g_['mH2']*PH + g_['mphi2']*PPHI
        pl = g_['plane_light']
        x_d5 = RHO*XD5
        starts = list(F23.arena_starts_fd(x_d5, ker, RHO))
        Pd = pl['points'].get('doublet', {}).get('P')
        if Pd:
            for nm_, e_ in (('doublet_up', E_U), ('doublet_down', E_D)):
                starts.append((nm_, np.sqrt(Pd)*e_))
        for nm_, th in (('D5', 0.0), ('D5_rot_half', np.pi/2), ('D5_rot', np.pi)):
            starts.append((nm_, rotation(R_GEN[0], th) @ x_d5))
        starts.append(('E_point', RHO*XE))
        if 'mixed' in pl['points']:
            mp = pl['points']['mixed']
            starts.append(('mixed_light', np.sqrt(mp['R'])*XD5 + np.sqrt(mp['P'])*E_U))
        names = [s_[0] for s_ in starts]
        X0 = np.array([s_[1] for s_ in starts], float).T
        refs = [p_['V'] for n_, p_ in pl['points'].items() if n_ != 'origin']
        scale = abs(min(refs))

        def fg(X):
            V, G = TV.tree_batch(L, M2, X)
            return V/scale, G/scale
        Xb, Fb, Gb, info = BC.lbfgs_batch(fg, X0, iters=600, step0=1e-2*RHO)
        Vb = Fb*scale
        pol = []
        for i in np.argsort(Vb)[:12]:
            V, x, nit = TV.tree_polish(L, M2, Xb[:, i], scale)
            pol.append(dict(start=names[i], V=V, x=x))
        pol.sort(key=lambda z: z['V'])
        best = pol[0]
        cls = BC.classify80(best['x'], Y0)
        plane_min = min(g_['plane_light']['global_V'], g_['plane_heavy']['global_V'])
        Vd = pl['points'].get('doublet', {}).get('V')
        if cls['phi_share'] > 1 - 1e-6 and Vd is not None and abs(best['V'] - Vd) <= 1e-9*scale:
            glab = 'GLOBAL-IS-DOUBLET'
        elif cls['D5_orbit80']:
            glab = 'GLOBAL-IS-D5'
        elif cls['phi_share'] > 1e-6 and cls['H_share'] > 1e-6:
            glab = 'GLOBAL-IS-MIXED'
        else:
            glab = 'GLOBAL-IS-OTHER'
        mrows.append(dict(kappa=kap, n_starts=len(names), best_V=best['V'], best_start=best['start'], best_cls=cls,
                          D5_V=pl['points'].get('D5', {}).get('V'), doublet_V=Vd, plane_min=plane_min, label=glab,
                          deeper_than_planes=bool(best['V'] < plane_min - 1e-9*scale),
                          phi_sv=np.linalg.svd(BC.phi_mat(best['x'][72:]), compute_uv=False).tolist(),
                          polished=[dict(start=p_['start'], V=p_['V']) for p_ in pol]))
        log(f"M kappa {kap}: best V {best['V']:.6e} from {best['start']} (phi share {cls['phi_share']:.6f}, Phi sv "
            f"{np.round(mrows[-1]['phi_sv'], 6).tolist()}); D5 {mrows[-1]['D5_V']:.6e} doublet {Vd:.6e}: {glab}; deeper than "
            f"the planes: {mrows[-1]['deeper_than_planes']}")
        del L
    out['multistart'] = mrows
    # labels (SU16 D8)
    inwin = [r for r in grid if 1 + 1e-12 < r['kappa'] < KAP_TOP]
    ordering = 'RIGHT-IN-WINDOW' if all(r['light'] == 'up' for r in inwin) else 'WRONG'
    radial = {f"{r['kappa']:.3f}": r['radial'] for r in grid}
    if ordering == 'WRONG':
        hunch = 'REFUTED-AT-THE-ORDERING'
    elif all(r['radial'] == 'DOUBLET-DEEPER' for r in inwin):
        hunch = 'CONFIRMED'
    else:
        hunch = 'OTHER'
    out['labels'] = dict(ORDERING=ordering, RADIAL=radial, HUNCH=hunch,
                         window=[r['kappa'] for r in wrows if r['label'] == 'RANK-ONE'])
    tolc = dict(KS1=1e-12, KS3=1e-12, KS5_odd_phi=1e-15, KS4=1e-12)
    out['checks_pass'] = {k: bool(out['checks'][k] <= tolc[k]) for k in tolc}
    for k in tolc:
        log(f"{k}: {out['checks'][k]:.3e} (tol {tolc[k]:.0e}) {'PASS' if out['checks_pass'][k] else 'FAIL'}")
    log(f"LABELS: ORDERING {ordering}; RADIAL {radial}; HUNCH {hunch}; rank-one window points {out['labels']['window']}")
    out['seconds'] = round(time.time() - T0, 1)
    (HERE/f'su16_check_run{RUN}.json').write_bytes(json.dumps(GC.jsonable(out), indent=1).encode('utf-8'))
    log('written')


if __name__ == '__main__':
    main()
