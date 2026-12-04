"""Referee SYM, static checks: controls, parity (own construction), gauge invariants, zero modes, Hessians (V only)."""
from ref_common import *
from scipy.optimize import minimize
OUT = {}
SYM = HERE.parent
VCW = NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working'

# ---- controls
OUT['C1'] = dict(dev_mirror=abs(VF(y_mir) - V_fv) / abs(V_fv), s=tun['s'], mt2=P.mt2, V_fv=V_fv)
log(f"C1 |V(mir)-V(D5)|/|Vfv| {OUT['C1']['dev_mirror']:.1e}")
Pc = np.column_stack([np.real(np.asarray(C.parity(np.eye(N)[:, j]), complex)) for j in range(N)])
OUT['parity_vs_engine'] = float(np.abs(Pm - Pc).max())
OUT['closure'] = float(np.abs(Pm @ E - E @ PX).max())
OUT['PX_ssL'] = PX[:2, :2].tolist()
fac = C.factor; tL = [a for a in range(21) if fac[a] == 1]; tR = [a for a in range(21) if fac[a] == 2]
t4 = [a for a in range(21) if fac[a] == 0]
inter = dict(L_to_R=max(float(np.abs(Pm @ C.t[a] @ Pm.T - C.t[b]).max()) for a, b in zip(tL, tR)),
             R_to_L=max(float(np.abs(Pm @ C.t[b] @ Pm.T - C.t[a]).max()) for a, b in zip(tL, tR)),
             su4=max(float(np.abs(Pm @ C.t[a] @ Pm.T - C.t[a]).max()) for a in t4),
             orth=float(np.abs(Pm @ Pm.T - np.eye(N)).max()), invol=float(np.abs(Pm @ Pm - np.eye(N)).max()))
OUT['intertwining'] = inter
log(f"parity: own vs engine {OUT['parity_vs_engine']:.1e}; closure {OUT['closure']:.1e}; PX[:2,:2] {PX[:2,:2].round(6).tolist()}; "
    f"intertwining {inter}")
# Phi block of P_X: is it Phi -> Phi^dag?  check on each DOUB unit vector
devphi = 0.0
for k in range(2, DIM):
    y = np.zeros(DIM); y[k] = 1.0
    Ph, s = tensors(y); Ph2, s2 = tensors(PX @ y)
    devphi = max(devphi, float(np.abs(Ph2 - Ph.conj().T).max()), float(np.abs(s2 - s.conj().T).max()))
OUT['PX_is_dagger_on_doublets'] = devphi
log(f'P_X on Phi and s15 = dagger: dev {devphi:.1e}')
rng = np.random.default_rng(4242); dP = 0.0
for _ in range(6):
    u = rng.normal(size=DIM); y = u / norm(u) * rng.uniform(0.3, 1.5) * s0
    v = VF(y); dP = max(dP, abs(VF(PX @ y) - v) / (1 + abs(v)))
OUT['P_invariance_dev'] = dP; log(f'V P-invariance dev {dP:.1e}')

# ---- points: VC's recorded minima
tF = json.loads((VCW / 'out' / 'vc_t_x1_F.json').read_text(encoding='utf-8'))
dist = tF['T1']['distinct']
y_rec = np.array(dist[0]['y']); y_rec2 = np.array(dist[1]['y'])
r = minimize(VG, y_rec, jac=True, method='BFGS', options=dict(gtol=1e-10, maxiter=400)); y_dp = r.x
def fz(z):
    v, g = VG(Bp @ z); return v, Bp.T @ g
def minXp(y0):
    return Bp @ minimize(fz, Bp.T @ y0, jac=True, method='BFGS', options=dict(gtol=1e-10, maxiter=600)).x
y_dpp = minXp(y_dp)
y_p2 = minimize(VG, y_rec2, jac=True, method='BFGS', options=dict(gtol=1e-10, maxiter=400)).x   # 3.4502 (saddle of X)
y_p2p = minXp(y_p2)
pts = dict(VC_rep_3p527=y_dp, Xplus_rep_3p527=y_dpp, VC_rep_3p450=y_p2, Xplus_rep_3p450=y_p2p)
OUT['points'] = {}
for nm, y in pts.items():
    iv = invariants(y); iv['grad'] = float(np.abs(VG(y)[1]).max()); OUT['points'][nm] = iv
    log(f'{nm:<18} {fmt_inv(iv)} |grad| {iv["grad"]:.1e}')
    Ph, s = tensors(y); log(f'     Phi = {np.round(Ph, 4).tolist()}')
# full spectra comparison (gauge-orbit evidence)
def spectra(y):
    sp = P._spectra(y, 'F', False)
    return np.sort(sp['ws']), np.sort(sp['wv']), [np.sort(w) for w, _ in sp['fl']]
for a, b in (('VC_rep_3p527', 'Xplus_rep_3p527'), ('VC_rep_3p450', 'Xplus_rep_3p450')):
    sa, sb = spectra(pts[a]), spectra(pts[b])
    dev = max(float(np.abs(sa[0] - sb[0]).max()), float(np.abs(sa[1] - sb[1]).max()),
              max(float(np.abs(x - z).max()) for x, z in zip(sa[2], sb[2])))
    OUT[f'spectra_dev_{a}_vs_{b}'] = dev; log(f'full 248/21/fermion spectra {a} vs {b}: max dev {dev:.1e}')
# explicit gauge map: find U_L, U_R in SU(2) with U_L Phi U_R^dag = Phi_target (via polar/SVD)
def su2_align(Pa, Pb):
    Ua, sa, Vha = np.linalg.svd(Pa); Ub, sb, Vhb = np.linalg.svd(Pb)
    return sa, sb
OUT['svals'] = {nm: np.linalg.svd(tensors(y)[0], compute_uv=False).tolist() for nm, y in pts.items()}
log(f"singular values of Phi: {OUT['svals']}")

# ---- zero modes vs gauge directions; Hessians from second differences of V (no gradients)
def hessV(y, h=1e-3):
    v0 = VF(y); H = np.zeros((DIM, DIM)); I = np.eye(DIM)
    for a in range(DIM):
        H[a, a] = (VF(y + h * I[a]) - 2 * v0 + VF(y - h * I[a])) / h ** 2
        for b in range(a + 1, DIM):
            H[a, b] = H[b, a] = (VF(y + h * (I[a] + I[b])) - VF(y + h * (I[a] - I[b])) - VF(y - h * (I[a] - I[b]))
                                 + VF(y - h * (I[a] + I[b]))) / (4 * h * h)
    return H
OUT['hess'] = {}
for nm in ('Xplus_rep_3p527', 'Xplus_rep_3p450'):
    y = pts[nm]; H = hessV(y)
    we = np.linalg.eigvalsh(Bp.T @ H @ Bp); wo, Uo = np.linalg.eigh(Bm.T @ H @ Bm); we_all = np.linalg.eigvalsh(H)
    mix = float(np.abs(Bp.T @ H @ Bm).max())
    # gauge tangents
    tg = np.array([C.t[a] @ (E @ y) for a in range(21)])          # 21 x N
    inX = tg @ E; outX = tg - inX @ E.T
    sv_in = np.linalg.svd(inX, compute_uv=False)
    gauge_in_X = inX[np.linalg.norm(outX, axis=1) < 1e-9]         # generators whose tangent stays in X
    sv_g = np.linalg.svd(gauge_in_X, compute_uv=False) if len(gauge_in_X) else np.array([])
    # is the null space of H spanned by in-X gauge tangents?
    w_all, U_all = np.linalg.eigh(H); null = U_all[:, np.abs(w_all) < 1e-4]
    if len(gauge_in_X):
        Q, _ = np.linalg.qr(gauge_in_X.T); rk = int((sv_g > 1e-8).sum()); Q = Q[:, :rk]
        resid = float(norm(null - Q @ (Q.T @ null))) if null.shape[1] else 0.0
    else:
        rk = 0; resid = None
    # tachyon direction: growth of Im det Phi along it
    tach = None
    if wo[0] < -1e-5:
        u = Bm @ Uo[:, 0]
        e = 1e-3; tach = dict(eig=float(wo[0]), dImdet_dEps=(invariants(y + e * u)['detP'].imag - invariants(y - e * u)['detP'].imag) / (2 * e),
                              dA=(invariants(y + e * u)['A'] - invariants(y - e * u)['A']) / (2 * e))
        # follow the tachyon: minimise V from y + 0.05 u
        yt = minimize(VG, y + 0.05 * u, jac=True, method='BFGS', options=dict(gtol=1e-10, maxiter=400)).x
        tach['end'] = invariants(yt)
    OUT['hess'][nm] = dict(eig_even=we.tolist(), eig_odd=wo.tolist(), eig_all=we_all.tolist(), mix=mix,
                           n_gauge_gen_in_X=int(len(gauge_in_X)), gauge_rank_in_X=rk, n_null=int(null.shape[1]),
                           null_minus_gauge=resid, tachyon=tach)
    log(f'{nm}: even eig {np.array2string(we, precision=4)}')
    log(f'{nm}: odd  eig {np.array2string(wo, precision=4)}; mix {mix:.1e}; gauge gens keeping X {len(gauge_in_X)} '
        f'(rank {rk}); null dim {null.shape[1]}; |null - proj on gauge| {resid}')
    if tach:
        log(f'   tachyon {tach["eig"]:+.4e}: d Im detPhi/de {tach["dImdet_dEps"]:+.3e}, dA/de {tach["dA"]:+.1e}; '
            f'followed -> {fmt_inv(tach["end"])}')
    jdump('ref_static.json', OUT)
jdump('ref_static.json', OUT)
log('static done')
VC.EN.restore_setting()
