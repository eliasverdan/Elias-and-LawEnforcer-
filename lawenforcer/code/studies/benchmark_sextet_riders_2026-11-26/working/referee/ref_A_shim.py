"""Referee, items A and B(i): the twoloop shim seen from inside each check's own setup, and an own one-loop matching
at x = 1. Usage: TL_POINT=H_b py -3.11 ref_A_shim.py. Writes only referee/out/ref_A_shim_<P>.json."""
import os, sys, json, math, pathlib, time
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
TLW = HERE.parent / 'twoloop'
sys.path.insert(0, str(TLW))
OUTD = HERE / 'out'; OUTD.mkdir(exist_ok=True)
t0 = time.time()
import tl_target as T   # noqa: E402  (as the drivers do: first)
os.environ['VC_CACHE'] = str(HERE / 'cache_unused')   # never written: no Sub is built here
import numpy as np   # noqa: E402
HE = T.HE; EN = T.EN
res = dict(point=T.POINT, LB_shim=T.LB)


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


log(f'after tl_target: HE.LB {HE.LB:.10e}')
res['LB_after_shim'] = HE.LB
sys.path.insert(0, str(T.NOTES / 'benchmark_check_bv_2026-11-22' / 'working'))
import bv_common as Bc   # noqa: E402
RF = Bc.RF
res['bv_R_is_shim_R'] = Bc.R is T.R
res['bv_cp_hs_is_shim'] = Bc.cp.hs is T.R.hs
res['n_K'] = [int(Bc.C.n), int(Bc.S.K)]
log(f'bv_common: R is shim R {Bc.R is T.R}; cp.hs is shim hs {Bc.cp.hs is T.R.hs}; n {Bc.C.n} K {Bc.S.K}; HE.LB {HE.LB:.10e}')
# watch for any LB reset on the way
calls = []
_orig_rr = RF.restore
RF.restore = lambda: (calls.append('RF.restore'), _orig_rr())[1]
pt = Bc.point(1)
gw = pt['r']['gw']
log(f'bv point(1): HE.LB {HE.LB:.10e}; f_in {pt["f_in"]}; GW B {gw["B"]:.10e} v {gw["v"]:.10e} MWR/mR {gw["MWR"] / Bc.MR:.10f}')
M2H = json.loads((T.BSW / 'out' / f'M2H_{T.POINT}.json').read_text(encoding='utf-8')) if not T.POINT.startswith('K1') else None
S2H = json.loads((T.BSW / 'out' / f'S2H_{T.POINT}.json').read_text(encoding='utf-8')) if not T.POINT.startswith('K1') else None
ref = S2H['s2']['final']['base']['GW'] if S2H else None
res['bv_point'] = dict(LB=HE.LB, f_in=pt['f_in'], B=gw['B'], v=gw['v'], MWR_over_mR=gw['MWR'] / Bc.MR,
                       S2H_GW=dict(B=ref['B'], v=ref['v'], MWR=ref['MWR'] / Bc.MR) if ref else None,
                       S2H_f_in=S2H['f_in'] if S2H else None)
if ref:
    log(f'   S2H stored GW: B {ref["B"]:.10e} v {ref["v"]:.10e} MWR/mR {ref["MWR"] / Bc.MR:.10f}; S2H f_in {S2H["f_in"]}')
sc = Bc.at_scale(pt, 1.0)
log(f'bv at_scale(1): g {sc["g"]}; record Mh_B_held {sc["record"]["Mh_B_held"]:.8f} K {sc["record"]["K"]:.10e}; '
    f'HE.LB {HE.LB:.10e}')
st = json.loads((TLW / 'out' / f'bv_run_{T.POINT}_x1.json').read_text(encoding='utf-8'))['scales'][0] \
    if (TLW / 'out' / f'bv_run_{T.POINT}_x1.json').exists() else None
res['bv_x1'] = dict(g=sc['g'], Mh_B_held=sc['record']['Mh_B_held'], K=sc['record']['K'], Lh=sc['record']['Lh'],
                    stored_Mh_B_held=st['record']['Mh_B_held'] if st else None, stored_K=st['record']['K'] if st else None)
# ri_common
sys.path.insert(0, str(T.NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working'))
import ri_common as RC   # noqa: E402
cR, gR, famR = RC.couplings(0.0)
dc = float(np.abs(np.asarray(cR) - sc['c']).max() / np.abs(sc['c']).max())
log(f'ri_common: R is shim R {RC.R is T.R}; RC.LB {RC.LB:.10e}; TAU_MAX {RC.TAU_MAX:.6f} (ln(LB/mR) '
    f'{math.log(T.LB / RC.MR):.6f}); RUN v {RC.RUN["gw"]["v"]:.10e}; couplings(0) g {gR}; max rel |c - bv c| {dc:.1e}; '
    f'HE.LB {HE.LB:.10e}')
res['ri'] = dict(R_is_shim=RC.R is T.R, LB=RC.LB, TAU_MAX=RC.TAU_MAX, v=RC.RUN['gw']['v'], g=gR, dc_vs_bv=dc,
                 HE_LB=HE.LB)
# vc_common
sys.path.insert(0, str(T.NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working'))
import vc_common as VC   # noqa: E402
log(f'vc_common: RC is ri_common {VC.RC is RC}; R is shim R {VC.R is T.R}; CACHE {VC.CACHE}; N {VC.N}; '
    f'BV start (K1 file) x=1 {VC.BV[1.0]}')
res['vc'] = dict(R_is_shim=VC.R is T.R, N=VC.N, K1_start_x1=VC.BV[1.0])
# restore_setting wrapper
EN.restore_setting(); EN.set_majorana(pt['f_in'])
log(f'after EN.restore_setting(): HE.LB {HE.LB:.10e}  (wrapped: {EN.restore_setting is not T._orig_restore})')
res['LB_after_restore'] = HE.LB
res['ref_lib_restore_calls'] = calls
# K1's couplings for contrast
d1 = json.loads((T.J4OUT / 'S2_c1_it1.json').read_text(encoding='utf-8'))
res['K1_f_in'] = d1['f_in']

# ------------------------------------------------------------------ B(i): own one-loop matching at x = 1
log('B(i): own one-loop matching at x = 1 (valley method)')
S = Bc.S; C = Bc.C; B = S.M.B; hs = Bc.hs
c = np.asarray(sc['c'], float); g = sc['g']; fam = sc['fam']; r = np.asarray(sc['rdir'], float)
n = np.asarray(S.nD5, float); n = n / np.linalg.norm(n)
gg = {0: g['4'], 1: g['L'], 2: g['R']}
PD = np.zeros(C.n); PD[list(hs.H.DOUB)] = 1.0
K64 = 1 / (64 * math.pi ** 2)
# light set (the scheme's definition): Goldstones T n, n, r, unbroken generators acting on r
Tn = C.t @ n
U, sv, _ = np.linalg.svd(Tn, full_matrices=True)
rk = int((sv > 1e-9 * sv.max()).sum())
Tu = np.einsum('ga,gij->aij', U[:, rk:], C.t)
ew = np.array([Tu[a] @ r for a in range(Tu.shape[0])])
Lm = np.concatenate([Tn.T, n[:, None], r[:, None], ew.T], axis=1)
UL, sL, _ = np.linalg.svd(Lm, full_matrices=False); UL = UL[:, sL > 1e-9 * sL.max()]
w_, V_ = np.linalg.eigh(np.eye(C.n) - UL @ UL.T); Qs = V_[:, w_ > 0.5]
log(f'   light set dim {UL.shape[1]}; heavy scalars {Qs.shape[1]}')
Fn = [sum(cp[k] * S.M.ys[k](n) for k in S.names) for cp in fam]
Fr = [sum(cp[k] * S.M.ys[k](r) for k in S.names) for cp in fam]


def V0(s, h, mt2):
    return float(c @ B.val(s * n + h * r)) + 0.5 * mt2 * h * h


def heavy_sets(s0):
    Mv = C.mass2(s0 * n, gg); wv, Vv = np.linalg.eigh(Mv)
    Qv = Vv[:, wv > 1e-8 * s0 * s0]
    Qf = []
    for F in Fn:
        A = (s0 * F) @ (s0 * F).conj().T; wf, Uf = np.linalg.eigh(A); Qf.append(Uf[:, wf > 1e-8 * s0 * s0])
    return Qv, Qf


def V1(s, h, mt2, Qv, Qf):
    phi = s * n + h * r
    Ms = np.tensordot(c, np.array(B.hess(phi)), axes=1); Ms[np.diag_indices_from(Ms)] += mt2 * PD
    ms = np.linalg.eigvalsh(Qs.T @ Ms @ Qs)
    mv = np.linalg.eigvalsh(Qv.T @ C.mass2(phi, gg) @ Qv)
    mf = []
    for F, Fh, Q in zip(Fn, Fr, Qf):
        if Q.shape[1]:
            MF = s * F + h * Fh
            mf += list(np.linalg.eigvalsh(Q.conj().T @ (MF @ MF.conj().T) @ Q))
    mf = np.array(mf)

    def part(m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-30]
        return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
    return K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(mf, 1.5, -2))


from scipy.optimize import minimize_scalar, brentq   # noqa: E402
s_guess = Bc.v_ext_over_mu(sc)
Qv, Qf = heavy_sets(s_guess)
mt2 = -0.24


def Vt(s, h, mt2):
    return V0(s, h, mt2) + V1(s, h, mt2, Qv, Qf)


def vac(mt2, s_start):
    rr = minimize_scalar(lambda s: Vt(s, 0.0, mt2), bracket=(0.95 * s_start, s_start, 1.05 * s_start), tol=1e-12)
    return float(rr.x)


def curv_h(s, mt2, e):
    return (Vt(s, e, mt2) - 2 * Vt(s, 0.0, mt2) + Vt(s, -e, mt2)) / e ** 2


s0 = s_guess
for it in range(3):
    Qv, Qf = heavy_sets(s0)
    f = lambda m: curv_h(vac(m, s0), m, 2e-3 * s0)
    mt2 = brentq(f, -0.6, 0.0, xtol=1e-13)
    s0 = vac(mt2, s0)
    log(f'   round {it}: s0 {s0:.9f} mt2 {mt2:+.10f}')
# valley: V(h) = min_s V(s, h) - V(s0, 0); fit c4 h^4 + c6 h^6 + c2 h^2
Vs0 = Vt(s0, 0.0, mt2)
hs_ = np.array([0.008, 0.012, 0.016, 0.02, 0.024, 0.028, 0.032]) * s0
vv = []
for h in hs_:
    rr = minimize_scalar(lambda s: Vt(s, h, mt2), bracket=(0.98 * s0, s0, 1.02 * s0), tol=1e-12)
    vv.append(rr.fun - Vs0)
vv = np.array(vv)
X = np.vstack([hs_ ** 2, hs_ ** 4, hs_ ** 6]).T
co, *_ = np.linalg.lstsq(X, vv, rcond=None)
lam_valley = 4 * co[1]
lam = lam_valley + sc['dl_mf']
Mh = RF.mh_of(lam, sc['mu'])[0]
# fixed-s check (no valley) to separate K^2/4B
log(f'   own: s0 {s0:.9f} (stored {st["one"]["s0"] if st else None}); mt2 {mt2:+.10f} (stored {st["one"]["mt2"] if st else None}); '
    f'h^2 coef {co[0]:+.2e}; lambda_valley {lam_valley:+.9f}; + dl_mf {sc["dl_mf"]:+.3e} -> lambda {lam:+.9f}; M_h {Mh:.5f} '
    f'(stored {st["one"]["Mh"] if st else None}, lambda {st["one"]["lam"] if st else None})')
res['B_i'] = dict(s0=s0, mt2=mt2, h2coef=float(co[0]), lam_valley=float(lam_valley), dl_mf=sc['dl_mf'], lam=float(lam),
                  Mh=float(Mh), stored=st['one'] if st else None)
# M_h map cross-check: mh_of at the record's lambda values
for lamx in (-0.0106008667, -0.009370692072944432, -0.00991853470553519):
    log(f'   mh_of({lamx:+.10f}, m_R) = {RF.mh_of(lamx, sc["mu"])[0]:.5f}')
res['sec'] = round(time.time() - t0, 1)
(OUTD / f'ref_A_shim_{T.POINT}.json').write_text(json.dumps(Bc.clean(res), indent=1), encoding='utf-8')
log('done')
