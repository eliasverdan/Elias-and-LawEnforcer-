"""Referee, item B(i): own one-loop matching at H_b, x = 1 (target: stored direct one loop M_h 124.7745).
Couplings from the shim's bv_common.at_scale (checked in ref_A_shim); everything after that is own code:
exact quadratic Hessians on the plane, heavy-only CW (the scheme's light set), joint vacuum + tuning by root finding,
and lambda from the exact valley V(h) = min_s V(s, h) - V(s0, 0) (not formula (b)'s Taylor coefficients).
Usage: TL_POINT=H_b py -3.11 ref_Bi.py. Writes referee/out/ref_Bi_<P>.json."""
import os, sys, json, math, pathlib, time
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
TLW = HERE.parent / 'twoloop'
sys.path.insert(0, str(TLW))
OUTD = HERE / 'out'; OUTD.mkdir(exist_ok=True)
t0 = time.time()
import tl_target as T   # noqa: E402
sys.path.insert(0, str(T.NOTES / 'benchmark_check_bv_2026-11-22' / 'working'))
import numpy as np   # noqa: E402
from scipy.optimize import minimize_scalar, brentq   # noqa: E402
import bv_common as Bc   # noqa: E402
RF = Bc.RF


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


pt = Bc.point(1)
sc = Bc.at_scale(pt, 1.0)
st = json.loads((TLW / 'out' / f'bv_run_{T.POINT}_x1.json').read_text(encoding='utf-8'))['scales'][0]
S = Bc.S; C = Bc.C; B = S.M.B; hs = Bc.hs
c = np.asarray(sc['c'], float); g = sc['g']; fam = sc['fam']; r = np.asarray(sc['rdir'], float)
n = np.asarray(S.nD5, float); n = n / np.linalg.norm(n)
gg = {0: g['4'], 1: g['L'], 2: g['R']}
PD = np.zeros(C.n); PD[list(hs.H.DOUB)] = 1.0
K64 = 1 / (64 * math.pi ** 2)
Hn = np.tensordot(c, np.array(B.hess(n)), axes=1); Hr = np.tensordot(c, np.array(B.hess(r)), axes=1)
Hx = 0.5 * (np.tensordot(c, np.array(B.hess(n + r)), axes=1) - Hn - Hr)
Vn = C.mass2(n, gg); Vr = C.mass2(r, gg); Vx = 0.5 * (C.mass2(n + r, gg) - Vn - Vr)
q = [float(c @ B.val(a * n + b * r)) for a, b in ((1, 0), (0, 1), (1, 1), (1, -1), (2, 1), (1, 2), (1, -2))]
# exact quartic in (s, h): fit the 5 monomials from 7 exact values (residual reported)
Mm = np.array([[a ** 4, a ** 3 * b, a * a * b * b, a * b ** 3, b ** 4] for a, b in ((1, 0), (0, 1), (1, 1), (1, -1), (2, 1), (1, 2), (1, -2))], float)
v4, *_ = np.linalg.lstsq(Mm, np.array(q), rcond=None)
log(f'quartic monomials {v4}; residual {np.abs(Mm @ v4 - q).max():.1e}')
Tn = C.t @ n
U, sv, _ = np.linalg.svd(Tn, full_matrices=True)
rk = int((sv > 1e-9 * sv.max()).sum())
Tu = np.einsum('ga,gij->aij', U[:, rk:], C.t)
ew = np.array([Tu[a] @ r for a in range(Tu.shape[0])])
Lm = np.concatenate([Tn.T, n[:, None], r[:, None], ew.T], axis=1)
UL, sL, _ = np.linalg.svd(Lm, full_matrices=False); UL = UL[:, sL > 1e-9 * sL.max()]
w_, V_ = np.linalg.eigh(np.eye(C.n) - UL @ UL.T); Qs = V_[:, w_ > 0.5]
Hn_q, Hr_q, Hx_q, PD_q = Qs.T @ Hn @ Qs, Qs.T @ Hr @ Qs, Qs.T @ Hx @ Qs, Qs.T @ np.diag(PD) @ Qs
Fn = [sum(cp[k] * S.M.ys[k](n) for k in S.names) for cp in fam]
Fr = [sum(cp[k] * S.M.ys[k](r) for k in S.names) for cp in fam]
log(f'light set {UL.shape[1]}, heavy scalars {Qs.shape[1]}')


def heavy_sets(s0):
    wv, Vv = np.linalg.eigh(s0 * s0 * Vn); Qv = Vv[:, wv > 1e-8 * s0 * s0]
    Qf = []
    for F in Fn:
        A = (s0 * F) @ (s0 * F).conj().T; wf, Uf = np.linalg.eigh(A); Qf.append(Uf[:, wf > 1e-8 * s0 * s0])
    return Qv, [Qv.T @ Vn @ Qv, Qv.T @ Vr @ Qv, Qv.T @ Vx @ Qv], Qf


def part(m2, cst, mult):
    m2 = m2[np.abs(m2) > 1e-30]
    return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))


def Vt(s, h, mt2, HS):
    Qv, Vq, Qf = HS
    v0 = v4[0] * s ** 4 + v4[1] * s ** 3 * h + v4[2] * s * s * h * h + v4[3] * s * h ** 3 + v4[4] * h ** 4 + 0.5 * mt2 * h * h
    ms = np.linalg.eigvalsh(s * s * Hn_q + h * h * Hr_q + 2 * s * h * Hx_q + mt2 * PD_q)
    mv = np.linalg.eigvalsh(s * s * Vq[0] + h * h * Vq[1] + 2 * s * h * Vq[2])
    mf = []
    for F, Fh, Q in zip(Fn, Fr, Qf):
        if Q.shape[1]:
            MF = s * F + h * Fh
            mf += list(np.linalg.eigvalsh(Q.conj().T @ (MF @ MF.conj().T) @ Q))
    return v0 + K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(np.array(mf), 1.5, -2))


s0 = Bc.v_ext_over_mu(sc)
mt2 = -0.24
HS = heavy_sets(s0)


def vac(m, s_start):
    rr = minimize_scalar(lambda s: Vt(s, 0.0, m, HS), bracket=(0.97 * s_start, s_start, 1.03 * s_start), tol=1e-12)
    return float(rr.x)


def curv(s, m, e):
    return (Vt(s, e, m, HS) - 2 * Vt(s, 0.0, m, HS) + Vt(s, -e, m, HS)) / e ** 2


for it in range(3):
    HS = heavy_sets(s0)
    mt2 = brentq(lambda m: curv(vac(m, s0), m, 1e-3 * s0), mt2 - 0.05, mt2 + 0.05, xtol=1e-12)
    s0 = vac(mt2, s0)
    log(f'round {it}: s0 {s0:.9f} mt2 {mt2:+.10f}  (stored {st["one"]["s0"]:.9f}, {st["one"]["mt2"]:+.10f})')
V00 = Vt(s0, 0.0, mt2, HS)
res = {}
for tag, fr in (('A', np.array([0.008, 0.012, 0.016, 0.02, 0.024, 0.028, 0.032])), ('B', np.array([0.004, 0.006, 0.008, 0.01, 0.012, 0.014]))):
    hh = fr * s0
    vv = np.array([minimize_scalar(lambda s: Vt(s, h, mt2, HS), bracket=(0.99 * s0, s0, 1.01 * s0), tol=1e-13).fun - V00 for h in hh])
    X = np.vstack([hh ** 2, hh ** 4, hh ** 6]).T
    co, *_ = np.linalg.lstsq(X, vv, rcond=None)
    lam = 4 * co[1] + sc['dl_mf']
    Mh = RF.mh_of(lam, sc['mu'])[0]
    res[tag] = dict(h2=float(co[0]), lam=float(lam), Mh=float(Mh))
    log(f'valley fit {tag}: h^2 coef {co[0]:+.2e}; lambda {lam:+.10f}; M_h {Mh:.5f}   (stored lambda {st["one"]["lam"]:+.10f}, '
        f'M_h {st["one"]["Mh"]:.5f})')
mh_chk = {str(l): RF.mh_of(l, sc['mu'])[0] for l in (-0.0106008667, -0.009370692072944432)}
log(f'mh_of check: {mh_chk} (record K1 124.56051, H_b B-held 124.94552)')
out = dict(point=T.POINT, s0=s0, mt2=mt2, fits=res, stored=st['one'], mh_chk=mh_chk, sec=round(time.time() - t0, 1))
(OUTD / f'ref_Bi_{T.POINT}.json').write_text(json.dumps(Bc.clean(out), indent=1), encoding='utf-8')
log('done')
