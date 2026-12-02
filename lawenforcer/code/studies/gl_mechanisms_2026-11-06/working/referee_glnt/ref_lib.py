"""ref_lib.py -- independent referee code for Test GL-NT (9 Nov 2026).

Written by the referee from the formulas of the record (Test BAU s.1.3-1.8, Test BAU-S s.1.3-1.4) and of the
literature; it does NOT import or copy GL-NT's code (glnt/*.py) or GL-NR's loader.  Record constants are transcribed by
value from SR/scripts/bau_common.py and bau_sign_common.py; ref_consts_check.py compares them with the modules
(read-only import of the record's own code, which the brief allows).

Contents:
- light inputs (PMNS, CKM, V_L), mhat at m_R;
- the P-type reconstruction (own mpmath Takagi via eigh of A A^dag and a phase fix; own root formulas);
- heavy basis, Yukawas h, washout parameters K, CP asymmetries (own CRV form, regulated as the record);
- the P_F size window (own closed form of T_b and the shares), the window's Lambda_b(k) and scalar floor (own reader
  of glw/glw_windows.json), the K0 margins;
- H3: own Boltzmann solution of a unit non-thermal excess (decays, own inverse-decay washout, uncoupled and coupled
  flavour responses), own decoherent sequential scheme for the producer followed by the other staged states'
  washouts, the bracket over regimes, M_Delta, phantom and flavour coupling; the DL2 factor; BR_req.
"""
import os
import sys
import math
import json
import pathlib
import itertools

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '2'
sys.dont_write_bytecode = True

import numpy as np                      # noqa: E402
import mpmath as mp                     # noqa: E402
from scipy.integrate import solve_ivp, quad   # noqa: E402
from scipy.special import kv, kve       # noqa: E402
from scipy.linalg import expm           # noqa: E402

assert not any('_deps' in p for p in sys.path)

HERE = pathlib.Path(__file__).resolve().parent
GDIR = HERE.parent.parent                # N/gl_mechanisms_2026-11-06
SRDIR = GDIR.parent.parent               # spectral_route_2026-09
GLNT = GDIR / 'glnt'

# ----------------------------------------------------------------------------------------------------------------
# record constants (transcribed; checked by ref_consts_check.py)
# ----------------------------------------------------------------------------------------------------------------
MR0 = 45179895474961.92
W0 = 118155675007304.02
ETA_RUN = 0.7674424660487358
DMASS = np.array([0.000534035622776648, 0.26028980354231895, 79.82319316226037])
CKMP = dict(s12=0.2250, s23=0.0418, s13=0.00369, delta=1.14)
OSC = dict(s12=0.308, s13=0.02215, s23=0.47, delta_deg=212.0, dm21=7.49e-5, dm31=2.513e-3)
ETA_OBS = 6.12e-10
R_THR = 6.00e-10 / ETA_OBS
CONV = 0.96e-2
V_EW = 174.0
M_STAR = 1.08e-12
T_SPH = 131.7
REG_U, REG_2F = 5e11, 5e8
BAND = 3.0
VT_LO0, VT_HI0 = -14.0, math.log10(5e-10)
ZMAX = 30.0
C3 = np.array([[188 / 179, 32 / 179, 32 / 179], [49 / 358, 500 / 537, 142 / 537], [49 / 358, 142 / 537, 500 / 537]])
C2 = np.array([[581 / 589, 104 / 589], [194 / 589, 614 / 589]])
LAMBDA_U = 1.352709035781532e15
MBAR_PL = 2.435e18
K_MULT = 2.0
D_ADD = 1.0 / (32 * math.pi ** 2)
FCAP = 0.5681
GR_W1 = 0.540755
HIER = 3.0
HIER_HEAVY = 10.0
REL_FRAC = 0.1
DL2_MAX = 1.0
PI = math.pi


def m3max(k):
    return FCAP * k * MR0 / GR_W1


# ----------------------------------------------------------------------------------------------------------------
# the window: Lambda_b(k) and the scalar floor (own reader of glw/glw_windows.json)
# ----------------------------------------------------------------------------------------------------------------
_GLW = json.loads((GDIR / 'glw' / 'glw_windows.json').read_text(encoding='utf-8'))
WROWS = []
FLOORS = []
for _r in _GLW['rows']:
    _w = _r['window']
    _pts = []
    for _name in ('pt_LO', 'pt_Lc', 'pt_HI'):
        _q = _w.get(_name)
        if _q and _q.get('MWR') and _q.get('Lb'):
            _pts.append((_q['MWR'] / MR0, _q['Lb'], _q.get('B'), _q.get('v')))
            if _q.get('sph_min_nondoublet') is not None and _q.get('v'):
                FLOORS.append(dict(floor=math.sqrt(_q['sph_min_nondoublet']) * _q['v'] / _q['MWR'],
                                   k=_q['MWR'] / MR0, B=_q.get('B'), v=_q['v'], MWR=_q['MWR'], case=_r['case'],
                                   fit=_r['fit'], pt=_name))
    for _q in _r.get('inside', []):
        _pts.append((_q['MWR'] / MR0, _q['Lb'], _q.get('B'), _q.get('v')))
    _pts.sort(key=lambda x: x[0])
    WROWS.append(dict(case=_r['case'], fit=_r['fit'], k=np.array([p[0] for p in _pts]),
                      lb=np.array([p[1] for p in _pts]), B=[p[2] for p in _pts], v=[p[3] for p in _pts]))
FLOOR = min(f['floor'] for f in FLOORS)


def lb_band(k, interp='lin', tol=2e-3):
    """[min, max] of Lambda_b over the GL-W rows whose k range covers k (top tolerance tol)."""
    vals = []
    for r in WROWS:
        if r['k'][0] - 1e-9 <= k <= r['k'][-1] + tol:
            kk = min(max(k, r['k'][0]), r['k'][-1])
            if interp == 'lin':
                vals.append(float(np.interp(kk, r['k'], r['lb'])))
            else:
                vals.append(float(np.exp(np.interp(kk, r['k'], np.log(r['lb'])))))
    return (min(vals), max(vals), len(vals)) if vals else None


# ----------------------------------------------------------------------------------------------------------------
# light inputs
# ----------------------------------------------------------------------------------------------------------------
def pdg(t12, t13, t23, d):
    s12, c12, s13, c13, s23, c23 = math.sin(t12), math.cos(t12), math.sin(t13), math.cos(t13), math.sin(t23), \
        math.cos(t23)
    em, ep = complex(math.cos(d), -math.sin(d)), complex(math.cos(d), math.sin(d))
    return np.array([[c12 * c13, s12 * c13, s13 * em],
                     [-s12 * c23 - c12 * s23 * s13 * ep, c12 * c23 - s12 * s23 * s13 * ep, s23 * c13],
                     [s12 * s23 - c12 * c23 * s13 * ep, -c12 * s23 - s12 * c23 * s13 * ep, c23 * c13]], complex)


def ckm():
    return pdg(math.asin(CKMP['s12']), math.asin(CKMP['s13']), math.asin(CKMP['s23']), CKMP['delta'])


def light_inputs(ml, rho, sigma, s23, delta, rhoL, sigmaL):
    """mhat (GeV at m_R, Di Bari's sign: mhat = U diag(m/eta) U^T), PMNS U, masses (eV), V_L = CKM diag(e^i rhoL, 1,
    e^i sigmaL)."""
    m = np.array([ml, math.sqrt(ml ** 2 + OSC['dm21']), math.sqrt(ml ** 2 + OSC['dm31'])])
    U = pdg(math.asin(math.sqrt(OSC['s12'])), math.asin(math.sqrt(OSC['s13'])), math.asin(math.sqrt(s23)), delta)
    U = U @ np.diag([np.exp(1j * rho), 1.0, np.exp(1j * sigma)])
    mh = U @ np.diag(m * 1e-9 / ETA_RUN) @ U.T
    V = ckm() @ np.diag([np.exp(1j * rhoL), 1.0, np.exp(1j * sigmaL)])
    return mh, U, m, V


# ----------------------------------------------------------------------------------------------------------------
# mpmath Takagi (own method: eigenvectors of A A^dag, then phases so that U^dag A U^* is real and positive)
# ----------------------------------------------------------------------------------------------------------------
def mpm(A):
    A = np.asarray(A, complex)
    return mp.matrix([[mp.mpc(complex(A[i, j])) for j in range(A.shape[1])] for i in range(A.shape[0])])


def takagi_mp(A):
    """A complex symmetric mp.matrix (3x3): returns (sigma ascending list of mpf, U mp.matrix), A = U diag U^T."""
    H = A * A.transpose_conj()
    lam, Q = mp.eighe(H)
    idx = sorted(range(3), key=lambda k: mp.re(lam[k]))
    U0 = mp.matrix(3, 3)
    for c, k in enumerate(idx):
        for r in range(3):
            U0[r, c] = Q[r, k]
    Dm = U0.transpose_conj() * A * U0.conjugate()
    U = mp.matrix(3, 3)
    sig = []
    for c in range(3):
        ph = mp.arg(Dm[c, c])
        f = mp.expj(ph / 2)
        for r in range(3):
            U[r, c] = U0[r, c] * f
        sig.append(abs(Dm[c, c]))
    return sig, U


def to_np(A):
    return np.array([[complex(A[i, j]) for j in range(A.cols)] for i in range(A.rows)])


# ----------------------------------------------------------------------------------------------------------------
# the P-type reconstruction (Test BAU s.1.3): Z = D^-1/2 V mhat V^T D^-1/2 = vt Y^* + Y^-1/w, real vt > 0
# ----------------------------------------------------------------------------------------------------------------
def reconstruct(mh, V, vt, w, bits, dps=60, D=DMASS):
    """Returns dict(G (np), exists, M (heavy, np ascending), UM (np), mDp (np), h, K, Gmp) for real vt > 0 or vt = 0
    (type I).  Own formulas: r_small = 2/(w (sig + sqrt(sig^2 - 4 vt/w))), r_big = (sig + sqrt(...))/(2 vt)."""
    with mp.workdps(dps):
        Dh = [mp.sqrt(mp.mpf(float(x))) for x in D]
        Vm = mpm(V)
        Mh = mpm(mh)
        Z = Vm * Mh * Vm.T
        for i in range(3):
            for j in range(3):
                Z[i, j] = Z[i, j] / (Dh[i] * Dh[j])
        sig, UZ = takagi_mp(Z)
        wm = mp.mpf(float(w))
        vtm = mp.mpf(float(vt))
        ys = []
        for k in range(3):
            s = sig[k]
            if vtm == 0:
                if bits[k] != 0:
                    return dict(exists=False)
                ys.append(1 / (wm * s))
                continue
            disc = s * s - 4 * vtm / wm
            if disc < 0:
                return dict(exists=False, sig=[float(x) for x in sig])
            sq = mp.sqrt(disc)
            ys.append(2 / (wm * (s + sq)) if bits[k] == 0 else (s + sq) / (2 * vtm))
        Y = UZ.conjugate() * mp.diag(ys) * UZ.transpose_conj()
        Gt = mp.matrix(3, 3)
        for i in range(3):
            for j in range(3):
                Gt[i, j] = Dh[i] * Y[i, j] * Dh[j]
        Gm = Vm.T * Gt * Vm
        # identity check: mhat = vt G^* + m_D (w G)^-1 m_D^T, m_D = V^dag D V
        mD = Vm.transpose_conj() * mp.diag([mp.mpf(float(x)) for x in D]) * Vm
        rec = vtm * Gm.conjugate() + mD * (wm * Gm) ** -1 * mD.T
        dev = max(abs(rec[i, j] - Mh[i, j]) for i in range(3) for j in range(3)) / max(abs(Mh[i, j]) for i in range(3)
                                                                                       for j in range(3))
        MR = wm * Gm
        Mh_, UM = takagi_mp(MR)
        mDp = mD * UM.conjugate()
        out = dict(exists=True, sig=[float(x) for x in sig], G=to_np(Gm), M=np.array([float(x) for x in Mh_]),
                   UM=to_np(UM), mDp=to_np(mDp), mD=to_np(mD), mhat_dev=float(dev), vt=float(vt), w=float(w))
    out['h'] = out['mDp'] / V_EW
    out['K'] = (np.abs(out['mDp']) ** 2).T / (out['M'][:, None] * M_STAR)       # K[i, alpha]
    return out


# ----------------------------------------------------------------------------------------------------------------
# CP asymmetries: own CRV form (Covi-Roulet-Vissani; Nardi et al.), in Di Bari's sign (= minus CRV's), with the
# record's regulators a_j = (h^dag h)_jj M_j/(8 pi M_i) in the self-energy denominators; type II in the EFT form times
# the Antusch-King factor; the record's gauge dilution is 1 below M_WR (all states here)
# ----------------------------------------------------------------------------------------------------------------
def eps_flav(h, M, mII=None, MDelta=None, M_WR=None, g_R=None):
    hh = h.conj().T @ h                  # (h^dag h)_ij
    e1 = np.zeros((3, 3))
    e2 = np.zeros((3, 3))
    for i in range(3):
        for a in range(3):
            acc = 0.0
            for j in range(3):
                if j == i:
                    continue
                x = (M[j] / M[i]) ** 2
                reg = hh[j, j].real * M[j] / (8 * PI * M[i])
                if x > 1e4:
                    # large-x series of sqrt(x)[(1+x) ln(1+1/x) - 1 - 1/(1-x)] -> 3/(2 sqrt x) + ...
                    gx = (1.0 + 5.0 / (9 * x) + 13.0 / (18 * x * x)) * (3.0 / 2.0) / math.sqrt(x)
                else:
                    gx = math.sqrt(x) * ((1 + x) * math.log1p(1.0 / x) - 1.0 - (1 - x) / ((1 - x) ** 2 + reg ** 2))
                selfreg = (x - 1) / ((x - 1) ** 2 + reg ** 2)
                t1 = (np.conj(h[a, i]) * h[a, j] * hh[i, j]).imag * gx
                t2 = (np.conj(h[a, i]) * h[a, j] * hh[j, i]).imag * selfreg
                acc += t1 + t2
            e1[i, a] = acc / (8 * PI * hh[i, i].real)
        if mII is not None:
            vvec = mII @ np.conj(h[:, i])
            for a in range(3):
                e2[i, a] = 3 * M[i] / (16 * PI * V_EW ** 2 * hh[i, i].real) * (np.conj(h[a, i]) * vvec[a]).imag
    if mII is None or MDelta is None:
        return e1, e2, e1.copy()
    y = (MDelta / M) ** 2
    fak = np.where(y > 1e4, 1 - 2 / (3 * y) + 1 / (2 * y * y) - 2 / (5 * y ** 3), 2 * y * (1 - y * np.log1p(1 / y)))
    tot = e1 + fak[:, None] * e2
    return e1, e2, tot


# ----------------------------------------------------------------------------------------------------------------
# P_F (Test BAU-S s.1.3-1.4): T_b, shares, L_s, c_eff band, size window
# ----------------------------------------------------------------------------------------------------------------
def pf_quantities(R, w):
    G, mD, M, UM = R['G'], R['mD'], R['M'], R['UM']
    Tb_trace = float(np.real(np.trace(np.conj(G) @ np.conj(mD) @ G @ np.conj(mD).T)))
    Q = UM.T @ mD @ np.conj(UM)
    X = M[:, None] * M[None, :] * Q ** 2
    Tb = float(np.real(X.sum())) / w ** 2
    s = np.real(X.sum(axis=1)) / (w ** 2 * Tb)
    Ls = float(np.sum(s * np.log(M ** 2)))
    return dict(Tb=Tb, Tb_trace=Tb_trace, shares=s, Ls=Ls)


def c_eff(Ls, lam):
    return (math.log(lam ** 2) - Ls) / (32 * PI ** 2)


def c_band(a, b):
    lo = (a / K_MULT if a >= 0 else K_MULT * a) - D_ADD
    hi = (K_MULT * b if b >= 0 else b / K_MULT) + D_ADD
    return lo, hi


def pf_window(Tb, Ls, w, lam_lo, lam_hi, md_lo, md_hi):
    """Own-sign (vt > 0) window [wlo, whi] for |vt| and the band (lo, hi)."""
    lo, hi = c_band(c_eff(Ls, lam_lo), c_eff(Ls, lam_hi))
    wlo = 4 * max(lo, 0.0) * w * Tb / md_hi ** 2
    whi = 4 * max(hi, 0.0) * w * Tb / md_lo ** 2
    return wlo, whi, lo, hi


# ----------------------------------------------------------------------------------------------------------------
# Boltzmann pieces (own): D(z) = K z K1/K2, W(z) = K z^3 K1/4, omega(z0, z1) = int z^3 K1/4
# ----------------------------------------------------------------------------------------------------------------
def omega(z0, z1=np.inf):
    z1 = min(z1, 700.0)
    if z0 >= z1:
        return 0.0
    edges = [z0] + [p for p in (0.3, 1.0, 3.0, 8.0, 20.0, 50.0, 150.0) if z0 < p < z1] + [z1]
    return float(sum(quad(lambda z: 0.25 * z ** 3 * kv(1, z), a, b, epsabs=0.0, epsrel=1e-12, limit=500)[0]
                     for a, b in zip(edges[:-1], edges[1:])))


def z_end(Ki, Mi):
    ze = max(100.0, 20.0 / math.sqrt(Ki)) if Ki > 0 else 100.0
    return min(ze, Mi / T_SPH)


def unit_nt(Ki, zp, ze, P0list=(), blocks=()):
    """A unit non-thermal excess N(zp) = 1 that decays (rate D) and whose asymmetry is washed by inverse decays (W).
    Returns kappas for each P0 (uncoupled) and the response matrix for each coupled block (p vector, C): dY/dz =
    D N I - W diag(p) C Y."""
    P0list = np.asarray(P0list, float)
    nu = len(P0list)
    blks = [(np.asarray(p, float), np.asarray(C, float)) for p, C in blocks]
    Ms = [np.diag(p) @ C for p, C in blks]
    ns = [len(p) for p, _ in blks]
    ntot = 1 + nu + sum(n * n for n in ns)
    if zp >= ze:
        return dict(kap=np.ones(nu), Kc=[np.eye(n) for n in ns])

    def rhs(z, y):
        Dz = Ki * z * kve(1, z) / kve(2, z)
        Wz = 0.25 * Ki * z ** 3 * kv(1, z)
        out = np.empty_like(y)
        N = y[0]
        out[0] = -Dz * N
        out[1:1 + nu] = Dz * N - P0list * Wz * y[1:1 + nu]
        k = 1 + nu
        for n, Mb in zip(ns, Ms):
            Y = y[k:k + n * n].reshape(n, n)
            out[k:k + n * n] = (Dz * N * np.eye(n) - Wz * (Mb @ Y)).ravel()
            k += n * n
        return out

    y0 = np.zeros(ntot)
    y0[0] = 1.0
    sol = solve_ivp(rhs, (zp, ze), y0, method='LSODA', rtol=1e-10, atol=1e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    yf = sol.y[:, -1]
    kap = yf[1:1 + nu]
    Kc = []
    k = 1 + nu
    for n in ns:
        Kc.append(yf[k:k + n * n].reshape(n, n))
        k += n * n
    return dict(kap=kap, Kc=Kc, N_end=yf[0])


def regime_of(T):
    return 'U' if T > REG_U else ('2F' if T > REG_2F else '3F')


def regime_opts(T, Ki):
    """The record's band rule (Test BAU s.1.7), applied to a temperature or mass T."""
    opts = {regime_of(T)}
    lo = max(BAND, Ki / 10.0)
    if REG_U / lo <= T <= REG_U * BAND:
        opts |= {'U', '2F'}
    if REG_2F / lo <= T <= REG_2F * BAND:
        opts |= {'2F', '3F'}
    return sorted(opts, key=lambda r: {'U': 0, '2F': 1, '3F': 2}[r])


ORD = {'U': 0, '2F': 1, '3F': 2}


def more_dec(r, r0):
    return r if ORD[r] >= ORD[r0] else r0


# ----------------------------------------------------------------------------------------------------------------
# own scheme for the non-thermal piece: producer p (unit excess) then the other staged states' washouts (t = 1)
# ----------------------------------------------------------------------------------------------------------------
def producer_solution(K, p, r, zp, ze, staged_p):
    Ka = K[p]
    Ki = float(Ka.sum())
    if not staged_p:
        if r == 'U':
            return dict(kU=1.0, kUph=1.0)
        if r == '2F':
            return dict(kt=1.0, kp=1.0, kph=1.0, K2c=np.eye(2))
        return dict(k3=np.ones(3), K3c=np.eye(3))
    if r == 'U':
        s = unit_nt(Ki, zp, ze, P0list=[1.0, 0.5])
        return dict(kU=s['kap'][0], kUph=s['kap'][1])
    if r == '2F':
        Kt, Kp = float(Ka[2]), float(Ka[0] + Ka[1])
        s = unit_nt(Ki, zp, ze, P0list=[Kt / Ki, Kp / Ki, 0.5 * Kp / Ki], blocks=[(np.array([Kp / Ki, Kt / Ki]), C2)])
        return dict(kt=s['kap'][0], kp=s['kap'][1], kph=s['kap'][2], K2c=s['Kc'][0])
    s = unit_nt(Ki, zp, ze, P0list=Ka / Ki, blocks=[(Ka / Ki, C3)])
    return dict(k3=np.array(s['kap']), K3c=s['Kc'][0])


def washer(K, j, r, z0, ze):
    """Washout data of a staged state j (its washout of a pre-existing asymmetry over [z0, ze])."""
    Ka = K[j]
    om = omega(z0, ze)
    if r == 'U':
        return dict(wU=math.exp(-float(Ka.sum()) * om))
    if r == '2F':
        Kt, Kp = float(Ka[2]), float(Ka[0] + Ka[1])
        return dict(wt=math.exp(-Kt * om), wp=math.exp(-Kp * om), W2c=expm(-om * np.diag([Kp, Kt]) @ C2))
    return dict(w3=np.exp(-Ka * om), W3c=expm(-om * np.diag(Ka) @ C3))


def decohere(A, r):
    A = A.copy()
    if r in ('2F', '3F'):
        A[0:2, 2] = 0
        A[2, 0:2] = 0
    if r == '3F':
        A = np.diag(np.diag(A))
    return A


def nt_response(h, K, eps, p, r_p, sol_p, others, washers, ph, co):
    """N_{B-L} from a unit non-thermal producer (asymmetry vector eps of p) followed by the washouts of `others` (list
    of (j, r_j)) with full fractions.  Own implementation of the record's density-matrix bookkeeping."""
    A = np.zeros((3, 3), complex)
    e = eps[p]
    # production
    if r_p == 'U':
        l = h[:, p] / np.linalg.norm(h[:, p])
        P = np.outer(l, l.conj())
        A = A + e.sum() * sol_p['kU'] * P
        if ph:
            A = A + np.diag((e - np.abs(l) ** 2 * e.sum()) * sol_p['kUph'])
    elif r_p == '2F':
        ep = e[0] + e[1]
        t = h[0:2, p] / np.linalg.norm(h[0:2, p])
        Pt = np.outer(t, t.conj())
        if co:
            a1 = sol_p['K2c'] @ np.array([ep, e[2]])
            A[0:2, 0:2] = a1[0] * Pt
            A[2, 2] = a1[1]
        else:
            A[0:2, 0:2] = ep * sol_p['kp'] * Pt
            A[2, 2] = e[2] * sol_p['kt']
        if ph:
            Kp = K[p, 0] + K[p, 1]
            A[0:2, 0:2] += np.diag([e[0] - K[p, 0] / Kp * ep, e[1] - K[p, 1] / Kp * ep]) * sol_p['kph']
    else:
        d = (sol_p['K3c'] @ e) if co else e * sol_p['k3']
        A = np.diag(d).astype(complex)
    # the other staged states' washouts, in time order
    for j, r in others:
        A = decohere(A, r)
        wd = washers[(j, r)]
        if r == 'U':
            l = h[:, j] / np.linalg.norm(h[:, j])
            P = np.outer(l, l.conj())
            X = math.sqrt(wd['wU']) * P + (np.eye(3) - P)
            A = X @ A @ X
        elif r == '2F':
            t = h[0:2, j] / np.linalg.norm(h[0:2, j])
            Pt = np.outer(t, t.conj())
            Qt = np.eye(2) - Pt
            B = A[0:2, 0:2].copy()
            if co:
                a0 = np.array([np.real(t.conj() @ B @ t), np.real(A[2, 2])])
                a1 = wd['W2c'] @ a0
                B = Qt @ B @ Qt + math.sqrt(wd['wp']) * (Pt @ B @ Qt + Qt @ B @ Pt) + a1[0] * Pt
                A[2, 2] = a1[1]
            else:
                A[2, 2] = A[2, 2] * wd['wt']
                X = math.sqrt(wd['wp']) * Pt + Qt
                B = X @ B @ X
            A[0:2, 0:2] = B
        else:
            d = np.real(np.diag(A))
            d = (wd['W3c'] @ d) if co else d * wd['w3']
            A = np.diag(d).astype(complex)
    return float(np.real(np.trace(A)))


def assignments(M, K, states):
    """Regime assignments of the listed staged states (decreasing mass), the record's band rule and ordering."""
    opts = [regime_opts(M[i], K[i].sum()) for i in states]
    out = []
    for combo in itertools.product(*opts):
        if any(ORD[combo[a]] > ORD[combo[a + 1]] for a in range(len(combo) - 1)):
            continue
        out.append(dict(zip(states, combo)))
    return out


def n1_engine(T_RH, m_phi):
    """Engine abundance per unit BR: Y = (3/2) BR T_RH/m_phi; one engine unit is n_N^eq(T >> M)/s with the
    normalisation fixed by CONV (own derivation: Y1 = CONV/(a_sph s0/n_gamma0))."""
    zeta3 = 1.2020569031595942
    s0_ng = PI ** 4 * 43.0 / (45.0 * 11.0 * zeta3)
    Y1 = CONV / ((28.0 / 79.0) * s0_ng)
    return 1.5 * T_RH / m_phi / Y1, Y1


def h3_nt_bracket(R, p, T_RH, md_list, eps_by_md, bands=True):
    """Own bracket of the non-thermal unit response: per (MD, phantom, coupling) the min and max over regime
    assignments (producer options from the band rule at T_RH, K_p; other staged states by mass, made at least as
    decohered as the producer).  Returns dict keyed by (MD, ph, co) -> (lo, hi), and the central value."""
    M, K, h = R['M'], R['K'], R['h']
    zp = M[p] / T_RH
    staged_p = zp <= ZMAX
    Kp = float(K[p].sum())
    ze_p = z_end(Kp, M[p])
    staged = [i for i in (2, 1, 0) if M[i] / T_RH <= ZMAX]
    others = [j for j in staged if j != p]
    r_opts = regime_opts(T_RH, Kp) if bands else [regime_of(T_RH)]
    sols = {r: producer_solution(K, p, r, max(1e-4, zp), ze_p, staged_p) for r in set(r_opts) | {regime_of(T_RH)}}
    washers = {}
    for j in others:
        for r in ('U', '2F', '3F'):
            washers[(j, r)] = washer(K, j, r, max(1e-4, M[j] / T_RH), z_end(float(K[j].sum()), M[j]))
    base = assignments(M, K, others) if others else [dict()]
    combos = []
    seen = set()
    for r_p in r_opts:
        for ro in base:
            seq = [(j, more_dec(ro[j], r_p)) for j in others]
            key = (r_p, tuple(seq))
            if key not in seen:
                seen.add(key)
                combos.append((r_p, seq))
    out = {}
    for md in md_list:
        eps = eps_by_md[md]
        for ph in (False, True):
            for co in (False, True):
                vals = [nt_response(h, K, eps, p, r_p, sols[r_p], seq, washers, ph, co) for r_p, seq in combos]
                out[(md, ph, co)] = (min(vals), max(vals))
    r_c = regime_of(T_RH)
    seq_c = [(j, more_dec(regime_of(M[j]), r_c)) for j in others]
    md_c = md_list[1] if len(md_list) == 3 else md_list[0]
    Vc = nt_response(h, K, eps_by_md[md_c], p, r_c, sols[r_c], seq_c, washers, False, False)
    return dict(br=out, Vc=Vc, r_opts=r_opts, combos=combos, sols=sols, staged=staged, others=others, zp=zp,
                Kp=Kp, staged_p=staged_p)


def dl2_integral(R, i, T_c, vt):
    """The record's Delta L = 2 integral for a producing state i: 0.186 (M_i/1e10) mbar^2/max(M_i/T_c, 1), mbar the
    Frobenius norm (eV) of vt G^* + sum over heavier states of v^2 h_j h_j^T/M_j."""
    M, h, G = R['M'], R['h'], R['G']
    keff = vt * np.conj(G) + sum(V_EW ** 2 * np.outer(h[:, j], h[:, j]) / M[j] for j in range(3) if M[j] > M[i])
    mbar = np.linalg.norm(keff) * 1e9
    return 0.186 * (M[i] / 1e10) * mbar ** 2 / max(M[i] / T_c, 1.0), mbar


def write_json(path, obj):
    def conv(o):
        if isinstance(o, dict):
            return {str(k): conv(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [conv(x) for x in o]
        if isinstance(o, np.ndarray):
            return conv(o.tolist())
        if isinstance(o, complex):
            return [o.real, o.imag]
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, np.bool_):
            return bool(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, float) and not math.isfinite(o):
            return str(o)
        return o
    pathlib.Path(path).write_text(json.dumps(conv(obj), indent=1), encoding='utf-8')
