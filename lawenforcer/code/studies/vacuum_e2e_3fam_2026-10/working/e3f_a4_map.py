"""E3F addition A4 (reported, not deciding): the N1 critical curve c*(spectrum) at R from the A3 reduction.

For fhat = (0, x, 1)/sqrt(1 + x^2) and fhat = (s, s, 1)/sqrt(1 + 2 s^2): the overlap c* at which RC(1.07) changes (bisection
in c over [fhat_min^2, fhat_max^2] to 2e-3), and the N1 ray band's upper edge (grid 0.98-1.20 step 0.005, bisected to 5e-4)
on a grid of c. Uses the A3 basis (SCRATCH/A3_basis) and its reduction (checked in e3f_a3_reduction basis run 2).
Usage: python e3f_a4_map.py <run_id>
"""
import sys
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e3f_deps  # noqa: E402,F401  (numpy 2.5.3, scipy 1.18.1 from scripts/_deps; before numpy)
import numpy as np  # noqa: E402
import e3f_common as C  # noqa: E402
import e2e_common as EC  # noqa: E402

T0 = time.time()
RUN = sys.argv[1]
JS = HERE / f'e3f_a4_map_run{RUN}.json'
OUT = dict(protocol_sha256=C.protocol_sha(), curves={}, grids={})
BD = C.SCRATCH / 'A3_basis'
QKB = np.load(BD / 'QK_basis.npy', allow_pickle=True)[0]
Xb, Yb, Xd, Yd = np.load(BD / 'Bfit.npy')
portal1 = np.load(BD / 'portal1.npy')
cp = C.cfg('R')
t = cp['t']
DIRS = ['D5'] + C.RAY_NAMES
NAMED = EC.named_points()
GRID = [round(0.98 + 0.005*i, 6) for i in range(45)]


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def rc(fhat, c, k):
    fhat = np.asarray(fhat, float)
    rho = float(np.sum(fhat**4))
    yhat = np.sqrt(8)*C.G_COUP*fhat
    B = np.zeros((3, 3))
    B[:2, :2] = (rho*Xb + Yb) + k*(rho*Xd + Yd)
    u = (np.eye(3) + t*B/C.P16) @ np.array([1.0, 1.0, 0.0])
    u[2] = 0.0
    pot = C.NLLPot(None, u, c*portal1, C.G_COUP, C.G_COUP, yhat, yhat, cp['w']**2, cp['mu2'])
    s = t/C.P16
    co = dict(S1=rho, X1=k*rho, A0=s*rho*rho, Bp=s*c*c, V=s, C0=s*rho, A1=s*k*rho*rho, C1=s*k*rho, A2=s*k*k*rho*rho)
    rays = {}
    for nm in DIRS:
        Q = sum(w*QKB[b][nm][0] for b, w in co.items())
        K = sum(w*QKB[b][nm][1] for b, w in co.items())
        rays[nm] = C.Ray(pot, NAMED[nm], QK=(Q, K))
    return C.ray_criteria(pot, cp['w']/yhat.max(), rays)


def upper_edge(fhat, c):
    res = {k: rc(fhat, c, k)['RC'] for k in GRID}
    for _ in range(12):
        ks = sorted(res)
        pend = [round((ks[j] + ks[j + 1])/2, 7) for j in range(len(ks) - 1) if res[ks[j]] != res[ks[j + 1]] and ks[j + 1] - ks[j] > 5e-4]
        if not pend:
            break
        for k in pend:
            res[k] = rc(fhat, c, k)['RC']
    ks = sorted(res)
    isl, j = [], 0
    while j < len(ks):
        if res[ks[j]]:
            m = j
            while m + 1 < len(ks) and res[ks[m + 1]]:
                m += 1
            isl.append([ks[j], ks[m]])
            j = m + 1
        else:
            j += 1
    return isl


families = {}
for x in (0.0, 0.05, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0):
    f = np.array([0.0, x, 1.0])
    families[f'two-state x={x:g}'] = f/np.linalg.norm(f)
for s_ in (0.1, 0.25, 0.5, 1.0):
    f = np.array([s_, s_, 1.0])
    families[f'path-A spectrum s={s_:g}'] = f/np.linalg.norm(f)
for lab, f in families.items():
    rho = float(np.sum(f**4))
    clo, chi = float(np.min(f**2)), float(np.max(f**2))
    a, b = rc(f, clo, C.KAP_REF)['RC'], rc(f, chi, C.KAP_REF)['RC']
    cur = dict(fhat=f.tolist(), rho_M=rho, c_range=[clo, chi], RC_at_cmin=a, RC_at_cmax=b)
    if a != b:
        lo, hi = clo, chi
        ra = a
        while hi - lo > 2e-3:
            mid = (lo + hi)/2
            if rc(f, mid, C.KAP_REF)['RC'] == ra:
                lo = mid
            else:
                hi = mid
        cur['c_star'] = (lo + hi)/2
        cur['admits_below_c_star'] = bool(a)
    else:
        cur['c_star'] = None
    OUT['curves'][lab] = cur
    log(f"{lab}: rho_M {rho:.4f}; c in [{clo:.4f}, {chi:.4f}]: RC(1.07) at c_min {a}, at c_max {b}; "
        f"c* = {cur['c_star'] if cur['c_star'] is None else round(cur['c_star'], 4)}")
    C.jdump(JS, OUT)
# the upper edge on a (x, c) grid for the two-state spectra
for x in (0.0, 0.2, 0.45, 1.0):
    f = families[f'two-state x={x:g}']
    chi = float(np.max(f**2))
    rows = []
    for c in np.round(np.linspace(0.2, 1.0, 9)*chi, 6):
        isl = upper_edge(f, float(c))
        band = max(isl, key=lambda b: b[1] - b[0]) if isl else None
        rows.append(dict(c=float(c), islands=isl, band=band))
        log(f'two-state x={x:g}: c {c:.4f}: ray band {band}')
    OUT['grids'][f'two-state x={x:g}'] = rows
    C.jdump(JS, OUT)
log('done')
C.jdump(JS, OUT)
