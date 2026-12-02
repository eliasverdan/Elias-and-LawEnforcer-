"""Referee r7: the plane coefficients of the quartic invariants from the matrices (they feed r3's exchange-class scan),
and the LR-block example's own checks (boundedness, H and phi spheres, the rank-one orbit's lowest portal).

Invariants (rcommon.invariants): Tr P^2, (Tr P)^2, Tr J^2, (Tr J)^2, Tr J_L^2, (Tr J_L)^2, Tr G^2, (Tr G)^2, 2 Tr(O O^dag)
with J = P_RR, J_L = P_LL, O = P_LR, G the H-only density. For each: the S-type and T^2-type parts of its D5 value
(units c_M^4 = 64 g^4), the portals k_u, k_d at D5 by polarisation (units c_M^2 c_D^2 = 4 g^4, as k/2), and the
one-doublet and unitary quartics (units c_D^4 = g^4/4).
Usage: python r7_exchange_class.py > r7_exchange_class_run<k>_output.txt
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rcommon as R  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
T0 = time.time()
OUT = {}
G4 = R.GSQ**2
cM4, cMD, cD4 = 64*G4, 4*G4, G4/4


def log(s):
    print(f'{s} [{time.time() - T0:.0f} s]', flush=True)


NAMES = ['TrP2', '(TrP)^2', 'TrJ2', '(TrJ)^2', 'TrJL2', '(TrJL)^2', 'TrG2', '(TrG)^2', 'TrO2']
EXPECT = {'TrP2': (1, 0, 4, 0, 8, 4), '(TrP)^2': (0, 1, 16, 16, 64, 64), 'TrJ2': (1, 0, 2, 0, 4, 2),
          '(TrJ)^2': (0, 1, 8, 8, 16, 16), 'TrJL2': (0, 0, 0, 0, 4, 2), '(TrJL)^2': (0, 0, 0, 0, 16, 16),
          'TrG2': (1, 0, 0, 0, 0, 0), '(TrG)^2': (0, 1, 0, 0, 0, 0), 'TrO2': (0, 0, 2, 0, 0, 0)}
worst = 0.0
tab = {}
for nm in NAMES:
    f = lambda z, nm=nm: R.V4_basis(z, nm)  # noqa: E731
    vD5 = f(R.XD5)/cM4                       # S = T^2 = 1 at unit T
    vSP = f(R.XSP)/cM4                       # S = 1/8, T^2 = 1
    QT = (8*vSP - vD5)/7
    QS = vD5 - QT
    ps = R.portal_summary(R.portal_matrix(f, R.XD5))
    Ku, Kd = ps['k_u']/2/cMD, ps['k_d']/2/cMD
    D1, DU = f(R.E_U)/cD4, f(R.E_UNI)/cD4
    got = (QS, QT, Ku, Kd, D1, DU)
    # E (rank one, entangled) must give the same H value as D5 for every invariant (U(8) invariance at phi = 0)
    eE = abs(f(R.XE) - f(R.XD5))/max(abs(f(R.XD5)), 1e-300) if abs(f(R.XD5)) > 0 else abs(f(R.XE))
    dev = max(abs(a - b) for a, b in zip(got, EXPECT[nm]))
    worst = max(worst, dev)
    tab[nm] = dict(got=got, expect=EXPECT[nm], dev=dev, mixing=ps['mixing'], spread=ps['spread'], E_vs_D5=eE)
    log(f'{nm:9s}: (S, T^2, K_u, K_d, D_one, D_unitary) = {tuple(round(v, 12) for v in got)}; expected {EXPECT[nm]}; '
        f'dev {dev:.1e}; mixing {ps["mixing"]:.1e}; E vs D5 {eE:.1e}')
log(f'all invariants: worst deviation from the hand table {worst:.1e}')
OUT['table'] = tab

# ---------------------------------------------------------------- the LR example: kappa = 1.03, aO = -0.3 b
c = dict(R.su16_coeffs(1.03), aO=-0.3*R.B)
c0 = R.su16_coeffs(1.03)


def sphere_min(c, starts, n_rand=30, seed=4):
    rs = np.random.default_rng(seed)
    st = list(starts) + [rs.normal(size=80) for _ in range(n_rand)]
    for _ in range(15):
        h = rs.normal(size=8) + 1j*rs.normal(size=8)
        x = R.x_of(H=R.unitT(np.outer(h, h)))
        x[72:] = rs.normal(size=8)*rs.uniform(0.2, 1.5)
        st.append(x)

    def fun(z):
        V, Gr = R.V4_grad_batch(z[:, None], c)
        V, Gr = float(V[0]), Gr[:, 0]
        n2 = float(z @ z)
        return V/n2**2*1e2, (Gr/n2**2 - 4*V*z/n2**3)*1e2
    best = None
    for z0 in st:
        r = minimize(fun, z0/np.linalg.norm(z0), jac=True, method='L-BFGS-B',
                     options=dict(maxiter=1500, ftol=1e-15, gtol=1e-10))
        z = r.x/np.linalg.norm(r.x)
        v = R.V4f(z, c)
        if best is None or v < best[0]:
            best = (v, z)
    return best


for nm, cc in (('su16 1.03', c0), ('LR 1.03, aO = -0.3 b', c)):
    RD5 = R.V4f(R.XD5, cc)/4
    st = [R.XD5, R.XE, R.XSP, R.XD5 + 0.5*R.E_U, R.XD5 + R.E_U, R.E_U, R.E_UNI]
    sm = sphere_min(cc, st)
    q = sm[1][:72]
    Hm = R.H_of(q)
    sH = np.linalg.svd(Hm, compute_uv=False)
    log(f'{nm}: R(D5) {RD5:.10e}; 80-sphere min {sm[0]:.10e} (H share {q @ q:.6f}, H sv {np.round(sH/sH[0], 4)[:3].tolist()}, '
        f'Phi sv {np.round(np.linalg.svd(R.Phi_of(sm[1][72:]), compute_uv=False), 4).tolist()})')
    OUT[nm] = dict(R_D5=RD5, sphere_min=sm[0])
# the rank-one orbit's lowest portal in the LR example
rs = np.random.default_rng(9)


def kmin(w, cc):
    h = w[:8] + 1j*w[8:]
    xh = R.x_of(H=R.unitT(np.outer(h, h)))
    return float(np.linalg.eigvalsh(R.phi_hess(xh, cc))[0])
ws = [rs.normal(size=16) for _ in range(300)]
vals = sorted(((kmin(w, c), w) for w in ws), key=lambda t: t[0])
best = vals[0][0]
for v0, w0 in vals[:2]:
    r = minimize(lambda w: kmin(w, c), w0, method='Nelder-Mead', options=dict(maxiter=2000, xatol=1e-10, fatol=1e-16))
    best = min(best, float(r.fun))
kuL = R.portal_summary(R.portal_matrix(lambda z: R.V4f(z, c), R.XD5))['k_u']
log(f'LR: lowest portal over rank-one unit-T H {best:.12e} against k_u(D5) {kuL:.12e} (8b x {8*R.B*best:.10f} vs '
    f'{8*R.B*kuL:.10f})')
OUT['LR_lowest_portal'] = dict(min=best, k_u=kuL)
(HERE/'r7_exchange_class.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
