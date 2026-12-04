"""Referee A, check 2: two-block O(n1) x O(n2) models with constant sources, flat start, one loop.
Sections:
 A  the singular structure at the blow-up (measured exponents against (n1+2)/(n1+8) and 2 kappa - 1);
 B  the large-n (matrix Riccati) variant: the arc is exact and real;
 C  finite n: the arcs (conjugacy, chi), path independence between radii, and the dependence of the restarted real
    flow on lam_x; comparison with the predicted artefact  -sin^2(pi kappa) * D(R);
 D  the rules side by side at a common scale below the pole: arc+restart, X-PV (the continuation carried on, no
    restart), rule B (slow-manifold matching, the lam_x -> infinity limit of a map between real solutions),
    X-block, X-odd, X-even, inverse-linear (the draft's C7).
Usage: python rx2_two_block.py n1 n2
"""
import sys, math
import numpy as np
from scipy.integrate import solve_ivp
import rx_lib as rx

n1 = int(sys.argv[1]) if len(sys.argv) > 1 else 120
n2 = int(sys.argv[2]) if len(sys.argv) > 2 else 8
K16 = rx.K16
np.set_printoptions(precision=6, linewidth=160)

# sources (16 pi^2 units), chosen so that the pole comes after roughly 8-10 e-folds with a portal weight near 0.12
S = np.array([[2.4, 0.16], [0.16, 0.05]])
GAM = [-5.9, -1.35]
kap = (n1 + 2) / (n1 + 8)
print(f'two blocks n = ({n1}, {n2}); sources {S.tolist()}; anomalous dimensions {GAM}')
print(f'predicted exponents: portal kappa = (n1+2)/(n1+8) = {kap:.6f}; driven part of block 2: 2 kappa - 1 = {2 * kap - 1:.6f}; '
      f'sin^2(pi kappa) = {math.sin(math.pi * kap) ** 2:.5f}')


def model(largen=False, scal=1.0, gam=GAM, S=S):
    return rx.BlockModel([n1, n2], S, gam=gam, largen=largen, scal=scal)


# ---------------------------------------------------------------------------------------------- A: exponents
print('\nA. singular structure (finite n, with sources and anomalous dimensions)')
m = model()
ent = rx.entry(m, np.zeros(m.dim), 0.0, 1e7, rtol=1e-13)
tp = ent['t_p']; sol = ent['sol']
print(f'   pole at t_p = {tp:.9f} (e-folds below the flat start: {-tp:.4f})')
taus = np.array([10.0 ** (-k / 2) for k in range(2, 11)])
vals = np.array([sol.sol(tp + tau) for tau in taus])
print('   tau        Lam_11        Lam_12        Lam_22      Lam_12/Lam_11   det/Lam_11^2   local slopes d ln|.|/d ln tau (11, 12, 22)')
for k, tau in enumerate(taus):
    L11, L12, L22 = vals[k]
    sl = ''
    if k > 0:
        d = np.log(np.abs(vals[k] / vals[k - 1])) / math.log(taus[k] / taus[k - 1])
        sl = f'{d[0]:+.4f} {d[1]:+.4f} {d[2]:+.4f}'
    print(f'   {tau:8.1e} {L11:13.5f} {L12:13.6f} {L22:13.7f} {L12 / L11:12.6f} {(L11 * L22 - L12 ** 2) / L11 ** 2:13.3e}   {sl}')
print(f'   [the 1/tau pole is in Lam_11 only; the portal goes as tau^-{kap:.4f}; the weight Lam_12/Lam_11 falls as tau^{1 - kap:.4f}]')

# ---------------------------------------------------------------------------------------------- B: large n
print('\nB. large-n variant (16pi^2 dLam/dt = 2 Lam N Lam + S): a matrix Riccati equation')
mL = model(largen=True)
ref = None
for lx in (3, 10, 30, 100):
    e = rx.entry(mL, np.zeros(mL.dim), 0.0, lx)
    X = rx.cross_arc(mL, e)
    far = rx.far_real(mL, X['c_out'], X['t_out'], e['t_p'] - 3.0)
    v = far.sol(e['t_p'] - 1.0)
    ref = v if ref is None else ref
    Lam, _ = mL.unpack(np.asarray(e['c_in']))
    print(f'   lam_x = {lx:4d}: t_p = {e["t_p"]:.7f}, conj {X["conj_err"]:.1e}, chi = {X["chi"]:.1e}, det Lam/Lam_11^2 at t_in = '
          f'{np.linalg.det(Lam) / Lam[0, 0] ** 2:.2e}; far side at t_p - 1: {v}')

# ---------------------------------------------------------------------------------------------- C: finite n
print('\nC. finite n: arcs, path independence, and the restarted real flow against lam_x')
m = model()
E = {}; XA = {}
LXS = (1, 3, 10, 30, 100, 300)
for lx in LXS:
    E[lx] = rx.entry(m, np.zeros(m.dim), 0.0, lx, rtol=1e-12)
    XA[lx] = rx.cross_arc(m, E[lx])
tp = E[300]['t_p']
print(f'   t_p = {tp:.8f} (from lam_x = 300); estimates at lam_x = 1, 3, 10, 30, 100: '
      + ', '.join(f'{E[l]["t_p"] - tp:+.1e}' for l in LXS[:-1]))
print('   lam_x     R        conj_err   chi        Lam(t_in) (11, 12, 22)                    Re c(t_out)                          Im c(t_out) (upper arc)')
for lx in LXS:
    X = XA[lx]; ci = E[lx]['c_in']
    print(f'   {lx:5d} {E[lx]["R"]:9.6f} {X["conj_err"]:9.1e} {X["chi"]:9.2e}  {np.array2string(np.asarray(ci), precision=5):40s} '
          f'{np.array2string(X["c_out"], precision=5):36s} {np.array2string(X["c_plus"].imag, precision=5)}')
# path independence: carry the upper-arc value of the smaller radius along the real axis (complex) to the larger t_out
print('   path independence (upper arc of radius R_a carried as a complex solution along the real axis to t_out of R_b):')
for la, lb in ((300, 100), (100, 30), (30, 10), (10, 3), (3, 1)):
    fc = rx.far_complex(m, XA[la]['c_plus'], XA[la]['t_out'], XA[lb]['t_out'])
    d = np.max(np.abs(fc.y[:, -1] - XA[lb]['c_plus'])) / np.max(np.abs(XA[lb]['c_plus']))
    print(f'      lam_x {la:4d} -> {lb:4d}: relative difference {d:.1e}')

# restarted real flows compared at common scales below the pole
T_CMP = [tp - 0.5, tp - 1.0, tp - 2.0, tp - 3.0]
print('   restarted real flow (the draft, s.4.4-4.5), values at t_p - 0.5, -1, -2, -3:')
far = {}
for lx in LXS:
    far[lx] = rx.far_real(m, XA[lx]['c_out'], XA[lx]['t_out'], tp - 3.5)
for nm, k in (('Lam_11', 0), ('Lam_12', 1), ('Lam_22', 2)):
    print(f'     {nm}:')
    for lx in LXS:
        ok = [t <= XA[lx]['t_out'] + 1e-12 for t in T_CMP]
        print(f'       lam_x = {lx:4d}: ' + '  '.join((f'{far[lx].sol(t)[k]:+.7f}' if o else '   (above t_out)') for t, o in zip(T_CMP, ok)))
# X-PV: the continuation carried on (complex), real part read at each scale
fpv = rx.far_complex(m, XA[30]['c_plus'], XA[30]['t_out'], tp - 3.5)
fpv2 = rx.far_complex(m, XA[3]['c_plus'], XA[3]['t_out'], tp - 3.5)
print('   X-PV (no restart; Re of the continuation), from the lam_x = 30 arc and from the lam_x = 3 arc:')
for nm, k in (('Lam_11', 0), ('Lam_12', 1), ('Lam_22', 2)):
    print(f'     {nm}: ' + '  '.join(f'{fpv.sol(t)[k].real:+.7f}' for t in T_CMP) + '   |   '
          + '  '.join(f'{fpv2.sol(t)[k].real:+.7f}' for t in T_CMP[1:]))
print('     Im:   ' + '  '.join(np.array2string(fpv.sol(t).imag, precision=5) for t in T_CMP))
# the predicted artefact: Lam_22(restart at R) - Lam_22(X-PV) ~ -sin^2(pi kappa) [D(R) - D(sigma)]
print('   restart artefact in Lam_22 at t_p - 2 against the prediction -sin^2(pi kappa) x [driven part at t_in - at t_p - 2]:')
s2 = math.sin(math.pi * kap) ** 2
c_at = fpv.sol(tp - 2.0).real
Dsig = (n1 / (n1 - 4)) * c_at[1] ** 2 / c_at[0]
for lx in LXS:
    if XA[lx]['t_out'] < tp - 2.0:
        continue
    ci = np.asarray(E[lx]['c_in'])
    D_R = (n1 / (n1 - 4)) * ci[1] ** 2 / abs(ci[0])              # |driven part| of Lam_22 at t_in (leading order)
    obs = far[lx].sol(tp - 2.0)[2] - c_at[2]
    print(f'       lam_x = {lx:4d}: observed {obs:+.6f}; predicted {-s2 * (D_R - Dsig):+.6f}   (D(R) = {D_R:.5f})')

# ---------------------------------------------------------------------------------------------- D: the rules
print('\nD. the rules side by side')


def slow_h(p_target, n1, n2):
    """slow manifold r = h(p) of the homogeneous projective flow (p = Lam_12/Lam_11, r = Lam_22/Lam_11), found by
    integrating towards the pole from upstream: the fast direction decays as exp(-s), the slow one as exp(-eps s)."""
    eps = 6 / (n1 + 8)
    def f(s, u):
        p, r = u
        den = 2 * (n1 + 8) + 2 * n2 * p * p
        return [p * (-12 + 8 * p - 2 * n2 * p * p + (2 * n2 + 4) * r) / den,
                (2 * (n2 + 8) * r * r + 2 * n1 * p * p) / den - r]
    ds = 40.0
    p0 = p_target * math.exp(eps * ds)
    # iterate on the upstream p0 so that p(ds) = p_target (the map is monotone)
    for _ in range(60):
        sol = solve_ivp(f, (0, ds), [p0, n1 * p0 * p0 / (n1 - 4)], method='DOP853', rtol=1e-13, atol=1e-18)
        pe, re = sol.y[:, -1]
        if abs(pe / p_target - 1) < 1e-13:
            break
        p0 *= p_target / pe
    return re


def cross_ruleB(m, ent):
    """rule B: at t_in, Lam_11 -> -Lam_11, Lam_12 -> -Lam_12 (p kept), and the part of Lam_22 on the slow manifold,
    Lam_11 h(p), changes sign while the rest (the free finite part) is kept. t_out = 2 t_p - t_in."""
    L11, L12, L22 = np.asarray(ent['c_in'], float)[:3]
    p = L12 / L11
    h = slow_h(p, n1, n2)
    z0 = L22 - L11 * h
    return dict(t_out=ent['t_p'] - ent['R'], c_out=np.array([-L11, -L12, z0 - L11 * h]), z0=z0, h=h, p=p)


t1, t2, t3 = tp - 0.5, tp - 1.0, tp - 2.0
rows = []
def add(label, c_out, t_out, cplx=None):
    if cplx is not None:
        f = cplx; g = lambda t: f.sol(t).real
    else:
        f = rx.far_real(m, c_out, t_out, tp - 3.5); g = lambda t: f.sol(t)
    fn = rx.first_negative(m, f, min(t_out, tp - 1e-9), tp - 3.5, complex_sol=cplx is not None)
    vals = [g(t) if t <= t_out + 1e-12 else None for t in (t1, t2, t3)]
    rows.append((label, vals, fn))

for lx in (1, 3, 10, 30, 100, 300):
    add(f'arc + restart, lam_x = {lx}', XA[lx]['c_out'], XA[lx]['t_out'])
add('X-PV (no restart)', None, XA[30]['t_out'], cplx=fpv)
EB = {}
for lx in (30, 300, 3000, 30000):
    EB[lx] = rx.entry(m, np.zeros(m.dim), 0.0, lx, rtol=1e-13)
    B = cross_ruleB(m, EB[lx])
    add(f'rule B, lam_x = {lx}', B['c_out'], B['t_out'])
    print(f'   rule B at lam_x = {lx}: p = {B["p"]:.6f}, h(p)/p^2 = {B["h"] / B["p"] ** 2:.6f} (leading n1/(n1-4) = {n1 / (n1 - 4):.6f}), '
          f'free finite part of Lam_22 = {B["z0"]:+.6f}')
for lx in (3, 10, 30):
    Xb = rx.cross_xblock(m, E[lx]); add(f'X-block, lam_x = {lx}', Xb['c_out'], Xb['t_out'])
for lx in (3, 10, 30):
    Xi = rx.cross_invlin(m, E[lx]); add(f'inverse-linear (C7), lam_x = {lx}', Xi['c_out'], Xi['t_out'])
add('X-odd, lam_x = 10', rx.cross_xodd(m, E[10])['c_out'], XA[10]['t_out'])
add('X-even, lam_x = 10', rx.cross_xeven(m, E[10])['c_out'], XA[10]['t_out'])
print(f'   values of (Lam_11, Lam_12, Lam_22) at t_p - 0.5, t_p - 1, t_p - 2; then the first direction to go negative below t_out')
for label, vals, fn in rows:
    s = ' | '.join(('(' + ', '.join(f'{x:+.5f}' for x in v) + ')') if v is not None else '        (above t_out)        ' for v in vals)
    if fn is None:
        f_ = 'none down to t_p - 3.5'
    else:
        f_ = f'blocks {fn[1]} at t_p - {tp - fn[0]:.4f}' + (' (negative at t_out itself)' if fn[2] else '')
    print(f'   {label:32s} {s}   first negative: {f_}')
