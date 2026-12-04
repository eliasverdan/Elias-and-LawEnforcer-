"""Referee A, check 3: does the first flat direction after the pole depend on the crossing rule?
Own model, shaped like content A: blocks (60, 60, 8) = (Delta_R, Delta_L, Phi), parity-symmetric constant sources, a
cubic-anisotropy coupling g in each decuplet block whose axis direction plays the part of D5 (its quartic is
Lam_00 + g, with g driven negative by its own source, as D5's excess gauge source does), anomalous dimensions.
The bidoublet's own source s33 is scanned: it sets the free finite part of the bidoublet's quartic, the quantity on
which 'bidoublet first or D5 first' turns (draft notes s.1).
Rules: arc + restart at lam_x (the draft, s.4.4-4.5), X-PV (the continuation carried on, no restart), X-block, X-odd.
Usage: python rx3_race.py [A|B]     (B: a 248-like four-block model (60, 60, 8, 120) with generic sources)
"""
import sys, math
import numpy as np
import rx_lib as rx

which = sys.argv[1] if len(sys.argv) > 1 else 'A'
S13 = float(sys.argv[2]) if len(sys.argv) > 2 else 0.42
SG = float(sys.argv[3]) if len(sys.argv) > 3 else 3.0
np.set_printoptions(precision=5, linewidth=170)
T_END = 6.0     # e-folds below the pole down to which the race is followed


def build(s33, s13=None, s44=None):
    s13 = S13 if s13 is None else s13
    if which == 'A':
        n = [60, 60, 8]
        S = np.array([[1.5, 0.9, s13], [0.9, 1.5, s13], [s13, s13, s33]])
        gam = [-5.9, -5.9, -1.35]
    else:
        n = [60, 60, 8, 120]
        s14, s34 = 0.9, 0.5
        S = np.array([[1.5, 0.9, s13, s14], [0.9, 1.5, s13, s14], [s13, s13, s33, s34], [s14, s14, s34, 1.1 if s44 is None else s44]])
        gam = [-5.9, -5.9, -1.35, -4.95]
    return rx.BlockModel(n, S, gam=gam, cubic=[0, 1], Sg=[SG, SG])


def lab(idx):
    names = {0: 'DR', 1: 'DL', 2: 'Phi', 3: 'Sig'}
    if idx in ((0,), (1,)):
        return 'D5-like'
    return '+'.join(names[i] for i in idx)


def race(m, sol, t_out, tp, cplx=False):
    fn = rx.first_negative(m, sol, min(t_out, tp - 1e-9), tp - T_END, npts=2500, complex_sol=cplx)
    if fn is None:
        return 'none', None, False
    return lab(fn[1]), tp - fn[0], fn[2]


def d5_zero(m, sol, t_out, tp, cplx=False):
    """first zero of the D5-like quartic Lam_00 + g_0 below t_out (e-folds below the pole), whatever else is negative."""
    ts = np.linspace(min(t_out, tp - 1e-9), tp - T_END, 2500)
    f = lambda t: (sol.sol(t).real if cplx else sol.sol(t))
    def q(t):
        c = f(t); Lam, g = m.unpack(np.asarray(c, float)); return Lam[0, 0] + g[0]
    prev = ts[0]
    if q(prev) <= 0:
        return 0.0
    for t in ts[1:]:
        if q(t) <= 0:
            a, b = prev, t
            for _ in range(60):
                mid = 0.5 * (a + b)
                if q(mid) <= 0: b = mid
                else: a = mid
            return tp - b
        prev = t
    return None


def run(m, verbose=False):
    out = {}
    E = {lx: rx.entry(m, np.zeros(m.dim), 0.0, lx, rtol=1e-12) for lx in (1, 3, 10, 30, 100)}
    tp = E[100]['t_p']
    XA = {lx: rx.cross_arc(m, E[lx]) for lx in E}
    for lx in (1, 3, 10, 30, 100):
        f = rx.far_real(m, XA[lx]['c_out'], XA[lx]['t_out'], tp - T_END - 0.1)
        out[f'arc{lx}'] = race(m, f, XA[lx]['t_out'], tp) + (d5_zero(m, f, XA[lx]['t_out'], tp),)
    fpv = rx.far_complex(m, XA[30]['c_plus'], XA[30]['t_out'], tp - T_END - 0.1)
    out['PV'] = race(m, fpv, XA[30]['t_out'], tp, cplx=True) + (d5_zero(m, fpv, XA[30]['t_out'], tp, cplx=True),)
    for lx in (3, 10, 30):
        Xb = rx.cross_xblock(m, E[lx])
        f = rx.far_real(m, Xb['c_out'], Xb['t_out'], tp - T_END - 0.1)
        out[f'xb{lx}'] = race(m, f, Xb['t_out'], tp) + (d5_zero(m, f, Xb['t_out'], tp),)
    Xo = rx.cross_xodd(m, E[10])
    f = rx.far_real(m, Xo['c_out'], Xo['t_out'], tp - T_END - 0.1)
    out['odd10'] = race(m, f, Xo['t_out'], tp) + (d5_zero(m, f, Xo['t_out'], tp),)
    if verbose:
        Lam, g = m.unpack(np.asarray(E[10]['c_in'], float))
        Xb = rx.cross_xblock(m, E[10])
        print(f'   pole {-tp:.3f} e-folds below the flat start; at lam_x = 10 (R = {E[10]["R"]:.4f}): Lam diag {np.diag(Lam)}, g {g[:2]}')
        print(f'     X-block read-out: weights u = {Xb["u"]}, share {Xb["share"]:.4f}; chi(arc) = {XA[10]["chi"]:.2e}, conj {XA[10]["conj_err"]:.1e}')
        cpv = fpv.sol(tp - 1.0)
        Lp, gp = m.unpack(np.asarray(cpv.real, float))
        print(f'     X-PV at t_p - 1: Lam diag {np.diag(Lp)}, g {gp[:2]}, Lam_02 {Lp[0, 2]:.5f}; |Im c| max {np.abs(cpv.imag).max():.2e}')
        # path independence between radii
        fc = rx.far_complex(m, XA[100]['c_plus'], XA[100]['t_out'], XA[3]['t_out'])
        print(f'     path independence (lam_x = 100 arc carried to t_out of lam_x = 3): {np.max(np.abs(fc.y[:, -1] - XA[3]["c_plus"])) / np.max(np.abs(XA[3]["c_plus"])):.1e}')
    return out, tp, (E, XA, fpv)


KEYS = ['arc1', 'arc3', 'arc10', 'arc30', 'arc100', 'PV', 'xb3', 'xb10', 'xb30', 'odd10']
print(f'MODEL {which}: ' + ('blocks (60, 60, 8)' if which == 'A' else 'blocks (60, 60, 8, 120)') + f'; portal source s13 = {S13}, D5-like source Sg = {SG}')
print('reference point:')
m = build(0.0)
o, tp, aux = run(m, verbose=True)

print('\nscan of the bidoublet source s33 (16 pi^2 units; negative = a Yukawa box larger than the gauge boxes).')
print('entries: first direction to go negative below t_out, and how many e-folds below the pole ("@0" = negative at t_out itself);')
print('         in brackets the first zero of the D5-like quartic.')
hdr = '  s33    | ' + ' | '.join(f'{k:>20s}' for k in KEYS)
print(hdr)
S33 = [0.6, 0.4, 0.3, 0.2, 0.1, 0.05, 0.0, -0.05, -0.1, -0.15, -0.2, -0.3, -0.4, -0.6, -1.0]
table = {}
for s33 in S33:
    m = build(s33)
    o, tp, _ = run(m)
    table[s33] = o
    cells = []
    for k in KEYS:
        l, dt, at0, d5 = o[k]
        c = f'{l}' + ('' if dt is None else (' @0' if at0 else f' {dt:.2f}')) + (f' [{d5:.2f}]' if d5 is not None else ' [-]')
        cells.append(f'{c:>20s}')
    print(f'  {s33:+5.2f}  | ' + ' | '.join(cells))

# thresholds in s33 where the first negative direction changes from Phi-type to D5-like, per rule (bisection)
print('\nthreshold in s33 below which D5-like is the first flat direction, per rule (bisection between scan points):')
def is_d5(s33, key):
    m = build(s33)
    E = rx.entry(m, np.zeros(m.dim), 0.0, 100, rtol=1e-12); tp = E['t_p']
    if key.startswith('arc'):
        lx = int(key[3:]); e = rx.entry(m, np.zeros(m.dim), 0.0, lx, rtol=1e-12); X = rx.cross_arc(m, e)
        f = rx.far_real(m, X['c_out'], X['t_out'], tp - T_END - 0.1); return race(m, f, X['t_out'], tp)[0] == 'D5-like'
    if key == 'PV':
        e = rx.entry(m, np.zeros(m.dim), 0.0, 30, rtol=1e-12); X = rx.cross_arc(m, e)
        f = rx.far_complex(m, X['c_plus'], X['t_out'], tp - T_END - 0.1); return race(m, f, X['t_out'], tp, cplx=True)[0] == 'D5-like'
    if key.startswith('xb'):
        lx = int(key[2:]); e = rx.entry(m, np.zeros(m.dim), 0.0, lx, rtol=1e-12); X = rx.cross_xblock(m, e)
        f = rx.far_real(m, X['c_out'], X['t_out'], tp - T_END - 0.1); return race(m, f, X['t_out'], tp)[0] == 'D5-like'
    raise ValueError(key)

thr = {}
for key in ['arc1', 'arc3', 'arc10', 'arc30', 'arc100', 'PV', 'xb3', 'xb10', 'xb30']:
    flags = [(s, table[s][key][0] == 'D5-like') for s in S33]
    lo = hi = None
    for (sa, fa), (sb, fb) in zip(flags[:-1], flags[1:]):
        if (not fa) and fb:
            hi, lo = sa, sb; break
    if lo is None:
        thr[key] = None
        print(f'   {key:8s}: no change of label on the scan ({"always D5-like" if flags[0][1] else "never D5-like"})')
        continue
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if is_d5(mid, key): lo = mid
        else: hi = mid
    thr[key] = 0.5 * (lo + hi)
    print(f'   {key:8s}: s33* = {thr[key]:+.4f}')
vals = [v for v in thr.values() if v is not None]
if vals:
    print(f'   spread of the thresholds over the rules: {min(vals):+.4f} to {max(vals):+.4f}')
    print('   for s33 inside that interval the label of the first flat direction depends on the rule and on lam_x.')
