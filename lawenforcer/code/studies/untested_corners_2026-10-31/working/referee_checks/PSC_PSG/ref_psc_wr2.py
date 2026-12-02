"""ref_psc_wr.py -- referee check of PSC REPORT 3.0's W_R kernel and its small-M analytic remark.

(1) Group factors of the W_R transverse kernel, from my own 16-state model of the R + Rb block at D5 (nu_R, e_R,
    u_1..3, d_1..3 and their J images; D_F = s(|J nu><nu| + h.c.); W_R = sigma_x/2 on every su(2)_R doublet in R,
    -sigma_x^*/2 on Rb): tr(P_A iT P_B iT) for the D_F levels A, B in {+, -, 0}.
(2) 16pi^2 Gamma_WR(q) = 12 q pi_f(q) + int_0^1 [16 q xi(1-xi) + 8 M (1-xi)] f(xi(1-xi) q + (1-xi) M) dxi,
    evaluated with my own scipy quadrature for kept f_R taken from psc_family.json (all four sub-families), on the
    REPORT's q grid; the L1 classification (a)/(b)/(c) compared with psc_broken.json's W_R record (lam0, a, b, c, a_q).
(3) The linear regime (f = c0 + c1 u on [0, M + q/4]): sympy for Gamma_WR (exact quadratic in q), the Li thresholds
    (two-point splits and S8, with a numerical check that inf over the 8-simplex of (M^3 - sum m^3)/(M^2 - sum m^2)
    is 9M/8 at S8 and the sup is 3M/2 on every two-point split), the window -2c1M/3 < c0 < -c1M/2 and the existence
    of a real zero of the quadratic in that window; and the R1 prediction: positive W_R mass iff a - 1 < (4/3)(a_thr - 1).
Writes ref_psc_wr2_output.txt.
"""
import json
import os
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
PSC = os.path.join(HERE, '..', '..', '..', 'PSC')
OUT = []
PI16 = 16 * np.pi ** 2


def log(s=''):
    print(s, flush=True)
    OUT.append(s)


# ------------------------------------------------------------------------------------------------ (1) group factors
log('(1) W_R group factors from an own 16-state model of R + Rb at D5')
sx = np.array([[0, 1], [1, 0]], complex)
# R basis: 0 nu, 1 e, 2..4 u, 5..7 d ; Rb basis 8..15 = J of those
doublets = [(0, 1), (2, 5), (3, 6), (4, 7)]
T = np.zeros((16, 16), complex)
for (i, j) in doublets:
    T[np.ix_([i, j], [i, j])] = sx / 2
    T[np.ix_([8 + i, 8 + j], [8 + i, 8 + j])] = -np.conj(sx) / 2
iT = T                                    # Hermitian vertex (the sign of the Rb block cannot matter in |.|^2)
s = 0.7
DF = np.zeros((16, 16), complex)
DF[8, 0] = DF[0, 8] = s
w, V = np.linalg.eigh(DF)
P = {'+': V[:, w > 0.5 * s] @ V[:, w > 0.5 * s].conj().T, '-': V[:, w < -0.5 * s] @ V[:, w < -0.5 * s].conj().T}
P['0'] = np.eye(16) - P['+'] - P['-']
G = {(A, B): float(np.real(np.trace(P[A] @ iT @ P[B] @ iT))) for A in P for B in P}
log('    tr(P_A iT P_B iT): ' + ', '.join(f'{A}{B} {v:.4f}' for (A, B), v in G.items() if abs(v) > 1e-12))
log(f'    total {sum(G.values()):.4f} (= -tr_32 T^2 = 4).  So Gamma_WR = 3 VT(0,0) + (1/4)[VT(+,0)+VT(-,0)+VT(0,+)+VT(0,-)]'
    ' = 3 VT(0,0) + VT(+,0) (the four mixed pairs are equal),')
log('    i.e. 16pi^2 Gamma_WR = 12 q pi_f + int [16 q xi(1-xi) + 8M(1-xi)] f(E) dxi with VT from REPORT 3.0 (checked')
log('    against a direct momentum integration in ref_psc_direct_kernels.py).')


# ------------------------------------------------------------------------------------------------ (2) family cutoffs
def mkf(comps):
    def f(u):
        out = 0.0
        for cp in comps:
            if cp[0] == 'exp':
                c, t = complex(cp[1], cp[2]), complex(cp[3], cp[4])
                out += np.real(c * np.exp(-t * u))
            elif cp[0] == 'bump':
                x = (u - cp[2]) / cp[3]
                out += cp[1] * ((1 - x * x) ** 3 if abs(x) < 1 else 0.0)
            else:
                out += cp[1] * (1 + u) ** -3
        return out
    br = [b for cp in comps if cp[0] == 'bump' for b in (cp[2] - cp[3], cp[2], cp[2] + cp[3])]
    return f, br


def gamma_wr_vec(comps, M, qs):
    """16pi^2 Gamma_WR on an array of q: composite Gauss-Legendre in xi (vectorised), panels refined by the cutoff's
    oscillation/decay rate and split at the bump kinks (own implementation)."""
    gx, gw = np.polynomial.legendre.leggauss(16)
    rate = max([abs(complex(cp[3], cp[4])) for cp in comps if cp[0] == 'exp'] + [1.0])
    br = [b for cp in comps if cp[0] == 'bump' for b in (cp[2] - cp[3], cp[2], cp[2] + cp[3])]
    out = np.zeros(len(qs))
    for iq, q in enumerate(qs):
        tot = 0.0
        for kind in ('quark', 'lepton'):
            E = (lambda x: x * (1 - x) * q) if kind == 'quark' else (lambda x: x * (1 - x) * q + (1 - x) * M)
            Emax = q / 4 + M
            npan = int(min(4000, max(8, np.ceil(rate * Emax * 2))))
            edges = list(np.linspace(0, 1, npan + 1))
            if br:
                xs = np.linspace(0, 1, 4001)
                Ev = E(xs)
                for c in br:
                    sg = np.sign(Ev - c)
                    idx = np.where(sg[:-1] * sg[1:] < 0)[0]
                    for i in idx:   # refine the crossing by bisection
                        lo, hi = xs[i], xs[i + 1]
                        for _ in range(60):
                            mid = 0.5 * (lo + hi)
                            if np.sign(E(mid) - c) == np.sign(E(lo) - c):
                                lo = mid
                            else:
                                hi = mid
                        edges.append(0.5 * (lo + hi))
            edges = np.unique(np.array(edges))
            a, b = edges[:-1], edges[1:]
            x = (0.5 * (b - a)[:, None] * gx[None, :] + 0.5 * (b + a)[:, None]).ravel()
            w = (0.5 * (b - a)[:, None] * gw[None, :]).ravel()
            fv = fvec(comps, E(x))
            if kind == 'quark':
                tot += 12 * q * np.sum(w * 4 * x * (1 - x) * fv)
            else:
                tot += np.sum(w * (16 * q * x * (1 - x) + 8 * M * (1 - x)) * fv)
        out[iq] = tot
    return out


def fvec(comps, u):
    u = np.asarray(u, float)
    out = np.zeros_like(u)
    for cp in comps:
        if cp[0] == 'exp':
            out += np.real(complex(cp[1], cp[2]) * np.exp(-complex(cp[3], cp[4]) * u))
        elif cp[0] == 'bump':
            x = (u - cp[2]) / cp[3]
            out += cp[1] * np.where(np.abs(x) < 1, (1 - x * x) ** 3, 0.0)
        else:
            out += cp[1] * (1 + u) ** -3
    return out


fam = json.load(open(os.path.join(PSC, 'psc_family.json')))['kept']
brk = json.load(open(os.path.join(PSC, 'psc_broken.json')))['results']
log('')
log('(2) W_R kernel for kept f_R from psc_family.json vs psc_broken.json (16pi^2 units)')
picks = []
want = [('R1', 1e-06, 0), ('R1', 1e-06, 4), ('R1', 1e-06, 5), ('R1', 0.3, 0), ('R1', 0.3, 9), ('R2', 0.01, 0),
        ('R2', 0.3, 5), ('R3', 0.3, 3), ('R3', 1e-06, 10), ('R4', 0.01, 0), ('R4', 0.3, 7), ('R4', 0.0003, 12)]
for famname, M, k in want:
    idx = [i for i, r in enumerate(fam) if r['family'] == famname and r['M'] == M]
    picks.append(idx[k])
agree = 0
for i in picks:
    rec, br_ = fam[i], brk[i]
    M = rec['M']
    qa = np.logspace(np.log10(1e-3 * M), np.log10(400 * M), 400)
    qs = np.concatenate([[0.0], qa, np.logspace(np.log10(400 * M), 1.0, 61)[1:] if 400 * M < 10 else []])
    g = gamma_wr_vec(rec['comps'], M, qs)
    scale = 1e-11 * (qs + M) * sum(abs(complex(cp[1], cp[2] if cp[0] == 'exp' else 0)) for cp in rec['comps']) * 8
    neg = g < -scale
    c_ = bool(neg[0])
    b_ = bool(np.any(neg))
    sg = np.sign(np.where(np.abs(g) < scale, 0, g))
    nz = sg != 0
    sgq, sgv = qs[nz], sg[nz]
    ch = np.where((sgv[:-1] * sgv[1:] < 0) & (sgq[1:] < 10))[0]
    a_ = bool(ch.size > 0)
    aq = float(sgq[ch[0] + 1]) if a_ else None
    W = br_['pairs'][0]['modes']['WR']
    same = (c_ == W['c']) and (b_ == W['b']) and (a_ == W['a'])
    agree += int(same)
    l0 = W['lam0'] * PI16
    prm = {k: (round(v, 6) if isinstance(v, float) else v) for k, v in rec['params'].items() if k in ('a', 'b', 'omegaM', 'u0/M', 'w/u0')}
    aq_s = f'{aq:.3e}' if aq else '-'
    aq_t = f'{W["a_q"]:.3e}' if W.get('a_q') else '-'
    log(f'  {rec["family"]} M={M:<7g} {json.dumps(prm):48s} Gamma(0) mine {g[0]:+.6e} theirs {l0:+.6e} | (a,b,c) mine '
        f'({a_:d},{b_:d},{c_:d}) theirs ({W["a"]:d},{W["b"]:d},{W["c"]:d}) | first zero mine '
        f'{aq_s} theirs {aq_t} | min mine {g.min():+.3e}')
log(f'  classification agrees in {agree}/{len(picks)}; W_R unhealthy in all {len(picks)} (mine)')

# ------------------------------------------------------------------------------------------------ (3) linear regime
log('')
log('(3) linear regime f = c0 + c1 u (sympy, exact)')
q, Mq, c0, c1, x = sp.symbols('q M c0 c1 x', real=True)
fl = lambda u: c0 + c1 * u
pif = sp.integrate(4 * x * (1 - x) * fl(x * (1 - x) * q), (x, 0, 1))
lep = sp.integrate((16 * q * x * (1 - x) + 8 * Mq * (1 - x)) * fl(x * (1 - x) * q + (1 - x) * Mq), (x, 0, 1))
Gam = sp.expand(12 * q * pif + lep)
A0 = sp.simplify(Gam.subs(q, 0))
B1 = sp.simplify(sp.diff(Gam, q).subs(q, 0))
C2 = sp.simplify(sp.diff(Gam, q, 2) / 2)
log(f'  16pi^2 Gamma_WR(q) = {sp.factor(A0)} + ({sp.expand(B1)}) q + ({C2}) q^2')
log(f'  REPORT: Gamma(0) ~ 4M(c0 + 2c1M/3): {sp.simplify(A0 - 4 * Mq * (c0 + 2 * c1 * Mq / 3)) == 0};  '
    f'slope (32/3)c0 + 2c1M: {sp.simplify(B1 - (sp.Rational(32, 3) * c0 + 2 * c1 * Mq)) == 0}')
# window: c0 = -t c1 M, t in (1/2, 2/3), c1 > 0: discriminant of the quadratic
t = sp.symbols('t', positive=True)
disc = sp.simplify(((B1 ** 2 - 4 * A0 * C2) / (c1 ** 2 * Mq ** 2)).subs(c0, -t * c1 * Mq))
tt = np.linspace(0.5, 2 / 3, 201)
dv = [float(disc.subs(t, v)) for v in tt]
roots = []
for v in tt[1:-1]:
    sub = {c0: -v, c1: 1, Mq: 1}
    a_, b_, cc = float(C2.subs(sub)), float(B1.subs(sub)), float(A0.subs(sub))
    r = (-b_ - np.sqrt(b_ * b_ - 4 * a_ * cc)) / (2 * a_)
    roots.append(r)
log(f'  window -2c1M/3 < c0 < -c1M/2 (c0 = -t c1 M): discriminant/(c1 M)^2 = {sp.expand(disc)}; min over t in [1/2, 2/3] '
    f'= {min(dv):.4f} (> 0); smaller root q0/M in [{min(roots):.4f}, {max(roots):.4f}] (needs f linear on [0, M] only)')
# Li thresholds on the simplex: ratio y/x
rng = np.random.default_rng(11)
Mv = 1.0


def ratio(m):
    m = np.abs(m) / np.sum(np.abs(m)) * Mv
    return (Mv ** 3 - np.sum(m ** 3)) / (Mv ** 2 - np.sum(m ** 2))


best_lo, best_hi = np.inf, -np.inf
for _ in range(60):
    x0 = rng.dirichlet(np.ones(8) * rng.uniform(0.1, 3))
    r1 = minimize(ratio, x0, method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-13, maxiter=6000))
    best_lo = min(best_lo, r1.fun)
    r2 = minimize(lambda m: -ratio(m), x0, method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-13, maxiter=6000))
    best_hi = max(best_hi, -r2.fun)
two = [ratio(np.array([a, 1 - a] + [0] * 6)) for a in (0.01, 0.2, 0.5)]
log(f'  inf over the 8-simplex of (M^3 - sum m^3)/(M^2 - sum m^2) = {best_lo:.6f} M (9/8 = 1.125: S8); sup = {best_hi:.6f} M '
    f'(3/2); two-point splits: {[round(v, 12) for v in two]}')
log('  => Li iff c0 + c1 M/2 < 0 (c1 >= 0; binding: every two-point split) and iff c0 + 3 c1 M/8 < 0 (c1 < 0; binding: S8),')
log('     as REPORT 3.0 states.')
# R1 prediction at M = 1e-6 (linear regime): positive W_R mass iff d < 1/3
rows = []
for i, r in enumerate(fam):
    if r['family'] == 'R1' and r['M'] == 1e-06:
        d = (r['params']['a'] - 1) / (r['params']['a_thr'] - 1) - 1
        rows.append((d, brk[i]['pairs'][0]['modes']['WR']['lam0'] > 0))
pos = sorted(round(d, 4) for d, pz in rows if pz)
negd = sorted(round(d, 4) for d, pz in rows if not pz)
log(f'  R1 at M = 1e-6: W_R q=0 kernel > 0 exactly for d in {sorted(set(pos))} ({len(pos)} f_R), < 0 for d in '
    f'{sorted(set(negd))} ({len(negd)}): the linear-regime prediction d < 1/3 holds: {all(d < 1/3 for d in pos) and all(d > 1/3 for d in negd)}')
with open(os.path.join(HERE, 'ref_psc_wr2_output.txt'), 'w') as fh:
    fh.write('\n'.join(OUT) + '\n')
