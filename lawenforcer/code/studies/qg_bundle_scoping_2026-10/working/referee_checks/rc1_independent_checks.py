"""Referee's independent checks for the QG-bundle scoping note (20 Oct 2026).

Written by the referee; nothing here reuses qg_sanity_checks.py. Run with the system Python (3.11, sympy, numpy):
    python rc1_independent_checks.py > rc1_independent_checks_output.txt

R1  R6 algebra from explicit linearised curvature (spin-2 / spin-0 symbols A, B in n = 4, 5, 6), Theorem D by three
    routes (Theorem D's formula, Avramidi's kappa_0, de Berredo-Peixoto-Shapiro's beta), the omega <-> lambda_eff map.
R2  Spin-0 masses with an induced Planck mass: Jordan-frame conformal-mode derivation, with sqrt(g) R of a conformally
    flat metric computed symbolically; agravity eq. (47) and its limits.
R3  Matter sign: heat-kernel a2 per field against agravity's one-loop RGE matter terms; ratio c(R2)/c(C2) >= 0.
R4  RG drift at f0 = f2; fixed ratios and the sign of omega*; e-folds needed for r to move by ln 2.
R5  Massive residue at m0 = m2 in the rest frame; which directions are the ghosts; m0 != m2.
R6  Protection bound with and without the scalaron (f0) term of agravity eqs. (58)/(61) at f0 = f2.
R7  Einstein-frame argument for route QG-D: single field, an added vacuum-energy sector, gravity's sign in beta_lambda.
R8  Inflation: ABP numbers, pulls, Starobinsky H_* and H_end, 2H^2 against the GW tolerance, T_RH and T_max.
"""
import math
import itertools
import numpy as np
import sympy as sp

MBAR = 2.435e18          # reduced Planck mass, GeV
MU0 = 9.766e14           # GW matching scale mu0 = Lambda, GeV
MR = 4.52e13             # record m_R, GeV


def hdr(t):
    print('\n' + '=' * 112)
    print(t)
    print('=' * 112)


# ------------------------------------------------------------------------------------------------------------------
hdr('R1. R6 algebra from explicit linearised curvature (Euclidean flat background, plane wave, any n)')


def lin_curv(h, k):
    """Linearised Riemann R_{mnrs} = -1/2 (k_n k_r h_ms + k_m k_s h_nr - k_m k_r h_ns - k_n k_s h_mr) (overall sign
    irrelevant for the quadratic forms used here), Ricci R_{ns} = sum_m R_{mnms}, scalar R = tr Ric."""
    n = len(k)
    Riem = np.zeros((n, n, n, n))
    for m, nn, r, s in itertools.product(range(n), repeat=4):
        Riem[m, nn, r, s] = -0.5 * (k[nn] * k[r] * h[m, s] + k[m] * k[s] * h[nn, r]
                                    - k[m] * k[r] * h[nn, s] - k[nn] * k[s] * h[m, r])
    Ric = np.einsum('mnms->ns', Riem)
    R = np.trace(Ric)
    return Riem, Ric, R


def forms(h, k):
    Riem, Ric, R = lin_curv(h, k)
    return dict(Riem2=np.sum(Riem**2), Ric2=np.sum(Ric**2), R2=R**2)


def fierz_pauli(h, k):
    """Second-order Einstein-Hilbert form (momentum space, up to normalisation):
    1/2 k^2 h.h - (k.h).(k.h) + (k.h.k) tr h - 1/2 k^2 (tr h)^2."""
    k2 = k @ k
    kh = k @ h
    return 0.5 * k2 * np.sum(h * h) - kh @ kh + (k @ h @ k) * np.trace(h) - 0.5 * k2 * np.trace(h)**2


rng = np.random.default_rng(20261020)
for n in (4, 5, 6):
    k = np.zeros(n); k[-1] = 1.0                 # k along the last axis, k^2 = 1
    theta = np.eye(n) - np.outer(k, k)
    # spin-2 representative: transverse traceless
    h2 = np.zeros((n, n)); h2[0, 1] = h2[1, 0] = 1.0
    # spin-0 (s) representative: theta
    h0 = theta.copy()
    # pure gauge: k (x) xi + xi (x) k
    xi = rng.normal(size=n)
    hg = np.outer(k, xi) + np.outer(xi, k)
    # Gauss-Bonnet combination on random h, and gauge invariance
    hr = rng.normal(size=(n, n)); hr = hr + hr.T
    kr = rng.normal(size=n)
    f = forms(hr, kr)
    gb = f['Riem2'] - 4 * f['Ric2'] + f['R2']
    fg = forms(hg, k)
    A = {key: forms(h2, k)[key] / np.sum(h2 * h2) for key in ('Ric2', 'R2', 'Riem2')}
    B = {key: forms(h0, k)[key] / np.sum(h0 * h0) for key in ('Ric2', 'R2', 'Riem2')}
    A_FP = fierz_pauli(h2, k) / np.sum(h2 * h2)
    B_FP = fierz_pauli(h0, k) / np.sum(h0 * h0)
    print('n = %d: Gauss-Bonnet quadratic form on random (h, k) = %.1e (0 = total derivative); pure gauge: Ric2 %.1e,'
          ' R2 %.1e, FP %.1e' % (n, gb, fg['Ric2'], fg['R2'], fierz_pauli(hg, k)))
    print('       per |h|^2 k^4: spin-2: Ric2 %.4f, R2 %.4f;  spin-0s: Ric2 %.4f (n/4 = %.4f), R2 %.4f (n-1 = %d)'
          % (A['Ric2'], A['R2'], B['Ric2'], n / 4, B['R2'], n - 1))
    print('       Einstein-Hilbert (Fierz-Pauli) B/A = %.4f (2 - n = %d)' % (B_FP / A_FP, 2 - n))
    a_, b_ = 1.0, -0.5
    BA = (a_ * B['Ric2'] + b_ * B['R2']) / (a_ * A['Ric2'] + b_ * A['R2'])
    print('       Ric2 - R2/2: B/A = %.4f  -> equals Einstein\'s 2 - n in this n: %s' % (BA, abs(BA - (2 - n)) < 1e-9))
    if n == 4:
        # Weyl^2 = Riem2 - 2 Ric2 + R2/3 vanishes on spin 0
        print('       Weyl^2 on spin 0s: %.1e (conformally flat up to gauge)' %
              (B['Riem2'] - 2 * B['Ric2'] + B['R2'] / 3))

# basis identity in n = 4 (symbolic)
Riem2, Ric2, R2, x, y, z = sp.symbols('Riem2 Ric2 R2 x y z')
C2 = Riem2 - 2 * Ric2 + R2 / 3
E = Riem2 - 4 * Ric2 + R2
sol = sp.solve([sp.expand(x * C2 + y * E + z * R2 - (Ric2 - R2 / 2)).coeff(v) for v in (Riem2, Ric2, R2)], [x, y, z])
print('n = 4: Ric2 - R2/2 = %s C2 + %s E + %s R2  => c(R2)/c(C2) = %s' % (sol[x], sol[y], sol[z], sol[z] / sol[x]))

# agravity normalisation: L = R2/(6 f0^2) + (R2/3 - Ric2)/f2^2
f0, f2, r = sp.symbols('f0 f2 r', positive=True)
a_ag = -1 / f2**2
b_ag = sp.Rational(1, 6) / f0**2 + sp.Rational(1, 3) / f2**2
print('agravity at f0 = f2 = f: quadratic Lagrangian = %s x (Ric2 - R2/2)' %
      sp.simplify((a_ag).subs(f0, f2) * f2**2), '/f^2, i.e. -G_mn R^mn / f^2')
# Theorem D three ways
lamD = sp.simplify(-(a_ag + 4 * b_ag) / (4 * b_ag)).subs(f0, sp.sqrt(r) * f2)
omega = f2**2 / (2 * f0**2)
kap0 = 3 * omega / (1 + omega)
lamAv = sp.simplify((-(1 + kap0) / 4).subs(f0, sp.sqrt(r) * f2))
# de Berredo-Peixoto-Shapiro: S = -Int{x Riem2 + y Ric2 + z R2 ...}; lambda = (y + 4 z)/(4 (x - z)); here x = 0 and the
# overall sign of the action does not enter the ratio.
lamBPS = sp.simplify(((a_ag + 4 * b_ag) / (4 * (0 - b_ag))).subs(f0, sp.sqrt(r) * f2))
print('lambda_eff(r): Theorem D %s | Avramidi %s | dBP-S %s' % (sp.simplify(lamD), lamAv, lamBPS))
print('  agree:', sp.simplify(lamD - lamAv) == 0, sp.simplify(lamD - lamBPS) == 0,
      '; R6 (lambda = -1/2) iff r =', sp.solve(sp.Eq(lamD, sp.Rational(-1, 2)), r))
w_ = sp.symbols('omega')
lam_of_omega = sp.simplify(-(1 + 3 * w_ / (1 + w_)) / 4)
print('  lambda_eff as a function of omega = f2^2/(2 f0^2): %s  (bijective; omega = 1/2 <=> lambda = %s)'
      % (lam_of_omega, lam_of_omega.subs(w_, sp.Rational(1, 2))))
print('  range over healthy r in (0, oo): (%s, %s), which is the rho > 0 window (-1, -1/n) at n = 4'
      % (sp.limit(lamD, r, 0), sp.limit(lamD, r, sp.oo)))
print('  B/A for agravity = -2/r (negative for every healthy r):',
      sp.simplify(((a_ag * sp.Rational(4, 4) + b_ag * 3) / (a_ag / 4)).subs(f0, sp.sqrt(r) * f2)))

# ------------------------------------------------------------------------------------------------------------------
hdr('R2. Spin-0 masses with an induced Planck mass (Jordan frame, conformal mode; sqrt(g) R computed here)')
X = sp.symbols('x0:4', real=True)
wf = sp.Function('w')(*X)
g = sp.diag(*[sp.exp(2 * wf)] * 4)          # Euclidean conformally flat metric, n = 4
ginv = g.inv()
Gam = [[[sum(ginv[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
             for d in range(4)) / 2 for c in range(4)] for b in range(4)] for a in range(4)]


def ricci(bb, cc):
    return sp.simplify(sum(sp.diff(Gam[a][bb][cc], X[a]) - sp.diff(Gam[a][bb][a], X[cc])
                           + sum(Gam[a][a][d] * Gam[d][bb][cc] - Gam[a][cc][d] * Gam[d][bb][a] for d in range(4))
                           for a in range(4)))


Rs = sp.simplify(sum(ginv[b, c] * ricci(b, c) for b in range(4) for c in range(4)))
lap = sum(sp.diff(wf, X[i], 2) for i in range(4))
grad2 = sum(sp.diff(wf, X[i])**2 for i in range(4))
print('R(e^{2w} delta) + 6 e^{-2w}(Lap w + |grad w|^2) =', sp.simplify(Rs + 6 * sp.exp(-2 * wf) * (lap + grad2)))
print('so sqrt(g) R = -6 e^{2w}(Box w + (d w)^2); Lorentzian mostly-plus has the same form with Box = eta^mn d_m d_n.')
# Quadratic action (mostly plus), L = (F/2) R + R^2/(6 f0^2) - (1/2)(d s)^2 - V, F = M0^2 + xi s^2, s = v + sigma:
#   (Mbar^2/2)(-6)[(dw)^2 + 2 w Box w] -> 3 Mbar^2 (dw)^2 ;  (2 xi v sigma/2)(-6) Box w -> 6 xi v (d sigma).(d w)
#   (1/(6 f0^2)) (6 Box w)^2 = (6/f0^2)(Box w)^2 ;  -(1/2)(d sigma)^2 - (1/2) mu^2 sigma^2
k2, M0s, xi, v, mu2, m2 = sp.symbols('k2 M0sq xi v mu2 m2', real=True)
Mb2 = M0s + xi * v**2
Mat = sp.Matrix([[3 * Mb2 * k2 + 6 / f0**2 * k2**2, 3 * xi * v * k2],
                 [3 * xi * v * k2, -sp.Rational(1, 2) * (k2 + mu2)]])
det = sp.factor(sp.expand(Mat.det().subs(k2, -m2)))
print('det at k^2 = -m^2 (mostly plus):', det)
poly = sp.Poly(sp.expand(-Mat.det().subs(k2, -m2) / m2 * f0**2 / 6), m2)
c2, c1, c0 = poly.all_coeffs()
print('  m^4 coefficient %s; sum of roots = %s; product = %s' % (sp.simplify(c2), sp.simplify(-c1 / c2),
                                                                     sp.simplify(c0 / c2)))
mchi2 = f0**2 * (Mb2 + 6 * xi**2 * v**2) / 2
print('  sum - (m_chi^2 + mu^2) with m_chi^2 = f0^2 (Mbar^2 + 6 xi^2 v^2)/2:', sp.simplify(-c1 / c2 - (mchi2 + mu2)))
print('  massless dilaton (mu = 0): nonzero root m0^2 =', sp.factor(sp.simplify(-c1 / c2).subs(mu2, 0)))
ind = {M0s: 0}
print('  wholly induced (M0 = 0, Mbar^2 = xi v^2): product - mu^2 m_chi^2/(1 + 6 xi) =',
      sp.simplify((c0 / c2 - mu2 * mchi2 / (1 + 6 * xi)).subs(ind)), ' -> agravity eq. (47) with m_s = mu')
print('  m_chi^2 (induced) / (f0^2 Mbar^2/2) =', sp.simplify((mchi2 / (f0**2 * Mb2 / 2)).subs(ind)))
print('  agravity inflation example xi_S ~ 210: sqrt(1 + 6 xi) = %.1f (the note says "about 37")'
      % math.sqrt(1 + 6 * 210))

# ------------------------------------------------------------------------------------------------------------------
hdr('R3. Matter: heat-kernel a2 per field against agravity eq. (34) matter terms; ratio c(R2)/c(C2)')
# heat kernel (Birrell-Davies / Vassilevich), {C2, E, R2} basis, xi_BD conformal at 1/6:
xb = sp.symbols('xi_BD', real=True)
hk = {'real scalar': (sp.Rational(1, 120), sp.Rational(1, 2) * (xb - sp.Rational(1, 6))**2),
      'Weyl fermion': (sp.Rational(1, 40), 0), 'vector (+ghosts)': (sp.Rational(1, 10), 0)}
# agravity (34): (4pi)^2 d(1/f2^2)/dln mu = +(N_V/5 + N_f/20 + N_s/60) ; (4pi)^2 d(1/f0^2)/dln mu (matter) =
#   -(1/12) sum (1 + 6 xi)^2 with xi_ag = -xi_BD. With c(C2) = -1/(2 f2^2), c(R2) = 1/(6 f0^2) (mostly minus):
ag = {'real scalar': (-sp.Rational(1, 2) * sp.Rational(1, 60), -sp.Rational(1, 6) * sp.Rational(1, 12) * (1 - 6 * xb)**2),
      'Weyl fermion': (-sp.Rational(1, 2) * sp.Rational(1, 20), 0), 'vector (+ghosts)': (-sp.Rational(1, 2) * sp.Rational(1, 5), 0)}
for key in hk:
    cC, cR = hk[key]
    aC, aR = ag[key]
    print('%-17s heat kernel (C2, R2) = (%s, %s); agravity running of (c(C2), c(R2)) = (%s, %s); same direction: %s'
          % (key, cC, sp.factor(cR), aC, sp.factor(aR), sp.simplify(aC / cC + 1) == 0 and sp.simplify(aR + cR) == 0))
print('Every field: c(C2) > 0, c(R2) >= 0, so the counterterm ratio is >= 0; R6 is -1/3. Running up, 1/f2^2 grows and')
print('1/f0^2 shrinks, so -f2^2/(3 f0^2) moves from -1/3 toward 0 (and away from 0 running down).')

# ------------------------------------------------------------------------------------------------------------------
hdr('R4. RG drift at f0 = f2 = f (agravity eq. 34) and the fixed ratios')
pi16 = 16 * math.pi**2
for lab, NV, Nf, Ns, X_ in [('SM conformal', 12, 45, 4, 0), ('SM minimal', 12, 45, 4, 4),
                           ('PS GW sector + dilaton, conformal', 21, 48, 81, 0),
                           ('PS GW sector + dilaton, minimal', 21, 48, 81, 81),
                           ('PS + L-partner of H, conformal', 21, 48, 153, 0),
                           ('PS + L-partner of H, minimal', 21, 48, 153, 153)]:
    K = 5 / 3 + 5 + 5 / 6 + X_ / 12 + 133 / 10 + NV / 5 + Nf / 20 + Ns / 60
    print('%-36s K = %6.2f  d ln r/d ln mu = %.3f f^2; at f = 1.8e-5: %.1e; f = 1e-2: %.1e; e-folds to move r by ln 2'
          ' at f = 1e-2: %.1e' % (lab, K, K / pi16, K / pi16 * 1.8e-5**2, K / pi16 * 1e-4, math.log(2) / (K / pi16 * 1e-4)))
rho = sp.symbols('rho')
Bc = sp.Rational(133, 10)
roots = sp.solve(sp.Rational(5, 3) + (5 + Bc) * rho + sp.Rational(5, 6) * rho**2, rho)
for rt in roots:
    print('pure gravity fixed ratio rho* = f0^2/f2^2 = %.4f -> omega* = f2^2/(2 f0^2) = %+.4f (negative: f0^2 < 0)'
          % (float(rt), float(1 / (2 * rt))))

# ------------------------------------------------------------------------------------------------------------------
hdr('R5. The massive residue at m0 = m2 (rest frame) and at m0 != m2')
basis = []
for i in range(3):
    for j in range(i, 3):
        hb = np.zeros((3, 3)); hb[i, j] = hb[j, i] = 1.0 if i == j else 1 / math.sqrt(2)
        basis.append(hb)
G = np.array([[np.trace(A_ @ B_) - 0.5 * np.trace(A_) * np.trace(B_) for B_ in basis] for A_ in basis])
ev, vecs = np.linalg.eigh(G)
for e_, vv in zip(ev, vecs.T):
    hh = sum(c * b for c, b in zip(vv, basis))
    kind = 'trace (spin 0)' if abs(np.trace(hh)) > 1e-9 else 'traceless (spin 2)'
    print('G_{-1/2} eigenvalue %+.2f on a %s direction -> massive residue -G: %+.2f' % (e_, kind, -e_))
print('So at the massive pole the five ghost (negative) states are G_{-1/2}\'s POSITIVE, traceless directions, and')
print('G_{-1/2}\'s negative (trace) direction propagates with positive norm: the healthy scalaron. The ghost is the overall')
print('sign of the 1/k^2 - 1/(k^2 + m^2) partial fraction, not the indefiniteness of the form.')
print('m0 != m2: Stelle propagator P2[1/k^2 - 1/(k^2+m2^2)] - (1/2)P0[1/k^2 - 1/(k^2+m0^2)]: residues -P2 at m2 (five')
print('negative-norm states for EVERY m2) and +(1/2)P0 at m0. R6 only makes the two massive residues one form.')
rr, m0s_, m2s_ = sp.symbols('r m0 m2', positive=True)
Phi = 1 - sp.Rational(4, 3) * sp.exp(-m2s_ * rr) + sp.Rational(1, 3) * sp.exp(-m0s_ * rr)
Psi = 1 - sp.Rational(2, 3) * sp.exp(-m2s_ * rr) - sp.Rational(1, 3) * sp.exp(-m0s_ * rr)
print('static potentials (Stelle): Phi - Psi at m0 = m2:', sp.simplify((Phi - Psi).subs(m0s_, m2s_)))

# ------------------------------------------------------------------------------------------------------------------
hdr('R6. Protection bound: agravity eq. (58) (fundamental Mbar) and eq. (61) (induced Mbar) at f0 = f2 = f')
tol = 5.0e-4 * MU0**2
print('GW tolerance (positive H mass) %.3e GeV^2' % tol)


def fmax(coef, xiP, ell):
    # delta m^2 = xiP * ell * Mbar^2 f^4 * coef / (16 pi^2) <= tol
    return (tol * pi16 / (xiP * ell * MBAR**2 * coef))**0.25


print('%-8s %-5s %-6s | %-22s | %-22s | %-30s' % ('xi_Phi', 'ell', 'xi_s', 'spin-2 only (note)', 'fundamental EH (58)',
                                                  'induced (61): f_max, M2_max'))
for xiP in (0.01, 0.1, 1.0):
    for ell in (1.0, 10.0):
        f_note = fmax(5.0, xiP, ell)
        f_58 = fmax(5.0 + (1 + 6 * xiP), xiP, ell)
        row = '%-8g %-5g %-6s | f %.2e M2 %.2e | f %.2e M2 %.2e |' % (xiP, ell, '-', f_note, f_note * MBAR / math.sqrt(2),
                                                                     f_58, f_58 * MBAR / math.sqrt(2))
        print(row)
        for xis in (0.1, 1.0, 10.0):
            f_61 = fmax(5.0 + (1 + 6 * xis) * (1 + 6 * xiP), xiP, ell)
            print('%-8s %-5s %-6g | %-22s | %-22s | f %.2e M2 %.2e (x%.2f tighter)'
                  % ('', '', xis, '', '', f_61, f_61 * MBAR / math.sqrt(2), f_note / f_61))
xiP = -1 / 6
print('conformal xi_Phi = -1/6 (agravity sign): f0 term vanishes; delta m^2 = -(1/6) ell Mbar^2 5 f^4/(16 pi^2) < 0,')
print('  i.e. a NEGATIVE mass^2; at f = 0.01, ell = 1: %.2e GeV^2 = %.2f x tolerance in magnitude'
      % (-(1 / 6) * MBAR**2 * 5 * 1e-8 / pi16, (1 / 6) * MBAR**2 * 5 * 1e-8 / pi16 / tol))
m_inf = math.sqrt(24 * math.pi**2 * 2.1e-9) / 55 * MBAR
print('inflationary M2 = %.2e GeV: 20 xi ell M2^4/(16 pi^2 Mbar^2) = %.1e xi ell GeV^2 (%.0e of the tolerance)'
      % (m_inf, 20 * m_inf**4 / (pi16 * MBAR**2), 20 * m_inf**4 / (pi16 * MBAR**2) / tol))
print('portal bound: lambda_Phi_s <= tol xi_s / Mbar^2 = %.2e xi_s' % (tol / MBAR**2))

# ------------------------------------------------------------------------------------------------------------------
hdr('R7. Route QG-D: the Einstein-frame argument')
t = sp.symbols('t')
lam = sp.Function('lam')(t)
xif = sp.Function('xi')(t)
VE = lam / (4 * xif**2)
print('(i) one field induces Mbar: dV_E/dt =', sp.simplify(sp.diff(VE, t)), '; at lam = 0 this is beta/(4 xi^2):')
print('    Minkowski + stationary <=> lam = beta = 0; xi running drops out at lam = 0.')
rho_, C, bet, lm = sp.symbols('rho C beta lam', real=True)
# (ii) add a sector with xi = 0 whose stationary value is a constant C: V_J = lam rho^4/4 + C, F = xi rho^2.
# V_E ~ lam/4 + C rho^-4 ; d/dt with d lam/dt = beta: beta/4 - 4 C rho^-4 = 0 ; Minkowski: lam rho^4/4 + C = 0
s_ = sp.solve([bet / 4 - 4 * C / rho_**4, lm * rho_**4 / 4 + C], [bet, C], dict=True)[0]
print('(ii) plus a xi = 0 sector of constant energy C: beta =', s_[bet], ', C =', s_[C],
      ' -> beta = -4 lam (the flat-space GW/CW minimum) needs C = beta rho^4/16 > 0.')
print('     A classically scale-invariant sector has V = lam chi^4/4 on each ray; its stationary points are chi = 0 (V = 0)')
print('     or beta + 4 lam = 0 with beta > 0 (V = -beta chi^4/16 < 0). So C > 0 is unavailable: the loophole needs a')
print('     second non-minimally coupled field, i.e. route QG-S with xi_PS != 0.')
print('(iii) gravity\'s terms in beta_lambda at lambda = 0 (agravity eqs. 23, 25, 27): (xi^2/2)(5 f2^4 + f0^4 (1+6 xi)^2)')
print('     >= 0, so they cannot cancel the GW slope 2B = 0.0572 > 0.')
for lab, rhos in (('T2 kappa_ref', 0.1538), ('T1 kappa_ref', 0.2949)):
    rho_GeV = rhos * MU0
    xiPS = (MBAR / rho_GeV)**2
    print('xi_PS = (Mbar/rho*)^2 = %.2e (%s); f0 xi < 5 -> M2 < 5 Mbar/(sqrt2 xi) = %.1e GeV'
          % (xiPS, lab, 5 * MBAR / (math.sqrt(2) * xiPS)))

# ------------------------------------------------------------------------------------------------------------------
hdr('R8. Inflation: ABP (2005.10293 eq. 7.3) at m_chi = m_phi; data pulls; Starobinsky H; reheating; T_max')
for N in (50, 55, 60):
    print('N = %d: r = 24/(3 N^2) = %.3e, n_T = -1/N^2 = %.2e, n_s = %.4f; Starobinsky 12/N^2 = %.3e; 3-sigma separation'
          ' needs sigma(r) < %.1e' % (N, 8 / N**2, -1 / N**2, 1 - 2 / N, 12 / N**2, (4 / N**2) / 3))
for lab, ns, sg in (('P-ACT-LB', 0.9743, 0.0034), ('P-ACT', 0.9709, 0.0038), ('CMB-SPA', 0.9679, 0.0033)):
    print('  %-8s pulls N = 50/55/60: %.1f / %.1f / %.1f sigma' % (lab, *[(ns - (1 - 2 / N)) / sg for N in (50, 55, 60)]))
print('ABP window ends: m_chi = m_phi/4 (alpha = 16): N^2 r = %.3f (4/3 = %.3f); m_chi -> oo: N^2 r = 12'
      % (24 / 18, 4 / 3))
# Starobinsky Einstein-frame potential V = (3/4) m^2 Mbar^2 (1 - y)^2, y = exp(-sqrt(2/3) phi/Mbar)
m = m_inf
yend = (math.sqrt(3) / 2) / (1 + math.sqrt(3) / 2)          # eps = 1
pend = -math.sqrt(1.5) * math.log(yend)


def Nefolds(p):
    return 0.75 * (math.exp(math.sqrt(2 / 3) * p) - math.sqrt(2 / 3) * p) - \
        0.75 * (math.exp(math.sqrt(2 / 3) * pend) - math.sqrt(2 / 3) * pend)


lo, hi = pend, 20.0
for _ in range(200):
    mid = 0.5 * (lo + hi)
    if Nefolds(mid) < 55:
        lo = mid
    else:
        hi = mid
pstar = 0.5 * (lo + hi)
H = lambda p: math.sqrt(0.75 * m**2 * (1 - math.exp(-math.sqrt(2 / 3) * p))**2 / 3)
Hs, He = H(pstar), H(pend)
print('m_phi = %.3e GeV; H_* (N = 55) = %.3e GeV; H_end = %.3e GeV' % (m, Hs, He))
print('conformally coupled PS scalars get +2H^2: 2 H_*^2 = %.2e GeV^2 = %.2f x the GW tolerance (5.0e-4 mu0^2)'
      % (2 * Hs**2, 2 * Hs**2 / tol))
print('  (the record\'s criterion, TCS sec. 3.3: PS stays broken during inflation only if H_inf < M_s/2)')
gstar = 106.75
c_tmax = (3 / 8)**0.4 * (40 / math.pi**2)**0.125 * gstar**-0.125
for xiH in (-1 / 6, 0.0, 1.0, 34.0, 120.0):
    Gam = (1 + 6 * xiH)**2 * m**3 / (48 * math.pi * MBAR**2)
    TRH = (90 / (math.pi**2 * gstar))**0.25 * math.sqrt(Gam * MBAR)
    Tmax = c_tmax * (TRH**2 * He * MBAR)**0.25
    print('xi_H = %+7.3f: T_RH = %.2e GeV, T_max = c (T_RH^2 H_end Mbar)^(1/4) = %.2e GeV (c = %.3f); T_max/m_R = %.2f'
          % (xiH, TRH, Tmax, c_tmax, Tmax / MR))
print('xi_H = -1/6 is the conformal (spectral) value in agravity\'s sign: the tree-level scalaron -> Higgs channel closes.')
