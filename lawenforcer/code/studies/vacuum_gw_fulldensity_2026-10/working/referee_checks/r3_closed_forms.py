"""Referee r3: the closed forms, the saddle condition and the coexistence question, symbolically (sympy) and on random
planes; the SU(2)_R direction at D5 (the portal along the SU(2)_R orbit, from the matrix potential); the bottom-doublet
ratio; the bidoublet quartic a rescue would need.
"""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rcommon as R  # noqa: E402  (puts scripts/_deps first; sympy lives there)
import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402
OUT = {}


def log(s):
    print(s, flush=True)


# ---------------------------------------------------------------- 1. symbolic closed forms
kap, b, rho, P, Rr = sp.symbols('kappa b rho P R', positive=True)
Q, k, d = sp.symbols('Q k d', positive=True)
g2 = 1/(8*b)                                                    # b g^2 = 1/8
Qv = (1 - sp.Rational(7, 8)*kap)/b
mods = {'FD': ((4 - kap)/(8*b), g2/16*(4 - kap), kap/(8*b)), 'Honly': (1/(2*b), g2/4, sp.Integer(0))}
for m, (ku, du, kd) in mods.items():
    ratio = sp.simplify(ku**2/(16*Qv*du))
    rb = sp.simplify(kd**2/(16*Qv*du))
    need = sp.simplify(ku**2/(16*Qv)/du)
    log(f'1. {m}: k_u^2/(16 Q d_u) = {sp.factor(ratio)}; k_d^2/(16 Q d) = {sp.factor(rb)}; '
        f'(k_u^2/16Q)/d_spec = {sp.factor(need)}; d ratio/d kappa = {sp.factor(sp.diff(ratio, kap))}')
    OUT[m] = dict(ratio=str(sp.factor(ratio)), bottom=str(sp.factor(rb)), need=str(sp.factor(need)))
roots = sp.solve(sp.Eq(kap**2, (8 - 7*kap)*(4 - kap)), kap)
log(f'   bottom-doublet ratio = 1 at kappa = {roots} = {[float(r_) for r_ in roots]}')
OUT['bottom_root'] = [float(r_) for r_ in roots]

# ---------------------------------------------------------------- 2. the tuned plane: valley, stationary points, coexistence
mH2 = -2*Q*rho**2
mu2 = -k*rho**2
V = mH2*Rr + mu2/2*P + Q*Rr**2 + k/2*Rr*P + d*P**2
Rst = sp.solve(sp.diff(V, Rr), Rr)[0]
valley = sp.simplify(sp.expand(V.subs(Rr, Rst)))
log(f'2. valley (R minimised at fixed P): V = {sp.collect(sp.expand(valley), P)}  [R = {sp.simplify(Rst)}]')
sol = sp.solve([sp.diff(V, Rr), sp.diff(V, P)], [Rr, P], dict=True)
log(f'   interior stationary points of the tuned plane: {sol}')
dVdR_doublet = sp.simplify(sp.diff(V, Rr).subs({Rr: 0, P: -mu2/(4*d)}))
log(f'   dV/dR at the doublet point = {sp.factor(dVdR_doublet)}  (= 2 Q rho^2 (k^2/(16 Q d) - 1))')
OUT['valley'] = str(valley)

# untuned planes: can D5 and the doublet point both be local minima (k > 0)?
rng = np.random.default_rng(31)
n_co, n_co_small, n_tot = 0, 0, 0
for _ in range(200000):
    Qn, kn, dn = rng.uniform(0.05, 1.0), rng.uniform(0.0, 2.0), rng.uniform(0.02, 0.5)
    a_, c_ = rng.uniform(0.01, 1.0), rng.uniform(0.01, 1.0)              # mH2 = -a, mu2 = -c
    RD, Pd = a_/(2*Qn), c_/(4*dn)
    d5_min = (-c_/2 + kn*RD/2) >= 0
    dbl_min = (-a_ + kn*Pd/2) >= 0
    n_tot += 1
    if d5_min and dbl_min:
        n_co += 1
        if kn*kn < 16*Qn*dn:
            n_co_small += 1
log(f'   untuned random planes (k > 0): both boundary points local minima in {n_co}/{n_tot}; of those with '
    f'k^2 < 16 Q d: {n_co_small}  (coexistence needs k^2 > 16 Q d; it never occurs once tuned, see above)')
OUT['coexistence_untuned'] = dict(n=n_tot, both=n_co, both_with_k2_lt_16Qd=n_co_small)

# ---------------------------------------------------------------- 3. the SU(2)_R direction at D5
iu = [i - 72 for i in R.PHI_U]
log('3. portal of phi_u along D5\'s SU(2)_R orbit, H = v v^T, v = cos(th) e_(lep,up) + sin(th) e_(lep,dn) (unit T)')
su2 = []
for model in ('FD', 'Honly'):
    for kp in (1.00, 1.07, 1.10):
        Vf = lambda z, k_=kp, m_=model: R.V4(z, k_, m_)  # noqa: E731
        vals = []
        for th in np.linspace(0, np.pi/2, 7):
            v = np.cos(th)*R.e8(6) + np.sin(th)*R.e8(7)
            xH = np.concatenate([R.q_of_H(np.outer(v, v)), np.zeros(8)])
            K = R.portal_matrix(Vf, xH)
            Ku = K[np.ix_(iu, iu)]
            vals.append((float(th), float(Vf(xH)), float(np.mean(np.linalg.eigvalsh(Ku))),
                         float(np.ptp(np.linalg.eigvalsh(Ku)))))
        ku0, kr = vals[0][2], vals[-1][2]
        dev = max(abs(kv - (ku0*np.cos(t_)**2 + kr*np.sin(t_)**2)) for t_, _, kv, _ in vals)
        qdev = max(abs(qv - vals[0][1]) for _, qv, _, _ in vals)/abs(vals[0][1])
        su2.append(dict(model=model, kappa=kp, k_u=ku0, k_rot=kr, interp_dev=dev, Q_dev=qdev,
                        max_spread=max(s_ for *_, s_ in vals)))
        log(f'   {model} kappa {kp}: k(0) = {ku0:.6f}, k(pi/2) = {kr:+.6f}; k(th) - [k(0) cos^2 + k(pi/2) sin^2] max '
            f'{dev:.1e}; Q along the orbit constant to {qdev:.1e}; eigenvalue spread on phi_u <= '
            f'{max(s_ for *_, s_ in vals):.1e}')
OUT['su2R'] = su2
th, ph, kU, kR, Qs, dd, r2 = sp.symbols('theta phi k_u k_r Q d rho2', positive=True)
Vth = -Qs*r2**2 + sp.Rational(1, 2)*(-kU*r2 + (kU*sp.cos(th)**2 + kR*sp.sin(th)**2)*r2)*ph**2 + dd*ph**4
log(f'   tuned, at D5\'s radius, along (theta, phi): V + Q rho^4 = {sp.simplify(Vth + Qs*r2**2)}')
mixrot = sp.symbols('V_mix_minus_V_D5')
# the rotated plane's interior point (k = k_r) with the tuned masses, its value against D5's
Rr2, P2 = sp.symbols('R2 P2')
Vr = -2*Qs*r2*Rr2 - kU*r2/2*P2 + Qs*Rr2**2 + kR/2*Rr2*P2 + dd*P2**2
s2 = sp.solve([sp.diff(Vr, Rr2), sp.diff(Vr, P2)], [Rr2, P2], dict=True)[0]
diff = sp.factor(sp.simplify(Vr.subs(s2) + Qs*r2**2))
log(f'   rotated plane interior point: R = {sp.factor(s2[Rr2])}, P = {sp.factor(s2[P2])}; V - V_D5 = {diff}')
OUT['rotated_interior'] = dict(R=str(sp.factor(s2[Rr2])), P=str(sp.factor(s2[P2])), dV=str(diff))

# ---------------------------------------------------------------- 4. numbers across the window
log('4. kappa | FD ratio, H ratio | FD bottom ratio | d needed / d_spec (FD, H) | extra d (FD, H) | rotated mixed '
    'below D5 with d = 2 d_needed (FD), in units of Q rho^4')
grid = [1.00, 1.01, 1.02, 1.03, 1.04, 1.05, 1.06, 1.07, 1.08, 1.085, 1.09, 1.10, 1.11, 1.12, 1.13, 1.14, 1.1425]
tab = []
for kp in grid:
    Qn = (1 - 7*kp/8)/R.B
    kuF, kdF, dF = (4 - kp)/(8*R.B), kp/(8*R.B), R.GSQ/16*(4 - kp)
    kuH, dH = 1/(2*R.B), R.GSQ/4
    rF, rH = kuF**2/(16*Qn*dF), kuH**2/(16*Qn*dH)
    bF = kdF**2/(16*Qn*dF)
    dnF, dnH = kuF**2/(16*Qn), kuH**2/(16*Qn)
    d2 = 2*dnF
    below = (kuF - kdF)**2/(16*Qn*d2 - kdF**2)          # (V_D5 - V_mix)/(Q rho^4) with d = 2 d_needed
    tab.append(dict(kappa=kp, ratio_FD=rF, ratio_H=rH, bottom_FD=bF, need_FD=dnF, need_H=dnH, extra_FD=dnF - dF,
                    extra_H=dnH - dH, rot_below_FD=below))
    log(f'   {kp:.4f} | {rF:9.4f} {rH:9.4f} | {bF:.4f} | {dnF/dF:9.4f} {dnH/dH:9.4f} | {dnF - dF:.4f} {dnH - dH:.4f} | '
        f'{below:.4f}')
OUT['window'] = tab
(HERE/'r3_closed_forms.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
