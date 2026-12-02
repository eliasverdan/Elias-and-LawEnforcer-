"""Referee r6: my own 80-field tree multi-start (own potential, own starts, scipy L-BFGS-B per start).

Cases (tree level, mu0; tuned masses mH2 = -2 Q rho*^2 on H and mphi2 = -k_u rho*^2 on all 8 phi, unless stated):
  S_k     the su(16) model at kappa = 1.01, 1.03, 1.06 (task 4);
  RESC_f  kappa = 1.03 plus a declared delta |p|^4 = delta (Tr Phi^dag Phi)^2 with delta = f * (-d_eff), f = 1.05, 1.5
          (task 5c: is D5 then the global minimum?);
  LIGHT_e kappa = 1.03 with mphi2 = -k_u rho*^2 + e k_u rho*^2, e = +1e-3 and -1e-3 (task 5d);
  SCALE   the family point (alpha, beta) = 3 x the kappa = 1.03 slice point, masses scaled by 3 (the family is the slice
          up to scale);
  LR      kappa = 1.03 plus -0.3 b x 2 Tr(P_LR P_LR^dag) (claim (b) beyond the uniform class), tuned with its own k_u.
For each: the global minimum, its depth against D5 and the doublet-only vacuum, its class (H share, H rank and R
marginal, Phi singular values), the number of starts that reach it, the unbroken algebra and Q_EM after alignment, and
the full Hessian at D5 (negative and zero modes).
Usage: python r6_multistart.py > r6_multistart_run<k>_output.txt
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
from scipy.linalg import expm  # noqa: E402
T0 = time.time()
OUT = {}
RHO = R.RHO
B = R.B


def log(s):
    print(f'{s} [{time.time() - T0:.0f} s]', flush=True)


def scalars(c):
    Q = R.V4f(R.XD5, c)
    ps = R.portal_summary(R.portal_matrix(lambda z: R.V4f(z, c), R.XD5))
    d1 = R.V4f(R.E_U, c)
    dU = R.V4f(R.E_UNI, c)
    return Q, ps['k_u'], ps['k_d'], d1, dU


def make_starts(seed):
    rs = np.random.default_rng(seed)
    s0 = np.sqrt(2)*RHO
    st = []
    for i in range(40):                                    # Gaussian 80-vectors, radii log-uniform in [0.2, 5] s0
        z = rs.normal(size=80)
        st.append((f'g{i}', np.exp(rs.uniform(np.log(0.2), np.log(5)))*s0*z/np.linalg.norm(z)))
    for i in range(25):                                    # random rank-one H plus a random phi part
        h = rs.normal(size=8) + 1j*rs.normal(size=8)
        x = R.x_of(H=R.unitT(np.outer(h, h)))
        w = rs.normal(size=8)
        sh = rs.uniform(0, 0.9)
        x = np.concatenate([np.sqrt(1 - sh)*x[:72]/np.linalg.norm(x[:72]), np.sqrt(sh)*w/np.linalg.norm(w)])
        st.append((f'r1H_phi{i}', rs.uniform(0.5, 2)*s0*x))
    for i in range(10):                                    # random rank-2 to rank-4 H plus phi
        A = rs.normal(size=(8, 3)) + 1j*rs.normal(size=(8, 3))
        Hm = A @ A.T
        x = R.x_of(H=R.unitT(Hm))
        x[72:] = rs.normal(size=8)*rs.uniform(0, 0.5)
        st.append((f'rkH_phi{i}', rs.uniform(0.5, 2)*s0*x/np.linalg.norm(x)))
    for i in range(12):                                    # pure phi: random, up, down, unitary-like
        w = np.zeros(80)
        if i < 4:
            w[72:] = rs.normal(size=8)
        elif i < 8:
            w[R.PHI_U if i < 6 else R.PHI_D] = rs.normal(size=4)
        else:
            w[72:] = (R.E_UNI[72:] + 0.2*rs.normal(size=8))
        st.append((f'phi{i}', rs.uniform(0.3, 3)*s0*w/np.linalg.norm(w)))
    for nm, base in (('D5', R.XD5), ('D5R', R.XD5R), ('E', R.XE), ('C4', R.XC4), ('spread', R.XSP)):
        for f in (0.7, 1.0, 1.4):
            st.append((f'{nm}_x{f}', f*RHO*base))
        z = rs.normal(size=80)
        z[:72] = 0
        st.append((f'{nm}+phi', RHO*base + 0.5*RHO*z/np.linalg.norm(z)))
    for X in R.R_GEN + [0, 3, 12]:                         # D5 rotated by SU(2)_R and some SU(4) generators
        st.append((f'D5_rot{X}', expm(1.1*R.THETA[X]) @ (RHO*R.XD5)))
    for r in (10, 30, 80):                                 # far starts
        for i in range(3):
            z = rs.normal(size=80)
            st.append((f'far{r}_{i}', r*RHO*z/np.linalg.norm(z)))
        z = 0.7*R.XD5/np.sqrt(2)
        z[R.PHI_U[0]] = 0.7
        st.append((f'far{r}_D5up', r*RHO*z/np.linalg.norm(z)))
    return st


def classify(x):
    q, p = x[:72], x[72:]
    n2 = float(x @ x)
    Hm = R.H_of(q)
    sH = np.linalg.svd(Hm, compute_uv=False)
    Gm = Hm @ Hm.conj().T
    GR = sum(Gm[2*c:2*c+2, 2*c:2*c+2] for c in range(4))
    GC = np.array([[np.trace(Gm[2*a_:2*a_+2, 2*b_:2*b_+2]) for b_ in range(4)] for a_ in range(4)])
    out = dict(norm=float(np.sqrt(n2)), H_share=float(q @ q)/n2, H_sv=(sH/max(sH[0], 1e-300)).tolist()[:3],
               R_marg=np.linalg.eigvalsh(GR).tolist() if q @ q > 0 else None,
               colour_marg=np.round(np.sort(np.real(np.linalg.eigvalsh(GC)))[::-1], 6).tolist() if q @ q > 0 else None,
               Phi_sv=np.linalg.svd(R.Phi_of(p), compute_uv=False).tolist())
    return out


def qem_aligned(x):
    def mis(w):
        Rm = expm(sum(w[i]*R.THETA[X] for i, X in enumerate(R.L_GEN + R.R_GEN)))
        return float(np.linalg.norm(R.Q_EM @ (Rm @ x)))**2
    rs = np.random.default_rng(3)
    best = min((minimize(mis, rs.normal(size=6), method='BFGS', options=dict(gtol=1e-16)) for _ in range(6)),
               key=lambda r: r.fun)
    return float(np.sqrt(best.fun))/float(np.linalg.norm(x))


def run_case(name, c, mH2, mphi2, refs, seed=11):
    scale = max(abs(v) for v in refs.values())
    starts = make_starts(seed)
    if 'doublet_P' in refs:
        Pd = refs['doublet_P']
        for i, v in enumerate((R.E_U, R.E_D, R.E_UNI)):
            starts.append((f'dbl{i}', np.sqrt(Pd)*v))

    def f(x):
        V, G = R.tree_point(x, c, mH2, mphi2)
        return V/scale, G/scale
    res = []
    for nm, x0 in starts:
        r = minimize(f, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=6000, ftol=1e-16, gtol=1e-13, maxls=60))
        res.append((float(r.fun*scale), nm, r.x))
    res.sort(key=lambda t: t[0])
    Vb, nb, xb = res[0]
    nreach = sum(1 for t in res if abs(t[0] - Vb) <= 1e-9*scale)
    cls = classify(xb)
    xc = xb.copy()                                       # run 2: drop residues below 1e-10 of |x|^2 before the
    if cls['H_share'] < 1e-10:                           # gauge-algebra test (run 1 counted them as breaking)
        xc[:72] = 0.0
    if 1 - cls['H_share'] < 1e-10:
        xc[72:] = 0.0
    ub = R.unbroken(xc)
    qa = qem_aligned(xc)
    log(f'{name}: {len(starts)} starts; global V {Vb:.10e} from {nb} ({nreach} starts within 1e-9 of it); refs '
        + ', '.join(f'{k_} {v_:.10e}' for k_, v_ in refs.items() if k_ != 'doublet_P'))
    log(f'   class: |x| {cls["norm"]:.6f} ({cls["norm"]/(np.sqrt(2)*RHO):.4f} sqrt2 rho*), H share {cls["H_share"]:.2e}, '
        f'H sv {np.round(cls["H_sv"], 4).tolist()}, R marginal {cls["R_marg"] and np.round(cls["R_marg"], 6).tolist()}, '
        f'Phi sv {np.round(cls["Phi_sv"], 8).tolist()}; unbroken dim {ub["dim"]} {ub["per_factor"]}; |Q_EM x|/|x| after '
        f'SU(2)_L x SU(2)_R alignment {qa:.1e}')
    lows = [t[0] for t in res[:8]]
    log(f'   eight lowest: {[float("%.8e" % v) for v in lows]}')
    return dict(name=name, n=len(starts), V=Vb, start=nb, n_reach=nreach, cls=cls, unbroken=ub['dim'],
                unbroken_per=ub['per_factor'], qem_aligned=qa, lowest=lows, x=xb.tolist())


def hess_at_D5(c, mH2, mphi2):
    x0 = RHO*R.XD5
    Hs = R.hessian(x0, c, mH2, mphi2)
    ev = np.linalg.eigvalsh(Hs)
    tol = 1e-9*np.max(np.abs(ev))
    return int(np.sum(ev < -tol)), int(np.sum(np.abs(ev) <= tol)), float(ev[0])


# ---------------------------------------------------------------- the su(16) cases
for kap in (1.01, 1.03, 1.06):
    c = R.su16_coeffs(kap)
    Q, ku, kd, d1, dU = scalars(c)
    mH2, mphi2 = -2*Q*RHO**2, -ku*RHO**2
    refs = dict(D5=-Q*RHO**4, doublet=-mphi2**2/(16*d1), doublet_P=-mphi2/(4*d1))
    OUT[f'S_{kap}'] = run_case(f'S kappa {kap}', c, mH2, mphi2, refs)
    OUT[f'S_{kap}']['hess_D5'] = hess_at_D5(c, mH2, mphi2)
    log(f'   Hessian at D5 (negative, zero, lowest): {OUT[f"S_{kap}"]["hess_D5"]}')

# ---------------------------------------------------------------- the rescue test
kap = 1.03
c0 = R.su16_coeffs(kap)
Q, ku, kd, d1, dU = scalars(c0)
d_eff = d1 - ku**2/(16*Q)
for fct in (1.05, 1.5):
    dl = fct*(-d_eff)
    c = dict(c0, dl=dl)
    mH2, mphi2 = -2*Q*RHO**2, -ku*RHO**2
    refs = dict(D5=-Q*RHO**4, doublet=-mphi2**2/(16*(d1 + dl)), doublet_P=-mphi2/(4*(d1 + dl)))
    nm = f'RESC_{fct}'
    OUT[nm] = run_case(f'rescue kappa 1.03, delta = {fct} x (-d_eff) = {dl:.6e}', c, mH2, mphi2, refs)
    OUT[nm]['hess_D5'] = hess_at_D5(c, mH2, mphi2)
    OUT[nm]['delta'] = dl
    log(f'   plane ratio k_u^2/(16 Q (d + delta)) = {ku**2/(16*Q*(d1 + dl)):.6f}; Hessian at D5 {OUT[nm]["hess_D5"]}; '
        f'global - V(D5) = {OUT[nm]["V"] - refs["D5"]:+.3e}')

# ---------------------------------------------------------------- light rather than massless
for e_ in (1e-3, -1e-3):
    c = c0
    mH2, mphi2 = -2*Q*RHO**2, -ku*RHO**2 + e_*ku*RHO**2
    refs = dict(D5=-Q*RHO**4, doublet=-mphi2**2/(16*d1), doublet_P=-mphi2/(4*d1))
    nm = f'LIGHT_{e_:+g}'
    OUT[nm] = run_case(f'light kappa 1.03, mphi2 = -k_u rho*^2 (1 {e_:+g})', c, mH2, mphi2, refs)
    OUT[nm]['hess_D5'] = hess_at_D5(c, mH2, mphi2)
    # a start at D5 plus a small up-type phi: where does it go?
    x0 = RHO*R.XD5 + 1e-3*RHO*R.E_U
    scale = abs(refs['doublet'])

    def f(x, c=c, mH2=mH2, mphi2=mphi2, scale=scale):
        V, G = R.tree_point(x, c, mH2, mphi2)
        return V/scale, G/scale
    r = minimize(f, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=6000, ftol=1e-16, gtol=1e-13))
    cl = classify(r.x)
    OUT[nm]['from_D5_plus_small_phi'] = dict(V=float(r.fun*scale), H_share=cl['H_share'], Phi_sv=cl['Phi_sv'])
    log(f'   Hessian at D5 (negative, zero, lowest) {OUT[nm]["hess_D5"]}; L-BFGS-B from D5 + 1e-3 rho* phi_u: V '
        f'{r.fun*scale:.8e}, H share {cl["H_share"]:.3e}, Phi sv {np.round(cl["Phi_sv"], 6).tolist()}')
    # the valley in the 80 fields: x(phi) = rho(phi) XD5 + phi E_U, rho^2 = rho*^2 - k_u phi^2/(4Q); against
    # (eps/2) phi^2 + d_eff phi^4 with eps = e_ k_u rho*^2
    epsv = e_*ku*RHO**2
    vals = []
    for fphi in (0.01, 0.03, 0.058, 0.1, 0.3, 0.6):
        ph_ = fphi*RHO
        r2_ = RHO**2 - ku*ph_**2/(4*Q)
        xv = np.sqrt(r2_)*R.XD5 + ph_*R.E_U
        Vv, _ = R.tree_point(xv, c, mH2, mphi2)
        vals.append((fphi, (Vv - refs['D5'])/abs(refs['D5']), (0.5*epsv*ph_**2 + d_eff*ph_**4)/abs(refs['D5'])))
    OUT[nm]['valley'] = vals
    log('   valley (phi/rho*, [V - V(D5)]/|V(D5)|, formula): ' + '; '.join(f'{a:.3f}: {b_:+.3e} ({c_:+.3e})'
                                                                   for a, b_, c_ in vals))

# ---------------------------------------------------------------- the family is the slice up to scale
c = dict(a2=3*c0['a2'], a11=3*c0['a11'], aO=0.0, dl=0.0)
Qs, kus, kds, d1s, dUs = scalars(c)
mH2, mphi2 = -2*Qs*RHO**2, -kus*RHO**2
refs = dict(D5=-Qs*RHO**4, doublet=-mphi2**2/(16*d1s), doublet_P=-mphi2/(4*d1s))
OUT['SCALE'] = run_case('family point 3 x slice(1.03)', c, mH2, mphi2, refs)
log(f'   ratio {kus**2/(16*Qs*d1s):.9f} against the slice {ku**2/(16*Q*d1):.9f}; global V / slice global V = '
    f'{OUT["SCALE"]["V"]/OUT["S_1.03"]["V"]:.9f}')

# ---------------------------------------------------------------- the LR-block exchange (claim (b))
c = dict(c0, aO=-0.3*B)
QL, kuL, kdL, d1L, dUL = scalars(c)
mH2, mphi2 = -2*QL*RHO**2, -kuL*RHO**2
refs = dict(D5=-QL*RHO**4, doublet=-mphi2**2/(16*d1L), doublet_P=-mphi2/(4*d1L))
log(f'LR: Q {QL:.8e} (su16 {Q:.8e}), 8b k_u {8*B*kuL:.10f}, 8b k_d {8*B*kdL:.10f}, d {d1L:.8e}, unitary {dUL:.8e}; '
    f'plane ratio {kuL**2/(16*QL*d1L):.6f}; d_eff {d1L - kuL**2/(16*QL):+.6e}')
OUT['LR'] = run_case('LR kappa 1.03, aO = -0.3 b', c, mH2, mphi2, refs)
OUT['LR']['hess_D5'] = hess_at_D5(c, mH2, mphi2)
OUT['LR']['scalars'] = dict(Q=QL, k_u=kuL, k_d=kdL, d=d1L, dU=dUL)
log(f'   Hessian at D5 {OUT["LR"]["hess_D5"]}; global - V(D5) = {OUT["LR"]["V"] - refs["D5"]:+.3e}')
mH2, mphi2 = -2*QL*RHO**2, -kuL*RHO**2*(1 + 1e-3)
dL = d1L - kuL**2/(16*QL)
Pv = 1e-3*kuL*RHO**2/(4*dL)
refs = dict(D5=-QL*RHO**4, D5_plus_vev=-QL*RHO**4 - (1e-3*kuL*RHO**2)**2/(16*dL), doublet=-mphi2**2/(16*d1L),
            doublet_P=-mphi2/(4*d1L))
OUT['LR_EW'] = run_case('LR kappa 1.03, aO = -0.3 b, up doublet slightly tachyonic at D5 (eps = -1e-3 k_u rho*^2)', c,
                        mH2, mphi2, refs)
x0 = RHO*R.XD5 + np.sqrt(Pv)*R.E_U
scale = abs(refs['D5'])


def fl(x):
    V, G = R.tree_point(x, c, mH2, mphi2)
    return V/scale, G/scale
r = minimize(fl, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=6000, ftol=1e-16, gtol=1e-14))
cl = classify(r.x)
OUT['LR_EW']['local'] = dict(V=float(r.fun*scale), H_share=cl['H_share'], Phi_sv=cl['Phi_sv'], R_marg=cl['R_marg'])
log(f'   local minimum from D5 + the predicted vev (phi = {np.sqrt(Pv)/RHO:.4f} rho*): V {r.fun*scale:.10e} (predicted '
    f'{refs["D5_plus_vev"]:.10e}), H share {cl["H_share"]:.6f}, Phi sv {np.round(cl["Phi_sv"], 6).tolist()} '
    f'(vev/rho* {cl["Phi_sv"][0]/RHO:.4f}), R marginal {cl["R_marg"]}; global - local = {OUT["LR_EW"]["V"] - r.fun*scale:+.2e}')
for k_ in OUT:
    OUT[k_].pop('x', None)
(HERE/'r6_multistart.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
