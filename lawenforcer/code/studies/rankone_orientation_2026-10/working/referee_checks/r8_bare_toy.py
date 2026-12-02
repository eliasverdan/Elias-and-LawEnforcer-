"""Referee check r8: is the test's 'bare' mode the field-rescaled image of its renormalised mode beyond leading log?
A two-direction toy with the structure of the D5/E comparison: each direction d in {D5, E} is its own radially stationary
ray (no off-orbit mixing), V_d = m2_d q^2/2 + lam_d q^4/24, V_min,d = -3 m2_d^2/(2 lam_d).  One-loop flows (per 16pi^2):
  R  renormalised : beta_lam = cs lam^2 + B_d + 4 gam_d lam,   beta_m2 = cm lam m2 + 2 gam_d m2   (legs and split)
  Bi bare, as the test implements D4: the gam terms dropped, unit scalar propagators kept
  Bc bare, consistent: the exact image of R under q_bare = exp(gam t) q_ren:  lam_B = lam_R/Z^2, m2_B = m2_R/Z with
     Z = exp(2 gam t), i.e. beta_lam = cs lam^2 Z^2 + B/Z^2... written out below from d/dt of the map.
Parameters are taken from the test's own boundary data at Test M's g (canonical units, Q1c/Q1d of ro_q1_structure_run1):
  the U(8)-symmetric scalar box cs lam^2 with lam = 24 V4(unit q) = 48 g^2 and cs fixed by 24 x scal = 24 x 63.635;
  the U(8)-breaking 1PI source B_d = 24 x (vec + scal_phiphi + ferm) at D5 / E;  cm lam = row sum of the boundary
  lambda-contraction (68.727 + 13.745 + 4.582);  16pi^2 gam_D5 = gamma_10, 16pi^2 gam_E = (3 gamma_10 + gamma_6)/4.
This is a test of the bookkeeping, not a model of the PS flow.  Tilt := 4 Q [V_min(E) - V_min(D5)]/|V_min(D5)|, Q = b,
which equals eta in mass units at leading order (V_min = -Q w^4).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
PI16 = 16*np.pi**2
def say(*a): print(*a, flush=True)
g = 0.53513; g2 = g*g; b = 1/(8*g2)
lam0 = 24*2*g2                                   # 24 x V4 at unit q-norm (spectral: 2 g^2)
cs = 24*63.63542017958352/lam0**2                # scalar box at D5 (U(8)-symmetric), as cs lam^2
B = {'D5': 24*(1.0148045421679708 + 0.6560352595833348 - 1.31207051916667),
     'E': 24*(0.46127479189453197 + 0.32801762979166726 - 1.3120705191666693)}
cm = (68.727388056 + 13.745477611 + 4.58182587)/lam0
gam = {'D5': -4.438643811949999, 'E': (3*(-4.438643811949999) - 1.0022744091499995)/4}    # 16pi^2 gamma (run 2 divided by 16pi^2 twice)
m20 = -1.0
def flow(mode, d, t_end, n=4000):
    lam, m2 = lam0, m20; h = t_end/n; t = 0.0
    gm = gam[d]; Bd = B[d]
    def rhs(t, lam, m2):
        if mode == 'R':
            return (cs*lam*lam + Bd + 4*gm*lam)/PI16, (cm*lam*m2 + 2*gm*m2)/PI16
        if mode == 'Bi':
            return (cs*lam*lam + Bd)/PI16, (cm*lam*m2)/PI16
        if mode == 'Bc':
            # lam_R = lam_B Z^2, m2_R = m2_B Z with Z = exp(2 gam t):  d lam_B/dt = (beta_R,1PI(lam_R))/Z^2
            Z = np.exp(2*gm*t/PI16); lr = lam*Z*Z; mr = m2*Z
            return (cs*lr*lr + Bd)/Z**2/PI16, (cm*lr*mr)/Z/PI16
    for k in range(n):
        a = rhs(t, lam, m2); b_ = rhs(t + h/2, lam + h/2*a[0], m2 + h/2*a[1])
        c = rhs(t + h/2, lam + h/2*b_[0], m2 + h/2*b_[1]); d_ = rhs(t + h, lam + h*c[0], m2 + h*c[1])
        lam += h*(a[0] + 2*b_[0] + 2*c[0] + d_[0])/6; m2 += h*(a[1] + 2*b_[1] + 2*c[1] + d_[1])/6; t += h
    return lam, m2
def Vmin(lam, m2): return -3*m2*m2/(2*lam)
say(f'toy parameters: lam0 = {lam0:.4f}, cs = {cs:.4f}, cm = {cm:.4f}, B_D5 = {B["D5"]:+.3f}, B_E = {B["E"]:+.3f}, '
    f'16pi^2 gam = {gam["D5"]:.4f} / {gam["E"]:.4f}')
LLrate = -(B['D5'] - B['E'])/lam0*4*b      # d[(lam_E - lam_D)/lam]/dt x 4Q
say(f'leading-log rate of the tilt: 16pi^2 d tilt/dt = {LLrate:+.4f} (the PS value is -43/16 = {-43/16:+.4f})')
for tt in (-0.4719, -0.9438, -1.8875, -3.0929):
    out = {}
    for mode in ('R', 'Bi', 'Bc'):
        VD = Vmin(*flow(mode, 'D5', tt)); VE = Vmin(*flow(mode, 'E', tt))
        out[mode] = 4*b*(VE - VD)/abs(VD)
    say(f't = {tt:+.4f}: tilt R {out["R"]:+.6f}; bare-consistent {out["Bc"]:+.6f} (R - Bc = {out["R"] - out["Bc"]:+.1e}); '
        f'bare-as-implemented {out["Bi"]:+.6f} (R - Bi = {out["R"] - out["Bi"]:+.5f}, {100*(out["R"] - out["Bi"])/out["R"]:+.1f}% of R); '
        f'LL {LLrate*tt/PI16:+.6f}')
say('Reading: R and the consistent bare flow give identical vacuum energies (field-rescaling invariance; no off-orbit\n'
    'displacement in the toy), so the split and the legs cancel to all orders here; R - Bi is a truncation difference of\n'
    'the implemented bare flow (missing Z factors on the 1PI terms), not a residue of the pair.')
print('DONE')
