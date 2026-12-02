"""Referee check r5: internal consistency of the RG run (Q3) from its run-1 JSON (data only; no flow is rerun), and the
engine's boundary pieces (Q1c JSON) against the referee's closed forms.
 (a) Q1c boundary pieces on the orbit vs closed forms: vec = (3/2) tr M_V^4, scal_phiphi = (1/2) tr M_phi^4,
     legs = 4 V4 [(1-delta) gamma_10 + delta gamma_6] (canonical units, unit q-norm: w^4 = 16 g^4).
 (b) First-step slopes of eta_tree,vac, eta_split, eta_fixed_norm and split/|m10| (polynomial fits through t = 0) against
     the one-step rates: -43/16, -48 g^2 b, +6 - 43/16, -24 g^2 (all per 16pi^2), renormalised and bare.
 (c) Renormalised - bare difference of eta_tree,vac: no linear term (the identity at leading log), its t^2 coefficient.
 (d) Step halving: 4 vs 8 RK4 steps at every common t; RK4 error of the quoted 4-step values.
 (e) CW assembly at mu = e^t Lambda recomputed from the JSON spectra with the referee's own formula; the tachyonic
     down-type doublet of the a = 0 rows: size of its contribution, and two alternative treatments.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, json, pathlib
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
HERE = pathlib.Path(__file__).resolve().parent
import numpy as np

def say(*a): print(*a, flush=True)
PI16 = 16*np.pi**2
g = 0.53513; g2 = g*g; b = 1/(8*g2)

# ---------------- (a) Q1c boundary pieces ----------------
Q1 = json.loads((HERE.parent/'ro_q1_structure_run1.json').read_text(encoding='utf-8'))
prof = Q1['Q1c profiles of 16pi^2 dV/dt (unit q-norm) on the delta grid']
gam = Q1['Q1d 80-field boundary mass-beta matrix (renormalised, bare) and 16pi^2 gamma_(10,6,phi)']['gammas']
w4 = 16*g2**2
dev = 0.0
for ds, row in prof.items():
    d = float(ds)
    vec = 1.5*w4*(33/64 - 11*d/8 + d*d)
    php = 0.5*w4*(1 - 2*d)                         # tr M_phi^4 = 4 sigma^2 (x^4 + y^4) w^4, sigma = 1/2
    legs = 4*(2*g2)*((1 - d)*gam[0] + d*gam[1])    # V4 = Q_can = 2 g^2 at unit q-norm (spectral)
    dev = max(dev, abs(vec - row['vec'])/abs(vec), abs(php - row['scal_phiphi'])/abs(php), abs(legs - row['legs'])/abs(legs))
say(f'(a) engine boundary pieces (Q1c) vs closed forms on the 11-point grid: max rel dev {dev:.2e}')
say(f'    16pi^2 gamma_10 = {gam[0]:.10f} = 4g^2 - (39/2) g^2 = {4*g2 - 19.5*g2:.10f}; gamma_6 = {gam[1]:.10f} = 4g^2 - (15/2) g^2 = {4*g2 - 7.5*g2:.10f}')

# ---------------- Q3 data ----------------
Q3 = json.loads((HERE.parent/'ro_q3_rg_run1.json').read_text(encoding='utf-8'))
ren = Q3['rows']['renormalised']; bare = Q3['rows']['bare']; half = Q3['rows']['renormalised_halfstep']
def series(rows, key, upto=None):
    t = np.array([r['t'] for r in rows]); y = np.array([r[key] for r in rows])
    if upto is not None:
        m = t >= upto - 1e-12; t, y = t[m], y[m]
    return t, y
def slope0(t, y, deg):
    """fit y = sum_{k=1..deg} a_k t^k (y(0) = 0 exactly), return a_1"""
    A = np.vstack([t**k for k in range(1, deg + 1)]).T
    c, *_ = np.linalg.lstsq(A, y, rcond=None); return c
expect = {'eta_tree_vac': -43/16, 'eta_split': -48*g2*b, 'eta_fixed_norm': 6 - 43/16, 'split_over_abs_m10': -24*g2}
expect_bare = {'eta_tree_vac': -43/16, 'eta_split': 0.0, 'eta_fixed_norm': -43/16, 'split_over_abs_m10': 0.0}
tM = -1.8875407819108059
say('(b) first-step slopes x 16pi^2 (expected one-step rates in brackets):')
for key in expect:
    # renormalised: merge the 8-step (h = t_M/8) rows on [t_M, 0] -- 9 points -- and fit cubic/quartic
    t, y = series(half, key)
    c3 = slope0(t, y, 3); c4 = slope0(t, y, 4)
    tb, yb = series(bare, key, upto=tM)
    cb3 = slope0(tb, yb, 3); cb4 = slope0(tb, yb, 4)
    sgn = -1 if key == 'split_over_abs_m10' else 1      # split/|m10| increases as t decreases: d/dt = -24 g^2/16pi^2
    say(f'    {key:18s} renormalised {PI16*c3[0]:+.4f} / {PI16*c4[0]:+.4f} (cubic / quartic fit) [{expect[key]:+.4f}]; '
        f'bare {PI16*cb3[0]:+.4f} / {PI16*cb4[0]:+.4f} [{expect_bare[key]:+.4f}]')

# ---------------- (c) renormalised - bare ----------------
t = np.array([r['t'] for r in ren]); dr = np.array([r['eta_tree_vac'] for r in ren]) - np.array([r['eta_tree_vac'] for r in bare])
c = slope0(t[t >= tM - 1e-12], dr[t >= tM - 1e-12], 3)
say(f'(c) renormalised - bare eta_tree,vac on [t_M, 0]: fit a1 t + a2 t^2 + a3 t^3 -> 16pi^2 a1 = {PI16*c[0]:+.4f} (identity: 0), '
    f'a2 = {c[1]:+.5f}, a3 = {c[2]:+.5f}; values {np.round(dr, 5).tolist()}')
say(f'    at t_M: {dr[4]:+.5f} = {100*dr[4]/ren[4]["eta_tree_vac"]:.0f}% of the renormalised eta_tree,vac; '
    f'pure 10/6 coordinate effect at t_M (r1 e): -0.00108 -> the remainder {dr[4] + 0.00108:+.5f} is not a coordinate effect')

# ---------------- (d) step halving ----------------
say('(d) step halving (renormalised, 4 vs 8 RK4 steps):')
for r4 in ren[1:5]:
    r8 = min(half, key=lambda r: abs(r['t'] - r4['t']))
    for key in ('eta_tree_vac', 'eta_split', 'eta_fixed_norm'):
        dd = r8[key] - r4[key]
        say(f'    t = {r4["t"]:+.4f} {key:15s}: 4-step {r4[key]:.7f}, 8-step {r8[key]:.7f}, diff {dd:+.2e} (rel {dd/r8[key]:+.1e}); '
            f'RK4 error of the 4-step value ~ {16/15*abs(dd):.1e}, of the 8-step ~ {abs(dd)/15:.1e}')

# ---------------- (e) CW assembly and the tachyonic down doublet ----------------
WPHYS = {'M_N': 1.479/9.766, 'm_R': 0.4431/9.766}
def cw(m2, mu2, c):
    out = 0.0
    for x in m2:
        if abs(x) < 1e-300: continue
        out += x*x*(np.log(abs(x)/mu2) - c)
    return out
maxdev = 0.0
for lab, rows in (('renormalised', ren), ('bare', bare)):
    for r in rows:
        mu2 = np.exp(2*r['t'])
        for wl, w in WPHYS.items():
            w2 = w*w
            vD = np.array(r['vec_D5'])*w2; vE = np.array(r['vec_E'])*w2
            ev = 4*(3*cw(vE, mu2, 5/6) - 3*cw(vD, mu2, 5/6))/(64*np.pi**2)/w**4
            pD = np.array(r['phi_eigs_over_w2']['D5']); pE = np.array(r['phi_eigs_over_w2']['E']); sig = r['sigma_hat']
            ep0 = 4*(cw(pE*w2, mu2, 1.5) - cw(pD*w2, mu2, 1.5))/(64*np.pi**2)/w**4
            ep1 = 4*(cw((pE + sig)*w2, mu2, 1.5) - cw((pD + sig)*w2, mu2, 1.5))/(64*np.pi**2)/w**4
            cwj = r['cw'][wl]
            maxdev = max(maxdev, abs(ev - cwj['vec']), abs(ep0 - cwj['phi_a0']), abs(ep1 - cwj['phi_a1']),
                         abs(r['eta_tree_vac'] + ev + ep0 - cwj['RG_a0']), abs(r['eta_tree_vac'] + ev + ep1 - cwj['RG_a1']))
say(f'(e) CW at mu = e^t Lambda recomputed from the JSON spectra (vec 5/6, phi 3/2 constants; eigenvalues stored to 1e-10): '
    f'max |referee - JSON| = {maxdev:.1e}')
# tachyonic down doublet at the frozen points
for lab, rows, tt, wl in (('renormalised', ren, tM, 'M_N'), ('renormalised', ren, -3.092866766416162, 'm_R'),
                          ('bare', bare, tM, 'M_N'), ('bare', bare, -3.092866766416162, 'm_R')):
    r = min(rows, key=lambda x: abs(x['t'] - tt)); w = WPHYS[wl]; w2 = w*w; mu2 = np.exp(2*r['t'])
    pD = np.array(r['phi_eigs_over_w2']['D5']); pE = np.array(r['phi_eigs_over_w2']['E'])
    neg = pD[pD < 0]
    real_part = 4*(cw(pE*w2, mu2, 1.5) - cw(pD*w2, mu2, 1.5))/(64*np.pi**2)/w**4
    dropped = 4*(cw(pE*w2, mu2, 1.5) - cw(np.where(pD < 0, 0.0, pD)*w2, mu2, 1.5))/(64*np.pi**2)/w**4
    tach = -4*cw(neg*w2, mu2, 1.5)/(64*np.pi**2)/w**4
    minA1 = float(np.min(pD + r['sigma_hat']))
    say(f'    {lab:12s} t={r["t"]:+.4f} w={wl}: down entries at D5 {np.round(neg, 5).tolist()} w^2; eta_phi(a=0): real part {real_part:+.5f}, '
        f'tachyon set to zero {dropped:+.5f}; the tachyon term itself {tach:+.5f}; a = sigma: min phi mass^2 at D5 {minA1:+.4f} w^2 (healthy)')
# mu-independence diagnostic
say('(e) eta_RG(t; w = M_N, a = 0) along the run vs fixed order 0.042550:')
for lab, rows in (('renormalised', ren), ('bare', bare)):
    say('    ' + lab + ': ' + ', '.join(f'{r["t"]:+.3f}: {r["cw"]["M_N"]["RG_a0"]:.4f}' for r in rows[:5]))
print('DONE')
