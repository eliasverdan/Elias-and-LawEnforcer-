"""srb_04_md.py -- Test SRB, mechanism M-d (Q3): finite one-loop thresholds at m_R (and Lambda) from the declared spectrum.

What is computed (Test A's model, composite carrier, reading 'A' of srb_ma_lib; pole relation at mu = M_t):
 1. SENSITIVITIES.  With n re-fitted to M_h = 125.20 GeV (and the gauge fit redone), the change of M_t per unit
    threshold: delta lambda at m_R (added to the matched quartic), delta y_t/y_t at m_R, delta y_t/y_t at Lambda,
    delta lam_h at Lambda, a relative shift of the g entering the spectral Yukawa/quartic relations at Lambda (a gauge
    threshold between the unified g and the relations), and the three gauge thresholds delta(1/g_i^2) at m_R.
 2. GAUGE THRESHOLDS at m_R (Bertolini-Di Luzio-Malinsky / Weinberg-Hall form, Test A's V7):
      delta(1/g_i^2) = [21 sum_V T_i ln(M_V/mu) - sum_S T_i(real) ln(M_S/mu) - sum_V T_i] / (48 pi^2)
    (a) declared spectrum (all heavy scalars at m_R; vectors at their tree masses): Test A's V7;
    (b) the heavy scalars of the composite content at their own masses where the model fixes them (s at M_s) and the
        unfixed ones (h_d, the colour triplet of Delta) moved to m_R/3 and 3 m_R (spread variants);
    (c) the same spread applied to the (15,2,2) of the M-c set +F3 (all its components at m_R/3 or 3 m_R), as a bound
        for M-c's added states.
 3. QUARTIC THRESHOLD at m_R from the one-loop Coleman-Weinberg potential of the heavy states (heavy vectors, the
    singlet s at its h-dependent tree minimum, the heavy Majorana neutrino N), MS-bar at mu = m_R, at Test A's fitted
    point.  Wave-function pieces are not included (they enter multiplied by lambda(m_R) = -0.07, estimated below).
 4. TOP-YUKAWA THRESHOLD at m_R: not computed diagram by diagram; bounded by the generic one-loop size
    |delta y_t/y_t| <= (C/16 pi^2) sum (couplings^2) with C = 3 (generous), and converted with the sensitivity.
 5. LAMBDA: the spectral relations are classical boundary values; a threshold there is bounded the same way.

EXPECTED OUTCOME (written before the first run): dM_t/d(delta lambda(m_R)) about -50 GeV per unit (so closing the
8.8 GeV gap needs delta lambda about +0.17); dM_t/d(delta y_t/y_t at m_R) about +100 GeV per unit (so the gap needs
about -9 %); the computed and bounded thresholds move M_t by at most about 1 GeV in total: insufficient (Z4).
Usage: py -3.11 -u srb_04_md.py > srb_04_md_output.txt
"""
import math
import numpy as np
from scipy.optimize import root, brentq
import srb_lib as L
import srb_ma_lib as M
E = L.E
say = L.say
L.provenance(__file__, call_engine_startup=False)
PI = math.pi
I = E.INPUTS
rec = {}


# ------------------------------------------------------------------------------------------------------------
# down-run with threshold hooks (Test A's model through the two-doublet code, h_d untracked, beta = 0)
# ------------------------------------------------------------------------------------------------------------
def down_run3(x, n, opt, t_end=None, dense=False):
    tR, u, aU = x
    tL = tR + u
    g = math.sqrt(4 * PI / aU)
    gs = g * (1 + opt.get('dg_rel', 0.0))           # g entering the spectral relations (threshold at Lambda)
    y0 = M.boundary(gs, n, 'A', track_hd=False)
    y0[0] = y0[1] = y0[2] = g                       # gauge couplings unify at g
    y0[3] *= (1 + opt.get('dyt_L', 0.0))
    y0[8] += opt.get('dlam_L', 0.0)
    ps = E.integrate(M.ps_rhs2, tL, tR, y0, args=(dict(gl=2, track_hd=False),), dense=True)
    yp = ps.y[:, -1]
    i1 = 0.6 / yp[2] ** 2 + 0.4 / yp[0] ** 2 + opt.get('d1', 0.0)
    i2 = 1.0 / yp[1] ** 2 + opt.get('d2', 0.0)
    i3 = 1.0 / yp[0] ** 2 + opt.get('d3', 0.0)
    g1, g2, g3 = 1 / math.sqrt(i1), 1 / math.sqrt(i2), 1 / math.sqrt(i3)
    lam = yp[8] - yp[12] ** 2 / yp[14] + opt.get('dlam_mR', 0.0)
    yt = yp[3] * (1 + opt.get('dyt_mR', 0.0))
    if t_end is None:
        t_end = math.log(I['Mt'])
    sm = E.integrate(E.sm_rhs, tR, t_end, [g1, g2, g3, yt, lam], args=(2, False), dense=dense)
    return ps, sm, yp, lam


def evaluate3(n, opt, guess):
    tg = M.targets(dict())

    def res(x):
        return 4 * PI / down_run3(x, n, opt)[1].y[:3, -1] ** 2 - tg
    sol = root(res, guess, method='hybr', options=dict(xtol=1e-13, maxfev=300))
    if np.max(np.abs(res(sol.x))) > 1e-8:
        raise RuntimeError('gauge fit failed')
    ps, sm, yp, lam = down_run3(sol.x, n, opt, t_end=math.log(I['MZ']), dense=True)

    def sc(Mx):
        yy = sm.sol(math.log(Mx))
        return E.invert_pole(yy[4], yy[3], I['alphas'])[1] - Mx
    Ms = brentq(sc, 100, 320, xtol=1e-11)
    yy = sm.sol(math.log(Ms))
    Mh, Mt = E.invert_pole(yy[4], yy[3], I['alphas'])
    return dict(n=n, x=sol.x, Mh=Mh, Mt=Mt, lam=lam, yp=yp, mR=math.exp(sol.x[0]), Lambda=math.exp(sol.x[0] + sol.x[1]),
                g=math.sqrt(4 * PI / sol.x[2]), ps=ps, sm=sm)


def fit3(opt, guess, n0=1.971, w=0.25):
    a, b = n0 - w, n0 + w
    ra = evaluate3(a, opt, guess); rb = evaluate3(b, opt, ra['x'])
    if (ra['Mh'] - L.MH_T) * (rb['Mh'] - L.MH_T) > 0:
        raise RuntimeError('no bracket')
    cache = {'x': ra['x']}

    def f(n):
        r = evaluate3(n, opt, cache['x']); cache['x'] = r['x']
        return r['Mh'] - L.MH_T
    ns = brentq(f, a, b, xtol=1e-9)
    return evaluate3(ns, opt, cache['x'])


x0, _ = E.gauge_fit(1.971, E.default_cfg())
base = fit3({}, x0)
say('base (Test A): n* = %.5f  M_t = %.4f  M_h = %.4f  lam(m_R) = %+.5f  m_R = %.4e  Lambda = %.4e' %
    (base['n'], base['Mt'], base['Mh'], base['lam'], base['mR'], base['Lambda']))
rec['base'] = dict(n=base['n'], Mt=base['Mt'], lam=base['lam'])

say('\n=== 1. sensitivities (n re-fitted to M_h, gauge fit redone) ===')
SENS = {}
for (key, d) in (('dlam_mR', 0.01), ('dyt_mR', 0.01), ('dyt_L', 0.01), ('dlam_L', 0.01), ('dg_rel', 0.01),
                 ('d1', 0.001), ('d2', 0.001), ('d3', 0.001)):
    rp = fit3({key: +d}, base['x'], base['n'], 0.4)
    rm = fit3({key: -d}, base['x'], base['n'], 0.4)
    s = (rp['Mt'] - rm['Mt']) / (2 * d)
    SENS[key] = s
    say('  %-8s : dM_t/d = %+10.3f GeV per unit  (M_t at +%.3g: %.3f, at -%.3g: %.3f ; n* %.4f / %.4f)' %
        (key, s, d, rp['Mt'], d, rm['Mt'], rp['n'], rm['n']))
rec['sensitivities'] = SENS
gap = base['Mt'] - L.MT_EXP
say('  gap to close: %.3f GeV -> needs delta lambda(m_R) = %+.4f, or delta y_t/y_t(m_R) = %+.4f, or delta y_t/y_t(Lambda) = '
    '%+.4f, or delta g/g at Lambda = %+.4f' % (gap, -gap / SENS['dlam_mR'], -gap / SENS['dyt_mR'], -gap / SENS['dyt_L'],
                                               -gap / SENS['dg_rel']))
rec['needed'] = dict(dlam_mR=-gap / SENS['dlam_mR'], dyt_mR=-gap / SENS['dyt_mR'], dyt_L=-gap / SENS['dyt_L'],
                     dg_rel=-gap / SENS['dg_rel'])

# ------------------------------------------------------------------------------------------------------------
say('\n=== 2. gauge thresholds at m_R ===')
yp = base['yp']; g4, gL, gR = yp[0], yp[1], yp[2]
mR = base['mR']
w = 2 * mR / gR
lnX = math.log(g4 / gR)
K48 = 1 / (48 * PI ** 2)


def vec_part():
    # W_R^+- (T1 = 6/5) at m_R ; leptoquarks 3+3b (T3 = 1, T1 = 8/5) at (g4/gR) m_R ; Z' singlet
    d1 = (21 * (8 / 5) * lnX - (6 / 5 + 8 / 5)) * K48
    d3 = (21 * 1.0 * lnX - 1.0) * K48
    return np.array([d1, 0.0, d3])


def scal_part(states):
    """states: list of (T1, T2, T3 for the COMPLEX multiplet, mass/mu).  real-scalar formula: -2 T ln(M/mu) for complex."""
    d = np.zeros(3)
    for (t1, t2, t3, r) in states:
        d += -2 * np.array([t1, t2, t3]) * math.log(r) * K48
    return d


dV = vec_part()
say('  (a) declared spectrum (scalars at m_R): delta(1/g_i^2) = %s' % np.round(dV, 6))
rA_ = fit3(dict(d1=dV[0], d2=dV[1], d3=dV[2]), base['x'], base['n'])
say('      -> dM_t = %+.4f GeV (engine V7 gave +0.0018)' % (rA_['Mt'] - base['Mt']))
rec['V7_mine'] = rA_['Mt'] - base['Mt']
# h_d: complex SM doublet, Y = 1/2: T1 = 3/5 * 2 * 1/4 = 3/10, T2 = 1/2 ; colour triplet (3,1,-1/3) complex: T1 = 3/5*3*(1/9) = 1/5,
# T3 = 1/2 ; s: singlet (no gauge threshold) ; N: fermion singlet.
hd = (0.3, 0.5, 0.0)
trip = (0.2, 0.0, 0.5)
rec['spread'] = {}
for fac in (1 / 3, 3.0):
    dS = scal_part([(hd[0], hd[1], hd[2], fac), (trip[0], trip[1], trip[2], fac)])
    d = dV + dS
    r = fit3(dict(d1=d[0], d2=d[1], d3=d[2]), base['x'], base['n'])
    say('  (b) h_d and the Delta colour triplet at %.3g m_R: delta(1/g^2) = %s -> dM_t = %+.4f GeV' %
        (fac, np.round(d, 6), r['Mt'] - base['Mt']))
    rec['spread']['hd_trip_%.3g' % fac] = r['Mt'] - base['Mt']
# (15,2,2) complex: T4 = 4 x 4 = 16 -> T3 (SU(3) in SU(4), index 1) = 16 ; T_L = T_R = 1/2 x 30 = 15 -> T2 = 15 ;
# T1 = 3/5 T_R + 2/5 T_4 = 9 + 6.4 = 15.4 ; the light colour-singlet doublet pair is part of it but is not removed: the
# estimate takes the whole multiplet (an upper bound on the spread effect).
F3T = (15.4, 15.0, 16.0)
for fac in (1 / 3, 3.0):
    dS = scal_part([(F3T[0], F3T[1], F3T[2], fac)])
    say('  (c) whole (15,2,2) at %.3g m_R: extra delta(1/g_i^2) = %s ; via the sensitivities (Test A model): dM_t ~ %+.3f GeV'
        % (fac, np.round(dS, 5), SENS['d1'] * dS[0] + SENS['d2'] * dS[1] + SENS['d3'] * dS[2]))
    rec['spread']['F3_%.3g' % fac] = float(SENS['d1'] * dS[0] + SENS['d2'] * dS[1] + SENS['d3'] * dS[2])

# ------------------------------------------------------------------------------------------------------------
say('\n=== 3. quartic threshold at m_R from the heavy-state Coleman-Weinberg potential (mu = m_R) ===')
T4 = E.su_gens(4); T2 = E.su_gens(2)
I2, I4 = np.eye(2), np.eye(4)


def scal_gen(kind, T):
    t = np.zeros((12, 12), complex)
    if kind == '4':
        t[4:, 4:] = np.kron(T, I2)
    elif kind == 'L':
        t[:4, :4] = np.kron(T, I2)
    elif kind == 'R':
        t[:4, :4] = -np.kron(I2, T.T)
        t[4:, 4:] = np.kron(I4, T)
    return t


GENS = [('4', T) for T in T4] + [('L', T) for T in T2] + [('R', T) for T in T2]
GRP = np.array([{'4': 0, 'L': 1, 'R': 2}[k] for k, _ in GENS])
Sc = [scal_gen(k, T) for k, T in GENS]


def vmass2(h, sv):
    z = np.zeros(12, complex); z[0] = h / math.sqrt(2); z[10] = sv / math.sqrt(2)
    gw = np.array([g4, gL, gR])[GRP]
    TZ = np.array([t @ z for t in Sc])
    return 2 * (np.conj(TZ) @ TZ.T).real * gw[:, None] * gw[None, :]


lh, lhs, ls = yp[8], yp[12], yp[14]
fN, ynu = yp[7], yp[4]
# everything below in units of w (w = 1): masses^2 in units of w^2, potential in units of w^4
MN_eng = fN * 1.0
mu2 = (mR / w) ** 2


def s_of_h(h):
    return math.sqrt(max(1.0 - lhs / ls * h * h, 0.0))


def V_heavy(h, MNfac=1.0):
    sv = s_of_h(h)
    ev = np.sort(np.linalg.eigvalsh(vmass2(h, sv)))
    heavy = ev[ev > 1e-2]                 # heavy vectors ~ g^2/4 ~ 0.07 ; light ones ~ g^2 h^2/4 < 1e-3 for h < 0.1
    VV = 3.0 / (64 * PI ** 2) * np.sum(heavy ** 2 * (np.log(heavy / mu2) - 5.0 / 6.0))
    # (h, s) scalar mass matrix at (h, s(h)); V = lh h^4/4 + lhs h^2 s^2/2 + ls s^4/4 - mh2 h^2/2 - ms2 s^2/2 with
    # ms2 = ls (w = 1) and mh2 = lhs (the light Higgs tuned massless at h = 0)
    Vss = 3 * ls * sv * sv + lhs * h * h - ls
    Vhs = 2 * lhs * h * sv
    Vhh = 3 * lh * h * h + lhs * sv * sv - lhs
    es = np.linalg.eigvalsh(np.array([[Vhh, Vhs], [Vhs, Vss]]))
    mS2 = es[-1]
    VS = 1.0 / (64 * PI ** 2) * mS2 ** 2 * (math.log(mS2 / mu2) - 1.5)
    # heavy Majorana N with Dirac mixing m_D = ynu h/sqrt2 (one Weyl fermion, 2 real d.o.f., sign -)
    MN = MNfac * MN_eng * sv              # M_N = f s
    mD = ynu * h / math.sqrt(2)
    mheavy = 0.5 * (MN + math.sqrt(MN * MN + 4 * mD * mD))
    VN = -2.0 / (64 * PI ** 2) * mheavy ** 4 * (math.log(mheavy ** 2 / mu2) - 1.5)
    return VV, VS, VN


def quartic_coeff(fun, idx, MNfac=1.0):
    hs = np.linspace(0.01, 0.08, 8)
    vals = np.array([fun(h, MNfac)[idx] - fun(0.0, MNfac)[idx] for h in hs])
    A = np.vstack([hs ** 2, hs ** 4, hs ** 6, hs ** 8]).T
    co, *_ = np.linalg.lstsq(A, vals, rcond=None)
    return co[1]


labels = ['heavy vectors', 'singlet s', 'Majorana N']
dl = {}
for MNfac, tag in ((1.0, 'engine M_N'), (1 / math.sqrt(2), 'Ua-1 M_N')):
    tot = 0.0
    for k in range(3):
        a4 = quartic_coeff(V_heavy, k, MNfac)
        dlam = 4 * a4                        # V = lam h^4/4 for the light real field h
        dl['%s|%s' % (labels[k], tag)] = dlam
        tot += dlam
        say('  %-14s (%s): delta lambda(m_R) = %+.6f' % (labels[k], tag, dlam))
    say('  total (%s): %+.6f -> dM_t ~ %+.3f GeV (sensitivity)' % (tag, tot, SENS['dlam_mR'] * tot))
    dl['total|%s' % tag] = tot
rec['CW_quartic'] = dl
# direct check of the total with the n re-fit
tot = dl['total|Ua-1 M_N']
rT = fit3(dict(dlam_mR=tot), base['x'], base['n'])
say('  direct re-fit with the Ua-1 total: dM_t = %+.4f GeV' % (rT['Mt'] - base['Mt']))
rec['CW_quartic_dMt'] = rT['Mt'] - base['Mt']
# wave-function estimate: delta lambda ~ 2 lambda(m_R) x delta Z, |delta Z| <= (g^2 C)/(16 pi^2), C = 3
dZ = 3 * (g4 ** 2 + gL ** 2 + gR ** 2) / (16 * PI ** 2)
say('  wave-function pieces: |delta lambda| <= 2 |lambda(m_R)| dZ = %.2e (dZ = %.4f) -> |dM_t| <= %.3f GeV' %
    (2 * abs(base['lam']) * dZ, dZ, abs(SENS['dlam_mR']) * 2 * abs(base['lam']) * dZ))

# ------------------------------------------------------------------------------------------------------------
say('\n=== 4. top-Yukawa threshold at m_R (bound) ===')
coup = g4 ** 2 + gL ** 2 + gR ** 2 + yp[4] ** 2 + yp[3] ** 2
bound_y = 3 * coup / (16 * PI ** 2)
say('  |delta y_t/y_t| <= 3 (g4^2 + gL^2 + gR^2 + y_nu^2 + y_t^2)/(16 pi^2) = %.4f -> |dM_t| <= %.3f GeV' %
    (bound_y, abs(SENS['dyt_mR']) * bound_y))
rec['yt_threshold_bound'] = dict(rel=bound_y, dMt=abs(SENS['dyt_mR']) * bound_y)

say('\n=== 5. thresholds at Lambda (bound) ===')
gU = base['g']
bL = 3 * 3 * gU ** 2 / (16 * PI ** 2)
say('  |delta y_t/y_t(Lambda)| <= 3 x 3 g^2/(16 pi^2) = %.4f -> |dM_t| <= %.3f GeV ; same size in delta g/g -> |dM_t| <= %.3f GeV'
    % (bL, abs(SENS['dyt_L']) * bL, abs(SENS['dg_rel']) * bL))
dlL = 3 * 8 * gU ** 4 / (16 * PI ** 2)
say('  |delta lam_h(Lambda)| <= 3 x 8 g^4/(16 pi^2) = %.4f -> |dM_t| <= %.3f GeV' % (dlL, abs(SENS['dlam_L']) * dlL))
rec['Lambda_bounds'] = dict(dyt=bL, dMt_yt=abs(SENS['dyt_L']) * bL, dMt_g=abs(SENS['dg_rel']) * bL,
                            dlam=dlL, dMt_lam=abs(SENS['dlam_L']) * dlL)
L.save('srb_04_md.json', rec)
say('\nDONE')
