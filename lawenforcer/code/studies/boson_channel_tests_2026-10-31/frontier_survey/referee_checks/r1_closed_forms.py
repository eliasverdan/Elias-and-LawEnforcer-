"""Referee check 1/2/4 (31 Oct 2026): projectors, model cross-check, closed forms, window conditions,
singlet identities, the Li-regime identity, Phi-sphere structure, L15/L153 on the arena.
Uses ref_model (own construction). depth_core is imported ONLY to compare V4 values on identical M.
Output: r1_closed_forms_output.txt
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ref_model as R
DEPTH = os.path.join(HERE, '..', '..', 'depth')
sys.path.insert(0, DEPTH)
import depth_core as DC

OUT = []
def pr(*a):
    s = ' '.join(str(x) for x in a); OUT.append(s); print(s, flush=True)

rng = np.random.default_rng(31)
pr('R1 REFEREE: closed forms and identities (own projectors; depth_core used only for V4 comparison)')
dims, es, eo, ei, cas = R.check_projectors()
pr('  channel real dims:', dims)
pr(f'  completeness err {es:.1e}, orthogonality err {eo:.1e}, idempotence err {ei:.1e}')
pr('  PS Casimir on each channel (adjoint action, own generators):', {k: round(v, 10) for k, v in cas.items()})

# --- cross-check V4 against depth_core on random arena points and random couplings
dev = 0.0
for _ in range(60):
    x = rng.standard_normal(80)
    M = DC.Mof(x)
    c = {k: float(rng.uniform(-2, 3)) for k in R.CH}
    v_ref = R.V4(M, c)
    v_dc = DC.V4(x, DC.weights(c))
    dev = max(dev, abs(v_ref - v_dc)/max(1, abs(v_dc)))
pr(f'  max rel. deviation own V4 vs depth_core.V4 (60 random points x random couplings): {dev:.1e}')

# --- channels that vanish identically on the arena
mx = {k: 0.0 for k in R.CH}
for _ in range(200):
    Y = rng.standard_normal((8, 8)) + 1j*rng.standard_normal((8, 8)); Y = (Y + Y.T)/2
    F = rng.standard_normal((2, 2)) + 1j*rng.standard_normal((2, 2))
    M = R.M_from(Y, F); n = R.channel_norms(M)/R.hs2(M)**2
    for k, v in zip(R.CH, n): mx[k] = max(mx[k], v)
pr('  max |Pi_r P|^2/|M|^4 over 200 random arena points:', {k: f'{v:.2e}' for k, v in mx.items()})

# --- closed forms from own states
def Ms(kind):
    return R.M_from(R.Y_state(kind), np.zeros((2, 2)))
def Mp(kind):
    return R.M_from(np.zeros((8, 8), complex), R.F_state(kind))
def quantities(c):
    Q = R.V4(Ms('D5'), c)
    out = dict(Q=Q)
    for nm in ('u', 'd'):
        d = R.V4(Mp(nm), c)
        Mplus = R.M_from(R.Y_state('D5'), R.F_state(nm))
        Mminus = R.M_from(R.Y_state('D5'), -R.F_state(nm))
        K = R.V4(Mplus, c) - Q - d
        out['K'+nm] = K; out['d'+nm] = d
        out['odd'+nm] = R.V4(Mplus, c) - R.V4(Mminus, c)
    out['dunit'] = R.V4(Mp('unit'), c)
    for k in ('E', 'S', 'T'):
        out['V'+k] = R.V4(Ms(k), c)
    for k in ('D5', 'E', 'S', 'T'):
        out['norm_'+k] = R.hs2(Ms(k))
    for k in ('u', 'd', 'unit'):
        out['norm_phi_'+k] = R.hs2(Mp(k))
    return out
base = quantities({})
pr('  spectral point (c = 0):', {k: round(v, 12) for k, v in base.items()})
lin = {}
for ch in R.CH:
    q = quantities({ch: 1.0})
    lin[ch] = {k: q[k] - base[k] for k in ('Q', 'Ku', 'Kd', 'du', 'dd', 'dunit', 'VE', 'VS', 'VT')}
from fractions import Fraction
def fr(x):
    return str(Fraction(x).limit_denominator(256))
pr('  linear coefficients per unit coupling (own computation, exact fractions):')
for ch in R.CH:
    pr('   ', f'{ch:5s}', {k: fr(v) for k, v in lin[ch].items()})
# note's closed forms
def note_forms(c):
    g = lambda k: c.get(k, 0.0)
    c1, c3, c13, x, cm, cp, cL3 = g('R15'), g('R3'), g('R153'), g('X10'), g('Sm'), g('Sp'), g('L3')
    return dict(Q=1 - 3/8*c1 - c3/8 - 3/8*c13 - (cm + cp)/16, Ku=0.5 - c3/8 - x/4 - cp/8, Kd=(c3 - cp)/8,
                du=1/8 - (cL3 + c3)/32 - cp/16, dunit=(1 - cp)/16,
                VEmQ=(2*c1 + c3 - 3*c13)/8, VSmQ=(c3 + 3*c13 - 4)/8, VTmQ=(c1 + c13 - 2)/4)
dev = 0.0; devW = 0.0; odd = 0.0
for _ in range(200):
    c = {k: float(rng.uniform(-1, 3)) for k in R.CH}
    q = quantities(c); nf = note_forms(c)
    for k in ('Q', 'Ku', 'Kd', 'du', 'dunit'):
        dev = max(dev, abs(q[k] - nf[k]))
    devW = max(devW, abs((q['VE'] - q['Q']) - nf['VEmQ']), abs((q['VS'] - q['Q']) - nf['VSmQ']),
               abs((q['VT'] - q['Q']) - nf['VTmQ']))
    odd = max(odd, abs(q['oddu']), abs(q['oddd']), abs(q['du'] - q['dd']))
pr(f'  max |own - note closed form| over 200 random coupling vectors: Q,Ku,Kd,du,dunit {dev:.1e}')
pr(f'  max |(V_E-Q,V_S-Q,V_T-Q) - (2c1+c3-3c13)/8, (c3+3c13-4)/8, (c1+c13-2)/4|: {devW:.1e}')
pr(f'  odd terms h^3p/hp^3 and du-dd: max {odd:.1e}')

# --- singlet identities and the Li-regime identity
dev1 = dev2 = dev3 = 0.0
for _ in range(200):
    Y = rng.standard_normal((8, 8)) + 1j*rng.standard_normal((8, 8)); Y = (Y + Y.T)/2
    F = rng.standard_normal((2, 2)) + 1j*rng.standard_normal((2, 2))
    M = R.M_from(Y, F); P = M.conj().T @ M
    H2 = float(np.real(np.vdot(Y, Y))); PH2 = 2*float(np.real(np.vdot(np.kron(R.I4, F), np.kron(R.I4, F))))
    dev1 = max(dev1, abs(np.trace(P[:8, :8]).real - np.trace(P[8:, 8:]).real + H2)/H2)
    dev2 = max(dev2, abs(np.trace(P).real - H2 - PH2)/(H2 + PH2))
    # Li identity at Phi = 0: uniform non-singlet c, singlets unexchanged
    cval = float(rng.uniform(0.5, 1.5))
    c = {k: cval for k in R.CH}; c['Sm'] = 0.0; c['Sp'] = 0.0
    M0 = R.M_from(Y, np.zeros((2, 2))); G = Y @ Y.conj().T
    li = -(cval - 1)*np.trace(G @ G).real + cval/8*np.trace(G).real**2
    dev3 = max(dev3, abs(R.V4(M0, c) - li)/abs(li))
pr(f'  Tr P_LL - Tr P_RR = -|H|^2: max rel dev {dev1:.1e};  Tr P = |H|^2 + |Phi|^2 (|Phi|^2 = |M_Phi|^2_HS): {dev2:.1e}')
pr(f'  Li identity V4 = -(c-1) tr G^2 + (c/8)(tr G)^2 (uniform non-singlet c, Phi = 0): max rel dev {dev3:.1e}')
# Sm channel = (Tr H H^dag)^2/16 on the whole arena
dev4 = 0.0
for _ in range(100):
    Y = rng.standard_normal((8, 8)) + 1j*rng.standard_normal((8, 8)); Y = (Y + Y.T)/2
    F = rng.standard_normal((2, 2)) + 1j*rng.standard_normal((2, 2))
    M = R.M_from(Y, F); n = R.channel_norms(M)
    H2 = float(np.real(np.vdot(Y, Y)))
    dev4 = max(dev4, abs(n[R.CH.index('Sm')] - H2**2/16)/H2**2)
pr(f'  |Pi_Sm P|^2 = |H|^4/16 on the full arena: max rel dev {dev4:.1e}')

# --- Phi-sphere: V4 is affine in x = (s1^2 - s2^2)^2/(s1^2 + s2^2)^2, so the min is min(du, dunit)
devx = 0.0
for _ in range(300):
    c = {k: float(rng.uniform(-1, 3)) for k in R.CH}
    F = rng.standard_normal((2, 2)) + 1j*rng.standard_normal((2, 2))
    s = np.linalg.svd(F, compute_uv=False); x = (s[0]**2 - s[1]**2)**2/(s[0]**2 + s[1]**2)**2
    M = R.M_from(np.zeros((8, 8), complex), F); M = M/np.sqrt(R.hs2(M))
    nf = note_forms(c)
    devx = max(devx, abs(R.V4(M, c) - (nf['dunit'] + x*(nf['du'] - nf['dunit']))))
pr(f'  Phi-sphere: V4 = dunit + x (du - dunit), x in [0,1]: max dev {devx:.1e}  => true Phi-sphere min = min(du, dunit) EXACTLY')

# --- the window cap S = 3c1 + c3 + 3c13 > 7 (LP over (i)-(iii))
from scipy.optimize import linprog
res = linprog(c=[3, 1, 3], A_ub=[[-2, -1, 3], [0, -1, -3], [-1, 0, -1]], b_ub=[0, -4, -2], bounds=[(None, None)]*3)
pr(f'  LP: inf of 3c1 + c3 + 3c13 over (i)-(iii) = {res.fun:.6f} at {np.round(res.x, 6).tolist()}')

with open(os.path.join(HERE, 'r1_closed_forms_output.txt'), 'w', newline='\n') as fh:
    fh.write('\n'.join(OUT) + '\n')
