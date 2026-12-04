"""Follow-up checks for the frontier survey (31 Oct 2026). Exploratory, unrefereed. [C]

 G1  The singlet channels in the flavour-universal family F5 (c_r = a/(1 + eps C2(r))): Sm = sigma a, Sp = tau a.
     Threshold sigma_max(tau) for W&O&R; the depth-ratio minimum at sigma = 1 (the SU(16)_V value).
 G2  F5 with separate SU(4) and SU(2) splittings, c_r = a/(1 + e4 C4 + e2 (CL + CR)), Sm = a, Sp = 0.
 G3  Two-valued membership patterns (F1) with both singlet channels unexchanged (Sm = Sp = 0).
 G4  Valid chains only (F2 rerun without the non-nested chain), plus the singlet-exempt variant.
 G5  Thorough B and G checks (60 sphere starts, 150 tuned-global starts) on F5 passers (Sm = Sp = 0),
     on the best F5 point with Sm = sigma_max a, and on two F6 passers.
 G6  On the arena: Tr P_LL - Tr P_RR = -|H|^2 (so the Sm exchange is a pure negative (Tr HH^dag)^2 term).
Usage: python followup.py -> followup_output.txt
"""
import os, sys, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'depth'))
from fast_scan import conds, CH
from depth_core import weights, coeffs, Mof, NH
import depth_scan as DS

MEM = json.load(open(os.path.join(HERE, 'membership.json')))
CAS = MEM['casimir']
IX = {k: i for i, k in enumerate(CH)}
C4 = dict(L15=4, L3=0, L153=4, R15=4, R3=0, R153=4, X6=2.5, X10=4.5, Sm=0, Sp=0)
C2s = dict(L15=0, L3=2, L153=2, R15=0, R3=2, R153=2, X6=1.5, X10=1.5, Sm=0, Sp=0)
OUT = []
def pr(*a):
    s = ' '.join(str(x) for x in a); OUT.append(s); print(s, flush=True)

def wor(C):
    W, O, R, ratio, q = conds(C)
    return W, O, R, ratio

def F5C(a, e, sigma, tau):
    cas = np.array([CAS[k] for k in CH])
    C = a[:, None]/(1 + e[:, None]*cas[None, :])
    C[:, IX['Sm']] = sigma*a; C[:, IX['Sp']] = tau*a
    return C

def thorough(c, rng, nsph=60, nglob=150):
    w = weights(c); co = coeffs(w); Q, Ku = co['Q'], co['Ku']
    dphi = DS.sphere_min(w, np.arange(NH, 80), nsph, rng)
    vb = DS.sphere_min(w, np.arange(80), nsph, rng)
    g = DS.tuned_global(w, Q, Ku, nglob, rng)
    ratio = Ku**2/(4*Q*dphi) if dphi > 0 else np.inf
    return dict(Q=round(Q, 6), Ku=round(Ku, 6), dPhi=round(dphi, 6), ratio=round(float(ratio), 4),
                V4min_sphere=round(vb, 6), B=bool(vb > 0), Vglobal_over_minusQ=round(-g/Q, 8), G=bool(g > -Q*(1 + 1e-7)))

def G1():
    pr('G1 SINGLET CHANNELS IN THE FLAVOUR-UNIVERSAL FAMILY: c_r = a/(1+eps C2), Sm = sigma a, Sp = tau a')
    a = np.linspace(0.8, 2.2, 1401); e = np.linspace(0, 0.6, 1201)
    A, E = np.meshgrid(a, e, indexing='ij'); A, E = A.ravel(), E.ravel()
    best = {}
    for tau in (0.0, 0.25, 0.5):
        row = []
        for sigma in (0.0, 0.25, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 1.0):
            W, O, R, ratio = wor(F5C(A, E, sigma, tau))
            m = W & O & R
            mr = float(np.nanmin(np.where(W & O, ratio, np.nan))) if (W & O).any() else None
            row.append(dict(sigma=sigma, WO=int((W & O).sum()), WOR=int(m.sum()),
                            min_ratio_WO=None if mr is None else round(mr, 4)))
        pr('  tau =', tau, json.dumps(row))
    # bisection for sigma_max at tau = 0
    lo, hi = 0.0, 1.0
    for _ in range(30):
        mid = (lo + hi)/2
        W, O, R, ratio = wor(F5C(A, E, mid, 0.0))
        if (W & O & R).any(): lo = mid
        else: hi = mid
    W, O, R, ratio = wor(F5C(A, E, lo, 0.0)); m = W & O & R
    i = np.where(m)[0][np.argmin(ratio[m])] if m.any() else None
    pr(f'  sigma_max (tau = 0) = {lo:.4f}', '' if i is None else f'at a = {A[i]:.4f}, eps = {E[i]:.4f}, ratio {ratio[i]:.4f}')
    best['sigma_max'] = lo; best['pt'] = None if i is None else (float(A[i]), float(E[i]))
    # where is the minimum ratio at sigma = 1, tau = 0?
    W, O, R, ratio = wor(F5C(A, E, 1.0, 0.0)); m = W & O
    j = np.where(m)[0][np.nanargmin(ratio[m])]
    pr(f'  sigma = 1, tau = 0: min ratio {ratio[j]:.5f} at a = {A[j]:.4f}, eps = {E[j]:.4f}')
    return best

def G2():
    pr('\nG2 SEPARATE SU(4)/SU(2) SPLITTINGS: c_r = a/(1 + e4 C4 + e2 (CL+CR)), Sm = a, Sp = 0')
    rng = np.random.default_rng(7)
    n = 4_000_000
    a = rng.uniform(0.8, 2.5, n); e4 = rng.uniform(0, 0.4, n); e2 = rng.uniform(0, 0.8, n)
    c4 = np.array([C4[k] for k in CH]); c2 = np.array([C2s[k] for k in CH])
    C = a[:, None]/(1 + e4[:, None]*c4[None, :] + e2[:, None]*c2[None, :])
    C[:, IX['Sm']] = a; C[:, IX['Sp']] = 0
    W, O, R, ratio = wor(C)
    mr = float(np.nanmin(np.where(W & O, ratio, np.nan))) if (W & O).any() else None
    pr('  ', json.dumps(dict(N=n, W=int(W.sum()), WO=int((W & O).sum()), WOR=int((W & O & R).sum()),
                            min_ratio_WO=None if mr is None else round(mr, 4))))
    # and with e4, e2 allowed of either sign (Casimir-rising in one factor)
    e4 = rng.uniform(-0.15, 0.4, n); e2 = rng.uniform(-0.3, 0.8, n)
    C = a[:, None]/np.clip(1 + e4[:, None]*c4[None, :] + e2[:, None]*c2[None, :], 1e-3, None)
    C[:, IX['Sm']] = a; C[:, IX['Sp']] = 0
    W, O, R, ratio = wor(C); m = W & O & R
    pr('   either sign:', json.dumps(dict(WO=int((W & O).sum()), WOR=int(m.sum()))))
    if m.any():
        pr('   passers: e4 in [%.4f, %.4f], e2 in [%.4f, %.4f]; fraction with e4 < 0: %.3f, e2 < 0: %.3f' % (
            e4[m].min(), e4[m].max(), e2[m].min(), e2[m].max(), np.mean(e4[m] < 0), np.mean(e2[m] < 0)))

def G3():
    pr('\nG3 MEMBERSHIP PATTERNS WITH BOTH SINGLETS UNEXCHANGED (Sm = Sp = 0)')
    g = np.linspace(0, 3, 1201)
    ci, co = np.meshgrid(g, g, indexing='ij'); ci, co = ci.ravel(), co.ravel()
    for h, f in MEM['membership'].items():
        fv = np.array([min(max(f[k], 0.0), 1.0) for k in CH])
        C = ci[:, None]*fv[None, :] + co[:, None]*(1 - fv[None, :])
        C[:, IX['Sm']] = 0; C[:, IX['Sp']] = 0
        W, O, R, ratio = wor(C); m = W & O & R
        extra = ''
        if m.any():
            extra = f' passers: c_in in [{ci[m].min():.3f},{ci[m].max():.3f}], c_out in [{co[m].min():.3f},{co[m].max():.3f}], c_in>c_out frac {np.mean(ci[m] > co[m]):.3f}'
        pr(f'  h={h:22s}', json.dumps(dict(W=int(W.sum()), WO=int((W & O).sum()), WOR=int(m.sum()))), extra)

CHAINS = {
    'ps<ps+u1^2<u8^2<u16': ['ps', 'ps+u1L+u1R', 'u8L+u8R'],
    'ps<su4^2su2^2<u8^2<u16': ['ps', 'su4L+su4R+su2L+su2R', 'u8L+u8R'],
    'ps<so10<so10+u1<u16': ['ps', 'so10', 'so10+u1'],
    'ps<so10<su16<u16': ['ps', 'so10', 'su16'],
}
def strata(chain):
    fs = [np.array([min(max(MEM['membership'][h][k], 0.0), 1.0) for k in CH]) for h in chain]
    S = [fs[0]] + [fs[i] - fs[i-1] for i in range(1, len(fs))] + [1 - fs[-1]]
    S = np.array(S)
    assert (S > -1e-9).all(), chain
    return S

def G4():
    pr('\nG4 VALID CHAINS (nested), one weight per stratum, log-uniform 10^[-0.5,0.5]; variants: singlets as strata / exempt')
    rng = np.random.default_rng(11)
    for nm, ch in CHAINS.items():
        S = strata(ch); k = S.shape[0]
        for variant in ('strata', 'exempt'):
            n = 2_000_000
            w = 10**rng.uniform(-0.5, 0.5, size=(n, k))
            C = w @ S
            if variant == 'exempt': C[:, IX['Sm']] = 0; C[:, IX['Sp']] = 0
            W, O, R, ratio = wor(C); m = W & O & R
            d = np.diff(w, axis=1)
            inc = (d > 0).all(axis=1); dec = (d < 0).all(axis=1)
            prof = {}
            for row in np.sign(d[m]).astype(int):
                key = ''.join('+' if x > 0 else '-' for x in row); prof[key] = prof.get(key, 0) + 1
            pr(f'  {nm:28s} {variant:7s}', json.dumps(dict(WOR=int(m.sum()), inc_pass=int((m & inc).sum()),
                                                            dec_pass=int((m & dec).sum()))), json.dumps(prof))

def G5(best):
    pr('\nG5 THOROUGH B/G CHECKS (60 sphere starts, 150 tuned-global starts)')
    rng = np.random.default_rng(99)
    cas = np.array([CAS[k] for k in CH])
    pts = []
    for a, e in ((1.02, 0.004), (1.10, 0.03), (1.30, 0.045), (1.6, 0.11)):
        C = (np.array([a])[:, None]/(1 + np.array([e])[:, None]*cas[None, :]))
        C[:, IX['Sm']] = 0; C[:, IX['Sp']] = 0
        W, O, R, ratio = wor(C)
        pts.append((f'F5 Sm=Sp=0 a={a} eps={e}', C[0], bool(W[0] and O[0] and R[0])))
    if best.get('pt'):
        a, e = best['pt']; s = best['sigma_max']*0.999
        C = F5C(np.array([a]), np.array([e]), s, 0.0)
        W, O, R, ratio = wor(C)
        pts.append((f'F5 Sm={s:.4f}a Sp=0 a={a:.4f} eps={e:.4f}', C[0], bool(W[0] and O[0] and R[0])))
    f6 = [dict(L15=1.3186, L3=1.3728, L153=1.2686, R15=1.0335, R3=1.0759, R153=0.9942, X6=0.9716, X10=0.9347, Sm=0.0, Sp=0.0),
          dict(L15=1.1943, L3=1.2294, L153=1.1612, R15=1.0808, R3=1.1126, R153=1.0508, X6=1.0278, X10=0.9993, Sm=0.0, Sp=0.2459)]
    for i, c in enumerate(f6):
        C = np.array([[c[k] for k in CH]]); W, O, R, ratio = wor(C)
        pts.append((f'F6 passer {i+1}', C[0], bool(W[0] and O[0] and R[0])))
    for nm, cv, fast in pts:
        if not fast:
            pr('  ', nm, 'fast W&O&R: False (skipped)'); continue
        c = dict(zip(CH, cv))
        r = thorough(c, rng)
        pr('  ', nm, 'fast W&O&R: True', json.dumps(r))

def G6():
    pr('\nG6 ON THE ARENA: Tr P_LL - Tr P_RR vs -|H|^2 and Tr P vs |H|^2 + |Phi|^2 (random points)')
    rng = np.random.default_rng(5)
    dev = 0.0
    for _ in range(200):
        x = rng.standard_normal(80)
        M = Mof(x); P = M.conj().T @ M
        h2 = float(np.sum(x[:NH]**2)); p2 = float(np.sum(x[NH:]**2))
        sm = float(np.trace(P[:8, :8]).real - np.trace(P[8:, 8:]).real)
        sp = float(np.trace(P).real)
        dev = max(dev, abs(sm + h2), abs(sp - (h2 + p2)))
    pr('   max deviation from Tr P_LL - Tr P_RR = -|H|^2 and Tr P = |H|^2 + |Phi|^2 (depth_core field units):', f'{dev:.2e}')

def main():
    t0 = time.time()
    pr('FOLLOW-UP CHECKS -- followup.py (31 Oct 2026) [C]; units b = 1')
    best = G1(); G2(); G3(); G4(); G5(best); G6()
    pr(f'\nrun time {time.time() - t0:.0f} s')
    with open(os.path.join(HERE, 'followup_output.txt'), 'w', newline='\n') as fh:
        fh.write('\n'.join(OUT) + '\n')

if __name__ == '__main__':
    main()
