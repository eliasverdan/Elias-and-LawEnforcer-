"""Pattern screens for the frontier survey (31 Oct 2026). Exploratory, unrefereed. [C]

Every quantity is the record's depth test (../depth): the exact linear tables of fast_scan.conds give
  W  ITER_05 window (i)-(iii) and Q > 0,   O  0 < Ku < Kd,   R  Ku^2 < 4 Q min(du, dunit) and d_eff > 0,
in units b = 1, for a coupling vector c over the channels CH. Passers are then checked with depth_scan.evaluate
(true Phi-sphere minimum, boundedness B on the 80-sphere, tuned global minimum G; multi-start, not proved).

Families (each is a "principled" weighting class named in REPORT.txt):
 F1  membership (two-valued): c_r = c_in f_r + c_out (1 - f_r), f_r from membership.json (algebra.py, A5).
 F2  chains of subalgebras ps < h1 < ... < u(16): one weight per stratum; monotone and general profiles.
 F3  functions of the PS quadratic Casimir: c_r = f(C2(r)), C2 in {0, 2, 4, 6}; three singlet treatments.
 F4  weighted-Casimir towers: c_r = F(h_r), h_r = alpha C4(r) + beta (CL(r) + CR(r)), F = s/(delta + h)
     (string/WZW and KK-like towers; WZW: alpha = 1/(k4+4), beta = 1/(k2+2)) and F = s (delta + h) (Casimir-rising).
 F5  near-uniform with gauge splitting: c_r = a/(1 + eps C2(r)) (a flavour-blind hidden sector, SU(16)_V broken
     only by the PS gauge interactions); Sm in su(16) gets a; Sp = 0 or a.
 F6  two-sector vector-like hidden sector (flavour SU(8)_L x SU(8)_R): LL class l, RR class a, LR class
     xi sqrt(a l) with xi <= 1 (Cauchy-Schwarz on a positive measure), times 1/(1 + eps C2); singlets free.
Usage: python screens.py  -> screens_output.txt
"""
import os, sys, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'depth'))
from fast_scan import conds, CH
from depth_scan import evaluate

MEM = json.load(open(os.path.join(HERE, 'membership.json')))
CAS = MEM['casimir']
C4 = dict(L15=4, L3=0, L153=4, R15=4, R3=0, R153=4, X6=2.5, X10=4.5, Sm=0, Sp=0)
CL = dict(L15=0, L3=2, L153=2, R15=0, R3=0, R153=0, X6=0.75, X10=0.75, Sm=0, Sp=0)
CR = dict(L15=0, L3=0, L153=0, R15=0, R3=2, R153=2, X6=0.75, X10=0.75, Sm=0, Sp=0)
for k in CH:
    assert abs(C4[k] + CL[k] + CR[k] - CAS[k]) < 1e-9, k
IX = {k: i for i, k in enumerate(CH)}
OUT = []
def pr(*a):
    s = ' '.join(str(x) for x in a); OUT.append(s); print(s, flush=True)

def passmask(C):
    W, O, R, ratio, q = conds(C)
    return W, O, R, ratio

def summarise(name, C, extra=None, nverify=4, rng=None, keys=None):
    W, O, R, ratio = passmask(C)
    m = W & O & R
    res = dict(family=name, N=int(len(C)), W=int(W.sum()), WO=int((W & O).sum()), WOR=int(m.sum()))
    if (W & O).any():
        res['min_ratio_on_WO'] = round(float(np.nanmin(np.where(W & O, ratio, np.nan))), 4)
    pr(json.dumps(res))
    if m.any() and rng is not None:
        idx = np.where(m)[0]
        pick = idx[np.linspace(0, len(idx)-1, min(nverify, len(idx))).astype(int)]
        nB = nG = 0
        for i in pick:
            c = dict(zip(CH, C[i]))
            r = evaluate(c, rng)
            nB += bool(r.get('B')); nG += bool(r.get('G'))
            lab = {} if extra is None else {k: round(float(v[i]), 4) for k, v in extra.items()}
            pr('   verify', json.dumps(lab), json.dumps({k: round(float(v), 4) for k, v in c.items()}),
               'ratio', round(float(r.get('ratio', np.nan)), 4), 'R', r.get('R'), 'B', r.get('B'), 'G', r.get('G'))
        pr(f'   verified {len(pick)}: R&B {nB}, G {nG}')
    return m

def F1(rng):
    pr('\nF1 MEMBERSHIP PATTERNS (two-valued): c_r = c_in f_r + c_out (1 - f_r)')
    g = np.linspace(0, 3, 1201)
    ci, co = np.meshgrid(g, g, indexing='ij'); ci, co = ci.ravel(), co.ravel()
    for h, f in MEM['membership'].items():
        fv = np.array([min(max(f[k], 0.0), 1.0) for k in CH])
        C = ci[:, None]*fv[None, :] + co[:, None]*(1 - fv[None, :])
        m = summarise(f'F1 h={h}', C, dict(c_in=ci, c_out=co), rng=rng)
        if m.any():
            pr(f'   passers: c_in in [{ci[m].min():.4f},{ci[m].max():.4f}], c_out in [{co[m].min():.4f},{co[m].max():.4f}],'
               f' c_in > c_out in {np.mean(ci[m] > co[m]):.3f} of them')

CHAINS = {
    'ps<ps+u1^2<u8^2<u16': ['ps', 'ps+u1L+u1R', 'u8L+u8R'],
    'ps<su4^2su2^2<u8^2<u16': ['ps', 'su4L+su4R+su2L+su2R', 'u8L+u8R'],
    'ps<so10<so10+u1<u16': ['ps', 'so10', 'so10+u1'],
    'ps<so10<su16<u16': ['ps', 'so10', 'su16'],
    'ps<su4^2su2^2<u8^2<su16... (u8^2 then LR)': ['ps', 'su4L+su4R+su2L+su2R', 'u8L+u8R', 'su16'],
}
def strata(chain):
    fs = [np.array([min(max(MEM['membership'][h][k], 0.0), 1.0) for k in CH]) for h in chain]
    S = [fs[0]] + [fs[i] - fs[i-1] for i in range(1, len(fs))] + [1 - fs[-1]]
    return np.array(S)          # (nstrata, nch); rows sum to 1 per channel

def F2(rng):
    pr('\nF2 CHAINS OF SUBALGEBRAS: one weight per stratum (innermost first); random profiles, log-uniform 10^[-0.5,0.5]')
    for nm, ch in CHAINS.items():
        S = strata(ch); k = S.shape[0]
        n = 2_000_000
        w = 10**rng.uniform(-0.5, 0.5, size=(n, k))
        C = w @ S
        W, O, R, ratio = passmask(C)
        m = W & O & R
        d = np.diff(w, axis=1)
        inc = (d > 0).all(axis=1); dec = (d < 0).all(axis=1)
        pr(json.dumps(dict(chain=nm, strata=k, N=n, WOR=int(m.sum()), monotone_increasing_pass=int((m & inc).sum()),
                           monotone_decreasing_pass=int((m & dec).sum()),
                           n_inc=int(inc.sum()), n_dec=int(dec.sum()))))
        if m.any():
            # sign profile of the passers
            prof = {}
            for row in np.sign(d[m]).astype(int):
                key = ''.join('+' if x > 0 else '-' for x in row)
                prof[key] = prof.get(key, 0) + 1
            pr('   passer profiles (sign of w_{s+1} - w_s, inner to outer):', json.dumps(dict(sorted(prof.items(), key=lambda t: -t[1]))))
            idx = np.where(m)[0][:3]
            for i in idx:
                c = dict(zip(CH, C[i])); r = evaluate(c, rng)
                pr('   verify w =', np.round(w[i], 4).tolist(), 'ratio', round(float(r.get('ratio', np.nan)), 4),
                   'R', r.get('R'), 'B', r.get('B'), 'G', r.get('G'))

def cas_C(f0, f2, f4, f6, singlets):
    fmap = {0: f0, 2: f2, 4: f4, 6: f6}
    cols = []
    for k in CH:
        v = fmap[int(CAS[k])]
        if k in ('Sm', 'Sp'):
            if singlets == 'none': v = np.zeros_like(f2)
            elif singlets == 'Sp0' and k == 'Sp': v = np.zeros_like(f2)
        cols.append(v)
    return np.stack(cols, axis=1)

def F3(rng):
    pr('\nF3 FUNCTIONS OF THE PS QUADRATIC CASIMIR: c_r = f(C2(r)); random f values, log-uniform 10^[-0.5,0.5]')
    n = 3_000_000
    for singlets in ('f0', 'Sp0', 'none'):
        f = 10**rng.uniform(-0.5, 0.5, size=(n, 4))
        if singlets == 'none': f[:, 0] = 0
        C = cas_C(f[:, 0], f[:, 1], f[:, 2], f[:, 3], singlets)
        W, O, R, ratio = passmask(C)
        m = W & O & R
        f2, f4, f6 = f[:, 1], f[:, 2], f[:, 3]
        dec = (f2 > f4) & (f4 > f6); inc = (f2 < f4) & (f4 < f6)
        if singlets != 'none':
            dec &= f[:, 0] > f2; inc &= f[:, 0] < f2
        pr(json.dumps(dict(singlets=singlets, N=n, W=int(W.sum()), WOR=int(m.sum()),
                           pass_monotone_decreasing=int((m & dec).sum()), pass_monotone_increasing=int((m & inc).sum()),
                           n_dec=int(dec.sum()), n_inc=int(inc.sum()))))
        if m.any():
            prof = {}
            for a, b_, c_ in zip(f2[m], f4[m], f6[m]):
                key = ('f2>f4' if a > b_ else 'f2<f4') + (' f4>f6' if b_ > c_ else ' f4<f6')
                prof[key] = prof.get(key, 0) + 1
            pr('   passer profiles:', json.dumps(prof))
            pr('   passers: f6/f4 in [%.4f, %.4f], f2/f4 in [%.4f, %.4f]' % ((f6/f4)[m].min(), (f6/f4)[m].max(),
                                                                         (f2/f4)[m].min(), (f2/f4)[m].max()))
            if singlets != 'none':
                pr('   passers: f0 in [%.4f, %.4f]' % (f[m, 0].min(), f[m, 0].max()))
            idx = np.where(m)[0][:3]
            for i in idx:
                c = dict(zip(CH, C[i])); r = evaluate(c, rng)
                pr('   verify f =', np.round(f[i], 4).tolist(), 'ratio', round(float(r.get('ratio', np.nan)), 4),
                   'R', r.get('R'), 'B', r.get('B'), 'G', r.get('G'))

def F4(rng):
    pr('\nF4 WEIGHTED-CASIMIR TOWERS: h_r = alpha C4 + beta (CL + CR); F = s/(delta + h) (falling) or s (delta + h) (rising)')
    h4 = np.array([C4[k] for k in CH]); h2 = np.array([CL[k] + CR[k] for k in CH])
    th = np.linspace(0, np.pi/2, 46)
    de = np.logspace(-2, 1.5, 60)
    s = np.linspace(0.01, 8, 400)
    T, D, S = np.meshgrid(th, de, s, indexing='ij'); T, D, S = T.ravel(), D.ravel(), S.ravel()
    hr = np.cos(T)[:, None]*h4[None, :] + np.sin(T)[:, None]*h2[None, :]
    sing = np.array([k in ('Sm', 'Sp') for k in CH])
    for form in ('falling', 'rising'):
        for singlets in ('tower', 'none'):
            if form == 'falling':
                C = S[:, None]/(D[:, None] + hr)
            else:
                C = S[:, None]*(D[:, None] + hr)/(1 + D[:, None])
            if singlets == 'none':
                C[:, sing] = 0
            m = summarise(f'F4 {form} singlets={singlets}', C, dict(theta=T, delta=D, s=S), rng=rng)
            if m.any():
                pr('   passers: theta in [%.3f, %.3f] rad, delta in [%.4f, %.4f]' % (T[m].min(), T[m].max(), D[m].min(), D[m].max()))
    # explicit WZW levels (odd, strict K2): alpha = 1/(k4+4), beta = 1/(k2+2)
    pr('   explicit odd levels (k4, k2), F = s/(delta + h), singlets none:')
    rows = []
    for k4 in range(1, 26, 2):
        for k2 in range(1, 26, 2):
            hr = h4/(k4 + 4) + h2/(k2 + 2)
            D2, S2 = np.meshgrid(np.logspace(-2, 1.5, 300), np.linspace(0.01, 8, 1600), indexing='ij')
            D2, S2 = D2.ravel(), S2.ravel()
            C = S2[:, None]/(D2[:, None] + hr[None, :]); C[:, sing] = 0
            W, O, R, ratio = passmask(C)
            rows.append((k4, k2, int((W & O & R).sum()), int((W & O).sum())))
    tot = sum(r[2] for r in rows)
    pr('   ', json.dumps(dict(levels_scanned=len(rows), total_WOR=tot,
                               levels_with_WO=[(r[0], r[1]) for r in rows if r[3] > 0][:20])))

def F5(rng):
    pr('\nF5 NEAR-UNIFORM WITH GAUGE SPLITTING: c_r = a/(1 + eps C2(r)); Sm = a (in su(16)); Sp = 0 or a')
    a = np.linspace(0.5, 2.0, 3001); e = np.linspace(0, 1.0, 1001)
    A, E = np.meshgrid(a, e, indexing='ij'); A, E = A.ravel(), E.ravel()
    cas = np.array([CAS[k] for k in CH])
    for sp in ('Sp0', 'Spa', 'Sm0Sp0'):
        C = A[:, None]/(1 + E[:, None]*cas[None, :])
        if sp in ('Sp0', 'Sm0Sp0'): C[:, IX['Sp']] = 0
        if sp == 'Sm0Sp0': C[:, IX['Sm']] = 0
        m = summarise(f'F5 {sp}', C, dict(a=A, eps=E), rng=rng)
        if m.any():
            pr('   passers: a in [%.4f, %.4f], eps in [%.4f, %.4f]' % (A[m].min(), A[m].max(), E[m].min(), E[m].max()))

def F6(rng):
    pr('\nF6 TWO-SECTOR VECTOR-LIKE HIDDEN SECTOR: LL l, RR a, LR xi sqrt(a l) (xi <= 1), x 1/(1 + eps C2); singlets free')
    n = 4_000_000
    a = 10**rng.uniform(-0.5, 0.5, n); l = 10**rng.uniform(-0.5, 0.5, n)
    xi = rng.uniform(0, 1, n); eps = rng.uniform(0, 0.3, n)
    cm = rng.uniform(0, 1.5, n)*(rng.uniform(size=n) > 0.3)
    cp = rng.uniform(0, 1.5, n)*(rng.uniform(size=n) > 0.3)
    g = lambda c: 1/(1 + eps*c)
    cls = dict(L15='L', L3='L', L153='L', R15='R', R3='R', R153='R', X6='X', X10='X')
    C = np.zeros((n, len(CH)))
    for k in CH:
        if k == 'Sm': C[:, IX[k]] = cm
        elif k == 'Sp': C[:, IX[k]] = cp
        else:
            base = {'L': l, 'R': a, 'X': xi*np.sqrt(a*l)}[cls[k]]
            C[:, IX[k]] = base*g(CAS[k])
    m = summarise('F6 general', C, dict(a=a, l=l, xi=xi, eps=eps, cm=cm, cp=cp), rng=rng, nverify=6)
    if m.any():
        q = lambda v: (round(float(np.min(v[m])), 4), round(float(np.median(v[m])), 4), round(float(np.max(v[m])), 4))
        pr('   passers (min, median, max): a', q(a), 'l', q(l), 'l/a', q(l/a), 'xi', q(xi), 'eps', q(eps), 'cm', q(cm), 'cp', q(cp))
        eta = (C[:, IX['R15']] + C[:, IX['R3']]/2 - 1.5*C[:, IX['R153']])
        pr('   eta_eff = c1 + c3/2 - (3/2) c13 among passers (min, median, max):', q(eta))
        pr('   fraction of passers with l > a (LL stronger than RR):', round(float(np.mean(l[m] > a[m])), 4))
        pr('   fraction of passers with eps < 0.05:', round(float(np.mean(eps[m] < 0.05)), 4))
    # the equal-mass sub-case l = a (SU(16)_V up to eps): xi = 1 by flavour symmetry, Sm = a
    pr('   sub-case l = a, xi = 1, Sm = a (flavour SU(16)_V broken only by eps): this is F5.')

def main():
    rng = np.random.default_rng(20261031)
    t0 = time.time()
    pr('PATTERN SCREENS -- screens.py (31 Oct 2026) [C]; units b = 1; conditions from ../depth/fast_scan.conds')
    F1(rng); F2(rng); F3(rng); F4(rng); F5(rng); F6(rng)
    pr(f'\nrun time {time.time() - t0:.0f} s')
    with open(os.path.join(HERE, 'screens_output.txt'), 'w', newline='\n') as fh:
        fh.write('\n'.join(OUT) + '\n')

if __name__ == '__main__':
    main()
