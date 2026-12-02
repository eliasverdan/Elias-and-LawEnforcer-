"""Referee W4, items 1 and 3: poles from the referee's own induced forms (r1) and tree forms (r2), the frozen N1c rule,
the D3 correction, the cutoff variants, the tuning margins and F_bad (seed 4, same sampling as w4_induced.py).
The pole positions s_1 = m^2/M^2 at unit L are normalisation-free; they are computed (a) from rest-frame pencils
det(A + s D) built from the referee's matrices and (b) from closed forms, and both are compared with W4's closed forms."""
import sys, json, math
import numpy as np
from scipy.linalg import eig
sys.stdout.reconfigure(encoding='utf-8')
PI = math.pi
r1 = json.load(open('r1_loop_output.json')); r2 = json.load(open('r2_tree_output.json'))
ZS = r1['modes']['axial_Z_S']                       # induced, S^d field, 3 families, unit L
Zc = r1['modes']['mixed_V+']['trace_rest']          # induced, V+ trace (normalised mode)
Zt = float(np.mean(r1['modes']['mixed_V-']['anti_rest']))
kc = r1['modes']['kappa_c']
print(f'referee induced coefficients (3 families, unit L): axial Z_S = {ZS:.6f}; V+ trace {Zc:.6f}; V- antisym {Zt:.6f}; compact {kc:.6f}')


# ---------------------------------------------------------------- pencils (rest frame), referee matrices
def pencil_roots(A, D):
    ev, vec = eig(A, -D)
    outl = []
    for k in range(len(ev)):
        s = ev[k]
        if not np.isfinite(s) or abs(s) > 1e8:
            continue
        v = np.real(vec[:, k]); v /= np.linalg.norm(v)
        outl.append((float(np.real(s)), float(v @ D @ v)))
    return sorted(outl)


def axial_pencil(t1=0., t2=0.):
    A = -6 * (1 + 8 * (t1 - t2)) * np.diag([1., -1, -1, -1])       # tree (r2 closed form, checked there)
    D = ZS * np.diag([0., 1, 1, 1])                                   # rest frame: Pi_ii = Z w^2 on spatial S^i
    keep = [1, 2, 3]                                                  # S^0 is auxiliary (no w^2 term)
    return pencil_roots(A[np.ix_(keep, keep)], D[np.ix_(keep, keep)])


def vp_pencil(f2=0.):
    return pencil_roots(np.array([[3 - f2 / 4]]), np.array([[Zc]]))


def vm_pencil(tV=0., f2=0.):
    Lt = 1 + 8 * tV - f2 / 4
    A = np.diag([Lt] * 3 + [-Lt] * 3)                                 # electric (0i) then magnetic (ij), r2 closed form
    return pencil_roots(A, Zt * np.eye(6))


# closed forms implied by the referee's numbers, and W4's
ref_cf = {'axial': lambda t1=0, t2=0: -6 * (1 + 8 * (t1 - t2)) / ZS,
          'V+': lambda f2=0: -(3 - f2 / 4) / Zc,
          'V-': lambda tV=0, f2=0: -(1 + 8 * tV - f2 / 4) / Zt}
w4_cf = {'axial': lambda t1=0, t2=0: -(8 / 3) * PI ** 2 * (1 + 8 * (t1 - t2)),
         'V+': lambda f2=0: -2 * PI ** 2 * (1 - f2 / 12),
         'V-': lambda tV=0, f2=0: -4 * PI ** 2 * (1 + 8 * tV - f2 / 4)}
print('\npoles at unit L (s_1 = m^2/M^2), referee pencil vs referee closed form vs W4:')
for lab, pr, cf, w4 in (('axial t=0', axial_pencil(), ref_cf['axial'](), w4_cf['axial']()),
                         ('V+ f2=0', vp_pencil(0), ref_cf['V+'](0), w4_cf['V+'](0)),
                         ('V+ f2=2', vp_pencil(2), ref_cf['V+'](2), w4_cf['V+'](2)),
                         ('V- f2=0', vm_pencil(0, 0), ref_cf['V-'](0, 0), w4_cf['V-'](0, 0)),
                         ('V- f2=2', vm_pencil(0, 2), ref_cf['V-'](0, 2), w4_cf['V-'](0, 2))):
    print(f'   {lab:10s}: pencil {[(round(s, 5), "tachyon" if s < 0 else ("healthy" if sl > 0 else "ghost")) for s, sl in pr]};'
          f' closed {cf:+.5f}; W4 {w4:+.5f}; ratio W4/referee {w4 / cf:.6f}')
print(f'   referee closed forms: axial -(4/3) pi^2 (1 + 8(t1-t2)) = {-(4 / 3) * PI ** 2:.5f}; V+ -pi^2 (1 - f^2/12) = {-PI ** 2:.5f}; '
      f'V- -/+ 2 pi^2 (1 + 8 tV - f^2/4) = {-2 * PI ** 2:.5f}')
for t1, t2 in ((0.3, -0.1), (-0.5, 0.2)):
    print(f'   axial check t1={t1}, t2={t2}: pencil {axial_pencil(t1, t2)[0][0]:+.5f}, closed {-(4 / 3) * PI ** 2 * (1 + 8 * (t1 - t2)):+.5f}')

# ---------------------------------------------------------------- N1c, frozen rule
def g_frozen(c): return math.exp(c - 1)
def g_exact(c): return math.exp(c - 1) if c <= 1 else c
# exact maximum of y (log(1/y) + c) on (0, 1): numerical check of D3
ys = np.linspace(1e-6, 1, 200001)
for c in (0., 1., 2.):
    print(f'D3 check: max_y y(log(1/y)+{c:.0f}) on (0,1] = {np.max(ys * (np.log(1 / ys) + c)):.6f}; e^(c-1) = {math.exp(c - 1):.6f}; exact formula {g_exact(c):.6f}')
MP = math.sqrt(8 * PI)
cut = {'M': 1.0, 'species M_P/sqrt340': MP / math.sqrt(340), 'M_P': MP}
par = {'reference': (3., 2.), 'central': (1., 0.)}
thr = {(pk, ck): (r * lam ** 2 * g_frozen(c), r * lam ** 2 * g_exact(c)) for pk, (r, c) in par.items() for ck, lam in cut.items()}
f2g = np.linspace(0, 2, 2001)
modes_ref = {'axial (x3)': abs(ref_cf['axial']()), 'V+ trace': min(abs(ref_cf['V+'](f)) for f in f2g),
             'V- tensor (x3 tachyon)': min(abs(ref_cf['V-'](0, f)) for f in f2g)}
modes_w4 = {'axial (x3)': abs(w4_cf['axial']()), 'V+ trace': min(abs(w4_cf['V+'](f)) for f in f2g),
            'V- tensor (x3 tachyon)': min(abs(w4_cf['V-'](0, f)) for f in f2g)}
print('\nPalatini-point min |s_1| over f^2 in [0,2]: referee', {k: round(v, 4) for k, v in modes_ref.items()},
      '; W4', {k: round(v, 4) for k, v in modes_w4.items()})
ref10, cen10 = 10 * thr[('reference', 'M')][0], 10 * thr[('central', 'M')][0]
def verdict(smin):
    return 'NATURAL-AUXILIARY' if smin >= ref10 else ('NATURAL-CENTRAL' if smin >= cen10 else 'UNNATURAL')
smin_r, smin_w = min(modes_ref.values()), min(modes_w4.values())
print(f'10 x thresholds (frozen): reference {ref10:.3f}, central {cen10:.3f};  exact reference x10 {10 * thr[("reference", "M")][1]:.3f}')
print(f'verdict: referee smin {smin_r:.4f} -> {verdict(smin_r)};  W4 smin {smin_w:.4f} -> {verdict(smin_w)}')
print('\nthresholds |s_1| (frozen [exact]):')
for (pk, ck), (tf, te) in thr.items():
    inside = [k for k, v in modes_ref.items() if v <= tf]
    print(f'   {pk:9s} Lambda = {ck:20s}: {tf:9.4f} [{te:9.4f}]   referee Palatini-point modes inside the EFT (frozen): {inside}')
# tuning margins: fraction of the Palatini value that a coefficient must cancel for a bad pole inside the EFT
print('\ncancellation needed for a tachyon inside the EFT at Lambda = M (fraction of the mode\'s Palatini-point |s_1| still allowed):')
for lab, v in modes_ref.items():
    print(f'   {lab:24s} |s_1| = {v:8.4f}: central {thr[("central", "M")][0] / v * 100:6.2f} %, reference frozen {thr[("reference", "M")][0] / v * 100:6.1f} %, '
          f'reference exact {thr[("reference", "M")][1] / v * 100:6.1f} %   (W4: {thr[("central", "M")][0] / modes_w4[lab] * 100:.2f} %, {thr[("reference", "M")][0] / modes_w4[lab] * 100:.0f} %)')
# f^2 at which the V+ tachyon enters
for pk in ('central', 'reference'):
    for gi, gname in ((0, 'frozen'), (1, 'exact')):
        tthr = thr[(pk, 'M')][gi]
        f2c = 12 * (1 - tthr / PI ** 2)
        print(f'   V+ trace tachyon inside the EFT ({pk}, {gname} g) for f^2/M^2 >= {f2c:.3f}  (W4 closed form: {12 * (1 - tthr / (2 * PI ** 2)):.3f})')
tthr = thr[('central', 'M_P')][0]
print(f'   at Lambda = M_P with central parameters (threshold {tthr:.3f}): V+ tachyon inside for f^2 >= {12 * (1 - tthr / PI ** 2):.3f};'
      f' axial needs |1 + 8(t1-t2)| <= {tthr / ((4 / 3) * PI ** 2):.3f}; V- needs |1 + 8 tV - f^2/4| <= {tthr / (2 * PI ** 2):.3f}')
# masses as W4 quotes them
print('\nmasses |m| = M sqrt(|s_1|/L) at the Palatini point (referee):')
for lab, v in list(modes_ref.items()) + [('V+ trace f2=0', abs(ref_cf['V+'](0))), ('V- f2=0', abs(ref_cf['V-'](0, 0)))]:
    print(f'   {lab:24s}: L=1 {math.sqrt(v):.2f} M, L=5 {math.sqrt(v / 5):.2f} M, L=10 {math.sqrt(v / 10):.2f} M')

# ---------------------------------------------------------------- F_bad (seed 4, as w4_induced.py)
rs = np.random.default_rng(4); NS = 20000
X = np.column_stack([rs.uniform(-2, 2, (NS, 4)), rs.uniform(0, 2, NS)])
t1, t2, t3, tV, f2 = X.T
def fbad(cf, lim):
    sa = cf['axial'](t1, t2); sp_ = cf['V+'](f2); sm = cf['V-'](tV, f2)
    bad = ((sa < 0) & (np.abs(sa) <= lim)) | ((sp_ < 0) & (np.abs(sp_) <= lim)) | (np.abs(sm) <= lim)   # V-: one triplet is always tachyonic
    return bad.mean()
for name, cf in (('referee', ref_cf), ('W4 closed forms', w4_cf)):
    print(f'F_bad {name:16s}: reference frozen {fbad(cf, thr[("reference", "M")][0]):.4f}, reference exact {fbad(cf, thr[("reference", "M")][1]):.4f}, '
          f'central {fbad(cf, thr[("central", "M")][0]):.4f}')
print('(W4 run 4 reported 0.0219 / 0.0155 / 0.0009)')
json.dump(dict(ZS=ZS, Zc=Zc, Zt=Zt, kc=kc, modes_ref=modes_ref, modes_w4=modes_w4, verdict_ref=verdict(smin_r),
               thresholds={f'{a}|{b}': v for (a, b), v in thr.items()}), open('r3_poles_output.json', 'w'), indent=1)
print('done')
