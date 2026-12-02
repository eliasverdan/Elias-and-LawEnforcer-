"""Referee check r3: case (a) (classical scale invariance for H and phi) at one kappa, on the saved state at t1, with the
referee's own potential (r_own) and own searches (r_search):
  1. the (D5, light doublet) plane quantities Q, k, d, k^2 - 16 Q d from the run quartic;
  2. F(t1) = min R80 on the 80-sphere from ~1300 own starts (batched descent + L-BFGS-B polish of the 40 lowest), its
     minimiser against the stored flat direction x1, and the number of starts below -1e-10 (FIRST, A2);
  3. the GW point along x1 at mu1 (own radial scan) and the analytic radius from the own spectrum;
  4. the vacuum (own L-BFGS-B from the GW point) and its classification;
  5. GLOBAL at mu1 with N own arena starts (per-start L-BFGS-B), against V_vac.
Usage: python r3_case_a.py <kappa> <n_global> > r3_case_a_<kappa>_output.txt
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import json
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '3')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W.parents[1]/'vacuum_gw_2026-10'/'working'))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
sys.path.insert(0, str(HERE))
import r_own as RO  # noqa: E402
import r_search as RS  # noqa: E402

SCR = pathlib.Path(str(_REPO / "scratch/bd_tensors"))
KAP = float(sys.argv[1])
NG = int(sys.argv[2]) if len(sys.argv) > 2 else 400
T0 = time.time()
OUT = dict(kappa=KAP)


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def brief(c):
    return (f"phi share {c['phi_share']:.4f}, |x| {c['norm']:.5f}, H sv {c['H_sv']}, rank one {c.get('rank_one')}, "
            f"Schmidt delta {c.get('schmidt_delta', float('nan')):.1e}, colour {c.get('colour_marg')}, "
            f"sextet {c.get('sextet_frac', float('nan')):.2e}, phi in light R {c.get('phi_in_light_R', float('nan')):.6f}, "
            f"type {RO_type(c)}")


def RO_type(c):
    return RS_type(c)


def RS_type(c):
    t = RO.h_type(c) if c['phi_share'] < 1 - 1e-9 else 'pure-phi'
    return t + ('' if c['phi_share'] < 1e-6 else '+phi')


R = json.loads((W/'bd_run1.json').read_text(encoding='utf-8'))
st = R['T2'][f'{KAP:.6f}']
a = st['a']
Z = np.load(SCR/f'bd_lam_t1_{KAP:.6f}.npz')
lam, Y, g, t, x1 = Z['lam'], Z['Y'], Z['g'], float(Z['t']), Z['x1']
mu = float(np.exp(t))
yM, yD, res = RO.couplings_of(Y)
own = RO.Own(lam, yM, yD, g, t)
L = own.L
log(f'kappa {KAP}: t1 = {t:.10f} (stored {a["t1"]:.10f}), mu1 = {mu:.6f}; yM {yM:.6f} yD {yD:.6f} (form residual '
    f'{res:.0e}); nnz {L.nnz}')

# 1. the plane
QD5 = RO.q_of(RS.unitH(RS.NAMED_H['D5']))
XD5 = np.concatenate([QD5, np.zeros(8)])
Q = float(RS.quartic_batch(L, XD5[:, None])[0][0])
K = 0.5*np.einsum('ijab,a,b->ij', lam[72:, 72:, :72, :72], QD5, QD5)
wk, Uk = np.linalg.eigh(K)
e = np.concatenate([np.zeros(72), Uk[:, 0]])
d = float(RS.quartic_batch(L, e[:, None])[0][0])
pl = a['plane']
log(f'1. plane: Q {Q:.12e} (stored {pl["Q"]:.12e}); k {wk[0]:.12f} (x{int(np.sum(np.abs(wk - wk[0]) < 1e-9))}; stored '
    f'{pl["k"]:.12f}); k_hi {wk[-1]:.10f}; d {d:.12f} (stored {pl["d"]:.12f}); k^2 - 16Qd = {wk[0]**2 - 16*Q*d:+.3e} '
    f'(stored {pl["disc"]:+.3e})')
# the light doublet direction of the run portal = the light-R doublet of D5?
Pk = RO.Phi_of(Uk[:, 0])
U_, w_ = RO.light_R_dir(RO.H_of(QD5))
log(f'   the k eigenvector lies in the light-R doublet of D5: share {np.linalg.norm(Pk @ U_[:, 0])**2/np.linalg.norm(Pk)**2:.12f}')
OUT['plane'] = dict(Q=Q, k=float(wk[0]), k_hi=float(wk[-1]), d=d, disc=float(wk[0]**2 - 16*Q*d))

# 2. F(t1) on the 80-sphere
rng = np.random.default_rng(int(KAP*1e6) % 2**31)
ss = RS.sphere_starts(rng) + [('stored_x1', x1.copy())]
X0 = np.array([s_[1] for s_ in ss]).T
scale = max(abs(Q)/4, 1e-3)
Xd, Vd = RS.sphere_descend(L, X0.copy(), iters=500)
order = np.argsort(Vd)
pol = []
for i in order[:40]:
    Rv, x = RS.polish_sphere(L, Xd[:, i], scale)
    pol.append((Rv, ss[i][0], x))
pol.sort(key=lambda z: z[0])
Rb, nb, xb = pol[0]
nbelow = int(np.sum(Vd < -1e-10))
cb = RO.classify(xb)
log(f'2. sphere: {len(ss)} starts; descended min {Vd.min():+.3e}; {nbelow} endpoints below -1e-10 before polish; polished '
    f'min R {Rb:+.6e} from {nb} (stored F(t1) {a["F_t1"]:+.3e}, stored first.Rmin {a["first"]["Rmin"]:+.3e})')
log(f'   minimiser: {brief(cb)}; same orbit as the stored x1: {RS.same_orbit(xb, x1)}')
others = [(r_, n_) for r_, n_, x_ in pol[1:] if not RS.same_orbit(x_, xb)]
log(f'   lowest polished endpoint on another orbit: {others[0] if others else None}')
log(f'   stored x1: {brief(RO.classify(x1))}; R80(x1) own {RS.R80_and_grad(x1, L)[0]:+.3e}')
OUT['sphere'] = dict(n=len(ss), Rmin=Rb, n_below=nbelow, start=nb, cls=cb, same_orbit_x1=RS.same_orbit(xb, x1),
                     other=(None if not others else others[0]))

# 3. the GW point along x1
rd = RS.radial(own, x1, mu)
an = RS.gw_analytic(own, L, x1, mu, g)
log(f'3. radial along x1: s {rd["s"]:.10f} V {rd["V"]:+.10e} interior {rd["interior"]} d2 {rd["d2"]:+.4e} s_wall '
    f'{rd["s_wall"]:.4f} (stored s {a["radial"]["s"]:.10f} V {a["radial"]["V"]:+.10e})')
log(f'   analytic (own spectrum): Q {an["Q"]:+.3e} B {an["B"]:.10e} D {an["D"]:+.10e} s {an.get("s", float("nan")):.10f} '
    f'V {an.get("V", float("nan")):+.6e}; negative scalar eigenvalues {an["n_neg_scalar"]} (stored B {a["analytic"]["B"]:.10e}, '
    f's {a["analytic"]["s"]:.10f}, n_neg {a["analytic"]["n_neg_scalar"]})')
OUT['radial'] = rd
OUT['analytic'] = an

# 4. the vacuum
xg = rd['s']*x1/np.linalg.norm(x1)
Vv, xv, nit, gmax = RS.polish(own, xg, abs(rd['V']))
cv = RO.classify(xv)
xs = np.array(a['x_vac'])
log(f'4. vacuum (own L-BFGS-B from the GW point): V {Vv:+.10e} (stored {a["vacuum"]["V"]:+.10e}), {nit} iterations, '
    f'max|grad| {gmax:.1e}; moved {np.linalg.norm(xv - xg)/np.linalg.norm(xg):.4f}; same orbit as stored x_vac '
    f'{RS.same_orbit(xv, xs)}')
log(f'   {brief(cv)}')
OUT['vacuum'] = dict(V=Vv, cls=cv, same_orbit_stored=RS.same_orbit(xv, xs))

# 5. GLOBAL at mu1
s_vac = float(np.linalg.norm(xv))
starts = []
types = list(RS.NAMED_H)
for i in range(NG):
    r = s_vac*float(np.exp(rng.uniform(np.log(0.1), np.log(3.0))))
    kind = i % 5
    if kind == 0:
        z = rng.normal(size=80)
        u = z/np.linalg.norm(z)
        nm = 'gauss'
    elif kind in (1, 2):
        nm = types[rng.integers(len(types))]
        u = RS.mixed(nm, rng.uniform(0.05, 0.9), rng, heavy=(kind == 2 and rng.uniform() < 0.5))
        nm += '+phi'
    elif kind == 3:
        rk_ = rng.integers(1, 9)
        V_ = rng.normal(size=(8, rk_)) + 1j*rng.normal(size=(8, rk_))
        q = RO.q_of(V_ @ V_.T)
        z = rng.normal(size=8)
        sh = rng.uniform(0.0, 0.9)
        u = np.concatenate([np.sqrt(1 - sh)*q/np.linalg.norm(q), np.sqrt(sh)*z/np.linalg.norm(z)])
        nm = f'rank{rk_}+phi'
    else:
        u = RS.rotate(xv/np.linalg.norm(xv), rng) + 0.3*rng.normal(size=80)/np.sqrt(80)
        u /= np.linalg.norm(u)
        nm = 'vac-orbit+noise'
    starts.append((nm, r*u))
rows = []
for i, (nm, x0) in enumerate(starts):
    V_, x_, nit_, gm_ = RS.polish(own, x0, abs(Vv))
    c_ = RO.classify(x_)
    orb = RS.same_orbit(x_, xv)
    rows.append(dict(start=nm, V=float(V_), dV_rel=float((V_ - Vv)/abs(Vv)), orbit=orb, phi_share=c_['phi_share'],
                     norm=c_['norm'], type=RS_type(c_), wall=bool(c_['fermion_max_Y0']**2 > 0.98), gmax=gm_))
    if (i + 1) % 50 == 0:
        log(f'   GLOBAL: {i + 1}/{len(starts)} done')
bad = [r_ for r_ in rows if r_['V'] < Vv - 1e-9*abs(Vv) and (not r_['orbit'] or r_['wall'])]
on = sum(r_['orbit'] for r_ in rows)
below_on = [r_ for r_ in rows if r_['orbit'] and r_['V'] < Vv - 1e-9*abs(Vv)]
off = sorted([r_ for r_ in rows if not r_['orbit']], key=lambda z: z['V'])
log(f'5. GLOBAL at mu1: {len(rows)} own starts; {on} end on the vacuum orbit; bad {len(bad)}; on-orbit below V_vac '
    f'{len(below_on)}; min V over all {min(r_["V"] for r_ in rows):+.10e} (V_vac {Vv:+.10e})')
for r_ in off[:6]:
    log(f'   off-orbit: {r_}')
types_end = {}
for r_ in rows:
    k_ = (r_['type'], r_['orbit'])
    types_end[k_] = types_end.get(k_, 0) + 1
log(f'   endpoint types: {types_end}')
OUT['global'] = dict(n=len(rows), n_orbit=on, n_bad=len(bad), worst_bad=(min(bad, key=lambda z: z['V']) if bad else None),
                     best_off=(off[0] if off else None), types={f'{k_[0]}|{k_[1]}': v for k_, v in types_end.items()})
(HERE/f'r3_case_a_{KAP}.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
