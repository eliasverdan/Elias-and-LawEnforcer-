"""Referee r3a: the referee's own one-loop pieces (r_indep.py) against the code's PotT1 (and PotT2 when the r4a tensors
exist), and the GW radius on the D5 ray from the referee's own spectrum against the stored analytic radius.

T1 at kappa in {1.033125, 1.07}: L = LS + kappa LX + t_D5 (P + kappa Q + kappa^2 R)/16pi^2 (saved tensors), mu = e^{t_D5}.
Points: D5, E, C4, the spread point and the sextet at rho*; two random q at |q| ~ rho*; one beyond the wall (the code
adds the wall there; the comparison subtracts the code's wall piece).
T2 at kappa_ref, if r4a's files exist: the same with the run tensors, g and yM.
Usage: python r3a_indep_compare.py
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import json
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '2')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
sys.path.insert(0, str(HERE))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
import gw_common as GC  # noqa: E402
import e2e_common as EC  # noqa: E402
import r_indep as I  # noqa: E402

T0 = time.time()
P16 = 16*np.pi**2
RUN = json.loads((W/'gw_run1.json').read_text(encoding='utf-8'))
REF = pathlib.Path(os.environ.get('REF_SCRATCH', str(_REPO / "scratch/gw_referee")))


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


log(f'basis: own natural basis vs record Hbasis, max |diff| {np.max(np.abs(I.BAS - EC.BS)):.1e}')
named = EC.named_points()
dirs = {k: EC.q_of_H(named[k]) for k in ('D5', 'E', 'C4_decuplet', 'spread', 'sextet')}
rng = np.random.default_rng(99)


def compare(tag, pot, L, mu2, g4, gR, yM, LP, rho):
    worst = 0.0
    pts = [(k, rho*v) for k, v in dirs.items()]
    for i in range(2):
        z = rng.normal(size=72)
        pts.append((f'random{i}', rho*np.sqrt(2)*z/np.linalg.norm(z)))
    z = rng.normal(size=72)
    pts.append(('beyond_wall', 1.2*z/(EC.YM*np.max(np.linalg.svd(EC.H_of(z), compute_uv=False)))))
    for name, q in pts:
        code_parts = {p[0]: p[1] for p in pot.parts(q)}
        code = sum(v for k, v in code_parts.items() if k != 'wall')
        own, op = I.veff(q, L, mu2, g4, gR, yM, LP, parts=True)
        rel = abs(own - code)/max(abs(code), 1e-300)
        worst = max(worst, rel)
        pr = {k: abs(op[k] - code_parts[k])/max(abs(code_parts[k]), 1e-300) for k in op}
        log(f'  {tag} {name:<12} code {code:+.12e} own {own:+.12e} rel {rel:.1e} | per piece max rel {max(pr.values()):.1e}')
    return worst


out = {}
M = GC.load_T1()
for kap in (1.033125, 1.07):
    r = RUN['T1'][f'{kap:.6f}']
    t = r['t_D5']
    L = np.array(M['LS'])
    L += kap*np.asarray(M['LX'])
    for n_, c_ in (('P', 1.0), ('Q', kap), ('R', kap*kap)):
        L += (t*c_/P16)*np.asarray(M[n_])
    mu = np.exp(t)
    pot = GC.PotT1(L, t)
    rho = r['radial']['rho']
    w = compare(f'T1 {kap}', pot, L, mu*mu, I.G_C, I.G_C, I.YM0, None, rho)
    Q, Bc, Dc, parts = I.ray_coeffs(EC.QD5, L, I.G_C, I.G_C, I.YM0, None)
    rho_own, lr2 = I.gw_radius(Q, Bc, Dc, mu)
    V_own = rho_own**4*(Q + Dc + Bc*lr2)
    an = r['analytic']
    log(f'  T1 {kap} D5 ray (own spectrum): Q {Q:+.3e}, B {Bc:.8e} (code {an["B"]:.8e}), D {Dc:.8e} (code {an["D"]:.8e}); '
        f'rho* {rho_own:.12f} (code numerical {rho:.12f}); V {V_own:+.6e} (code {r["radial"]["V"]:+.6e}); '
        f'ln(rho*/mu*) {np.log(rho_own/mu):.5f}')
    log(f'     B by piece: ' + ', '.join(f'{k} {v["B"]:+.5e} ({v["n_massive"]} massive, {v["n_neg"]} negative)' for k, v in parts.items()))
    log(f'     one-step slope 4R1 = {4*r["R1"]:.5f} vs 2B = {2*Bc:.5f} (GW identity dQ/dt = 2B at Q = 0)')
    # the slope of the one-step tensor at t = 0 versus the B of the t = 0 couplings (where Q != 0)
    out[str(kap)] = dict(worst_rel=w, B=Bc, D=Dc, rho=rho_own, V=V_own, parts=parts)
    del L, pot

# T2 at kappa_ref if the r4a tensors exist
for kap in (1.07, 1.101875, 1.005, 1.0075):
    f = REF/f'T2ref_{kap:.6f}.json'
    if not f.exists():
        log(f'T2 {kap}: r4a tensors not found (skipped)')
        continue
    meta = json.loads(f.read_text(encoding='utf-8'))
    L = np.load(REF/f'T2ref_{kap:.6f}_LH.npy')
    LP = np.load(REF/f'T2ref_{kap:.6f}_LP.npy')
    g = np.array(meta['g'])
    yM = meta['yM']
    t = meta['t_end']
    mu = np.exp(t)
    pot = GC.PotT2(L, LP, t, g, yM)
    r = RUN['T2'][f'{kap:.6f}']
    rho = r['radial']['rho']
    w = compare(f'T2 {kap}', pot, L, mu*mu, g[0], g[2], yM, LP, rho)
    Q, Bc, Dc, parts = I.ray_coeffs(EC.QD5, L, g[0], g[2], yM, LP)
    rho_own, lr2 = I.gw_radius(Q, Bc, Dc, mu)
    V_own = rho_own**4*(Q + Dc + Bc*lr2)
    an = r['analytic']
    log(f'  T2 {kap} D5 ray (own spectrum, referee flow): Q {Q:+.3e}, B {Bc:.8e} (code {an["B"]:.8e}), D {Dc:.8e} '
        f'(code {an["D"]:.8e}); rho* {rho_own:.10f} (code {rho:.10f}); V {V_own:+.6e} (code {r["radial"]["V"]:+.6e})')
    log(f'     B by piece: ' + ', '.join(f'{k} {v["B"]:+.5e} ({v["n_massive"]} massive, {v["n_neg"]} negative)' for k, v in parts.items()))
    log(f'     GW identity: instantaneous dQ/dt = 4 dR/dt = {4*meta["dRdt"]["D5"]:.8f} vs 2B (own) = {2*Bc:.8f}; '
        f'rel diff {(4*meta["dRdt"]["D5"] - 2*Bc)/(2*Bc):+.2e}')
    out[f'T2_{kap}'] = dict(worst_rel=w, B=Bc, D=Dc, rho=rho_own, V=V_own, parts=parts, dQdt=4*meta['dRdt']['D5'])
    del L, LP, pot
(HERE/'r3a_indep_compare_run1.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
log('done')
