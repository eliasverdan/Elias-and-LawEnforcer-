"""Referee check r7: the one-scale question for P1/P2's far valley. At each declared bidoublet mass, compare
  - D5's depth at mu* = e^{t_D5} (own radial along D5 with M2 = mphi^2 u(t_D5)), with
  - the mixed valley's depth evaluated at mu1 = e^{t1} (the scale where the full space goes flat, i.e. near the
    valley's own field and mass scale; own V_eff with the couplings at t1 and M2 = mphi^2 u(t1)), and
  - the same valley evaluated at mu* (P1/P2's one-scale treatment).
Each depth is V - V(0) at its own scale (the RG-improved comparison: each point at a scale near its own masses).
Starts for the valley: case (a)'s vacuum x_vac rescaled (0.5-2), (D5, light doublet) and (C4, light doublet) plane
directions (phi shares 0.3-0.6) at radii 1-5 mu1 (at mu1) or 10-80 mu* (at mu*), plus H-only C4/D5 points; own
L-BFGS-B. Reported: the deepest endpoint off D5's phi = 0 orbit, by type, and the two-scale GLOBAL verdict.
Usage: python r7_two_scale.py <kappa> <masses (absolute, comma separated)>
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
MASSES = [float(m_) for m_ in sys.argv[2].split(',') if m_]
T0 = time.time()


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


R = json.loads((W/'bd_run1.json').read_text(encoding='utf-8'))
st = R['T2'][f'{KAP:.6f}']
x_vac = np.array(st['a']['x_vac'])
SC_VAL = abs(st['a']['vacuum']['V'])          # the objective scale: case (a)'s vacuum depth
P6 = np.zeros((80, 80))
for B_ in range(72):
    Hm = RO.HB[B_].reshape(4, 2, 4, 2)
    P6[:72, B_] = RO.q_of(((Hm - Hm.transpose(2, 1, 0, 3))/2).reshape(8, 8))
PH = np.zeros((80, 80))
PH[:72, :72] = np.eye(72)
P10, Pphi = PH - P6, np.eye(80) - PH


def M2_of(mm):
    return mm[0]*P10 + mm[1]*P6 + mm[2]*Pphi


states = {}
for tag in ('t1', 'tD5'):
    f_ = SCR/f'bd_lam_{tag}_{KAP:.6f}.npz'
    Z = np.load(f_ if f_.exists() else SCR.parent/'bd_referee'/f'ref_lam_{tag}_{KAP:.6f}.npz')   # r9's rebuilt states
    yM, yD, _ = RO.couplings_of(Z['Y'])
    base = RO.Own(Z['lam'], yM, yD, Z['g'], float(Z['t']))
    states[tag] = dict(L=base.L, yM=yM, yD=yD, g=Z['g'], u=Z['m'], t=float(Z['t']), mu=float(np.exp(float(Z['t']))))
    del Z, base
mu1, mus = states['t1']['mu'], states['tD5']['mu']
log(f'kappa {KAP}: mu1 {mu1:.6f} (t1 {states["t1"]["t"]:.6f}, u(t1) {np.round(states["t1"]["u"], 6).tolist()}), mu* '
    f'{mus:.6e} (t_D5 {states["tD5"]["t"]:.6f}, u(t_D5) {np.round(states["tD5"]["u"], 6).tolist()}); |x_vac| = '
    f'{np.linalg.norm(x_vac):.5f} = {np.linalg.norm(x_vac)/mu1:.3f} mu1 = {np.linalg.norm(x_vac)/mus:.2f} mu*')


def pot(tag, mp):
    s_ = states[tag]
    return RO.Own(None, s_['yM'], s_['yD'], s_['g'], s_['t'], M2=M2_of(mp*s_['u']), L=s_['L'])


QD5 = RO.q_of(RS.unitH(RS.NAMED_H['D5']))
ND5 = np.concatenate([QD5, np.zeros(8)])/np.sqrt(2)
rng = np.random.default_rng(97)
dirs = [(f'xvac*{c}', c*x_vac, 'abs') for c in (0.5, 0.7, 1.0, 1.4, 2.0)]
for nm in ('D5', 'C4'):
    for sh in (0.3, 0.45, 0.6):
        dirs.append((f'{nm}+light sh{sh}', RS.mixed(nm, sh, rng, rot=False), 'unit'))
for nm in ('C4', 'C3', 'E', 'sextet'):
    dirs.append((f'{nm} (phi=0)', np.concatenate([RS.q_named(nm), np.zeros(8)]), 'unit'))
RADII = {'t1': [1.0, 2.0, 3.0, 5.0], 'tD5': [10.0, 20.0, 40.0, 80.0]}


def valley(tag, mp):
    p = pot(tag, mp)
    mu = states[tag]['mu']
    starts = []
    for nm, x, kind in dirs:
        if kind == 'abs':
            starts.append((nm, x))
        else:
            for r in RADII[tag]:
                starts.append((f'{nm} r{r:g}', r*mu*x))
    rows = []
    for nm, x0 in starts:
        V_, x_, nit_, gm_ = RS.polish(p, x0, SC_VAL, p.V0)
        c_ = RO.classify(x_)
        typ = RO.h_type(c_) + ('' if c_['phi_share'] < 1e-6 else '+phi')
        rows.append(dict(start=nm, depth=float(V_ - p.V0), type=typ, phi_share=c_['phi_share'], norm=c_['norm'],
                         norm_mu=c_['norm']/mu, wall=bool(c_['fermion_max_Y0']**2 > 0.98), gmax=gm_))
    off = [r_ for r_ in rows if r_['type'] != 'D5orb']
    best = min(off, key=lambda z: z['depth']) if off else None
    bytype = {}
    for r_ in rows:
        if r_['type'] not in bytype or r_['depth'] < bytype[r_['type']]['depth']:
            bytype[r_['type']] = r_
    return best, bytype, p


OUT = dict(kappa=KAP, rows=[])
for mp in MASSES:
    p5 = pot('tD5', mp)
    r5 = RS.radial(p5, ND5, mus)
    dD5 = r5['V'] - p5.V0
    p51 = pot('t1', mp)
    r51 = RS.radial(p51, ND5, mu1)
    b1, bt1, _ = valley('t1', mp)
    bs, bts, _ = valley('tD5', mp)
    verdict1 = 'D5 GLOBAL' if (b1 is None or b1['depth'] >= dD5) else 'NOT-GLOBAL'
    verdicts = 'D5 GLOBAL' if (bs is None or bs['depth'] >= dD5) else 'NOT-GLOBAL'
    log(f'mphi2 {mp:.5e}: D5 at mu*: rho {r5["s"]/np.sqrt(2):.6f} depth {dD5:+.4e} (interior {r5["interior"]}); '
        f'[D5 ray at mu1: rho {r51["s"]/np.sqrt(2):.5f} depth {r51["V"] - p51.V0:+.3e} interior {r51["interior"]}]')
    for lab, bb_, bt_, vv in (('mu1', b1, bt1, verdict1), ('mu*', bs, bts, verdicts)):
        log(f'   valley at {lab}: deepest off-D5 {bb_["type"]} depth {bb_["depth"]:+.4e} ({bb_["depth"]/abs(dD5):+.3e} |D5 '
            f'depth|) at |x| {bb_["norm"]:.4f} = {bb_["norm"]/mu1:.2f} mu1 = {bb_["norm"]/mus:.1f} mu*, phi share '
            f'{bb_["phi_share"]:.4f}, wall {bb_["wall"]} (from {bb_["start"]}) -> two-scale verdict {vv}' if lab == 'mu1'
            else f'   valley at {lab}: deepest off-D5 {bb_["type"]} depth {bb_["depth"]:+.4e} ({bb_["depth"]/abs(dD5):+.3e} '
            f'|D5 depth|) at |x| {bb_["norm"]:.4f} = {bb_["norm"]/mus:.1f} mu*, phi share {bb_["phi_share"]:.4f} '
            f'(from {bb_["start"]}) -> one-scale verdict {vv}')
        log('      by type: ' + '; '.join(f'{k_} {v_["depth"]:+.3e} @ {v_["norm"]:.3f}' for k_, v_ in sorted(bt_.items())))
    OUT['rows'].append(dict(mphi2=mp, D5_depth_mustar=dD5, D5_rho=r5['s']/np.sqrt(2), valley_mu1=b1, valley_mustar=bs,
                            two_scale=verdict1, one_scale=verdicts,
                            bytype_mu1={k_: v_['depth'] for k_, v_ in bt1.items()},
                            bytype_mustar={k_: v_['depth'] for k_, v_ in bts.items()}))
    (HERE/f'r7_two_scale_{KAP}.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
