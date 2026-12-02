"""Computation CB, main run (PROTOCOL_CB.txt, frozen 2026-11-22T10:33:11Z, prefix sha256 cc872ba8...df56;
FREEZE_WITNESS_CB.txt). This script asserts that prefix.

At one point k (0, 1, 3, 5) and the three scales mu in {mu_m, 2 mu_m, 4 mu_m}, with the record's one-loop running
(treatment (a)):
 1. Light state at mu, and the PlanePotential (V0 + heavy V1 + matching V2).
 2. One loop (V2 off): vacuum and tuning exactly as audit HA (ha_run.vacuum_and_tuning with ha_heavy.py's heavy
    subspaces), then formula (b) exactly as ha_run.formula_b.
 3. Two loops (V2 on):
    - the vacuum s0 from five-point cubic fits of V(s, 0) in x = s^2 (+-3 %, then +-0.5 %);
    - the tuning d^2V/dh^2 = 0 at (s0, 0) by ha_run's Richardson second difference (dh = 1e-3 s0), iterated with the
      vacuum;
    - formula (b) exactly as ha_run.formula_b: B_eff by the second difference in x (dx = 2e-3 x0); K_eff from the
      h-curvature at x0 +- dx; Lam_eff from the six-point fit at h = (0.01 ... 0.035) s0.
    Then lambda^(2) = 4 [Lam_eff - K_eff^2/(4 B_eff)] + dl_mf (formula (b); deviation D1 in DEVIATIONS_CB.txt).
 4. The breakdown of V2 into Martin's terms at the vacuum, and the stability of the Lam fit (dropping the first or the
    last h point).
Revision (22 Nov, before the first run): steps 2-3 now follow ha_run.formula_b and ha_run.vacuum_and_tuning exactly, as
PROTOCOL s.1.5 specifies. The earlier draft took B_eff from the cubic fit, which carries a ~1e-4 stencil bias.

EXPECTED OUTCOME (written before the first run; PROTOCOL_CB Q2-Q4):
 - V2 shifts B_eff at mu_m by +5 % to +40 % (either sign possible).
 - The scale spread of lambda^(2) under (a) is smaller than the one-loop spread (0.12-0.15), but above 0.02.
 - lambda^(2) at mu_m lies in [-0.18, -0.08].

Usage: py -3.11 cb_run.py <k>    Output: out/cb_<k>.json; stdout to cb_<k>_run<N>_output.txt.
"""
import hashlib
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import minimize_scalar

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
sys.path.insert(0, str(HERE))
MARK = b'----- marker: everything above this line is frozen -----'
OWN_PREFIX = 'cc872ba87ef9ecc88680daed6fd798051e32015c4cb866e77571c4385cbfdf56'
_b = (HERE.parent / 'PROTOCOL_CB.txt').read_bytes()
assert hashlib.sha256(_b[:_b.index(MARK)]).hexdigest() == OWN_PREFIX, 'PROTOCOL_CB prefix changed'
assert OWN_PREFIX in (HERE / 'FREEZE_WITNESS_CB.txt').read_text(encoding='utf-8')

import cb_couplings as CBc   # noqa: E402
import cb_lib as L   # noqa: E402

G = CBc.G
G.assert_frozen()
GLHS_DIR = CBc.GLHS_DIR
HSM_OUT = NOTES / 'higgs_meeting_point_2026-11-21' / 'working' / 'out'
(HERE / 'out').mkdir(exist_ok=True)
hs = G.HS(); S = hs.S; H = hs.H; C = hs.C
cp = CBc.Couplings(hs)
ev = G.Evaluator(hs)
SC = {}
for kk in range(3):
    d = json.load(open(GLHS_DIR.parent / 'glw' / 'glw_thr_out' / f'worker{kk}.json'))
    for cc in d['combos']:
        if cc['fit'] == 'F:0.8' and cc.get('sc'):
            SC[tuple(cc['case'])] = cc['sc']

PTS = {0: ('HSM_t0', 0.2, 1), 1: ('HSM_t0', 0.8, -1), 3: ('HSM_t1', 0.8, -1), 5: ('GLHS_B1_w1', 0.5, 1)}


def load(fn, src):
    setting = None; out = []
    for line in open(fn, encoding='utf-8'):
        r = json.loads(line)
        if r.get('kind') == 'setting':
            setting = r
        elif r.get('kind') == 'solution' and r.get('self_consistent'):
            out.append(dict(src=src, rec=r, setting=setting))
    return out


def pick(k):
    src, tb, sig = PTS[k]
    fn = {'HSM_t0': HSM_OUT / '1e-05H_mpsc_t0.jsonl', 'HSM_t1': HSM_OUT / '1e-05H_mpsc_t1.jsonl',
          'GLHS_B1_w1': GLHS_DIR / 'out' / 'B1_w1.jsonl'}[src]
    for s_ in load(fn, src):
        if abs(s_['rec']['tanb'] - tb) < 1e-6 and s_['rec']['sig'] == sig:
            return s_
    raise RuntimeError('point not found')


def setting_of(sol):
    rec = sol['rec']
    if sol['src'].startswith('HSM'):
        st_ = sol['setting']
        return G.Setting(st_['case'][0], st_['case'][1], mend=st_['mend'], g0=st_['g0'], yt=st_['yt'], yb=st_['yb'],
                         ytau=st_['ytau'], label=st_['setting']), float(rec.get('lN', st_['lN']))
    sc = SC[(1e-05, 'H')]
    return G.Setting(1e-05, 'H', mend=sc['mu_m'], g0={'4': sc['g4_match'], 'L': sc['gL_match'], 'R': sc['gL_match']},
                     yt=sc['yt_match'], label='mu_m'), 1e4


def light_at(c, rec):
    bl = hs.blocks(c)
    LS, u0 = G.light_from(hs, bl, np.array(rec['d'], float), rec['beta'], rec['y'], rec['s'])
    return LS, H.real_dir(LS['h']), LS['M4'][:2, 2:]


# ------------------------------------------------------------------------------------------- evaluation with a cache
_CACHE = {}


def Vc(P, s, h, two):
    key = (id(P), P.state, float(s), float(h), bool(two), float(P.mt2))
    if key not in _CACHE:
        _CACHE[key] = P.V(s, h, two)
    return _CACHE[key]


def set_vacuum(P, s0):
    P.set_vacuum(s0)
    P.state = getattr(P, 'state', 0) + 1


def d2h(P, s, dh, two):
    """ha_run.PlaneV.d2h: Richardson second difference of V in h at (s, 0)."""
    f0 = Vc(P, s, 0.0, two)

    def sd(e):
        return (Vc(P, s, e, two) - 2 * f0 + Vc(P, s, -e, two)) / (e * e)
    return (4 * sd(dh) - sd(2 * dh)) / 3


def vacuum_and_tuning_1(P, s_guess):
    """ha_run.vacuum_and_tuning (V2 off): s0 = argmin V(s, 0); m_t^2 -> m_t^2 - d2V/dh2(s0, 0); stop at 1e-10 s0^2."""
    a = P.v4
    s0 = s_guess
    P.mt2 = -(2 * a[2] + P.eE) * s0 * s0
    for it in range(30):
        res = minimize_scalar(lambda s: Vc(P, s, 0.0, False), bracket=(0.97 * s0, 1.03 * s0), method='brent', tol=1e-13,
                              options=dict(maxiter=500))
        s0 = float(res.x)
        d2 = d2h(P, s0, 1e-3 * s0, False)
        if abs(d2) < 1e-10 * s0 * s0:
            break
        P.mt2 -= d2
    return s0, d2, it + 1


class NoVacuum(Exception):
    pass


def vac_fit(P, s_guess, two, width, steps=12):
    """five-point cubic fit of V(s, 0) in x = s^2 over x_guess (1 +- width): the minimum x0. Re-centred while the
    minimum (a real stationary point with positive curvature) falls outside 80 % of the window; when the window holds no
    minimum, one window step downhill. Raises NoVacuum after `steps` steps (run 3: run 2's version returned the last
    window centre silently, which put 2 mu_m's 'vacuum' at a non-stationary point)."""
    xg = s_guess ** 2
    for _ in range(steps):
        xs = xg * (1 + width * np.array([-1.0, -0.5, 0.0, 0.5, 1.0]))
        vs = np.array([Vc(P, math.sqrt(x), 0.0, two) for x in xs])
        co = np.polyfit(xs - xg, vs, 3)
        roots = np.roots(np.polyder(co))
        roots = roots[np.abs(roots.imag) < 1e-12 * max(1.0, xg)].real
        roots = roots[np.polyval(np.polyder(co, 2), roots) > 0]
        if len(roots):
            dx = float(roots[np.argmin(np.abs(roots))])
            if abs(dx) <= 0.8 * width * xg:
                return math.sqrt(xg + dx)
            xg = xg + float(np.clip(dx, -width * xg, width * xg))
        else:
            slope = co[-2]                                # dV/dx at the window centre
            xg = xg - math.copysign(width * xg, slope)
        if xg <= 0:
            break
    raise NoVacuum(f'no minimum of V(s, 0) found from s = {s_guess:.6f} (width {width})')


SCAN = np.linspace(0.30, 1.40, 23)


def scan_vacuum(P, s_start):
    """coarse scan of V(s, 0) (two loops) at s = s_start x (0.30 ... 1.40, 23 points); the deepest interior local minimum,
    or None. Below 0.3 the declared doublet mass makes the doublets tachyonic (the region is not the D5 vacuum)."""
    ss = SCAN * s_start
    vs = np.array([Vc(P, s, 0.0, True) for s in ss])
    mins = [i for i in range(1, len(ss) - 1) if vs[i] < vs[i - 1] and vs[i] < vs[i + 1]]
    prof = [dict(s_over=float(f), V=float(v)) for f, v in zip(SCAN, vs)]
    if not mins:
        return None, prof
    i = min(mins, key=lambda j: vs[j])
    return float(ss[i]), prof


def vacuum_and_tuning_2(P, s_start):
    """two loops: the vacuum and the tuning iterated jointly, as ha_run.vacuum_and_tuning does at one loop (run 3; run 2
    tuned at a fixed vacuum and refitted the vacuum once at the end, leaving |d2V/dh2| up to 1e-3 there through K).
    Each round: the vacuum by a cubic fit (+-0.5 %, after one +-3 % fit at the start), then d2V/dh2 there by the
    Richardson second difference; stop when |d2V/dh2| < 1e-10 s0^2, else a Newton (then secant) step in m_t^2; at most
    eight rounds. Run 3: the start is the deepest minimum of a coarse scan (scan_vacuum), refined by a +-5 % fit; with no
    minimum in the scan, NoVacuum is raised."""
    s_scan, prof = scan_vacuum(P, s_start)
    if s_scan is None:
        raise NoVacuum('no interior minimum of V(s, 0) for s/s1 in [0.30, 1.40]: ' + json.dumps(prof))
    s0 = vac_fit(P, s_scan, True, 0.05)
    hist = [dict(it='scan', s0=s_scan, s0_over_s1=s_scan / s_start)]
    prev = None
    for it in range(8):
        try:
            s0 = vac_fit(P, s0, True, 0.005)
        except NoVacuum:                                  # run 4: re-scan at the current m_t^2 before giving up
            s_scan, prof = scan_vacuum(P, s_start)
            hist.append(dict(it=f'rescan {it}', mt2=P.mt2, s0=s_scan))
            if s_scan is None:
                raise NoVacuum(f'vacuum lost during the tuning at m_t^2 = {P.mt2:+.6e}: ' + json.dumps(prof))
            s0 = vac_fit(P, s_scan, True, 0.05)
            s0 = vac_fit(P, s0, True, 0.005)
        d2 = d2h(P, s0, 1e-3 * s0, True)
        hist.append(dict(it=it, s0=s0, mt2=P.mt2, d2=d2))
        if abs(d2) < 1e-10 * s0 * s0 or it == 7:            # the returned (s0, d2) belong to the final m_t^2
            break
        slope = 1.0
        if prev is not None and prev[0] != P.mt2:
            slope = (prev[1] - d2) / (prev[0] - P.mt2)
            if not (0.5 < slope < 2.0):
                slope = 1.0
        prev = (P.mt2, d2)
        P.mt2 -= d2 / slope
    return s0, d2, hist


TS = np.array([0.01, 0.015, 0.02, 0.025, 0.03, 0.035])


def formula_b(P, s0, two):
    """ha_run.formula_b, with V2 on or off."""
    x0 = s0 * s0; dx = 2e-3 * x0

    def Vx(x):
        return Vc(P, math.sqrt(x), 0.0, two)

    def m2h(x):
        return d2h(P, math.sqrt(x), 1e-3 * s0, two)
    B_eff = 0.5 * (Vx(x0 + dx) - 2 * Vx(x0) + Vx(x0 - dx)) / (dx * dx)
    K_eff = 0.5 * (m2h(x0 + dx) - m2h(x0 - dx)) / (2 * dx)
    ts = TS * s0
    f0 = Vc(P, s0, 0.0, two)
    yy = np.array([Vc(P, s0, t, two) - f0 for t in ts])
    X = np.vstack([ts ** 2, ts ** 4, ts ** 6]).T
    co, *_ = np.linalg.lstsq(X, yy, rcond=None)
    coF, *_ = np.linalg.lstsq(X[1:], yy[1:], rcond=None)
    coL, *_ = np.linalg.lstsq(X[:-1], yy[:-1], rcond=None)
    resid = float(np.linalg.norm(X @ co - yy) / abs(co[1] * ts[-1] ** 4))
    return dict(B_eff=float(B_eff), K_eff=float(K_eff), Lam_eff=float(co[1]), a2_fixed_s=float(co[0]),
                two_field_b=float(4 * (co[1] - K_eff * K_eff / (4 * B_eff))), Lam_drop_first=float(coF[1]),
                Lam_drop_last=float(coL[1]), fit_resid_rel=resid)


def scale_setup(rr, rec, st, fac):
    mu = st.mend * fac; tt = math.log(mu)
    c = np.array(rr['sd'].sol(tt), float); g, fam = hs.unpack(rr['su'].sol(tt))
    LS, r, E = light_at(c, rec)
    A_, B_, _ = S.cw_AB(c, g, fam); lamD = float(c @ S.vD5)
    v_ext = mu * math.exp(-(lamD + A_) / (2 * B_) - 0.25)
    dl_mf, _, _ = G.tree_multifield_E(hs, c, r, LS['lam'], hs.E_hess(E))
    return mu, c, g, fam, r, E, v_ext, dl_mf


def one_loop(P, s_guess, mu, dl_mf):
    set_vacuum(P, s_guess)                                 # heavy subspaces: independent of s0 (ha_heavy.set_heavy)
    s1, d2, nit = vacuum_and_tuning_1(P, s_guess)
    set_vacuum(P, s1)
    s1, d2, nit2 = vacuum_and_tuning_1(P, s1)
    fb = formula_b(P, s1, False)
    lam1 = fb['two_field_b'] + dl_mf
    Mh1, _ = G.Mh_of_at(lam1, mu)
    return dict(s0=s1, v_GeV=s1 * mu, mt2=P.mt2, d2_resid=d2, iterations=[nit, nit2], lam=lam1, Mh=Mh1, **fb)


def run(k):
    t0 = time.time()
    sol = pick(k); rec = sol['rec']; st, lN = setting_of(sol)
    rr = ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
    gw = rr['gw']
    print(f'CB point {k}: {sol["src"]} tb {rec["tanb"]} sig {rec["sig"]} mend {st.mend:.6e} conv {gw["conv"]}', flush=True)
    out = dict(k=k, src=sol['src'], mend=st.mend, conv=gw['conv'], stored=(rec.get('match') or {}).get('lam_mR'), scales=[])
    for fac in (1.0, 2.0, 4.0):
        mu, c, g, fam, r, E, v_ext, dl_mf = scale_setup(rr, rec, st, fac)
        t1 = time.time()
        P = L.PlanePotential(cp, c, g, fam, r, E, 0.0, two_loop=True)
        P.state = 0
        print(f'  mu {fac:g} mend: plane potential built ({time.time() - t1:.0f} s)', flush=True)
        one = one_loop(P, v_ext / mu, mu, dl_mf)
        print(f'    one loop: s0 {one["s0"]:.8f} B {one["B_eff"]:.6f} K {one["K_eff"]:.6f} Lam {one["Lam_eff"]:.6f}'
              f' -> lambda {one["lam"]:+.6f} (M_h {one["Mh"]}); d2 resid {one["d2_resid"]:.1e}  ({time.time() - t0:.0f} s)',
              flush=True)
        t2 = time.time()
        mt2_one = P.mt2
        size = dict(V0=P.V0(one['s0'], 0.0), V1=P.V1(one['s0'], 0.0), V2=P.V2g(one['s0'], 0.0))
        size['V2_over_V1'] = size['V2'] / size['V1']
        try:
            s2, d2, hist = vacuum_and_tuning_2(P, one['s0'])
        except NoVacuum as exc:
            P.mt2 = mt2_one
            row = dict(fac=fac, mu=mu, one=one, two=dict(vacuum=False, reason=str(exc)[:4000], lam=None),
                       size_at_one_loop_vacuum=size, dl_mf=dl_mf, v_ext_over_mu=v_ext / mu,
                       sec_two_loop=round(time.time() - t2, 1))
            out['scales'].append(row)
            print(f'    two loops: NO VACUUM ({str(exc)[:160]}...); at the one-loop vacuum V2/V1 = {size["V2_over_V1"]:+.3f}'
                  f'  ({time.time() - t0:.0f} s)', flush=True)
            (HERE / 'out' / f'cb_{k}.json').write_text(json.dumps(G.clean(out), indent=1), encoding='utf-8')
            _CACHE.clear()
            continue
        fb = formula_b(P, s2, True)
        lam2 = fb['two_field_b'] + dl_mf
        Mh2, _ = G.Mh_of_at(lam2, mu)
        v2, parts = P.V2(s2, 0.0, parts=True)
        two = dict(vacuum=True, s0=s2, s0_over_s1=s2 / one['s0'], v_GeV=s2 * mu, mt2=P.mt2, d2_resid=d2, tuning=hist,
                   lam=lam2, Mh=Mh2, **fb)
        row = dict(fac=fac, mu=mu, one=one, two=two, V2_parts_at_vacuum=parts, V2_at_vacuum=v2,
                   size_at_one_loop_vacuum=size, dl_mf=dl_mf, v_ext_over_mu=v_ext / mu,
                   sec_two_loop=round(time.time() - t2, 1))
        out['scales'].append(row)
        print(f'    two loops: s0 {s2:.8f} (x{s2 / one["s0"]:.4f}) B {fb["B_eff"]:.6f} K {fb["K_eff"]:.6f} Lam {fb["Lam_eff"]:.6f}'
              f' (drop first {fb["Lam_drop_first"]:.6f}, last {fb["Lam_drop_last"]:.6f}; fit resid {fb["fit_resid_rel"]:.1e})'
              f' -> lambda {lam2:+.6f} (M_h {Mh2}); d2 resid {d2:.1e}; V2/V1 at the one-loop vacuum {size["V2_over_V1"]:+.3f}',
              flush=True)
        print(f'    V2 at the vacuum {v2:+.6e}; parts ' + json.dumps({kk: (round(vv, 10) if isinstance(vv, float) else vv)
                                                                   for kk, vv in parts.items()}) +
              f'  ({time.time() - t0:.0f} s)', flush=True)
        (HERE / 'out' / f'cb_{k}.json').write_text(json.dumps(G.clean(out), indent=1), encoding='utf-8')
        _CACHE.clear()
    l2 = [r_['two']['lam'] for r_ in out['scales'] if r_['two'].get('lam') is not None]
    l1 = [r_['one']['lam'] for r_ in out['scales']]
    out['two_loop_vacuum_at_every_scale'] = bool(len(l2) == len(l1))
    out['spread_two'] = float(max(l2) - min(l2)) if len(l2) > 1 else None
    out['spread_one'] = float(max(l1) - min(l1))
    out['sec'] = round(time.time() - t0, 1)
    print(f'  summary: spread one loop {out["spread_one"]:.5f}; two loops {out["spread_two"]} over the scales with a vacuum;'
          f' two-loop vacuum at every scale: {out["two_loop_vacuum_at_every_scale"]}', flush=True)
    (HERE / 'out' / f'cb_{k}.json').write_text(json.dumps(G.clean(out), indent=1), encoding='utf-8')


if __name__ == '__main__':
    run(int(sys.argv[1]))
