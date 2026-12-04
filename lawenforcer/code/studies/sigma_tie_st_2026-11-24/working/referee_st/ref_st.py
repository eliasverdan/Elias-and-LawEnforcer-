"""Referee of Check ST: independent recomputation. Does NOT import st_run.py.

Usage: py -3.11 ref_st.py point <tag> <lA> <pF> <pS> <amp_factor>
       py -3.11 ref_st.py order <tag> <lA> <pF> <pS> <a> <y> <s> <seed> <nrand> <max_sec>

point: the boundary is built here, directly from glhr_lib's R.c0(lA, pF, pS, kAF, kAS, kFS) with the three cross
  terms sqrt(lA pF), sqrt(lA pS), sqrt(pF pS) (no q, no glhe_lib.LN, no glhe_lib.c0_L1, no gljn4_eng.c0_of), plus
  a * (my own completion of K1's four stored source entries). The fit (a, y, s) is solved here with scipy's hybr
  on the engine's three conditions (y_fit = y, s_fit = s, RG = 0), from amp_factor * K1's amplitude and K1's (y, s).
  The record is gljn2_eng.record2 (the engine's, read-only), which takes the boundary vector itself.
  glhe_lib.LN is set to a poison value (777) throughout, so that any hidden use of it would show.
order: extra random starts on the unit sphere (my seed) minimised at the GW coefficients of the given point.
Writes only to this folder (out/)."""
import hashlib, json, math, pathlib, sys, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
J1 = NOTES / 'gl_joint_nt_2026-11-10'; J2 = NOTES / 'gl_joint_nt2_2026-11-11'
J3 = NOTES / 'gl_joint_nt3_2026-11-11'; J4 = NOTES / 'gl_joint_nt4_2026-11-11'
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
for p in (J1 / 'working' / 'referee_gljn', J1 / 'gljn', J2 / 'gljn2', J2 / 'working' / 'referee_gljn2',
          J3 / 'working' / 'referee_gljn3', GLMF / 'glhe', J4 / 'gljn4'):
    sys.path.insert(0, str(p))
import numpy as np
from scipy.optimize import root
import glhe_lib as HE
R = HE.make_HR('191')
import gljn4_eng as E4
EN = E4.EN; E2 = E4.E2; gr = E4.gr; NN = HE.NN
assert E4.HE is HE and E2.HE is HE and EN.HE is HE
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)


def log(*a):
    print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True)


K1 = json.loads((J4 / 'gljn4' / 'out' / 'S2_c1_it1.json').read_text(encoding='utf-8'))
FB = K1['final_boundary']; F_IN = [float(x) for x in K1['f_in']]
SIG = int(json.load(open(GLMF / 'glhe' / 'out' / 'A.json'))['sig'])
# my own completion of the four source entries (tied sign +1): b125 = b84/2, b127 = b85 + b86, b128 = -b85, b136 = b93
src = np.array(FB['bhat_src'], float)
assert sorted(int(k) + NN for k in np.where(src != 0)[0]) == [84, 85, 86, 93]
BH = src.copy()
BH[125 - NN] = 0.5 * src[84 - NN]; BH[127 - NN] = src[85 - NN] + src[86 - NN]
BH[128 - NN] = -src[85 - NN]; BH[136 - NN] = src[93 - NN]
assert np.abs(BH - np.array(FB['bhat'], float)).max() < 1e-15, 'my completion differs from K1 stored bhat'
assert float(FB.get('t84', 1.0)) == 1.0 and float(FB.get('sign', 1.0)) == 1.0
A_K1, Y_K1, S_K1 = float(FB['a']), float(FB['y']), float(FB['s'])
HE.LN = 777.0                                  # poison: nothing below may depend on it


def c0_own(lA, pF, pS, a):
    c = np.array(R.c0(lA, pF, pS, math.sqrt(lA * pF), math.sqrt(lA * pS), math.sqrt(pF * pS)), float)
    assert len(c) == HE.KTOT
    c[NN:] = a * BH
    return c


def setting():
    EN.restore_setting(); st = EN.set_majorana(F_IN)
    assert abs(HE.LB - 1.5e15) < 1 and HE.ST is st
    return st


def resid(x, spec):
    a, y, s = (float(q) for q in x)
    r = HE.evaluate(R, c0_own(*spec, a), y, s, want_gw=False)
    if not r['adm']:
        return np.array([1e3, 1e3, 1e3])
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], SIG)
    return np.array([(lf['y'] - y), (lf['s'] - s) * 100.0, lf['RG']])


def solve(spec, fac):
    x0 = np.array([fac * A_K1, Y_K1, S_K1])
    sol = root(resid, x0, args=(spec,), method='hybr', options=dict(xtol=1e-13, factor=0.1))
    f = resid(sol.x, spec)
    return sol.x, f, sol


def point(tag, lA, pF, pS, fac):
    f = OUT / f'REF_{tag}.json'
    if f.exists():
        log(f.name, 'exists'); return
    spec = (lA, pF, pS); t0 = time.time(); setting()
    out = dict(tag=tag, spec=dict(lA=lA, pF=pF, pS=pS), amp_factor=fac, start=[fac * A_K1, Y_K1, S_K1],
               utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    x, fr, sol = solve(spec, fac)
    out['solve'] = dict(a=float(x[0]), y=float(x[1]), s=float(x[2]), resid=[float(q) for q in fr], nfev=int(sol.nfev),
                        success=bool(sol.success), msg=str(sol.message))
    log(f'{tag}: solve from a0 {fac * A_K1:.6f}: a {x[0]:.10f} y {x[1]:.10f} s {x[2]:.10f} resid {fr} nfev {sol.nfev} '
        f'[{time.time() - t0:.0f} s]')
    if np.abs(fr).max() > 1e-9:
        out['fail'] = 'no fit'; f.write_text(json.dumps(out, indent=1), encoding='utf-8'); return
    a, y, s = (float(q) for q in x)
    c0 = c0_own(lA, pF, pS, a)
    rec = E2.record2(R, c0, SIG, y, s, log=log)
    r = HE.evaluate(R, c0, y, s, want_gw=True)
    par = E4.run_parity(R, {}, c0, r, log, 'ref', sign=1.0)
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], SIG)
    d = rec.get('dk1') or {}; h = rec.get('hess') or {}; mj = rec.get('majorana') or {}
    out.update(Mh=rec.get('Mh'), Mh_dK1=rec.get('Mh_dK1'), k=rec.get('MWR_over_mR'),
               iv=(rec.get('iv_full') or {}).get('CW'), tb=float(lf['tb']), Enorm=float(lf['Enorm']),
               hess_low=h.get('lowest_nonzero'), nzero=h.get('nzero'), n_neg=h.get('n_neg'), M_i=mj.get('M'),
               long_lived=d.get('long_lived'), stability=d.get('stability'),
               flags=dict(F=bool(rec.get('N3_selfcons')), N1=bool(rec.get('N1')), N2_hess=bool(rec.get('N2_hess')),
                          N3=bool(rec.get('N3')), N4=bool(rec.get('N4')), parity_ok=bool(par['ok'])),
               window=rec.get('N3_window'), setting=rec.get('setting'), Lb=rec.get('Lb'), LN_poison=HE.LN,
               sec=round(time.time() - t0, 1))
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    log(f"=== {tag}: lA {lA} pF {pF} pS {pS}: a {a:.8f} y {y:.8f} s {s:.8f} M_h(dK1) {out['Mh_dK1']} k {out['k']} "
        f"(iv) {out['iv']} hess {out['hess_low']} flags {out['flags']} [{out['sec']} s]")
    EN.restore_setting()


def order(tag, lA, pF, pS, a, y, s, seed, nrand, max_sec):
    f = OUT / f'REFORDER_{tag}.json'
    setting(); t0 = time.time()
    c0 = c0_own(lA, pF, pS, a)
    r = HE.evaluate(R, c0, y, s, want_gw=True)
    ce = np.asarray(r['gw']['c_e']); fv = gr.FastVS(R.S, ce); C = R.S.C
    vD5 = float(fv.val_grad(R.S.nD5[None, :])[0][0]); vL = float(fv.val_grad(R.S.sp['D5_L'][None, :])[0][0])
    log(f'{tag}: V(D5) {vD5:+.3e} V(mirror) {vL:+.3e} mu_e {r["gw"]["mu_e"]:.6e}')
    rng = np.random.default_rng(seed); rows = []
    for j in range(nrand):
        if time.time() - t0 > max_sec:
            break
        x0 = rng.normal(size=C.n); x0 /= np.linalg.norm(x0); t1 = time.time()
        v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=1e-14)[0]
        info = gr.orbit_info_S(R.S, x)
        rows.append(dict(j=j, value=float(v), isD5=bool(gr.is_D5_S(info)), normR=info['normR'], normL=info['normL'],
                         normP=info['normP'], normS=info['normS'], stab=info['stab'], sec=round(time.time() - t1, 1)))
        log(f"  [{j}] V {v:+.6e} D5 {rows[-1]['isD5']} |R| {info['normR']:.4f} |L| {info['normL']:.4f} |P| "
            f"{info['normP']:.4f} |S| {info['normS']:.4f} stab {info['stab']} [{rows[-1]['sec']:.0f} s]")
        f.write_text(json.dumps(dict(tag=tag, seed=seed, V_D5=vD5, V_D5L=vL, rows=rows,
                                     sec=round(time.time() - t0, 1)), indent=1), encoding='utf-8')
    log(f"=== {tag}: {len(rows)} starts; lowest {min(z['value'] for z in rows):+.3e}; below -1e-9: "
        f"{sum(z['value'] < -1e-9 for z in rows)} [{time.time() - t0:.0f} s]")
    EN.restore_setting()


if __name__ == '__main__':
    if sys.argv[1] == 'point':
        point(sys.argv[2], *(float(q) for q in sys.argv[3:7]))
    elif sys.argv[1] == 'order':
        a = [float(q) for q in sys.argv[3:9]]
        order(sys.argv[2], *a, int(sys.argv[9]), int(sys.argv[10]), float(sys.argv[11]))
