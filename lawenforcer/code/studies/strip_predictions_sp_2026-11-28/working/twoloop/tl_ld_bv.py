"""Test TL: Check LD Part B, mode r1 (ld_bv.py, PROTOCOL_LD s.2.2) on TL_POINT. Changes against ld_bv.py: tl_target first;
r1 from out/ld_dir_<P>_bv<x>.json; the BV comparison rows from this test's outputs; scales from argv; output per scale
out/ld_bv_<P>_x<x>.json. Usage: TL_POINT=<p> py -3.11 tl_ld_bv.py <x> [<x> ...]"""
import json, math, pathlib, sys, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tl_target as T   # noqa: E402  (first)
sys.path.insert(0, str(T.NOTES / 'benchmark_check_bv_2026-11-22' / 'working'))
t0 = time.time()
import numpy as np   # noqa: E402
import bv_common as Bc   # noqa: E402
import bv_lib as BL   # noqa: E402
RF = Bc.RF


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def dl_mf_along(c, r, lam_h=None):
    Z = np.zeros((Bc.C.n, Bc.C.n))
    lam = float(r @ np.tensordot(c, Bc.hs.S.H_D5, axes=1) @ r) if lam_h is None else float(lam_h)
    dl, mn, chk = Bc.G.tree_multifield_E(Bc.hs, c, r, lam, Z)
    return float(dl), dict(heavy_min=float(mn), r_check=float(chk), lam_h_used=lam)


def bv_ref(x):
    f = T.OUT / f'bv_run_{T.POINT}_x{x:g}.json'
    if f.exists():
        return json.loads(f.read_text(encoding='utf-8'))['scales'][0]
    f = T.OUT / f'bv_btreat_{T.POINT}_x{x:g}.json'
    if f.exists():
        return dict(one=json.loads(f.read_text(encoding='utf-8'))['row']['one_loop'], two={})
    return dict(one={}, two={})


def run(xs):
    pt = Bc.point(1)
    below = RF.run_below(Bc.R, pt['r'], x_min=0.45) if min(xs) < 1 else None
    log(f'LD Part B {T.POINT}, mode r1: GW B {pt["r"]["gw"]["B"]:.9f}')
    for x in xs:
        out = dict(info=T.info(), code={'tl_ld_bv.py': T.sha(__file__)}, mode='r1', scales=[])
        fn = T.OUT / f'ld_bv_{T.POINT}_x{x:g}.json'
        D = json.loads((T.OUT / f'ld_dir_{T.POINT}_bv{x:g}.json').read_text(encoding='utf-8'))['bv']
        sc = Bc.at_scale(pt, x, below=below)
        mu = sc['mu']
        ref = bv_ref(x)
        rd = np.asarray(sc['rdir'], float)
        rv = np.asarray(D['r1'], float)
        ang = float(math.acos(min(1.0, abs(float(rv @ rd)))))
        dl, dinfo = dl_mf_along(sc['c'], rv, sc['lam_h'])
        dl_alt, _ = dl_mf_along(sc['c'], rv, None)
        t1 = time.time()
        P = Bc.CBL.PlanePotential(Bc.cp, sc['c'], sc['g'], sc['fam'], rv, np.zeros((2, 2), complex), 0.0, two_loop=True)
        P.state = 0
        log(f'x {x}: plane built ({time.time() - t1:.0f} s); angle to rdir {ang:.6f} rad; dl_mf {dl:+.6e} (along rdir '
            f'{sc["dl_mf"]:+.6e}; with r1\'s own Rayleigh quotient {dl_alt:+.6e})')
        one = BL.one_loop(P, Bc.v_ext_over_mu(sc), mu, dl, RF.mh_of)
        row = dict(x=x, mu=mu, angle_to_rdir=ang, dl_mf=dl, dl_mf_alt_lam=dl_alt, dl_mf_info=dinfo, dl_mf_bv=sc['dl_mf'],
                   one=one, one_mR_units=dict(s0=one['s0'] * x, mt2=one['mt2'] * x * x),
                   joint_X=dict(s=D.get('joint', {}).get('s'), mt2=D.get('joint', {}).get('mt2')),
                   bv_one={k: ref['one'].get(k) for k in ('lam', 'Mh', 's0', 'mt2', 'B_eff', 'K_eff', 'Lam_eff')})
        log(f'  one loop: s0 {one["s0"]:.8f} (BV {ref["one"].get("s0")}) m_t^2 {one["mt2"]:+.10f}; B {one["B_eff"]:.6f} '
            f'K {one["K_eff"]:.6f} Lam {one["Lam_eff"]:.6f} -> lambda {one["lam"]:+.8f} (BV {ref["one"].get("lam")}); M_h '
            f'{one["Mh"]:.4f} (BV {ref["one"].get("Mh")}); LD-C4: X joint s {D.get("joint", {}).get("s")} (x {x}: plane '
            f'{one["s0"] * x:.10f}), m_t^2 X {D.get("joint", {}).get("mt2")} (plane {one["mt2"] * x * x:.10f})')
        out['scales'].append(row)
        fn.write_text(json.dumps(Bc.clean(out), indent=1), encoding='utf-8')
        size = dict(V0=P.V0(one['s0'], 0.0), V1=P.V1(one['s0'], 0.0), V2=P.V2g(one['s0'], 0.0))
        size['V2_over_V1'] = size['V2'] / size['V1']
        row['size_at_one_loop_vacuum'] = size
        mt2_one = P.mt2
        try:
            s2, d2, hist = BL.vacuum_and_tuning_2(P, one['s0'])
            fb = BL.formula_b(P, s2, True)
            lam2 = fb['two_field_b'] + dl
            Mh2 = RF.mh_of(lam2, mu)[0]
            row['two'] = dict(vacuum=True, s0=s2, s0_over_s1=s2 / one['s0'], mt2=P.mt2, d2_resid=d2, tuning=hist,
                              lam=lam2, Mh=Mh2, **fb)
            log(f'  two loops (a): s0 {s2:.8f} (x{s2 / one["s0"]:.4f}) B {fb["B_eff"]:.6f} K {fb["K_eff"]:.6f} Lam '
                f'{fb["Lam_eff"]:.6f} (fit resid {fb["fit_resid_rel"]:.1e}) -> lambda {lam2:+.8f} (BV '
                f'{ref["two"].get("lam")}); M_h {Mh2:.4f} (BV {ref["two"].get("Mh")})  ({time.time() - t0:.0f} s)')
        except BL.NoVacuum as exc:
            P.mt2 = mt2_one
            row['two'] = dict(vacuum=False, reason=str(exc)[:3000], lam=None, Mh=None)
            log(f'  two loops (a): NO VACUUM ({str(exc)[:150]}...)  ({time.time() - t0:.0f} s)')
        row['bv_two'] = dict(lam=ref['two'].get('lam'), Mh=ref['two'].get('Mh'), s0=ref['two'].get('s0'))
        out['sec'] = round(time.time() - t0, 1)
        fn.write_text(json.dumps(Bc.clean(out), indent=1), encoding='utf-8')
        BL._CACHE.clear()
    Bc.EN.restore_setting()
    log('done')


if __name__ == '__main__':
    run([float(q) for q in sys.argv[1:]])
