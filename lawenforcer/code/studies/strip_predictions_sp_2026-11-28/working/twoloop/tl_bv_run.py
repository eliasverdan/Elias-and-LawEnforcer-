"""Test TL: Check BV's main run (bv_run.py, PROTOCOL_BV s.2.2-2.4) on the point TL_POINT, retargeted per PROTOCOL_TL s.2.
Changes against bv_run.py: tl_target first; output out/bv_run_<P>_x<x>.json per scale; scales from argv (the per-scale
procedure unchanged); optional 'one' flag = one loop only (used only to seed LD when time is short; marked in the file).
Usage: TL_POINT=<p> py -3.11 tl_bv_run.py <x> [<x> ...] [one]"""
import json, pathlib, sys, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tl_target as T   # noqa: E402  (first)
sys.path.insert(0, str(T.NOTES / 'benchmark_check_bv_2026-11-22' / 'working'))
import numpy as np   # noqa: E402
import bv_common as Bc   # noqa: E402
import bv_lib as BL   # noqa: E402
RF = Bc.RF


def run(xs, only_one):
    t0 = time.time()
    pt = Bc.point(1)
    below = RF.run_below(Bc.R, pt['r'], x_min=0.45) if min(xs) < 1 else None
    print(f'BV {T.POINT}: GW conv {pt["r"]["gw"]["conv"]}, B {pt["r"]["gw"]["B"]:.9f}, v {pt["r"]["gw"]["v"]:.6e}  '
          f'({time.time() - t0:.0f} s)', flush=True)
    for x in xs:
        out = dict(info=T.info(), only_one_loop=only_one, setup_sec=Bc.SETUP_SEC,
                   code={'tl_bv_run.py': T.sha(__file__), 'tl_target.py': T.sha(HERE / 'tl_target.py')}, scales=[])
        fn = T.OUT / f'bv_run_{T.POINT}_x{x:g}.json'
        sc = Bc.at_scale(pt, x, below=below)
        mu = sc['mu']
        t1 = time.time()
        P = Bc.CBL.PlanePotential(Bc.cp, sc['c'], sc['g'], sc['fam'], sc['rdir'], np.zeros((2, 2), complex), 0.0,
                                  two_loop=not only_one)
        P.state = 0
        rec = sc['record']
        print(f'  x {x}: plane built ({time.time() - t1:.0f} s); record: M_h(B held) {rec["Mh_B_held"]}, M_h(B(mu)) '
              f'{rec["Mh_B_mu"]}; lam (B held) {rec["lam_B_held"]:+.6f}, lam (B(mu)) {rec["lam_B_mu"]:+.6f}', flush=True)
        one = BL.one_loop(P, Bc.v_ext_over_mu(sc), mu, sc['dl_mf'], RF.mh_of)
        row = dict(x=x, mu=mu, record=rec, one=one, dl_mf=sc['dl_mf'], lam_h_tree=sc['lam_h'])
        if not only_one:
            size = dict(V0=P.V0(one['s0'], 0.0), V1=P.V1(one['s0'], 0.0), V2=P.V2g(one['s0'], 0.0))
            size['V2_over_V1'] = size['V2'] / size['V1']
            row['size_at_one_loop_vacuum'] = size
        print(f'    one loop (direct): s0 {one["s0"]:.8f} B {one["B_eff"]:.6f} K {one["K_eff"]:.6f} Lam {one["Lam_eff"]:.6f} '
              f'-> lambda {one["lam"]:+.6f} (M_h {one["Mh"]}); d2 resid {one["d2_resid"]:.1e}; V2/V1 at this vacuum '
              f'{row.get("size_at_one_loop_vacuum", {}).get("V2_over_V1")}  ({time.time() - t0:.0f} s)', flush=True)
        out['scales'].append(row)
        fn.write_text(json.dumps(Bc.clean(out), indent=1), encoding='utf-8')
        if not only_one:
            mt2_one = P.mt2
            try:
                s2, d2, hist = BL.vacuum_and_tuning_2(P, one['s0'])
                fb = BL.formula_b(P, s2, True)
                lam2 = fb['two_field_b'] + sc['dl_mf']
                Mh2 = RF.mh_of(lam2, mu)[0]
                v2, parts = P.V2(s2, 0.0, parts=True)
                row['two'] = dict(vacuum=True, s0=s2, s0_over_s1=s2 / one['s0'], mt2=P.mt2, d2_resid=d2, tuning=hist,
                                  lam=lam2, Mh=Mh2, V2_at_vacuum=v2, V2_parts=parts, **fb)
                print(f'    two loops (a): s0 {s2:.8f} (x{s2 / one["s0"]:.4f}) B {fb["B_eff"]:.6f} K {fb["K_eff"]:.6f} '
                      f'Lam {fb["Lam_eff"]:.6f} (fit resid {fb["fit_resid_rel"]:.1e}) -> lambda {lam2:+.6f} (M_h {Mh2}); '
                      f'd2 resid {d2:.1e}  ({time.time() - t0:.0f} s)', flush=True)
            except BL.NoVacuum as exc:
                P.mt2 = mt2_one
                row['two'] = dict(vacuum=False, reason=str(exc)[:3000], lam=None, Mh=None)
                print(f'    two loops (a): NO VACUUM ({str(exc)[:150]}...)  ({time.time() - t0:.0f} s)', flush=True)
        out['sec'] = round(time.time() - t0, 1)
        fn.write_text(json.dumps(Bc.clean(out), indent=1), encoding='utf-8')
        BL._CACHE.clear()
    Bc.EN.restore_setting()
    print(f'done ({time.time() - t0:.0f} s)', flush=True)


if __name__ == '__main__':
    a = sys.argv[1:]
    only = 'one' in a
    run([float(q) for q in a if q != 'one'], only)
