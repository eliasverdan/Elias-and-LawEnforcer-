"""Check LD, Part B (PROTOCOL_LD s.2.2) and control LD-C1.

Check BV's bv_run procedure (computation CB's PlanePotential; BV's one_loop, vacuum_and_tuning_2 and formula (b);
bv_common's at_scale), with only the plane direction and the tree exchange changed.
 mode 'tree': x = 1, one loop only. The plane is along own_matching's rdir and dl_mf is as BV's (LD-C1).
 mode 'r1':   x = 0.5, 1, 2, one loop and two loops (a). The plane is along r1(x) from out/ld_dir.json, and dl_mf along
              r1 (glhs_lib.tree_multifield_E with BV's lam_h; J = V'''(n)[r, r, .] has no doublet component, so lam_h does
              not enter it. r1's own Rayleigh quotient is used beside it as a check).

EXPECTED OUTCOME (written before the first run; PROTOCOL_LD C1, C4, Q2-Q4):
 - tree: lambda -0.010601 and dl_mf as BV's at x = 1, to 1e-7 and 1e-12.
 - r1:
   - the plane's one-loop vacuum and tuning agree with X's joint ones in out/ld_dir.json (LD-C4);
   - at x = 1 the one-loop lambda lies within 1e-4 of -0.009788;
   - the one-loop M_h rises against BV's by 0.1-0.5 GeV at x = 1 and by 0.7-2.8 GeV at x = 2;
   - the two-loop (a) M_h at x = 2 is above 124.670 GeV;
   - there is a two-loop vacuum at every x.

Usage: py -3.11 ld_bv.py <tree|r1>    Output: out/ld_bv_<mode>.json; stdout to ld_bv_<mode>_run<N>_output.txt.
Results go to NOTE.md, not into this file.
"""
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
t0 = time.time()
import ld_common as LC   # noqa: E402
if str(LC.BVW) not in sys.path:
    sys.path.insert(0, str(LC.BVW))
import numpy as np   # noqa: E402
import bv_common as Bc   # noqa: E402  (Check BV, read-only)
import bv_lib as BL   # noqa: E402

RF = Bc.RF


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def dl_mf_along(c, r, lam_h=None):
    """the engine's tree exchange along r (zero E). lam_h None: r's tree Rayleigh quotient."""
    Z = np.zeros((Bc.C.n, Bc.C.n))
    lam = float(r @ np.tensordot(c, Bc.hs.S.H_D5, axes=1) @ r) if lam_h is None else float(lam_h)
    dl, mn, chk = Bc.G.tree_multifield_E(Bc.hs, c, r, lam, Z)
    return float(dl), dict(heavy_min=float(mn), r_check=float(chk), lam_h_used=lam)


def run(mode):
    pt = Bc.point(1)
    below = RF.run_below(Bc.R, pt['r'], x_min=0.45)
    bvr = LC.bv_rows()
    D = LC.load(LC.OUT / 'ld_dir.json') if mode == 'r1' else None
    xs = (1.0,) if mode == 'tree' else LC.BV_X
    out = dict(mode=mode, setup_sec=Bc.SETUP_SEC, scales=[],
               provenance=LC.provenance(__file__, HERE / 'ld_common.py', LC.BVW / 'bv_common.py', LC.BVW / 'bv_lib.py'))
    fn = LC.OUT / f'ld_bv_{mode}.json'
    log(f'LD Part B, mode {mode}: K1 GW B {pt["r"]["gw"]["B"]:.9f}')
    for x in xs:
        sc = Bc.at_scale(pt, x, below=below)
        mu = sc['mu']
        ref = bvr[round(x, 6)]
        rd = np.asarray(sc['rdir'], float)
        rv = rd if mode == 'tree' else np.asarray(D['bv'][LC.key(x)]['r1'], float)
        ang = float(math.acos(min(1.0, abs(float(rv @ rd)))))
        dl, dinfo = dl_mf_along(sc['c'], rv, sc['lam_h'])
        dl_alt, _ = dl_mf_along(sc['c'], rv, None)
        t1 = time.time()
        P = Bc.CBL.PlanePotential(Bc.cp, sc['c'], sc['g'], sc['fam'], rv, np.zeros((2, 2), complex), 0.0,
                                  two_loop=(mode == 'r1'))
        P.state = 0
        log(f'x {x}: plane built ({time.time() - t1:.0f} s); angle to rdir {ang:.6f} rad; dl_mf {dl:+.6e} (BV {sc["dl_mf"]:+.6e}; '
            f'with r\'s own Rayleigh quotient {dl_alt:+.6e})')
        one = BL.one_loop(P, Bc.v_ext_over_mu(sc), mu, dl, RF.mh_of)
        row = dict(x=x, mu=mu, angle_to_rdir=ang, dl_mf=dl, dl_mf_alt_lam=dl_alt, dl_mf_info=dinfo, dl_mf_bv=sc['dl_mf'],
                   one=one, one_mR_units=dict(s0=one['s0'] * x, mt2=one['mt2'] * x * x),
                   bv_one=dict(lam=ref['one']['lam'], Mh=ref['one']['Mh'], s0=ref['one']['s0'], mt2=ref['one']['mt2'],
                               two_field_b=ref['one']['two_field_b'], B_eff=ref['one']['B_eff'], K_eff=ref['one']['K_eff'],
                               Lam_eff=ref['one']['Lam_eff']))
        log(f'  one loop: s0 {one["s0"]:.8f} (BV {ref["one"]["s0"]:.8f}) m_t^2 {one["mt2"]:+.10f} (BV {ref["one"]["mt2"]:+.10f}); '
            f'B {one["B_eff"]:.6f} K {one["K_eff"]:.6f} Lam {one["Lam_eff"]:.6f} -> lambda {one["lam"]:+.8f} (BV '
            f'{ref["one"]["lam"]:+.8f}); M_h {one["Mh"]:.4f} (BV {ref["one"]["Mh"]:.4f})  ({time.time() - t0:.0f} s)')
        if mode == 'r1':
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
        out['scales'].append(row)
        LC.save(fn, out)
        BL._CACHE.clear()
    Bc.EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    LC.save(fn, out)
    log('done')


if __name__ == '__main__':
    assert sys.argv[1] in ('tree', 'r1')
    run(sys.argv[1])
