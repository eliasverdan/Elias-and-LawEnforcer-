"""Tables for REPORT_Q9GW.txt from the cited Part C results (tvr_C_<kappa>_run1.json) and the race's run 2 file.
Reads only; writes nothing but stdout (captured by the caller to tvr_tables_output.txt).
Usage: python tvr_tables.py [run_id]
"""
import sys
import json
import pathlib
import math
HERE = pathlib.Path(__file__).resolve().parent
RACE = HERE.parents[1]/'vacuum_su16_gw_race_2026-10'/'working'
RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
PI = math.pi


def load():
    out = {}
    for f in sorted(HERE.glob(f'tvr_C_*_run{RUN}.json')):
        d = json.loads(f.read_text(encoding='utf-8'))
        out[d['kappa']] = d
    return out


def main():
    C = load()
    race = json.loads((RACE/'race_run2.json').read_text(encoding='utf-8'))
    print(f'Part C results found (run {RUN}): {sorted(C)}')
    print()
    print('C2: the frame at the untuned GW point (t*), and the checks')
    for k, d in sorted(C.items()):
        fr = d.get('frame', {})
        fc = fr.get('canonical', {})
        ck = {n: v.get('ok') for n, v in d.get('checks', {}).items()}
        ev = fc.get('eig')
        s = (d.get('D5') or {}).get('radial', {}).get('s')
        print(f"  kappa {k:.6f}: mode {d['mode']}; t* {d.get('t_star')}; rho* {(d.get('D5') or {}).get('radial', {}).get('rho_eq')}; "
              f"V* {(d.get('D5') or {}).get('radial', {}).get('V')}; eig/s*^2 "
              f"{[round(x/s**2, 6) for x in ev] if (ev and s) else None}; u (frame-corrected) {fc.get('u_light')}; light "
              f"{fc.get('light')}; raw u (race json) {fr.get('raw_u_light_race_json')}; raw u here "
              f"{(fr.get('race_vacuum_here') or {}).get('u_light')}; gap_rel {fc.get('gap_rel')}; block mix "
              f"{fc.get('block_mix')}; tree mixing_rel {fr.get('mixing_rel_tstar')}; tree light {fr.get('tree_light')}; "
              f"deciding {d.get('deciding')}; checks {ck}")
    print()
    print('C3-C6: tuning, doublet, multi-starts, label')
    for k, d in sorted(C.items()):
        if d['mode'] != 'full':
            continue
        tu = d.get('tuning', {})
        ind = d.get('induced', {})
        osr = d.get('own_scale', {})
        print(f"  kappa {k:.6f}: label {d.get('label')}; depth ratio {d.get('depth_ratio')}; (b1) u_t {d.get('b1_up_share')} "
              f"-> {d.get('b1')}; (b2) {d.get('b2')}; deciding {d.get('deciding')}")
        print(f"    tuning {tu.get('status')} block {tu.get('block')} m_tree {tu.get('m_tree')} m0 {tu.get('m_tune')} "
              f"(x tree {tu.get('m_tune_over_tree')}); GW lost at {tu.get('gw_lost_at')}")
        if ind:
            print(f"    tuned D5: rho_t/rho* {ind.get('rho_tuned_over_rho_star')}; depth_t {ind.get('depth_tuned')} "
                  f"(x untuned {ind.get('depth_tuned_over_star')}); induced m_D5^2 {ind.get('m_D5')}; term/depth "
                  f"{ind.get('ratio_term_to_depth')}; local min {d.get('D5_tuned_local_minimum')}")
        if osr:
            pt = osr.get('point', {})
            print(f"    doublet own scale {osr.get('label')} t {osr.get('t')} (below t*: {osr.get('below_tstar')}; clamp "
                  f"{osr.get('clamped_tv')}); tree depth {pt.get('depth_tree')}; one-loop depth "
                  f"{(pt.get('one_loop') or {}).get('depth')}; Phi sv {pt.get('Phi_sv_at_min')}")
            print(f"    ratios: tree own / tuned D5 {d.get('ratio_tree_own_to_tuned_D5')}; tree own / untuned D5 "
                  f"{d.get('ratio_tree_own_to_untuned_D5')}; one-loop own / tuned D5 {d.get('ratio_loop_own_to_tuned_D5')}; "
                  f"one-scale tree / tuned D5 {d.get('ratio_tree_one_scale_to_tuned_D5')}")
        for key in ('ms_tstar', 'ms_own'):
            m = d.get(key)
            if not m:
                continue
            a = m['arena']
            c = m.get('competitor') or {}
            print(f"    {key}: {a['n_orbit']}/{a['n']} on D5's orbit, bad {a['n_bad']}; deepest bad {c.get('label')} depth "
                  f"{c.get('depth')} dV_rel {c.get('dV_rel')} |x|/mu {c.get('norm_over_mu')} Phi sv {c.get('phi_sv')}")
    print()
    print('B3: flow control along the flows (C1 nodes) and at t*; criteria |eig lam|max <= 16 pi = '
          f'{16*PI:.2f}; y, g <= sqrt(4 pi) = {math.sqrt(4*PI):.3f}')
    for k, d in sorted(C.items()):
        ns = [n for n in d.get('nodes', []) if 'quartic_lmax' in n]
        if not ns:
            continue
        lm = [n['quartic_lmax'] for n in ns]
        ym = [n['yM'] for n in ns]
        yd = [n['yD'] for n in ns]
        gm = [max(n['g']) for n in ns]
        print(f"  kappa {k:.6f}: nodes {len(ns)} (t = 0 to {ns[-1]['t']}); |eig lam|max mu0 {lm[0]:.4f}, t* "
              f"{d.get('quartic_lmax_tstar'):.4f}, max {max(lm):.4f} (a0 = |eig|/(32 pi) <= {max(lm)/(32*PI):.3f}); yM mu0 "
              f"{ym[0]:.4f} t* {d.get('yM_tstar'):.4f} max {max(ym):.4f}; yD max {max(yd):.4f} t* {d.get('yD_tstar'):.4f}; "
              f"g max {max(gm):.4f}, g(t*) {d.get('g_tstar')}")
    print()
    print('Race (a) readout at every D5-GW point (race_run2.json)')
    for kk in sorted(race['T2'], key=float):
        r = race['T2'][kk]
        if r['label'] != 'D5-GW':
            continue
        a = r['a']
        print(f"  {float(kk):.6f}: t1 {a['t1']:+.5f}; flat on D5 orbit {a['flat']['D5_orbit80']}; 174-start best on D5 orbit "
              f"{a['first']['cls']['D5_orbit80']}; R_E - R_D5 {a['slice_t1']['orientation_E_minus_D5']:+.4e}; portals k_u "
              f"{a['portals_t1']['k_u']:.4f} k_d {a['portals_t1']['k_d']:.4f}")


if __name__ == '__main__':
    main()
