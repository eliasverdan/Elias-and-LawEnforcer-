"""Referee VC: print the check's T1 distinct stationary points, T2 best and T3 per path from out/vc_t_x*_*.json (reads
only; json and pathlib, no engine)."""
import json
import pathlib
import sys

sys.dont_write_bytecode = True
OUT = pathlib.Path(__file__).resolve().parent.parent / 'out'
for x in ('0.5', '1', '2'):
    for c in ('H', 'F'):
        d = json.loads((OUT / f'vc_t_x{x}_{c}.json').read_text(encoding='utf-8'))
        print(f'x {x} {c}: tuning shift {d["tuning"]["shift"]:+.4e}, s {d["tuning"]["s"]:.8f}, ds {d["tuning"]["ds"]:+.3e}, '
              f'|grad| {d["tuning"]["grad"]:.1e}, iterations {d["tuning"]["iterations"]}; V_fv {d["fv"]["V_fv"]:+.10e}')
        for r in d['T1']['distinct']:
            print(f'   T1 distinct: {r["start"]:<22} V/V_fv {r["ratio"]:9.4f} s {r["s"]:+.4f} sL {r["sL"]:+.4f} |d| '
                  f'{r["d_norm"]:.4f} Phi {r["w_Phi"]:.3f} hess_min {r["hess_min"]:+.3e}')
        b = d['T2']['best']
        print(f'   T2 best: lam {b["lam"]:+.6e} rho {b["rho"]:.4f} s {b["s"]:+.4f} sL {b["sL"]:+.4f} |d| {b["d_norm"]:.4f} '
              f'Phi {b["w_Phi"]:.3f}; boundary {d["T2"]["boundary"]}')
        for k, v in d['T3']['paths'].items():
            print(f'   T3 {k:<14} L {v["L"]:.4f} S {v["S"]} A {v["A"]} q {v["q"]} poly {[round(p, 8) for p in v["poly"]]} '
                  f'resid {v["fit_resid"]:.2e}')
