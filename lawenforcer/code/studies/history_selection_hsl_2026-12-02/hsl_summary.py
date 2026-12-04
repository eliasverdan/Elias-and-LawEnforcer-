"""HSL post-run summary (descriptive only; reads hsl_part_*.json / hsl_sp_*.json; scores nothing new)."""
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
MR = 4.518e13
for fj in sorted(HERE.glob('hsl_part_*.json')):
    d = json.loads(fj.read_text(encoding='utf-8'))
    print(f'==== {fj.name}: x {d.get("x")}, mt2 {d.get("tuning", {}).get("mt2")}, s0 {d.get("s0")}')
    for key, rows in sorted(d.get('Q2', {}).items()):
        for r in rows:
            print(f'  {key:<16} #{r.get("seed_k", r.get("kind"))}: {r["cls"]:<8} ratio {r["ratio"]:+.4f} | reached D5 '
                  f'{r.get("reached_D5")} (N {r.get("N_D5")}, H {r.get("H_D5")}) stayed {r.get("stayed")} max|d| after '
                  f'{r.get("max_d_after_D5")} | doublet>0.5s0 N {r.get("N_dbl")} H {r.get("H_dbl")} | raw end A '
                  f'{r.get("A_raw", 0):+.3f} |d| {r.get("d_raw", 0):.4f} | H_end {r.get("H_end")}')
for fj in sorted(HERE.glob('hsl_sp_*.json')):
    d = json.loads(fj.read_text(encoding='utf-8'))
    if 'Q1_origin' not in d:
        print(fj.name, d); continue
    o = d['Q1_origin']
    print(f'SP {d["point"]:<12} mt2 {d["tuning"]["mt2"]:+.5f} s0 {d["s0"]:.4f} m2_odd0 {o["m2_odd0"]:+.3e} m2_d0 {o["m2_d0"]:+.4f} '
          f'H_on,d(1/6) {d["H_on_d"]["1/6"]:.4f} ({d["H_on_d_GeV"]["1/6"]:.3e} GeV) line H=0: m2_odd {d["line_H0"]["m2_odd"]:+.4f} '
          f'm2_d {d["line_H0"]["m2_d_noxi"]:+.4f} P-first {d["line_P_first_H0"]}')
