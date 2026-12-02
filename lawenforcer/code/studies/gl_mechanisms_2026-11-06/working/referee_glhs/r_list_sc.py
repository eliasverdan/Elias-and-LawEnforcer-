"""Referee GL-HS: list the self-consistent solution records (read-only on glhs/out)."""
import sys, json, pathlib
sys.dont_write_bytecode = True
OUT = pathlib.Path(__file__).resolve().parents[2] / 'glhs' / 'out'
files = sys.argv[1:] or ['B1_w0.jsonl', 'B1_w1.jsonl']
n = 0; kinds = {}
for fn in files:
    for line in open(OUT / fn, encoding='utf-8'):
        r = json.loads(line); kinds[r['kind']] = kinds.get(r['kind'], 0) + 1
        if r['kind'] != 'solution':
            continue
        n += 1
        if not r.get('self_consistent'):
            continue
        m = r.get('match', {}) or {}
        gw = r.get('GW', {})
        o = r.get('ORDER') or {}
        print(f"{fn} {r['setting']} {r['point']} sig {r['sig']:+d} {r['model']} tb_grid {r['tb_grid']} y {r['y']:.6f} s {r['s']:.6f} "
              f"tanb {r['tanb']:.5f} |E| {r['Enorm']:.2e} lam_h {r['lam_h']:.5f} S1m {min(r['wd'][0], r['wu'][1]) - r['lam_h']:.2e} "
              f"sig_u {r['sigma_u']:.3f} conv {gw.get('conv')} MWR/mR {(gw.get('MWR') or 0)/4.518e13:.3f} B {gw.get('B', 0):.5f} "
              f"Lam_h {m.get('Lam_h', float('nan')):.5f} K {m.get('K', float('nan')):.5f} Kp {m.get('K_plane', float('nan')):.5f} "
              f"tf {m.get('two_field', float('nan')):.4f} dlmf {m.get('dl_mf', float('nan')):.2e} dl1 {m.get('dl_1loop', float('nan')):.4f} "
              f"lam {m.get('lam_mR', float('nan')):.4f} Mh {m.get('Mh')} ORDER {o.get('ok')} band {r.get('band')} adm {r.get('admissible')} "
              f"ivCW {(r.get('iv') or {}).get('Delta_iv_CW', float('nan')):.4f}")
print('solution records', n, 'kinds', kinds)
