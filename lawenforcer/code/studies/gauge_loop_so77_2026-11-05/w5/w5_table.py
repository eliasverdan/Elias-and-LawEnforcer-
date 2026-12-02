"""W5 post-processing (reads w5_window_output.json; cannot change a verdict): tables of M_WR^inf / m_R at S1-S4 for all
27 cases and every error-budget variant, the per-point range over cases, and the C3 window edges."""
import sys, json, math, pathlib
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
d = json.load(open(HERE / 'w5_window_output.json'))
MR = 4.518e13; LO, HI = 0.6, 1.7
pts = ['S1', 'S2', 'S3', 'S4']
def r(x): return None if x is None else x / MR
def fmt(x): return '   -  ' if x is None else (f'{x:6.3f}' + ('*' if LO <= x <= HI else ' '))
print('M_WR^inf / m_R (band 0.6-1.7, * = in band); columns: baseline, V-2L, 2mu*, e mu*, mu* e^-1/2, V-2L+2mu*')
summary = {}
for p in pts:
    rows = [(k, v) for k, v in d['C1'].items() if k.startswith(p + '|')]
    M0 = rows[0][1]
    print(f'\n{p}: M_b = {M0["M_b"]:.4e}, Lambda_* = {M0["Lambda"]:.4e} GeV; g(M_b) = {[round(x, 4) for x in M0["g"]["M_b"]]}, '
          f'g(Lambda) = {[round(x, 4) for x in M0["g"]["Lambda"]]}')
    vals = {'base': [], 'V2L': [], '2mu': [], 'emu': [], 'lo': [], 'V2L2mu': []}
    for k, v in rows:
        c2 = d['C2'][k]['V2L']; M = v['MWR']
        g = lambda D, key: None if D is None else r(D[key])
        row = [g(M, 'mu*'), g(c2, 'mu*'), g(M, '2mu*'), g(M, 'e mu*'), g(M, 'mu* e^-1/2'), g(c2, '2mu*')]
        for name, x in zip(vals, row):
            vals[name].append(x)
        if k.split('|')[1] in ('1e-05', '0.3', '0.5681') or k.split('|')[2] == 'D':
            conv = 'n/a' if v['conv'] is None else f'{v["conv"]:+.3%}'
            rat = 'n/a' if v['ratio_to_Lambda'] is None else f'{v["ratio_to_Lambda"]:.3e}'
            mus = 'n/a' if v['mustar'] is None else f'{v["mustar"]:.3e}'
            print(f'  {k:18s} lambda_N {v["lambdaN"]:6.0f} (conv {conv}; mu* {mus}): ' + ' '.join(fmt(x) for x in row)
                  + f'   M_WR/Lambda = {rat}')
    def rng(xs):
        xs = [x for x in xs if x is not None]
        return (min(xs), max(xs), len(xs)) if xs else (None, None, 0)
    summary[p] = {n: rng(xs) for n, xs in vals.items()}
    print('  range over cases with a value: ' + ', '.join(
        f'{n} ' + ('none' if a is None else f'[{a:.3f}, {b:.3f}] ({k}/27)') for n, (a, b, k) in summary[p].items()))
print('\nVerdicts:')
for name, vv in d['verdicts'].items():
    print(f'  {name:18s}: overall {vv["overall"]}; counts {vv["counts"]}; points in band for (0.5681, D): '
          f'{vv["per_case"]["0.5681|D"]["points_in_band"]}; for (1e-05, H): {vv["per_case"]["1e-05|H"]["points_in_band"]}')
print(f'  robust: {d["robust"]}; meaning: {d["meaning"]}')
print('\nDirection (D5 flat first):', {k: v['isD5'] for k, v in d['C1_direction'].items()})
if 'C3' in d:
    print('\nC3 window map: Lambda_b interval with M_WR^inf in band, and log-log slope')
    for k, v in d['C3']['grid'].items():
        e = v['band_Lb_edges']
        lo = 'none' if e['lower'] is None else f'{e["lower"]:.3e}'
        up = 'none' if e['upper'] is None else f'{e["upper"]:.3e}'
        print(f'  {k:28s}: band entered at Lambda_b = {lo}, left at {up}; slope {v["loglog_slope"]:.3f}')
    for k, v in d['C3']['lambda_curve'].items():
        print(f'  lambda_N curve (0.5681, D) {k}: ' + ', '.join(f'{l:g}: {m / MR:.3f}' for l, m in v if m))
if 'C4' in d:
    for p in ('S5', 'S6'):
        xs = [v['MWR']['mu*'] / MR for k, v in d['C4'].items() if k.startswith(p) and v['MWR']]
        rng_s = f'[{min(xs):.3f}, {max(xs):.3f}] ({len(xs)}/27 with a value)' if xs else 'no case has a D5 crossing above m_R'
        print(f'C4 {p} (information, complete multiplets): M_WR^inf/m_R {rng_s}')
    print('\nC3 window edges: last grid Lambda_b without a D5 crossing above m_R, first with one, interpolated upper band edge')
    for k, v in d['C3']['grid'].items():
        row = v['row']; i = next(j for j, q in enumerate(row) if q['MWR'])
        print(f"  {k:26s} no crossing at {row[i - 1]['Lb']:.2e}; first crossing at {row[i]['Lb']:.2e} "
              f"(M_WR/m_R {row[i]['MWR'] / MR:.2f}); upper edge {v['band_Lb_edges']['upper']:.3e}")
