"""Scoping FNS: tables from the stored outputs (no engine). Usage: python fns_table.py > out/tables_run<N>.txt"""
import sys, json, pathlib, math
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
OUT = pathlib.Path(__file__).resolve().parent / 'out'
WIN = (122.2, 128.2)


def latest(pat):
    fs = sorted(OUT.glob(pat), key=lambda p: int(p.stem.split('_run')[-1]))
    return json.loads(fs[-1].read_text(encoding='utf-8')) if fs else None


def f(x, fmt):
    return '   -' if x is None else format(x, fmt)


def row(tag, N, b, extra=''):
    if not b or not b.get('adm'):
        return f'{N:2d} {tag:10s} inadmissible (a coupling reaches sqrt(4 pi) below Lambda_b, or the quartics run away)'
    n3 = b.get('Mh_dK1') is not None and WIN[0] <= b['Mh_dK1'] <= WIN[1] and b.get('S3') and b.get('long_lived')
    return (f'{N:2d} {tag:10s} {b["conv"]:3s} k {f(b["k"], "6.4f")} N1 {str(b["N1"])[0]} | B {b["B"]:.4e} | RG '
            f'{b["RG"]:+.1e} S3 {str(b["S3"])[0]} | M_h {f(b["Mh"], "7.2f")} dK1 {f(b["Mh_dK1"], "7.2f")} '
            f'LL {str(b["long_lived"])[0]} N3 {str(bool(n3))[0]} | (iv) {f(b.get("iv_CW"), "+.4f")} | sph '
            f'{f(b.get("sph_hess_min") if b.get("sph_hess_min") is not None else b.get("sph"), "+.4f")} | ORDER '
            f'{b.get("order_isD5")} lm {b.get("local_min")} | y {b["y"]:.4f} s {b["s"]:.5f} {extra}')


print('QUICK (Lambda_b = 1.5e15; C1 boundary). untouched = C1 (a, y, s); solved = (a, y, s) re-solved (third family)')
for N in range(1, 9):
    d = latest(f'quick_N{N}_run*.json')
    if d is None:
        if N == 3:
            c = latest('control_n3_run*.json')
            if c:
                print(row('control', 3, c['strict'], 'a %.5f' % c['solve']['a']))
        continue
    p = d['point']
    print(f'-- N {N}: m_R {p["mR"]:.4e} g4 {p["g0"]["4"]:.4f} gL {p["g0"]["L"]:.4f} y_t {p["yt"]:.4f}')
    print(row('untouched', N, d.get('untouched'), 'a %.5f' % d['base']['a']))
    if 'solved' in d:
        print(row('solved', N, d['solved'], 'a %.5f' % d['solved'].get('a', float('nan'))))
    else:
        print(f'{N:2d} solved     no amplitude solution: {d.get("solve")}')
print()
print('LAMBDA_b SCANS ((a, y, s) held at the solved values)')
for fpath in sorted(OUT.glob('lbscan_N*_run*.json')):
    d = json.loads(fpath.read_text(encoding='utf-8'))
    print('--', fpath.name)
    for b in d['rows']:
        if not b.get('adm'):
            print(f'   Lb {b["Lb"]:.4e}: inadmissible'); continue
        print(f'   Lb {b["Lb"]:.4e} (ln {b["lnfac"]:+.2f}) {b["conv"]:3s} k {b["k"]:.4f} N1 {b["N1"]} B {b["B"]:.4e} RG '
              f'{b["RG"]:+.1e} M_h {f(b["Mh"], "7.2f")} dK1 {f(b["Mh_dK1"], "7.2f")} LL {b["long_lived"]}')
print()
print('FINAL POINTS')
for fpath in sorted(OUT.glob('final_N*_run*.json')) + sorted(OUT.glob('quick_N*_*_run*.json')):
    d = json.loads(fpath.read_text(encoding='utf-8'))
    print('--', fpath.name, 'Lambda_b %.5e' % d['Lb'], 'extra', d.get('extra'))
    for tag in ('untouched', 'solved'):
        if tag in d:
            print(row(tag, d['N'], d[tag], 'a %.5f' % d[tag].get('a', d['base']['a'])))
