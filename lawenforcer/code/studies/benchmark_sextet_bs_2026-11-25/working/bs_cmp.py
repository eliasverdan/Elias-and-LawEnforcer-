"""Test BS: compare records (out/TAG.json) with the stored K1 record and with each other; ORDER summaries.
Usage: py -3.11 -B bs_cmp.py TAG [TAG ...]"""
import sys, json, math, pathlib
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
N = HERE.parents[1]
K1 = json.loads((N / 'gl_joint_nt4_2026-11-11' / 'gljn4' / 'out' / 'S2_c1_it1.json').read_text(encoding='utf-8'))['final']
MR = 4.518e13


def nums(f):
    b = f['base']; gw = b['GW']; yk = f['yuk']; iv = f.get('iv_full') or {}; sd = f.get('second_doublet') or {}
    h = f.get('hess') or {}; hm = f.get('hess_mirror') or {}; ll = f.get('L_levels') or {}
    gap = sd.get('gap')
    return dict(MWR_mR=f['MWR_over_mR'], mu_e=gw['mu_e'], v=gw['v'], B=gw['B'], A=gw['A'], conv=f['conv'],
                tb=yk['tb'], Enorm=yk['Enorm'], lam_h=yk['lam_h'], RG=yk['RG'], dy=yk['dy'], ds=yk['ds'],
                iv_tree=iv.get('tree'), iv_CW=iv.get('CW'), gap2=gap,
                M2_mR=(math.sqrt(gap) * gw['v'] / MR if gap else None), hess_low=h.get('lowest_nonzero'),
                hess_neg=h.get('n_neg'), hess_ok=h.get('ok'), mirror_neg=hm.get('n_neg'), Lh_min=b.get('Lh_min'),
                six_L=ll.get('six_M_over_MWR'), Mh_dK1=f.get('Mh_dK1'),
                lam_h_v2=yk['lam_h'] * gw['v'] ** 2)


ref = nums(K1)
tags = sys.argv[1:]
recs = {}
for t in tags:
    d = json.loads((HERE / 'out' / f'{t}.json').read_text(encoding='utf-8'))
    recs[t] = (d, nums(d['record']))
keys = list(ref)
print(f"{'quantity':12s} {'K1 record':>22s} " + ' '.join(f'{t:>22s}' for t in tags))
for k in keys:
    def fmt(x):
        if isinstance(x, float):
            return f'{x:22.12g}'
        return f'{str(x):>22s}'
    print(f'{k:12s} {fmt(ref[k])} ' + ' '.join(fmt(recs[t][1][k]) for t in tags))
print()
for t in tags:
    d, x = recs[t]
    rel = {k: (x[k] / ref[k] - 1) for k in ('MWR_mR', 'tb', 'Enorm', 'lam_h', 'iv_CW', 'gap2', 'lam_h_v2', 'v')
           if isinstance(x[k], float) and isinstance(ref[k], float) and ref[k]}
    print(t, 'relative to K1:', {k: f'{v:+.3e}' for k, v in rel.items()}, 'Lb', d['record'].get('Lb'))
    r = d['record']
    if 'spectrum_mu_e' in r:
        sp = r['spectrum_mu_e']
        for nm in ('R', 'L', 'P', 'S', 'X'):
            if nm in sp:
                print(f'   spectrum mu_e {nm}: ' + ', '.join(f"{q['M_over_MWR']:.4f}x{q['mult']}" for q in sp[nm][:10]))
        print(f"   n_neg {sp['n_neg']} min {sp['min']:.3e} scalon {sp['scalon_M_over_MWR']}")
        spm = r['spectrum_mR']
        if 'X' in spm:
            print('   spectrum m_R X: ' + ', '.join(f"{q['eig']:.5f}x{q['mult']}" for q in spm['X']) + f"  n_neg {spm['n_neg']}")
    for kk in ('parity_Lb', 'parity_mR', 'sextet_coefs', 'tuning'):
        if kk in r:
            print('  ', kk, r[kk])
# ORDER summaries
for t in tags:
    rows = []
    for f in sorted((HERE / 'out').glob(f'{t}_order_part*.jsonl')):
        rows += [json.loads(l) for l in f.read_text(encoding='utf-8').splitlines() if l.strip()]
    if not rows:
        continue
    vD5 = rows[0]['V_D5']
    nd = sorted([r for r in rows if not r['isD5']], key=lambda r: r['value'])
    lowest = min(rows, key=lambda r: r['value'])
    print(f"ORDER {t}: {len(rows)} ends; V(D5) {vD5:+.3e}; lowest {lowest['value']:+.4e} ({lowest['name']}, D5 "
          f"{lowest['isD5']}); non-D5 ends {len(nd)}, below V(D5)-1e-9: {sum(1 for r in nd if r['value'] < vD5 - 1e-9)}")
    seen = []
    for r in nd[:40]:
        key = round(r['value'], 7)
        if key in seen:
            continue
        seen.append(key)
        print(f"   {r['value']:+.6e} gap {r['value'] - vD5:+.4e} [{r['i']}] {r['name']}: |R| {r['normR']:.3f} |L| "
              f"{r['normL']:.3f} |P| {r['normP']:.3f} |S| {r['normS']:.3f} |X| {r.get('normX', 0):.3f} rankR "
              f"{r['rankR']} stab {r['stab']}")
        if len(seen) >= 8:
            break
