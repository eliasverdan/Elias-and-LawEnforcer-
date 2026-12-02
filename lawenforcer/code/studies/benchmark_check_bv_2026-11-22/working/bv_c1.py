"""Check BV, control BV-C1 (PROTOCOL_BV s.3): the record is reproduced at K1 (and K2), x = 1.
 - the engine's V0: HE.full_record + EN.dk1, as GL-JN4's margin3 (M_h with dK1, frozen convention, projected spectra);
 - own_matching's V0_own (GL-JN's referee), projected spectra.
Against the stored out/M_c<cand>_it1.json (V.V0.Mh, V.V0_own.Mh). Also the record's scale table (B(mu') rows) at the
protocol's x = 0.5, 1, 2, against the stored table where the stored x matches.

EXPECTED OUTCOME (written before the first run): both within 1e-3 GeV of the stored values at K1 and K2; the scale rows
within 1e-3 GeV.

Usage: py -3.11 bv_c1.py    Output: out/bv_c1.json; stdout to bv_c1_run<N>_output.txt.
"""
import json
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bv_common as B   # noqa: E402

print(f'setup {B.SETUP_SEC} s', flush=True)
res = {}
worst = 0.0
for cand in (1, 2):
    t0 = time.time()
    pt = B.point(cand)
    st = B.stored_margin(cand)
    base = B.HE.full_record(B.R, pt['c0'], pt['sig'], pt['y'], pt['s'], 'bv', do_order=False, do_iv=False)
    lf = B.HE.light_fit(pt['r']['Mu'], pt['r']['Md'], pt['r']['E'], pt['sig'])
    dk = B.EN.dk1(B.R, pt['r'], lf, base['match']['lam_mR'], base['match']['K'], B.HE.ST)
    om = B.RF.own_matching(B.R, pt['r'], modes=('proj',))
    v0 = dk['Mh_dK1']; v0o = om['modes']['proj']['Mh_dK1']
    s0 = st['V']['V0']['Mh']; s0o = st['V']['V0_own']['Mh']
    d1, d2 = abs(v0 - s0), abs(v0o - s0o)
    worst = max(worst, d1, d2)
    print(f'K{cand}: engine V0 {v0:.6f} (stored {s0:.6f}, |diff| {d1:.1e}); own V0 {v0o:.6f} (stored {s0o:.6f}, '
          f'|diff| {d2:.1e}); lambda {dk["lam_dK1"]:+.9f}; GW B {pt["r"]["gw"]["B"]:.9f} conv {pt["r"]["gw"]["conv"]}  '
          f'({time.time() - t0:.0f} s)', flush=True)
    below = B.RF.run_below(B.R, pt['r'], x_min=0.45)
    rows = []
    for x in (0.5, 1.0, 2.0):
        sc = B.at_scale(pt, x, below=below)
        srow = [rw for rw in st['scale'] if abs(rw['x'] - x) < 1e-9]
        sv = srow[0]['Mh_B_mu'] if srow else None
        dd = abs(sc['record']['Mh_B_mu'] - sv) if sv is not None else None
        if dd is not None:
            worst = max(worst, dd)
        rows.append(dict(x=x, Mh_B_mu=sc['record']['Mh_B_mu'], stored=sv, diff=dd, Mh_B_held=sc['record']['Mh_B_held']))
        print(f'   x {x}: record row M_h(B(mu)) {sc["record"]["Mh_B_mu"]:.6f} (stored {sv}, |diff| {dd}); B held '
              f'{sc["record"]["Mh_B_held"]:.6f}; dl_mf {sc["dl_mf"]:+.6e} (referee tree {sc["record"]["dl_tree"]:+.6e})', flush=True)
    res[f'K{cand}'] = dict(engine_V0=v0, own_V0=v0o, stored_V0=s0, stored_own=s0o, rows=rows, lam_dK1=dk['lam_dK1'])
    B.EN.restore_setting()
res['worst'] = worst
res['verdict'] = 'PASS' if worst <= 1e-3 else 'FAIL'
print(f'BV-C1: worst |diff| {worst:.2e} GeV -> {res["verdict"]} (tolerance 1e-3 GeV)', flush=True)
(HERE / 'out' / 'bv_c1.json').write_text(json.dumps(B.clean(res), indent=1), encoding='utf-8')
