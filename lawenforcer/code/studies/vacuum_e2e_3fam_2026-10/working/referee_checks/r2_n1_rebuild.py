"""Referee check r2 (E3F check 3b): the N1 potential of P-U and T2(0) at configuration R rebuilt with the referee's own
CW pieces (r_common.py) from the stored N1 tensors and B0, dB; tuned m0^2, d2V/dr2, V_D5, V(0) and the ray minima at
kappa_ref against e3f_bands_N1_R_run6.json; then the referee's own N1 ray bands of P-H, P-U and T2(0) (grid 0.95-1.20,
step 0.005, transitions bisected to 1e-4; 400-point ray grids) against NOTE.md section 5.
Usage: python r2_n1_rebuild.py <run_id>
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r_common as R  # noqa: E402
import numpy as np  # noqa: E402

T0 = time.time()
RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
B6 = json.loads((R.WORK/'e3f_bands_N1_R_run6.json').read_text(encoding='utf-8'))['textures']
OUT = dict(numpy=np.__version__, kref={}, bands={})
NOTE_BANDS = {'P-H': (1.0144, 1.0616), 'P-U': (1.0006, 1.0869), 'T2(0)': (1.0159, 1.0741)}


def log(s):
    print(f'{s}  [{time.time() - T0:.0f} s]', flush=True)


# sanity of the re-derived structures
chk = dict(P10_P6_complete=float(np.max(np.abs(R.P10 + R.P6 - np.eye(72)))),
           P10_idem=float(np.max(np.abs(R.P10 @ R.P10 - R.P10))), tr_P10=float(np.trace(R.P10)),
           tr_P6=float(np.trace(R.P6)))
# vector spectrum at unit rank-one D5 (expected 0 x9, g^2 x6, g^2 x2, 3g^2 + 2g^2 x1 in units 2 g^2 |h|^2...):
chk['D5_vector_m2_over_g2'] = np.round(R.vec_m2(R.DIRS['D5'])/R.g2, 10).tolist()
OUT['sanity'] = chk
log(f"sanity: P10 + P6 = 1 to {chk['P10_P6_complete']:.1e}; P10^2 = P10 to {chk['P10_idem']:.1e}; tr P10 "
    f"{chk['tr_P10']:.1f}, tr P6 {chk['tr_P6']:.1f}; D5 vector m^2/g^2 {sorted(set(np.round(chk['D5_vector_m2_over_g2'], 8)))}")

for tex in ('P-U', 'T2(0)'):
    contr = R.contractions(tex)
    B0, dB = R.engine_B(tex)
    r = R.rc(tex, 'R', 1.07, contr, B0, dB)
    ref = B6[tex]['points']['1.0700000']
    cmp = dict(m0sq=(r['m0sq'], ref['tune']['m0sq']), d2=(r['d2'], ref['tune']['d2']),
               V_D5=(r['V_D5'], ref['tune']['V_D5']), V0=(r['V0'], ref['V0']),
               V_D5_minus_V0=(r['dV0'], ref['dV0']))
    for k in ('C4_decuplet', 'spread'):
        cmp[f'min_{k}_V'] = (r['mins'][k][0], ref['ray_mins'][k]['V'])
        cmp[f'min_{k}_r'] = (r['mins'][k][1], ref['ray_mins'][k]['r'])
    for k in R.RAYS:
        cmp[f'min_{k}_V'] = (r['mins'][k][0], ref['ray_mins'][k]['V'])
    rel = {k: abs(a - b_)/max(abs(b_), 1e-300) for k, (a, b_) in cmp.items()}
    OUT['kref'][tex] = dict(mine=r, compare=cmp, rel=rel, RC_mine=r['RC'], RC_e3f=ref['RC'],
                            n_roots=len(r['roots']), roots=r['roots'])
    log(f"{tex} kappa_ref: own m0^2 {r['m0sq']:+.10e} (e3f {ref['tune']['m0sq']:+.10e}), d2 {r['d2']:+.6e} "
        f"(e3f {ref['tune']['d2']:+.6e}), V_D5 {r['V_D5']:+.10e} (e3f {ref['tune']['V_D5']:+.10e}), V(0) {r['V0']:+.6e} "
        f"(e3f {ref['V0']:+.6e}); RC own {r['RC']} / e3f {ref['RC']}; roots in the scan {len(r['roots'])}")
    log(f"{tex} kappa_ref: C4 min V {r['mins']['C4_decuplet'][0]:+.8e} at {r['mins']['C4_decuplet'][1]:.4f} r_w "
        f"(e3f {ref['ray_mins']['C4_decuplet']['V']:+.8e} at {ref['ray_mins']['C4_decuplet']['r']:.4f}); spread min V "
        f"{r['mins']['spread'][0]:+.8e} at {r['mins']['spread'][1]:.4f} r_w (e3f {ref['ray_mins']['spread']['V']:+.8e} at "
        f"{ref['ray_mins']['spread']['r']:.4f}); max rel dev over all compared numbers (V and m0^2, d2) "
        f"{max(v for k, v in rel.items() if not k.endswith('_r')):.1e}")
    (R.WORK/'referee_checks'/f'r2_n1_rebuild_run{RUN}.json').write_text(json.dumps(OUT, indent=1, default=float),
                                                                       encoding='utf-8')

for tex in ('P-H', 'P-U', 'T2(0)'):
    contr = R.contractions(tex)
    B0, dB = R.engine_B(tex)
    isl, res = R.band(tex, 'R', contr, B0, dB)
    bnd = max(isl, key=lambda x: x['high'] - x['low']) if isl else None
    OUT['bands'][tex] = dict(islands=isl, n_points=len(res), note=NOTE_BANDS[tex],
                             kref=dict(RC=res[1.07]['RC'] if 1.07 in res else None))
    log(f"{tex}: own N1 ray band(s) {[(round(x['low'], 5), round(x['high'], 5)) for x in isl]} (NOTE {NOTE_BANDS[tex]}); "
        f"below: {bnd['why_below'] if bnd else None}; above: {(bnd['why_above'] or '')[:60] if bnd else None}")
    (R.WORK/'referee_checks'/f'r2_n1_rebuild_run{RUN}.json').write_text(json.dumps(OUT, indent=1, default=float),
                                                                       encoding='utf-8')
log('done')
