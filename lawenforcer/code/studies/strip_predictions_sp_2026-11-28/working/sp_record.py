"""Test SP, O1 (PROTOCOL_SP s.3): at point P, Test BS's engine record (wr_lib.record_flags = Test BS's record3_bs on the
extended engine, imported read-only from Test WR) at Test WR's stored solve; dumps the full record for the neutrino step
(out/rec_<P>.json, Test BS's S2H layout {'s2': {'final': rec}}) and the scale/spectrum outputs (out/SP_<P>_O1.json).
Usage: py -3.11 -B sp_record.py P"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
import sys, json, math, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sp_common as SC              # noqa: E402
P = sys.argv[1]
assert P in SC.POINTS
pre = SC.prefix()
assert pre != 'MISMATCH'
t0 = time.time()
PT, LB, MARGIN, SPEC, XSOL, WR = SC.point_inputs(P)
import wr_lib as W                  # noqa: E402 (Test WR, read-only; already imported by point_inputs)
import numpy as np                  # noqa: E402
R = W.load_engine()
fb = W.boundary(SPEC, XSOL)
rec, flags = W.record_flags(SPEC, fb)
W.setting(); W.HE.LN = 1.0
r = W.HE.evaluate(R, W.E4.c0_of(R, fb), fb['y'], fb['s'], want_gw=True)
gw = r['gw']
MR = W.BE.MR
mu_e = float(gw['mu_e']); MWR = float(gw['MWR']); v = float(gw['v'])
g, fam = R.hs.unpack(r['su'].sol(math.log(mu_e)))
g4, gL, gR = float(g['4']), float(g['L']), float(g['R'])
# M_Z'/M_WR for the triplet vev (prediction_search cheap_numbers.py l.13; record GLC 2.29-2.30) and the monopole mass
# 4 pi v_R / g_4 with v_R = M_WR / g_R (cheap_numbers.py l.15-18; record 1.85e15 GeV) at mu_e's couplings.
rZ = math.sqrt((3 * g4 ** 2 + 2 * gR ** 2) / gR ** 2)
vR = MWR / gR
Mmon = 4 * math.pi * vR / g4
sp = rec.get('spectrum_mu_e') or {}
grp = {}
for k_, rows in sp.items():
    if isinstance(rows, list) and rows and isinstance(rows[0], dict) and 'M_over_MWR' in rows[0]:
        ms = [q['M_over_MWR'] for q in rows]
        grp[k_] = dict(min=min(ms), max=max(ms), levels=[[q['M_over_MWR'], q['mult']] for q in rows])
sd = rec.get('second_doublet') or {}
wr = SC.wr_json(P)
o1 = dict(point=P, spec=list(SPEC), role=SC.POINTS[P][2], prefix=pre, utc=W.C4.utc(),
          code={'sp_record.py': SC.sha(__file__), 'sp_common.py': SC.sha(HERE / 'sp_common.py')},
          MWR_GeV=MWR, mR_GeV=float(MR), MWR_over_mR=MWR / float(MR), k_rec=rec.get('MWR_over_mR'), v_GeV=v, mu_e_GeV=mu_e,
          B=float(gw['B']), couplings_mu_e=dict(g4=g4, gL=gL, gR=gR), MZp_over_MWR=rZ, monopole_GeV=Mmon, vR_GeV=vR,
          scalon_over_MWR=sp.get('scalon_M_over_MWR'), spectrum_groups=grp,
          sextet_over_MWR=(grp.get('X') or {}).get('min'),
          second_doublet_over_MWR=(None if not sd.get('M_over_mR') else sd['M_over_mR'] * float(MR) / MWR),
          second_doublet_over_mR=sd.get('M_over_mR'),
          majorana_M_engine=(rec.get('majorana') or {}).get('M'), f_mu_e=(rec.get('majorana') or {}).get('f_mu_e'),
          Mh_dK1=rec.get('Mh_dK1'), flags=flags,
          control_vs_WR=dict(Mh_dK1_WR=WR['Mh_dK1'], dMh=abs(rec['Mh_dK1'] - WR['Mh_dK1']),
                             k_WR=WR['k'], dk=abs(rec['MWR_over_mR'] - WR['k'])),
          WR_label=WR['label'],
          order_gap=(None if wr is None else (wr.get('order') or {}).get('lowest_nonD5')),
          standing=(None if wr is None else {k_: wr['standing'].get(k_) for k_ in ('STANDING', 'margin', 'margin_at')}),
          tb=(rec.get('lowE') or {}).get('tb'), iv=(rec.get('iv_full') or {}).get('CW'))
if P == 'Hb':
    o1['order_gap'] = dict(gap=4.5292e-3, src='[R] PROTOCOL_WR s.10 CTRL_C1: lowest non-D5 Phi-only +4.5292e-3')
    o1['standing'] = dict(STANDING=True, margin=0.1745, margin_at='row x 2.00', src='[R] CTRL_C1')
o1['sec'] = round(time.time() - t0, 1)
SC.OUT.mkdir(exist_ok=True)
(SC.OUT / f'rec_{P}.json').write_text(json.dumps(W.C4.clean(dict(tag=P, spec=list(SPEC), s2=dict(final=rec))),
                                                 default=float), encoding='utf-8', newline='\n')
(SC.OUT / f'SP_{P}_O1.json').write_text(json.dumps(W.C4.clean(o1), indent=1, default=float), encoding='utf-8',
                                        newline='\n')
print(f'{P}: M_WR {MWR:.6e} k {MWR / float(MR):.8f} (WR {WR["k"]:.8f}); M_h(dK1) {rec["Mh_dK1"]:.6f} (WR {WR["Mh_dK1"]:.6f}); '
      f"M_Z'/M_WR {rZ:.4f}; monopole {Mmon:.4e}; scalon {o1['scalon_over_MWR']}; sextet {o1['sextet_over_MWR']}; "
      f"2nd doublet/M_WR {o1['second_doublet_over_MWR']}; flags {flags} [{o1['sec']} s]", flush=True)
