"""E3F addition A2 (reported, not deciding): Test BAU's T0-P(real) points on the (rho_M, c) map.

rho_M = sum M^4/(sum M^2)^2 from the stored heavy masses; c = sum_i M_i^2 d_i/(sum M^2 sum d) with
d_i = (m_D'^dag m_D')_ii = M_i m_* sum_alpha K_i,alpha (bau_common.K_batch). Pass and strict pass by bau_common.passes
(imported unchanged). No engine.
Usage: python e3f_a2_bau_textures.py <run_id>
"""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
SR = HERE.parents[2]
sys.path.insert(0, str(SR / 'scripts'))
sys.path.insert(0, str(HERE))
import e3f_deps  # noqa: E402,F401  (numpy 2.5.3, scipy 1.18.1 from scripts/_deps; before numpy)
import numpy as np  # noqa: E402
import e3f_common as C  # noqa: E402
import bau_common as B  # noqa: E402

RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
d = json.loads((SR / 'results' / 'bau_run.json').read_text(encoding='utf-8'))
OUT = dict(protocol_sha256=C.protocol_sha(), source='results/bau_run.json', M_STAR=B.M_STAR, cards={})
for card in ('T0-P(real)|H1', 'T0-P(real)|H2'):
    rows = []
    for e in d['cards'][card]['exact']:
        if not e.get('accepted'):
            continue
        M = np.array(e['M'], float)
        K = np.array(e['K'], float)                    # K[i, alpha]
        dd = M*B.M_STAR*K.sum(axis=1)
        rho = float(np.sum(M**4)/np.sum(M**2)**2)
        c = float(np.sum(M**2*dd)/(np.sum(M**2)*np.sum(dd)))
        ps, st = B.passes(e)[:2]
        st = bool(ps and st)                  # strict passes are a subset of passes (bau_run.py l.81-82)
        rows.append(dict(rho_M=rho, c=c, M2_over_M3=float(M[1]/M[2]), M1_over_M3=float(M[0]/M[2]), passing=bool(ps),
                         strict=bool(st), ml=e.get('ml'), hierarchical=e.get('hierarchical')))
    OUT['cards'][card] = rows
    for lab, sel in (('accepted', rows), ('passing', [r for r in rows if r['passing']]),
                     ('strict', [r for r in rows if r['strict']])):
        if not sel:
            print(f'{card} {lab}: none', flush=True)
            continue
        rh = np.array([r['rho_M'] for r in sel])
        cc = np.array([r['c'] for r in sel])
        print(f'{card} {lab} ({len(sel)}): rho_M in [{rh.min():.4f}, {rh.max():.4f}] (median {np.median(rh):.4f}); '
              f'c in [{cc.min():.4f}, {cc.max():.4f}] (median {np.median(cc):.4f}); '
              f'fraction with c < 0.9: {np.mean(cc < 0.9):.3f}, with rho_M < 0.9: {np.mean(rh < 0.9):.3f}', flush=True)
    for r in [r for r in rows if r['strict']]:
        print(f"    strict pass: rho_M {r['rho_M']:.5f} c {r['c']:.5f} M2/M3 {r['M2_over_M3']:.3e} M1/M3 {r['M1_over_M3']:.3e} "
              f"m1 {r['ml']}", flush=True)
C.jdump(HERE / f'e3f_a2_bau_textures_run{RUN}.json', OUT)
