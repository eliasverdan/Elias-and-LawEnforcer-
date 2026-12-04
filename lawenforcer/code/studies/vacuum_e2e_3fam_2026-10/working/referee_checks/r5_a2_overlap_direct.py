"""Referee check r5 (E3F check 3d): the A2 overlap formula against a direct reconstruction of Test BAU strict passes.

For the first two strict passes of T0-P(real)|H1 and the first of |H2 (strict = passes() both True, as A2 run 2):
  - re-run the record's mpmath reconstruction (bau_common.Card.point, reconstruct_mp, heavy_basis_mp; imported
    unchanged) from the stored unit-cube point u and class, and compare M and K with the stored values;
  - compute the overlap DIRECTLY from the family matrices, c = Re tr(G^dag G m_D^dag m_D)/(||G||^2 ||m_D||^2), with
    M_R = w G and m_D = V^dag diag(D) V (own numpy, no heavy basis), and rho_M from own singular values of G;
  - compare with A2's c = sum M^2 d/(sum M^2 sum d), d_i = M_i m_* sum_alpha K_i,alpha (e3f_a2_bau_textures_run2.json).
Usage: python r5_a2_overlap_direct.py <run_id>
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
SR = HERE.parents[3]
DEPS = str(SR/'scripts'/'_deps')
sys.path.insert(0, DEPS)
sys.path.insert(0, str(SR/'scripts'))
import numpy as np  # noqa: E402
assert np.__file__.lower().startswith(DEPS.lower()), np.__file__
import bau_common as B  # noqa: E402

T0 = time.time()
RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
d = json.loads((SR/'results'/'bau_run.json').read_text(encoding='utf-8'))
a2 = json.loads((HERE.parent/'e3f_a2_bau_textures_run2.json').read_text(encoding='utf-8'))['cards']
OUT = dict(rows=[])


def log(s):
    print(f'{s}  [{time.time() - T0:.0f} s]', flush=True)


for card_name, hist, nmax in (('T0-P(real)|H1', 'H1', 2), ('T0-P(real)|H2', 'H2', 1)):
    card = B.Card('T0-P(real)', 'R', history=hist)
    strict = [e for e in d['cards'][card_name]['exact'] if e.get('accepted') and all(B.passes(e)[:2])]
    a2s = [r for r in a2[card_name] if r['strict']]
    log(f'{card_name}: {len(strict)} strict passes (A2 run 2: {len(a2s)})')
    for e in strict[:nmax]:
        cls = (int(e['cls']), int(e['sgn']), tuple(int(x) for x in e['bits']))
        p = card.point(np.array(e['u'], float)[None], cls)
        G, ok, vt, cm = B.reconstruct_mp(p['mh'][0], p['V'][0], card.D, card.spec(p, 0, cls), B.IN['w'], cls[2])
        M, mDp, Gd = B.heavy_basis_mp(G, p['V'][0], card.D, B.IN['w'])
        K = B.K_batch(mDp[None], M[None])[0]
        dM = float(np.max(np.abs(M - np.array(e['M']))/np.array(e['M'])))
        dK = float(np.max(np.abs(K - np.array(e['K'])))/np.max(np.abs(np.array(e['K']))))
        V = np.array(p['V'][0])
        mD = V.conj().T @ np.diag(np.asarray(card.D, float)) @ V
        s = np.linalg.svd(B.IN['w']*Gd, compute_uv=False)
        rho = float(np.sum(s**4)/np.sum(s**2)**2)
        c_dir = float(np.real(np.trace(Gd.conj().T @ Gd @ mD.conj().T @ mD))/(np.linalg.norm(Gd)**2*np.linalg.norm(mD)**2))
        # A2's formula from the STORED M, K
        Ms, Ks = np.array(e['M']), np.array(e['K'])
        dd = Ms*B.M_STAR*Ks.sum(axis=1)
        c_a2 = float(np.sum(Ms**2*dd)/(np.sum(Ms**2)*np.sum(dd)))
        match = [r for r in a2s if abs(r['ml'] - e['ml']) < 1e-15]
        c_rec = match[0]['c'] if match else None
        rho_rec = match[0]['rho_M'] if match else None
        row = dict(card=card_name, ml=e['ml'], M_dev=dM, K_dev=dK, own_sv_vs_M=float(np.max(np.abs(np.sort(s) - Ms)/Ms)),
                   rho_direct=rho, rho_A2=rho_rec, c_direct=c_dir, c_formula_stored=c_a2, c_A2_json=c_rec)
        OUT['rows'].append(row)
        log(f"{card_name} strict pass m1 {e['ml']:.6e}: reconstruction vs stored M {dM:.1e}, K {dK:.1e}; own sv(wG) vs M "
            f"{row['own_sv_vs_M']:.1e}; rho_M direct {rho:.6f} (A2 {rho_rec}); c direct tr(G^dag G mD^dag mD)/norms "
            f"{c_dir:.8f}, formula on stored M, K {c_a2:.8f}, A2 json {c_rec}")
(HERE/f'r5_a2_overlap_direct_run{RUN}.json').write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')
log('done')
