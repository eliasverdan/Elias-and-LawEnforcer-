"""Referee 3, POST HOC, short: single fits (no hop, no pool) with the v_t band released (1e-13..1e-8), from the
stage-C best points of the two (+++) classes, normal ordering. Stores the points."""
import r3_common as C
import numpy as np, json, math
import r3_f as F
import pta2_analyse_lib as L
P, R, A, T = C.P, C.R, C.A, C.T
data, dch = C.datas()
SC = C.jl('pta3_stageC.jsonl')
out = []
for ci in (0, 2):
    q = [q for q in SC if q['cls'] == ci and q['ordering'] == 'NO'][0]
    m2 = A.SignModel(premise='HA', form='V2', signs=R.CLASSES[ci][0], sII=R.CLASSES[ci][1], vt_band=T.VT_WIDE)
    x0 = F.to_wide(R.mk(ci), q['x'])
    r0 = T.residuals_batch(m2, x0[None], data['NO'])[0]
    rec = T.fit_one(m2, data['NO'], x0, None, 3000)
    sm = T.summary(m2, rec['x'], data['NO'])
    pl = sorted(sm['pulls'].items(), key=lambda kv: -abs(kv[1]))[:6]
    print(f'{R.cname(ci)} NO, wide v_t band, single fit from the stage-C best: start chi2 {np.sum(r0[:18]**2):.3f} -> {sm["chi2"]:.4f}, max pull {sm["max_pull"]:.2f}, '
          f'label {T.fit_label(sm["chi2"], sm["max_pull"])}, admissible {T.admissible(rec)}, viol {sm["viol"]:.1e}; v_t {sm["vt"]:.3e} = {sm["vt"]/T.VT_BAND[1]:.2f} x upper band edge = {sm["vt"]/T.VT_BAND[0]:.2f} x lower; '
          f'v126 {sm["v126"]:.4g} window {sm["vwindow"]}; m_light {sm["m_lightest_low_eV"]:.3e}; delta {sm["delta_pmns_deg"]:.1f}; typeII share {sm["typeII_share"]:.2f}; pulls {[(k, round(v, 2)) for k, v in pl]}')
    J = T.jacobian(m2, np.asarray(rec['x']), data['NO'])[:18]
    free = [i for i in range(J.shape[1]) if np.abs(J[:, i]).max() > 0]
    sg = np.linalg.svd(J[:, free], compute_uv=False)
    print(f'   active coordinates {len(free)}, rank {(sg > 1e-8 * sg[0]).sum()}, smallest s.v. {sg[-3:]}')
    out.append(dict(cls=ci, chi2=sm['chi2'], x=np.asarray(rec['x']).tolist(), vt=sm['vt']))
json.dump(out, open(C.HERE / 'r3_k_points.json', 'w'))
