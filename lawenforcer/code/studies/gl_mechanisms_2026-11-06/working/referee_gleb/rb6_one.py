"""Item 7: E-3 (c)'s one-number screen redone finely with the referee's own code. At H*'s (y, s): c_m(a) = c_m(0) +
a D_j (D_j = dc_m/db_j by a finite difference of own down-runs, eps 1e-3; c_m is linear in b up to the O(b^2)
back-reaction), the light fit on M4(c_m(a)); 4000 log-spaced |a| per sign over the record's range [0.05, 20] x a0,
a0 = |E_H| / |J_j|. Every sign change of R_G is classified: both ends in the fit domain (0 < y < 3.5, |s| < 3.5) and
continuous (a root candidate), a jump of the lowest state (eigenvector overlap < 0.5), or outside the domain. Candidates
would then need the exact self-consistent solve. Usage: python rb6_one.py -> rb6_one.json"""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import rb_lib as R

HERE = pathlib.Path(__file__).resolve().parent
OUT = R.GLMF / 'gleb' / 'out'
H = [json.loads(l) for l in open(OUT / 'E2_P1.jsonl') if json.loads(l)['kind'] == 'H'][-1]
rc = H['rec']
st = dict(fm=0.4, pat='D', mend=R.MR, g0=R.G0)
S = R.build_model(); ix = R.Idx(S.C); be = R.Beta(S)
JSET = [84, 85, 86, 90, 93, 94, 96]
su = R.up_run(S, st, rc['y'], rc['s'], 1.05 * H['Lb'])
c0 = 1e4 * S.cN.copy(); c0[R.NN:] = 0.0
tm = math.log(R.MR)
cm0 = R.down_run(be, su, c0, H['Lb'], R.MR).sol(tm)
EH = rc['Enorm']; sig = rc['sig']
res = {}
for j in JSET:
    c1 = c0.copy(); c1[j] = 1e-3
    D = (R.down_run(be, su, c1, H['Lb'], R.MR).sol(tm) - cm0) / 1e-3
    HD = np.tensordot(D, S.H_D5, axes=1); H0 = np.tensordot(cm0, S.H_D5, axes=1)
    _, _, EJ, _ = R.light_block(HD, ix)
    a0 = EH / np.linalg.norm(EJ)
    for sg in (1, -1):
        amps = sg * a0 * np.geomspace(0.05, 20, 4000)
        rows = []; hprev = None
        for a in amps:
            Mu, Md, E, _ = R.light_block(H0 + a * HD, ix)
            lf = R.light_fit(Mu, Md, E, sig)
            ov = 1.0 if hprev is None else float(abs(hprev @ lf['h']))
            hprev = lf['h']
            rows.append((float(a), lf['RG'], lf['y'], lf['s'], lf['Enorm'], ov))
        inside = lambda r: 0 < r[2] < 3.5 and abs(r[3]) < 3.5
        ch = []
        for p, q in zip(rows[:-1], rows[1:]):
            if p[1] * q[1] < 0:
                kind = ('jump' if q[5] < 0.5 else ('in-domain' if inside(p) and inside(q) else 'outside'))
                ch.append(dict(a1=p[0], a2=q[0], RG1=p[1], RG2=q[1], y1=p[2], y2=q[2], s1=p[3], s2=q[3], E=q[4], kind=kind,
                               overlap=q[5]))
        ins = [r for r in rows if inside(r)]
        mn = min(ins, key=lambda r: abs(r[1])) if ins else None
        res[f'{j}{"+" if sg > 0 else "-"}'] = dict(a0=a0, changes=ch, n_inside=len(ins),
                                                     min_abs_RG_inside=(None if mn is None else dict(a=mn[0], RG=mn[1], y=mn[2], s=mn[3], E=mn[4])),
                                                     inside_a_range=(None if not ins else [min(abs(r[0]) for r in ins), max(abs(r[0]) for r in ins)]))
        print(f'j {j} sign {sg:+d}: a0 {a0:.4g}; {len(ch)} sign changes: '
              + '; '.join(f'{c["kind"]} at a {c["a2"]:+.4g} (y {c["y1"]:.3g}->{c["y2"]:.3g}, s {c["s1"]:.3g}->{c["s2"]:.3g}, '
                          f'RG {c["RG1"]:+.2e}->{c["RG2"]:+.2e}, |E| {c["E"]:.3g})' for c in ch)
              + f'; in-domain points {len(ins)}' + ('' if mn is None else f', min |RG| there {abs(mn[1]):.3e} at a {mn[0]:+.4g} '
                                                                          f'(y {mn[2]:.3g}, |E| {mn[4]:.3g})'), flush=True)
R.jdump(res, HERE / 'rb6_one.json')
