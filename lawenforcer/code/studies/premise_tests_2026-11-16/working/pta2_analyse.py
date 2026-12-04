"""Test PT-A2: tables and the frozen words from pta2_jobs.jsonl (protocol ../PROTOCOL_PTA2.txt).
Usage (engine's interpreter, thread pins set): python pta2_analyse.py > pta2_analyse_output.txt"""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pta2_run as R
import numpy as np
A = R.A
T = A.T
sv = lambda M: float(np.linalg.svd(M, compute_uv=False)[0])
recs = R.load()
data = {o: T.data_at(T.MR, o, 'SK', None, True) for o in ('NO', 'IO')}
mir = lambda d: min(d % 360, (360 - d) % 360)          # phase up to the lepton mirror, in [0, 180]

print('STAGE 1 (global search, BUDGET_PRIMARY, record windows, NuFIT 6.0)')
for ordr in ('NO', 'IO'):
    for ci in range(4):
        rows = sorted([q for q in recs if q['stage'] == 1 and q['cls'] == ci and q['ordering'] == ordr],
                      key=lambda q: q['tag'])
        print(f"  {ordr} {R.cname(ci)}: " + ', '.join(
            f"{q['tag']}: {'none' if q['chi2'] is None else format(q['chi2'], '.3f')}{'*' if q.get('s2_capped') else ''}"
            for q in rows))
print('  (* = stage-2 rounds capped while still falling)')

print('\nSTAGE 2 (basin hopping)')
for ordr in ('NO', 'IO'):
    for ci in range(4):
        for q in [q for q in recs if q['stage'] == 2 and q['cls'] == ci and q['ordering'] == ordr]:
            print(f"  {ordr} {R.cname(ci)} {q['tag']}: {q['label']} chi2 {q['chi2']:.4f} max pull {q['max_pull']:.2f}; "
                  f"delta {q['delta_pmns_deg']:.1f} (mirror class {mir(q['delta_pmns_deg']):.1f}); m_light "
                  f"{q['m_lightest_eV']:.3e} eV; history {[round(v, 2) for v in q['history']]}")


def detail(q, dat, scales='programme'):
    ci = q['cls']
    model = R.mk(ci, scales)
    x = np.asarray(q['x'])
    mm = model.matrices(x[None, :])
    g = {k: mm[k][0] for k in ('Mu', 'Md', 'Me', 'MD', 'H', 'F', 'G')}
    r, s, v126 = float(mm['r'][0].real), float(mm['s'][0].real), float(mm['v126'][0])
    herm = max(np.abs(M - M.conj().T).max() / np.abs(M).max() for M in (g['Mu'], g['Md'], g['Me'], g['MD']))
    comm = np.abs(g['H'] @ g['F'] - g['F'] @ g['H']).max()
    print(f"    H diag {np.diag(g['H']).real.tolist()}")
    print(f"    F diag {np.diag(g['F']).real.tolist()}")
    print(f"    G' (01,02,12) {[float(g['G'].imag[i, j]) for i, j in ((0, 1), (0, 2), (1, 2))]}")
    print(f"    r {r:.4g}, s {s:.4g}, t_u {mm['tu'][0].real:.4g}, t_e {mm['te'][0].real:.4g}, t_D {mm['tD'][0].real:.4g}, "
          f"v126 {v126:.4g} (window {q['vwindow']}), v_t {q['vt']:.4g} (band {model.vt_band}), cI {q['cI']:.3g}, cII {q['cII']:.3g}")
    edge = []
    if scales == 'programme':
        lo, hi = q['vwindow']
        if abs(v126 - lo) < 0.01 * lo or abs(v126 - hi) < 0.01 * hi:
            edge.append('v126')
        if abs(q['vt'] / model.vt_band[0] - 1) < 0.01 or abs(q['vt'] / model.vt_band[1] - 1) < 0.01:
            edge.append('v_t')
    print(f"    on a window edge: {edge or 'no'}; Hermiticity {herm:.1e}; |[H,F]| {comm:.1e}; theta_tree {q['theta_tree']:.4f}")
    pl = sorted(q['pulls'].items(), key=lambda kv: -abs(kv[1]))
    print('    pulls: ' + ', '.join(f'{k} {v:+.2f}' for k, v in pl))
    print(f"    delta_PMNS {q['delta_pmns_deg']:.1f} or {360 - q['delta_pmns_deg']:.1f} deg; m_lightest {q['m_lightest_eV']:.3e} eV; "
          f"m_bb {q['mbb_eV']:.2e} eV; heavy {['%.2e' % m for m in q['heavy_masses_GeV']]}; type-II share {q['typeII_share']:.2f}")
    J = T.jacobian(model, x, dat)[:T.NOBS]
    free = [i for i in range(J.shape[1]) if np.abs(J[:, i]).max() > 0]
    sg = np.linalg.svd(J[:, free], compute_uv=False)
    print(f"    Jacobian of the 18 pulls: {len(free)} active coordinates, singular values {sg[0]:.2e} ... "
          f"{sg[-3]:.2e} {sg[-2]:.2e} {sg[-1]:.2e}; rank (rel 1e-8) {int((sg > 1e-8 * sg[0]).sum())}")
    # Yukawa couplings, one-bidoublet completion
    Ad, Bd = (3 * g['Md'] + g['Me']) / 4, (g['Md'] - g['Me']) / 4
    Au, Bu = (3 * g['Mu'] + g['MD']) / 4, (g['Mu'] - g['MD']) / 4
    room = T.VH ** 2 - v126 ** 2 * (1 + (r * s) ** 2)
    ok = room > 0
    if ok:
        kd = math.sqrt(room / (1 + r ** 2))
        Y = (r * Au - Ad) / (kd * (r * r - 1)); Yt = (r * Ad - Au) / (kd * (r * r - 1))
        rs = r * s
        S = (rs * Bu - Bd) / (v126 * (rs * rs - 1)); St = (rs * Bd - Bu) / (v126 * (rs * rs - 1))
        f = g['F'] / v126
        ys = [sv(Y), sv(Yt), sv(S), sv(St), sv(f)]
        print(f"    Yukawa couplings (largest singular values) Y {ys[0]:.3f}, Yt {ys[1]:.3f}, S {ys[2]:.3f}, St {ys[3]:.3f}, "
              f"Majorana {ys[4]:.3f}; k_d {kd:.3f} GeV; all <= sqrt(4 pi): {max(ys) <= T.YUK_PERT}")
        return max(ys) <= T.YUK_PERT
    print('    no VEV completion (sum rule exhausted)')
    return False


print('\nWORDS')
for ordr in ('NO', 'IO'):
    s2 = sorted([q for q in recs if q['stage'] == 2 and q['ordering'] == ordr], key=lambda q: q['chi2'])
    if not s2:
        print(f'  {ordr}: no stage-2 record'); continue
    b = s2[0]
    print(f"  {ordr}: best after stage 2 is class {b['cname']} ({b['tag']}): {b['label']}, chi2 {b['chi2']:.4f}")
    pert = detail(b, data[ordr])
    fits = b['label'] != 'POOR' and pert
    print(f"  {ordr}: PT-A2 {'FITS' if fits else 'FAILS'}")
    if fits:
        same = [q for q in s2 if q['cls'] == b['cls']]
        if len(same) >= 2:
            a, c = same[0], same[1]
            rep = (abs(a['chi2'] - c['chi2']) < 0.5 and abs(a['m_lightest_eV'] / c['m_lightest_eV'] - 1) < 0.10
                   and abs(mir(a['delta_pmns_deg']) - mir(c['delta_pmns_deg'])) < 5)
            print(f"  {ordr}: the two hops in that class: chi2 {a['chi2']:.4f} / {c['chi2']:.4f}, m_lightest "
                  f"{a['m_lightest_eV']:.3e} / {c['m_lightest_eV']:.3e}, phase {mir(a['delta_pmns_deg']):.1f} / "
                  f"{mir(c['delta_pmns_deg']):.1f} -> {'REPRODUCED' if rep else 'SINGLE-BASIN'}")
        else:
            print(f'  {ordr}: one hop only in that class -> SINGLE-BASIN')

print('\nEVERY NON-POOR STAGE-2 POINT (normal ordering), other than the best')
s2 = sorted([q for q in recs if q['stage'] == 2 and q['ordering'] == 'NO'], key=lambda q: q['chi2'])
for q in s2[1:]:
    if q['label'] != 'POOR':
        print(f"  class {q['cname']} {q['tag']}: {q['label']} chi2 {q['chi2']:.4f}")
        detail(q, data['NO'])

print('\nSTAGE 3 (no word)')
for q in [q for q in recs if q['stage'] == 3]:
    print(f"  class {q['cname']} {q['tag']}: {q['label']} chi2 {q['chi2']:.4f} max pull {q['max_pull']:.2f}; delta "
          f"{q['delta_pmns_deg']:.1f}; m_light {q['m_lightest_eV']:.3e}; largest pulls "
          f"{[(k, round(v, 2)) for k, v in sorted(q['pulls'].items(), key=lambda kv: -abs(kv[1]))[:4]]}")
