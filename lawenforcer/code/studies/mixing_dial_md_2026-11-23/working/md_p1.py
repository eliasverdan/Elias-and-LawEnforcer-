"""Scoping MD, P1: minimal mixing (GL-H's model P) at the benchmark's setting (PROTOCOL_MD s.2.2), with control MD-C4.
 - P1-a: (y, s) -> run with zero charged couplings -> M_u, M_d -> glhr_lib.fitP (d = d0) -> (y, s), from K1's (y, s),
   to |dy| + |ds| < 1e-10 (40 iterations at most).
 - P1-b: E_P from model G's closed form at d = d0 (light_eval, light_from: E_P = tan b (lam - w_d0) u0 d0^T); MD-C4;
   realised by the four tied vectors (J4 at P1-a's (y, s)).
 - P1-c: GL-JN4's solve3 on that direction from (1, y, s); model P holds if |RP| < 0.01 rad at the closed point, else
   up to 5 correction rounds (E_P re-derived from the chain's blocks, the direction corrected by J4^{-1}).
 - Read-outs and the Higgs mass (V0, V0_own, long-lived); ORDER (44 starts) only if V0 is in the window.

EXPECTED OUTCOME (written before the first run; PROTOCOL_MD Q3): a model-P fit exists (70 %); its M_h V0 lies in the
window (15 %). MD-C4 passes.
RUN 1 RESULT (md_p1_run1_output.txt, out/md_p1.json): "NO-FIT (fitP)" at the first iteration; MD-C4 not reached.
 Diagnostic md_p1_diag.py (run 1): physics, not a bug. At K1's setting the Hermitian blocks are diagonal in (Phi, Sigma)
 (off-diagonal 1e-7 to 2e-5): M_u eigenvalues 0.0527 (Phi_u), 0.0867 (Sigma_u); M_d 0.0508 (Phi_d), 0.0867 (Sigma_d).
 The lowest PQ-exact down state d0 is pure Phi_d, so model P gives s = XD / (sb sd0) = 2994 (outside (0, 3.5)): with
 d = d0 the b-tau split has no Sigma to come from. K1's own light state has d = (0.0277, -0.9996): mostly Sigma_d.

Usage: py -3.11 md_p1.py    Output: md_p1_run<N>_output.txt (stdout), out/md_p1.json.
"""
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import md_common as M   # noqa: E402

t0 = time.time()
k = M.k1()
p, sig = k['p'], k['sig']
out = dict(setup_sec=M.SETUP_SEC)


def log(msg):
    print(msg, flush=True)


def model_p(Mu, Md, y_in, r):
    """model P at the blocks (Mu, Md): fitP, then model G's closed form at d = d0, E_P and the MD-C4 checks."""
    fp = M.RL.fitP(Mu, Md, y_in, sig)
    if fp is None or not (0 < fp['y'] < 3.5 and abs(fp['s']) < 3.5):
        return None
    y, s = float(fp['y']), float(fp['s'])
    le = M.RL.light_eval(Mu, Md, y, s, sig)
    if le is None:
        return None
    wd, Ud = np.linalg.eigh(Md); d0 = Ud[:, 0]
    if d0 @ le['d'] < 0:
        d0 = -d0
    LS, u0 = M.G.light_from(M.hs, r['bl'], le['d'], math.atan(le['tb']), y, s)
    M4 = np.real(np.asarray(LS['M4']))
    EP = M4[:2, 2:]
    cb, sb = le['cb'], le['sb']
    u0r = np.real(np.asarray(u0))
    h = np.concatenate([cb * u0r, sb * np.asarray(le['d'])])
    w4, U4 = np.linalg.eigh(M4)
    c4 = dict(d_minus_d0=float(np.abs(np.asarray(le['d']) - d0).max()), RG=float(le['RG']),
              eig_resid=float(np.abs(M4 @ h - le['lam'] * h).max()), lam=float(le['lam']), lowest=float(w4[0]),
              lowest_is_lam=bool(abs(w4[0] - le['lam']) < 1e-12 * max(1.0, abs(le['lam']))),
              S1_margin=float(le['S1_margin']))
    return dict(y=y, s=s, tb=float(le['tb']), EP=EP, Enorm=float(np.linalg.norm(EP)), d0=d0, u0=u0r, C4=c4, le=le)


# ---------------------------------------------------------------- P1-a
y, s = k['y'], k['s']
hist = []
status = None
for it in range(40):
    bl = M.blocks(p, y, s)
    if bl is None:
        status = 'NO-FIT (run not admissible)'; break
    mp = model_p(bl['Mu'], bl['Md'], y, bl['r'])
    if mp is None:
        status = 'NO-FIT (fitP)'; break
    dy, ds = mp['y'] - y, mp['s'] - s
    hist.append(dict(it=it, y=mp['y'], s=mp['s'], tb=mp['tb'], dy=dy, ds=ds, Enorm=mp['Enorm']))
    log(f'P1-a it {it}: y {mp["y"]:.10f} s {mp["s"]:.10f} tan b {mp["tb"]:.6f} |E_P| {mp["Enorm"]:.6f} '
        f'(dy {dy:+.2e} ds {ds:+.2e})')
    y, s = mp['y'], mp['s']
    if abs(dy) + abs(ds) < 1e-10:
        status = 'CONVERGED'; break
else:
    status = 'NO-FIT (no convergence)'
out['P1a'] = dict(status=status, hist=hist)
if status != 'CONVERGED':
    out['P1'] = dict(verdict='NO-FIT', reason=status)
    log(f'P1: {status}')
else:
    bl = M.blocks(p, y, s)
    mp = model_p(bl['Mu'], bl['Md'], y, bl['r'])
    c4 = mp['C4']
    c4ok = bool(c4['d_minus_d0'] < 1e-12 and abs(c4['RG']) < 1e-12 and c4['eig_resid'] < 1e-12)
    out['C4'] = dict(c4, verdict='PASS' if c4ok else 'FAIL', S1=c4['lowest_is_lam'],
                     note='code identities decide the control; S1 (the model-P state is the lowest) is physics, '
                          'reported here and decided by the chain (RP)')
    log(f'MD-C4: |d - d0| {c4["d_minus_d0"]:.1e}; RG {c4["RG"]:+.1e}; M4 h - lam h {c4["eig_resid"]:.1e} -> '
        f'{out["C4"]["verdict"]}; S1 (physics): lam {c4["lam"]:.6e}, lowest eigenvalue {c4["lowest"]:.6e}, '
        f'S1 margin {c4["S1_margin"]:+.3e}, lowest is lam {c4["lowest_is_lam"]}')
    log(f'model P (zero charged): y {y:.8f} s {s:.8f} tan b {mp["tb"]:.6f}; E_P {mp["EP"].reshape(-1).tolist()}; '
        f'y in the window [{M.Y_WINDOW[0]}, {M.Y_WINDOW[1]}]: {M.Y_WINDOW[0] <= y <= M.Y_WINDOW[1]}  ({time.time() - t0:.0f} s)')
    # ------------------------------------------------------------ P1-b, P1-c
    cols = [M.E4.u_vec(j) for j in M.SUB]
    J4, E0 = M.response(p, y, s, cols)
    J4i = np.linalg.inv(J4)
    coef = J4i @ (M.vecE(mp['EP']) - E0)
    bP = sum(coef[i] * cols[i] for i in range(4))
    ystart, sstart = y, s
    rounds = []
    final = None
    for rnd in range(6):
        res = M.chain(p, bP, sig, (1.0, ystart, sstart))
        if res is None or 'fail' in res:
            rounds.append(dict(round=rnd, fail=res)); log(f'P1-c round {rnd}: chain failed {res}')
            break
        lr = M.light_read(p, res['c0'], res['y'], res['s'], sig)
        rounds.append(dict(round=rnd, a=res['a'], y=res['y'], s=res['s'], RG=res['RG'], RP=lr['RP'], tb=lr['tb'],
                           Enorm=lr['Enorm'], E=M.vecE(lr['E']).tolist(), coef=coef.tolist()))
        log(f'P1-c round {rnd}: a {res["a"]:.8f} y {res["y"]:.8f} s {res["s"]:.8f} tan b {lr["tb"]:.6f} |E| {lr["Enorm"]:.6f} '
            f'RP {lr["RP"]:+.3e} rad  ({time.time() - t0:.0f} s)')
        if abs(lr['RP']) < 0.01:
            final = (res, lr); break
        mp2 = model_p(np.real(lr['r']['Mu']), np.real(lr['r']['Md']), res['y'], lr['r'])
        if mp2 is None:
            rounds[-1]['note'] = 'model P has no fit at the chain blocks'; break
        dcoef = J4i @ (M.vecE(mp2['EP']) - M.vecE(lr['E']))
        bP = res['a'] * bP + sum(dcoef[i] * cols[i] for i in range(4))
        coef = res['a'] * coef + dcoef
        ystart, sstart = mp2['y'], mp2['s']
    out['P1c'] = rounds
    if final is None:
        out['P1'] = dict(verdict='NOT-REALISED', model_p_zero_charged=dict(y=y, s=s, tb=mp['tb']))
        log('P1: NOT-REALISED')
    else:
        res, lr = final
        hg = M.higgs(res['c0'], res['y'], res['s'], sig)
        inwin = bool(M.WINDOW[0] <= hg['Mh_V0'] <= M.WINDOW[1])
        rec = dict(verdict='REALISED', a=res['a'], y=res['y'], s=res['s'], tb=lr['tb'], RP=lr['RP'], Enorm=lr['Enorm'],
                   E=M.vecE(lr['E']).tolist(), gap=lr['gap'], b_P=bP.tolist(), Mh_V0=hg['Mh_V0'], Mh_V0_own=hg['Mh_V0_own'],
                   lam_V0=hg['lam_V0'], long_lived=hg['long_lived'], Mh_noK1=hg['Mh_noK1'], conv=hg['conv'], v=hg['v'],
                   B=hg['B'], in_window=inwin, y_in_window=bool(M.Y_WINDOW[0] <= res['y'] <= M.Y_WINDOW[1]))
        log(f'P1 realised: y {res["y"]:.8f} tan b {lr["tb"]:.6f} |E| {lr["Enorm"]:.6f}; M_h V0 {hg["Mh_V0"]:.4f} '
            f'(own {hg["Mh_V0_own"]:.4f}; without dK1 {hg["Mh_noK1"]:.4f}); long-lived {hg["long_lived"]}; in the window '
            f'{inwin}  ({time.time() - t0:.0f} s)')
        if inwin and hg['long_lived']:
            od = M.order44(hg['r'], sig, log=log)
            rec['ORDER'] = dict(V_D5=od['V_D5'], lowest_other=od['lowest_other'], holds=od['holds'], rows=od['rows'])
            log(f'P1 ORDER (44 starts): V(D5) {od["V_D5"]:+.4e}; lowest other end {od["lowest_other"]}; holds {od["holds"]}')
        out['P1'] = rec
M.EN.restore_setting()
out['sec'] = round(time.time() - t0, 1)
M.dump('md_p1.json', out)
log(f'done ({out["sec"]} s)')
