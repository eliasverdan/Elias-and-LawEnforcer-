"""Scoping MD, P2-P6 and the K1 check (PROTOCOL_MD s.2.3-2.4): a boundary direction through GL-JN4's solve3.
 which = 'attractor' (the boundary direction of J28's largest singular value, out/md_space.npz), 'u84', 'u85', 'u86',
 'u93' (GL-JN4's single tied vectors) or 'K1' (K1's own boundary, a check of the chain: it must return K1's a, y, s).
 Each direction is scaled so that |E(m_R)| = 0.0283 at a = 1 (linear response at K1's (y, s)), run from (1, y_K1, s_K1)
 with both signs (K1: its own sign only); for each closed fit: a, y, s, tan b, RP, |E|, M_h V0 and V0_own, long-lived;
 ORDER (44 starts) only if V0 lies in the window and the vacuum is long-lived.

EXPECTED OUTCOME (written before the first run; PROTOCOL_MD Q5): at least three of u84, u85, u86, u93 give no closed fit
with either sign; the attractor's V0 lies outside the window; 'K1' returns K1's (a, y, s) to 1e-8.
RUN 1 RESULTS: 'K1' (md_chains_K1_run1_output.txt): a 1.00000000, y 0.52648114, M_h V0 124.7541; deviation 6.9e-12, PASS.
 'u84', 'u85', 'u86', 'u93' (md_chains_u*_run1_output.txt): no closed fit with either sign (Newton fails from all three
 starts, 21 steps each).

Usage: py -3.11 md_chains.py <which>    Output: md_chains_<which>_run<N>_output.txt (stdout), out/md_chains_<which>.json.
"""
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import md_common as M   # noqa: E402

which = sys.argv[1]
t0 = time.time()
k = M.k1()
p, y, s, sig = k['p'], k['y'], k['s'], k['sig']
ETARGET = 0.0283


def log(msg):
    print(msg, flush=True)


if which == 'attractor':
    z = np.load(M.OUT / 'md_space.npz')
    b = (z['W'] @ z['Vtj'][0])[M.NN:]
    bn = b * ETARGET / float(z['sj'][0])
    signs = (1.0, -1.0)
elif which in ('u84', 'u85', 'u86', 'u93'):
    u = M.E4.u_vec(int(which[1:]))
    J1, E0 = M.response(p, y, s, [u])
    bn = u * ETARGET / float(np.linalg.norm(J1[:, 0]))
    signs = (1.0, -1.0)
elif which == 'K1':
    bn = k['b_dir'] * k['a']
    signs = (1.0,)
else:
    raise SystemExit(f'unknown direction {which}')
out = dict(which=which, setup_sec=M.SETUP_SEC, b=bn.tolist(), runs=[])
log(f'MD chains: {which}; |b| {np.linalg.norm(bn):.6e}  ({time.time() - t0:.0f} s)')
for sg in signs:
    res = M.chain(p, sg * bn, sig, (1.0, y, s))
    if res is None or 'fail' in res:
        out['runs'].append(dict(sign=sg, closed=False, fail=res))
        log(f'  sign {sg:+.0f}: NO CLOSED FIT ({res})  ({time.time() - t0:.0f} s)')
        continue
    lr = M.light_read(p, res['c0'], res['y'], res['s'], sig)
    hg = M.higgs(res['c0'], res['y'], res['s'], sig)
    inwin = bool(M.WINDOW[0] <= hg['Mh_V0'] <= M.WINDOW[1])
    row = dict(sign=sg, closed=True, a=res['a'], y=res['y'], s=res['s'], RG=res['RG'], tb=lr['tb'], RP=lr['RP'],
               Enorm=lr['Enorm'], E=M.vecE(lr['E']).tolist(), gap=lr['gap'], Mh_V0=hg['Mh_V0'], Mh_V0_own=hg['Mh_V0_own'],
               lam_V0=hg['lam_V0'], long_lived=hg['long_lived'], Mh_noK1=hg['Mh_noK1'], conv=hg['conv'], in_window=inwin,
               y_in_window=bool(M.Y_WINDOW[0] <= res['y'] <= M.Y_WINDOW[1]))
    log(f'  sign {sg:+.0f}: a {res["a"]:.8f} y {res["y"]:.8f} s {res["s"]:.8f} tan b {lr["tb"]:.6f} |E| {lr["Enorm"]:.6f} '
        f'RP {lr["RP"]:+.3e}; M_h V0 {hg["Mh_V0"]:.4f} (own {hg["Mh_V0_own"]:.4f}); long-lived {hg["long_lived"]}; in the '
        f'window {inwin}  ({time.time() - t0:.0f} s)')
    if inwin and hg['long_lived'] and which != 'K1':
        od = M.order44(hg['r'], sig, log=log)
        row['ORDER'] = dict(V_D5=od['V_D5'], lowest_other=od['lowest_other'], holds=od['holds'], rows=od['rows'])
        log(f'  ORDER (44 starts): V(D5) {od["V_D5"]:+.4e}; lowest other end {od["lowest_other"]}; holds {od["holds"]}')
    out['runs'].append(row)
    M.dump(f'md_chains_{which}.json', out)
if which == 'K1' and out['runs'] and out['runs'][0]['closed']:
    q = out['runs'][0]
    dev = max(abs(q['a'] - 1.0), abs(q['y'] - y), abs(q['s'] - s))
    out['K1_check'] = dict(dev=dev, verdict='PASS' if dev < 1e-8 else 'FAIL')
    log(f'K1 check: max deviation of (a, y, s) from K1 {dev:.1e} -> {out["K1_check"]["verdict"]}')
M.EN.restore_setting()
out['sec'] = round(time.time() - t0, 1)
M.dump(f'md_chains_{which}.json', out)
log(f'done ({out["sec"]} s)')
