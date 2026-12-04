"""Referee of Check ST: extra ORDER starts at T1 (my seeds), at the boundary built in ref_st.c0_own.
Usage: py -3.11 ref_order.py <tag> <seed> <max_sec> <mode> [<mode> ...]
modes: full (random on the whole sphere), RS (random in the Delta_R and Sigma blocks, each normalised),
       S (random Sigma only), RLPS (the four blocks, each normalised), kickS (D5 + 0.3 * random Sigma unit vector).
The modes are cycled. The tie makes the boundary quartic O(n)-symmetric between the triplet and Sigma norms, so the
R-S starts are the ones the check's 103 starts cover least (its Sigma starts are the 9 special ones)."""
import json, sys, time
import numpy as np
import ref_st as RS
HE = RS.HE; R = RS.R; gr = RS.gr; EN = RS.EN; log = RS.log
T1 = (1.0, 0.3, 1.0); X = (1.1028419644652485, 0.529401065494269, 0.005974417959309834)
tag, seed, max_sec = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]); modes = sys.argv[4:]
RS.setting(); t0 = time.time()
c0 = RS.c0_own(*T1, X[0])
r = HE.evaluate(R, c0, X[1], X[2], want_gw=True)
ce = np.asarray(r['gw']['c_e']); fv = gr.FastVS(R.S, ce); C = R.S.C; n = R.S.nD5
blk = {nm: np.arange(C.off[nm], C.off[nm] + 2 * C.nc[nm]) for nm in ('R', 'L', 'P', 'S')}
vD5 = float(fv.val_grad(n[None, :])[0][0]); vL = float(fv.val_grad(R.S.sp['D5_L'][None, :])[0][0])
log(f'{tag}: V(D5) {vD5:+.3e} V(mirror) {vL:+.3e} mu_e {r["gw"]["mu_e"]:.6e} [{time.time() - t0:.0f} s]')
rng = np.random.default_rng(seed); rows = []; j = 0
def start(mode):
    x = np.zeros(C.n)
    if mode == 'full':
        x = rng.normal(size=C.n)
    elif mode == 'kickS':
        k = np.zeros(C.n); k[blk['S']] = rng.normal(size=len(blk['S'])); x = n + 0.3 * k / np.linalg.norm(k)
    else:
        for b in {'RS': ('R', 'S'), 'S': ('S',), 'RLPS': ('R', 'L', 'P', 'S')}[mode]:
            k = rng.normal(size=len(blk[b])); x[blk[b]] = k / np.linalg.norm(k)
    return x / np.linalg.norm(x)
while time.time() - t0 < max_sec:
    mode = modes[j % len(modes)]; x0 = start(mode); t1 = time.time()
    v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=1e-14)[0]
    info = gr.orbit_info_S(R.S, x)
    rows.append(dict(j=j, mode=mode, v_start=float(fv.val_grad(x0[None, :])[0][0]), value=float(v),
                     isD5=bool(gr.is_D5_S(info)), normR=info['normR'], normL=info['normL'], normP=info['normP'],
                     normS=info['normS'], stab=info['stab'], sec=round(time.time() - t1, 1)))
    q = rows[-1]
    log(f"  [{j}] {mode:5s} V {v:+.6e} D5 {q['isD5']} |R| {q['normR']:.4f} |L| {q['normL']:.4f} |P| {q['normP']:.4f} "
        f"|S| {q['normS']:.4f} stab {q['stab']} [{q['sec']:.0f} s]")
    (RS.OUT / f'REFORDER_{tag}.json').write_text(json.dumps(dict(tag=tag, seed=seed, V_D5=vD5, V_D5L=vL, rows=rows,
                                                 sec=round(time.time() - t0, 1)), indent=1), encoding='utf-8')
    j += 1
log(f"=== {tag}: {len(rows)} starts; lowest {min(z['value'] for z in rows):+.3e}; below -1e-9: "
    f"{sum(z['value'] < -1e-9 for z in rows)}; D5 ends {sum(z['isD5'] for z in rows)} [{time.time() - t0:.0f} s]")
EN.restore_setting()
