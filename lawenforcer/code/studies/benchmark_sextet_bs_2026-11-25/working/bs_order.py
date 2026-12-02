"""Test BS ORDER worker: L-BFGS on the unit sphere of all fields (GL-S's sphere_min_lbfgs, gtol 1e-10, the start's
ftol) at the GW coefficients of out/TAG_order_in.npz, for the starts with index % NPARTS == PART (or the listed ones).
An end is D5 iff GL-S's is_D5_S (D_R or D_L rank one, Phi, Sigma < 1e-5, stabiliser 12) and |X| < 1e-5 of the
triplet norm. Rows -> out/TAG_order_partPofN.jsonl (rows already there are not repeated).
Usage: py -3.11 -B bs_order.py TAG PART NPARTS [i,j,...]"""
import sys, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bs_eng as BE
gr = BE.gr
OUT = HERE / 'out'
TAG = sys.argv[1]; PART = int(sys.argv[2]); NP = int(sys.argv[3])
ONLY = [int(x) for x in sys.argv[4].split(',')] if len(sys.argv) > 4 else None
d = np.load(OUT / f'{TAG}_order_in.npz', allow_pickle=True)
mode = str(d['mode'])
t0 = time.time()
R = BE.make_R(mode)
S = R.S; C = S.C
ce = d['ce']; starts = d['starts']; names = list(d['names']); groups = list(d['groups']); ftol = d['ftol']
fv = gr.FastVS(S, ce)
n = S.nD5; nL = S.sp['D5_L']
vD5 = float(fv.val_grad(n[None, :])[0][0]); vD5L = float(fv.val_grad(nL[None, :])[0][0])
fn = OUT / f'{TAG}_order_part{PART}of{NP}.jsonl'
done = set()
if fn.exists():
    for ln in fn.read_text(encoding='utf-8').splitlines():
        if ln.strip():
            done.add(json.loads(ln)['i'])
todo = [i for i in range(len(starts)) if i % NP == PART and (ONLY is None or i in ONLY) and i not in done]
print(f'{TAG} part {PART}/{NP}: mode {mode}, {len(starts)} starts, {len(todo)} to do; V(D5) {vD5:+.3e} V(mirror) '
      f'{vD5L:+.3e}; load {time.time() - t0:.0f} s', flush=True)
fh = open(fn, 'a', encoding='utf-8', newline='\n', buffering=1)
for i in todo:
    t1 = time.time()
    x0 = starts[i]
    v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=float(ftol[i]))[0]
    info = gr.orbit_info_S(S, x)
    nX = float(np.sqrt(sum(np.linalg.norm(C.tensor(x, f)) ** 2 for f in ('X', 'Y', 'Z') if f in C.nc)))
    big = max(info['normR'], info['normL'])
    isD5 = bool(gr.is_D5_S(info) and nX < 1e-5 * big)
    row = dict(i=i, name=names[i], group=groups[i], value=float(v), isD5=isD5,
               side=('R' if info['normR'] >= info['normL'] else 'L'), normR=info['normR'], normL=info['normL'],
               normP=info['normP'], normS=info['normS'], normX=nX, rankR=info['rankR'], rankL=info['rankL'],
               stab=info['stab'], v_start=float(fv.val_grad(x0[None, :])[0][0]), sec=round(time.time() - t1, 1),
               V_D5=vD5)
    fh.write(json.dumps(row) + '\n')
    print(f"  [{i:3d}] {groups[i]:8s} {names[i]}: V {v:+.4e} D5 {isD5} ({row['side']}) |R| {info['normR']:.4f} |L| "
          f"{info['normL']:.4f} |P| {info['normP']:.4f} |S| {info['normS']:.4f} |X| {nX:.4f} stab {info['stab']} "
          f"[{row['sec']:.0f} s]", flush=True)
fh.close()
print(f'{TAG} part {PART}: done {time.time() - t0:.0f} s', flush=True)
