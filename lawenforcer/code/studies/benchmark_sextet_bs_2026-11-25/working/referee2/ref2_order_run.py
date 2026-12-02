"""Referee BS2: run the ORDER starts that H_a2 did not run (59-102: mirror, mixed, mixed0, uneq) at H_a2's stored GW
coefficients (out/S2H_H_a2_order_in.npz), with bs_order.py's exact procedure (GL-S sphere_min_lbfgs gtol 1e-10, the
start's ftol; is_D5_S and |X| < 1e-5). Rows -> referee2/ref2_order_H_a2_59_102.jsonl (nothing in out/ is touched).
Usage: py -3.11 -u -B ref2_order_run.py [PART NPARTS]"""
import sys, os, json, time, pathlib
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
import numpy as np
import bs_eng as BE
gr = BE.gr
PART = int(sys.argv[1]) if len(sys.argv) > 1 else 0
NP = int(sys.argv[2]) if len(sys.argv) > 2 else 1
d = np.load(W / 'out' / 'S2H_H_a2_order_in.npz', allow_pickle=True)
t0 = time.time()
R = BE.make_R(str(d['mode']))
S = R.S; C = S.C
ce = d['ce']; starts = d['starts']; names = list(d['names']); groups = list(d['groups']); ftol = d['ftol']
fv = gr.FastVS(S, ce)
n = S.nD5; nL = S.sp['D5_L']
vD5 = float(fv.val_grad(n[None, :])[0][0]); vD5L = float(fv.val_grad(nL[None, :])[0][0])
fn = HERE / f'ref2_order_H_a2_59_102_part{PART}of{NP}.jsonl'
done = set()
if fn.exists():
    done = {json.loads(l)['i'] for l in fn.read_text(encoding='utf-8').splitlines() if l.strip()}
todo = [i for i in range(59, 103) if i % NP == PART and i not in done]
print(f'H_a2 59-102 part {PART}/{NP}: {len(todo)} to do; V(D5) {vD5:+.3e} V(mirror) {vD5L:+.3e}; load {time.time() - t0:.0f} s',
      flush=True)
fh = open(fn, 'a', encoding='utf-8', newline='\n', buffering=1)
for i in todo:
    t1 = time.time()
    v, x = gr.sphere_min_lbfgs(fv, np.array([starts[i]]), gtol=1e-10, ftol=float(ftol[i]))[0]
    info = gr.orbit_info_S(S, x)
    nX = float(np.sqrt(sum(np.linalg.norm(C.tensor(x, f)) ** 2 for f in ('X', 'Y', 'Z') if f in C.nc)))
    big = max(info['normR'], info['normL'])
    isD5 = bool(gr.is_D5_S(info) and nX < 1e-5 * big)
    row = dict(i=i, name=names[i], group=groups[i], value=float(v), isD5=isD5, normX=nX, stab=info['stab'],
               normR=info['normR'], normL=info['normL'], normP=info['normP'], normS=info['normS'],
               sec=round(time.time() - t1, 1), V_D5=vD5)
    fh.write(json.dumps(row) + '\n')
    print(f"  [{i:3d}] {groups[i]:8s} {names[i]}: V {v:+.4e} D5 {isD5} |R| {info['normR']:.4f} |L| {info['normL']:.4f} "
          f"|P| {info['normP']:.4f} |S| {info['normS']:.4f} |X| {nX:.2e} stab {info['stab']} [{row['sec']:.0f} s]", flush=True)
fh.close()
print(f'done {time.time() - t0:.0f} s', flush=True)
