"""Test FG, item 2 cross-check: START F1 with the full one-loop RG on the 96-element basis (content RLPSX).
(a) beta_c(c0) . I(n) at cone points equals the analytic cone formula (fg_cone) and 2B from cw_AB;
(b) run down from Lambda_b = 1e16 to Lambda_b e^-tau (tau = 0.05, 0.5, 2) and minimise V4 globally on the unit sphere
    (multistart: library + cone argmax directions + random); report the minimum and the minimiser's content/stabiliser.
Usage: py -3.11 -u fg_cone_check.py   -> cone_check_F1.jsonl"""
import sys, json, math, time, hashlib, pathlib, glob
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
assert hashlib.sha256((HERE / 'PROTOCOL_FG.txt').read_bytes()).hexdigest() == 'd59f177ff9eb49ee55bbabe76134a535d7ef95d70c4e7d264c0c901f86eaf3b2'
sys.path.insert(0, str(HERE))
import fg_rg as R
PI = math.pi; K16 = 16 * PI * PI
fo = R.FG('RLPSX'); C = fo.C
SIGNS = {'R': 1, 'L': 1, 'X': 1, 'S': -1}
F05 = R.gr.fit_F(0.5)
out = open(HERE / 'cone_check_F1.jsonl', 'a', encoding='utf-8')
mp = C.mask('R') | C.mask('L') | C.mask('X'); mm = C.mask('S')
rng = np.random.default_rng(3)
for lam, fmax, pat in ((1.0, 0.5681, 'D'), (0.1, 0.5681, 'D'), (1.0, 1e-5, 'S')):
    t0 = time.time()
    fam0 = [{'f': fmax * R.PATS[pat][i], 'y': F05['y'] if i == 2 else 0.0, 's': F05['s'] if i == 2 else 0.0} for i in range(3)]
    su = fo.run_up(R.G0, fam0, 1e16)
    g, fam = fo.unpack(su.sol(math.log(1e16)))
    c0 = fo.Q2_start(lam, SIGNS, lam)
    b0 = fo.beta_c(c0, g, fam)
    rec = dict(lam=lam, fmax=fmax, pattern=pat, fit='F', sin2=0.5)
    # (a) cone points
    pts = []
    for _ in range(5):
        n = np.zeros(C.n); p = rng.normal(size=mp.sum()); q = rng.normal(size=mm.sum())
        n[mp] = p / np.linalg.norm(p) / np.sqrt(2); n[mm] = q / np.linalg.norm(q) / np.sqrt(2); pts.append(n)
    files = sorted(glob.glob(str(HERE / f'cone_dir_{lam}_{pat}{fmax}_F.npy')))
    if files:
        pts += list(np.load(files[0]))
    worst_v = 0.0; worst_ab = 0.0; table = []
    for n in pts:
        v0 = c0 @ fo.M.B.val(n)
        bb = b0 @ fo.M.B.val(n)
        U = C.t @ n
        gv = np.array([g[{0: '4', 1: 'L', 2: 'R'}[f]] for f in C.factor]); M2 = (gv[:, None] * gv[None, :]) * (U @ U.T)
        an = 2 * lam**2 + 1.5 * np.sum(M2 * M2)
        for cp in fam:
            MF = sum(cp[s] * fo.M.ys[s](n) for s in fo.ysn); A_ = MF @ MF.conj().T; an -= np.real(np.trace(A_ @ A_))
        an /= K16
        A, B, _ = fo.cw_AB(c0, g, fam, n)
        worst_v = max(worst_v, abs(v0)); worst_ab = max(worst_ab, abs(bb - an) / abs(an), abs(bb - 2 * B) / abs(bb))
        table.append((float(bb), float(an), float(2 * B)))
    rec['V4_on_cone_max'] = float(worst_v); rec['beta_basis_vs_analytic_vs_2B_worst_rel'] = float(worst_ab); rec['beta_table'] = table
    # (b) short runs and global minimisation
    sd = fo.run_down(su, c0, 1e16, tend=math.log(1e16) - 2.0, nsave=50)
    extra = pts[5:] if len(pts) > 5 else []
    rec['runs'] = {}
    for tau in (0.05, 0.5, 2.0):
        c = sd.sol(math.log(1e16) - tau)
        pol = R.flat_first(fo, c, nrand=12, extra_starts=extra)
        v, x = pol[0]
        info = R.orbit_info(fo, x)
        info['Q2'] = sum(SIGNS[k] * C.norm2(x, k) for k in SIGNS)
        rec['runs'][str(tau)] = dict(minV=float(v), info=info, VD5=float(c @ fo.M.B.val(fo.nD5)), second=float(pol[1][0]))
        print(f"F1-RG lam {lam} {pat} {fmax} tau {tau}: global min V4 {v:+.4e} (D5: {rec['runs'][str(tau)]['VD5']:+.4e}); minimiser {info}", flush=True)
    rec['sec'] = round(time.time() - t0, 1)
    out.write(json.dumps(rec, default=lambda o: o.tolist() if hasattr(o, 'tolist') else float(o)) + '\n'); out.flush()
    print(f"F1 check lam {lam} {pat} {fmax}: |V4| on cone <= {worst_v:.1e}; beta basis/analytic/2B worst rel {worst_ab:.1e} ({rec['sec']} s)", flush=True)
