"""GL-EB E-2 (decisive run; protocol ../working/GLEB_PROTOCOL.txt s.3.2): controlled E at B1 (GL-HE's method), at the
E-1 targets of one corner point, then the controlled 125.2 GeV point (H steps).
Usage: python gleb_e2.py <k>     k = 0: P1; k = 1: P2 (reads out/E1_P<k+1>.jsonl)
Output: out/E2_P<k+1>.jsonl (grid targets, kind 'grid'; H steps, kind 'H'); printed output gleb_e2_P<k+1>_run<N>_output.txt."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gleb_lib as EB
HASH = EB.assert_frozen()
log = EB.log
k = int(sys.argv[1])
name, lab, st, Lb, sig = EB.corner_points()[k]
E1 = [json.loads(l) for l in open(HERE / 'out' / f'E1_P{k + 1}.jsonl')]
fout = open(HERE / 'out' / f'E2_P{k + 1}.jsonl', 'a', encoding='utf-8')
log(f'GL-EB E-2 P{k + 1}: {name} {lab} Lambda_b {Lb:.6e} branch {sig:+d}; protocol {HASH[:16]}')


def c13(r):
    return bool(r.get('C13'))


def mh(r):
    return ((r.get('match') or {}).get('Mh'))


# grid targets (s.3.2 a): declared C1-C3, |E| <= E_MAX, declared M_h in E2_MH; if none: the C1-C3 one nearest 125.2
T = [r for r in E1 if c13(r) and r.get('Enorm', 1) <= EB.E_MAX and mh(r) is not None and EB.E2_MH[0] <= mh(r) <= EB.E2_MH[1]]
if not T:
    cand = [r for r in E1 if c13(r) and r.get('Enorm', 1) <= EB.E_MAX and mh(r) is not None]
    T = sorted(cand, key=lambda r: abs(mh(r) - EB.MH_TARGET))[:1]
log(f'  {len(T)} grid targets: tan b {[r["tb_target"] for r in T]}')
CT = EB.Controlled()
DEC = EB.Declared()
CTRL = []


def run_target(kind, tb, y, s, dec):
    t0 = time.time()
    dirn = EB.target_direction(CT, st, Lb, EB.LN, sig, y, s)
    rec = EB.solve_direction(CT, st, Lb, EB.LN, dirn['bhat'], sig, y, s, logf=log)
    out = dict(kind=kind, point=f'P{k + 1}', name=name, label=lab, Lb=Lb, lN=EB.LN, tb_target=tb, y_target=y, s_target=s,
               declared=dict(Mh=mh(dec), lam=(dec.get('match') or {}).get('lam_mR'), Enorm=dec.get('Enorm'),
                             iv_CW=((dec.get('match') or {}).get('iv') or {}).get('Delta_iv_CW'), C13=c13(dec),
                             all=dec.get('all'), Lam_h=(dec.get('match') or {}).get('Lam_h'),
                             K=(dec.get('match') or {}).get('K'), B=dec.get('B')),
               bhat=dirn['bhat'][[j - EB.NN for j in CT.SUB]].tolist(), J=dirn['J'], J_sv=dirn['J_sv'],
               J_imag=dirn['J_imag'], lin=dirn.get('lin'), lstsq_res=dirn['lstsq_res'], E_target=dirn['E_target'],
               target_info=dirn['target_info'], rec=rec, sec=time.time() - t0)
    fout.write(json.dumps(EB.clean(out)) + '\n'); fout.flush()
    log(f'  {kind} tan b {tb}: declared M_h {mh(dec)} -> controlled {EB.summary(rec)} ({time.time() - t0:.0f} s)')
    if rec.get('C13') and mh(rec) is not None:
        CTRL.append((tb, mh(rec), y, s))
    return out


for r in T:
    run_target('grid', r['tb_target'], r['y'], r['s'], r)

# H steps (s.3.2 b): the controlled 125.2 GeV point by linear interpolation / secant in the target tan b
for step in range(EB.H_STEPS):
    pts = sorted(CTRL)
    if len(pts) < 2:
        log('  H: fewer than two controlled C1-C3 records with M_h; no H step'); break
    tb_new = None
    for (t1, m1, *_), (t2, m2, *_) in zip(pts[:-1], pts[1:]):
        if (m1 - EB.MH_TARGET) * (m2 - EB.MH_TARGET) <= 0 and m1 != m2:
            tb_new = t1 + (EB.MH_TARGET - m1) * (t2 - t1) / (m2 - m1); break
    if tb_new is None:
        near = sorted(pts, key=lambda p: abs(p[1] - EB.MH_TARGET))[:2]
        (t1, m1, *_), (t2, m2, *_) = sorted(near)
        if m1 == m2:
            break
        tb_new = t1 + (EB.MH_TARGET - m1) * (t2 - t1) / (m2 - m1)
        tb_new = float(min(max(tb_new, min(EB.E1_TB)), max(EB.E1_TB)))
    if any(abs(tb_new - p[0]) < 1e-7 for p in pts):
        log(f'  H: tan b {tb_new} already computed; stop'); break
    nb = min(pts, key=lambda p: abs(p[0] - tb_new))
    u = EB.u_of(nb[2], nb[3], sig, st.yb, st.ytau)
    root = DEC.root(st, Lb, sig, tb_new, 0.97 * u, 1.03 * u)
    if root is None:
        log(f'  H: no declared root at tan b {tb_new}'); break
    dec = DEC.chain(st, Lb, sig, root[0], root[1], ignore_S2=True)
    out = run_target('H', tb_new, root[0], root[1], dec)
    m = mh(out['rec'])
    if out['rec'].get('all'):
        log(f'  H: feasible controlled point at tan b {tb_new}: M_h {m}'); break
log('done')
