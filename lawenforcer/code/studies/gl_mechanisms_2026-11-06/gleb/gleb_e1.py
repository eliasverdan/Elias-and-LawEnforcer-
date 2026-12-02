"""GL-EB E-1 (decisive run; protocol ../working/GLEB_PROTOCOL.txt s.3.1): the declared-E map along tan b -> 1 at the
two corner points, with GL-HS's chain (83-element model, glhs_lib) and S2 dropped. The declared-E reading; it locates
the targets of E-2 and is not the verdict.
Usage: python gleb_e1.py <k>     k = 0: P1 = (0.4, D) L_c, branch -;  k = 1: P2 = (1e-5, H) LO, branch +
Output: out/E1_P<k+1>.jsonl (one record per tan b), printed output gleb_e1_P<k+1>_run<N>_output.txt."""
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
TB = EB.E1_TB
# the record's model-G roots at tan b 0.90 (GL-HS referee, working/referee_glhs/r_tb1_*.jsonl): continuation seeds
SEED = {0: (0.7508914780548308, 0.020820559645201252), 1: (0.6168217553470876, 0.0044643233588155164)}
(HERE / 'out').mkdir(exist_ok=True)
fout = open(HERE / 'out' / f'E1_P{k + 1}.jsonl', 'a', encoding='utf-8')
log(f'GL-EB E-1 P{k + 1}: {name} {lab} Lambda_b {Lb:.6e} branch {sig:+d}; protocol {HASH[:16]}')
DEC = EB.Declared()
u = EB.u_of(*SEED[k], sig, st.yb, st.ytau)
t0 = time.time()
for tb in TB:
    root = DEC.root(st, Lb, sig, tb, 0.97 * u, 1.03 * u)
    if root is None:
        root = DEC.root(st, Lb, sig, tb, 0.85 * u, 1.15 * u)
    rec = dict(point=f'P{k + 1}', name=name, label=lab, Lb=Lb, tb_target=tb)
    if root is None:
        rec.update(fail='noroot')
    else:
        rec.update(DEC.chain(st, Lb, sig, root[0], root[1], ignore_S2=True))
        u = EB.u_of(root[0], root[1], sig, st.yb, st.ytau)
    fout.write(json.dumps(EB.clean(rec)) + '\n'); fout.flush()
    sm = EB.summary(rec)
    log(f'  tan b {tb}: S1 {rec.get("S1")} S3 {rec.get("S3")} |E| {rec.get("Enorm", float("nan")):.5f} {sm} '
        f'({time.time() - t0:.0f} s)')
log('done')
