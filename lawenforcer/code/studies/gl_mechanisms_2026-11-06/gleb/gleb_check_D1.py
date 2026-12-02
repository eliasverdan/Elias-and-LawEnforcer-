"""GL-EB check for deviation D1 (machinery; not decisive): the Broyden-accelerated fixed point against GL-HE's plain
iteration at GL-HE's stage A point (GL-HR idx 134, lambda_N = 1; not a B1 point), from GL-HR R6's (y, s), with the
copy's A boundary (out/A.json b). Reports the converged (y, s), R_G and the number of evaluations of each method, and
the deviation from A.json's (y, s).
Usage: python gleb_check_D1.py"""
import sys, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gleb_lib as EB
VE = EB.VE
CT = EB.Controlled()
A = json.load(open(EB.VEND / 'out' / 'A.json'))
b = np.zeros(EB.KTOT - EB.NN)
for j, v in A['b_nonzero'].items():
    b[int(j) - EB.NN] = v
c0 = VE.c0_L1(CT.R, VE.P134, b)
st, Lb, sig = VE.ST, VE.LB, VE.R6['sig']
out = {}
for meth in ('plain', 'broyden'):
    CT.fp_method = meth
    n0 = [0]
    orig = CT.evaluate

    def counting(*a, **k):
        n0[0] += 1
        return orig(*a, **k)
    CT.evaluate = counting
    t0 = time.time()
    lf, r = CT.fixed_point(st, Lb, c0, sig, VE.R6['y'], VE.R6['s'], tol=1e-11)
    CT.evaluate = orig
    out[meth] = dict(y=lf['y'], s=lf['s'], RG=lf['RG'], nev=n0[0], sec=time.time() - t0,
                     dev_y=abs(lf['y'] - A['y']), dev_s=abs(lf['s'] - A['s']))
    EB.log(meth, out[meth])
EB.log('broyden - plain: dy', abs(out['broyden']['y'] - out['plain']['y']), 'ds', abs(out['broyden']['s'] - out['plain']['s']))
json.dump(EB.clean(out), open(HERE / 'gleb_check_D1_output.json', 'w'), indent=1)
