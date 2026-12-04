"""so10s_posthoc_c4.py -- POST HOC (written after run 1): the two C4 internal checks that the frozen protocol lists
and run 1 did not implement (recorded as a deviation in the RESULTS file).
  (i)  the first-order SO(10) variation of every J_R and K_R' vanishes exactly, for all 45 generators, at a random
       Gaussian-integer point of the 126: d/dt J_R(Sigma + t X Sigma)|_0 = 2 Re <P_R V, act_X V> = 0;
  (ii) C(P_R V) = c_R P_R V exactly, for V = Sigma (x) Sigma (R in Sym2(126)) and W = Sigma (x) conj(Sigma) (R' in
       126 x 126bar), at the same point.
The frozen prefix is checked as in the run script. Log: working/posthoc/so10s_posthoc_c4_output.txt.
"""
import sys, pathlib, time
from fractions import Fraction as Fr
import numpy as np
import so10s_common as CM
from so10s_common import (say, ri, inner, outer, outer_conj, powers, LAG_SYM2, LAG_PH, CV_SYM2, CV_PH, actM,
                          cas2c, basis126, GENS, prefix_hash, ROOT, PROTOCOL, PREFIX_SHA, Tee, HERE)

out_dir = HERE / 'posthoc'
out_dir.mkdir(exist_ok=True)
sys.stdout = Tee(out_dir / 'so10s_posthoc_c4_output.txt')
say(f'Test SO10S -- POST HOC C4 checks -- {time.strftime("%Y-%m-%d %H:%M:%S %z")}')
h = prefix_hash(ROOT / PROTOCOL)
say('frozen_prefix_sha256 =', h, '(PASS)' if h == PREFIX_SHA else '(ABORT)')
if h != PREFIX_SHA:
    sys.exit(2)
say('sha256 so10s_posthoc_c4.py =', CM.sha_file(pathlib.Path(__file__)))
rng = np.random.default_rng(29102026)
bs = basis126()
c = rng.integers(-1, 2, size=126) + 1j * rng.integers(-1, 2, size=126)
sig = ri(sum(ci * b for ci, b in zip(c, bs)))
ok_all = True
for label, V, lag, cv in (('Sym2(126), J_R', outer(sig, sig), LAG_SYM2, CV_SYM2),
                          ('126 x 126bar, K_R\'', outer_conj(sig, sig), LAG_PH, CV_PH)):
    n = len(cv)
    pw = powers(V, n)                       # V, C V, ..., C^n V
    # P_R V as an exact Fraction combination: keep the integer powers and combine coefficients symbolically
    ok_eig = True
    for R, poly in lag.items():
        # C (P_R V) - c_R P_R V = sum_k poly_k (C^{k+1} V - c_R C^k V); must vanish exactly
        den = 1
        for p in poly:
            den = den * p.denominator // np.gcd(den, p.denominator)
        acc_r = np.zeros_like(V[0], dtype=object)
        acc_i = np.zeros_like(V[1], dtype=object)
        for k, p in enumerate(poly):
            ck = int(p * den)
            acc_r = acc_r + ck * (pw[k + 1][0].astype(object) - cv[R] * pw[k][0].astype(object))
            acc_i = acc_i + ck * (pw[k + 1][1].astype(object) - cv[R] * pw[k][1].astype(object))
        ok_eig &= all(x == 0 for x in acc_r.ravel()) and all(x == 0 for x in acc_i.ravel())
    # first-order invariance: <P_R V, act_X V> real part vanishes, for every generator
    ok_inv = True
    for k in range(len(GENS)):
        A = (actM(k, V[0]), actM(k, V[1]))
        ips = [inner(p, A) for p in pw[:n]]
        for R, poly in lag.items():
            re = sum(p * ips[j][0] for j, p in enumerate(poly))
            ok_inv &= (re == 0)
    say(f'[{"PASS" if ok_eig else "FAIL"}] C4 (post hoc) {label}: C(P_R V) = c_R P_R V exactly, every R')
    say(f'[{"PASS" if ok_inv else "FAIL"}] C4 (post hoc) {label}: first-order variation zero for all 45 generators')
    ok_all &= ok_eig and ok_inv
say('all post-hoc C4 checks passed' if ok_all else 'SOME POST-HOC C4 CHECK FAILED')
