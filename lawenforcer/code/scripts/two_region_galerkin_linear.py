"""two_region_galerkin_linear.py -- the linear (Josephson / alignment) term of the interface potential.
Derivation (report sec. 3): in the M -> infinity limit, to first order in D_in,
  Delta Tr (H + s)^(-1) = -(1/2) Tr(S D_in) s^(-3/2) + O(D_in^2),   S = sgn P,
so  I_F3 = -(1/2) Tr(S D_in) sum_p c_p (-t)^p (a t)^(1/2 - p)/Gamma(3/2 - p) + O(D_in^2)
(F3(m) = e^{-a m} sum_p c_p m^p);  heat kernel: I = -sqrt(t/pi) Tr(S D_in) + O(D_in^2).
Tr(S D_E(0,H)) = 2 c_P Re Tr(H_out^dag H_in)/|..|:  P_a: 2 Re Tr H;  P_a(U): 2 Re Tr((U U^T)^dag H);  P_c: (2/sqrt5) Re Tr H;  P_b: 0.
Checked here by symmetric finite differences (eps = 1e-3, 3e-4) at M = infinity and at finite M, O1 and O2, both cutoffs.
Agent tag galerkin.  Run with python -B.  Log: results/two_region_galerkin_linear_runN_output.txt
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
from math import gamma as Gam
from two_region_galerkin_engine import *

TS = (0.3, 1.0, 3.0)

def lin_coeff_pred(cut, t):
    a = cut.a
    return -0.5*sum(c*(-t)**p*(a*t)**(0.5 - p)/Gam(1.5 - p) for p, c in enumerate(cut.c3))

if __name__ == '__main__':
    rng = np.random.default_rng(3)
    Hr = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); Hr = normH(Hr + Hr.T)
    U = haar_unitary(8, np.random.default_rng(1000))
    Ps = (('P_a', P_a()), ('P_a(U1)', P_aU(U)), ('P_b', P_b()), ('P_c', P_c()), ('P_even (control)', P_even()))
    print('linear term: dI/d eps at eps = 0 for H_in = eps H_rand (symmetric differences), vs prediction  coef(t) Tr(S D_in(H_rand))')
    for cut in (HEAT, SSTEP):
        print(f'\ncutoff {cut.name}:  coef(t) = {[round(lin_coeff_pred(cut, t), 8) for t in TS]}  (heat: -sqrt(t/pi) = {[round(-np.sqrt(t/np.pi), 8) for t in TS]})')
        for nm, P in Ps:
            S = sgn_matrix(P)
            D1 = DE(np.zeros((2, 2)), Hr)
            trSD = np.trace(S @ D1).real
            Ho = P[np.ix_(range(16), range(16, 32))]
            print(f'  {nm:16s} Tr(S D_in) = {trSD:+.6f}   2 Re Tr H = {2*np.trace(Hr).real:+.6f}   ratio {trSD/(2*np.trace(Hr).real):+.6f}')
            for eps in (1e-3, 3e-4):
                Dp = DE(np.zeros((2, 2)), eps*Hr); Dm = DE(np.zeros((2, 2)), -eps*Hr)
                rp = jost_trace(Dp, None, TS, cutoffs=(cut,), Minf_sign=S); rm = jost_trace(Dm, None, TS, cutoffs=(cut,), Minf_sign=S)
                num = [(rp[(cut.name, t)] - rm[(cut.name, t)])/(2*eps) for t in TS]
                pred = [lin_coeff_pred(cut, t)*trSD for t in TS]
                print(f'     M=inf eps={eps:.0e}: numeric {np.round(num, 7)}  predicted {np.round(pred, 7)}')
            for M in (10.0, 30.0):
                for var in ('O1', 'O2'):
                    eps = 1e-3
                    Dp = DE(np.zeros((2, 2)), eps*Hr); Dm = DE(np.zeros((2, 2)), -eps*Hr)
                    f = lambda D: jost_trace(D, M*P if var == 'O2' else D + M*P, TS, cutoffs=(cut,))
                    rp = f(Dp); rm = f(Dm)
                    print(f'     {var} M={M:4.0f}: numeric {np.round([(rp[(cut.name, t)] - rm[(cut.name, t)])/(2*eps) for t in TS], 7)}')
