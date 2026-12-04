"""Check ST-R, diagnostic for the failed control STR-C1 (DEVIATIONS_STR D2): is the 3.7e-14 difference in E_R6 a
rounding effect of the BLAS thread setting? Runs the rule at K1's boundary and prints the deviations from the stored
RULE_tied.json. Run twice: with and without OPENBLAS/OMP/MKL_NUM_THREADS=1. Writes nothing."""
import sys, os
sys.argv = sys.argv[:1]
import str_run as S
np = S.np
rl, bfull = S.rule_at(1.0, dict(S.HE.P134))
k = S.RULE_K1
print('threads env', os.environ.get('OPENBLAS_NUM_THREADS'), os.environ.get('OMP_NUM_THREADS'))
print('max |b - stored|', float(np.abs(np.array(rl['b']) - np.array(k['b'])).max()), 'rel', float(np.abs(np.array(rl['b'])/np.array(k['b']) - 1).max()))
print('max |E_R6 - stored|', float(np.abs(np.array(rl['E_R6']) - np.array(k['E_R6'])).max()), '|E_R6|', rl['E_R6_norm'])
print('J_sv dev', float(np.abs(np.array(rl['J_sv']) - np.array(k['J_sv'])).max()), 'residual', rl['residual'], 'stored', k['residual'])
