"""a_c_record.py -- control M1(c), part 1: run the RECORD's own S1(i) machinery (SR/scripts/dip_common.py, imported
read-only, no bytecode written) on the record's (P) datum, seed 20260928, and save the datum, V1 and V2 (as odd-operator
blocks) to c_record.npz in this folder, with the U_PQ residuals at the record's three phases.
Expected (record: SR/results/dip_structure_run1_output.txt l.217-228): rank V1 = 40, rank V2 = 208, U_PQ residuals
0.7690, 0.7625, 0.8084 at g = 5.9297, 3.5172, 6.1175."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.dont_write_bytecode = True
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = pathlib.Path(str(_REPO / "code/scripts"))
sys.path.insert(0, str(SCRIPTS))
import dip_common as C          # noqa: E402  (imports pt_engine first, which puts scripts/_deps on sys.path)
import numpy as np              # noqa: E402
import time                     # noqa: E402

t0 = time.time()
print('numpy', np.__version__, 'from', np.__file__)
g3 = C.make_geometry('abstract', 3, log=print)
main = C.s1i_main(g3, seed=C.SEED_S1I, kinds=('P',), log=print)
m = main['P']
d = m['datum']
D = d['D']
Q1, Q2 = m['V1']['Q'], m['V2']['Q']
rng = np.random.default_rng(20260928 + 14)          # the record's S1 stream: bs then gs
bs = rng.uniform(0, 2 * np.pi, 3)
gs = rng.uniform(0, 2 * np.pi, 3)
print('S1 phases b =', np.round(bs, 4), ' g =', np.round(gs, 4))
res = []
for x in gs:
    c = C.covariance_residual(g3, D, Q2, g3.U_PQ(x))
    res.append((float(x), c['residual'], c['vector'], c['subspace']))
    print('U_PQ(%.4f): residual %.4e (vector %.3e, principal angle %.3e)' % (x, c['residual'], c['vector'], c['subspace']))
# V1, V2 operators -> blocks (K = D[pR, pL], MR = D[aR, pR], ML = D[aL, pL])
n8 = 24
sl = {nm: slice(k * n8, (k + 1) * n8) for k, nm in enumerate(('pL', 'pR', 'aL', 'aR'))}
def blocks(Q):
    X = g3.from_coords(Q.T)
    return X[:, sl['pR'], sl['pL']], X[:, sl['aR'], sl['pR']], X[:, sl['aL'], sl['pL']]
K1, MR1, ML1 = blocks(Q1)
K2, MR2, ML2 = blocks(Q2)
np.savez(HERE / 'c_record.npz', Yu=d['Yu'], Yd=d['Yd'], Y15u=d['Y15u'], Y15d=d['Y15d'], F=d['F'], D=D,
         K1=K1, MR1=MR1, ML1=ML1, K2=K2, MR2=MR2, ML2=ML2, gs=gs, res=np.array(res),
         rank1=m['V1']['rank'], rank2=m['V2']['rank'])
print('rank V1 = %d, rank V2 = %d, rank V2 + 500 = %d' % (m['V1']['rank'], m['V2']['rank'], m['V2ext']['rank']))
print('saved c_record.npz; %.1f s' % (time.time() - t0))
