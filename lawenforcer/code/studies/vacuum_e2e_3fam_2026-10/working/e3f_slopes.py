"""E3F scope numbers (reported): the N1 one-step D5 quartic Q_D5(kappa) and its slope at kappa_ref per texture, from the
A3 basis contractions (exact reduction), to translate a two-loop size estimate dQ into an edge shift dQ/|dQ_D5/dkappa|.
Usage: python e3f_slopes.py <run_id>
"""
import sys
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e3f_deps  # noqa: E402,F401  (numpy 2.5.3, scipy 1.18.1 from scripts/_deps; before numpy)
import numpy as np  # noqa: E402
import e3f_common as C  # noqa: E402

RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
BD = C.SCRATCH / 'A3_basis'
QKB = np.load(BD / 'QK_basis.npy', allow_pickle=True)[0]
t = C.cfg('R')['t']
s = t/C.P16
OUT = dict(protocol_sha256=C.protocol_sha(), rows={})


def QD5(rho, c, k):
    co = dict(S1=rho, X1=k*rho, A0=s*rho*rho, Bp=s*c*c, V=s, C0=s*rho, A1=s*k*rho*rho, C1=s*k*rho, A2=s*k*k*rho*rho)
    return sum(w*QKB[b]['D5'][0] for b, w in co.items())


for name in ('P-H', 'P-U', 'A(0.1)', 'A(0.25)', 'A(0.375)', 'A(0.5)', 'A(1)', 'B(0)', 'B(0.5)', 'T2(0)', 'T2(0.023)'):
    fd = C.family_data(name)
    r, c = fd['rho_M'], fd['c']
    q = QD5(r, c, C.KAP_REF)
    sl = (QD5(r, c, C.KAP_REF + 1e-4) - QD5(r, c, C.KAP_REF - 1e-4))/2e-4
    OUT['rows'][name] = dict(rho_M=r, c=c, Q_D5=q, slope=sl, tree_slope=-7/8*fd['lam_S'], dkappa_per_0p015=0.015/abs(sl))
    print(f'{name:10s} rho {r:.4f} c {c:.4f}: N1 one-step Q_D5(1.07) {q:+.5f}, dQ_D5/dkappa {sl:+.4f} (tree {-7/8*fd["lam_S"]:+.4f});'
          f' a shift dQ = 0.015 moves the edge by {0.015/abs(sl):.4f}', flush=True)
C.jdump(HERE / f'e3f_slopes_run{RUN}.json', OUT)
