"""Which eigen-direction of Q on the discrete Hamiltonian-constraint surface is the smooth (York) one?
Generalised eigenvalues of Q_C against the L2 Gram matrix: a smooth mode converges in N, a boundary-localised
one does not.  Also prints n_+(Q on conformal directions), used in m_R = Delta_I + n_+(Q|conf)."""
import os, sys
import numpy as np, scipy.linalg as sla
import index_slices as ix
eng = ix.eng
LOG = []
def out(s=''):
    print(s); LOG.append(s)

def reduced(n, s, geom, rh, R, N):
    dom, M, hz, wl = ix.setup(n, s, geom, rh, R, N)
    _, M0, _, _ = ix.setup(n, s, geom, rh, R, N, alpha=0.0)       # lam = 0: positive L2 Gram matrix
    N1 = N + 1
    jh, jw = ix.node(dom, hz), ix.node(dom, wl)
    prof = (dom.x - dom.x[jw]) / (dom.x[jh] - dom.x[jw])
    A, B = [], []
    for j in range(N1):
        if j not in (jh, jw):
            v = np.zeros(3 * N1); v[j] = 1; A.append(v)
    for j in range(N1):
        v = np.zeros(3 * N1); v[N1 + j] = 1
        if j == jh: v[:N1] = prof
        B.append(v)
    v = np.zeros(3 * N1); v[2 * N1:] = prof; B.append(v)
    A, B = np.array(A).T, np.array(B).T
    Cb = B @ sla.null_space(A.T @ M['hess'] @ B, rcond=1e-10)
    Qc = Cb.T @ M['hess'] @ Cb; Gc = Cb.T @ M0['norm'] @ Cb
    w = sla.eigh((Qc + Qc.T) / 2, (Gc + Gc.T) / 2, eigvals_only=True)
    return w

n = 4
cases = [('flat BH R/rh=1.2', 0, 'b', 1.0, 1.2), ('flat BH R/rh=3', 0, 'b', 1.0, 3.0), ('AdS BH rh=1 R=4', 1, 'b', 1.0, 4.0),
         ('AdS BH rh=.3 R=3', 1, 'b', 0.3, 3.0), ('dS BH rb=.3 R=.6', -1, 'b', 0.3, 0.6), ('dS BH rb=.3 R=.78', -1, 'b', 0.3, 0.78),
         ('dS cap R=0.9', -1, 'c', 1.0, 0.9), ('dS cap R=0.5', -1, 'c', 1.0, 0.5), ('dS cap R=0.2', -1, 'c', 1.0, 0.2)]
out('generalised eigenvalues of Q on the constraint surface (areal gauge) against the L2 Gram matrix, N = 24 / 36 / 48 / 64')
for (name, s, geom, rh, R) in cases:
    york = eng.d2I(n, s, geom, rh, R)
    out('%-18s  York d2I = %+.4g' % (name, york))
    for N in (24, 36, 48, 64):
        out('    N=%2d  %s' % (N, np.array2string(reduced(n, s, geom, rh, R, N), precision=5)))
open(os.path.join(ix.HERE, 'york_direction_log.txt'), 'w').write('\n'.join(LOG) + '\n')
