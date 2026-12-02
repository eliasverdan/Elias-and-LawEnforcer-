"""Rotation-derivation scoping (11 Nov 2026): three indices in the static spherical sector.

  Delta_I : the alpha-independent LMS index, from the 15 Oct engine (converged physical modes only).
  m_H     : Morse index of the Hessian on the linearised Hamiltonian-constraint surface of the static
            foliation (the Garriga-Montes-Tanaka / Gratton-Turok / Kol procedure; nonlinearly, Whiting-York).
  m_R     : Morse index on the linearised constant-scalar-curvature (Gibbons-Hawking-Perry) slice.
  [C<0]   : the York / Brown-York reduced action (engine's d2I).

Method. Areal-type gauge c(r) = c_h psi(r) (psi linear, 1 at the bolt, 0 at the wall): the only gauge function
xi^r vanishes at both ends, so c is pure gauge except for c(bolt), and no gauge direction is left. On
Z_g = {a, b, c_h : a(wall) = 0, a(bolt) = b(bolt)} the Hessian is an exact finite matrix with no near-null
gauge block.  A = {lapse-only perturbations vanishing at both ends} is Q-isotropic (lapse-linearity), so
  In(Q on Z_g) = (rank, rank) + In(Q on A^perp / A)           (Haynsworth).
"""
import os, sys
import numpy as np
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'lms_positive_lambda_2026-10-15'))
import lms_lambda_positive_checks as eng  # noqa: E402

LOG = []
def out(s=''):
    print(s); LOG.append(s)

def inertia(M, tol=1e-9):
    w = np.linalg.eigvalsh((M + M.T) / 2)
    sc = max(1.0, np.max(np.abs(w)))
    return int(np.sum(w < -tol * sc)), int(np.sum(np.abs(w) <= tol * sc)), int(np.sum(w > tol * sc)), w

def setup(n, s, geom, rh, R, N, alpha=-1.0):
    sec = eng.sector(n, 'sph')
    mu = rh ** (n - 3) * (1 + s * rh ** 2)
    fnum, Lam = eng.background(n, s, mu)
    if geom == 'c':
        dom = eng.Domain(R, rh, N, kind='log'); hz, wl = 1, 0
    else:
        dom = eng.Domain(rh, R, N, kind='r'); hz, wl = 0, 1
    M = sec.build(dom, alpha, Lam, fnum, horizon=hz, wall=wl)
    return dom, M, hz, wl

def node(dom, end):                 # index of the Chebyshev node at end 0 (u1) or 1 (u2); x[0] = +1 <-> u2
    return dom.N if end == 0 else 0

def indices(n, s, geom, rh, R, N):
    dom, M, hz, wl = setup(n, s, geom, rh, R, N)
    N1 = N + 1
    H, G = M['hess'], M['norm']
    jh, jw = node(dom, hz), node(dom, wl)
    x = dom.x
    prof = (x - x[jw]) / (x[jh] - x[jw])                 # linear in u: 1 at the bolt, 0 at the wall
    cols, tags = [], []
    for j in range(N1):                                   # lapse-only directions, zero at both ends
        if j in (jh, jw):
            continue
        v = np.zeros(3 * N1); v[j] = 1; cols.append(v); tags.append('A')
    for j in range(N1):                                   # b nodal; the bolt node drags a = b there
        v = np.zeros(3 * N1); v[N1 + j] = 1
        if j == jh:
            v[:N1] = prof
        cols.append(v); tags.append('B')
    v = np.zeros(3 * N1); v[2 * N1:] = prof; cols.append(v); tags.append('B')    # c = c_h psi
    T = np.array(cols).T
    Qg = T.T @ H @ T
    nA = tags.count('A')
    QAA = Qg[:nA, :nA]; QAB = Qg[:nA, nA:]; QBB = Qg[nA:, nA:]
    iso = np.max(np.abs(QAA)) / np.max(np.abs(Qg))
    sv = np.linalg.svd(QAB, compute_uv=False)
    rank = int(np.sum(sv > 1e-10 * sv[0]))
    Cb = sla.null_space(QAB, rcond=1e-10)                 # constraint surface inside B
    Qc = Cb.T @ QBB @ Cb
    nmC, nzC, npC, wC = inertia(Qc)
    nmQ, nzQ, npQ, _ = inertia(Qg)
    # norm on the full space with the engine's Dirichlet / bolt rows (no gauge row): n_-(G on H)
    rows = M['C'][:3] if geom else None
    Z0 = sla.null_space(M['C'][:3])
    nG = inertia(Z0.T @ G @ Z0)[0]
    # conformal directions phi*(1,1,1), phi(wall) = 0, put in the areal gauge is not needed for Q (gauge invariant):
    U = []
    for j in range(N1):
        if j == jw:
            continue
        v = np.zeros(3 * N1); v[j] = v[N1 + j] = v[2 * N1 + j] = 1; U.append(v)
    U = np.array(U).T
    nmU, nzU, npU, wU = inertia(U.T @ H @ U)
    return dict(dimZ=Qg.shape[0], nA=nA, iso=iso, rank=rank, nmQ=nmQ, nzQ=nzQ, nG=nG, dimC=Qc.shape[0],
                nmC=nmC, wC=wC, nmU=nmU, npU=npU, nzU=nzU, wUmax=wU[-3:])

def engine_delta(n, s, geom, rh, R, alpha=-1.0, N=40):
    res = eng.run_case(n, 'sph', geom, alpha, rh, R, N=N, s=s)[0]
    return res['delta'], res['n_lms'], res['nW']

def main():
    n = 4
    cases = [('flat BH  R/rh=1.2', 0, 'b', 1.0, 1.2), ('flat BH  R/rh=2.0', 0, 'b', 1.0, 2.0),
             ('flat BH  R/rh=3.0', 0, 'b', 1.0, 3.0), ('AdS BH rh=1 R=4', 1, 'b', 1.0, 4.0),
             ('AdS BH rh=.3 R=3', 1, 'b', 0.3, 3.0),
             ('dS BH rb=.3 R=.35', -1, 'b', 0.3, 0.35), ('dS BH rb=.3 R=.6', -1, 'b', 0.3, 0.6),
             ('dS BH rb=.3 R=.78', -1, 'b', 0.3, 0.78),
             ('dS cap R=0.9', -1, 'c', 1.0, 0.9), ('dS cap R=0.5', -1, 'c', 1.0, 0.5), ('dS cap R=0.2', -1, 'c', 1.0, 0.2)]
    out('n = 4.  Delta_dir = n_-(Q on Z_g) - n_-(G on H);  m_H = n_-(Q on constraint surface);  m_R = n_-(Q) - n_-(Q on conf);')
    out('York = [d2I < 0].  Engine Delta_I at alpha = -1 (N = 40).')
    out()
    for (name, s, geom, rh, R) in cases:
        if geom == 'c':
            rh_use = eng.horizon_radius(n, s, 0.0, 'c')
            york = int(eng.d2I(n, s, 'c', rh_use, R) < 0)
        elif s == -1:
            mu = rh ** (n - 3) * (1 - rh ** 2); rh_use = rh
            york = int(eng.d2I(n, s, 'b', rh, R) < 0)
        else:
            rh_use = rh; york = int(eng.d2I(n, s, 'b', rh, R) < 0)
        dI, cnt, nW = engine_delta(n, s, geom, rh_use, R)
        for N in (24, 36, 48):
            d = indices(n, s, geom, rh_use, R, N)
            mR = d['nmQ'] - d['nmU']
            out('%-20s N=%2d | dimZ %3d nA %2d rank %2d iso %.0e | n-(Q) %3d (null %d) n-(G) %3d | Delta_dir %+d | '
                'dimC %d m_H %d eig %s | conf: n- %2d n+ %d n0 %d -> m_R %d | York %d  engine Delta_I %+d (count %d, nW %d)'
                % (name, N, d['dimZ'], d['nA'], d['rank'], d['iso'], d['nmQ'], d['nzQ'], d['nG'], d['nmQ'] - d['nG'],
                   d['dimC'], d['nmC'], np.array2string(d['wC'], precision=3), d['nmU'], d['npU'], d['nzU'], mR,
                   york, dI, cnt, nW))
        out()
    with open(os.path.join(HERE, 'index_slices_log.txt'), 'w') as fh:
        fh.write('\n'.join(LOG) + '\n')

if __name__ == '__main__':
    main()
