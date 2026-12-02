# 19 Nov 2026, main session. Follow-up to tfs_leptons.py, whose real-texture fit in normal ordering came out at
# chi^2 0.57 AGAINST the prediction in its header. Question here: how much of a coincidence is that?
# Run: py -3.11 tfs_leptons_enum.py > tfs_leptons_enum_output.txt
#
# Method. Real ring textures T(a) (charged leptons), T(c) (light neutrinos). Scale-free parameters: 2 + 2.
#  Step 1: all real a (up to scale) reproducing m_e/m_mu and m_mu/m_tau exactly: a finite set of sign branches.
#  Step 2: for each branch, all real c (up to scale) reproducing r and sin^2 th12 exactly (two conditions, two
#          parameters): a finite set. For each, the PREDICTED sin^2 th13 and sin^2 th23, and the neutrino masses.
#  Step 3: an independent look at the chance: for each branch, a fine grid over the direction of c; the fraction of
#          the grid with r within 10% whose three angles all fall inside the 3-sigma ranges.
# Independent of tfs_leptons.py in the diagonalisation: real symmetric eigh on T itself, not on T T^dagger.
# Normal ordering only (the inverted ordering did not fit at all in tfs_leptons.py; rechecked in step 3b).
import itertools, numpy as np
from scipy.optimize import least_squares, fsolve
rng = np.random.default_rng(7)
def T(a): return np.array([[a[2], a[1], a[0]], [a[1], a[0], 0.0], [a[0], 0.0, 0.0]])
ME = np.array([0.4866, 102.72, 1746.2]); R_NO = 7.42e-5 / 2.51e-3; R_IO = 7.42e-5 / 2.49e-3
def diag(M):
    w, W = np.linalg.eigh(M); o = np.argsort(np.abs(w)); return np.abs(w[o]), W[:, o], np.sign(w[o])
def lep(a):
    m, W, s = diag(T(a)); return m, W
def nu(c, We, order='NO'):
    m, W, s = diag(T(c))
    if order == 'NO': idx = [0, 1, 2]; r = (m[1]**2 - m[0]**2) / (m[2]**2 - m[0]**2)
    else: idx = [1, 2, 0]; r = (m[2]**2 - m[1]**2) / (m[2]**2 - m[0]**2)
    A = (We.T @ W[:, idx])**2
    s13 = A[0, 2]; return r, A[0, 1] / (1 - s13), s13, A[1, 2] / (1 - s13), m, s[idx]
# Step 1
branches = []
for _ in range(4000):
    x0 = 10 ** rng.uniform(-4, 0, 2) * rng.choice([-1, 1], 2)
    f = lambda x: [np.log(lep([x[0], x[1], 1.0])[0][0] / lep([x[0], x[1], 1.0])[0][1] / (ME[0] / ME[1])),
                   np.log(lep([x[0], x[1], 1.0])[0][1] / lep([x[0], x[1], 1.0])[0][2] / (ME[1] / ME[2]))]
    try: s = least_squares(f, x0, xtol=1e-14, ftol=1e-14, gtol=1e-14)
    except Exception: continue
    if np.sum(np.array(s.fun)**2) < 1e-16 and not any(np.allclose(s.x, b, rtol=1e-5, atol=1e-9) for b in branches):
        branches.append(s.x)
print('Step 1. charged-lepton branches (a0, a1; a2 = 1) reproducing both mass ratios exactly:', len(branches))
for b in branches:
    m, W = lep([b[0], b[1], 1.0])
    print(f'   a0 {b[0]: .6f}  a1 {b[1]: .6f}   |left rotation| e-row: {np.round(np.abs(W[:,0]),4)}')
# Step 2
print('\nStep 2. For each branch: all c with r and s12^2 exact (normal ordering); predictions for s13^2, s23^2.')
print('   observed: s13^2 0.0222 +- 0.0007, s23^2 about 0.45 to 0.57')
allsol = []
for ib, b in enumerate(branches):
    We = lep([b[0], b[1], 1.0])[1]; sols = []
    for _ in range(3000):
        v = rng.normal(size=3); v /= np.linalg.norm(v)
        th, ph = np.arccos(v[2]), np.arctan2(v[1], v[0])
        def g(x):
            c = [np.sin(x[0]) * np.cos(x[1]), np.sin(x[0]) * np.sin(x[1]), np.cos(x[0])]
            r, s12, s13, s23, m, sg = nu(c, We); return [np.log(abs(r) / R_NO), s12 - 0.304]
        try: s = least_squares(g, [th, ph], xtol=1e-14, ftol=1e-14, gtol=1e-14)
        except Exception: continue
        if np.sum(np.array(s.fun)**2) < 1e-18:
            c = np.array([np.sin(s.x[0]) * np.cos(s.x[1]), np.sin(s.x[0]) * np.sin(s.x[1]), np.cos(s.x[0])])
            c = c / c[np.argmax(np.abs(c))]
            r, s12, s13, s23, m, sg = nu(c, We)
            key = (round(s13, 5), round(s23, 4))
            if key not in [k for k, _ in sols]: sols.append((key, (c, m, sg)))
    sols.sort(key=lambda t: t[0])
    print(f'   branch {ib}: {len(sols)} solutions')
    for (s13, s23), (c, m, sg) in sols:
        sc = np.sqrt(2.51e-3 / (m[2]**2 - m[0]**2)); mm = m * sc * 1e3
        mflav = We.T @ (T(c) * sc) @ We
        ok = abs(s13 - 0.0222) < 3 * 0.0007 and 0.40 < s23 < 0.62
        print(f'      s13^2 {s13:.5f}  s23^2 {s23:.4f}  c = {np.round(c,4)}  masses(meV) {np.round(mm,2)} parities {sg.astype(int)}'
              f'  m_bb {abs(mflav[0,0])*1e3:.2f} meV' + ('   <-- within 3 sigma' if ok else ''))
        allsol.append((s13, s23, ok))
n = len(allsol); k = sum(o for _, _, o in allsol)
print(f'   total solutions {n}; within 3 sigma on both predictions: {k}')
# Step 3
print('\nStep 3. Grid over the direction of c (400 x 800), per branch: among points with r within 10% of observed,')
print('   the fraction with s12^2 in [0.27,0.34], s13^2 in [0.0201,0.0243], s23^2 in [0.40,0.62] (all three).')
th = (np.arange(400) + 0.5) * np.pi / 400; ph = (np.arange(800) + 0.5) * 2 * np.pi / 800
for order, R in (('NO', R_NO), ('IO', R_IO)):
    for ib, b in enumerate(branches):
        We = lep([b[0], b[1], 1.0])[1]; nr = 0; nall = 0; n12 = 0; n13 = 0; n23 = 0; w = 0.0; wr = 0.0
        for t in th:
            for p in ph:
                c = [np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)]
                r, s12, s13, s23, m, sg = nu(c, We, order)
                if abs(np.log(abs(r) / R)) < 0.1:
                    nr += 1; a12 = 0.27 < s12 < 0.34; a13 = 0.0201 < s13 < 0.0243; a23 = 0.40 < s23 < 0.62
                    n12 += a12; n13 += a13; n23 += a23; nall += (a12 and a13 and a23)
        print(f'   {order} branch {ib}: r-band points {nr}; s12 ok {n12}, s13 ok {n13}, s23 ok {n23}; all three {nall}'
              + (f'  (fraction {nall/nr:.4f})' if nr else ''))
