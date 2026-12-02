"""Test QFP, the main session's own checks of the referee's findings (working/referee_qfp.txt), 10 Nov.
C1 (M1)  which library direction is best at each coupling set; does index 14704 alone certify all twelve?
C2 (M2)  the library certificate continued in f above 1.2 (pattern D, y3 = 0.458): where does it change sign?
C3 (S3)  the D5 and Phi_diag certificates with the pseudo-inverse (b in the range of A?).
C4 (2.3) gauge couplings off, f = (1,1,1), y3 = 1: is there an infrared-stable zero of all 37 quartics, and is
         its potential bounded? And at W1's gauge couplings with f = 4, y3 = 2 and f = 3.5, y3 = 2.
Usage: python qfp_postreferee_checks.py"""
import sys, json
import numpy as np
from scipy.optimize import root
from qfp_lib import QFP, HERE, G0, fam_of

sys.stdout.reconfigure(encoding='utf-8')
q = QFP(); u = q.u; LibI = u.LibI; names = list(u.sp); nN = q.nN
As = []
for j in range(len(LibI)):
    A = np.einsum('m,mkl->kl', LibI[j], q.Gm); A = 0.5 * (A + A.T); lam = np.linalg.eigvalsh(A)
    As.append(None if lam[0] <= 1e-10 * lam[-1] else np.linalg.inv(A))
def margins(s, d):
    out = np.full(len(LibI), -np.inf)
    for j, Ai in enumerate(As):
        if Ai is not None:
            p = LibI[j]; b = p * d; out[j] = p @ s - 0.5 * b @ Ai @ b
    return out
res = {}
print('C1: best library direction per coupling set, and the margin of index 14704')
PTS = ['P1', 'P2', 'P3', 'P4', 'P0'] + [f'scan:{f}' for f in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2)]
idx = set()
for name in PTS:
    g, fam = q.couplings(name); s, d = q.system(g, fam); m = margins(s, d); j = int(np.argmax(m)); idx.add(j)
    res[f'C1_{name}'] = dict(best_index=j, best=float(m[j]), m14704=float(m[14704]))
    print(f'  {name}: best index {j}, margin {m[j]:.4f}; index 14704: {m[14704]:.4f}')
print('  distinct best indices:', sorted(idx))
print('C2: library certificate against f (pattern D, y3 = 0.458)')
for fm in (1.2, 1.3, 1.4, 1.44, 1.46, 1.5, 2.0):
    g, fam = dict(G0), fam_of(fm, 'D'); s, d = q.system(g, fam); m = margins(s, d)
    res[f'C2_{fm}'] = dict(best=float(m.max()), m14704=float(m[14704]))
    print(f'  f = {fm}: best margin {m.max():+.4f}; index 14704 {m[14704]:+.4f}')
print('C3: pseudo-inverse certificates at W1 special directions (P1; and Phi_diag against f)')
def pinv_margin(p, s, d):
    A = np.einsum('m,mkl->kl', p, q.Gm); A = 0.5 * (A + A.T); b = p * d
    Ap = np.linalg.pinv(A, rcond=1e-9); null = b - A @ (Ap @ b)
    return float(p @ s - 0.5 * b @ Ap @ b), float(np.linalg.norm(null) / np.linalg.norm(b))
g, fam = q.couplings('P1'); s, d = q.system(g, fam)
for nm in ('D5_R', 'Phi_diag', 'Sinv_R', 'S8_R'):
    m, nl = pinv_margin(LibI[names.index(nm)], s, d); res[f'C3_{nm}'] = dict(m=m, null=nl)
    print(f'  P1 {nm}: margin {m:+.4f}; component of b outside the range of A {nl:.1e}')
for fm in (0.0, 1.0, 2.0, 3.5):
    s, d = q.system(dict(G0), fam_of(fm, 'D')); m, nl = pinv_margin(LibI[names.index('Phi_diag')], s, d)
    res[f'C3_Phi_diag_f{fm}'] = dict(m=m, null=nl); print(f'  Phi_diag at f = {fm}: margin {m:+.4f} (null {nl:.1e})')
print('C4: zeros in the Yukawa-dominated corner (subspace E, 300 starts each)')
def zeros_E(g, fam, nst=300, seed=5):
    s, d = q.system(g, fam); Q = q.Q['E']; dim = Q.shape[1]; FW, JW, _, _ = q.reduced('E', s, d); ns = np.linalg.norm(s)
    rng = np.random.default_rng(seed); zs = []
    for k in range(nst):
        v = rng.normal(size=dim); v /= np.linalg.norm(v); x0 = nN * 10 ** rng.uniform(-3.0, 0.8) * v
        r = root(FW, x0, jac=JW, method='hybr', tol=1e-13); r2 = root(FW, r.x, jac=JW, method='lm', tol=1e-15); x = r2.x
        if np.linalg.norm(FW(x)) <= 1e-9 * (ns + np.linalg.norm(x)) and not any(np.linalg.norm(x - z) <= 1e-6 * (np.linalg.norm(x) + np.linalg.norm(z)) for z in zs):
            zs.append(x)
    out = []
    for x in zs:
        c = Q @ x; out.append((c, q.stability(c, d, 'E'), q.stability(c, d, 'F')))
    return out
G00 = {'4': 0.0, 'L': 0.0, 'R': 0.0}
for tag, g, fam in (('gauge off, f=1, y3=1', G00, fam_of(1.0, 'D', 1.0)), ('W1 gauge, f=4, y3=2', dict(G0), fam_of(4.0, 'D', 2.0)),
                    ('W1 gauge, f=3.5, y3=2', dict(G0), fam_of(3.5, 'D', 2.0))):
    Z = zeros_E(g, fam); st = [z for z in Z if z[1]['stable']]
    line = f'  {tag}: zeros {len(Z)}, infrared-stable in E {len(st)}, of which stable in all 37: {sum(z[2]["stable"] for z in st)}'
    rec = dict(zeros=len(Z), stable_E=len(st), stable_F=sum(z[2]['stable'] for z in st))
    for c, sE, sF in st:
        v = LibI @ c; jmin = int(np.argmin(v)); rng = np.random.default_rng(3)
        pol = u.gmin(c / np.abs(v).mean(), 32, rng); vmin, xmin = pol[0]; lab, sig, _ = u.label(xmin)
        vD5 = float(v[names.index('D5_R')] / np.abs(v).mean())
        line += f"; min eigenvalue {sE['min_re']:.2f}; library min {v.min() / np.abs(v).mean():+.4f}; global min (relative) {vmin:+.5f} at {lab} {sig}; V(D5) {vD5:+.4f}"
        rec.update(min_ev=sE['min_re'], lib_min=float(v.min() / np.abs(v).mean()), glob_min=float(vmin), label=lab, sig=sig, V_D5=vD5)
    res[f'C4_{tag}'] = rec; print(line, flush=True)
json.dump(res, open(HERE / 'postreferee_checks.json', 'w'))
