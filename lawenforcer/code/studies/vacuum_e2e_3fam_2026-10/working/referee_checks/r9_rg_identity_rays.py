"""Referee check r9: the stored one-step beta tensors on the rays that A1 did not check, by the one-loop RG identity
(no engine): on a unit-T direction X that is a single (SU(4) x SU(2)_R) irrep,
  16pi^2 dQ_X/dt = (1/2)[tr K_X^2 + sum mu_X^2 + 3 sum v_X^2 - 2 sum f_X^2] + (16 g^2 - 12 g^2 C_X) Q_X,
K_X the tree (lambda0(kappa)) Hessian at X, mu the 8 bidoublet masses^2 (own formula c x eig(B_c)/(2b) x 4), v the 18
vector masses^2 (own generators), f the 24 Majorana masses^2, C_X = C2(SU(4)) + C2(SU(2)_R) on X (9/2 + 2 on the
decuplet, 5/2 on the sextet; computed, not assumed). Left side: the stored P_H + kappa Q_H + kappa^2 R_H contracted on X.
Directions: the pure-irrep ones among the named rays (checked: the colour-antisymmetric fraction is 0 or 1).
Usage: python r9_rg_identity_rays.py <run_id> <texture> [...]
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r_common as R  # noqa: E402
import numpy as np  # noqa: E402

T0 = time.time()
RUN = sys.argv[1]
TEX = sys.argv[2:]
OUT = dict(numpy=np.__version__, textures={})
b1 = 1/(8*R.g2)


def log(s):
    print(f'{s}  [{time.time() - T0:.0f} s]', flush=True)


def casimir(H, gens):
    s = sum(2*np.real(np.trace((T @ H + H @ T.T).conj().T @ (T @ H + H @ T.T))) for T in gens)
    return s/(2*np.real(np.trace(H.conj().T @ H)))


def sextet_fraction(H):
    q = R.q_of(H)
    return float(q @ R.P6 @ q)/float(q @ q)


GEN4, GEN2 = R.GENS[:15], R.GENS[15:]
for tex in TEX:
    contr = R.contractions(tex)
    f, rho, c = R.own_texture(tex)
    yh2 = 8*R.g2*f**2
    rec = {}
    worst = 0.0
    for X in ['D5'] + R.RAYS:
        Hh = R.DIRS[X]
        sf = sextet_fraction(Hh)
        if not (sf < 1e-12 or sf > 1 - 1e-12):
            rec[X] = dict(skipped=f'mixed irrep (sextet fraction {sf:.3f})')
            continue
        Cx = casimir(Hh, GEN4) + casimir(Hh, GEN2)
        G = Hh @ Hh.conj().T
        Bc = sum(G[2*k:2*k + 2, 2*k:2*k + 2] for k in range(4))
        mu = c*np.repeat(np.linalg.eigvalsh(Bc)/(2*b1), 4)
        v = R.vec_m2(Hh)
        fm = (yh2[:, None]*np.linalg.eigvalsh(G)[None, :]).ravel()
        rows = {}
        for kap in (0.99, 1.07, 1.15):
            Q = contr['spec_H'][X][0] + kap*contr['X_H'][X][0]
            K = contr['spec_H'][X][1] + kap*contr['X_H'][X][1]
            rhs = 0.5*(float(np.sum(np.linalg.eigvalsh(K)**2)) + float(np.sum(mu**2)) + 3*float(np.sum(v**2))
                       - 2*float(np.sum(fm**2))) + (16*R.g2 - 12*R.g2*Cx)*Q
            lhs = contr['P_H'][X][0] + kap*contr['Q_H'][X][0] + kap*kap*contr['R_H'][X][0]
            rows[kap] = dict(lhs=lhs, rhs=rhs, rel=abs(lhs - rhs)/max(abs(lhs), 1e-300))
            worst = max(worst, rows[kap]['rel'])
        rec[X] = dict(sextet_fraction=sf, casimir=Cx, rows=rows)
    OUT['textures'][tex] = dict(rho_M=rho, c=c, dirs=rec, worst=worst)
    done = [k for k, v in rec.items() if 'rows' in v]
    log(f'{tex}: RG identity vs stored beta contractions on {done} at kappa 0.99, 1.07, 1.15: max rel {worst:.1e}; '
        f'skipped (mixed irrep): {[k for k in rec if k not in done]}')
(HERE/f'r9_rg_identity_rays_run{RUN}.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
