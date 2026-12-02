"""Referee A(iii)/(v): read the U16 engine's own scalar beta tensor (fit_RLPSXY.npz, read-only) and project
the scalar-only one-loop flow of c = u I1 + v I2 back onto (I1, I2). This fixes the normalisation in which the U16
test's lambda and r are defined (beta_c = 0.5 Gm c c / 16pi^2 in fg_rg.FG.beta_c)."""
import numpy as np, pathlib
p = pathlib.Path(__file__).resolve().parents[3] / 'u16_start_test_2026-11-26' / 'working' / 'fit_RLPSXY.npz'
d = np.load(p, allow_pickle=True)
Gm = d['Gm']; I1 = d['NN_I1']; I2 = d['NN_I2']
A = np.stack([I1, I2], 1)
def proj(b):
    c, *_ = np.linalg.lstsq(A, b, rcond=None)
    return c, np.linalg.norm(A @ c - b) / max(np.linalg.norm(b), 1e-300)
q = lambda x, y: 0.5 * np.einsum('mkl,k,l->m', Gm, x, y)
cuu, r1 = proj(q(I1, I1)); cvv, r2 = proj(q(I2, I2)); cuv, r3 = proj(q(I1, I2) + q(I2, I1))
print(f"U16 engine, scalar loops only (16pi^2 beta):")
print(f"  beta_u = {cuu[0]:.4f} u^2 + {cuv[0]:.4f} uv + {cvv[0]:.4f} v^2")
print(f"  beta_v = {cuu[1]:.4f} u^2 + {cuv[1]:.4f} uv + {cvv[1]:.4f} v^2")
print(f"  projection residuals {r1:.1e} {r3:.1e} {r2:.1e}")
print("  record (R) convention expectation: 560, 136, 6 ; 0, 24, 74.   NOTE (H convention): 2240, 544, 24 ; 0, 96, 296")
