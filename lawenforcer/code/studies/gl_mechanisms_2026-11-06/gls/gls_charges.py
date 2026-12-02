"""GL-S diagnostic (post-freeze; group theory only, no running): the quantum numbers of the eight Phi+Sigma sectors
at D5. The unbroken U(1) is the combination of T_3R (generator index 20) and T_15 (index 14) that annihilates n_D5;
it is normalised so that the colour-singlet doublets have |Y| = 1/2. For each sector basis vector u (complex
coordinates) the charge is q = <u, T u> with T the generator acting on the complex coordinates; also the SU(3)
Casimir (colour) and the SU(2)_L Casimir. Usage: python gls_charges.py"""
import sys, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gls_rg as gr

S = gr.GLS('sigma'); C = S.C; n = S.nD5
a14 = C.t[14] @ n; a20 = C.t[20] @ n
# find (p, q) with p t14 n + q t20 n = 0
M = np.stack([a14, a20], axis=1)
_, sv, Vt = np.linalg.svd(M)
coef = Vt[-1]
print(f'unbroken combination: {coef[0]:+.6f} t_15 + {coef[1]:+.6f} t_3R; residual {sv[-1]:.1e}')
Tr = coef[0] * C.t[14] + coef[1] * C.t[20]                   # real antisymmetric on all 248 coordinates
xi, yi = S.xi, S.yi
# complex action on z = (x + i y)/sqrt2: delta z = (delta x + i delta y)/sqrt2 = i q z for a charge-q component
def zmat(T):
    """the complex-linear map on the 64 z-coordinates induced by the real generator T (restricted to Phi, Sigma)."""
    Txx = T[np.ix_(xi, xi)]; Txy = T[np.ix_(xi, yi)]; Tyx = T[np.ix_(yi, xi)]; Tyy = T[np.ix_(yi, yi)]
    # for a U(1) commuting with the complex structure, Txx = Tyy and Txy = -Tyx; then delta z = (Txx + i Tyx) z
    return Txx + 1j * Tyx, max(np.abs(Txx - Tyy).max(), np.abs(Txy + Tyx).max())
Z, cr = zmat(Tr)
print(f'complex-linearity of the generator on Phi+Sigma: {cr:.1e}')
def colour_cas():
    gens = [A for A in range(15) if np.linalg.norm(C.t[A] @ n) < 1e-12]
    out = 0
    for A in gens:
        ZA, _ = zmat(C.t[A]); out = out + ZA @ ZA
    return -out
def sul_cas():
    out = 0
    for A in (15, 16, 17):
        ZA, _ = zmat(C.t[A]); out = out + ZA @ ZA
    return -out
CC = colour_cas(); LC = sul_cas()
qs = {}
for nm, Q in S.sec.items():
    q = np.real(np.einsum('ik,ij,jk->k', Q.conj(), Z / 1j, Q))
    c3 = np.real(np.einsum('ik,ij,jk->k', Q.conj(), CC, Q)); c2 = np.real(np.einsum('ik,ij,jk->k', Q.conj(), LC, Q))
    qs[nm] = (q, c3, c2)
norm = 0.5 / np.abs(qs['sing_up'][0]).max()
for nm, (q, c3, c2) in qs.items():
    print(f'{nm:8s}: Y = {sorted(set(np.round(q * norm, 6)))}, SU(3) Casimir {sorted(set(np.round(c3, 6)))}, '
          f'SU(2)_L Casimir {sorted(set(np.round(c2, 6)))}')
