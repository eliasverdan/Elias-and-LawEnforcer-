"""Is Clifford multiplication by a real fibre vector v in V (a metric fluctuation) an admissible finite-Dirac-operator term?
Checked for the two surviving readings (6,6) = (J+, chi-) and (2,2) = (J-, chi-), plus i*Gamma(v)."""
import numpy as np
import fst_check3 as F3
from fst_check3 import N, Gam, chi, chi_p, chi_m, C, P16, P16b, close
gamF = chi; Cp, Cm = C, gamF @ C
idx16 = np.where(np.abs(np.diag(P16)) > 0.5)[0]; idx16b = np.where(np.abs(np.diag(P16b)) > 0.5)[0]
def real_basis(mats, tol=1e-8):
    A = np.array([np.concatenate([m.real.ravel(), m.imag.ravel()]) for m in mats]); u, s, vt = np.linalg.svd(A, full_matrices=False)
    k = int(np.sum(s > tol * max(1.0, s[0]))); return [b[:N*N].reshape(N, N) + 1j*b[N*N:].reshape(N, N) for b in vt[:k]]
def menu(Cc, beta):
    Ci = np.linalg.inv(Cc); gens = []
    for i in idx16:
        for j in idx16b:
            for (r, c) in ((i, j), (j, i)):
                E = np.zeros((N, N), complex); E[r, c] = 1.0
                for Y in (E, 1j*E):
                    Z = (Y + beta @ Y.conj().T @ beta)/2; Z = (Z + Cc @ np.conj(Z) @ Ci)/2; gens.append(Z)
    return real_basis(gens)
def in_menu(D, W):
    Pd = sum(np.real(np.vdot(w, D)) * w for w in W); return np.linalg.norm(Pd - D) < 1e-9 * max(1.0, np.linalg.norm(D))
rng = np.random.default_rng(0)
for name, Cc in (("(6,6) = (J+, chi-)", Cp), ("(2,2) = (J-, chi-)", Cm)):
    W = menu(Cc, chi_m)
    vm = rng.normal(size=4); vp = rng.normal(size=6)
    Gm = sum(vm[b] * Gam[6+b] for b in range(4)); Gp = sum(vp[a] * Gam[a] for a in range(6))
    print(f"## {name}: menu dim {len(W)}; Gamma(v), v in V-: in menu {in_menu(Gm, W)}; i Gamma(v): {in_menu(1j*Gm, W)}; "
          f"Gamma(w), w in V+: {in_menu(Gp, W)}; i Gamma(w): {in_menu(1j*Gp, W)}; chi_+ Gamma(v): {in_menu(chi_p @ Gm, W)}; i chi_+ Gamma(v): {in_menu(1j*chi_p @ Gm, W)}")
    span10 = real_basis(list(Gam) + W); print(f"##    dim(menu + span of the ten Gamma_a) = {len(span10)} (= menu dim means the whole vector representation V = 10 acts inside the menu)")
