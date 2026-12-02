# Is the Euclideanisation of the finite Dirac operator the Clifford lift of the observer polarisation?  All prints prefixed '##'.
import json
import numpy as np
import fst_check2 as F
from fst_check2 import Gam, chi, chi_p, chi_m, C, Cinv, close
import cl_onefamily as CL
import fst_check3 as F3
np.set_printoptions(precision=4, suppress=True, linewidth=170)
N = 32
out = {}
def P(*a): print("##", *a, flush=True)
# ---------- W1: chi_- is the Pin lift of R_n ----------
signs = [(1 if close(chi_m @ Gam[a] @ chi_m, Gam[a]) else (-1 if close(chi_m @ Gam[a] @ chi_m, -Gam[a]) else 0)) for a in range(10)]
P(f"W1 chi_- Gamma_a chi_-^-1 = s_a Gamma_a with s = {signs} (expect +1 for a <= 5, -1 for a >= 6); chi_-^2 = 1: {close(chi_m @ chi_m, np.eye(N))}; chi_- = Gamma_6 Gamma_7 Gamma_8 Gamma_9 up to phase: {[ph for ph in (1, -1, 1j, -1j) if close(chi_m, ph * Gam[6] @ Gam[7] @ Gam[8] @ Gam[9])]}")
# ---------- W2: the map D -> chi_- D between the menus ----------
WE = CL.menu_general(C, np.eye(N)); W66 = CL.W66
img = [chi_m @ w for w in W66]
P(f"W2 dimensions: reading-A menu (Krein-s.a. w.r.t. chi_-, J-real, odd) {len(W66)}; Euclidean menu (Hermitian, J-real, odd) {len(WE)}")
P(f"   chi_- W66 is Hermitian {all(close(x, x.conj().T) for x in img)}, J-real {all(close(CL.Jc(x), x) for x in img)}, odd {all(close(x @ chi, -chi @ x) for x in img)}")
union = CL.real_basis(img + WE, N)
A = np.array([CL.vec(w) for w in WE]).T; Q, _ = np.linalg.qr(A)
res = max(np.linalg.norm(CL.vec(x) - Q @ (Q.T @ CL.vec(x))) / np.linalg.norm(CL.vec(x)) for x in img)
P(f"   rank of chi_- W66 + W_E = {len(union)} (equal spans iff 272); containment residual of chi_- W66 in W_E: {res:.1e}")
# ---------- W3: the Yukawa directions ----------
basisK = [1j * Gam[b] @ chi for b in range(6, 10)]; basisH = [1j * chi_p @ Gam[b] for b in range(6, 10)]
basisK8 = [Gam[b] for b in range(6, 10)] + basisK          # the full colour-singlet bidoublet space of the reading-A menu: real fibre vectors and their gamma_F-twisted partners
basisH8 = [chi_m @ Gam[b] for b in range(6, 10)] + basisH  # its Euclidean image under chi_-
def fit_real(basis, D):
    A = np.array([b.ravel() for b in basis]).T; Ar = np.vstack([A.real, A.imag]); tr = np.concatenate([D.ravel().real, D.ravel().imag])
    x, *_ = np.linalg.lstsq(Ar, tr, rcond=None); return x, np.linalg.norm(Ar @ x - tr) / np.linalg.norm(tr)
for name, E in (("E_up", CL.E_up), ("E_dn", CL.E_dn)):
    x, r = fit_real(basisK8, E); x2, r2 = fit_real(basisH8, chi_m @ E)
    nj = np.linalg.norm(CL.Jc(1j * E) - 1j * E) / np.linalg.norm(E)
    P(f"W3 {name}: in span{{Gamma_b, i Gamma_b gamma_F}} residual {r:.1e}, coefficients Gamma part {np.round(x[:4], 4)}, twisted part {np.round(x[4:], 4)}; chi_- {name} in span{{chi_- Gamma_b, i chi_+ Gamma_b}} residual {r2:.1e}, coefficients {np.round(x2[:4], 4)}, {np.round(x2[4:], 4)}; the naive i {name}: J-reality residual {nj:.2f}")
DH = F3.D_dir; DK = sum(F3.y[b] * (1j * Gam[6 + b] @ chi) for b in range(4))
sgn = "+" if close(DH, chi_m @ DK) else ("-" if close(DH, -chi_m @ DK) else "none")
P(f"   properties of the eight: Gamma_b Krein-s.a. {all(close(chi_m @ Gam[b].conj().T @ chi_m, Gam[b]) for b in range(6,10))}, J-real {all(close(CL.Jc(Gam[b]), Gam[b]) for b in range(6,10))}; chi_- Gamma_b Hermitian {all(close((chi_m @ Gam[b]).conj().T, chi_m @ Gam[b]) for b in range(6,10))}; the eight span the colour-singlet bidoublet part of the menu: rank of the eight within W66 = {len(CL.real_basis(basisK8, N))}")
P(f"   fst_check3 Hermitian block i chi_+ Gamma(y) = (sign {sgn}) chi_- (i Gamma(y) gamma_F); Krein-s.a. of i Gamma(y) gamma_F: {close(chi_m @ DK.conj().T @ chi_m, DK)}; anti-Hermitian: {close(DK.conj().T, -DK)}")
out.update(signs=signs, dims=(len(W66), len(WE)), union=len(union), containment=float(res), sign=sgn)
json.dump(out, open("../results/finite_wick_rotation_numbers.json", "w"), indent=1, default=str)
P("saved ../results/finite_wick_rotation_numbers.json")
