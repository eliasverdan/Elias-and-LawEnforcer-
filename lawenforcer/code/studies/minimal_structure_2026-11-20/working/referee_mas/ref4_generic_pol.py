# REFEREE CHECK 4 (item 3): a generic (non-observer) polarisation, as a curvature-built one would be on a generic background.
# EXPECTATIONS written before the run: for a random polarisation R' the k'-projection of the Lorentz image has
# dimension 6 and generates all 21; the Lorentz stabiliser of R' is 0-dimensional; so on backgrounds whose jets
# have trivial isotropy a metric-built polarisation gives a K-connection (k'-part of Levi-Civita) with curvature
# (rho(Riem))_k' - [beta,beta] generating 21.  For the OBSERVER polarisation the same construction gives 3
# (and 9 with the t(tau^g) term: out_ref3 S2').
import numpy as np
from refcommon import *

rng = np.random.default_rng(3)
GM = Gmat()
rL = [rho(X) for X in lorentz_gens()]
R, *_ = observer_polarisation()
sob = so_basis(GM)
for trial in range(3):
    X = sum(0.4 * rng.standard_normal() * x for x in sob)
    # exp(X) in SO_0(6,4)
    w, U = np.linalg.eig(X)
    g = (U @ np.diag(np.exp(w)) @ np.linalg.inv(U)).real
    Rp = g @ R @ np.linalg.inv(g)
    assert np.allclose(Rp @ Rp, np.eye(10)) and np.allclose(Rp.T @ GM, GM @ Rp)
    stab = 6 - np.linalg.matrix_rank(np.array([(x @ Rp - Rp @ x).ravel() for x in rL]), tol=1e-9)
    kp = [kpart(x, Rp) for x in rL]
    d, _ = lie_closure(kp)
    # curvature of the projected Levi-Civita connection at a generic point: (rho(R_mn))_k' - [beta_m, beta_n],
    # beta_m = p'-part of rho(omega_m) + (frame derivative of P), generic in p'
    pb = [x.reshape(10, 10) for x in span_basis([ppart(x, Rp) for x in sob])]
    beta = [sum(rng.standard_normal() * x for x in pb) for _ in range(4)]
    F = []
    for m in range(4):
        for n in range(m + 1, 4):
            Rmn = sum(rng.standard_normal() * x for x in rL)
            F.append(kpart(Rmn, Rp) - (beta[m] @ beta[n] - beta[n] @ beta[m]))
    dF, _ = lie_closure(F)
    print("trial %d: Lorentz stabiliser of R': %d ; k'-parts of the Lorentz image: dim %d, generate %d ; six F generate %d"
          % (trial, stab, span_basis(kp).shape[0], d, dF))
