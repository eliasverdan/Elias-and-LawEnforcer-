"""Secondary item Q3 (NOTE.md 1.6): is the observer polarisation R = tau o T the level-zero restriction of E11's Cartan
involution composed with the Englert-Houart temporal involution?

Level zero of E11 (four-dimensional decomposition) contains gl(4) inside gl(11); E11's invariant form restricts to
(X, Y) = tr(XY) - (1/2) tr X tr Y on gl(4) (e_series_check.py, check (a)). Involutions on gl(4):
  omega (Cartan / Chevalley):        X -> -X^T
  theta_EH (temporal, eta = diag(-1,1,1,1)):  X -> -eta X^T eta     (fixed algebra so(1,3))
Coset tangent space: p = {X : theta_EH X = -X} = {X : eta X symmetric}; metric perturbation h = X eta + eta X^T.
On V = Sym^2(R^4): T h = T h T (T = eta, time reflection), tau h = h - (1/2) eta tr(eta h), R = tau o T,
DeWitt G(h, k) = tr(eta h eta k) - (1/2) tr(eta h) tr(eta k), plain trace form G_0(h, k) = tr(eta h eta k).
"""
import sys

import numpy as np

sys.stdout.reconfigure(newline="\n")  # LF logs on Windows
np.set_printoptions(precision=4, suppress=True, linewidth=150)
eta = np.diag([-1.0, 1, 1, 1])
idx = [(i, j) for i in range(4) for j in range(i, 4)]


def sym(i, j):
    m = np.zeros((4, 4))
    m[i, j] = m[j, i] = 1.0
    return m


Vb = [sym(i, j) for (i, j) in idx]                  # basis of V
coords = lambda m: np.array([m[i, j] for (i, j) in idx])


def op(f):
    return np.column_stack([coords(f(b)) for b in Vb])


G = lambda h, k: np.trace(eta @ h @ eta @ k) - 0.5 * np.trace(eta @ h) * np.trace(eta @ k)
G0 = lambda h, k: np.trace(eta @ h @ eta @ k)
Gm = np.array([[G(a, b) for b in Vb] for a in Vb])
G0m = np.array([[G0(a, b) for b in Vb] for a in Vb])
T = op(lambda h: eta @ h @ eta)
tau = op(lambda h: h - 0.5 * eta * np.trace(eta @ h))
R = tau @ T
sig = lambda M: (int(np.sum(np.linalg.eigvalsh((M + M.T) / 2) > 1e-12)), int(np.sum(np.linalg.eigvalsh((M + M.T) / 2) < -1e-12)))
print(f"DeWitt form G (lambda = -1/2) on V: signature {sig(Gm)}")

# identification V <-> p:  X in p  <->  h = X eta + eta X^T ;  inverse X = (1/2) h eta  (check)
toX = lambda h: 0.5 * h @ eta
toh = lambda X: X @ eta + eta @ X.T
dev = max(np.abs(toh(toX(b)) - b).max() for b in Vb)
inp = max(np.abs(-eta @ toX(b).T @ eta + toX(b)).max() for b in Vb)
print(f"h -> X = h eta / 2 lands in p (theta_EH X = -X): {inp:.1e}; round trip h -> X -> h: {dev:.1e}")
omega = lambda X: -X.T
thetaEH = lambda X: -eta @ X.T @ eta
comp = op(lambda h: toh(omega(thetaEH(toX(h)))))
print(f"(omega o theta_EH) restricted to V equals T (h -> ThT): {np.abs(comp - T).max():.1e};  "
      f"equals R = tau o T: {np.abs(comp - R).max():.3f}")
# E11's form on p is G (up to the factor 1/4)
E11form = lambda X, Y: np.trace(X @ Y) - 0.5 * np.trace(X) * np.trace(Y)
Em = np.array([[E11form(toX(a), toX(b)) for b in Vb] for a in Vb])
print(f"E11's level-zero form on p, pulled back to V, equals G/4: {np.abs(Em - Gm / 4).max():.1e}")
# Cartan majorants: of E11's form and of the plain trace form
maj_E11 = np.array([[-E11form(toX(a), omega(toX(b))) for b in Vb] for a in Vb])
maj_tr = np.array([[-np.trace(toX(a) @ omega(toX(b))) for b in Vb] for a in Vb])
print(f"E11's Cartan majorant -(X, omega Y) on V: signature {sig(maj_E11)} (not positive: the conformal mode)")
print(f"   it equals G(., T .)/4: {np.abs(maj_E11 - Gm @ T / 4).max():.1e}")
print(f"the trace form's Cartan majorant -tr(X omega(Y)) on V: signature {sig(maj_tr)}")
print(f"   it equals G(., R .)/4 = the observer majorant: {np.abs(maj_tr - Gm @ R / 4).max():.1e}")
print(f"tau = G^-1 G_0 (the ratio of E11's form to the trace form): {np.abs(tau - np.linalg.solve(Gm, G0m)).max():.1e}")
print(f"tau is a G-isometry and an involution: {np.abs(tau.T @ Gm @ tau - Gm).max():.1e}, {np.abs(tau @ tau - np.eye(10)).max():.1e}")
ev = np.linalg.eigvals(tau)
print(f"tau eigenvalues: +1 x {int(np.sum(np.isclose(ev, 1)))}, -1 x {int(np.sum(np.isclose(ev, -1)))} "
      "(it reverses only the conformal mode h ~ eta)")
gl_tau = lambda X: X - 0.5 * np.trace(X) * np.eye(4)
chk = max(np.abs(toh(gl_tau(toX(b))) - (lambda h: h - 0.5 * eta * np.trace(eta @ h))(b)).max() for b in Vb)
print(f"tau on p is X -> X - (1/2) tr(X) 1 (identity on sl(4), -1 on the trace): {chk:.1e}")
print("\nAnswer: no. omega o theta_EH restricts to T only; R = tau o T, where tau = G^-1 G_0 is the ratio of E11's")
print("invariant form to the plain trace form. Equivalently, R is the Cartan majorant of the trace form, written")
print("relative to E11's form. E11's own Cartan majorant on V is G(., T .), which is indefinite.")
