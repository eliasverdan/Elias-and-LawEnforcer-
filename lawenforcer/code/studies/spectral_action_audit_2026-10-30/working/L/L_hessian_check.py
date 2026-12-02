"""
Auditor L, 30 Oct 2026.  Claims L5 (partner-slope lemma) and L8 (physical-hierarchy Hessian).
Own construction of D_E(phi,H) (RS l.1150), own composite H(X), own finite differences.

 (1) Trace identities: Tr D^2 = 4 tr K + 2||H||^2, Tr D^4 = 4 tr K^2 + 8 tr(K HH^dag) + 2 tr((HH^dag)^2),
     K = B^dag B on the right slots (B = 1_4 (x) phi here).
 (2) Shape mass at an X-stationary aligned vacuum of V = c4 Tr D^4 - c2 Tr D^2 (plus a Dirac tuning delta*4 tr K
     that does not involve X): m^2 = -2 c2 + 4 c4 (m(e_R)^2 + m(u_R)^2), with metric G = Tr(dD)^2.
     Control: the formula with m(u_R) replaced by m(d_R) (differs when up != down) must fail.
 (3) Partner-slope lemma, exact functional: along X = r e_3 e_0^T + x e_j e_1^T at phi = 0,
     Tr g(D^2)(x) - Tr g(D^2)(0) = 2[2 g(r^2 x^2) + g(x^4) - 3 g(0)] for any g; mass^2 = 2 g'(0) (metric 2||dH||^2).
"""
import numpy as np
rng = np.random.default_rng(27)

def DE(phi, H):
    blk = np.zeros((4, 4), complex); blk[0:2, 2:4] = phi; blk[2:4, 0:2] = phi.conj().T
    A = np.kron(np.eye(4), blk)
    T = np.zeros((16, 8))
    for I in range(4):
        for a in range(2):
            T[4 * I + 2 + a, 2 * I + a] = 1.0
    Mm = T @ H @ T.T
    return np.block([[A, Mm], [Mm.conj().T, A.conj()]])

def H_of_X(X):
    # H_(Ia),(Jb) = X_(J,a) X_(I,b), index (I,a) -> 2I + a
    return np.einsum("Ja,Ib->IaJb", X, X).reshape(8, 8)

out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# (1)
worst2 = worst4 = 0.0
for _ in range(10):
    phi = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    X = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2)); H = H_of_X(X)
    D = DE(phi, H)
    B = np.kron(np.eye(4), phi)                      # maps R (colour x R-iso) to L (colour x L-iso)
    K = B.conj().T @ B; HH = H @ H.conj().T
    t2 = np.trace(D @ D).real; t4 = np.trace(D @ D @ D @ D).real
    p2 = 4 * np.trace(K).real + 2 * np.linalg.norm(H) ** 2
    p4 = 4 * np.trace(K @ K).real + 8 * np.trace(K @ HH).real + 2 * np.trace(HH @ HH).real
    # control: HH^T in place of HH (wrong index placement) must fail
    worst2 = max(worst2, abs(t2 - p2) / t2); worst4 = max(worst4, abs(t4 - p4) / t4)
c4ctl = abs(t4 - (4 * np.trace(K @ K).real + 8 * np.trace(K @ (H.conj().T @ H)).real + 2 * np.trace(HH @ HH).real)) / t4
P("(1) Tr D^2 identity rel.dev %.1e ; Tr D^4 identity rel.dev %.1e ; control (H^dag H in the portal) rel.dev %.1e" % (worst2, worst4, c4ctl))
P("    note: K here is on the R slots (B^dag B) and HH = H H^dag; the portal identity holds with H H^dag, see control.")

# (2) shape mass at an X-stationary aligned vacuum
def V(c2, c4, delta, phi, X):
    D = DE(phi, H_of_X(X)); D2 = D @ D
    B = np.kron(np.eye(4), phi); K = B.conj().T @ B
    return (c4 * np.trace(D2 @ D2) - c2 * np.trace(D2)).real + delta * 4 * np.trace(K).real

P("(2) shape-direction mass^2 vs -2c2 + 4c4(m(e_R)^2 + m(u_R)^2)")
P("    %8s %8s %8s %8s | %14s %14s %14s" % ("c4", "r", "m_up", "m_dn", "FD mass^2", "formula", "control(dR)"))
worst = 0.0; ctl = 0.0
for (c4, r, mu, md) in [(1.0, 1.0, 0.3, 0.1), (0.7, 1.3, 0.05, 0.4), (1.0, 1.0, 1e-3, 2e-3), (2.0, 0.8, 0.6, 0.2), (1.0, 1.0, 0.9, 0.0)]:
    phi = np.diag([mu, md]).astype(complex)      # colour universal: m(u_R)=m(nu_R)=mu, m(d_R)=m(e_R)=md
    # radial stationarity on the nu_R line fixes c2 (the Dirac tuning delta does not involve X):
    # V(r) X-part = c4 (2 r^8 + 8 mu^2 r^4) - c2 2 r^4  ->  d/d(r^4): c4 (4 r^4 + 8 mu^2) - 2 c2 = 0
    c2 = c4 * (2 * r ** 4 + 4 * mu ** 2)
    X0 = np.zeros((4, 2), complex); X0[3, 0] = r
    # check stationarity numerically along r
    h = 1e-4
    dr = (V(c2, c4, 0, phi, X0 * (1 + h / r)) - V(c2, c4, 0, phi, X0 * (1 - h / r))) / (2 * h)
    # shape direction: e_j e_1^T, j = 0 (colour 1), real part
    E = np.zeros((4, 2), complex); E[0, 1] = 1.0
    hh = 1e-3
    d2 = (V(c2, c4, 0, phi, X0 + hh * E) - 2 * V(c2, c4, 0, phi, X0) + V(c2, c4, 0, phi, X0 - hh * E)) / hh ** 2
    G = 4 * r ** 2                                   # Tr(dD)^2 = 2||dH||^2, ||dH||^2 = 2 r^2 per unit
    m2 = d2 / G
    form = -2 * c2 + 4 * c4 * (md ** 2 + mu ** 2)
    cform = -2 * c2 + 4 * c4 * (md ** 2 + md ** 2)
    worst = max(worst, abs(m2 - form) / max(1.0, abs(form))); ctl = max(ctl, abs(m2 - cform) / max(1.0, abs(cform)))
    P("    %8.3f %8.3f %8.4f %8.4f | %14.8f %14.8f %14.8f   (radial dV/dr = %.1e)" % (c4, r, mu, md, m2, form, cform, dr))
P("    worst rel. dev of formula %.1e ; control worst rel. dev %.1e (must be >> 1e-6)" % (worst, ctl))
P("    at m_D/M_R = eps: m^2 = -2 c2 + O(eps^2 c2); eps = 2e-12 gives relative correction ~ %.0e" % ((2e-12) ** 2 * 2))

# (3) partner-slope lemma, exact functional, phi = 0
P("(3) partner-slope identity for the exact functional Tr g(D^2) at phi = 0")
gs = {"e^-m(1+0.8cos5m)": lambda m: np.exp(-m) * (1 + 0.8 * np.cos(5 * m)), "1/(1+m)^2": lambda m: (1 + m) ** -2.0,
      "sin(3m)e^-m": lambda m: np.sin(3 * m) * np.exp(-m)}
for nm, g in gs.items():
    r = 1.1; worst = 0.0
    for x in [0.05, 0.3, 0.8, 1.5]:
        X = np.zeros((4, 2), complex); X[3, 0] = r; X[1, 1] = x
        X0 = np.zeros((4, 2), complex); X0[3, 0] = r
        ev = np.linalg.eigvalsh(DE(np.zeros((2, 2)), H_of_X(X))) ** 2
        ev0 = np.linalg.eigvalsh(DE(np.zeros((2, 2)), H_of_X(X0))) ** 2
        lhs = np.sum(g(ev)) - np.sum(g(ev0))
        rhs = 2 * (2 * g(r * r * x * x) + g(x ** 4) - 3 * g(0.0))
        worst = max(worst, abs(lhs - rhs) / max(abs(rhs), 1e-12))
    # mass^2 at x -> 0: second derivative / metric (metric 2||dH||^2 = 4 r^2)
    hh = 1e-4
    def T(x):
        X = np.zeros((4, 2), complex); X[3, 0] = r; X[1, 1] = x
        return np.sum(g(np.linalg.eigvalsh(DE(np.zeros((2, 2)), H_of_X(X))) ** 2))
    m2 = (T(hh) - 2 * T(0) + T(-hh)) / hh ** 2 / (4 * r * r)
    gp0 = (g(1e-6) - g(-1e-6)) / 2e-6
    P("    g = %-18s identity worst rel.dev %.1e ; FD mass^2 %.6f vs 2 g'(0) = %.6f" % (nm, worst, m2, 2 * gp0))

open(__file__.replace(".py", "_output.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
