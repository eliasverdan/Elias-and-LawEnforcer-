# a1_total.py -- Test MAS, question A1 items 3-4 (horizontal structure; total-space metric)
# Run: py -3.11 a1_total.py  -> writes out_a1_total.txt
#
# DEFINITIONS (fixed before the first run)
#  Item 3. A point y = (x,g) of Y is a 0-jet. A diffeomorphism phi(x) = x + S(x,x)/2 (identity 1-jet, 2-jet S^c_ab
#   symmetric in ab) fixes y, acts as the identity on V_y and on T_xX, and moves the coordinate-horizontal plane
#   at y to the graph of delta_S : T_x -> V_y, delta_S(v)_ab = (g_cb S^c_ad + g_ac S^c_bd) v^d.
#   An order-zero natural horizontal distribution would be fixed by all delta_S.
#  Item 4. Model: X = R^4 with the flat background connection (coordinate-horizontal distribution H), Y = R^4 x F,
#   coordinates (x^a, y^i) with g = sum y^i S_i. Total metric hat-g = g_ab dx^a dx^b + c * G_{-1/2}(g)(dg,dg).
#   Its Levi-Civita coefficients are computed exactly (Koszul with analytic derivatives) at random Lorentzian g.
#   B_X := the off-diagonal (H<->V) part of Gamma(X^H, .). Gauss term Q(X,Y) := VV block of [Gamma_X, Gamma_Y]
#   (= the VV block of the curvature of hat-g for horizontal X,Y, since nothing depends on x here).
#
# EXPECTED OUTCOMES (written before the first run; hand derivation by the Koszul formula)
#  F1 rank of S -> delta_S is 40 = dim(T* (x) Sym^2 T*): the 2-jets act simply transitively on horizontal
#     planes at y, so NO invariant plane exists (no natural order-zero Ehresmann connection).
#  F2 VV block of Gamma(X^H, .) = 0 (the induced connection, flat here);  HV block: hor(nabla_X U) = g^-1 U X / 2;
#     VH block: vert(nabla_X Y) = S with c G(S,W) = -W(X,Y)/2;  fibres totally geodesic with
#     Gamma(U,W) = -(U g^-1 W + W g^-1 U)/2 (canonical connection), no horizontal part.
#  F3 B_X is skew for hat-g (in so(7,7) for c>0). I expect its spectrum to be real for some X and imaginary for
#     others (not confined to a compact subalgebra); exact pattern not predicted.
#  F4 Q(X,Y) lies in the Lorentz image rho_g(so(g)) and is kappa/c times rho(X wedge Y) with one constant kappa
#     (Schur: Lambda^2 T -> so(6,4) has a one-dimensional space of equivariant maps). kappa not predicted.
#  F5 signature of hat-g is (7,7) for c>0 and (5,9) for c<0 (base (1,3), fibre (6,4)).
import numpy as np
np.set_printoptions(linewidth=150, precision=5, suppress=True)
out = open(__file__.replace('a1_total.py', 'out_a1_total.txt'), 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); out.write(s + '\n'); print(s)
rng = np.random.default_rng(1120)
eta = np.diag([1., -1, -1, -1]); tr = np.trace
def E(a, b):
    M = np.zeros((4, 4)); M[a, b] = 1; return M
symb = [E(a, a) for a in range(4)] + [E(a, b) + E(b, a) for a in range(4) for b in range(a + 1, 4)]
SF = np.array([S.flatten() for S in symb]).T
def co(h): return np.linalg.lstsq(SF, h.flatten(), rcond=None)[0]
lam = -0.5

P('=== F1: action of 2-jets on horizontal planes ===')
for trial in range(2):
    a = rng.normal(size=(4, 4)); g = a.T @ eta @ a
    cols = []
    for c in range(4):
        for a_ in range(4):
            for b_ in range(a_, 4):
                S = np.zeros((4, 4, 4)); S[c, a_, b_] = 1; S[c, b_, a_] = 1
                d = np.einsum('cb,cad->abd', g, S) + np.einsum('ac,cbd->abd', g, S)
                cols.append(d.flatten())
    M = np.array(cols).T; s = np.linalg.svd(M, compute_uv=False)
    P('random Lorentzian g: 2-jets dim', M.shape[1], '; rank of S -> delta_S =', int((s > 1e-9 * s[0]).sum()),
      '; target dim T*(x)Sym^2T* = 40 (image symmetric in ab:', np.allclose(M.reshape(4, 4, 4, -1), M.reshape(4, 4, 4, -1).transpose(1, 0, 2, 3)), ')')
P('order one: -1 in O(1,3) acts by -1 on T*(x)Sym^2T* (odd rank), so the only invariant element is 0 [trivial; stated in report]')

def Gg(g, h, k):
    gi = np.linalg.inv(g); return tr(gi @ h @ gi @ k) + lam * tr(gi @ h) * tr(gi @ k)
def dG(g, l, h, k):
    gi = np.linalg.inv(g)
    return (-tr(gi @ l @ gi @ h @ gi @ k) - tr(gi @ h @ gi @ l @ gi @ k)
            - lam * (tr(gi @ l @ gi @ h) * tr(gi @ k) + tr(gi @ h) * tr(gi @ l @ gi @ k)))
def total(g, c):
    gh = np.zeros((14, 14)); gh[:4, :4] = g
    gh[4:, 4:] = c * np.array([[Gg(g, S, T) for T in symb] for S in symb])
    d = np.zeros((14, 14, 14))                      # d[L,I,J] = partial_L hat-g_IJ ; zero for L<4
    for l, S in enumerate(symb):
        d[4 + l, :4, :4] = S
        d[4 + l, 4:, 4:] = c * np.array([[dG(g, S, A, B) for B in symb] for A in symb])
    low = 0.5 * (np.einsum('ilj->lij', d) + np.einsum('jli->lij', d) - d)   # Gamma_{L,IJ}
    Gam = np.einsum('kl,lij->kij', np.linalg.inv(gh), low)
    return gh, Gam

for c in [1.0, -1.0, 2.5]:
    P('\n=== c = %s ===' % c)
    a = rng.normal(size=(4, 4)); g = a.T @ eta @ a; gi = np.linalg.inv(g)
    gh, Gam = total(g, c); ev = np.linalg.eigvalsh(gh)
    P('F5 signature of hat-g (+,-):', (int((ev > 0).sum()), int((ev < 0).sum())))
    P('F2 VV block of Gamma(X^H,.) max abs:', float(np.abs(Gam[4:, :4, 4:]).max()),
      ' HH block of Gamma(X^H,.) max abs:', float(np.abs(Gam[:4, :4, :4]).max()))
    e1 = 0; e2 = 0; e3 = 0; e4 = 0
    Gm = gh[4:, 4:]
    for i, U in enumerate(symb):
        for a_ in range(4):
            X = np.eye(4)[a_]
            e1 = max(e1, np.abs(Gam[:4, a_, 4 + i] - 0.5 * gi @ U @ X).max())
    for a_ in range(4):
        for b_ in range(4):
            rhs = np.array([-0.5 * W[a_, b_] for W in symb]); S = np.linalg.solve(Gm, rhs)
            e2 = max(e2, np.abs(Gam[4:, a_, b_] - S).max())
    for i, U in enumerate(symb):
        for j, W in enumerate(symb):
            e3 = max(e3, np.abs(Gam[4:, 4 + i, 4 + j] - co(-0.5 * (U @ gi @ W + W @ gi @ U))).max())
            e4 = max(e4, np.abs(Gam[:4, 4 + i, 4 + j]).max())
    P('F2 errors: hor(nabla_X U) - g^-1 U X/2: %.1e ; vert(nabla_X Y) - S: %.1e ; fibre Gamma - canonical: %.1e ; hor(nabla_U W): %.1e' % (e1, e2, e3, e4))
    # B_X
    def Gx(X): return np.einsum('kaj,a->kj', Gam[:, :4, :], X)
    L = np.linalg.cholesky(g @ np.diag([1, -1, -1, -1.]) @ g.T + 0 * g) if False else None
    w, V = np.linalg.eigh(g)      # build g-orthonormal frame via congruence a^-1
    fr = np.linalg.inv(a)         # columns e_mu with g(e_mu,e_nu) = eta
    assert np.allclose(fr.T @ g @ fr, eta)
    for name, X in [('timelike e0', fr[:, 0]), ('spacelike e1', fr[:, 1]), ('null e0+e1', fr[:, 0] + fr[:, 1])]:
        B = Gx(X); sk = np.abs(gh @ B + B.T @ gh).max(); evs = np.linalg.eigvals(B)
        nz = evs[np.abs(evs) > 1e-7]
        P('F3 B_X, X %-13s: skew for hat-g (%.0e); rank %d; nonzero eigenvalues: %s'
          % (name, sk, np.linalg.matrix_rank(B, 1e-9), np.round(np.sort_complex(nz), 4).tolist()))
    # Gauss term
    def rho(W): return np.array([co(-(W.T @ S + S @ W)) for S in symb]).T
    gens = []
    for m_ in range(4):
        for n_ in range(m_ + 1, 4):
            Wm = np.outer(fr[:, m_], g @ fr[:, n_]) - np.outer(fr[:, n_], g @ fr[:, m_]); gens.append(rho(Wm))
    Rm = np.array([x.flatten() for x in gens]).T
    worst = 0; kap = []
    for _ in range(6):
        X = rng.normal(size=4); Yv = rng.normal(size=4)
        Q = (Gx(X) @ Gx(Yv) - Gx(Yv) @ Gx(X))[4:, 4:]
        cf = np.linalg.lstsq(Rm, Q.flatten(), rcond=None)[0]; worst = max(worst, np.abs(Rm @ cf - Q.flatten()).max())
        W = np.outer(X, g @ Yv) - np.outer(Yv, g @ X); RW = rho(W)
        kap.append(float(np.sum(Q * RW) / np.sum(RW * RW) * c))
        worst = max(worst, np.abs(Q - kap[-1] / c * RW).max())
    P('F4 Gauss term Q(X,Y): residual outside {kappa/c * rho(X^Y)}: %.1e ; kappa values: %s' % (worst, np.round(kap, 6).tolist()))
    QH = (Gx(X) @ Gx(Yv) - Gx(Yv) @ Gx(X))[:4, :4]; W = np.outer(X, g @ Yv) - np.outer(Yv, g @ X)
    P('   HH block of [Gamma_X,Gamma_Y] = kappa_H/c * (X^Y) with kappa_H = %.6f, residual %.1e'
      % (c * np.sum(QH * W) / np.sum(W * W), np.abs(QH - np.sum(QH * W) / np.sum(W * W) * W).max()))
    P('   HV and VH blocks of [Gamma_X,Gamma_Y] max abs: %.1e' % max(np.abs((Gx(X) @ Gx(Yv) - Gx(Yv) @ Gx(X))[:4, 4:]).max(),
                                                                       np.abs((Gx(X) @ Gx(Yv) - Gx(Yv) @ Gx(X))[4:, :4]).max()))
out.close()
