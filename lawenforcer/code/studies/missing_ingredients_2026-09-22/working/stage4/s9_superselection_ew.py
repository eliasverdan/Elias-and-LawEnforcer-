"""S9 (P1 sharpened): charge superselection needs a MASSLESS gauge field (Strocchi-Wightman / Swieca).  Does 'the final vacuum
keeps some massless gauge boson / some massless U(1)' favour D5 once the bidoublet phi in (1,2,2) is switched on?
Representation: z in C^4 (x) C^2_R, delta z = (A x 1 + 1 x B) z;  phi in M_2 (L x R), delta phi = t_L phi - phi B^T? We use the
convention that phi carries an R index transforming like z's R index conjugated: delta phi = t_L phi - phi B (phi -> U_L phi U_R^dag
with B acting on the column index as on C^2_R^*).  We test both conventions (B and B^T) to be safe.
Unbroken algebra = {(A, B, t_L) in su4+su2R+su2L : delta z z^T = 0 (i.e. delta z = 0), delta phi = 0}; report its dim and centre dim,
and whether a 'colour-blind hypercharge-like' U(1) (commuting with some su(3)) is massless.
Also: survival-hypothesis count = dim of the unbroken-group-invariant subspace of Sym^2(C^8) (right-handed Majorana bilinears
allowed by the unbroken group; > 1 means further R-handed states may pair up at m_R).
"""
from p_common import *
rng = np.random.default_rng(9)
GL = [0.5*s1, 0.5*s2, 0.5*s3]
GENS = [('A', t) for t in T4] + [('B', t) for t in T2] + [('L', t) for t in GL]

def action(g, z, phi, conv):
    kind, t = g
    if kind == 'A': dz = np.kron(t, f2) @ z; dphi = np.zeros((2, 2), complex)
    elif kind == 'B':
        dz = np.kron(e4, t) @ z
        dphi = -(phi @ (t if conv == 'B' else t.T))
    else: dz = np.zeros(8, complex); dphi = t @ phi
    return np.concatenate([dz.real, dz.imag, dphi.real.ravel(), dphi.imag.ravel()])

def unbroken(z, phi, conv='B'):
    M = np.array([action(g, z, phi, conv) for g in GENS]).T
    U, s, Vt = np.linalg.svd(M)
    r = int(np.sum(s > 1e-9*max(1, s.max())))
    return Vt[r:]
def op_of(c):
    X = np.zeros((8, 8), complex); Lx = np.zeros((2, 2), complex)
    for k, (kind, t) in enumerate(GENS):
        if kind == 'A': X += c[k]*np.kron(t, f2)
        elif kind == 'B': X += c[k]*np.kron(e4, t)
        else: Lx += c[k]*t
    return X, Lx
def centre_dim(Sb):
    n = len(Sb)
    if n == 0: return 0
    ops = [op_of(c) for c in Sb]
    rows = []
    for j in range(n):
        cols = []
        for i in range(n):
            X = ops[i][0] @ ops[j][0] - ops[j][0] @ ops[i][0]; Y = ops[i][1] @ ops[j][1] - ops[j][1] @ ops[i][1]
            cols.append(np.concatenate([X.real.ravel(), X.imag.ravel(), Y.real.ravel(), Y.imag.ravel()]))
        rows.append(np.array(cols).T)
    K = np.vstack(rows); s = np.linalg.svd(K, compute_uv=False)
    return n - int(np.sum(s > 1e-9*max(1, s.max())))
def colourblind_u1(Sb, starts=40):
    """min over unbroken elements with unit (B, t_L) part of the triple-eigenvalue defect of the colour part A"""
    if len(Sb) == 0: return np.inf
    from scipy.optimize import minimize
    def f(x):
        c = x @ Sb; A = sum(c[k]*T4[k] for k in range(15)); rest = np.linalg.norm(c[15:])
        if rest < 1e-6: return 10.0
        ev = np.sort(np.linalg.eigvalsh(A/rest)); return min(ev[2]-ev[0], ev[3]-ev[1])
    best = np.inf
    for _ in range(starts):
        r = minimize(f, rng.normal(size=len(Sb)), method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 4000})
        best = min(best, r.fun)
    return best
def inv_sym2_dim(Sb):
    """complex dim of {H in Sym^2(C^8) : X H + H X^T = 0 for all unbroken X (colour/R part)}"""
    Sbasis = []
    for i in range(8):
        for j in range(i, 8):
            E = np.zeros((8, 8), complex); E[i, j] = 1; E[j, i] = 1; Sbasis.append(E)
    ops = [op_of(c)[0] for c in Sb]
    if not ops: return 36
    cols = []
    for E in Sbasis:
        cols.append(np.concatenate([np.concatenate([(X @ E + E @ X.T).real.ravel(), (X @ E + E @ X.T).imag.ravel()]) for X in ops]))
    M = np.array(cols).T
    # complex-linear map; treat real and imaginary coefficient parts
    Mfull = np.hstack([M, np.array([np.concatenate([np.concatenate([(X @ (1j*E) + (1j*E) @ X.T).real.ravel(),
                                                                     (X @ (1j*E) + (1j*E) @ X.T).imag.ravel()]) for X in ops]) for E in Sbasis]).T])
    s = np.linalg.svd(Mfull, compute_uv=False)
    return (72 - int(np.sum(s > 1e-9*max(1, s.max()))))/2

lines = {
    'product nu_R (D5)': np.outer(e4[LEP], f2[UP]),
    'Schmidt 2 generic': np.outer(e4[LEP], f2[UP]) + 0.3*np.outer(e4[0], f2[DN]),
    'Schmidt 2 maximal': np.outer(e4[LEP], f2[UP]) + np.outer(e4[0], f2[DN]),
}
phis = {
    'phi = 0 (Majorana stage)': np.zeros((2, 2), complex),
    'phi aligned diag(1, 0.4)': np.diag([1.0, 0.4]).astype(complex),
    'phi generic random': rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)),
}
for conv in ('B', 'BT'):
    print("convention delta phi = t_L phi - phi %s" % ('B' if conv == 'B' else 'B^T'))
    for ln, Z in lines.items():
        z = vecZ(Z.astype(complex)); z /= np.linalg.norm(z)
        for pn, phi in phis.items():
            Sb = unbroken(z, phi, conv)
            n = len(Sb); c = centre_dim(Sb); cb = colourblind_u1(Sb) if n else np.inf
            inv = inv_sym2_dim(Sb)
            print("  %-20s %-26s unbroken dim %2d, centre %d, colour-blind T3R/T3L-carrying u(1): %s, invariant Sym^2 dim %.0f"
                  % (ln, pn, n, c, 'yes' if cb < 1e-6 else 'no (defect %.2f)' % cb, inv))
    print()
print("Reading: 'some massless gauge boson' (Swieca/Strocchi-Wightman superselection needs only this) holds for EVERY line;")
print("for entangled lines it survives even a generic bidoublet (colour-type u(1)/su(2) inside SU(4)), for the D5 line only if")
print("the bidoublet is aligned.  Only the COLOUR-BLIND, T3-carrying u(1) (the photon's type) singles out D5 -> circular.")
