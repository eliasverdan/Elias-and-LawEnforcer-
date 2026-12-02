"""S3 (P2): the vacuum as a Fock / quasi-free state.  Two different Clifford algebras are involved:
 (i)  SECOND quantisation: the CAR algebra of the 8 Majorana-coupled Weyl fields (one-particle internal space C^8).
      The Majorana condensate state is the Bogoliubov (BdG) vacuum Omega_H.  It is quasi-free (Gaussian) and pure for
      EVERY H, and it is U(8)-covariant: every property is a function of the singular values of H.
 (ii) FIRST quantisation: the fibre Clifford algebra Cl(V_C) = Cl(10), whose half-spin module is the 16.  A line z in the
      16 is a 'Fock vacuum' of Cl(10) (pure spinor, dim of annihilator L_z = 5) iff it is the vacuum of a G-orthogonal
      complex structure; on the R block this is Schmidt rank one (paper prop:pure; stage-3 o4).
Computations:
 A. BdG vacuum at momenta k in (0, Lambda]: fidelity with the massless vacuum, Shale-Stinespring HS norm^2 (sum sin^2),
    ODLRO / anomalous-density norm ||F||^2 and the k -> 0 ground-state degeneracy, for vacua of FIXED ||H||:
    rank-one product line, rank-one entangled line (paper's D5 arena), cone max-spread (rank 4), 1_8 (rank 8).
 B. Cl(10) purity and sub-Clifford marginals for product vs entangled z.
 C. Ground states of internal Hamiltonians on the 8-dim R block: one-body (element of spin(6)+spin(4), 'external field'),
    element of spin(10) on the full 16, generic two-body Hermitian 8x8; and the PS-invariant case (Schur).
"""
from p_common import *
from functools import reduce
rng = np.random.default_rng(11)

# ---------------- A. BdG vacuum ----------------
def bdg_quantities(Delta, ks):
    """Nambu BdG h_k = [[k 1, Delta], [Delta^dag, -k 1]] on (c_k, c^dag_{-k}); returns per-k lists computed from the
    explicit 16x16 matrix (no Takagi form used)."""
    n = Delta.shape[0]; out = {'logfid': 0.0, 'hs2': 0.0, 'F2': 0.0}
    for k in ks:
        h = np.block([[k*np.eye(n), Delta], [dag(Delta), -k*np.eye(n)]])
        w, V = np.linalg.eigh(h)
        Vneg = V[:, w < 0]                     # occupied quasiparticle 'sea'
        P = Vneg @ dag(Vneg)                   # generalized density: [[<c c^dag>.., ], ...]
        rho = P[:n, :n]                        # <c c^dag>-type block; massless vacuum has rho = 0 (k>0: c_k empty)
        F = P[:n, n:]                          # anomalous block ~ <c c>
        # fidelity |<0|Omega>|^2 = det(1 - rho) for the particle block (quasi-free overlap formula, pure states)
        out['logfid'] += np.log(np.real(np.linalg.det(np.eye(n) - rho)))
        out['hs2'] += np.real(np.trace(rho))    # sum of sin^2 theta = HS norm^2 of the Bogoliubov off-diagonal part
        out['F2'] += np.real(np.linalg.norm(F)**2)
    return out
def zero_modes_k0(Delta):
    s = np.linalg.svd(Delta, compute_uv=False); return int(np.sum(s < 1e-12))
def line(Z): z = vecZ(Z.astype(complex)); return np.outer(z, z)
def composite(X): return np.einsum('ja,ib->iajb', X, X).reshape(8, 8)
vacua = {
    'line, product (nu_R)       [D5 arena]': line(np.outer(e4[LEP], f2[UP])),
    'line, entangled (0.8, 0.6) [D5 arena]': line(0.8*np.outer(e4[LEP], f2[UP]) + 0.6*np.outer(e4[0], f2[DN])),
    'line, maximally entangled  [D5 arena]': line(np.outer(e4[LEP], f2[UP]) + np.outer(e4[0], f2[DN])),
    'cone max-spread H(X) (rank 4)': composite(np.outer(e4[LEP], f2[UP]) + np.outer(e4[2], f2[DN]) + 0j),
    '1_8 (rank 8)': np.eye(8, dtype=complex),
}
m0 = 0.5                                        # fixed Frobenius norm ||H|| (in units of the cutoff Lambda = 1)
ks = np.linspace(1e-3, 1.0, 400)
print("A. BdG (Bogoliubov) vacuum of the Majorana-coupled fields, ||H||_F = %.2f, 400 momenta in (0, 1]" % m0)
print("   %-40s rank  singular values          log-fidelity   HS^2 (Shale-St.)   ODLRO ||F||^2   k->0 zero modes" % 'vacuum')
for nm, H in vacua.items():
    H = m0*H/np.linalg.norm(H)
    sv = np.linalg.svd(H, compute_uv=False)
    q = bdg_quantities(H, ks)
    print("   %-40s %d     %-24s %12.6f   %12.6f      %12.6f      %d" % (nm, int(np.sum(sv > 1e-12)),
          np.array2string(np.round(sv[sv > 1e-12], 3), separator=','), q['logfid'], q['hs2'], q['F2'], zero_modes_k0(H)))
print("   -> on the D5 arena (lines) all Fock/Bogoliubov quantities are identical (U(8) covariance);"
      " off it, fidelity & HS favour concentrated (rank one), ODLRO & a unique k->0 vacuum favour spread.")

# ---------------- B. Cl(10) purity ----------------
s0 = np.eye(2, dtype=complex)
def kr(*a): return reduce(np.kron, a)
G = []
for k in range(5):
    pre = [s3]*k; post = [s0]*(4-k)
    G.append(kr(*(pre + [s1] + post))); G.append(kr(*(pre + [s2] + post)))
g7 = kr(s3, s3, s3, s0, s0); r5 = kr(s0, s0, s0, s3, s3)
blk = np.where((np.diag(g7).real < 0) & (np.diag(r5).real < 0))[0]          # one (4,2) Weyl block (as in stage-3 o4)
Gam11 = reduce(np.matmul, G) * (1j)**5
def dimL(psi):
    M = np.column_stack([GA @ psi for GA in G]); s = np.linalg.svd(M, compute_uv=False); return 10 - int(np.sum(s > 1e-9))
def psi_of(Z): v = np.zeros(32, complex); v[blk] = Z.ravel(); return v
print("\nB. Cl(10) purity (dim L_z = 5 <=> Fock vacuum of a complex structure on V) and sub-Clifford marginals")
for nm, Z in (('product', np.outer(rng.normal(size=4)+1j*rng.normal(size=4), rng.normal(size=2)+1j*rng.normal(size=2))),
              ('entangled random', rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2))),
              ('maximally entangled', np.outer(e4[0], f2[0]) + np.outer(e4[1], f2[1]))):
    Z = Z/np.linalg.norm(Z)
    rc = Z @ dag(Z)                                   # marginal on the Cl(6) (colour, V_+) factor
    print("   %-22s dim L_z = %d   purity of Cl(6)-marginal tr rho^2 = %.4f   (1 = pure)" % (nm, dimL(psi_of(Z)), np.real(np.trace(rc @ rc))))

# ---------------- C. ground states of internal Hamiltonians ----------------
def ground(Hm):
    w, V = np.linalg.eigh(Hm); gap = w[1]-w[0]; return V[:, 0], gap
def schmidt_rank(v, tol=1e-6):
    s = np.linalg.svd(v.reshape(4, 2), compute_uv=False); return int(np.sum(s > tol*s.max()))
def spin_gen(a, b): return 0.5j*G[a] @ G[b]        # Hermitian spin(10) generator (i/2) Gamma_a Gamma_b, a != b
print("\nC. ground states on the internal space")
res = {'one-body so(6)+so(4) on R block': [], 'spin(10) element on 16': [], 'generic two-body on R block': []}
P16 = np.where(np.abs(np.diag(Gam11) - 1) < 1e-9)[0]
if len(P16) != 16:
    P16 = np.where(np.abs(np.diag(Gam11) + 1) < 1e-9)[0]
for t in range(300):
    w6 = rng.normal(size=(6, 6)); w6 = w6 - w6.T; w4 = rng.normal(size=(4, 4)); w4 = w4 - w4.T
    h = sum(w6[a, b]*spin_gen(a, b) for a in range(6) for b in range(a+1, 6)) + \
        sum(w4[a, b]*spin_gen(6+a, 6+b) for a in range(4) for b in range(a+1, 4))
    hb = h[np.ix_(blk, blk)]
    v, gap = ground(hb); res['one-body so(6)+so(4) on R block'].append((schmidt_rank(v), gap))
    w10 = rng.normal(size=(10, 10)); w10 = w10 - w10.T
    h10 = sum(w10[a, b]*spin_gen(a, b) for a in range(10) for b in range(a+1, 10))
    h16 = h10[np.ix_(P16, P16)]
    v16, gap16 = ground(h16); psi = np.zeros(32, complex); psi[P16] = v16
    res['spin(10) element on 16'].append((dimL(psi), gap16))
    Hr = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); Hr = Hr + dag(Hr)
    v2, gap2 = ground(Hr); res['generic two-body on R block'].append((schmidt_rank(v2), gap2))
for k, L in res.items():
    vals = [x[0] for x in L]; gaps = [x[1] for x in L]
    lab = 'dim L (5 = pure)' if 'spin(10)' in k else 'Schmidt rank'
    print("   %-36s %s of the ground state: %s ; min gap %.2e" % (k, lab, dict(zip(*np.unique(vals, return_counts=True))), min(gaps)))
print("   PS-invariant internal Hamiltonian on the irreducible (4bar,1,2): a multiple of 1 (Schur) -> 8-fold degenerate,"
      " selects nothing.")
