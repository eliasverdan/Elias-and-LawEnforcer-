"""Referee W4, item 1 (loop part). Independent recomputation of the fermion-induced log-divergent kinetic terms.

Method (own derivation): real Grassmann psi on S+ with action ~ psi^T K^mu (d_mu + Sigma(omega_mu)) psi. Only the
antisymmetric part B of K^mu Sigma couples. The propagator is (K.k)^-1 = Khat.k / k^2 (Khat^a = eta^aa (K^a)^-1), so the
one-loop log part of the two-point function is Pi^{mu nu}_{ij} = c0 L sum_ab tr(B_i^mu Khat^a B_j^nu Khat^b) S_ab(p),
S_ab = p^2 eta_ab + 2 p_a p_b (structure checked separately in r0_integral.py).

ABSOLUTE normalisation c0: NOT taken from the compact block. It is fixed on two textbook systems written in the SAME
real formalism:
  (Q) one Dirac fermion of unit U(1) charge = two Majorana 4-spinors rotated into each other: Delta kappa = (4/3)/(16 pi^2)
      per unit L = log(Lambda^2/p^2) (QED: 1/e^2 runs by L/(12 pi^2));
  (W) one Weyl fermion of unit charge = one Majorana 4-spinor with the chiral rotation: Delta kappa = (2/3)/(16 pi^2).
The two must agree (consistency), and the compact generators of so(7,7) are then a PREDICTION, not an input.
"""
import sys, json, math
import numpy as np
sys.path.insert(0, '.')
from r_common import *

sys.stdout.reconfigure(encoding='utf-8')
out = {}
KK = 16 * math.pi ** 2
p_test = np.array([1.3, 0.4, -0.7, 0.2])                     # contravariant p^mu
p_lo = ETA4 @ p_test; p2 = p_test @ p_lo
S_ab = p2 * ETA4 + 2 * np.outer(p_lo, p_lo)                   # lower indices
Ptr = p2 * ETA4 - np.outer(p_test, p_test)                    # p^2 eta^{mu nu} - p^mu p^nu (eta^{..} = diag same)


def loop_T(Bs, Kh):
    """T[i, a, j, b] = tr(B_i Khat^a B_j Khat^b) for a list of antisymmetric vertex matrices."""
    n = len(Bs)
    M = np.array([B @ Kh[a] for B in Bs for a in range(4)])           # (n*4, d, d)
    V1 = M.reshape(n * 4, -1); V2 = np.transpose(M, (0, 2, 1)).reshape(n * 4, -1)
    return (V1 @ V2.T).reshape(n, 4, n, 4)


def contract(T, S):
    return np.einsum('iajb,ab->ij', T, S)


# ---------------------------------------------------------------- calibration systems (4D, real)
a1 = np.kron(np.array([[0., 1.], [1., 0.]]), np.eye(2))
a2 = np.kron(np.diag([1., -1.]), np.eye(2))
eps2 = np.array([[0., 1.], [-1., 0.]])
a3 = np.kron(eps2, eps2)
for x in (a1, a2, a3):
    assert np.allclose(x, x.T) and np.allclose(x @ x, np.eye(4))
assert np.allclose(a1 @ a2 + a2 @ a1, 0) and np.allclose(a1 @ a3 + a3 @ a1, 0) and np.allclose(a2 @ a3 + a3 @ a2, 0)
k4 = [-np.eye(4), a1, a2, a3]                                          # K^0 = -1 as on S+ (sign irrelevant for the loop)
chir = a1 @ a2 @ a3                                                    # central in Cl(3,0), square -1: Weyl U(1) generator
assert np.allclose(chir @ chir, -np.eye(4)) and all(np.allclose(chir @ x, x @ chir) for x in (a1, a2, a3))


def Khat_of(K):
    return [ETA4[a, a] * np.linalg.inv(K[a]) for a in range(4)]


def cliff_check(K, Kh):
    d = K[0].shape[0]
    return max(np.abs(K[a] @ Kh[b] + K[b] @ Kh[a] - 2 * ETA4[a, b] * np.eye(d)).max() for a in range(4) for b in range(4))


def vector_coeff(K, Sig):
    """for a vector-type coupling psi^T K^mu Sig psi A_mu: Pi_unnorm^{mu nu} = R (p^2 eta - pp); return R, residual."""
    Kh = Khat_of(K)
    Bs = []
    for mu in range(4):
        V = K[mu] @ Sig; Bs.append(0.5 * (V - V.T))
    T = loop_T(Bs, Kh); P = contract(T, S_ab)
    R = np.sum(P * Ptr) / np.sum(Ptr * Ptr)
    return R, np.abs(P - R * Ptr).max() / max(1e-30, np.abs(P).max()), cliff_check(K, Kh)


# (Q) Dirac, unit charge: two Majoranas, Sigma = eps2 x 1_4
KQ = [np.kron(np.eye(2), k) for k in k4]
RQ, resQ, clQ = vector_coeff(KQ, np.kron(eps2, np.eye(4)))
# (W) Weyl, unit charge: one Majorana, Sigma = chiral rotation
RW, resW, clW = vector_coeff(k4, chir)
c0 = -(4.0 / 3.0) / (KK * RQ)                     # per unit L, from QED
print(f'calibration: QED (Dirac, unit charge) R = {RQ:.6f} (transversality residual {resQ:.1e}, Clifford check {clQ:.1e})')
print(f'             Weyl (unit charge)       R = {RW:.6f} (residual {resW:.1e}); ratio R_QED/R_Weyl = {RQ / RW:.6f} (expected 2)')
print(f'             c0 = -(4/3)/(16 pi^2 R_QED) = {c0:.6e} per unit L;  Weyl prediction Delta kappa = {-c0 * RW * KK:.6f}/(16 pi^2) (expected 2/3)')
out['calib'] = dict(RQ=RQ, RW=RW, c0=c0)

# ---------------------------------------------------------------- Cl(7,7) in the referee basis
G = build_gammas()
dev, devT = check_gammas(G)
print(f'\nCl(7,7) referee basis: anticommutator deviation {dev:.1e}; Gamma^T = eta Gamma deviation {devT:.1e}')
Sp, Gs = weyl_projector(G)
R_ = lambda M: Sp.T @ M @ Sp
J = prod(G, [0, 1, 2, 3]); G4 = prod(G, [10, 11, 12, 13]); Cm = prod(G, [1, 2, 3, 10, 11, 12, 13])
K = [R_(Cm @ J @ (ETA[a] * G[a]) @ G4) for a in range(4)]
symdev = max(np.abs(k - k.T).max() for k in K)
ev0 = np.linalg.eigvalsh(K[0])
print(f'K^a = C_- J Gamma^a Gamma_(4) on S+: symmetric (max dev {symdev:.1e}); K^0 eigenvalues in [{ev0.min():.3f}, {ev0.max():.3f}]')
Kh = Khat_of(K)
print(f'K^a Khat^b + K^b Khat^a = 2 eta^ab: max dev {cliff_check(K, Kh):.1e}')
# homomorphism check of the spinor rep on random so(7,7) elements
rng = np.random.default_rng(7)
hm = 0.0
for _ in range(3):
    X = np.zeros((14, 14))
    for A in range(14):
        for B in range(A + 1, 14):
            X += rng.normal() * gen(A, B)
    S = spin_rep(G, X)
    for C in range(14):
        hm = max(hm, np.abs(S @ G[C] - G[C] @ S - sum(X[D, C] * G[D] for D in range(14))).max())
print(f'Sigma(X) represents X on vectors ([Sigma, Gamma_C] = X^D_C Gamma_D): max dev {hm:.1e}')
out['checks'] = dict(cliff=dev, transpose=devT, K_sym=symdev, hom=hm)

# compact generator prediction (absolute, from the QED c0)
for (A, B) in [(4, 5), (6, 9), (10, 11), (12, 13), (0, 1)]:
    Sig = R_(spin_rep(G, gen(A, B)))
    Kd = [k for k in K]
    Rg, resg, _ = vector_coeff(Kd, Sig)
    trSS = np.trace(Sig @ Sig)
    print(f'gen({LABELS[A]},{LABELS[B]}): Pi_unnorm = {Rg:9.4f} (p^2 eta - pp), residual {resg:.1e}; tr_S+(Sigma^2) = {trSS:.2f}; '
          f'absolute Delta kappa per family = {-c0 * Rg * KK:.6f}/(16 pi^2)' + ('   [Lorentz: not transverse/vector; ignore]' if A == 0 else ''))
    out[f'gen_{A}_{B}'] = dict(R=Rg, resid=resg, dk_family=-c0 * Rg * KK)
Rc = vector_coeff(K, R_(spin_rep(G, gen(4, 5))))[0]
print(f'  -> compact field omega along gen(A,B): Delta kappa = {-c0 * Rc * KK:.6f}/(16 pi^2) per family '
      f'(W4 used 4/3; 8/3 = (2/3) x sum q^2 with q = +-1/2 for the 16 Weyl fermions)')
print(f'  -> for the generator normalised to T(vector) = 1 (gen/sqrt2): {-c0 * Rc * KK / 2:.6f}/(16 pi^2) per family')
out['compact_dk_family'] = -c0 * Rc * KK


# ---------------------------------------------------------------- full block structure: all 91 generators x 4
def block_of(A, B):
    t = lambda C: 'P' if C < 4 else ('+' if C < 10 else '-')
    return {'PP': 'Lorentz', '++': 'so(6)', '--': 'so(4)', '+-': 'boost', '+P': 'mixedV+', '-P': 'mixedV-'}[''.join(sorted(t(A) + t(B)))]


gens = [(A, B) for A in range(14) for B in range(A + 1, 14)]
fields = [(A, B, mu) for (A, B) in gens for mu in range(4)]
SigR = {g: R_(spin_rep(G, gen(*g))) for g in gens}
Bs = []
for (A, B, mu) in fields:
    V = K[mu] @ SigR[(A, B)]; Bs.append(0.5 * (V - V.T))
Tall = loop_T(Bs, Kh)
blk = np.array([block_of(A, B) for (A, B, mu) in fields])
Tn = np.sqrt((Tall ** 2).sum(axis=(1, 3)))
names = ['so(6)', 'so(4)', 'boost', 'Lorentz', 'mixedV+', 'mixedV-']
cross = max(Tn[np.ix_(blk == x, blk == y)].max() for x in names for y in names if x != y)
within = {x: float(Tn[np.ix_(blk == x, blk == x)].max()) for x in names}
print(f'\nblock structure: largest loop tensor norm between different blocks {cross:.1e}; within: ' +
      ', '.join(f'{k} {v:.3g}' for k, v in within.items()))
nB = {x: int(sum(np.linalg.norm(Bs[i]) > 1e-9 for i in range(len(fields)) if blk[i] == x)) for x in names}
print('number of (generator, mu) vertices with a non-zero coupling, per block:', nB)
out['blocks'] = dict(cross=cross, within=within, n_coupled=nB)


# ---------------------------------------------------------------- gravitational modes in the referee parametrisation
def induced_form(Wlist, nfam=3):
    """Wlist: list of W-arrays (4 x 14 x 14), one per field component phi_i (the field is phi_i(x)); returns a function
    Pi(p) -> matrix (n x n), the log coefficient per unit L for nfam families, L_ind = (1/2) phi_i Pi_ij phi_j."""
    BsW = []
    for W in Wlist:
        V = sum(K[mu] @ R_(spin_rep(G, W[mu])) for mu in range(4))
        BsW.append(0.5 * (V - V.T))
    T = loop_T(BsW, Kh)

    def Pi(p_up):
        pl = ETA4 @ p_up; S = (p_up @ pl) * ETA4 + 2 * np.outer(pl, pl)
        return nfam * c0 * contract(T, S)
    return Pi, T, BsW


res = {}
# (a) Lorentz axial: field S^d (4 components)
Wax = [W_from_lorentz(axial_to_lorentz(np.eye(4)[d])) for d in range(4)]
Pi_ax, T_ax, _ = induced_form(Wax)
P = Pi_ax(p_test); Pt = p2 * ETA4 - np.outer(p_lo, p_lo)       # lower-index transverse structure for S^d (upper field)
Zax = -np.sum(P * Pt) / np.sum(Pt * Pt)
print(f'\naxial torsion S^d (omega_ab mu = eps_ab mu d S^d): Pi = -Z (p^2 eta_de - p_d p_e) with Z = {Zax:.6f} per unit L '
      f'(3 families) = {Zax * KK:.4f}/(16 pi^2); transversality residual {np.abs(P + Zax * Pt).max() / np.abs(P).max():.1e}')
print(f'   analytic expectation: 48 Weyl x (2/3) x (3/2)^2 = 72/(16 pi^2) = {72 / KK:.6f}')
res['axial_Z_S'] = Zax
# full Lorentz block: which directions get a kinetic term? (rank at generic p)
Wl = [W_from_lorentz(np.eye(24)[n]) for n in range(24)]
Pi_l, _, _ = induced_form(Wl)
evl = np.linalg.eigvalsh(0.5 * (Pi_l(p_test) + Pi_l(p_test).T))
rank_l = int((np.abs(evl) > 1e-9 * np.abs(evl).max()).sum())
# is the range inside the axial subspace?
Uax = np.array([axial_to_lorentz(np.eye(4)[d]) for d in range(4)]).T; Uax_o, _ = np.linalg.qr(Uax)
Ml = Pi_l(p_test); w_, v_ = np.linalg.eigh(0.5 * (Ml + Ml.T)); rng_v = v_[:, np.abs(w_) > 1e-9 * np.abs(w_).max()]
leak = np.linalg.norm(rng_v - Uax_o @ (Uax_o.T @ rng_v)) / np.linalg.norm(rng_v)
print(f'Lorentz block (24 components): induced form rank {rank_l} at generic p; range outside the axial subspace: {leak:.1e}')
res['lorentz_rank'] = rank_l; res['lorentz_leak'] = leak

# (b), (c) mixed, one internal direction each sign
trm, anti, symm = mixed_modes()
for I, lab in ((IDX['v1'], 'V+'), (IDX['s1'], 'V-')):
    Wm = [W_from_mixed(np.eye(16)[n].reshape(4, 4), I) for n in range(16)]
    Pi_m, _, Bm = induced_form(Wm)
    ncoupled = sum(np.linalg.norm(b) > 1e-9 for b in Bm)
    Pm = Pi_m(p_test)
    blocks = {}
    for (n1, U1) in (('trace', trm), ('anti', anti), ('sym', symm)):
        for (n2, U2) in (('trace', trm), ('anti', anti), ('sym', symm)):
            blocks[f'{n1}-{n2}'] = float(np.abs(U1.T @ Pm @ U2).max())
    # rest frame form on the modes
    pr = np.array([1.0, 0, 0, 0])
    Pr = Pi_m(pr)
    tr_rest = float((trm.T @ Pr @ trm)[0, 0])
    an_rest = np.linalg.eigvalsh(anti.T @ Pr @ anti)
    ps = np.array([0, 0, 0, 1.0])
    an_space = np.linalg.eigvalsh(anti.T @ Pi_m(ps) @ anti)
    tr_space = float((trm.T @ Pi_m(ps) @ trm)[0, 0])
    print(f'\nmixed {lab} (I = {LABELS[I]}): components x_(a mu) with a non-zero vertex: {ncoupled}/16')
    print('   mode-block norms at generic p:', {k: f'{v:.2e}' for k, v in blocks.items()})
    print(f'   trace mode: rest-frame coefficient of omega^2: {tr_rest:.6f} (= Z_c); spacelike frame (k_z^2): {tr_space:.6f}')
    print(f'   antisymmetric modes: rest-frame eigenvalues {np.round(an_rest, 6)}; spacelike-frame {np.round(an_space, 6)}')
    res[f'mixed_{lab}'] = dict(ncoupled=int(ncoupled), blocks=blocks, trace_rest=tr_rest, anti_rest=an_rest.tolist(),
                               anti_space=an_space.tolist(), trace_space=tr_space)
kc = 3 * out['compact_dk_family'] / KK
print(f'\ncompact field (omega along gen(A,B)), three families, per unit L: kappa_c = {kc:.6f} = 1/(2 pi^2) = {1 / (2 * math.pi ** 2):.6f}')
print(f'ratios to kappa_c: axial (normalised as W4, a = sqrt3 S): Z_a/kappa_c = {Zax / 3 / kc:.4f}; '
      f'V+ trace: {res["mixed_V+"]["trace_rest"] / kc:.4f}; V- antisym: {np.mean(res["mixed_V-"]["anti_rest"]) / kc:.4f}')
print(f'W4 values (run 4): kappa_c = {1 / (4 * math.pi ** 2):.6f}; axial Z_a 0.075991, V+ 0.151982, V- 0.025330')
print(f'referee values:     axial Z_a = {Zax / 3:.6f}, V+ = {res["mixed_V+"]["trace_rest"]:.6f}, V- = {np.mean(res["mixed_V-"]["anti_rest"]):.6f}')
res['kappa_c'] = kc
out['modes'] = res
json.dump(out, open('r1_loop_output.json', 'w'), indent=1, default=lambda x: x.tolist() if hasattr(x, 'tolist') else str(x))
np.save('r1_T_axial.npy', T_ax)
print('done')
