"""Referee check r1 (E3F check 3a): the H block and the portal (phi-phi-H-H) block of the three-family spectral quartic.

Own construction, no import of e3f_common, e2e_common or ro_common.  The record's field-coordinate conventions (the
natural real basis of Sym^2(C^8) and the bidoublet basis E(2,a,b) x (1, i)) are re-typed here, because the stored
tensors are expressed in them; their orthonormality is checked.

For P-U and T2(0) (and P-H as the one-family reference), at random field points:
  (i)   my own 48 x 48 mass matrix M = sqrt8 g (H (x) F) [R,R] + (g/sqrt2)(1_4 (x) C (x) D) [L,R] + transpose, and
        V4 = tr((M^dag M)^2)/(8 g^2) split exactly into its phi^0, phi^2 and phi^4 parts (V4 is a polynomial in the
        phi scale s with only even powers; the odd coefficients are checked to vanish);
  (ii)  H^4 part / one-family H^4 part = rho_M = sum fhat^4, and phi^2 H^2 part / one-family = c = tr(F^dag F D^dag D);
  (iii) the stored spec_H tensor, contracted at the same H-only q, equals my H^4 part, and the stored portal tensor's
        8 x 8 mass matrix K_phi(q) equals my d^2 V4/dphi dphi at phi = 0 (full matrix, in the record's basis, with the
        conjugation convention identified), and its eigenvalues equal c x eig(B_c)/(2b) x 4 (the E2E formula).
Usage: python r1_quartic_blocks.py <run_id>
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
import json
import time
import pathlib
DEPS = str(_REPO / "code/scripts/_deps")
sys.path.insert(0, DEPS)
import numpy as np  # noqa: E402

assert np.__file__.lower().startswith(DEPS.lower()), np.__file__
T0 = time.time()
RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
HERE = pathlib.Path(__file__).resolve().parent
SCR = pathlib.Path(str(_REPO / "scratch/e3f"))
g = 0.53513
g2 = g*g
b1 = 1/(8*g2)
OUT = dict(numpy=np.__version__, checks={})


def log(s):
    print(f'{s}  [{time.time() - T0:.0f} s]', flush=True)


def E(n, i, j):
    M = np.zeros((n, n), complex)
    M[i, j] = 1
    return M


# the record's coordinate conventions (re-typed): natural basis of Sym^2(C^8); bidoublet basis
HB = []
for i in range(8):
    for j in range(i, 8):
        Bm = E(8, i, j) + (E(8, j, i) if j != i else 0)
        cc = 1/np.sqrt(2) if i == j else 0.5
        for ph in (1, 1j):
            HB.append(ph*cc*Bm)
HB = np.array(HB)                                   # (72, 8, 8)
CB = np.array([E(2, a, b_)*ph for a in range(2) for b_ in range(2) for ph in (1, 1j)])   # (8, 2, 2)
gramH = 2*np.real(np.einsum('aij,bij->ab', np.conj(HB), HB))
gramC = np.real(np.einsum('aij,bij->ab', np.conj(CB), CB))
OUT['checks']['basis_orthonormal'] = dict(H=float(np.max(np.abs(gramH - np.eye(72)))),
                                          C=float(np.max(np.abs(gramC - np.eye(8)))))
log(f"bases orthonormal: H {OUT['checks']['basis_orthonormal']['H']:.1e}, C {OUT['checks']['basis_orthonormal']['C']:.1e}")


def H_of(q):
    return np.tensordot(q, HB, axes=(0, 0))


def C_of(p):
    return np.tensordot(p, CB, axes=(0, 0))


# own textures
def pmns(s12sq=0.308, s13sq=0.02215, s23sq=0.470, delta_deg=212.0):
    s12, s13, s23 = np.sqrt(s12sq), np.sqrt(s13sq), np.sqrt(s23sq)
    c12, c13, c23 = np.sqrt(1 - s12sq), np.sqrt(1 - s13sq), np.sqrt(1 - s23sq)
    d = np.deg2rad(delta_deg)
    R23 = np.array([[1, 0, 0], [0, c23, s23], [0, -s23, c23]], complex)
    U13 = np.array([[c13, 0, s13*np.exp(-1j*d)], [0, 1, 0], [-s13*np.exp(1j*d), 0, c13]], complex)
    R12 = np.array([[c12, s12, 0], [-s12, c12, 0], [0, 0, 1]], complex)
    return R23 @ U13 @ R12


I3 = np.eye(3, dtype=complex)
e3 = np.diag([0, 0, 1]).astype(complex)
U = pmns()
assert np.max(np.abs(U @ U.conj().T - I3)) < 1e-14
m = np.array([0.0, np.sqrt(7.49e-5), np.sqrt(2.513e-3)])
FT2 = np.conj(U) @ np.diag(m) @ U.conj().T
FT2 = FT2/np.linalg.norm(FT2)
TEX = {'P-H': (e3, e3), 'P-U': (I3/np.sqrt(3), I3/np.sqrt(3)), 'T2(0)': (FT2, e3)}


def fam_data(F, D):
    s = np.linalg.svd(F, compute_uv=False)
    return float(np.sum(s**4)/np.sum(s**2)**2), float(np.real(np.trace(F.conj().T @ F @ D.conj().T @ D))), s


def mass48(H, C, F, D, s=1.0):
    M = np.zeros((48, 48), complex)
    M[24:, 24:] = np.sqrt(8)*g*np.kron(H, F)
    Dir = (g/np.sqrt(2))*np.kron(np.kron(np.eye(4), C), D)*s
    M[:24, 24:] = Dir
    M[24:, :24] = Dir.T
    return M


def V4(M):
    MM = M.conj().T @ M
    return float(np.real(np.trace(MM @ MM)))/(8*g2)


def parts(H, C, F, D):
    """Exact phi-power decomposition: V4(s) = a0 + a1 s + a2 s^2 + a3 s^3 + a4 s^4 from s = -2..2."""
    ss = np.array([-2.0, -1.0, 0.0, 1.0, 2.0])
    vals = np.array([V4(mass48(H, C, F, D, s)) for s in ss])
    A = np.vander(ss, 5, increasing=True)
    co = np.linalg.solve(A, vals)
    return co


def Kphi_mine(H, F, D):
    """d^2 V4 / dphi_A dphi_B at phi = 0 in the CB basis: the s^2 coefficient is (1/2) phi^T K phi."""
    def q2(p):
        return parts(H, C_of(p), F, D)[2]
    K = np.zeros((8, 8))
    ee = np.eye(8)
    d = [q2(ee[a]) for a in range(8)]
    for a in range(8):
        K[a, a] = 2*d[a]
        for b_ in range(a):
            K[a, b_] = K[b_, a] = q2(ee[a] + ee[b_]) - d[a] - d[b_]
    return K


def Bc_eigs(H):
    G = H @ H.conj().T
    Bc = sum(G[2*c:2*c + 2, 2*c:2*c + 2] for c in range(4))
    return np.sort(np.repeat(np.linalg.eigvalsh(Bc)/(2*b1), 4))


rng = np.random.default_rng(424242)
pts = []
for k in range(4):
    q = rng.normal(size=72)*0.3
    p = rng.normal(size=8)*0.3
    pts.append((q, p))

# (i)-(ii): ratios to the one-family (P-H) parts
ref = {}
for name in ('P-H', 'P-U', 'T2(0)'):
    F, D = TEX[name]
    rho, c, s = fam_data(F, D)
    rows = []
    for (q, p) in pts:
        co = parts(H_of(q), C_of(p), F, D)
        rows.append(co)
    rows = np.array(rows)
    ref[name] = dict(rho=rho, c=c, fhat=s.tolist(), coefs=rows)
    log(f'{name}: own rho_M {rho:.6f}, c {c:.6f}, fhat {np.round(s, 6).tolist()}; max |odd coefficients| / |even| '
        f'{float(np.max(np.abs(rows[:, [1, 3]]))/np.max(np.abs(rows[:, [0, 2, 4]]))):.1e}')
for name in ('P-U', 'T2(0)'):
    r0 = ref['P-H']['coefs']
    r = ref[name]['coefs']
    ratH = r[:, 0]/r0[:, 0]
    ratP = r[:, 2]/r0[:, 2]
    dH = float(np.max(np.abs(ratH - ref[name]['rho'])))
    dP = float(np.max(np.abs(ratP - ref[name]['c'])))
    OUT['checks'][f'{name}_ratios'] = dict(rho_M=ref[name]['rho'], c=ref[name]['c'], H4_ratio=ratH.tolist(),
                                          phi2H2_ratio=ratP.tolist(), dev_rho=dH, dev_c=dP)
    log(f'{name}: H^4 part / one-family = {np.round(ratH, 12).tolist()} (rho_M {ref[name]["rho"]:.12f}; max dev {dH:.1e}); '
        f'phi^2 H^2 part / one-family = {np.round(ratP, 12).tolist()} (c {ref[name]["c"]:.12f}; max dev {dP:.1e})')

# (iii) the stored tensors
fam_e3f = {'P-U': (1/3, 1/3), 'T2(0)': (0.943791, 0.511095)}       # NOTE.md table (printed digits)
for name, sub in (('P-U', 'P-U'), ('T2(0)', 'T2_0')):
    F, D = TEX[name]
    rho, c, _ = fam_data(F, D)
    d = SCR/sub
    S = np.load(d/'spec_H.npy')
    devS = 0.0
    for (q, _) in pts:
        qq = np.kron(q, q)
        mine = parts(H_of(q), np.zeros((2, 2)), F, D)[0]
        st = float(qq @ (S @ qq))/24
        devS = max(devS, abs(st - mine)/abs(mine))
    del S
    P = np.load(d/'portal.npy').reshape(64, 5184)
    devK = {}
    devE = 0.0
    for (q, _) in pts:
        H = H_of(q)
        qq = np.kron(q, q)
        Kst = (P @ qq).reshape(8, 8)/2
        Km = Kphi_mine(H, F, D)
        Kmc = Kphi_mine(np.conj(H), F, D)                 # the Majorana block with conj(H_A)
        Sg = np.diag([1, -1]*4).astype(float)              # the Dirac block with conj(Cb_A)
        for tag, X in (('H,Cb', Km), ('H,conjCb', Sg @ Km @ Sg), ('conjH,Cb', Kmc), ('conjH,conjCb', Sg @ Kmc @ Sg)):
            devK[tag] = max(devK.get(tag, 0.0), float(np.max(np.abs(Kst - X))/np.max(np.abs(Kst))))
        ev = np.sort(np.linalg.eigvalsh(Kst))
        devE = max(devE, float(np.max(np.abs(ev - c*Bc_eigs(H)))/np.max(np.abs(ev))))
    del P
    best = min(devK, key=devK.get)
    OUT['checks'][f'{name}_stored'] = dict(spec_H_vs_mine=devS, portal_full_matrix=devK, portal_convention=best,
                                          portal_eigs_vs_c_Bc=devE, rho_c_vs_NOTE=[rho - fam_e3f[name][0],
                                                                                  c - fam_e3f[name][1]])
    log(f'{name}: stored spec_H vs my H^4 part (4 random q): max rel {devS:.1e}; stored portal K_phi vs my d2V4/dphi2: '
        + ', '.join(f'{k} {v:.1e}' for k, v in devK.items()) + f' (convention matched: {best}); eig(K_phi) vs '
        f'c x eig(B_c)/(2b) x 4: {devE:.1e}; own (rho, c) - NOTE: ({rho - fam_e3f[name][0]:+.1e}, {c - fam_e3f[name][1]:+.1e})')

ok = (max(OUT['checks']['basis_orthonormal'].values()) < 1e-14
      and all(OUT['checks'][f'{n}_ratios']['dev_rho'] < 1e-12 and OUT['checks'][f'{n}_ratios']['dev_c'] < 1e-12
              for n in ('P-U', 'T2(0)'))
      and all(OUT['checks'][f'{n}_stored']['spec_H_vs_mine'] < 1e-12
              and min(OUT['checks'][f'{n}_stored']['portal_full_matrix'].values()) < 1e-12
              and OUT['checks'][f'{n}_stored']['portal_eigs_vs_c_Bc'] < 1e-12 for n in ('P-U', 'T2(0)')))
OUT['PASS'] = bool(ok)
log(f'r1 overall: {"PASS" if ok else "FAIL"}')
(HERE/f'r1_quartic_blocks_run{RUN}.json').write_text(json.dumps(OUT, indent=1, default=lambda o: o.tolist()
                                                                  if hasattr(o, 'tolist') else str(o)), encoding='utf-8')
