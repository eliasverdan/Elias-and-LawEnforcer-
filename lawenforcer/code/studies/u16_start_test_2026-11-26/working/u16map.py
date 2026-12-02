"""U16 test: map engine fields (content RLPSXY) -> S in Sym^2(16) (fermion basis psi = (psi_L (4,2,1), psi_c (4bar,1,2)),
index 2*colour + su2), read off the engine's Yukawa structures M = S^* (fg_model M_f, M_y, M_s):
  S_LL = H_L + kron(Y, eps)/sqrt2,  S_RR = conj(H_R + kron(X, eps)/sqrt2),
  S_LR = kron(I4, P)/sqrt8 + sig * Sigma.transpose(0,2,1,3).reshape(8,8)/sqrt2,  S_RL = S_LR^T.
Checks (python u16map.py): isometry, PS equivariance, U(16) invariance, D5, boundedness."""
import sys, pathlib
sys.dont_write_bytecode = True
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fg_fields as ff
EPS = np.array([[0.0, 1.0], [-1.0, 0.0]])
I4 = np.eye(4)

def S_of(C, phi, sig=1.0):
    HL = C.tensor(phi, 'L').reshape(8, 8); HR = C.tensor(phi, 'R').reshape(8, 8)
    S = np.zeros((16, 16), complex)
    S[:8, :8] = HL + np.kron(C.tensor(phi, 'Y'), EPS) / np.sqrt(2)
    S[8:, 8:] = (HR + np.kron(C.tensor(phi, 'X'), EPS) / np.sqrt(2)).conj()
    LR = np.kron(I4, C.tensor(phi, 'P')) / np.sqrt(8) + sig * C.tensor(phi, 'S').transpose(0, 2, 1, 3).reshape(8, 8) / np.sqrt(2)
    S[:8, 8:] = LR; S[8:, :8] = LR.T
    return S

_J = {}
def jac(C, sig=1.0):
    key = (id(C), sig)
    if key not in _J:
        cols = []
        for a in range(C.n):
            e = np.zeros(C.n); e[a] = 1.0; S = S_of(C, e, sig); cols.append(np.concatenate([S.real.ravel(), S.imag.ravel()]))
        _J[key] = np.array(cols).T
    return _J[key]

def phi_of(C, S, sig=1.0):
    J = jac(C, sig)
    x, *_ = np.linalg.lstsq(J, np.concatenate([S.real.ravel(), S.imag.ravel()]), rcond=None)
    return x

def I1(S):
    return float(np.real(np.trace(S @ S.conj().T)))**2

def I2(S):
    H = S @ S.conj().T
    return float(np.real(np.trace(H @ H)))

def rank_one(C, e, sig=1.0):
    e = np.asarray(e, complex); e = e / np.linalg.norm(e)
    S = np.outer(e, e)
    p = phi_of(C, S, sig)
    return p / np.linalg.norm(p)

# fermion index helpers
def iL(col, a): return 2 * col + a
def iC(col, a): return 8 + 2 * col + a

def checks():
    C = ff.Content(list('RLPSXY'))
    rng = np.random.default_rng(3)
    out = {}
    # isometry
    w = 0.0
    for _ in range(5):
        p = rng.normal(size=C.n); S = S_of(C, p)
        w = max(w, abs(np.real(np.trace(S @ S.conj().T)) - 0.5 * p @ p) / (0.5 * p @ p))
        w = max(w, np.abs(S - S.T).max())
    out['isometry_and_symmetry'] = w
    J = jac(C); out['map_rank'] = int(np.linalg.matrix_rank(J)); out['n_real'] = C.n
    # PS equivariance: dS = i (G S + S G^T) for a 16x16 Hermitian generator G built from the fermion rep
    I2_ = np.eye(2)
    gens = []
    for T in ff.SU4:
        G = np.zeros((16, 16), complex); G[:8, :8] = np.kron(T, I2_); G[8:, 8:] = -np.kron(T.conj(), I2_); gens.append(G)
    for T in ff.SU2:
        G = np.zeros((16, 16), complex); G[:8, :8] = np.kron(I4, T); gens.append(G)
    for T in ff.SU2:
        G = np.zeros((16, 16), complex); G[8:, 8:] = -np.kron(I4, T.conj()); gens.append(G)
    best = {}
    for cand in ('G', '-G', 'Gc', '-Gc'):
        worst = 0.0
        for A in range(21):
            G = gens[A]; Gx = {'G': G, '-G': -G, 'Gc': G.conj(), '-Gc': -G.conj()}[cand]
            p = rng.normal(size=C.n); S = S_of(C, p); dS = S_of(C, C.t[A] @ p)
            pred = 1j * (Gx @ S + S @ Gx.T)
            worst = max(worst, np.abs(dS - pred).max() / np.abs(dS).max())
        best[cand] = worst
    out['equivariance_residual_by_candidate'] = best
    # U(16) invariance of I1, I2 as functions of phi
    from scipy.stats import unitary_group
    w = 0.0; winv = 0.0
    for k in range(5):
        p = rng.normal(size=C.n); S = S_of(C, p)
        U = unitary_group.rvs(16, random_state=k + 10)
        S2 = U @ S @ U.T; p2 = phi_of(C, S2)
        winv = max(winv, np.abs(S_of(C, p2) - S2).max())
        w = max(w, abs(I1(S_of(C, p2)) - I1(S)) / I1(S), abs(I2(S_of(C, p2)) - I2(S)) / I2(S))
        # and the norm start equals I1
        w = max(w, abs(I1(S) - (0.5 * p @ p)**2) / I1(S))
    out['U16_invariance_and_I1_eq_norm2sq'] = w; out['inverse_map_residual'] = winv
    # D5
    from w1_rg import special_starts
    class _o: pass
    o = _o(); o.C = C; sp = special_starts(o)
    nD5 = rank_one(C, np.eye(16)[iC(3, 0)]); nD5L = rank_one(C, np.eye(16)[iL(3, 0)])
    out['D5_R_from_nuc_nuc'] = float(min(np.linalg.norm(nD5 - sp['D5_R']), np.linalg.norm(nD5 + sp['D5_R'])))
    out['D5_L_from_nuL_nuL'] = float(min(np.linalg.norm(nD5L - sp['D5_L']), np.linalg.norm(nD5L + sp['D5_L'])))
    # Phi_diag is S unitary?  S for Phi = I2 (unit vector)
    S = S_of(C, sp['Phi_diag']); H = S @ S.conj().T
    out['Phi_diag_SSdag_eigs'] = sorted(set(np.round(np.linalg.eigvalsh(H), 10)))
    # boundedness: ratio I2/I1 range over random S and extremes
    rat = []
    for _ in range(2000):
        Z = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16)); Z = Z + Z.T
        rat.append(I2(Z) / I1(Z))
    from scipy.optimize import minimize
    def f(x, sgn):
        Z = (x[:256] + 1j * x[256:]).reshape(16, 16); Z = Z + Z.T; return sgn * I2(Z) / I1(Z)
    mn = min(minimize(f, rng.normal(size=512), args=(1,), method='L-BFGS-B').fun for _ in range(3))
    mx = -min(minimize(f, rng.normal(size=512), args=(-1,), method='L-BFGS-B').fun for _ in range(3))
    out['I2_over_I1_random_range'] = (min(rat), max(rat)); out['I2_over_I1_min_max_numerical'] = (mn, mx)
    return out

if __name__ == '__main__':
    import json
    r = checks()
    for k, v in r.items():
        print(k, v)
    json.dump(r, open(HERE / 'u16map_checks.json', 'w'), indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
