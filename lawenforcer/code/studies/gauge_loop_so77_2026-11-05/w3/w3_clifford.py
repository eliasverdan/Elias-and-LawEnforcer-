"""W3 C4 (decisive) and C2(iv): linear couplings of the so(7,7) generators to the Majorana-Weyl fermions in the healthy
fermion form (protocol working/W3_PROTOCOL.txt, frozen 17d2daec...4ae6).

The fermion kinetic term is psi^T K^a e_a^mu D_mu psi with K^a = C_- J Gamma^a Gamma_(4), restricted to the real Weyl
space S+ (64). A term psi^T N psi with Grassmann psi keeps only the antisymmetric part of N; the derivative term
psi^T K^a d psi needs K^a symmetric. The linear coupling of a generator Sigma_AB = (1/2) Gamma_A Gamma_B is
psi^T K^a Sigma psi: present iff K^a Sigma (on S+) has a non-zero antisymmetric part.
Clifford algebra as in w2/w2_kinematics.py: real Cl(7,7) = M_128(R); plane e0 (+), e1..e3 (-); V+ v1..v6 (+);
V- s1..s4 (-)."""
import sys, json
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
s1 = np.array([[0., 1.], [1., 0.]]); ep = np.array([[0., 1.], [-1., 0.]]); s3 = np.diag([1., -1.]); I2 = np.eye(2)
def kron(ms):
    r = np.array([[1.]])
    for m in ms: r = np.kron(r, m)
    return r
pos, neg = [], []
for k in range(7):
    pos.append(kron([s3] * k + [s1] + [I2] * (6 - k)))
    neg.append(kron([s3] * k + [ep] + [I2] * (6 - k)))
G = [pos[0], neg[0], neg[1], neg[2]] + pos[1:7] + neg[3:7]
eta = np.array([1, -1, -1, -1] + [1] * 6 + [-1] * 4, float)
for a in range(14):
    for b in range(14):
        assert np.allclose(G[a] @ G[b] + G[b] @ G[a], 2 * eta[a] * (a == b) * np.eye(128))
Gstar = np.eye(128)
for g in G: Gstar = Gstar @ g
w, U = np.linalg.eig(Gstar)
Sp = np.real(U[:, np.abs(w - 1) < 1e-8]); Sp, _ = np.linalg.qr(Sp)
assert Sp.shape[1] == 64
def R(M): return Sp.T @ M @ Sp
J = G[0] @ G[1] @ G[2] @ G[3]
G4 = G[10] @ G[11] @ G[12] @ G[13]
Cm = G[1] @ G[2] @ G[3] @ G[10] @ G[11] @ G[12] @ G[13]
Ka = [R(Cm @ J @ (eta[a] * G[a]) @ G4) for a in range(4)]                  # K^a with Gamma^a = eta^aa Gamma_a
out = {'Ka_symmetric': [bool(np.allclose(K, K.T, atol=1e-10)) for K in Ka]}
ev = np.linalg.eigvalsh(0.5 * (Ka[0] + Ka[0].T))
out['K0_signature'] = [int((ev > 1e-9).sum()), int((ev < -1e-9).sum())]
print('K^a symmetric on S+ (a = 0..3):', out['Ka_symmetric'], '; K^0 signature (+, -):', out['K0_signature'])
plane, Vp, Vm = range(0, 4), range(4, 10), range(10, 14)
def block(A, B):
    sA = 'P' if A in plane else ('+' if A in Vp else '-')
    sB = 'P' if B in plane else ('+' if B in Vp else '-')
    key = ''.join(sorted(sA + sB))
    return {'PP': 'Lorentz', '++': 'so(6)', '--': 'so(4)', '+-': 'boost', '+P': 'mixed P-V+', '-P': 'mixed P-V-'}[key]
res = {}
for A in range(14):
    for B in range(A + 1, 14):
        Sig = R(0.5 * G[A] @ G[B])
        assert np.allclose(Sp @ Sig, 0.5 * G[A] @ G[B] @ Sp)                 # even element preserves S+
        for a in range(4):
            N = Ka[a] @ Sig
            anti = np.linalg.norm(0.5 * (N - N.T)); sym = np.linalg.norm(0.5 * (N + N.T))
            nm = block(A, B)
            d = res.setdefault(nm, {'n': 0, 'coupled': 0, 'max_anti': 0.0, 'max_sym': 0.0, 'min_anti_if_coupled': np.inf})
            d['n'] += 1
            d['max_anti'] = max(d['max_anti'], anti); d['max_sym'] = max(d['max_sym'], sym)
            if anti > 1e-9:
                d['coupled'] += 1; d['min_anti_if_coupled'] = min(d['min_anti_if_coupled'], anti)
print('\nLinear couplings psi^T K^a Sigma psi, per block of generators (cases = generators x 4 values of a):')
for nm in ('so(6)', 'so(4)', 'boost', 'Lorentz', 'mixed P-V+', 'mixed P-V-'):
    d = res[nm]
    print(f'  {nm:11s}: {d["n"]:3d} cases; antisymmetric part non-zero in {d["coupled"]:3d}; max |anti| {d["max_anti"]:.3e}; '
          f'max |sym| {d["max_sym"]:.3e}')
out['blocks'] = {k: {kk: (None if vv == np.inf else vv) for kk, vv in v.items()} for k, v in res.items()}
# Which components of the boost coupling survive when a generator is combined with the derivative term? None needed:
# the boost coupling is psi^T K^a Sigma_b psi A^b_a, a non-derivative Grassmann bilinear.
dec = res['boost']['coupled'] == 0 and res['so(6)']['coupled'] == res['so(6)']['n'] and res['so(4)']['coupled'] == res['so(4)']['n']
print('\nC4 verdict (protocol words):', 'DECOUPLED' if res['boost']['coupled'] == 0 else 'COUPLED',
      '; compact generators all couple:', res['so(6)']['coupled'] == res['so(6)']['n'] and res['so(4)']['coupled'] == res['so(4)']['n'])
# Control: without Gamma_(4) the kinetic matrix is not symmetric, and the compact/boost pattern is the one of the
# invariant (indefinite) form: report it.
Kb = [R(Cm @ J @ (eta[a] * G[a])) for a in range(4)]
out['without_G4_symmetric'] = [bool(np.allclose(K, K.T, atol=1e-10)) for K in Kb]
print('Control, K^a without Gamma_(4) (C_- J Gamma^a): symmetric on S+:', out['without_G4_symmetric'])
json.dump(out, open('w3_clifford_output.json', 'w'), indent=1, default=float)
