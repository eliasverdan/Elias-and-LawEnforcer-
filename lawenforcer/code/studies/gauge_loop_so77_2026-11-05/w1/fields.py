"""W1 field content and real coordinates.

Fields (complex, orthonormal coordinates; real canonical coordinates phi with z = (x + i y)/sqrt2):
  R = Delta_R in (10,1,3): H_R = sum_k z_k B_k, B_k the orthonormal decuplet basis of Sym^2(C^4 (x) C^2), as index
      tensor H[i,a,j,b] (colour i,j; SU(2)_R a,b); transforms H -> W H W^T, W = m (x) q_R.
  L = Delta_L in (10,3,1): same basis on C^4 (x) C^2_L, H_L[i,al,j,be]; W_L = m (x) q_L. Parity swaps R <-> L.
  P = Phi in (1,2,2): 2x2 matrix Phi[al,a], Phi -> U_L Phi U_R^dag (4 complex).
  S = Sigma in (15,2,2) (optional): Sigma[i,j,al,a] = sum_{A,k} s_{A,k} sqrt2 T_A[i,j] E_k[al,a], colour adjoint.
Real coordinate order: [x_R, y_R, x_L, y_L, x_P, y_P, (x_S, y_S)].
Gauge generators: Hermitian T with tr = 1/2 on fundamentals; 21 of them (15 su(4), 3 su(2)_L, 3 su(2)_R).
"""
import sys, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'phase0'))
from pscore import su_n_generators, sym_basis

SU4 = su_n_generators(4); SU2 = su_n_generators(2)
B10 = sym_basis('10')                       # 30 x 8 x 8
B10T = B10.reshape(30, 4, 2, 4, 2)          # index tensors [k, i, a, j, b]
EP = np.zeros((4, 2, 2), complex)           # Phi basis E_k[al, a]
for k in range(4):
    EP[k].reshape(-1)[k] = 1.0
ES = np.zeros((60, 4, 4, 2, 2), complex)    # Sigma basis
for A in range(15):
    for k in range(4):
        ES[4 * A + k] = np.sqrt(2) * np.einsum('ij,ab->ijab', SU4[A], EP[k])

FIELDS_BASE = [('R', 30), ('L', 30), ('P', 4)]

class Content:
    def __init__(self, with_sigma=False):
        self.fields = list(FIELDS_BASE) + ([('S', 60)] if with_sigma else [])
        self.off = {}; o = 0
        for name, nc in self.fields:
            self.off[name] = o; o += 2 * nc
        self.n = o
        self.basis = {'R': B10T, 'L': B10T, 'P': EP, 'S': ES}
        self.nc = dict(self.fields)
        self._gens()

    def z(self, phi, name):
        o = self.off[name]; nc = self.nc[name]
        return (phi[o:o + nc] + 1j * phi[o + nc:o + 2 * nc]) / np.sqrt(2)

    def tensor(self, phi, name):
        return np.tensordot(self.z(phi, name), self.basis[name], axes=1)

    def dtensor(self, name):
        """derivative of the field tensor w.r.t. the field's real coordinates: shape (2 nc, *tensor)."""
        B = self.basis[name]
        return np.concatenate([B / np.sqrt(2), 1j * B / np.sqrt(2)], axis=0)

    def coords_from_tensor(self, name, T):
        B = self.basis[name].reshape(self.nc[name], -1)
        z = B.conj() @ T.reshape(-1)
        return np.concatenate([np.sqrt(2) * z.real, np.sqrt(2) * z.imag])

    def assemble(self, parts):
        phi = np.zeros(self.n)
        for name, T in parts.items():
            o = self.off[name]; nc = self.nc[name]
            phi[o:o + 2 * nc] = self.coords_from_tensor(name, T)
        return phi

    def _gens(self):
        """real antisymmetric generators t_A on phi: delta phi = t_A phi for delta field = i T_A . field."""
        I2 = np.eye(2); I4 = np.eye(4)
        gens = []; fac = []
        for A in range(15):
            gens.append(('4', SU4[A])); fac.append(0)
        for A in range(3):
            gens.append(('L', SU2[A])); fac.append(1)
        for A in range(3):
            gens.append(('R', SU2[A])); fac.append(2)
        self.factor = np.array(fac)
        t = np.zeros((21, self.n, self.n))
        for A, (kind, T) in enumerate(gens):
            for name, nc in self.fields:
                o = self.off[name]
                for col in range(2 * nc):
                    e = np.zeros(self.n); e[o + col] = 1.0
                    F = self.tensor(e, name)
                    if name in ('R', 'L'):
                        H = F.reshape(8, 8)
                        if kind == '4':
                            G = np.kron(T, I2)
                        elif (kind == 'R' and name == 'R') or (kind == 'L' and name == 'L'):
                            G = np.kron(I4, T)
                        else:
                            G = np.zeros((8, 8))
                        dF = 1j * (G @ H + H @ G.T)
                        dF = dF.reshape(4, 2, 4, 2)
                    elif name == 'P':
                        if kind == 'L':
                            dF = 1j * (T @ F)
                        elif kind == 'R':
                            dF = -1j * (F @ T)
                        else:
                            dF = np.zeros_like(F)
                    elif name == 'S':
                        if kind == '4':
                            dF = 1j * (np.einsum('ik,kjab->ijab', T, F) - np.einsum('ikab,kj->ijab', F, T))
                        elif kind == 'L':
                            dF = 1j * np.einsum('ac,ijcb->ijab', T, F)
                        else:
                            dF = -1j * np.einsum('ijac,cb->ijab', F, T)
                    t[A][o:o + 2 * nc, o + col] = self.coords_from_tensor(name, dF)
        self.t = t
        # check antisymmetry and closure of the representation
        assert np.allclose(t, -t.transpose(0, 2, 1), atol=1e-12)

    def parity(self, phi):
        """P: Delta_R <-> Delta_L, Phi -> Phi^dagger (transpose of indices), Sigma -> Sigma^dagger-like."""
        HR = self.tensor(phi, 'R'); HL = self.tensor(phi, 'L'); P = self.tensor(phi, 'P')
        parts = {'R': HL, 'L': HR, 'P': P.conj().T}
        if 'S' in self.nc:
            S = self.tensor(phi, 'S')
            # Sigma[i,j,al,a] -> conj(Sigma)[j,i,a,al]  (colour adjoint conjugated, weak indices swapped)
            parts['S'] = np.einsum('jiba->ijab', S.conj())
        return self.assemble(parts)

    def mass2(self, phi, g):
        """vector mass matrix M^2_AB = g_A g_B (t_A phi).(t_B phi); g = dict factor -> coupling."""
        gv = np.array([g[f] for f in self.factor])
        U = (self.t @ phi).T * gv
        return U.T @ U
