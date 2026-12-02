"""Test of betacore on the Standard Model Higgs sector with the top Yukawa.
Expected (V = lambda (H^dag H)^2, t = ln mu):
  16pi^2 beta_lambda = 24 lambda^2 - 6 yt^4 + 3/8 (2 g^4 + (g^2 + g'^2)^2) + lambda (12 yt^2 - 9 g^2 - 3 g'^2)
  16pi^2 beta_yt     = yt (9/2 yt^2 - 8 g3^2 - 9/4 g^2 - 17/12 g'^2)
"""
import sys
import numpy as np
from betacore import Model, yukawa_beta_matrices
sys.stdout.reconfigure(encoding='utf-8')

s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1])
SU2 = [s1 / 2, s2 / 2, s3 / 2]
lam = [np.zeros((3, 3), complex) for _ in range(8)]
lam[0][0, 1] = lam[0][1, 0] = 1; lam[1][0, 1] = -1j; lam[1][1, 0] = 1j; lam[2][0, 0] = 1; lam[2][1, 1] = -1
lam[3][0, 2] = lam[3][2, 0] = 1; lam[4][0, 2] = -1j; lam[4][2, 0] = 1j; lam[5][1, 2] = lam[5][2, 1] = 1
lam[6][1, 2] = -1j; lam[6][2, 1] = 1j; lam[7] = np.diag([1, 1, -2]) / np.sqrt(3)
SU3 = [l / 2 for l in lam]

def H_of(phi):
    return np.array([phi[0] + 1j * phi[1], phi[2] + 1j * phi[3]]) / np.sqrt(2)

def coords(h):
    return np.sqrt(2) * np.array([h[0].real, h[0].imag, h[1].real, h[1].imag])

# real generators on H: delta H = i T H
gens = []; gf = []
for T in SU2:
    t = np.zeros((4, 4))
    for col in range(4):
        e = np.zeros(4); e[col] = 1; t[:, col] = coords(1j * T @ H_of(e))
    gens.append(t); gf.append('2')
t = np.zeros((4, 4))
for col in range(4):
    e = np.zeros(4); e[col] = 1; t[:, col] = coords(1j * 0.5 * H_of(e))
gens.append(t); gf.append('Y')
gens = np.array(gens)

class SMBasis:
    K = 1; groups = ['H']; deg = np.array([[4]])
    def val(self, phi): return np.array([(phi @ phi)**2 / 4])
    def grad(self, phi): return np.array([(phi @ phi) * phi])
    def hess(self, phi): return np.array([2 * np.outer(phi, phi) + (phi @ phi) * np.eye(4)])

# fermions: Q(c,a) -> index 2c + a (6), t^c(c) -> 6 + c ; term -yt eps_ab Q^a H^b t^c
eps = np.array([[0, 1], [-1, 0]])
def M_yt(phi):
    H = H_of(phi); M = np.zeros((9, 9), complex)
    for c in range(3):
        for a in range(2):
            M[2 * c + a, 6 + c] = sum(eps[a, b] * H[b] for b in range(2))
            M[6 + c, 2 * c + a] = M[2 * c + a, 6 + c]
    return M

model = Model(SMBasis(), gens, gf, {'H': slice(0, 4)}, {'yt': M_yt}, [], ['2', 'Y']).fit(npts=12)
rng = np.random.default_rng(3)
worst = 0
for trial in range(5):
    lam_, g, gp, yt, g3 = rng.uniform(0.1, 1.2, size=5)
    b = model.beta_c(np.array([lam_]), {'2': g, 'Y': gp}, {('yt',) * 4: yt**4}, {'yt': yt**2})[0]
    expect = 24 * lam_**2 - 6 * yt**4 + 3 / 8 * (2 * g**4 + (g**2 + gp**2)**2) + lam_ * (12 * yt**2 - 9 * g**2 - 3 * gp**2)
    worst = max(worst, abs(b - expect))
    # Yukawa beta: fermion C2 (one family, 9 Weyl)
    C2F = np.zeros((9, 9), complex)
    def Fgen(kind, T):
        G = np.zeros((9, 9), complex)
        for c in range(3):
            for c2 in range(3):
                for a in range(2):
                    for a2 in range(2):
                        if kind == '3':
                            G[2 * c + a, 2 * c2 + a2] = T[c, c2] * (a == a2)
                        elif kind == '2':
                            G[2 * c + a, 2 * c2 + a2] = T[a, a2] * (c == c2)
                if kind == '3':
                    G[6 + c, 6 + c2] = -T[c, c2].conjugate()
        if kind == 'Y':
            for c in range(3):
                for a in range(2):
                    G[2 * c + a, 2 * c + a] = 1 / 6
                G[6 + c, 6 + c] = -2 / 3
        return G
    for T in SU3:
        G = Fgen('3', T); C2F += g3**2 * G @ G
    for T in SU2:
        G = Fgen('2', T); C2F += g**2 * G @ G
    G = Fgen('Y', None); C2F += gp**2 * G @ G
    by, res = yukawa_beta_matrices({'yt': model.Ya['yt']}, [{'yt': yt}], C2F)
    eyt = yt * (4.5 * yt**2 - 8 * g3**2 - 9 / 4 * g**2 - 17 / 12 * gp**2)
    print(f'beta_lambda engine {b:+.10f} expected {expect:+.10f} | beta_yt engine {by[0]["yt"]:+.10f} expected {eyt:+.10f} (proj res {res:.1e})')
    worst = max(worst, abs(by[0]['yt'] - eyt))
print('SM test worst deviation:', worst)
