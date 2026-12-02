"""i6_fierz.py -- proton-decay audit (29 Oct 2026), link 4: the Fierz factor behind the lattice-basis coefficients.

Checks, in an explicit Grassmann algebra (8 generators: the components of chi^dagger, eta^dagger, psi, xi), that
    (chi+ sigmabar^mu psi)(eta+ sigmabar_mu xi) = 2 (chi+ eta+)(psi xi)
with the conventions of Dreiner, Haber, Martin (Phys. Rept. 494 (2010) 1): metric (+,-,-,-), sigmabar^mu = (1, -sigma),
eps^{12} = -eps^{21} = 1, eps_{12} = -1, psi^a = eps^{ab} psi_b, (psi xi) = psi^a xi_a, (chi+ eta+) = chi+_adot eta+^adot,
eta+^adot = eps^{adot bdot} eta+_bdot.
Then counts the SU(2) contraction: eps_{ab} Q_a Q_b summed with eps_{ijk} over colour gives 2 eps_{ijk} (u_j d_k) at
V = 1 (two terms of equal sign), so k1^2 (u^c+ sigmabar Q)(e^c+ sigmabar Q) eps eps = 4 k1^2 eps_{ijk}(u^c_i+ e^c+)(u_j d_k)
= (g^2/M_X^2) x 2 x [lattice operator]  ->  C(e^c) = (g^2/M_X^2)(1 + |V_ud|^2).
"""
import itertools
import sys

import numpy as np

sys.stdout.reconfigure(newline="\n")


class G:
    """element of a Grassmann algebra: dict {sorted tuple of generator ids: complex coefficient}."""

    def __init__(self, d=None):
        self.d = {k: v for k, v in (d or {}).items() if abs(v) > 1e-14}

    @staticmethod
    def gen(i):
        return G({(i,): 1.0})

    def __add__(self, o):
        out = dict(self.d)
        for k, v in o.d.items():
            out[k] = out.get(k, 0) + v
        return G(out)

    def scale(self, c):
        return G({k: c * v for k, v in self.d.items()})

    def __mul__(self, o):
        out = {}
        for k1, v1 in self.d.items():
            for k2, v2 in o.d.items():
                if set(k1) & set(k2):
                    continue
                seq = list(k1 + k2)
                sign = 1
                for i in range(len(seq)):             # bubble sort, counting transpositions
                    for j in range(len(seq) - 1 - i):
                        if seq[j] > seq[j + 1]:
                            seq[j], seq[j + 1] = seq[j + 1], seq[j]
                            sign = -sign
                key = tuple(seq)
                out[key] = out.get(key, 0) + sign * v1 * v2
        return G(out)

    def close(self, o):
        keys = set(self.d) | set(o.d)
        return all(abs(self.d.get(k, 0) - o.d.get(k, 0)) < 1e-12 for k in keys)


# generators: chi+_adot (0,1), eta+_bdot (2,3), psi_a (4,5), xi_b (6,7)
chid = [G.gen(0), G.gen(1)]
etad = [G.gen(2), G.gen(3)]
psi = [G.gen(4), G.gen(5)]
xi = [G.gen(6), G.gen(7)]
s0 = np.eye(2)
sx = np.array([[0, 1], [1, 0]])
sy = np.array([[0, -1j], [1j, 0]])
sz = np.array([[1, 0], [0, -1]])
sbar = [s0, -sx, -sy, -sz]                 # sigmabar^mu, index structure [adot, a]
metric = [1, -1, -1, -1]
eps_up = np.array([[0, 1], [-1, 0]])        # eps^{12} = 1


def bil(left, mat, right):
    out = G()
    for a in range(2):
        for b in range(2):
            if mat[a, b] != 0:
                out = out + (left[a] * right[b]).scale(mat[a, b])
    return out


lhs = G()
for mu in range(4):
    lhs = lhs + (bil(chid, sbar[mu], psi) * bil(etad, sbar[mu], xi)).scale(metric[mu])
# (chi+ eta+) = chi+_adot eps^{adot bdot} eta+_bdot ; (psi xi) = psi^a xi_a = eps^{ab} psi_b xi_a
chid_etad = bil(chid, eps_up, etad)
psi_xi = G()
for a in range(2):
    for b in range(2):
        if eps_up[a, b] != 0:
            psi_xi = psi_xi + (psi[b] * xi[a]).scale(eps_up[a, b])
for c in (2.0, -2.0, 1.0, -1.0):
    print(f"  (chi+ sigmabar^mu psi)(eta+ sigmabar_mu xi) == {c:+.0f} (chi+ eta+)(psi xi) ? {lhs.close((chid_etad * psi_xi).scale(c))}")
xi_psi = G()
for a in range(2):
    for b in range(2):
        if eps_up[a, b] != 0:
            xi_psi = xi_psi + (xi[b] * psi[a]).scale(eps_up[a, b])
print("  symmetry of the scalar product used in the SU(2) contraction: (psi xi) == (xi psi) ?", psi_xi.close(xi_psi))
