"""rc7_vertex.py -- exact group factors of the vertex term in the (psi_L, psi_R^c) sector (suggestion, not a test).

For a structure k with unit Clebsch Gamma_k on the off-diagonal pair (psi_L, psi_R^c) and flavour matrix F_k,
V between structures (k, l) with flavour matrices F, G is 4 nu_kl Tr((F^+ G)^2)-type; with F = G (one structure),
V_kk / Tr(Yh2_k Yh2_k) = 16 nu_kk (d_L = d_R = 8). The LP uses the worst case |V| <= 2 Tr(...), i.e. it allows
16 nu = -2. If the exact ratio is far from -2, a sharper relaxation may bound the Sigma weight.
Run:  python -u rc7_vertex.py > rc7_vertex_out.txt
"""
import numpy as np

import rc_lib as L

rng = np.random.default_rng(5)
for scal in (['Phi'], ['Sr'], ['Sc']):
    M = L.Model({('4', 2, 1): 1, ('4b', 1, 2): 1}, scal, rng)
    S = M.structures()
    for st in S:
        G = st['C']                       # (nreal, 8, 8) on (psi_L, psi_R^c)
        nu = sum(np.trace(G[a].conj().T @ G[b] @ G[a].conj().T @ G[b]) for a in range(G.shape[0])
                 for b in range(G.shape[0]))
        print(f"{scal[0]:4s} {st['kind']:4s}: nu = {nu.real:+.6f}{nu.imag:+.1e}i ;  single-structure V/Tr(Y2 Y2) = "
              f"16 nu = {16 * nu.real:+.4f}  (LP worst case -2)")
    if len(S) == 2:
        # one complex field with holo and anti structures, F_h = F_a = F: full V / Tr(Y2 Y2) for random F
        worst = []
        M3 = L.Model({('4', 2, 1): 2, ('4b', 1, 2): 2}, scal, np.random.default_rng(5))
        S3 = M3.structures()
        for t in range(40):
            F = [(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))) for _ in S3]
            Y = M3.assemble(S3, F)
            Yd = np.conj(np.transpose(Y, (0, 2, 1)))
            Y2 = np.einsum('aij,ajk->ik', Yd, Y)
            V = 0.0
            for a in range(Y.shape[0]):
                K = np.matmul(Yd[a][None, :, :], Y)
                V += np.sum(K * np.transpose(K, (0, 2, 1)))
            worst.append((2 * V / np.trace(Y2 @ Y2)).real)
        print(f"   {scal[0]} holo + anti, random F: V/Tr(Y2^2) in [{min(worst):+.4f}, {max(worst):+.4f}] over 40 draws (two families)")

# cross factors between Phi's structures (h, a) and real Sigma, and Phi-Phi: nu_{k k'} with one tau structure
print('\ncross group factors nu_{kk\'}^{tau} = sum_{a in sigma, b in tau} Tr(G_k^a+ D^b G_k\'^a+ D^b), D = tau structure')
M = L.Model({('4', 2, 1): 1, ('4b', 1, 2): 1}, ['Phi', 'Sr'], np.random.default_rng(8))
S = M.structures()
lab = [(M.scal[s['mi']].name, s['kind']) for s in S]
G = {lab[i]: S[i]['C'] for i in range(len(S))}
for tau in (('Sr', 'real'), ('Phi', 'holo'), ('Phi', 'anti')):
    D = G[tau]
    for k in (('Phi', 'holo'), ('Phi', 'anti')):
        for kp in (('Phi', 'holo'), ('Phi', 'anti')):
            nu = sum(np.trace(G[k][a].conj().T @ D[b] @ G[kp][a].conj().T @ D[b]) for a in range(G[k].shape[0])
                     for b in range(D.shape[0]))
            print(f'  sigma Phi ({k[1]}, {kp[1]})  tau {tau}: |nu| = {abs(nu):.6f}')
