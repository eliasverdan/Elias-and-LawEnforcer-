"""Referee GL-N, item 1: normalisation of the Majorana mass against the vector masses, from scratch.

Own construction (nothing imported from W1 for part A):
  - C^8 = C^4 (x) C^2_R, index (i, a) -> 2 i + a; Hermitian generators with tr(T T) = 1/2 on the fundamentals.
  - Delta_R a canonically normalised complex field in the decuplet (10,3) of Sym^2(C^8): H = sum_k z_k B_k, B_k
    Frobenius-orthonormal, kinetic sum_k |dz_k|^2. Real canonical coordinates z = (x + i y)/sqrt2.
  - Vector masses: L_kin = sum |D z|^2, D z = dz - i g_A A^A (T_A z) with (T_A H) = G_A H + H G_A^T; so
    M^2_AB = 2 g_A g_B Re <T_A H, T_B H> (Frobenius) for the vev H.
  - Majorana term (W1's): L = -1/2 f psi^cT H psi^c + h.c. for Weyl psi^c; physical masses = singular values of f H.
Part B repeats the numbers with W1's Content (read-only import, no bytecode written) as a cross-check.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import pathlib
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
OUT = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def sun(n):
    gens = []
    for j in range(n):
        for k in range(j + 1, n):
            m = np.zeros((n, n), complex); m[j, k] = m[k, j] = 0.5; gens.append(m)
            m = np.zeros((n, n), complex); m[j, k] = -0.5j; m[k, j] = 0.5j; gens.append(m)
    for l in range(1, n):
        m = np.zeros((n, n), complex)
        m[np.arange(l), np.arange(l)] = 1.0
        m[l, l] = -l
        gens.append(m / np.sqrt(2.0 * l * (l + 1)))
    return np.array(gens)


G4, G2 = 0.568090, 0.540755          # g4 = g3(m_R), gL = gR = g2(m_R) (W1 matching, record values)
T4, T2 = sun(4), sun(2)
I2, I4 = np.eye(2), np.eye(4)
gens = [(np.kron(t, I2), G4, '4') for t in T4] + [(np.kron(I4, t), G2, 'R') for t in T2]

# ---------------- Part A: own construction ----------------
# D5 vev: the lepton-colour (i = 3), T3R = +1/2 (a = 0) component, H = z E_66, with the real field magnitude v:
# |z| = v / sqrt2. Work at v = 1.
idx = 2 * 3 + 0
E = np.zeros((8, 8), complex); E[idx, idx] = 1.0
# check that E lies in the decuplet: symmetric and symmetric under the colour swap
Tsw = E.reshape(4, 2, 4, 2).transpose(2, 1, 0, 3).reshape(8, 8)
assert np.allclose(E, E.T) and np.allclose(E, Tsw)
v = 1.0
z = v / np.sqrt(2)
H = z * E
D = np.array([g * (Gm @ H + H @ Gm.T) for Gm, g, _ in gens])           # g_A T_A H
M2 = 2.0 * np.real(np.einsum('aij,bij->ab', D.conj(), D))               # 18 x 18 (su4 + su2_R); su2_L is massless
ev = np.sort(np.clip(np.linalg.eigvalsh(M2), 0, None))
m = np.sqrt(ev)
say('A. own construction at v = 1 (|z| = 1/sqrt2):')
say('   vector masses (su4 + su2_R; su2_L massless): %s' % np.round(m, 6))
mWR = np.sqrt(2.0 * G2 ** 2 * np.linalg.norm(np.kron(I4, T2[0]) @ H + H @ np.kron(I4, T2[0]).T) ** 2)
mX = np.sqrt(2.0 * G4 ** 2 * np.linalg.norm(np.kron(T4[4], I2) @ H + H @ np.kron(T4[4], I2).T) ** 2)
say('   W_R (sigma1/2 of su2_R): %.6f = g_R |z| = %.6f' % (mWR, G2 * z))
say('   leptoquark (T4 index 4, colours 0-3): %.6f = g_4 |z| = %.6f' % (mX, G4 * z))
mZp = np.sqrt(z ** 2 * (3 * G4 ** 2 + 2 * G2 ** 2))
say('   Z\' analytic |z| sqrt(3 g4^2 + 2 gR^2) = %.6f (largest eigen-mass %.6f)' % (mZp, m.max()))
nmassless = int((m < 1e-9).sum()) + 3
say('   massless: %d of 21 (the SM algebra has 12)' % nmassless)
sv = np.linalg.svd(H, compute_uv=False)
say('   singular values of H (per unit f): %s ; rank %d' % (np.round(sv, 9), int((sv > 1e-12).sum())))
rN = sv.max() / mWR
say('   r_N = M_N/(f M_WR) = %.6f ; 1/g_R = %.6f ; r_N g_R - 1 = %.1e' % (rN, 1 / G2, rN * G2 - 1))
say('   M_X/M_WR = %.4f (= g4/gR = %.4f); M_Z\'/M_WR = %.4f (= sqrt(3 (g4/gR)^2 + 2) = %.4f)'
    % (mX / mWR, G4 / G2, mZp / mWR, np.sqrt(3 * (G4 / G2) ** 2 + 2)))
say('   package B (record): 4.75/4.52 = %.4f, 10.4/4.52 = %.4f' % (4.75 / 4.52, 10.4 / 4.52))
# the record's normalisation (Test BAU-S sec. 1.1, crux sec. 13): M_N = G w, M_WR = g_R w / sqrt2
say('   record convention: M_N = G w and M_WR = g_R w/sqrt2 give M_N/M_WR = sqrt2 G/g_R, so f_W1 = sqrt2 G')
say('     W1 grid cap f = 0.5681 <-> G = %.4f ; record B3 f_max G = 1.5882 <-> f_W1 = %.4f' % (0.5681 / np.sqrt(2), 1.5882 * np.sqrt(2)))
say('     w(record) = sqrt2 m_R/g_R = %.6e GeV (record: 1.18156e14)' % (np.sqrt(2) * 4.518e13 / G2))

# ---------------- Part B: W1's Content, read-only ----------------
W1 = pathlib.Path(str(_REPO / "code/studies/gauge_loop_so77_2026-11-05/w1"))
sys.path.insert(0, str(W1)); sys.path.insert(0, str(W1.parent / 'phase0'))
from fields import Content  # noqa: E402
C = Content(with_sigma=False)
e = lambda i, a: np.eye(8)[2 * i + a]
nD5 = C.assemble({'R': np.outer(e(3, 0), e(3, 0)).reshape(4, 2, 4, 2)})
nD5 = nD5 / np.linalg.norm(nD5)
HR = C.tensor(nD5, 'R').reshape(8, 8)
svW = np.linalg.svd(HR, compute_uv=False)
MV = C.mass2(nD5, {0: G4, 1: G2, 2: G2})
evW = np.sort(np.sqrt(np.clip(np.linalg.eigvalsh(MV), 0, None)))
say('B. W1 Content at the unit D5 point: |phi| = %.3f; H_R singular values %s' % (np.linalg.norm(nD5), np.round(svW[:2], 9)))
say('   W1 vector masses: %s' % np.round(evW, 6))
say('   agreement own vs W1 (massive levels): %.1e' % np.abs(np.sort(m)[-9:] - evW[-9:]).max())
say('   W1 r_N g_R = %.12f' % (svW.max() / np.sqrt(MV[18, 18]) * G2))
# Is the ps_model Majorana block f * H_R (the same tensor)? Read ps_model.M_f's definition: M[8:, 8:] = HR.
src = (W1 / 'ps_model.py').read_text(encoding='utf-8')
say('   ps_model.M_f sets the psi^c block to H_R: %s' % ('M[8:, 8:] = HR' in src))
(pathlib.Path(__file__).with_name('r6_normalisation_output.txt')).write_text('\n'.join(OUT) + '\n', encoding='utf-8')
