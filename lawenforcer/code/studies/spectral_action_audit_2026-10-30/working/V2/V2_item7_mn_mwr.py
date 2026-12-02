"""V2 item 7 (Ua-1): the spectral value of sum_i (M_Ni/M_WR)^2 at Lambda, by explicit matrices.

Carrier H (the Majorana block of D_F, mass-valued, symmetric on C^8 = C^4 (x) C^2_R, H -> U H U^T), spectral kinetic
term b tr|D_mu H|^2 with b = 2 c4 = 1/(8 g^2); canonical gauge fields, D H = dH - i g (T^a H + H T^aT) A^a,
tr(T^a T^b) = delta/2 for SU(4) and SU(2)_R. Vector mass matrix: L contains (1/2) M2_ab A^a A^b with
M2_ab = 2 b g^2 Re tr(X_a^dag X_b), X_a = T^a H + H T^aT. Majorana masses = Takagi values of H.
Three families: H = w_c (e e^T) (x) Y_M with the canonical normalisation 2 c4 Tr(Y_M^dag Y_M) = 1 (kinetic of w_c).
CONTROL (must give 16 or 4, i.e. fail the "8" check): a DOUBLET carrier Delta in C^8 with canonical |D Delta|^2 and
<Delta> = w_c e, combined with the H-normalised Majorana masses (DIP D6's pairing).
"""
import numpy as np

out = []


def p(s=""):
    print(s)
    out.append(s)


def su_gens(n):
    G = []
    for i in range(n):
        for j in range(i + 1, n):
            a = np.zeros((n, n), complex); a[i, j] = a[j, i] = 0.5; G.append(a)
            a = np.zeros((n, n), complex); a[i, j] = -0.5j; a[j, i] = 0.5j; G.append(a)
    for k in range(1, n):
        a = np.zeros((n, n), complex)
        a[np.arange(k), np.arange(k)] = 1 / np.sqrt(2 * k * (k + 1)); a[k, k] = -k / np.sqrt(2 * k * (k + 1))
        G.append(a)
    return G


g = 0.53                      # any value: the results are g-independent at g_R = g_4 = g
gR = g
b = 1 / (8 * g**2)
T4 = [np.kron(t, np.eye(2)) for t in su_gens(4)]
TR = [np.kron(np.eye(4), t) for t in su_gens(2)]
gens = [(g, t) for t in T4] + [(gR, t) for t in TR]
for t in su_gens(4) + su_gens(2):
    assert abs(np.trace(t @ t) - 0.5) < 1e-12
e = np.zeros(8); e[3 * 2 + 0] = 1.0            # lepton colour (index 3) (x) SU(2)_R up: nu_R
w = 1.0
H = w * np.outer(e, e)


def vector_masses_sym(H, kin):
    X = [gg * (t @ H + H @ t.T) for gg, t in gens]
    M2 = np.array([[2 * kin * np.real(np.trace(Xa.conj().T @ Xb)) for Xb in X] for Xa in X])
    return np.sort(np.linalg.eigvalsh(M2))


def vector_masses_doublet(D, kin):
    X = [gg * (t @ D) for gg, t in gens]
    M2 = np.array([[2 * kin * np.real(np.vdot(Xa, Xb)) for Xb in X] for Xa in X])
    return np.sort(np.linalg.eigvalsh(M2))


m2 = vector_masses_sym(H, b)
nz = m2[m2 > 1e-12]
p("H carrier, D5 (H = w e e^T), b = 1/(8g^2): nonzero vector m^2/w^2 = %s" % np.round(nz, 6))
# W_R^+- = SU(2)_R generators 1,2: read their diagonal mass entries
X = [gg * (t @ H + H @ t.T) for gg, t in gens]
iW = len(T4)          # first SU(2)_R generator
MWR2 = 2 * b * np.real(np.trace(X[iW].conj().T @ X[iW]))
MN = np.linalg.svd(H, compute_uv=False)[0]
p("  M_WR^2 = %.6f w^2 (1/8 = %.6f);  M_N (Takagi value) = %.6f w ;  (M_N/M_WR)^2 = %.6f" % (MWR2, 1 / 8, MN, MN**2 / MWR2))

# three families: canonical w_c with Y_M, 2 c4 Tr Y_M^dag Y_M = 1  <=>  Tr Y_M^dag Y_M = 1/(2 c4) = 8 g^2
rng = np.random.default_rng(7)
c4 = 1 / (16 * g**2)
A = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); YM = A + A.T
YM *= np.sqrt((1 / (2 * c4)) / np.trace(YM.conj().T @ YM).real)
wc = 1.0
MNi = np.linalg.svd(wc * YM, compute_uv=False)
# W_R mass from the canonical carrier: kinetic |d w_c|^2 summed through Y_M -> same as b-normalised H with
# b tr|dH|^2 = 2c4 Tr(Y_M^dag Y_M) |d w_c|^2 = |d w_c|^2 : M_WR^2 = g_R^2 w_c^2 (unit kinetic, e e^T structure)
Hc = wc * np.outer(e, e)
MWR2c = 2 * 1.0 * np.real(np.trace((gR * (TR[0] @ Hc + Hc @ TR[0].T)).conj().T @ (gR * (TR[0] @ Hc + Hc @ TR[0].T))))
ratio3 = np.sum(MNi**2) / MWR2c
p("three families (random symmetric Y_M, Tr Y_M^dag Y_M = 8 g^2 = %.4f): sum M_Ni^2 = %.4f w_c^2, M_WR^2 = %.4f w_c^2"
  % (np.trace(YM.conj().T @ YM).real, np.sum(MNi**2), MWR2c))
p("  sum_i (M_Ni/M_WR)^2 = %.6f  (spectral: 8 g^2/g_R^2 = %.6f)" % (ratio3, 8 * g**2 / gR**2))
ok8 = abs(ratio3 - 8) < 1e-9 and abs(MN**2 / MWR2 - 8) < 1e-9
p("CHECK spectral value = 8 (one family and three families) ...... %s" % ("PASS" if ok8 else "FAIL"))

# CONTROL: doublet carrier with canonical |D Delta|^2, <Delta> = w_c e
m2d = vector_masses_doublet(wc * e.astype(complex), 1.0)
Xd = gR * (TR[0] @ (wc * e))
MWR2d = 2 * np.real(np.vdot(Xd, Xd))
p("CONTROL doublet carrier: M_WR^2 = %.6f w_c^2 (g_R^2/2 = %.6f) ; nonzero vector m^2 = %s"
  % (MWR2d, gR**2 / 2, np.round(m2d[m2d > 1e-12] / g**2, 4)))
mix = np.sum(MNi**2) / MWR2d
p("  DIP pairing (doublet W_R with H-normalised Majorana masses): sum (M_Ni/M_WR)^2 = %.4f -> %s"
  % (mix, "16: the mix fails the spectral check, as required" if abs(mix - 16) < 1e-9 else "unexpected"))
# DIP's own words: M_WR = g_R w/2, M_Ni = (y_Mi/sqrt2) w with w the real-normalised vev (w = sqrt2 w_c)
wr = np.sqrt(2) * wc
p("  DIP text: M_WR = g_R w/2 = %.4f, sum M_Ni^2 = sum y^2 w^2/2 = %.4f -> ratio %.4f ; with M_WR = g_R w/sqrt2: %.4f"
  % (gR * wr / 2, np.sum(MNi**2) * wr**2 / 2 / wc**2, (np.sum(MNi**2) * wr**2 / 2) / (gR * wr / 2)**2,
     (np.sum(MNi**2) * wr**2 / 2) / (gR * wr / np.sqrt(2))**2))

with open(__file__.replace(".py", "_output.txt"), "w") as fh:
    fh.write("\n".join(out) + "\n")
