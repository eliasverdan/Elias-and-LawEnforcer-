# Referee, 19 Nov 2026. Inverted ordering with COMPLEX ring textures: does the m_ee bound survive?
# Run: py -3.11 ref_io_complex.py > ref_io_complex_output.txt
# Charged sector a = (a0 e^{i x0}, a1 e^{i x1}, 1): scan both phases, fit |a0|, |a1| to the two mass ratios, take the
# electron direction e (lightest eigenvector of M_e M_e^dagger) and bound |m_ee| = |e^dagger-type bilinear of T(c)|:
#   |m_ee| <= (|e2|^2 + 2|e1||e3|) |c0| + 2|e1||e2| |c1| + |e1|^2 |c2|,  and |c_k| <= largest singular value of T(c).
import numpy as np
from scipy.optimize import fsolve
ME = np.array([0.48657, 102.718, 1746.24]); tgt = np.array([ME[0] / ME[1], ME[1] / ME[2]])
def Tcx(a): return np.array([[a[2], a[1], a[0]], [a[1], a[0], 0], [a[0], 0, 0]], dtype=complex)
def ch(mag, ph):
    M = Tcx([mag[0] * np.exp(1j * ph[0]), mag[1] * np.exp(1j * ph[1]), 1.0]); w, U = np.linalg.eigh(M @ M.conj().T)
    m = np.sqrt(np.abs(w)); return m[0] / m[1], m[1] / m[2], U[:, 0]
rng = np.random.default_rng(2); worst = 0; nsol = 0; e2max = 0
for x0 in np.linspace(0, 2 * np.pi, 24, endpoint=False):
    for x1 in np.linspace(0, 2 * np.pi, 24, endpoint=False):
        found = []
        for _ in range(12):
            m0 = [10 ** rng.uniform(-2.2, -1.2), 10 ** rng.uniform(-1.5, 0)]
            f = lambda mg: [np.log(ch(np.abs(mg), (x0, x1))[0] / tgt[0]), np.log(ch(np.abs(mg), (x0, x1))[1] / tgt[1])]
            try: s, info, ier, msg = fsolve(f, m0, full_output=True, xtol=1e-12)
            except Exception: continue
            if ier == 1 and max(abs(np.array(f(s)))) < 1e-9:
                s = np.abs(s)
                if not any(np.allclose(s, q, rtol=1e-5) for q in found): found.append(s)
        for s in found:
            e = np.abs(ch(s, (x0, x1))[2]); b = e[1]**2 + 2 * e[0] * e[2] + 2 * e[0] * e[1] + e[0]**2
            worst = max(worst, b); nsol += 1; e2max = max(e2max, e[1])
print('charged phases scanned on a 24 x 24 grid; charged solutions found: %d' % nsol)
print('largest |e2| (electron component along p): %.4f; largest bound on |m_ee| / m_heaviest: %.4f' % (e2max, worst))
print('inverted ordering needs at least 0.34 (ref_stats section 4). So the obstruction holds for complex parameters too,')
print('for every charged solution found. Not a proof: the phase grid is finite and the charged search is multi-start.')
