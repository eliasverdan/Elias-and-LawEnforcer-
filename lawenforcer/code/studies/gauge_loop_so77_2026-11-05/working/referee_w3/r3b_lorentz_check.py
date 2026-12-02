"""Validation of the referee's gauge-fixed residue method (r3_spectrum.py part D) and gauge-independence of the labels.
(1) Stueckelberg Proca L = -(1/4)F^2 + (m^2/2)(A - d phi)^2 (gauge symmetry), temporal deletion A_0: expect healthy x3.
    Same with an overall minus sign: expect ghost x3.
(2) Lorentz block + h with a Yang-Mills term: two different complements of the gauge orbit
    scheme 1: delete h^a_0 and w^{ab}_0;  scheme 2: delete h^a_0, h^0_i and h^i_j (i > j).
    The residue signs must agree. (3) The author's labelling step: the eigenvector of the smallest |eigenvalue| at the
    pole, with the 10 exact gauge zero modes present, is a gauge vector, whose slope is zero up to rounding."""
import sys, json
import numpy as np
import scipy.linalg as sla
sys.stdout.reconfigure(encoding='utf-8')
import r_common as rc
eta = np.array([1., -1., -1., -1.])
def qep(K0, K1, K2, keep):
    K0, K1, K2 = (X[np.ix_(keep, keep)] for X in (K0, K1, K2))
    m = len(keep); Z = np.zeros((m, m)); I = np.eye(m)
    w, V = sla.eig(np.block([[Z, I], [-K0, -K1]]), np.block([[I, Z], [Z, K2]]))
    rows = []
    for om in w:
        if not np.isfinite(om) or abs(om) > 1e6 or abs(om) < 1e-7: continue
        s = om * om
        if abs(s.imag) > 1e-7 * max(1, abs(s)): rows.append((complex(np.round(s, 5)), 'complex')); continue
        s = s.real
        if s > 0:
            o = np.sqrt(s); Mw = K0 + o * K1 + s * K2; Mw = 0.5 * (Mw + Mw.conj().T)
            e, U = np.linalg.eigh(Mw); nul = U[:, np.abs(e) < 1e-7 * max(1, np.abs(e).max())]
            sl = np.linalg.eigvalsh(nul.conj().T @ (K2 + K1 / (2 * o)) @ nul) if nul.shape[1] else np.array([np.nan])
            lab = 'healthy' if np.all(sl > 0) else ('ghost' if np.all(sl < 0) else 'mixed')
        else:
            lab = 'tachyon'
        rows.append((round(s, 5), lab))
    grp = {}
    for r in rows: grp[r] = grp.get(r, 0) + 1
    return sorted([(k, v // 2) for k, v in grp.items()], key=lambda t: np.real(t[0][0]))
out = {}
# (1) Stueckelberg Proca: fields (A_0..A_3, phi); Hermitian form for k = (w,0,0,0)
def stueck(m2, sign):
    def M(w):
        k = np.array([w, 0, 0, 0.]); n = 5; I = np.eye(n); S = np.zeros((n, n), complex)
        def forms(v):
            A = v[:4]; ph = v[4]
            F = np.outer(-1j * k, A) - np.outer(-1j * k, A).T            # F[m,n] = d_m A_n - d_n A_m
            B = A - (-1j * k) * ph                                         # A_mu - d_mu phi
            return F, B
        for i in range(n):
            for j in range(n):
                Fi, Bi = forms(I[i]); Fj, Bj = forms(I[j])
                S[i, j] = sign * (-0.25 * np.einsum('m,n,mn,mn->', eta, eta, Fi.conj(), Fj) + 0.5 * m2 * np.sum(eta * Bi.conj() * Bj))
        return 0.5 * (S + S.conj().T)
    M0, Mp, Mm = M(0.), M(1.), M(-1.)
    return M0, 0.5 * (Mp - Mm), 0.5 * (Mp + Mm) - M0
for sign in (1.0, -1.0):
    K0, K1, K2 = stueck(0.5, sign)
    r = qep(K0, K1, K2, keep=[1, 2, 3, 4])
    print(f'(1) Stueckelberg Proca m^2 = 0.5, overall sign {sign:+.0f}, temporal deletion of A_0: {r}')
    out[f'stueck_{sign}'] = str(r)
# (2) Lorentz block: two complements
n = rc.nh + rc.nw
del1 = [4 * a + 0 for a in range(4)] + [16 + 4 * j + 0 for j in range(6)]
del2 = [4 * a + 0 for a in range(4)] + [4 * 0 + i for i in (1, 2, 3)] + [4 * i + j for i in range(1, 4) for j in range(1, 4) if i > j]
for kL in (1.0, -1.0):
    for t in ((0., 0., 0.), (0.5, -0.3, 0.2)):
        coef = {'pal': -1.0, 'kL': kL, 't1': t[0], 't2': t[1], 't3': t[2]}
        M0 = rc.Mk(np.zeros(4), coef); Mp = rc.Mk(np.array([1., 0, 0, 0]), coef); Mm = rc.Mk(np.array([-1., 0, 0, 0]), coef)
        K0, K1, K2 = M0, 0.5 * (Mp - Mm), 0.5 * (Mp + Mm) - M0
        r1 = qep(K0, K1, K2, [i for i in range(n) if i not in del1])
        r2 = qep(K0, K1, K2, [i for i in range(n) if i not in del2])
        print(f'(2) kL {kL:+.0f} t {t}:\n     scheme 1 {r1}\n     scheme 2 {r2}\n     labels agree: {r1 == r2}')
        out[f'lorentz kL{kL} t{t}'] = dict(s1=str(r1), s2=str(r2), agree=(r1 == r2))
        # (3) the author's labelling step at the spin-2 pole of this configuration (full 40x40 matrix, gauge modes present)
        if t == (0., 0., 0.):
            spole = 0.5 if kL > 0 else 1.0
            o = np.sqrt(spole); Mf = K0 + o * K1 + spole * K2; Mf = 0.5 * (Mf + Mf.conj().T)
            e, U = np.linalg.eigh(Mf); order = np.argsort(np.abs(e))
            dM = K2 + K1 / (2 * o)
            slopes = [float(np.real(U[:, i].conj() @ dM @ U[:, i])) for i in order[:16]]
            print(f'(3) full matrix at s = {spole}: 16 smallest |eig| {np.round(np.abs(e[order[:16]]), 14).tolist()}')
            print(f'    slope v^dag dM/ds v along those eigenvectors: {np.round(slopes, 6).tolist()}')
            out[f'author_step kL{kL}'] = dict(eigs=np.abs(e[order[:16]]).tolist(), slopes=slopes)
json.dump(out, open(__file__.replace('.py', '_output.json'), 'w'), indent=1, default=str)
print('done')
