# rr2_lefschetz.py - item RR2, step S4: Lefschetz fixed-point count for an element with ISOLATED fixed points
# (class C: g6 = diag(1, -1, R(alpha), R(beta)), g4 = diag(1, -1, R(gamma))), control C-f. numpy only.
# Spinor bundle of S^n (n odd) from the hypersurface model: S(S^n) = S^n x Delta+_{n+1}, Clifford multiplication
# c(X) = i X . nu(x) . ; an isometry g of determinant -1 lifts to psi(x) -> nu(g x) . U . psi(x), U the Pin lift.
# Spinor bundle of S^5 x S^3: Delta6+ (x) Delta4+ (x) C^2 with c(X5) (x) 1 (x) s1, 1 (x) c(X3) (x) s2, Gamma_int = s3.
# Run:  python rr2_lefschetz.py > rr2_lefschetz_runN_output.txt
import sys
import numpy as np
from rr2_common import SX, SY, SZ, I2, cl_euclid, prod, null_space, G10, I32, GINT, word

FAIL = []


def say(*x):
    print(*x); sys.stdout.flush()


def check(label, cond, detail=''):
    say('  [%s] %s %s' % ('PASS' if cond else 'FAIL', label, detail))
    if not cond:
        FAIL.append(label)
    return cond


g6 = cl_euclid(6); h4 = cl_euclid(4)
W6 = 1j * prod(g6); W4 = prod(h4)                 # chirality operators, square +1
assert np.max(np.abs(W6 @ W6 - np.eye(8))) < 1e-12 and np.max(np.abs(W4 @ W4 - np.eye(4))) < 1e-12


def plus_space(W):
    w, V = np.linalg.eigh((W + W.conj().T) / 2)
    return V[:, w > 0.5]


Q6 = plus_space(W6); Q4 = plus_space(W4)          # Delta6+ (4-dim), Delta4+ (2-dim)


def vecmat(G, v):
    return sum(v[k] * G[k] for k in range(len(G)))


def rot(G, i, j, th):
    n = G[0].shape[0]
    return np.cos(th / 2) * np.eye(n) - np.sin(th / 2) * (G[i - 1] @ G[j - 1])


def vec_action(G, U, odd):
    n = len(G); Ui = np.linalg.inv(U); s = -1.0 if odd else 1.0; N = G[0].shape[0]
    R = np.zeros((n, n))
    for k in range(n):
        T = s * (U @ G[k] @ Ui)
        for j in range(n):
            R[j, k] = np.trace(G[j] @ T).real / N
    return R


def cliff(G, Q, x, X):
    """c(X) = i X nu(x) restricted to Delta+ (basis Q)."""
    return Q.conj().T @ (1j * vecmat(G, X) @ vecmat(G, x)) @ Q


def lift_at(G, Q, U, x):
    """Fibre map at a fixed point x of an orientation-reversing isometry with Pin lift U: nu(x) U on Delta+."""
    return Q.conj().T @ (vecmat(G, x) @ U) @ Q


def tangent_basis(x):
    n = len(x)
    M = np.eye(n) - np.outer(x, x)
    u, s, vh = np.linalg.svd(M)
    return [u[:, k] for k in range(n - 1)]


def run(alpha, beta, gamma, label):
    say('\n' + '-' * 110)
    say('element %s: g6 = diag(1, -1, R(%.6f), R(%.6f)), g4 = diag(1, -1, R(%.6f))' % (label, alpha, beta, gamma))
    U6 = g6[1] @ rot(g6, 3, 4, alpha) @ rot(g6, 5, 6, beta)
    U4 = h4[1] @ rot(h4, 3, 4, gamma)
    R6 = vec_action(g6, U6, True); R4 = vec_action(h4, U4, True)
    check('det g6 = det g4 = -1 (class C: orientation of N preserved, not in the identity component)',
          abs(np.linalg.det(R6) + 1) < 1e-9 and abs(np.linalg.det(R4) + 1) < 1e-9)
    e6 = np.linalg.eigvals(R6); e4 = np.linalg.eigvals(R4)
    p = int(np.sum(np.abs(e6 - 1) < 1e-8)); q = int(np.sum(np.abs(e4 - 1) < 1e-8))
    check('eigenvalue +1 simple on R^6 and on R^4: fixed points on S^5 x S^3 are the 4 points (+-x0, +-y0)', p == 1 and q == 1)
    x0 = np.zeros(6); x0[0] = 1.0; y0 = np.zeros(4); y0[0] = 1.0
    check('g6 x0 = x0, g4 y0 = y0', np.max(np.abs(R6 @ x0 - x0)) < 1e-9 and np.max(np.abs(R4 @ y0 - y0)) < 1e-9)
    total = 0.0; contribs = []
    for s5 in (1, -1):
        for s3 in (1, -1):
            x = s5 * x0; y = s3 * y0
            L6 = lift_at(g6, Q6, U6, x); L4 = lift_at(h4, Q4, U4, y)
            # covariance of the lifts: L c(X) L^-1 = - c(g X) on each odd sphere (the reflection swaps the two modules)
            ok = True
            for X in tangent_basis(x):
                ok &= np.max(np.abs(L6 @ cliff(g6, Q6, x, X) @ np.linalg.inv(L6) + cliff(g6, Q6, x, R6 @ X))) < 1e-9
            for Y in tangent_basis(y):
                ok &= np.max(np.abs(L4 @ cliff(h4, Q4, y, Y) @ np.linalg.inv(L4) + cliff(h4, Q4, y, R4 @ Y))) < 1e-9
            # total lift on Delta6+ (x) Delta4+ (x) C^2 and its covariance with the 8D Clifford multiplication
            L = np.kron(np.kron(L6, L4), SZ)
            Gi = np.kron(np.kron(np.eye(4), np.eye(2)), SZ)
            ok8 = True
            for X in tangent_basis(x):
                cX = np.kron(np.kron(cliff(g6, Q6, x, X), np.eye(2)), SX)
                cgX = np.kron(np.kron(cliff(g6, Q6, x, R6 @ X), np.eye(2)), SX)
                ok8 &= np.max(np.abs(L @ cX @ np.linalg.inv(L) - cgX)) < 1e-9
            for Y in tangent_basis(y):
                cY = np.kron(np.kron(np.eye(4), cliff(h4, Q4, y, Y)), SY)
                cgY = np.kron(np.kron(np.eye(4), cliff(h4, Q4, y, R4 @ Y)), SY)
                ok8 &= np.max(np.abs(L @ cY @ np.linalg.inv(L) - cgY)) < 1e-9
            comm = np.max(np.abs(L @ Gi - Gi @ L)) < 1e-12
            strP = np.trace(Gi @ L)
            # differential of g at P on T_P = x^perp + y^perp
            T6 = np.array(tangent_basis(x)).T; T4 = np.array(tangent_basis(y)).T
            d6 = T6.T @ R6 @ T6; d4 = T4.T @ R4 @ T4
            dg = np.block([[d6, np.zeros((5, 3))], [np.zeros((3, 5)), d4]])
            ev = np.linalg.eigvals(dg)
            # rotation angles WITH multiplicity: one per eigenvalue of positive imaginary part; the two -1 eigenvalues
            # pair into one angle pi. (Run 1 used a set of the angles and so dropped repeated ones: its control C-f
            # failed for the elements with alpha = gamma; the generic element passed. Fixed for run 2.)
            thetas = [np.pi] + sorted(float(np.angle(e)) for e in ev if e.imag > 1e-7)
            mult_ok = int(np.sum(np.abs(ev + 1) < 1e-7)) == 2 and len(thetas) == 4
            det = np.linalg.det(np.eye(8) - np.linalg.inv(dg)).real
            pred_str = np.prod([2 * abs(np.sin(t / 2)) for t in thetas])
            pred_loc = np.prod([0.5 / abs(np.sin(t / 2)) for t in thetas])
            loc = strP / det
            contribs.append(((s5, s3), strP, det, loc))
            total += loc
            say('  P = (%+d x0, %+d y0): lifts covariant (odd spheres: %s; 8D Clifford: %s; commutes with Gamma_int: %s)'
                % (s5, s3, ok, ok8, comm))
            say('     rotation angles of dg: %s (multiplicity check %s)' % (['%.6f' % t for t in thetas], mult_ok))
            say('     str(lift) = %+.9f %+.9fi ; |str| = %.9f ; prod 2|sin(theta/2)| = %.9f' % (strP.real, strP.imag, abs(strP), pred_str))
            say('     det(1 - dg^-1) = %.9f ; local contribution str/det = %+.9f %+.9fi ; |.| = %.9f ; prod 1/(2|sin(theta/2)|) = %.9f'
                % (det, loc.real, loc.imag, abs(loc), pred_loc))
            if not (ok and ok8 and comm and mult_ok):
                FAIL.append('%s: covariance at (%d,%d)' % (label, s5, s3))
            if abs(abs(strP) - pred_str) > 1e-8 or abs(abs(loc) - pred_loc) > 1e-8:
                FAIL.append('%s: control C-f magnitude at (%d,%d)' % (label, s5, s3))
    L0 = contribs[0][3]
    signs = [(c[0], int(round((c[3] / L0).real))) for c in contribs]
    check('control C-f: |str| = prod 2|sin(theta_k/2)| and |local| = prod 1/(2|sin(theta_k/2)|) at all four points',
          not any(label in f and 'C-f' in f for f in FAIL))
    check('the four local contributions are sigma5 sigma3 L0 with L0 != 0: %s' % signs,
          all(sg == s[0] * s[1] for (s, sg) in signs) and abs(L0) > 1e-6)
    check('Lefschetz number of the element = sum of the four contributions = %+.2e %+.2ei (zero)' % (total.real, total.imag),
          abs(total) < 1e-9)


say('=' * 110)
say('RR2 S4: Lefschetz fixed-point count, isolated fixed points (class C elements)')
say('=' * 110)
check('Delta6+ has dimension 4, Delta4+ has dimension 2', Q6.shape[1] == 4 and Q4.shape[1] == 2)
run(2 * np.pi / 3, np.pi / 2, 2 * np.pi / 3, 'C12 (the element of rr2_project.py)')
run(0.7, 1.9, 2.6, 'generic angles')
run(np.pi / 2, np.pi / 2, np.pi / 2, 'C4 (the element of rr2_project.py)')

say('\n-- the same Lefschetz number on the record\'s Killing sector (64 = 32 (x) C^2) --')
t3, t4 = 2 * np.pi / 3, np.pi / 2
U, par = word([('ref', 2), ('rot', 3, 4, t3), ('rot', 5, 6, t4), ('ref', 8), ('rot', 9, 10, t3)])
Lhat = np.kron(U, SZ)
st = np.trace(GINT @ Lhat)
check('str(Gamma_int . lift) over the Killing sector = 2 tr(U) = %+.2e (zero: U exchanges the Killing signs)' % abs(st), abs(st) < 1e-9)

say('\n' + '=' * 110)
say('S4 SUMMARY: %s' % ('ALL CHECKS PASS' if not FAIL else 'FAILURES: %s' % FAIL))
say('=' * 110)
