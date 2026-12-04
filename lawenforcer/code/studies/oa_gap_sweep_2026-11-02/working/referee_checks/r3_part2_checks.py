"""Referee check for OA gap sweep Part 2 (R3 b, c). Own potential code: depth_core.py is NOT imported.
V4 = Tr P^2 - (c_R3/8) sum_i Tr(P_RR S_i)^2 - (c_L3/8) sum_i Tr(P_LL S_i)^2 - (c_Sp/16) (Tr P)^2,
P = M^dag M, M = [[0, O], [O^T, Y]], O = (1_4 (x) F)/sqrt(8), S_i = 1_4 (x) sigma_i (the (1,1,3) / (1,3,1) generators;
|1_4 (x) sigma_i|^2 = 8, so the channel norm is sum_i Tr(P S_i)^2 / 8). Index 2a + s (a colour, s the SU(2) index).
Tuned V = -2Q|Y|^2 - Ku|phi|^2 + V4 (|phi|^2 = |F|^2 = Tr M_phi^dag M_phi).
Run: python -B r3_part2_checks.py > r3_part2_checks_output.txt
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'
import time

import numpy as np
from scipy.optimize import minimize

SIG = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
GEN = np.array([np.kron(np.eye(4), s) for s in SIG])          # (3, 8, 8)
S8 = np.sqrt(8.0)


# ------------------------------------------------------------------ batched potential
def build_M(Y, F):
    """Y (..., 8, 8) complex symmetric, F (..., 2, 2) complex -> M (..., 16, 16)"""
    sh = Y.shape[:-2]
    O = np.einsum('ab,...wr->...awbr', np.eye(4), F).reshape(sh + (8, 8)) / S8
    M = np.zeros(sh + (16, 16), complex)
    M[..., :8, 8:] = O
    M[..., 8:, :8] = np.swapaxes(O, -1, -2)
    M[..., 8:, 8:] = Y
    return M


def V4(Y, F, c3, cL3, cSp):
    M = build_M(Y, F)
    P = np.conj(np.swapaxes(M, -1, -2)) @ M
    trP2 = np.real(np.einsum('...ij,...ji->...', P, P))
    tR = np.real(np.einsum('...ij,kji->...k', P[..., 8:, 8:], GEN))
    tL = np.real(np.einsum('...ij,kji->...k', P[..., :8, :8], GEN))
    trP = np.real(np.einsum('...ii->...', P))
    return trP2 - c3 * np.sum(tR ** 2, -1) / 8 - cL3 * np.sum(tL ** 2, -1) / 8 - cSp * trP ** 2 / 16


def V4_grad_M(Y, F, c3, cL3, cSp):
    """value and G = M W with dV4 = 2 Re sum conj(G) dM (single point)."""
    M = build_M(Y, F)
    P = M.conj().T @ M
    tR = np.real(np.einsum('ij,kji->k', P[8:, 8:], GEN))
    tL = np.real(np.einsum('ij,kji->k', P[:8, :8], GEN))
    trP = np.real(np.trace(P))
    v = np.real(np.trace(P @ P)) - c3 * np.sum(tR ** 2) / 8 - cL3 * np.sum(tL ** 2) / 8 - cSp * trP ** 2 / 16
    W = 2 * P - cSp * trP / 8 * np.eye(16)
    W[8:, 8:] -= c3 / 4 * np.einsum('k,kij->ij', tR, GEN)
    W[:8, :8] -= cL3 / 4 * np.einsum('k,kij->ij', tL, GEN)
    return v, M @ W


def swapc(Z):
    return Z.reshape(Z.shape[:-2] + (4, 2, 4, 2)).swapaxes(-4, -2).reshape(Z.shape)


def Y_of(cone, x):
    Z = x[..., :, None] * x[..., None, :]
    return swapc(Z) if cone == 'C1' else Z


def closed(c3, cL3, cSp):
    return dict(Q=1 - c3 / 8 - cSp / 16, Ku=0.5 - c3 / 8 - cSp / 8, Kd=c3 / 8 - cSp / 8,
                du=0.125 - (c3 + cL3) / 32 - cSp / 16, dunit=(1 - cSp) / 16)


def d5_data(c3, cL3, cSp):
    Y = np.zeros((8, 8), complex)
    Y[6, 6] = 1.0
    Z = np.zeros((8, 8), complex)
    Fu = np.array([[1, 0], [0, 0]], complex)
    Fd = np.array([[0, 0], [0, 1]], complex)
    F0 = np.zeros((2, 2), complex)
    Q = V4(Y, F0, c3, cL3, cSp)
    du = V4(Z, Fu, c3, cL3, cSp)
    dd = V4(Z, Fd, c3, cL3, cSp)
    Ku = V4(Y, Fu, c3, cL3, cSp) - Q - du
    Kd = V4(Y, Fd, c3, cL3, cSp) - Q - dd
    dunit = V4(Z, np.eye(2) / np.sqrt(2), c3, cL3, cSp)
    return dict(Q=Q, Ku=Ku, Kd=Kd, du=du, dd=dd, dunit=dunit)


# ------------------------------------------------------------------ random directions
def rand_x(cone, n, rng):
    if cone == 'C3':
        c = rng.standard_normal((n, 4)) + 1j * rng.standard_normal((n, 4))
        r = rng.standard_normal((n, 2)) + 1j * rng.standard_normal((n, 2))
        x = (c[:, :, None] * r[:, None, :]).reshape(n, 8)
    else:
        x = rng.standard_normal((n, 8)) + 1j * rng.standard_normal((n, 8))
    return x / np.linalg.norm(x, axis=1)[:, None]


def rand_F(n, rng):
    F = rng.standard_normal((n, 2, 2)) + 1j * rng.standard_normal((n, 2, 2))
    return F / np.sqrt(np.sum(np.abs(F) ** 2, axis=(1, 2)))[:, None, None]


def quad_min(a, b, d, Q, Ku):
    """min over Y2, S >= 0 of a Y2^2 + b Y2 S + d S^2 - 2Q Y2 - Ku S (vectorised); -inf if unbounded."""
    a, b, d = np.broadcast_arrays(a, b, d)
    out = np.full(a.shape, np.inf)
    unb = (a <= 0) | (d <= 0) | (b <= -2 * np.sqrt(np.clip(a * d, 0, None)))
    with np.errstate(divide='ignore', invalid='ignore'):
        vY = np.where(a > 0, -Q ** 2 / a, -np.inf)
        vS = np.where(d > 0, -Ku ** 2 / (4 * d), -np.inf)
        if Ku <= 0:
            vS = np.zeros_like(vS)
        det = 4 * a * d - b * b
        Y2 = (4 * Q * d - b * Ku) / det
        S = (2 * a * Ku - 2 * Q * b) / det
        inner = (det > 0) & (Y2 > 0) & (S > 0)
        vI = np.where(inner, -(2 * Q * Y2 + Ku * S) / 2, np.inf)
    out = np.minimum(np.minimum(vY, vS), vI)
    out[unb] = -np.inf
    return out


def direction_scan(cone, c3, cL3, cSp, n, rng, chunk=5000):
    cf = closed(c3, cL3, cSp)
    Q, Ku = cf['Q'], cf['Ku']
    best, mins = np.inf, dict(a=np.inf, b=np.inf, d=np.inf)
    arg = None
    for k in range(0, n, chunk):
        m = min(chunk, n - k)
        x = rand_x(cone, m, rng)
        Fh = rand_F(m, rng)
        Yh = Y_of(cone, x)
        Z = np.zeros_like(Yh)
        F0 = np.zeros_like(Fh)
        a = V4(Yh, F0, c3, cL3, cSp)
        d = V4(Z, Fh, c3, cL3, cSp)
        b = V4(Yh, Fh, c3, cL3, cSp) - a - d
        mins['a'] = min(mins['a'], np.min(a - Q))
        mins['b'] = min(mins['b'], np.min(b - Ku))
        mins['d'] = min(mins['d'], np.min(d - cf['du']))
        v = quad_min(a, b, d, Q, Ku)
        i = int(np.argmin(v))
        if v[i] < best:
            best, arg = v[i], (x[i], Fh[i], a[i], b[i], d[i])
    return best, mins, arg


# ------------------------------------------------------------------ full-space multistart with own gradient
def unpack(cone, q):
    if cone == 'C3':
        c = q[0:4] + 1j * q[4:8]
        r = q[8:10] + 1j * q[10:12]
        x = np.kron(c, r)
        F = (q[12:16] + 1j * q[16:20]).reshape(2, 2)
    else:
        x = q[0:8] + 1j * q[8:16]
        F = (q[16:20] + 1j * q[20:24]).reshape(2, 2)
    return x, F


def f_tuned(q, cone, c3, cL3, cSp, Q, Ku):
    x, F = unpack(cone, q)
    Y = Y_of(cone, x)
    v, G = V4_grad_M(Y, F, c3, cL3, cSp)
    val = v - 2 * Q * np.real(np.vdot(Y, Y)) - Ku * np.sum(np.abs(F) ** 2)
    # dV = 2 Re sum conj(G) dM ; dM: dO at (L,R) and dO^T at (R,L), dY at (R,R)
    GO = G[:8, 8:] + G[8:, :8].T                      # coefficient of dO
    GF = np.einsum('awar->wr', GO.reshape(4, 2, 4, 2)) / S8
    GY = G[8:, 8:] - 2 * Q * Y                          # d(-2Q|Y|^2) = -4Q Re sum conj(Y) dY = 2 Re sum conj(-2QY) dY
    GF = GF - Ku * F                                    # d(-Ku|F|^2) = 2 Re sum conj(-Ku F) dF
    if cone == 'C1':
        GY = swapc(GY)
    Ax = np.conj(GY) @ x + np.conj(GY).T @ x            # dV_Y = 2 Re sum_i Ax_i dx_i
    if cone == 'C3':
        c = q[0:4] + 1j * q[4:8]
        r = q[8:10] + 1j * q[10:12]
        A2 = Ax.reshape(4, 2)
        Bc, Br = A2 @ r, c @ A2
        gx = np.concatenate([2 * Bc.real, -2 * Bc.imag, 2 * Br.real, -2 * Br.imag])
    else:
        gx = np.concatenate([2 * Ax.real, -2 * Ax.imag])
    # for F: dV = 2 Re sum conj(GF) dF = 2 [Re GF dRe + Im GF dIm]
    gF = np.concatenate([2 * GF.real.ravel(), 2 * GF.imag.ravel()])
    return val, np.concatenate([gx, gF])


def grad_check(rng):
    worst = 0.0
    for cone in ('C1', 'C2', 'C3'):
        n = 20 if cone == 'C3' else 24
        for _ in range(3):
            q = rng.standard_normal(n) * 0.6
            args = (cone, 3.0, 3.0, -2.0, 0.7, 0.3)
            v, g = f_tuned(q, *args)
            h = 1e-6
            gn = np.array([(f_tuned(q + h * np.eye(n)[k], *args)[0] - f_tuned(q - h * np.eye(n)[k], *args)[0]) / (2 * h)
                           for k in range(n)])
            worst = max(worst, np.max(np.abs(g - gn)) / max(1.0, np.max(np.abs(gn))))
    return worst


def multistart(cone, c3, cL3, cSp, nst, rng):
    cf = closed(c3, cL3, cSp)
    Q, Ku = cf['Q'], cf['Ku']
    n = 20 if cone == 'C3' else 24
    best, barg = np.inf, None
    for _ in range(nst):
        q = rng.standard_normal(n)
        sc_y = rng.uniform(0.0, 1.8)            # |Y| = |x|^2 in [0, 1.8]
        sc_f = rng.uniform(0.0, 3.5)            # |F| in [0, 3.5]
        x, F = unpack(cone, q)
        nx, nf = np.linalg.norm(x), np.linalg.norm(F)
        if cone == 'C3':
            q[0:12] *= (np.sqrt(sc_y) / nx) ** 0.5
            q[12:20] *= sc_f / nf
        else:
            q[0:16] *= np.sqrt(sc_y) / nx
            q[16:24] *= sc_f / nf
        r = minimize(f_tuned, q, args=(cone, c3, cL3, cSp, Q, Ku), jac=True, method='BFGS',
                     options={'gtol': 1e-9, 'maxiter': 3000})
        if r.fun < best:
            best, barg = r.fun, r.x
    x, F = unpack(cone, barg)
    Y = Y_of(cone, x)
    X = x.reshape(4, 2)
    t = np.real(np.vdot(x, x))
    delta = np.real(np.linalg.det(X.conj().T @ X)) / t ** 2 if t > 1e-12 else float('nan')
    return best, dict(Y2=float(np.real(np.vdot(Y, Y))), phi2=float(np.sum(np.abs(F) ** 2)), delta=float(delta))


def main():
    rng = np.random.default_rng(777)
    t0 = time.time()
    print('A. Own potential: D5 data against the hand-derived closed forms (R3 b)')
    worst = 0.0
    for (c3, cL3, cSp) in ((1.0, 0, 0), (3.0, 0, 0), (3.0, 3.0, 0), (2.5, 2.5, -4.0), (3.75, 3.75, -2.0), (2.25, 0, 0)):
        dd = d5_data(c3, cL3, cSp)
        cf = closed(c3, cL3, cSp)
        dev = max(abs(dd[k] - cf[k]) for k in cf)
        worst = max(worst, dev, abs(dd['dd'] - cf['du']))
        print('  c3 %.2f cL3 %.2f cSp %+.0f: Q %.6f Ku %.6f Kd %.6f du %.6f dd %.6f dunit %.6f  max dev %.1e'
              % (c3, cL3, cSp, dd['Q'], dd['Ku'], dd['Kd'], dd['du'], dd['dd'], dd['dunit'], dev))
    print('  worst deviation %.1e' % worst)
    print('  by hand: Kd - Ku = (c3 - 2)/4 + 0 (c_Sp cancels); parity on, c_Sp = 0: du = (4 - 2c3)/32 < 0 iff c3 > 2')
    print('  gradient check (own analytic gradient vs central differences): %.1e' % grad_check(rng))

    print()
    print('B. Quartic structure on the cones: V4(t Yhat, f Fhat) = a t^4 + b t^2 f^2 + d f^4 (|Y| = t, |F| = f)')
    for cone in ('C1', 'C2', 'C3'):
        x = rand_x(cone, 5, rng)
        Fh = rand_F(5, rng)
        Yh = Y_of(cone, x)
        a = V4(Yh, 0 * Fh, 3.0, 3.0, -2.0)
        d = V4(0 * Yh, Fh, 3.0, 3.0, -2.0)
        b = V4(Yh, Fh, 3.0, 3.0, -2.0) - a - d
        dev = 0.0
        for t, f in ((0.3, 1.7), (1.3, 0.4), (2.0, 2.0)):
            dev = max(dev, np.max(np.abs(V4(t * Yh, f * Fh, 3.0, 3.0, -2.0) - (a * t ** 4 + b * t * t * f * f + d * f ** 4))))
        print('  %s: max |V4 - (a t^4 + b t^2 f^2 + d f^4)| over 15 points = %.1e (no odd powers)' % (cone, dev))
    print('  Analytic claim [referee]: on C2 and C3, for c3 > 2 (ordered), a >= Q, b >= Ku and d >= d_u for every')
    print('  direction, so V >= Q Y2^2 + Ku Y2 S + d_u S^2 - 2Q Y2 - Ku S, whose minimum over Y2, S >= 0 is -Q if')
    print('  R = Ku^2/(4 Q d_u) < 1 (D5) and -Ku^2/(4 d_u) if R > 1 (the doublet-only point). Hence GLOBAL <=> DEPTH.')
    print('  Sampled check of the three inequalities (min of a - Q, b - Ku, d - d_u over 60000 random directions):')
    for cone in ('C1', 'C2', 'C3'):
        for (c3, cL3, cSp) in ((2.25, 0, 0), (3.75, 0, 0), (3.0, 3.0, -2.0), (3.75, 3.75, -4.0)):
            best, mins, _ = direction_scan(cone, c3, cL3, cSp, 60000, rng)
            print('    %s c3 %.2f cL3 %.2f cSp %+.0f: min(a-Q) %+.2e  min(b-Ku) %+.2e  min(d-du) %+.2e'
                  % (cone, c3, cL3, cSp, mins['a'], mins['b'], mins['d']))

    print()
    print('C. Tuned global minimum by direction scan (exact minimum over Y2, S >= 0 per direction), all 72 configs')
    print('   cone c3   cL3   cSp  | -Q        doublet    scan-min    status(referee)   status(script)')
    script = {}
    for line in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'gap2_cone_output.txt')):
        if 'STATUS' in line:
            script[len(script)] = line.split()[-1]
    idx = 0
    disagree = 0
    for cone in ('C1', 'C2', 'C3'):
        for c3 in (1.0, 2.25, 2.5, 3.0, 3.5, 3.75):
            for (cL3, cSp) in ((0.0, 0.0), (c3, 0.0), (c3, -2.0), (c3, -4.0)):
                cf = closed(c3, cL3, cSp)
                Q, Ku, Kd = cf['Q'], cf['Ku'], cf['Kd']
                dmin = min(cf['du'], cf['dunit'])
                vdbl = -Ku ** 2 / (4 * dmin) if (dmin > 0 and Ku > 0) else -np.inf
                best, mins, arg = direction_scan(cone, c3, cL3, cSp, 40000, rng)
                order = 0 < Ku < Kd
                bounded = best > -np.inf and dmin > 0 and Q > 0
                window = mins['a'] >= -1e-9
                R = Ku ** 2 / (4 * Q * dmin) if (Q > 0 and dmin > 0 and Ku > 0) else None
                if not order:
                    st = 'ORDER-FAIL'
                elif not bounded:
                    st = 'UNBOUNDED'
                elif not window:
                    st = 'WINDOW-FAIL'
                elif R is not None and R >= 1:
                    st = 'DOUBLET-DEEPER'
                elif best < -Q - 1e-7:
                    st = 'OTHER-DEEPER'
                else:
                    st = 'D5-GLOBAL'
                flag = '' if st == script.get(idx) else '   <-- differs'
                disagree += bool(flag)
                print('   %s  %.2f  %.2f  %+.0f  | %+.5f  %+.5f  %+.6f   %-16s  %s%s'
                      % (cone, c3, cL3, cSp, -Q, vdbl, best, st, script.get(idx), flag))
                idx += 1
    print('   configurations whose status differs from the script: %d of %d' % (disagree, idx))

    print()
    print('D. Full-space multi-start of the tuned V with own gradient and BFGS (not L-BFGS-B), broad starts')
    for (cone, c3, cL3, cSp, nst) in (('C2', 2.25, 0.0, 0.0, 1000), ('C2', 3.0, 3.0, -2.0, 1000),
                                      ('C3', 3.75, 0.0, 0.0, 1000), ('C3', 2.5, 2.5, -4.0, 1000),
                                      ('C2', 3.5, 3.5, -2.0, 600), ('C1', 2.25, 0.0, 0.0, 300)):
        cf = closed(c3, cL3, cSp)
        t1 = time.time()
        best, info = multistart(cone, c3, cL3, cSp, nst, rng)
        dmin = min(cf['du'], cf['dunit'])
        print('  %s c3 %.2f cL3 %.2f cSp %+.0f (%d starts, %.0f s): best %+.9f ; -Q %+.9f ; doublet %+.9f ; at %s'
              % (cone, c3, cL3, cSp, nst, time.time() - t1, best, -cf['Q'], -cf['Ku'] ** 2 / (4 * dmin),
                 {k: round(v, 6) for k, v in info.items()}))

    print()
    print('E. Exact region boundaries from the closed forms (parity on, c_Sp = -s): ordered for 2 < c3 < 4 + s,')
    print('   bounded for c3 < 2 + s, D5 deeper for c3 < y(s) = [(12 + s) - sqrt(s^2 - 16 s + 80)]/2:')
    for s in (0.25, 0.5, 1.0, 2.0, 4.0):
        ys = ((12 + s) - np.sqrt(s * s - 16 * s + 80)) / 2
        lo, hi = 2.0, min(2 + s, 4 + s)
        print('   s = %.2f: y(s) = %.4f ; region (D5-GLOBAL on C2/C3) = %s ; DOUBLET-DEEPER on (%.4f, %.4f)'
              % (s, ys, '(2, %.4f)' % ys if ys > 2 else 'EMPTY', max(ys, 2), hi))
        for c3 in np.linspace(2.02, hi - 0.02, 4):
            cf = closed(c3, c3, -s)
            R = cf['Ku'] ** 2 / (4 * cf['Q'] * cf['du'])
            best, _, _ = direction_scan('C2', c3, c3, -s, 6000, rng)
            print('      c3 %.3f: R %.4f ; scan-min %+.6f vs -Q %+.6f (%s)'
                  % (c3, R, best, -cf['Q'], 'D5' if best >= -cf['Q'] - 1e-9 else 'deeper'))
    print('   parity off (c_Sp = 0): R = (4 - c3)/(8 - c3) < 1/3 on (2, 4): D5-GLOBAL on the whole ordered interval.')
    print('(total %.0f s)' % (time.time() - t0))


if __name__ == '__main__':
    main()
