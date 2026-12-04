"""gap2_cone.py -- OA gap sweep, Part 2: a (1,1,3)-only exchange on the cone, with the bidoublet (depth, global minimum).
Protocol: ../PROTOCOL.txt sec. 2 (sha256 in ../FREEZE.txt; checked at start). Run from this folder:
    python gap2_cone.py > gap2_cone_output.txt          controls, then the 72 configurations
    python gap2_cone.py --controls-only                 controls only (the pre-freeze run)
The potential is DR's depth_core.py (notes/boson_channel_tests_2026-10-31/depth/), loaded read-only, b = 1:
V4 = sum_r (b - c_r) |Pi_r P|^2, P = M^dag M, M = [[0, O(phi)], [O(phi)^T, Y]], O = (1_4 (x) F(phi))/sqrt(8).
Y lies on a cone: C1 composite(X) = colour swap of x x^T; C2 x x^T; C3 x = c (x) r (product). x = vec X, index 2a+s.
phi is the bidoublet in depth_core's normalisation. Tuned V = -2Q|Y|^2 - Ku|phi|^2 + V4 (SU16's tuning class), so
rho* = 1, V(D5) = -Q and the up-type doublet is massless at D5.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'
import sys
sys.dont_write_bytecode = True
import hashlib
import importlib.util
import pathlib
import time

import numpy as np
from scipy.optimize import minimize

HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'PROTOCOL.txt'
PROTO_SHA = 'b5ea85cd291b7666c1bd05b18f6cec1d42f5cb988399de5a4650d627c6f04e66'   # FREEZE.txt
DC_PATH = HERE.parents[1] / 'boson_channel_tests_2026-10-31' / 'depth' / 'depth_core.py'


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def startup(controls_only):
    h = sha(PROTO) if PROTO.exists() else None
    print('protocol sha256 =', h)
    if not controls_only and (PROTO_SHA is None or h != PROTO_SHA):
        print('ABORT: PROTOCOL.txt hash differs from the frozen hash', PROTO_SHA)
        sys.exit(2)
    print('script sha256 =', sha(__file__))
    print('depth_core sha256 =', sha(DC_PATH))


_spec = importlib.util.spec_from_file_location('depth_core', DC_PATH)
dc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dc)

SQ8 = np.sqrt(8.0)
I_D5 = 2*3 + 0            # colour 4 (lepton), s = 0 (nu_R): depth_core.idx(3, 0)
IU, ID = 0, 6             # phi coordinates of the neutral up-type and down-type components (depth_core XU, XD)
NPAR = {'C1': 16, 'C2': 16, 'C3': 12}
TOL_W, TOL_B, TOL_G = 1e-9, 1e-9, 1e-7
MINOPT = {'maxiter': 4000, 'ftol': 1e-14, 'gtol': 1e-10}
N_DMIN, N_BOUND, N_WIN, N_GLOB = 60, 300, 100, 300      # random starts (plus seeds), PROTOCOL sec. 2.5


# ---------------------------------------------------------------- potential on (Y, phi)
def Fof(phi):
    return (phi[0::2] + 1j*phi[1::2]).reshape(2, 2)


def Mof(Y, phi):
    O = np.kron(np.eye(4), Fof(phi))/SQ8
    M = np.zeros((16, 16), complex)
    M[:8, 8:] = O
    M[8:, :8] = O.T
    M[8:, 8:] = Y
    return M


def V4G(Y, phi, w):
    """V4 and its gradient data: dV4 = 4 Re sum conj(GY) dY + gphi . dphi."""
    M = Mof(Y, phi)
    P = M.conj().T @ M
    W = dc.Wmap(P, w)
    v = np.real(np.vdot(P, W))
    G = M @ W
    HO = G[:8, 8:].conj() + G[8:, :8].conj().T
    K = np.einsum('awar->wr', HO.reshape(4, 2, 4, 2))/SQ8
    gphi = np.empty(8)
    gphi[0::2] = 4*K.real.ravel()
    gphi[1::2] = -4*K.imag.ravel()
    return v, G[8:, 8:], gphi


# ---------------------------------------------------------------- cones
def swap(Z):
    return Z.reshape(4, 2, 4, 2).transpose(2, 1, 0, 3).reshape(8, 8)


def xof(cone, p):
    if cone == 'C3':
        return np.kron(p[0:4] + 1j*p[4:8], p[8:10] + 1j*p[10:12])
    return p[0:8] + 1j*p[8:16]


def Yof(cone, x):
    Z = np.outer(x, x)
    return swap(Z) if cone == 'C1' else Z


def chain(cone, p, x, GY):
    """Parameter gradient from dV = 4 Re sum conj(GY) dY."""
    Gt = swap(GY) if cone == 'C1' else GY
    A = Gt.conj() @ x + Gt.conj().T @ x          # dV = 4 Re sum_i A_i dx_i
    if cone == 'C3':
        c, r = p[0:4] + 1j*p[4:8], p[8:10] + 1j*p[10:12]
        A2 = A.reshape(4, 2)
        Bc, Br = A2 @ r, c @ A2
        return np.concatenate([4*Bc.real, -4*Bc.imag, 4*Br.real, -4*Br.imag])
    return np.concatenate([4*A.real, -4*A.imag])


def delta_of(x):
    X = x.reshape(4, 2)
    t = np.vdot(x, x).real
    return float(np.real(np.linalg.det(X.conj().T @ X))/t**2) if t > 1e-30 else float('nan')


# ---------------------------------------------------------------- objectives
def f_tuned(q, cone, w, Q, Ku):
    n = NPAR[cone]
    p, phi = q[:n], q[n:]
    x = xof(cone, p)
    Y = Yof(cone, x)
    v, GY, gphi = V4G(Y, phi, w)
    val = v - 2*Q*np.vdot(Y, Y).real - Ku*(phi @ phi)
    return val, np.concatenate([chain(cone, p, x, GY - Q*Y), gphi - 2*Ku*phi])


def f_quart(q, cone, w):
    """V4/(|Y|^2 + |phi|^2)^2 on cone x phi (scale invariant)."""
    n = NPAR[cone]
    p, phi = q[:n], q[n:]
    x = xof(cone, p)
    Y = Yof(cone, x)
    v, GY, gphi = V4G(Y, phi, w)
    N = np.vdot(Y, Y).real + phi @ phi
    return v/N**2, np.concatenate([chain(cone, p, x, GY/N**2 - v*Y/N**3), gphi/N**2 - 4*v*phi/N**3])


def f_win(p, cone, w):
    """V4(Y, 0)/|Y|^4 on the cone."""
    x = xof(cone, p)
    Y = Yof(cone, x)
    v, GY, _ = V4G(Y, np.zeros(8), w)
    N = np.vdot(Y, Y).real
    return v/N**2, chain(cone, p, x, GY/N**2 - v*Y/N**3)


def f_phi(phi, w):
    """V4(0, phi)/|phi|^4."""
    v, _, g = V4G(np.zeros((8, 8), complex), phi, w)
    N = phi @ phi
    return v/N**2, g/N**2 - 4*v*phi/N**3


def lbfgs(fun, q0, args):
    return minimize(fun, q0, args=args, jac=True, method='L-BFGS-B', options=MINOPT)


# ---------------------------------------------------------------- D5 data
def unit(i, n=8):
    e = np.zeros(n)
    e[i] = 1.0
    return e


def YD5():
    Y = np.zeros((8, 8), complex)
    Y[I_D5, I_D5] = 1.0
    return Y


def pD5(cone):
    p = np.zeros(NPAR[cone])
    if cone == 'C3':
        p[3] = 1.0          # c = e_4 (colour index 3)
        p[8] = 1.0          # r = e_1 (s = 0)
    else:
        p[I_D5] = 1.0
    return p


def d5_data(w):
    Y, z = YD5(), np.zeros(8)
    Q = V4G(Y, z, w)[0]
    out = {'Q': Q}
    for nm, i in (('u', IU), ('d', ID)):
        d = V4G(np.zeros((8, 8), complex), unit(i), w)[0]
        out['K' + nm] = V4G(Y, unit(i), w)[0] - Q - d
        out['d' + nm] = d
    phu = np.zeros(8)
    phu[IU] = phu[ID] = 1/np.sqrt(2)            # F = 1_2/sqrt(2): a unitary bidoublet direction
    out['dunit'] = V4G(np.zeros((8, 8), complex), phu, w)[0]
    return out


def closed_forms(c3, cL3, cSp):
    return {'Q': 1 - c3/8 - cSp/16, 'Ku': 0.5 - c3/8 - cSp/8, 'Kd': c3/8 - cSp/8,
            'du': 0.125 - (cL3 + c3)/32 - cSp/16, 'dd': 0.125 - (cL3 + c3)/32 - cSp/16, 'dunit': (1 - cSp)/16}


def phi_hessian(w, eps=1e-6):
    Y = YD5()
    H = np.zeros((8, 8))
    for j in range(8):
        H[:, j] = (V4G(Y, eps*unit(j), w)[2] - V4G(Y, -eps*unit(j), w)[2])/(2*eps)
    return (H + H.T)/2


# ---------------------------------------------------------------- multi-start pieces
def rand_p(cone, rng, ysize):
    """Random cone parameters with |Y| = |x|^2 = ysize."""
    p = rng.standard_normal(NPAR[cone])
    s = np.sqrt(ysize)/np.linalg.norm(xof(cone, p))
    if cone == 'C3':
        p[0:8] *= s
    else:
        p *= s
    return p


def rand_phi(rng, size):
    v = rng.standard_normal(8)
    return v*size/np.linalg.norm(v)


def d_min(w, rng):
    best = np.inf
    starts = [unit(IU), unit(ID), (unit(IU) + unit(ID))/np.sqrt(2)] + [rand_phi(rng, 1.0) for _ in range(N_DMIN)]
    for s in starts:
        r = lbfgs(f_phi, s, (w,))
        best = min(best, r.fun)
    return best


def q_min(cone, w, rng):
    n = NPAR[cone]
    seeds = [np.concatenate([pD5(cone), np.zeros(8)]), np.concatenate([0.01*rand_p(cone, rng, 1.0), unit(IU)]),
             np.concatenate([pD5(cone), unit(IU)]), np.concatenate([pD5(cone), unit(ID)])]
    starts = seeds + [np.concatenate([rand_p(cone, rng, rng.uniform(0.05, 1.0)), rand_phi(rng, rng.uniform(0, 1))])
                      for _ in range(N_BOUND)]
    best, arg = np.inf, None
    for s in starts:
        r = lbfgs(f_quart, s, (cone, w))
        if r.fun < best:
            best, arg = r.fun, r.x
    return best, arg, n


def w_min(cone, w, rng):
    starts = [pD5(cone) + 0.01*rng.standard_normal(NPAR[cone])] + [rand_p(cone, rng, 1.0) for _ in range(N_WIN)]
    best, arg = np.inf, None
    for s in starts:
        r = lbfgs(f_win, s, (cone, w))
        if r.fun < best:
            best, arg = r.fun, r.x
    return best, delta_of(xof(cone, arg))


def global_min(cone, w, Q, Ku, dmin, rng, nstarts=N_GLOB):
    n = NPAR[cone]
    pdbl = np.sqrt(max(Ku, 0)/(2*dmin)) if dmin > 0 else 1.0
    noise = lambda k: 0.05*rng.standard_normal(k)
    seeds = [np.concatenate([pD5(cone) + noise(n), noise(8)]),
             np.concatenate([noise(n), pdbl*unit(IU) + noise(8)]),
             np.concatenate([np.sqrt(0.7)*pD5(cone) + noise(n), 0.7*pdbl*unit(IU) + noise(8)]),
             np.concatenate([pD5(cone) + noise(n), pdbl*unit(ID) + noise(8)])]
    starts = seeds + [np.concatenate([rand_p(cone, rng, rng.uniform(0.02, 1.6)),
                                      rand_phi(rng, rng.uniform(0, 1.5*pdbl + 0.5))]) for _ in range(nstarts)]
    best, arg = np.inf, None
    for s in starts:
        r = lbfgs(f_tuned, s, (cone, w, Q, Ku))
        if r.fun < best:
            best, arg = r.fun, r.x
    x = xof(cone, arg[:n])
    Y = Yof(cone, x)
    return best, {'Y2': float(np.vdot(Y, Y).real), 'delta': delta_of(x), 'phi2': float(arg[n:] @ arg[n:]),
                  'phi': np.round(arg[n:], 4).tolist()}


# ---------------------------------------------------------------- one configuration
def couplings(c3, cL3, cSp):
    return {'R3': c3, 'L3': cL3, 'Sp': cSp}


def run_config(cone, c3, cL3, cSp, rng):
    c = couplings(c3, cL3, cSp)
    w = dc.weights(c)
    out = {'cone': cone, 'c3': c3, 'cL3': cL3, 'cSp': cSp}
    dd = d5_data(w)
    cf = closed_forms(c3, cL3, cSp)
    out.update(dd)
    out['cf_dev'] = max(abs(dd[k] - cf[k]) for k in cf)
    Q, Ku, Kd = dd['Q'], dd['Ku'], dd['Kd']
    ev = np.linalg.eigvalsh(phi_hessian(w))
    out['hess_min'] = ev[0]
    out['ORDER'] = bool(0 < Ku < Kd and abs(ev[0] - 2*Ku) < 1e-7)
    out['dmin'] = d_min(w, rng)
    out['dmin_dev'] = out['dmin'] - min(dd['du'], dd['dunit'])
    out['qmin'], qarg, n = q_min(cone, w, rng)
    out['BOUNDED'] = bool(out['qmin'] > TOL_B and Q > 0 and out['dmin'] > 0)
    out['wmin'], out['wdelta'] = w_min(cone, w, rng)
    out['WINDOW'] = bool(out['wmin'] >= Q - TOL_W)
    if Ku > 0 and Q > 0 and out['dmin'] > 0:
        out['R'] = Ku**2/(4*Q*out['dmin'])
        out['DEPTH'] = bool(out['R'] < 1)
    else:
        out['R'], out['DEPTH'] = None, False
    if out['ORDER'] and out['BOUNDED']:
        vb, info = global_min(cone, w, Q, Ku, out['dmin'], rng)
        out['Vbest'], out['ginfo'] = vb, info
        out['GLOBAL'] = bool(vb >= -Q - TOL_G)
    else:
        out['Vbest'], out['ginfo'], out['GLOBAL'] = None, None, False
    status = 'D5-GLOBAL'
    for key, fail in (('ORDER', 'ORDER-FAIL'), ('BOUNDED', 'UNBOUNDED'), ('WINDOW', 'WINDOW-FAIL'),
                      ('DEPTH', 'DOUBLET-DEEPER'), ('GLOBAL', 'OTHER-DEEPER')):
        if not out[key]:
            status = fail
            break
    out['status'] = status
    return out


def fmt(v, nd=6):
    if v is None:
        return 'None'
    if isinstance(v, (bool, np.bool_)):
        return 'T' if v else 'F'
    return ('%+.' + str(nd) + 'f') % v


def print_config(i, o):
    print('%2d %-2s c3=%-5g cL3=%-5g cSp=%-3g | Q %s Ku %s Kd %s du %s dunit %s cf_dev %.1e | ORDER %s hess_min %s'
          % (i, o['cone'], o['c3'], o['cL3'], o['cSp'], fmt(o['Q'], 5), fmt(o['Ku'], 5), fmt(o['Kd'], 5),
             fmt(o['du'], 5), fmt(o['dunit'], 5), o['cf_dev'], fmt(o['ORDER']), fmt(o['hess_min'], 5)))
    print('   dmin %s (dev %.1e) | qmin %s BOUNDED %s | wmin %s (delta %.4f) WINDOW %s | R %s DEPTH %s'
          % (fmt(o['dmin']), o['dmin_dev'], fmt(o['qmin'], 8), fmt(o['BOUNDED']), fmt(o['wmin'], 8), o['wdelta'],
             fmt(o['WINDOW']), fmt(o['R']), fmt(o['DEPTH'])))
    if o['Vbest'] is not None:
        print('   Vbest %s vs -Q %s | GLOBAL %s | minimiser %s' % (fmt(o['Vbest'], 9), fmt(-o['Q'], 9), fmt(o['GLOBAL']),
                                                                 o['ginfo']))
    print('   STATUS', o['status'])


# ---------------------------------------------------------------- controls
def grad_check(rng):
    worst = 0.0
    w = dc.weights(couplings(3.0, 1.0, -2.0))
    for cone in ('C1', 'C2', 'C3'):
        n = NPAR[cone]
        for _ in range(5):
            q = np.concatenate([rand_p(cone, rng, 0.8), rand_phi(rng, 0.7)])
            for fun, args, z in ((f_tuned, (cone, w, 0.7, 0.3), q), (f_quart, (cone, w), q), (f_win, (cone, w), q[:n]),
                                 (f_phi, (w,), q[n:])):
                v, g = fun(z, *args)
                h = 1e-6
                gn = np.array([(fun(z + h*unit(k, len(z)), *args)[0] - fun(z - h*unit(k, len(z)), *args)[0])/(2*h)
                               for k in range(len(z))])
                worst = max(worst, np.max(np.abs(g - gn))/max(1.0, np.max(np.abs(gn))))
    return worst


def controls(rng):
    print('CONTROLS')
    ok = True
    # K-B1
    dev = 0.0
    for (c3, cL3, cSp) in ((1.0, 0, 0), (3.0, 0, 0), (3.0, 3.0, 0), (2.5, 2.5, -4.0)):
        w = dc.weights(couplings(c3, cL3, cSp))
        a, b, cf = d5_data(w), dc.coeffs(w), closed_forms(c3, cL3, cSp)
        dev = max(dev, max(abs(a[k] - b[k]) for k in b), max(abs(a[k] - cf[k]) for k in cf))
    k1 = dev < 1e-10
    print('[%s] K-B1 D5 data equal depth_core.coeffs and the closed forms (max dev %.1e)' % ('PASS' if k1 else 'FAIL', dev))
    ok &= k1
    # K-B2
    dev = 0.0
    for _ in range(5):
        x = rng.standard_normal(8) + 1j*rng.standard_normal(8)
        x /= np.linalg.norm(x)
        X = x.reshape(4, 2)
        Y2, Y1 = Yof('C2', x), Yof('C1', x)
        comp = np.array([[X[J, a]*X[I, b] for J in range(4) for b in range(2)] for I in range(4) for a in range(2)])
        dl = delta_of(x)
        G1, G2 = Y1 @ Y1.conj().T, Y2 @ Y2.conj().T
        p3 = lambda G: dc._split8(G)[2]
        dev = max(dev, np.max(np.abs(Y1 - comp)), abs(np.vdot(Y1, Y1).real - 1), abs(np.vdot(Y2, Y2).real - 1),
                  abs(np.trace(G1 @ G1).real - (1 - 2*dl)**2), abs(np.trace(G2 @ G2).real - 1),
                  abs(np.vdot(p3(G1), p3(G1)).real - (0.5 - 2*dl)/4), abs(np.vdot(p3(G2), p3(G2)).real - (0.5 - 2*dl)/4),
                  max(0.0, -dl), max(0.0, dl - 0.25))
    k2 = dev < 1e-12
    print('[%s] K-B2 cone identities (TJ composite(X) entrywise; |Y| = |x|^2; Tr G^2; |G_(1,3)|^2) max dev %.1e'
          % ('PASS' if k2 else 'FAIL', dev))
    ok &= k2
    # K-B4
    gdev = grad_check(rng)
    k4 = gdev < 1e-5
    print('[%s] K-B4 analytic gradients vs central differences, max relative dev %.1e' % ('PASS' if k4 else 'FAIL', gdev))
    ok &= k4
    # K-B3 (a): uniform su(16), kappa = 1.03, on C2: doublet deeper; the minimiser must reach it
    t0 = time.time()
    c = {k: 1.03 for k in dc.CH if k != 'Sp'}
    c['Sp'] = 0.0
    w = dc.weights(c)
    dd = d5_data(w)
    dm = d_min(w, rng)
    R = dd['Ku']**2/(4*dd['Q']*dm)
    Vd = -dd['Ku']**2/(4*dm)
    vb, info = global_min('C2', w, dd['Q'], dd['Ku'], dm, rng, nstarts=60)
    k3a = abs(R - 1.552202436738522) < 1e-9 and Vd < -dd['Q'] and vb <= Vd + TOL_G
    print('[%s] K-B3a uniform su(16) kappa = 1.03 on C2: ratio %.9f (record 1.552202437); V_doublet %.9f < -Q %.9f;'
          ' multi-start best %.9f (%.0f s)' % ('PASS' if k3a else 'FAIL', R, Vd, -dd['Q'], vb, time.time() - t0))
    ok &= k3a
    # K-B3 (b): the record's L-R example (kappa = 1.03, X10 and X6 + 0.30): D5 is the linear-arena global minimum
    t0 = time.time()
    c = {k: 1.03 for k in dc.CH if k != 'Sp'}
    c['Sp'] = 0.0
    c['X10'] += 0.30
    c['X6'] += 0.30
    w = dc.weights(c)
    dd = d5_data(w)
    dm = d_min(w, rng)
    R = dd['Ku']**2/(4*dd['Q']*dm)
    vb, info = global_min('C2', w, dd['Q'], dd['Ku'], dm, rng, nstarts=60)
    k3b = abs(R - 0.18013120899718868) < 1e-9 and abs(vb + dd['Q']) < TOL_G
    print('[%s] K-B3b L-R example (dc = 0.30) on C2: ratio %.9f (record 0.180131209); multi-start best %.9f = -Q %.9f'
          ' (%.0f s)' % ('PASS' if k3b else 'FAIL', R, vb, -dd['Q'], time.time() - t0))
    ok &= k3b
    return ok


# ---------------------------------------------------------------- the grid
def grid():
    out = []
    for cone in ('C1', 'C2', 'C3'):
        for c3 in (1.0, 2.25, 2.5, 3.0, 3.5, 3.75):
            out.append((cone, c3, 0.0, 0.0))
            for cSp in (0.0, -2.0, -4.0):
                out.append((cone, c3, c3, cSp))
    return out


def main():
    controls_only = '--controls-only' in sys.argv
    startup(controls_only)
    rng = np.random.default_rng(20261102)
    if not controls(rng):
        print('VERDICT: GAP2-ERROR (a control failed)')
        return
    if controls_only:
        print('(controls only; the test configurations were not run)')
        return
    print()
    print('TEST: %d configurations (cone, c3, c_L3, c_Sp); status order ORDER, BOUNDED, WINDOW, DEPTH, GLOBAL'
          % len(grid()))
    res = []
    t0 = time.time()
    for i, (cone, c3, cL3, cSp) in enumerate(grid()):
        o = run_config(cone, c3, cL3, cSp, np.random.default_rng(20261102 + i))
        res.append(o)
        print_config(i, o)
        sys.stdout.flush()
    print('(test time %.0f s)' % (time.time() - t0))
    print()
    print('SUMMARY')
    for cone in ('C1', 'C2', 'C3'):
        for lab, sel in (('parity off', lambda o: o['cL3'] == 0),
                         ('parity on, c_Sp = 0', lambda o: o['cL3'] != 0 and o['cSp'] == 0),
                         ('parity on, c_Sp = -2', lambda o: o['cL3'] != 0 and o['cSp'] == -2),
                         ('parity on, c_Sp = -4', lambda o: o['cL3'] != 0 and o['cSp'] == -4)):
            row = [o for o in res if o['cone'] == cone and sel(o)]
            print('  %s %-22s %s' % (cone, lab, '  '.join('%g:%s' % (o['c3'], o['status']) for o in row)))
    adm = [o for o in res if o['cone'] in ('C2', 'C3') and o['status'] == 'D5-GLOBAL']
    par = [o for o in adm if o['cL3'] != 0 and o['cSp'] == 0]
    binding = [o for o in res if o['status'] == 'DOUBLET-DEEPER']
    print('  D5-GLOBAL on C2 or C3:', len(adm), '; with parity on and c_Sp = 0:', len(par))
    print('  depth the first failure (DOUBLET-DEEPER) in:', ['%s c3=%g cL3=%g cSp=%g' % (o['cone'], o['c3'], o['cL3'],
                                                                                         o['cSp']) for o in binding])
    if par:
        verdict = 'GAP2-PARITY-REGION'
    elif adm:
        verdict = 'GAP2-EXTRA-INPUT-REGION'
    else:
        verdict = 'GAP2-NO-REGION'
    print('VERDICT:', verdict)


if __name__ == '__main__':
    main()
