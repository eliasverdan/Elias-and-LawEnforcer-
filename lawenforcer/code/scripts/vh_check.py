"""Test VH certificate: the volume Hessian against the kinetic routes (exact, standard library only).

Protocol: SR/RESULTS_2026-10-12_testVH_volume_hessian.md. EXPECTED_SHA is 'TO_BE_FROZEN' until the protocol is frozen;
until then only dry runs (VH_DRY=1: n = 3, records in notes/test_vh_2026-10-12/dry/) are allowed.
"""
import hashlib, json, os, sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.dirname(HERE)
PROTOCOL = os.path.join(SR, 'RESULTS_2026-10-12_testVH_volume_hessian.md')
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '54bcb0a39a604048ab41d86d6f24a81cb03d62e65bccfaa8be314ab64b0bfe51'
DRY = os.environ.get('VH_DRY') == '1'
if not DRY and EXPECTED_SHA == 'TO_BE_FROZEN':
    print('ABORT: EXPECTED_SHA is TO_BE_FROZEN: only dry runs (VH_DRY=1) are allowed')
    sys.exit(5)

NS = [3] if DRY else [3, 4, 5, 6, 7]
PS = [Fr(1, 2), Fr(1), Fr(1, 4), Fr(-1, 2)]
RS = [Fr(-1, 4), Fr(0), Fr(1, 8), Fr(1, 4), Fr(1, 2), Fr(1)]
ALPHAS = [Fr(1, 2), Fr(1), Fr(2), Fr(3)]
BETAS = [Fr(0), Fr(1, 4), Fr(1, 2), Fr(1)]
HALF = Fr(1, 2)

OUTDIR = os.path.join(SR, "studies/test_vh_2026-10-12/dry") if DRY else os.path.join(SR, 'results')
os.makedirs(OUTDIR, exist_ok=True)
RUN = 1
while os.path.exists(os.path.join(OUTDIR, 'vh_check_run%d_output.txt' % RUN)):
    RUN += 1
LOG = open(os.path.join(OUTDIR, 'vh_check_run%d_output.txt' % RUN), 'w', encoding='utf-8', newline='\n')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    LOG.write(s + '\n')
    LOG.flush()


# ---------------------------------------------------------------- exact algebra
def zeros(r, c):
    return [[Fr(0)] * c for _ in range(r)]


def eye(n):
    m = zeros(n, n)
    for i in range(n):
        m[i][i] = Fr(1)
    return m


def mul(a, b):
    bt = list(zip(*b))
    return [[sum((x * y for x, y in zip(r, c)), Fr(0)) for c in bt] for r in a]


def tr(a):
    return list(map(list, zip(*a)))


def trace(a):
    return sum((a[i][i] for i in range(len(a))), Fr(0))


def add(a, b, s=Fr(1)):
    return [[x + s * y for x, y in zip(r, t)] for r, t in zip(a, b)]


def scal(c, a):
    return [[c * x for x in r] for r in a]


def inv(a):
    n = len(a)
    m = [list(r) + e for r, e in zip(a, eye(n))]
    for c in range(n):
        p = next(r for r in range(c, n) if m[r][c] != 0)
        m[c], m[p] = m[p], m[c]
        pv = m[c][c]
        m[c] = [x / pv for x in m[c]]
        for r in range(n):
            if r != c and m[r][c] != 0:
                f = m[r][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return [row[n:] for row in m]


def det(a):
    m = [list(r) for r in a]
    n = len(m)
    d = Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if m[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            m[c], m[p] = m[p], m[c]
            d = -d
        d *= m[c][c]
        for r in range(c + 1, n):
            f = m[r][c] / m[c][c]
            if f:
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return d


def inertia(a):
    m = [list(r) for r in a]
    n = len(m)
    pos = neg = 0
    for k in range(n):
        idx = list(range(k, n))
        p = next((i for i in idx if m[i][i] != 0), None)
        if p is None:
            off = next(((i, j) for i in idx for j in idx if i < j and m[i][j] != 0), None)
            if off is None:
                break
            i, j = off
            for t in range(n):
                m[i][t] += m[j][t]
            for t in range(n):
                m[t][i] += m[t][j]
            p = i
        m[k], m[p] = m[p], m[k]
        for r in m:
            r[k], r[p] = r[p], r[k]
        pv = m[k][k]
        pos, neg = (pos + 1, neg) if pv > 0 else (pos, neg + 1)
        for i in range(k + 1, n):
            f = m[i][k] / pv
            if f:
                for t in range(n):
                    m[i][t] -= f * m[k][t]
                for t in range(n):
                    m[t][i] -= f * m[t][k]
    return pos, neg, n - pos - neg


def line_coeffs(phi0, H, n):
    """c0, c1, c2 of det(phi0 + eps H), exactly, by Lagrange interpolation at eps = 0..n."""
    xs = [Fr(i) for i in range(n + 1)]
    ys = [det(add(phi0, H, x)) for x in xs]
    # Newton divided differences -> monomial coefficients
    coef = list(ys)
    for j in range(1, n + 1):
        for i in range(n, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) / (xs[i] - xs[i - j])
    poly = [Fr(0)] * (n + 1)
    for i in range(n, -1, -1):           # Horner on Newton form
        new = [Fr(0)] * (n + 1)
        for d in range(n):
            new[d + 1] += poly[d]
            new[d] -= xs[i] * poly[d]
        new[0] += coef[i]
        poly = new
    return poly[0], poly[1], poly[2]


def pow_series(phi0, H, n, p):
    """(first, second) derivatives at eps = 0 of |det(phi0 + eps H)|^p, given |det phi0| = 1."""
    c0, c1, c2 = line_coeffs(phi0, H, n)
    assert abs(c0) == 1
    u1, u2 = c1 / c0, c2 / c0
    return p * u1, 2 * (p * u2 + p * (p - 1) / 2 * u1 * u1)


def hess(phi0, n, p, H, K):
    _, hhk = pow_series(phi0, add(H, K), n, p)
    _, hh = pow_series(phi0, H, n, p)
    _, kk = pow_series(phi0, K, n, p)
    return (hhk - hh - kk) / 2


def sym_units(n):
    out = []
    for i in range(n):
        for j in range(i, n):
            e = zeros(n, n)
            e[i][j] = Fr(1)
            e[j][i] = Fr(1)
            out.append(e)
    return out


def dewitt_fit(F, q, n):
    """Return (a, b) with F(h,k) = a tr(XY) + b trX trY on the unit basis, X = q^-1 h; or None."""
    Q = inv(q)
    U = sym_units(n)
    rows = []
    for i, h in enumerate(U):
        for k in U[i:]:
            X, Y = mul(Q, h), mul(Q, k)
            rows.append((trace(mul(X, Y)), trace(X) * trace(Y), F(h, k)))
    sol = None
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            a1, b1, f1 = rows[i]
            a2, b2, f2 = rows[j]
            dt = a1 * b2 - a2 * b1
            if dt != 0:
                sol = ((f1 * b2 - f2 * b1) / dt, (a1 * f2 - a2 * f1) / dt)
                break
        if sol:
            break
    if sol is None or any(t1 * sol[0] + t2 * sol[1] != f for t1, t2, f in rows):
        return None
    return sol


# ---------------------------------------------------------------- base points and vectors
def eta(n):
    m = eye(n)
    m[0][0] = Fr(-1)
    return m


def amat(n):
    vals = [Fr(1, 2), Fr(-1, 3), Fr(2, 5), Fr(-3, 7), Fr(1, 4), Fr(5, 6), Fr(-2, 9)]
    m = eye(n)
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            m[i][j] = vals[k % len(vals)]
            k += 1
    return m


def bases(n):
    A = amat(n)
    return {'q1': eta(n), 'q2': mul(mul(tr(A), eta(n)), A)}


def vec_h(n):
    m = zeros(n, n)
    for i in range(n):
        for j in range(i, n):
            m[i][j] = m[j][i] = Fr(i + 2 * j + 1, i + j + 2)
    return m


def vec_k(n):
    m = zeros(n, n)
    for i in range(n):
        for j in range(i, n):
            m[i][j] = m[j][i] = Fr((-1) ** (i + j) * (2 * i + j + 1), 3 + i)
    return m


def outer_sym(x, y):
    n = len(x)
    return [[x[i] * y[j] + x[j] * y[i] for j in range(n)] for i in range(n)]


def matvec(m, v):
    return [sum((m[i][j] * v[j] for j in range(len(v))), Fr(0)) for i in range(len(m))]


def dot(x, y):
    return sum((a * b for a, b in zip(x, y)), Fr(0))


# ---------------------------------------------------------------- main
def main():
    data = open(PROTOCOL, 'rb').read()
    nmark = data.count(MARKER)
    h = hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest() if nmark == 1 else None
    say('Test VH certificate, run %d (%s)' % (RUN, 'DRY' if DRY else 'REAL'))
    say('frozen_prefix_sha256 = %s ; EXPECTED_SHA = %s ; marker count = %d' % (h, EXPECTED_SHA, nmark))
    prefix_ok = h is not None and h == EXPECTED_SHA
    if not DRY and not prefix_ok:
        say('ABORT: frozen prefix hash differs from EXPECTED_SHA')
        sys.exit(2)
    rt_ok = sys.version_info[:2] == (3, 12) and 'codex-primary-runtime' in sys.executable.replace('\\', '/')
    script_sha = hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest()
    say('interpreter = %s %s ; runtime_ok = %s ; script_sha256 = %s' % (sys.executable, sys.version.split()[0], rt_ok,
                                                                       script_sha))
    res = {k: True for k in ['C0', 'C1', 'C2', 'C3', 'C4', 'C5a', 'C5b']}
    fails = []
    out = {}

    def fail(c, msg):
        res[c] = False
        fails.append('%s: %s' % (c, msg))
        say('  FAIL %s: %s' % (c, msg))

    if not DRY and not rt_ok:
        fail('C0', 'runtime')

    for n in NS:
        say('== n = %d ==' % n)
        o = out[n] = {}
        B = bases(n)
        hv, kv = vec_h(n), vec_k(n)
        # C0
        for name, q in B.items():
            if abs(det(q)) != 1 or inertia(q) != (n - 1, 1, 0):
                fail('C0', 'n=%d %s det %s inertia %s' % (n, name, det(q), inertia(q)))
        # C1
        for s in range(3):
            A = [[Fr((i * 3 + j * 5 + s) % 7 - 3, 1 + (i + j + s) % 4) + (1 if i == j else 0) for j in range(n)]
                 for i in range(n)]
            for name, q in B.items():
                if abs(det(mul(mul(tr(A), q), A))) != det(A) ** 2 * abs(det(q)):
                    fail('C1', 'n=%d weight s=%d %s' % (n, s, name))
        for name, q in B.items():
            if inertia(q)[:2] != (n - 1, 1):
                fail('C1', 'n=%d transitivity witness %s' % (n, name))
        # C2
        o['C2'] = {}
        for name, q in B.items():
            for p in PS:
                F = lambda x, y, q=q, p=p: hess(q, n, p, x, y)
                fit = dewitt_fit(F, q, n)
                lam = None if (fit is None or fit[0] == 0) else fit[1] / fit[0]
                ok = fit is not None and fit[0] == -p and lam == -p
                o['C2']['%s p=%s' % (name, p)] = None if fit is None else [str(fit[0]), str(lam)]
                if not ok:
                    fail('C2', 'n=%d %s p=%s fit %s' % (n, name, p, fit))
            say('  C2 %s: Hessian of |det g|^p = -p G_{-p} for p in %s : %s' % (
                name, [str(p) for p in PS], 'PASS' if res['C2'] else 'FAIL'))
        # C3
        o['C3'] = {}
        for name, q in B.items():
            Qi = inv(q)
            for r in RS:
                if 1 + n * r == 0:
                    continue
                p = 1 / (2 * (1 + n * r))
                dphi = lambda x, r=r, Qi=Qi, q=q: add(x, q, r * trace(mul(Qi, x)))
                F = lambda x, y, p=p, dphi=dphi, q=q: hess(q, n, p, dphi(x), dphi(y))
                fit = dewitt_fit(F, q, n)
                lam = None if (fit is None or fit[0] == 0) else fit[1] / fit[0]
                pred = 2 * r + n * r * r - (1 + n * r) / 2
                o['C3']['%s r=%s' % (name, r)] = None if lam is None else str(lam)
                if lam != pred:
                    fail('C3', 'n=%d %s r=%s lam %s pred %s' % (n, name, r, lam, pred))
                if (lam == -HALF) != (r == 0 or r == HALF - Fr(2, n)):
                    fail('C3', 'n=%d %s r=%s -1/2 set' % (n, name, r))
            say('  C3a %s: lam_eff(r) = %s' % (name, {str(r): o['C3'].get('%s r=%s' % (name, r)) for r in RS}))
            # (b) inverse variables
            psi0 = Qi
            dpsi = lambda x, Qi=Qi: scal(Fr(-1), mul(mul(Qi, x), Qi))
            F = lambda x, y, psi0=psi0, dpsi=dpsi: hess(psi0, n, Fr(-1, 2), dpsi(x), dpsi(y))
            fit = dewitt_fit(F, q, n)
            lam = None if (fit is None or fit[0] == 0) else fit[1] / fit[0]
            o['C3']['%s inverse' % name] = None if lam is None else str(lam)
            say('  C3b %s: inverse variables lam = %s' % (name, lam))
            if lam != HALF:
                fail('C3', 'n=%d %s inverse lam %s' % (n, name, lam))
            # (c) symmetric-space connection: nabla^2 f = D^2 f + Df(sym(h q^-1 k)), f = |det|^(1/2)
            p = HALF

            def nab(x, y, q=q, Qi=Qi):
                acc = scal(HALF, add(mul(mul(x, Qi), y), mul(mul(y, Qi), x)))
                d1, _ = pow_series(q, acc, n, p)
                return hess(q, n, p, x, y) + d1
            fit = dewitt_fit(nab, q, n)
            U = sym_units(n)
            gram = [[nab(a, b) for b in U] for a in U]
            pq = inertia(gram)
            o['C3']['%s symmetric-space' % name] = {'fit': None if fit is None else [str(fit[0]), str(fit[1])],
                                                    'inertia': list(pq)}
            say('  C3c %s: invariant-connection Hessian fit (a,b) = %s, inertia %s' % (name, fit, pq))
            if fit != (Fr(0), p * p) or pq[0] + pq[1] != 1:
                fail('C3', 'n=%d %s symmetric-space not rank one' % (n, name))
            # (d) vierbein g = e^T eta e at e0, f = |det e| (p = 1), symmetric gauge E(h) = 1/2 eta^-1 e0^-T h
            e0 = eye(n) if name == 'q1' else amat(n)
            Ei = inv(eta(n))
            e0iT = tr(inv(e0))
            Esym = lambda x: scal(HALF, mul(mul(Ei, e0iT), x))
            dg = lambda Em: add(mul(mul(tr(Em), eta(n)), e0), mul(mul(tr(e0), eta(n)), Em))
            if any(dg(Esym(x)) != x for x in (hv, kv)):
                fail('C3', 'n=%d %s vierbein map does not give dg = h' % (n, name))
            F = lambda x, y: hess(e0, n, Fr(1), Esym(x), Esym(y))
            fit = dewitt_fit(F, q, n)
            lam = None if (fit is None or fit[0] == 0) else fit[1] / fit[0]
            o['C3']['%s vierbein symmetric' % name] = None if lam is None else str(lam)
            Mu = zeros(n, n)
            Mu[0][1] = Fr(1)
            Elor = lambda x: add(Esym(x), mul(mul(Ei, add(mul(Mu, x), mul(x, tr(Mu)), Fr(-1))), e0))
            if any(dg(Elor(x)) != x for x in (hv, kv)):
                fail('C3', 'n=%d %s Lorentz part changes dg' % (n, name))
            fitL = dewitt_fit(lambda x, y: hess(e0, n, Fr(1), Elor(x), Elor(y)), q, n)
            o['C3']['%s vierbein Lorentz part in DeWitt family' % name] = fitL is not None
            say('  C3d %s: vierbein symmetric gauge lam = %s ; with Lorentz part in DeWitt family: %s' % (
                name, lam, fitL is not None))
            if lam != Fr(-1):
                fail('C3', 'n=%d %s vierbein lam %s' % (n, name, lam))
        # C4
        o['C4'] = {}
        q = B['q2']
        Qi = inv(q)
        for V in (Fr(1), Fr(-3, 2)):
            F = lambda x, y, V=V: V * hess(q, n, HALF, x, y)
            fit = dewitt_fit(F, q, n)
            if fit != (-V / 2, V / 4):
                fail('C4', 'n=%d V=%s fit %s' % (n, V, fit))
            o['C4']['V=%s' % V] = None if fit is None else [str(fit[0]), str(fit[1])]

        def vec_term(x, y, Avec):
            # mixed second derivative of sqrt|det g| g^{mn} A_m A_n at q, exactly
            # f(g) = |det g|^(1/2) * A.g^-1.A ; mixed derivative by polarisation of the line second derivative
            def line2(Hm):
                d1, d2 = pow_series(q, Hm, n, HALF)          # sqrt|det| derivatives (value 1 at q)
                a0 = dot(Avec, matvec(Qi, Avec))
                QH = mul(Qi, Hm)
                a1 = -dot(Avec, matvec(mul(QH, Qi), Avec))
                a2 = 2 * dot(Avec, matvec(mul(mul(QH, QH), Qi), Avec))
                return d2 * a0 + 2 * d1 * a1 + a2
            return (line2(add(x, y)) - line2(x) - line2(y)) / 2
        A0 = [Fr(0)] * n
        A1 = [Fr(1), Fr(1, 2)] + [Fr(0)] * (n - 2)
        z = all(vec_term(a, b, A0) == 0 for a in sym_units(n) for b in sym_units(n))
        nf = dewitt_fit(lambda x, y: vec_term(x, y, A1), q, n)
        o['C4']['vector A=0 zero'] = z
        o['C4']['vector A!=0 in DeWitt family'] = nf is not None
        if not z or nf is not None:
            fail('C4', 'n=%d vector term (zero %s, family %s)' % (n, z, nf))
        say('  C4: V sqrt|g| -> -(V/2) G_-1/2 ; vector term zero at A=0: %s ; DeWitt at A!=0: %s' % (z, nf is not None))
        # C5
        o['C5'] = {}
        for name, q in B.items():
            Qi = inv(q)

            def ks():
                base = [[Fr(1)] + [Fr(0)] * (n - 1), [Fr(0), Fr(1)] + [Fr(0)] * (n - 2),
                        [Fr(1), Fr(1)] + [Fr(0)] * (n - 2), [Fr(1, j + 1) for j in range(n)]]
                return base

            def Qf(k, x, y):
                kk = dot(k, matvec(Qi, k))
                ku = matvec(Qi, k)
                kx = matvec(tr(x), ku)
                ky = matvec(tr(y), ku)
                trx, try_ = trace(mul(Qi, x)), trace(mul(Qi, y))
                xy = trace(mul(mul(Qi, x), mul(Qi, y)))
                return (-HALF * kk * (xy - trx * try_) + dot(kx, matvec(Qi, ky))
                        - HALF * (dot(ku, matvec(x, ku)) * try_ + dot(ku, matvec(y, ku)) * trx))

            def Gam(k, x, beta):
                ku = matvec(Qi, k)
                kx = matvec(tr(x), ku)
                t = trace(mul(Qi, x))
                return [a - beta * t * b for a, b in zip(kx, k)]

            # (a) gauge invariance
            xis = [[Fr(j + 1, 2 + j) for j in range(n)], [Fr((-1) ** j, j + 1) for j in range(n)]]
            for k in ks():
                for xi in xis:
                    g = outer_sym(k, xi)
                    for x in (hv, kv) + tuple(sym_units(n)):
                        if Qf(k, x, g) != 0:
                            fail('C5a', 'n=%d %s k=%s' % (n, name, k))
            # (b) minimal-gauge grid
            minimal = []
            for al in ALPHAS:
                for be in BETAS:
                    lams = set()
                    okall = True
                    for k in ks():
                        kk = dot(k, matvec(Qi, k))
                        if kk == 0:
                            continue
                        T = lambda x, y, k=k, al=al, be=be: Qf(k, x, y) - dot(Gam(k, x, be),
                                                                               matvec(Qi, Gam(k, y, be))) / al
                        fit = dewitt_fit(T, q, n)
                        if fit is None:
                            okall = False
                            break
                        lams.add((fit[0] / kk, fit[1] / kk))
                    if okall and len(lams) == 1:
                        a, b = lams.pop()
                        minimal.append((str(al), str(be), str(b / a) if a != 0 else 'degenerate'))
            o['C5'][name] = minimal
            say('  C5b %s: minimal (alpha, beta, lambda) = %s' % (name, minimal))
            if minimal != [('1', '1/2', '-1/2')]:
                fail('C5b', 'n=%d %s minimal set %s' % (n, name, minimal))

    if not res['C0'] or not res['C1'] or not res['C5a']:
        exit_ = 'INVALID'
    elif not res['C2'] or not res['C5b']:
        exit_ = 'EXIT X'
    elif res['C3'] and res['C4']:
        exit_ = 'EXIT V'
    else:
        exit_ = 'EXIT X'
    titles = {'EXIT V': 'VOLUME ROUTE NEEDS EXACTLY ONE CHOICE, AND THE DECLARED PREMISE P-ONT FIXES IT',
              'EXIT X': 'FAILS AS STATED', 'INVALID': 'INVALID'}
    say('checks: ' + ' '.join('%s %s' % (k, 'PASS' if v else 'FAIL') for k, v in res.items()))
    say('VERDICT: %s -- %s%s' % (exit_, titles[exit_], ' (DRY RUN: not a verdict)' if DRY else ''))
    rec = dict(run=RUN, dry=DRY, frozen_prefix_sha256=h, expected_sha=EXPECTED_SHA, script_sha256=script_sha,
               interpreter=sys.executable, python=sys.version.split()[0], ns=NS, checks=res, failures=fails,
               detail={str(k): v for k, v in out.items()}, verdict=exit_, verdict_title=titles[exit_])
    with open(os.path.join(OUTDIR, 'vh_check_run%d.json' % RUN), 'w', encoding='utf-8', newline='\n') as f:
        json.dump(rec, f, indent=1, default=str)
    LOG.close()


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:                      # rule 3: a crash is INVALID; the log is kept
        import traceback
        say('EXCEPTION: ' + repr(exc))
        say(traceback.format_exc())
        say('VERDICT: INVALID -- INVALID (exception)')
        LOG.close()
        sys.exit(3)
