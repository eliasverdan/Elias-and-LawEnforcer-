"""Test DH certificate: the Dirac/HKT reduction of the DeWitt fibre metric (exact, standard library only).

Protocol: SR/RESULTS_2026-10-12_testDH_dirac_hkt_lambda.md. EXPECTED_SHA below is 'TO_BE_FROZEN' until the protocol is
frozen; until then only dry runs (DH_DRY=1: n = 3, rest observer, records in notes/test_dh_2026-10-12/dry/) are allowed.
"""
import hashlib, json, os, sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.dirname(HERE)
PROTOCOL = os.path.join(SR, 'RESULTS_2026-10-12_testDH_dirac_hkt_lambda.md')
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '341e8f68c60635337fa09d7f889012df663ffb8ec0919b76f1d10f79e793b09a'
DRY = os.environ.get('DH_DRY') == '1'

NS = [3] if DRY else [3, 4, 5, 6, 7]
CASES = ['O1'] if DRY else ['O1', 'O2', 'O3', 'O4']
LAMS = [Fr(x) for x in ['-3', '-2', '-3/2', '-5/4', '-4/5', '-3/4', '-2/3', '-3/5', '-1/2', '-2/5', '-1/3', '-1/4',
                        '-1/5', '-1/6', '-1/8', '0', '1/7', '1/2', '1', '2', '5']]
HALF = Fr(-1, 2)

# ---------------------------------------------------------------- records
if not DRY and EXPECTED_SHA == 'TO_BE_FROZEN':
    print('ABORT: EXPECTED_SHA is TO_BE_FROZEN: only dry runs (DH_DRY=1) are allowed')
    sys.exit(5)
OUTDIR = os.path.join(SR, "studies/test_dh_2026-10-12/dry") if DRY else os.path.join(SR, 'results')
os.makedirs(OUTDIR, exist_ok=True)
RUN = 1
while os.path.exists(os.path.join(OUTDIR, 'dh_check_run%d_output.txt' % RUN)):
    RUN += 1
LOG = open(os.path.join(OUTDIR, 'dh_check_run%d_output.txt' % RUN), 'w', encoding='utf-8', newline='\n')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    LOG.write(s + '\n')
    LOG.flush()


def abort(msg, code):
    say('ABORT: ' + msg)
    LOG.close()
    sys.exit(code)


# ---------------------------------------------------------------- exact linear algebra
def zeros(r, c):
    return [[Fr(0)] * c for _ in range(r)]


def eye(n):
    m = zeros(n, n)
    for i in range(n):
        m[i][i] = Fr(1)
    return m


def mul(a, b):
    bt = list(zip(*b))
    return [[sum((x * y for x, y in zip(row, col)), Fr(0)) for col in bt] for row in a]


def tr(a):
    return list(map(list, zip(*a)))


def trace(a):
    return sum((a[i][i] for i in range(len(a))), Fr(0))


def inv(a):
    n = len(a)
    m = [list(r) + e for r, e in zip(a, eye(n))]
    for c in range(n):
        p = next((r for r in range(c, n) if m[r][c] != 0), None)
        if p is None:
            raise ZeroDivisionError('singular')
        m[c], m[p] = m[p], m[c]
        pv = m[c][c]
        m[c] = [x / pv for x in m[c]]
        for r in range(n):
            if r != c and m[r][c] != 0:
                f = m[r][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return [row[n:] for row in m]


def sub(a, b):
    return [[x - y for x, y in zip(r, s)] for r, s in zip(a, b)]


def block(m, rows, cols):
    return [[m[i][j] for j in cols] for i in rows]


def inertia(a):
    """(p, q, z) of a symmetric Fraction matrix by congruence."""
    m = [list(r) for r in a]
    n = len(m)
    pos = neg = 0
    k = 0
    while k < n:
        idx = list(range(k, n))
        p = next((i for i in idx if m[i][i] != 0), None)
        if p is None:
            off = next(((i, j) for i in idx for j in idx if i < j and m[i][j] != 0), None)
            if off is None:
                break
            i, j = off
            for t in range(n):           # row/col i += row/col j
                m[i][t] += m[j][t]
            for t in range(n):
                m[t][i] += m[t][j]
            p = i
        m[k], m[p] = m[p], m[k]
        for r in m:
            r[k], r[p] = r[p], r[k]
        pv = m[k][k]
        if pv > 0:
            pos += 1
        else:
            neg += 1
        for i in range(k + 1, n):
            f = m[i][k] / pv
            if f:
                for t in range(n):
                    m[i][t] -= f * m[k][t]
                for t in range(n):
                    m[t][i] -= f * m[t][k]
        k += 1
    return pos, neg, n - pos - neg


def sym_units(d):
    out = []
    for i in range(d):
        for j in range(i, d):
            e = zeros(d, d)
            e[i][j] = Fr(1)
            e[j][i] = Fr(1)
            out.append(e)
    return out


def outer_sym(x, y):
    n = len(x)
    return [[x[i] * y[j] + y[i] * x[j] for j in range(n)] for i in range(n)]


def pair(p, h):
    return sum((p[i][j] * h[i][j] for i in range(len(p)) for j in range(len(p))), Fr(0))


# ---------------------------------------------------------------- frames
def eta(n):
    m = eye(n)
    m[0][0] = Fr(-1)
    return m


def boost(n, ax, g, gb):
    m = eye(n)
    m[0][0] = g
    m[ax][ax] = g
    m[0][ax] = gb
    m[ax][0] = gb
    return m


def rot(n, a, b, c, s):
    m = eye(n)
    m[a][a] = c
    m[b][b] = c
    m[a][b] = -s
    m[b][a] = s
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


def case(n, name):
    A = eye(n)
    L = eye(n)
    if name in ('O2', 'O3', 'O4'):
        L = boost(n, 1, Fr(5, 3), Fr(4, 3))
    if name in ('O3', 'O4'):
        L = mul(mul(L, rot(n, 1, 2, Fr(3, 5), Fr(4, 5))), boost(n, 2, Fr(13, 12), Fr(5, 12)))
    if name == 'O4':
        A = amat(n)
    q = mul(mul(tr(A), eta(n)), A)
    E = mul(inv(A), L)                       # columns e_mu
    cols = [[E[i][mu] for i in range(n)] for mu in range(n)]
    return A, L, q, cols


def matvec(m, v):
    return [sum((m[i][j] * v[j] for j in range(len(v))), Fr(0)) for i in range(len(m))]


# ---------------------------------------------------------------- the forms
def G(Q, lam, h, k):
    Qh = mul(Q, h)
    Qk = mul(Q, k)
    return trace(mul(Qh, Qk)) + lam * trace(Qh) * trace(Qk)


def gram(Q, lam, basis):
    return [[G(Q, lam, a, b) for b in basis] for a in basis]


def I(n, lam):
    return -lam / (1 + n * lam)


def model(d, coef):
    U = sym_units(d)
    return [[trace(mul(a, b)) + coef * trace(a) * trace(b) for b in U] for a in U]


# ---------------------------------------------------------------- main
def main():
    data = open(PROTOCOL, 'rb').read()
    nmark = data.count(MARKER)
    h = hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest() if nmark == 1 else None
    say('Test DH certificate, run %d (%s)' % (RUN, 'DRY' if DRY else 'REAL'))
    say('frozen_prefix_sha256 = %s ; EXPECTED_SHA = %s ; marker count = %d' % (h, EXPECTED_SHA, nmark))
    if not DRY and EXPECTED_SHA == 'TO_BE_FROZEN':
        abort('EXPECTED_SHA is TO_BE_FROZEN: only dry runs (DH_DRY=1) are allowed', 5)
    prefix_ok = h is not None and h == EXPECTED_SHA
    if not DRY and not prefix_ok:
        abort('frozen prefix hash differs from EXPECTED_SHA', 2)
    rt_ok = sys.version_info[:2] == (3, 12) and 'codex-primary-runtime' in sys.executable.replace('\\', '/')
    say('interpreter = %s %s ; runtime_ok = %s' % (sys.executable, sys.version.split()[0], rt_ok))
    script_sha = hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest()
    say('script_sha256 = %s' % script_sha)

    res = {k: True for k in ['C0', 'C1', 'C2', 'C3', 'C4', 'C5']}
    shortfall = False
    c23_any_pass = False
    fails = []
    c0_detail = []
    c6 = {}
    per_n = {}

    def fail(c, msg):
        res[c] = False
        fails.append('%s: %s' % (c, msg))
        say('  FAIL ' + c + ': ' + msg)

    if not DRY and not (prefix_ok and rt_ok):
        fail('C0', 'prefix or runtime')

    for n in NS:
        d = n - 1
        U = sym_units(d)
        adm = [l for l in LAMS if l != Fr(-1, n) and l != -1]
        say('n = %d: %d admissible lambda samples (need >= %d)' % (n, len(adm), n + 3))
        if len(adm) < n + 3:
            shortfall = True
            fail('C0', 'n=%d too few samples (INVALID)' % n)
        per_n[n] = {'admissible': len(adm), 'cases': {}}
        for cname in CASES:
            A, L, q, e = case(n, cname)
            # C0: Lorentz, unit observer, orthonormal frame
            ok0 = mul(mul(tr(L), eta(n)), L) == eta(n)
            gram_frame = [[sum((q[i][j] * e[a][i] * e[b][j] for i in range(n) for j in range(n)), Fr(0))
                           for b in range(n)] for a in range(n)]
            ok0 = ok0 and gram_frame == eta(n)
            c0_detail.append((n, cname, ok0))
            if not ok0:
                fail('C0', 'frame n=%d %s' % (n, cname))
                continue
            Q = inv(q)
            flat = [matvec(q, v) for v in e]
            Fm = [[flat[1 + j][i] for j in range(d)] for i in range(n)]   # n x d, columns e_i flat
            Em = [[e[1 + j][i] for j in range(d)] for i in range(n)]      # n x d, columns e_i
            Nb = [outer_sym(flat[0], flat[mu]) for mu in range(n)]
            Sb = [mul(mul(Fm, s), tr(Fm)) for s in U]                     # h(sigma)
            Wb = [mul(mul(Em, s), tr(Em)) for s in U]                     # p(sigma), p(u_flat, .) = 0
            for p in Wb:                                                  # constraint check
                if any(x != 0 for x in matvec(p, flat[0])):
                    fail('C0', 'W not annihilating u n=%d %s' % (n, cname))
                    break
            coord = []
            for i in range(n):
                for j in range(i, n):
                    m = zeros(n, n)
                    m[i][j] = Fr(1)
                    m[j][i] = Fr(1)
                    coord.append(m)
            fW = [[pair(p, ea) for ea in coord] for p in Wb]
            D = [[pair(Wb[b], Sb[a]) for b in range(len(U))] for a in range(len(U))]
            nN = len(Nb)
            cres = {'C1': True, 'C2': True, 'C3': True}
            hit_vel, hit_mom = [], []
            for lam in adm:
                GB = gram(Q, lam, Nb + Sb)
                iN = list(range(nN))
                iS = list(range(nN, nN + len(Sb)))
                Cn = block(GB, iN, iN)
                Bm = block(GB, iS, iN)
                schur = sub(block(GB, iS, iS), mul(mul(Bm, inv(Cn)), tr(Bm)))
                Gc = inv(gram(Q, lam, coord))
                MW = [[sum((fa[x] * Gc[x][y] * fb[y] for x in range(len(coord)) for y in range(len(coord))), Fr(0))
                       for fb in fW] for fa in fW]
                if schur != mul(mul(D, inv(MW)), tr(D)):
                    cres['C1'] = False
                    fail('C1', 'n=%d %s lam=%s' % (n, cname, lam))
                mu = lam / (1 + lam)
                if schur != model(d, mu):
                    cres['C2'] = False
                    fail('C2', 'n=%d %s lam=%s' % (n, cname, lam))
                if MW != model(d, I(n, lam)):
                    cres['C3'] = False
                    fail('C3', 'n=%d %s lam=%s' % (n, cname, lam))
                if I(d, mu) != I(n, lam):
                    cres['C3'] = False
                    fail('C3', 'I_d(mu) != I_n n=%d %s lam=%s' % (n, cname, lam))
                if schur == model(d, Fr(-1)):
                    hit_vel.append(lam)
                if MW == model(d, Fr(-1, d - 1)):
                    hit_mom.append(lam)
                # C5(a): plain restriction transports lambda
                if block(GB, iS, iS) != model(d, lam):
                    fail('C5', '(a) restriction n=%d %s lam=%s' % (n, cname, lam))
                if cname == 'O1':
                    c6.setdefault(n, []).append((str(lam), inertia(schur)))
            per_n[n]['cases'][cname] = cres
            per_n[n]['cases'][cname]['C4_vel_set'] = [str(x) for x in hit_vel]
            per_n[n]['cases'][cname]['C4_mom_set'] = [str(x) for x in hit_mom]
            if hit_vel != [HALF] or hit_mom != [HALF]:
                fail('C4', 'n=%d %s sets vel %s mom %s' % (n, cname, hit_vel, hit_mom))
            say('  C4 n=%d %s: GR velocity form at %s ; HKT momentum form at %s' %
                (n, cname, [str(x) for x in hit_vel], [str(x) for x in hit_mom]))
            if cres['C2'] and cres['C3']:
                c23_any_pass = True
            say('  n=%d %s: C1 %s C2 %s C3 %s' % (n, cname, *('PASS' if cres[k] else 'FAIL' for k in ('C1', 'C2', 'C3'))))

        # C5(b),(c): Gate-588 momentum match lam = -1/(n-2); trace-reversal fixed point -2/n
        b588 = Fr(-1, n - 2)
        tfix = Fr(-2, n)
        per_n[n]['gate588_match'] = str(b588)
        per_n[n]['trace_reversal_fixed_point'] = str(tfix)
        if (b588 == HALF) != (n == 4) or (tfix == HALF) != (n == 4) or I(n, tfix) != tfix:
            fail('C5', '(b)/(c) n=%d' % n)
        say('  C5 n=%d: Gate-588 match %s ; trace-reversal fixed point %s' % (n, b588, tfix))

    # C6 context
    say('C6 (context): inertia of the Schur-reduced form, rest observer')
    c6_out = {}
    for n, rows in c6.items():
        indef = [l for l, (p, q_, z) in rows if q_ > 0 and p > 0]
        window = [l for l, _ in rows if Fr(-1) < Fr(l) < Fr(-1, n)]
        c6_out[n] = {'indefinite_at': indef, 'window_(-1,-1/n)': window, 'match': sorted(indef) == sorted(window),
                     'inertia': {l: list(t) for l, t in rows}}
        say('  n=%d indefinite at %s ; equals (-1,-1/n) samples: %s' % (n, indef, c6_out[n]['match']))

    if shortfall or not res['C0'] or not res['C5']:
        exit_ = 'INVALID'
    elif not res['C1'] or not res['C4'] or not c23_any_pass:
        exit_ = 'EXIT X'
    elif res['C2'] and res['C3']:
        exit_ = 'EXIT F'
    else:
        exit_ = 'EXIT D'
    titles = {'EXIT F': 'FORCED UNDER AX-KIN, DIMENSION-FREE, OBSERVER-UNIFORM', 'EXIT D': 'DIMENSION- OR OBSERVER-SPECIFIC',
              'EXIT X': 'BRIDGE FAILS', 'INVALID': 'INVALID (integrity or controls)'}
    say('checks: ' + ' '.join('%s %s' % (k, 'PASS' if v else 'FAIL') for k, v in res.items()))
    say('VERDICT: %s -- %s%s' % (exit_, titles[exit_], ' (DRY RUN: not a verdict)' if DRY else ''))
    rec = dict(run=RUN, dry=DRY, frozen_prefix_sha256=h, expected_sha=EXPECTED_SHA, script_sha256=script_sha,
               interpreter=sys.executable, python=sys.version.split()[0], ns=NS, cases=CASES,
               lams=[str(l) for l in LAMS], checks=res, failures=fails, per_n={str(k): v for k, v in per_n.items()},
               c6={str(k): v for k, v in c6_out.items()}, verdict=exit_, verdict_title=titles[exit_])
    with open(os.path.join(OUTDIR, 'dh_check_run%d.json' % RUN), 'w', encoding='utf-8', newline='\n') as f:
        json.dump(rec, f, indent=1)
    LOG.close()


if __name__ == '__main__':
    main()
