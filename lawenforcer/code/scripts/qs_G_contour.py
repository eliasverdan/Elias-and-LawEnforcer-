"""qs_G_contour.py -- test G of the frozen protocol RESULTS_2026-09-24_qg_structure_tests.md: the gravitational contour.

G.1  Orientation lemma: linear algebra on V = Sym^2(R^{1,3}) with the DeWitt form G_{-1/2}, mostly minus.
G.3  Minisuperspace (Feldbrugge-Lehners-Turok, 8 pi G = 1).
     - Saddles, actions, and steepest-ascent curves K_sigma.
     - The Picard-Lefschetz intersection numbers of candidate lapse contours with K_sigma.
     - Controls: K-G1 (FLT: the Lorentzian contour receives only the upper-right saddle); K-G2 (analytic saddles and
       Im S_0 at the saddles).
     - Two saddle pairs share Im(iS_0), so Stokes lines can occur. The counts are therefore repeated with
       q1 -> q1 (1 +- i 1e-6).
G.2 and G.4 are analytic. This script prints the numerical facts they use.
Usage (Codex 3.12 runtime): python qs_G_contour.py > ../results/qs_G_contour_runN_output.txt
Record: ../results/qs_G_contour.json
"""
import sys, pathlib, hashlib, math, time, json
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / '_deps'))
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.linalg import null_space

ROOT = HERE.parent
PROTO = ROOT / 'RESULTS_2026-09-24_qg_structure_tests.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '9a88516fe3914369d7ca986899a22f5b1ba5ca443f59219721db4d554dfc054f'
PI = math.pi
rec = {}


def say(*a):
    print(*a, flush=True)


def startup():
    data = PROTO.read_bytes()
    i = data.index(MARKER)
    h = hashlib.sha256(data[:i + len(MARKER)]).hexdigest()
    say('protocol', PROTO.name)
    say('frozen_prefix_sha256 =', h)
    if h != EXPECTED_SHA:
        say('ABORT: frozen prefix hash differs from', EXPECTED_SHA)
        sys.exit(2)
    say('frozen_prefix_check = PASS')
    say('source_sha256', pathlib.Path(__file__).name, '=', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
    say('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__)
    say('run_started', time.strftime('%Y-%m-%d %H:%M:%S'))


startup()

# ================================================================================================================
# G.1  the fibre: basis, forms, polarisation, stabiliser, orientation
# ================================================================================================================
say('\n================ G.1 orientation lemma ================')
LAM = -0.5
ETA = np.diag([1.0, -1.0, -1.0, -1.0])


def Em(i, j):
    m = np.zeros((4, 4)); m[i, j] = 1.0; return m


basis, names = [], []
basis.append(Em(0, 0)); names.append('h00')
for i in (1, 2, 3):
    basis.append((Em(0, i) + Em(i, 0)) / math.sqrt(2)); names.append('h0%d' % i)
basis.append((Em(1, 1) + Em(2, 2) + Em(3, 3)) / math.sqrt(3)); names.append('u2')
for (i, j) in ((1, 2), (1, 3), (2, 3)):
    basis.append((Em(i, j) + Em(j, i)) / math.sqrt(2)); names.append('h%d%d' % (i, j))
basis.append((Em(1, 1) - Em(2, 2)) / math.sqrt(2)); names.append('t1')
basis.append((Em(1, 1) + Em(2, 2) - 2 * Em(3, 3)) / math.sqrt(6)); names.append('t2')
Bs = np.array(basis)
gram_tr = np.einsum('aij,bji->ab', Bs, Bs)
say('basis orthonormal for tr(hk): max deviation %.1e' % np.max(np.abs(gram_tr - np.eye(10))))


def G_eta(h, k):
    return np.trace(ETA @ h @ ETA @ k) + LAM * np.trace(ETA @ h) * np.trace(ETA @ k)


def G_delta(h, k):
    return np.trace(h @ k) + LAM * np.trace(h) * np.trace(k)


Gm = np.array([[G_eta(a, b) for b in Bs] for a in Bs])
Dm = np.array([[G_delta(a, b) for b in Bs] for a in Bs])
wd, vd = np.linalg.eigh(Dm)
Qm = vd @ np.diag(np.abs(wd)) @ vd.T
R = np.linalg.solve(Gm, Qm)
wR, vR = np.linalg.eig(R)
say('G inertia: %s ; Q_E = |G_delta| positive: %s ; R_n^2 = 1 to %.1e ; eigenvalues of R_n: %s'
    % ((int(np.sum(np.linalg.eigvalsh(Gm) > 0)), int(np.sum(np.linalg.eigvalsh(Gm) < 0))),
       bool(np.all(np.linalg.eigvalsh(Qm) > 0)), np.max(np.abs(R @ R - np.eye(10))), np.round(np.sort(wR.real), 6).tolist()))
Wm = null_space(R + np.eye(10))              # V_- (orthonormal columns in tr-coordinates)
Wp = null_space(R - np.eye(10))              # V_+
say('dim V_+ = %d, dim V_- = %d' % (Wp.shape[1], Wm.shape[1]))
eta_vec = np.zeros(10); eta_vec[0] = 1.0; eta_vec[4] = -math.sqrt(3.0)          # h ~ eta = u1 - sqrt3 u2
ell_vec = np.zeros(10); ell_vec[0] = 1.0; ell_vec[4] = 1.0 / math.sqrt(3.0)     # ell = u1 + u2/sqrt3
in_m = lambda v: np.linalg.norm(v - Wm @ (Wm.T @ v)) / np.linalg.norm(v)
in_p = lambda v: np.linalg.norm(v - Wp @ (Wp.T @ v)) / np.linalg.norm(v)
shift_res = max(in_m(np.eye(10)[k]) for k in (1, 2, 3))
say('shifts in V_-: %.1e ; conformal mode eta in V_-: %.1e ; lapse-like ell in V_+: %.1e'
    % (shift_res, in_m(eta_vec), in_p(ell_vec)))
# h00 = u1 decomposed on (eta, ell): u1 = a eta + b ell
coef = np.linalg.lstsq(np.column_stack([eta_vec, ell_vec]), np.eye(10)[0], rcond=None)[0]
say('h00 = %.6f eta + %.6f ell (eta = u1 - sqrt3 u2, ell = u1 + u2/sqrt3): h00 mixes V_+ and V_-' % tuple(coef))

# stabiliser so(V,G) cap commutant(R_n)
rows = []
for a in range(10):
    for b in range(10):
        X = np.zeros((10, 10)); X[a, b] = 1.0
        rows.append(np.concatenate([(X.T @ Gm + Gm @ X).ravel(), (X @ R - R @ X).ravel()]))
Mlin = np.array(rows).T
ker = null_space(Mlin, rcond=1e-10)
stab = [ker[:, k].reshape(10, 10) for k in range(ker.shape[1])]
say('stabiliser of (G, R_n) in gl(V): dimension %d (expected 21 = dim so(6)+so(4))' % len(stab))
Xm = [Wm.T @ X @ Wm for X in stab]
rk = np.linalg.matrix_rank(np.array([x.ravel() for x in Xm]), tol=1e-9)
say('its action on V_-: rank %d (expected 6 = dim so(4))' % rk)


def commutant(mats, n, field):
    rows = []
    for p in range(n):
        for q in range(n):
            M = np.zeros((n, n)); M[p, q] = 1.0
            rows.append(np.concatenate([(M @ x - x @ M).ravel() for x in mats]))
    A = np.array(rows).T
    if field == 'C':
        return null_space(A.astype(complex), rcond=1e-10).shape[1]
    return null_space(A, rcond=1e-10).shape[1]


cC = commutant(Xm, 4, 'C'); cR = commutant(Xm, 4, 'R')
say('commutant of so(4) on V_- (x) C: complex dimension %d ; on V_- over R: real dimension %d (1 = scalars only)' % (cC, cR))


def T_of(theta):
    A = np.diag([np.exp(-1j * theta), 1, 1, 1])
    return np.array([[np.trace(Bs[a] @ (A @ Bs[b] @ A.T)) for b in range(10)] for a in range(10)])


T4 = T_of(PI / 4)
diag_ok = np.allclose(T4, np.diag(np.diag(T4)), atol=1e-12)
say('time rotation T(theta) diagonal in the basis: %s ; phases at theta = pi/4: h00 %s, shifts %s, spatial %s'
    % (diag_ok, np.round(T4[0, 0], 6), np.round(T4[1, 1], 6), np.round(T4[4, 4], 6)))
T2 = T_of(PI / 2)
cong = np.max(np.abs(T2.T @ Gm @ T2 - Dm))
say('congruence G_eta(T h, T k) = G_delta(h, k) at theta = pi/2: max deviation %.1e (18 Sep Q1.1)' % cong)
comm_T = max(np.max(np.abs(T4 @ X - X @ T4)) for X in stab)
say('does T(theta) commute with the stabiliser? max |[T, X]| = %.3f -> %s'
    % (comm_T, 'no: the coordinate rotation is not stabiliser-covariant' if comm_T > 1e-8 else 'yes'))


def P_of(theta):
    return Wp @ Wp.T + np.exp(-1j * theta) * (Wm @ Wm.T)


P2 = P_of(PI / 2)
endQ = np.max(np.abs(P2.T @ Gm @ P2 - Qm))
commP = max(np.max(np.abs(P_of(PI / 5) @ X - X @ P_of(PI / 5))) for X in stab)
shift_phase_P = (Wm @ Wm.T)[1, 1]
say('covariant path P(theta) = 1 on V_+, e^{-i theta} on V_-: commutes with the stabiliser to %.1e ; '
    'P(pi/2)^T G P(pi/2) = Q_E to %.1e' % (commP, endQ))
say('shift orientation: T gives e^{-i theta} on the shifts, as P does on all of V_- (hence on eta)')
PinG = max(np.max(np.abs(P_of(th).T @ Gm @ P_of(th) - Gm)) for th in (PI / 7, PI / 4))
say('is P(theta) an isometry of G (for U.3(d))? max |P^T G P - G| = %.3f -> %s' % (PinG, 'no' if PinG > 1e-8 else 'yes'))
rec['G1'] = dict(inertia=[int(np.sum(np.linalg.eigvalsh(Gm) > 0)), int(np.sum(np.linalg.eigvalsh(Gm) < 0))],
                 stabiliser_dim=len(stab), so4_rank=int(rk), commutant_C=int(cC), commutant_R=int(cR),
                 h00_on_eta_ell=[float(c) for c in coef], congruence_dev=float(cong), T_commutes=bool(comm_T < 1e-8),
                 P_commutes=bool(commP < 1e-8), P_endpoint_dev=float(endQ), P_isometry=bool(PinG < 1e-8))

# ================================================================================================================
# G.2  sign pattern used in the analytic answer
# ================================================================================================================
say('\n================ G.2 relative Krein sign: the numerical facts ================')
gV = np.linalg.eigvalsh(Wp.T @ Gm @ Wp); gM = np.linalg.eigvalsh(Wm.T @ Gm @ Wm)
say('gravity\'s gauge-fixed form 1/2 k^2 G_{-1/2}: on V_+ %s, on V_- %s (Reading A prop:signs (i))'
    % (np.round(gV, 6).tolist(), np.round(gM, 6).tolist()))
say('Q_E restricted: V_+ %s, V_- %s ; Q_E = +G on V_+ and -G on V_-'
    % (np.round(np.linalg.eigvalsh(Wp.T @ Qm @ Wp), 6).tolist(), np.round(np.linalg.eigvalsh(Wm.T @ Qm @ Wm), 6).tolist()))

# ================================================================================================================
# G.3  minisuperspace Picard-Lefschetz
# ================================================================================================================
say('\n================ G.3 minisuperspace: saddles, ascent curves and contours ================')


def S0(N, L, q1):
    return 2 * PI ** 2 * (L ** 2 * N ** 3 / 36 + N * (3 - L * q1 / 2) - 3 * q1 ** 2 / (4 * N))


def dS0(N, L, q1):
    return 2 * PI ** 2 * (L ** 2 * N ** 2 / 12 + (3 - L * q1 / 2) + 3 * q1 ** 2 / (4 * N ** 2))


def d2S0(N, L, q1):
    return 2 * PI ** 2 * (L ** 2 * N / 6 - 3 * q1 ** 2 / (2 * N ** 3))


def flow(start, sign, L, q1, R=60.0, r=2e-3, umax=400.0):
    def f(u, y):
        N = y[0] + 1j * y[1]
        g = 1j * dS0(N, L, q1)
        v = sign * np.conj(g) / abs(g)
        return [v.real, v.imag]

    def ev_big(u, y):
        return math.hypot(y[0], y[1]) - R
    ev_big.terminal = True; ev_big.direction = 1

    def ev_small(u, y):
        return math.hypot(y[0], y[1]) - r
    ev_small.terminal = True; ev_small.direction = -1
    sol = solve_ivp(f, (0.0, umax), [start.real, start.imag], method='DOP853', rtol=1e-10, atol=1e-12,
                    events=[ev_big, ev_small], max_step=0.01)
    pts = sol.y[0] + 1j * sol.y[1]
    end = 'big' if sol.t_events[0].size else ('small' if sol.t_events[1].size else 'umax')
    return pts, end


def region(Nend, end):
    if end == 'small':
        return 'O+' if Nend.imag > 0 else 'O-'
    if end == 'umax':
        return 'stalled(%.3f%+.3fi)' % (Nend.real, Nend.imag)
    ph = math.atan2(Nend.imag, Nend.real)
    for k, (a, b) in dict(S1=(0, PI / 3), B2=(PI / 3, 2 * PI / 3), S2=(2 * PI / 3, PI), B1=(-PI / 3, 0),
                          S3=(-2 * PI / 3, -PI / 3), B3=(-PI, -2 * PI / 3)).items():
        if a < ph <= b:
            return k
    return 'S2' if ph > 0 else 'B3'


def orient(a, b, c):
    return np.sign((b.real - a.real) * (c.imag - a.imag) - (b.imag - a.imag) * (c.real - a.real))


def crossings(P, Q):
    """Number of proper intersections between polylines P and Q (complex arrays)."""
    n = 0
    a, b = P[:-1], P[1:]
    for k in range(len(Q) - 1):
        c, d = Q[k], Q[k + 1]
        o1 = orient(c, d, a); o2 = orient(c, d, b)
        cand = np.where(o1 * o2 < 0)[0]
        if cand.size == 0:
            continue
        o3 = np.array([orient(a[j], b[j], c) for j in cand]); o4 = np.array([orient(a[j], b[j], d) for j in cand])
        n += int(np.sum(o3 * o4 < 0))
    return n


def arc(rad, ph0, ph1, n=600):
    return rad * np.exp(1j * np.linspace(ph0, ph1, n))


def contours(r=2e-3 * 1.5, R=55.0):
    C = {}
    C['C_L (0,+inf), Lorentzian'] = np.concatenate([[r * np.exp(1j * PI / 4)], np.linspace(2 * r, R, 2)])
    C['C_E- {-it}, Feynman ray'] = -1j * np.linspace(r, R, 2)
    C['C_E+ {+it}'] = 1j * np.linspace(r, R, 2)
    C['C_A O+ -> -i inf via Re N > 0'] = np.concatenate([arc(r, PI / 2, 0.0), np.linspace(r, R, 2), arc(R, 0.0, -PI / 2)])
    C['C_B O+ -> -i inf via Re N < 0'] = np.concatenate([arc(r, PI / 2, PI), np.linspace(-r, -R, 2), arc(R, PI, 1.5 * PI)])
    C['(extra) C_R+ real line above 0'] = np.concatenate([np.linspace(-R, -r, 2), arc(r, PI, 0.0), np.linspace(r, R, 2)])
    C['(extra) C_R- real line below 0'] = np.concatenate([np.linspace(-R, -r, 2), arc(r, PI, 2 * PI), np.linspace(r, R, 2)])
    return C


ADMISSIBLE = {'C_L (0,+inf), Lorentzian': 'admissible (oscillatory at both ends; FLT)',
              'C_E- {-it}, Feynman ray': 'INADMISSIBLE: e^{iS} grows as N -> 0 along -i',
              'C_E+ {+it}': 'INADMISSIBLE: e^{iS} grows as N -> +i inf',
              'C_A O+ -> -i inf via Re N > 0': 'admissible (O+ -> S3)',
              'C_B O+ -> -i inf via Re N < 0': 'admissible (O+ -> S3)',
              '(extra) C_R+ real line above 0': 'admissible (oscillatory ends)',
              '(extra) C_R- real line below 0': 'INADMISSIBLE: passes the origin from below'}


def analyse(L, q1, label):
    xc = L * q1 / 3
    x = xc.real
    a = np.sqrt(xc - 1.0)                       # complex when q1 is perturbed; the formulas below stay exact
    out = dict(L=L, q1=[q1.real, q1.imag], x=x, saddles={})
    roots = np.roots([L ** 2 / 12, 0, 3 - L * q1 / 2, 0, 3 * q1 ** 2 / 4])
    say('\n-- %s: Lambda = %g, q1 = %s, x = Lambda q1/3 = %.4f' % (label, L, np.round(q1, 8), x))
    anal = {}
    for c1 in (+1, -1):
        for c2 in (+1, -1):
            anal[(c1, c2)] = c1 * (3.0 / L) * (a + 1j * c2)
    maxdev, maxSdev = 0.0, 0.0
    for key, Na in anal.items():
        Nn = roots[np.argmin(np.abs(roots - Na))]
        maxdev = max(maxdev, abs(Nn - Na))
        S = S0(Nn, L, q1)
        S_pred = -key[0] * (12 * PI ** 2 / L) * (a ** 3 - 1j * key[1])
        maxSdev = max(maxSdev, abs(S - S_pred) / abs(S_pred))
        imS_pred = key[0] * key[1] * 12 * PI ** 2 / L
        hval = -S.imag
        out['saddles'][str(key)] = dict(N=[Nn.real, Nn.imag], S=[S.real, S.imag], h=hval, ImS_pred=imS_pred,
                                        weight='NB' if hval > 0 else 'T')
        say('   saddle (c1,c2) = %+d,%+d  N = %+.6f%+.6fi  S0 = %+.6f%+.6fi  (c1 c2 12 pi^2/Lambda = %+.6f)  h = Re(iS0) = %+.4f -> %s'
            % (key[0], key[1], Nn.real, Nn.imag, S.real, S.imag, imS_pred, hval, 'no-boundary weight' if hval > 0 else 'tunnelling weight'))
    kg2 = maxdev < 1e-8 and maxSdev < 1e-8
    say('   K-G2 (roots vs analytic %.1e; S0 vs -c1 (12 pi^2/Lambda)(a^3 - i c2), relative %.1e): %s'
        % (maxdev, maxSdev, 'PASS' if kg2 else 'FAIL'))
    out['K_G2'] = kg2
    Cs = contours()
    asc, dsc = {}, {}
    for key in anal:
        Ns = roots[np.argmin(np.abs(roots - anal[key]))]
        I2 = 1j * d2S0(Ns, L, q1)
        dirA = np.exp(-0.5j * np.angle(I2))
        eps = 1e-4
        branches, ends, dbr, dends = [], [], [], []
        for s in (+1, -1):
            pts, end = flow(Ns + eps * s * dirA, +1, L, q1)
            branches.append(np.concatenate([[Ns], pts])); ends.append(region(pts[-1], end))
            dpts, dend = flow(Ns + eps * s * 1j * dirA, -1, L, q1)
            dbr.append(dpts); dends.append(region(dpts[-1], dend))
        imI0 = (1j * S0(Ns, L, q1)).imag
        drift = max(np.max(np.abs((1j * S0(br[1:], L, q1)).imag - imI0)) for br in branches)
        asc[key] = branches; dsc[key] = dbr
        out['saddles'][str(key)].update(ascent_ends=ends, thimble_ends=dends, ImI_drift=float(drift))
        say('   saddle %+d,%+d: ascent curve K ends at %s ; thimble J ends at %s ; drift of Im(iS0) along K %.1e'
            % (key[0], key[1], ends, dends, drift))
    out['contours'] = {}
    for cname, C in Cs.items():
        ns = {str(k): sum(crossings(br, C) for br in asc[k]) for k in anal}
        contrib = [k for k in anal if ns[str(k)] > 0]
        hs = [out['saddles'][str(k)]['h'] for k in contrib]
        dom = (None if not contrib else ('NB' if max(hs) > 0 else 'T'))
        out['contours'][cname] = dict(intersections=ns, contributing=[str(k) for k in contrib], dominant=dom,
                                      admissibility=ADMISSIBLE[cname])
        say('   %-34s intersections %s -> contributing %s ; dominant weight %s  [%s]'
            % (cname, {k: v for k, v in ns.items()}, [str(k) for k in contrib], dom, ADMISSIBLE[cname]))
    kg1 = out['contours']['C_L (0,+inf), Lorentzian']['contributing'] == [str((1, 1))]
    say('   K-G1 (C_L receives only the upper-right saddle (+1,+1), tunnelling weight): %s' % ('PASS' if kg1 else 'FAIL'))
    out['K_G1'] = kg1
    # prefactor branches (G.4): |(3 pi i/(2N))^{1/2}| is branch independent
    Nnb = roots[np.argmin(np.abs(roots - anal[(1, -1)]))]
    pf = np.sqrt(3 * PI * 1j / (2 * Nnb))
    say('   G.4: FLT prefactor (3 pi i/(2N))^{1/2} at the NB saddle: branches %s and %s, equal modulus %.6f'
        % (np.round(pf, 6), np.round(-pf, 6), abs(pf)))
    return out


for (L, q1) in [(3.0, 2.0), (3.0, 5.0)]:
    lab = 'x = %g' % (L * q1 / 3)
    rec[lab] = {}
    for tag, q in [('real q1', complex(q1, 0.0)), ('q1(1+1e-6 i)', q1 * (1 + 1e-6j)), ('q1(1-1e-6 i)', q1 * (1 - 1e-6j))]:
        rec[lab][tag] = analyse(L, q, '%s, %s' % (lab, tag))

# ================================================================================================================
say('\n================ summary ================')
for lab, d in rec.items():
    if not lab.startswith('x ='):
        continue
    for tag, o in d.items():
        say('%s, %-14s K-G1 %s K-G2 %s | %s' % (lab, tag, 'PASS' if o['K_G1'] else 'FAIL', 'PASS' if o['K_G2'] else 'FAIL',
                                                '; '.join('%s: %s' % (c.split(' ')[0], v['dominant']) for c, v in o['contours'].items())))
(ROOT / 'results' / 'qs_G_contour.json').write_text(json.dumps(rec, indent=2, default=str), encoding='utf-8')
