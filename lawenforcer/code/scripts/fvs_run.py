"""fvs_run.py -- Test FVS, the frozen protocol RESULTS_2026-09-27_flux_vacuum_stability.md: linear stability of the
two-flux vacuum M4 x S^5(a) x S^3(b) (F5 on S^5, F3 on S^3, Lambda tuned) against all harmonics (k, l), on the
covering space, on N = (S^5 x S^3)/Z2 and on N3 = (S^5/Z3 x S^3)/Z2.

Specification: notes/ld_fvs_derivations_2026-09-27/FVS_reconcile.txt section 3. Units a = 1, rho = a/b,
nu5 = k(k+4), nu3 = l(l+2) rho^2, m2 = m^2 a^2. Exact rational arithmetic in the scalar sector (sympy); root counts
with multiplicity (square-free decomposition + Sturm).
"""
import sys, os, pathlib, hashlib, math, json, time, subprocess
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / '_deps'))
import numpy as np
import sympy as sp

ROOT = HERE.parent
RESULTS = ROOT / 'results'
PROTO = ROOT / 'RESULTS_2026-09-27_flux_vacuum_stability.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '0bb9ac3664e15df100e96a0fddb3efe4e507186ba8bbe7ffbbced8268fc53da8'
DER = ROOT / "studies/ld_fvs_derivations_2026-09-27"
PINNED = {'FVS_reconcile_check.py': 'da557fc82820942567c6db2a9f8317ec64ef75967e79ac6d672b490d1696b057',
          'FVS_A_scalar.py': 'b1ecef570ce351d8861fa622d812b82471732811b8b753a715cfa6aa8d630dce'}
REC = dict(controls={}, scored={}, recorded={}, quotients={}, labels={})
T0 = time.time()
X = sp.Symbol('x')
RHO_STAR = sp.Rational(1327, 1000)
RHO_FSK = sp.Rational(1.3219063098794765)          # the exact binary rational of fsk's float
ROBUST = [sp.Rational(124, 100), sp.Rational(128, 100), sp.Rational(13, 10), sp.Rational(131, 100),
          sp.Rational(132, 100), RHO_FSK, sp.Rational(133, 100), sp.Rational(135, 100)]
KMAX, LMAX = 6, 6
TAIL = 20
TOL_OTHER = -1e-12                                 # float tolerance of the INVALID rule for the non-scalar sectors


def say(*a):
    print(*a, flush=True)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def protocol_hash():
    data = PROTO.read_bytes()
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest()


def startup():
    h = protocol_hash()
    say('protocol', PROTO.name)
    say('frozen_prefix_sha256 =', h)
    if EXPECTED_SHA is not None and h != EXPECTED_SHA:
        say('ABORT: frozen prefix hash differs from', EXPECTED_SHA)
        sys.exit(2)
    say('frozen_prefix_check =', 'PASS' if EXPECTED_SHA is not None else 'NOT SET (draft run: C0 FAILS)')
    if not sys.version.startswith('3.12'):
        say('ABORT: the Codex CPython 3.12 runtime is required'); sys.exit(4)
    ok = True
    for name, exp in PINNED.items():
        s = sha_file(DER / name)
        say('%s sha256 = %s -> %s' % (name, s, 'PASS' if s == exp else 'FAIL'))
        ok = ok and s == exp
    say('source_sha256 fvs_run.py =', sha_file(__file__))
    say('python', sys.version.split()[0], 'numpy', np.__version__, 'sympy', sp.__version__)
    say('run_started', time.strftime('%Y-%m-%d %H:%M:%S'))
    REC['controls']['C0'] = dict(ok=bool(ok and EXPECTED_SHA is not None and h == EXPECTED_SHA), prefix=h)
    if not ok:
        sys.exit(3)


def save():
    REC['seconds'] = round(time.time() - T0, 1)
    txt = json.dumps(REC, indent=1, default=str)
    (RESULTS / 'fvs_run.json').write_text(txt, encoding='utf-8')
    tag = os.environ.get('FVS_RUN')
    if tag:
        (RESULTS / ('fvs_run_%s.json' % tag)).write_text(txt, encoding='utf-8')


def ctrl(name, ok, detail=''):
    REC['controls'][name] = dict(ok=bool(ok), detail=detail)
    say('%-5s %s  %s' % (name, 'PASS' if ok else 'FAIL', detail))
    return ok


# ----------------------------------------------------------------------------------------------------------------
# 1. the scalar x scalar sector
# ----------------------------------------------------------------------------------------------------------------
def Mgen(nu5, nu3, rho):
    r2 = rho ** 2
    R = sp.Rational
    return sp.Matrix([
        [nu3 + R(13, 5) * nu5 + 16, -R(2, 5) * nu5 * (nu5 - 5), -4 * r2, 0, 0],
        [R(32, 5), nu3 - R(3, 5) * nu5, 0, 0, 0],
        [-R(48, 5), 0, nu5 + R(7, 3) * nu3 + R(28, 5) * r2, -2 * nu3 * (nu3 - 3 * r2) / (3 * r2), 0],
        [0, 0, R(8, 3) * r2, nu5 - nu3 / 3, 0],
        [-R(4, 5), (nu5 - 5) / 5, -R(2, 3), (nu3 - 3 * r2) / (3 * r2), nu5 + nu3]])


def Mfull(k, l, rho):
    return Mgen(sp.Integer(k * (k + 4)), sp.Integer(l * (l + 2)) * rho ** 2, rho)


def keep_index(k, l):
    """Drop cbar_s when that sphere's level is 0 or 1; keep thbar53 iff k >= 1 and l >= 1."""
    idx = [0]
    if k >= 2:
        idx.append(1)
    idx.append(2)
    if l >= 2:
        idx.append(3)
    if k >= 1 and l >= 1:
        idx.append(4)
    return idx


def root_counts(p):
    """Real roots, negative roots and the multiplicity of 0, all counted WITH multiplicity (square-free parts)."""
    _, facs = p.sqf_list()
    nreal = nneg = zmult = 0
    for fac, m in facs:
        z = 1 if fac.eval(0) == 0 else 0
        nreal += m * fac.count_roots()
        nneg += m * (fac.count_roots(sup=0) - z)
        zmult += m * z
    squarefree = sp.gcd(p, p.diff(X)).degree() == 0
    return nreal, nneg, zmult, bool(squarefree)


def level(k, l, rho, digits=30):
    """Exact analysis of harmonic (k, l) at rational rho."""
    idx = keep_index(k, l)
    Mr = Mfull(k, l, rho).extract(idx, idx)
    p = sp.Poly((X * sp.eye(len(idx)) - Mr).det(method='berkowitz'), X)
    deg = p.degree()
    nreal, nneg, zmult, sqf = root_counts(p)
    try:
        rts = sorted(p.nroots(n=digits, maxsteps=200), key=lambda z: (float(sp.re(z)), float(sp.im(z))))
        rts_c = [complex(z) for z in rts]
        rts_s = [str(sp.N(z, digits)) for z in rts]
    except Exception as ex:
        coeffs = [float(c) for c in p.all_coeffs()]
        rts_c = sorted(np.roots(coeffs).tolist(), key=lambda z: (z.real, z.imag))
        rts_s = ['%r (numpy fallback: %s)' % (z, str(ex)[:60]) for z in rts_c]
    neg_vals = [z.real for z in rts_c if abs(z.imag) < 1e-20 and z.real < 0]
    cplx_vals = [[z.real, z.imag] for z in rts_c if abs(z.imag) >= 1e-20]
    return dict(k=k, l=l, n_modes=len(idx), idx=idx, degree=deg, n_real=int(nreal), n_negative=int(nneg),
                zero_multiplicity=int(zmult), squarefree=sqf, complex=bool(nreal < deg), eigenvalues=rts_s,
                lowest=float(min(z.real for z in rts_c)), negative_values=neg_vals, complex_values=cplx_vals,
                matrix=[[str(v) for v in row] for row in Mr.tolist()], charpoly=str(p.as_expr()))


def float_lowest(k, l, rho):
    idx = keep_index(k, l)
    Mr = np.array(Mfull(k, l, sp.Rational(rho).limit_denominator(10 ** 6)).extract(idx, idx).evalf().tolist(),
                  dtype=float)
    ev = np.linalg.eigvals(Mr)
    return float(np.min(ev.real)), bool(np.max(np.abs(ev.imag)) > 1e-9)


# ----------------------------------------------------------------------------------------------------------------
# 2. the other sectors (formula level)
# ----------------------------------------------------------------------------------------------------------------
def other_sectors(rho, top=TAIL):
    """Value lists per sector, for j and levels up to `top` (protocol 1.2)."""
    r = float(rho)
    c5, c3 = math.sqrt(8.0), 2.0 * r
    nu5 = [k * (k + 4) for k in range(0, top + 1)]
    nu3 = [l * (l + 2) * r * r for l in range(0, top + 1)]
    mu5 = [(j + 1) * (j + 3) for j in range(1, top + 1)]
    mu3 = [(j + 1) ** 2 * r * r for j in range(1, top + 1)]
    out = {}
    vt = []
    for mu, c, others in ((mu5, c5, nu3), (mu3, c3, nu5)):
        for m in mu:
            for nu in others:
                vt += [m + nu - c * math.sqrt(m), m + nu + c * math.sqrt(m)]
    out['V-T'] = vt
    stl = []
    for mu, c, others in ((mu5, c5, nu3), (mu3, c3, nu5)):
        for jj, m in enumerate(mu):
            for nu in others:
                if nu <= 0:
                    continue
                if jj == 0:
                    stl.append(nu + 2 * c * c)
                else:
                    stl += [m + nu - c * math.sqrt(m), m + nu + c * math.sqrt(m)]
    out['S-TL'] = stl
    stt2 = []
    for x in mu5:
        for y in mu3:
            s = math.sqrt(8 * x + 4 * r * r * y)
            stt2 += [x + y, x + y - s, x + y + s]
    out["S-TT'"] = stt2
    out['S-TT'] = [k * (k + 4) + n3 for k in range(2, top + 1) for n3 in nu3] + \
                  [l * (l + 2) * r * r + n5 for l in range(2, top + 1) for n5 in nu5]
    out['T2'] = [a + b for a in nu5 for b in nu3 if a + b > 0]             # (k, l) != (0, 0)
    out['V-L'] = [a + b for a in nu5[1:] for b in nu3[1:]]                  # k >= 1 and l >= 1
    return out


def other_min(rho):
    return {k: min(v) for k, v in other_sectors(rho).items()}


# ----------------------------------------------------------------------------------------------------------------
# 3. quotients
# ----------------------------------------------------------------------------------------------------------------
def dimH(p, q):
    return (p + 1) * (q + 1) * (p + q + 2) // 2


def z3_invariant_dim(k):
    return sum(dimH(p, k - p) for p in range(k + 1) if (p - (k - p)) % 3 == 0)


def admissible(space, k, l):
    if space == 'S5xS3':
        return True
    if (k + l) % 2:
        return False
    if space == 'N':
        return True
    return z3_invariant_dim(k) > 0


# ----------------------------------------------------------------------------------------------------------------
# 4. controls
# ----------------------------------------------------------------------------------------------------------------
def controls():
    say('\n================ controls ================')
    rho = sp.Symbol('rho', positive=True)
    # C1
    L = level(0, 0, RHO_FSK)
    ev = sorted(float(sp.re(sp.sympify(e))) for e in L['eigenvalues'])
    ok1 = abs(ev[0] - 4.13176511110088) < 1e-8 and abs(ev[1] - 21.653878124654508) < 1e-8
    K = sp.Matrix([[5, 0], [0, 3]]) + sp.Rational(1, 2) * sp.Matrix([5, 3]) * sp.Matrix([[5, 3]])
    Mf = K.inv() * sp.diag(320, 48 * rho ** 2) / 2
    M00 = Mfull(0, 0, rho).extract([0, 2], [0, 2])
    same = sp.simplify((X * sp.eye(2) - Mf).det() - (X * sp.eye(2) - M00).det()) == 0
    ctrl('C1', ok1 and same, '(0,0) at the fsk ratio: %.14f, %.14f; char. poly = fsk K^-1 Hess/2 identically: %s'
         % (ev[0], ev[1], same))
    # C2
    ref = {(0, 0): [1.72529559, 17.59494441], (2, 0): [-2.78708842, 14.32536146, 43.78196696],
           (0, 2): [0.35421419, 10.10838878, 23.08723703], (1, 1): [6.77870000, 11.30160975, 31.94763025],
           (2, 3): [6.01692138, 14.47559515, 20.89350000, 29.32933244, 53.07239103],
           (3, 1): [1.45195671, 22.77870000, 27.45643602, 61.11954727],
           (4, 4): [18.36050202, 37.85677694, 46.22960000, 56.75131582, 91.27004522]}
    err = 0.0
    for (k, l), vals in ref.items():
        Lk = level(k, l, sp.Rational(77, 100))
        got = sorted(float(sp.re(sp.sympify(e))) for e in Lk['eigenvalues'])
        err = max(err, max(abs(a - b) for a, b in zip(got, vals)) if len(got) == len(vals) else 1e9)
    ctrl('C2', err < 1e-7, 'comparison points at rho = 77/100: max deviation %.1e' % err)
    # C2b: the script's matrix equals Method A's closed form (general nu5, nu3, rho), 4x4 (hb, Bb) block
    nu5, nu3 = sp.symbols('nu5 nu3', positive=True)
    D = 12
    n_ = {5: 5, 3: 3}
    c2 = {5: sp.Integer(8), 3: 4 * rho ** 2}
    R2 = {5: sp.Integer(1), 3: 1 / rho ** 2}
    lam = {5: -nu5, 3: -nu3}
    lt = -(nu5 + nu3)
    order = [('hb', 5), ('Bb', 5), ('hb', 3), ('Bb', 3)]

    def Sb(a, b):
        (ta, sa), (tb, sb) = a, b
        ns, cs, Rs2, ls = n_[sa], c2[sa], R2[sa], lam[sa]
        if ta == 'hb' and tb == 'hb':
            if sa == sb:
                return -lt - 2 * (ns - 1) * ls / ns + ns * cs - 2 * (ns - 1) / Rs2 - ns * (ns - 1) * cs / (D - 2)
            return -ns * (n_[sb] - 1) * c2[sb] / (D - 2)
        if ta == 'hb' and tb == 'Bb':
            return -(4 / cs) * sp.Rational(ns - 1, ns) * ls * (ls + ns / Rs2) if sa == sb else 0
        if ta == 'Bb' and tb == 'hb':
            return cs * sp.Rational(ns - 1, ns) if sa == sb else 0
        return (-lt + 2 * (ns - 1) * ls / ns) if sa == sb else 0
    SA = sp.Matrix(4, 4, lambda i, j: Sb(order[i], order[j]))
    MB = Mgen(nu5, nu3, rho).extract([0, 1, 2, 3], [0, 1, 2, 3])
    diff = sp.simplify(SA - MB)
    ctrl('C2b', diff == sp.zeros(4, 4), "Mfull (hb, Bb) block = Method A's closed-form Sb, symbolically in nu5, nu3, rho "
         "(the thbar53 row is Method B's; triangular, eigenvalue nu5 + nu3)")
    # C3, C4-C6 subprocesses
    env = dict(os.environ); env['PYTHONIOENCODING'] = 'utf-8'
    for name, key, want in (('C3', 'FVS_reconcile_check.py', 'RECONCILE CHECK overall: PASS'),
                            ('C4-C6', 'FVS_A_scalar.py', None)):
        t = time.time()
        pr = subprocess.run([sys.executable, str(DER / key)], capture_output=True, text=True, encoding='utf-8',
                            env=env, cwd=str(DER))
        out = pr.stdout.splitlines()
        if want is not None:
            ok = pr.returncode == 0 and any(want in ln for ln in out)
            det = [ln for ln in out if 'overall' in ln][-1:]
        else:
            summ = [ln for ln in out if ln.startswith('SUMMARY')]
            ok = pr.returncode == 0 and bool(summ) and summ[-1].count('PASS') == 4 and 'FAIL' not in summ[-1]
            det = summ[-1:]
        ctrl(name, ok, '%s (%.0f s)' % (det[0].strip() if det else 'no summary, rc %s' % pr.returncode,
                                         time.time() - t))
    # C7, C8 on other_sectors' own lists (rho = 77/100 and rho*)
    ok7 = ok8 = True
    for rr in (sp.Rational(77, 100), RHO_STAR):
        o = other_sectors(rr, top=3)
        r = float(rr)
        vt = o['V-T']
        ok7 = ok7 and any(abs(v) < 1e-12 for v in vt) and any(abs(v - 16) < 1e-12 for v in vt) and \
            any(abs(v - 8 * r * r) < 1e-12 for v in vt)
        ok8 = ok8 and any(abs(v - 12) < 1e-12 for v in o['S-TT'])
    ctrl('C7', ok7, 'V-T lists contain the Killing x const values 0, 2 c5^2 = 16 and 2 c3^2 = 8 rho^2')
    ctrl('C8', ok8, 'S-TT list contains the Hopf mode at l = 0, m2 = 12')
    ctrl('C9', sp.Rational(-2 * 3 ** 2, 7) == sp.Rational(-18, 7),
         'transcription check: Freund-Rubin relative mode -2(p-1)^2/(q-1) = -18/7 for p = 4, q = 8')
    # C10
    ok10 = all(sum(dimH(p, k - p) for p in range(k + 1)) == (k + 1) * (k + 2) ** 2 * (k + 3) // 12
               for k in range(TAIL + 1))
    inv = [z3_invariant_dim(k) for k in range(TAIL + 1)]
    ok10 = ok10 and inv[1] == 0 and inv[2] == 8 and inv[3] == 20
    REC['quotients']['z3_invariant_dim_by_k'] = inv
    ctrl('C10', ok10, 'harmonic dimensions check; Z3-invariant dims k = 0..6: %s' % inv[:7])


# ----------------------------------------------------------------------------------------------------------------
# 5. main
# ----------------------------------------------------------------------------------------------------------------
def label_space(table, space):
    bad, marg = [], []
    for kl, L in table.items():
        if not admissible(space, *kl):
            continue
        if L['n_negative'] > 0 or L['complex']:
            tag = 'UNSTABLE-COMPLEX' if L['complex'] else 'UNSTABLE'
            bad.append(dict(kl=list(kl), tag=tag, negative=L['negative_values'], complex=L['complex_values'],
                            lowest=L['lowest']))
        elif L['zero_multiplicity'] > 0:
            marg.append(list(kl))
    lab = 'UNSTABLE' if bad else ('MARGINAL' if marg else 'STABLE')
    return dict(label=lab, unstable=bad, marginal=marg,
                n_admissible=sum(1 for kl in table if admissible(space, *kl)))


def main():
    startup()
    controls()
    save()
    say('\n================ scored grid: 0 <= k, l <= %d at rho* = %s ================' % (KMAX, RHO_STAR))
    table = {}
    for k in range(KMAX + 1):
        for l in range(LMAX + 1):
            L = level(k, l, RHO_STAR)
            table[(k, l)] = L
            say('(%d,%d) modes %d  lowest %+.12f  negative %d  complex %s  zero-mult %d  squarefree %s  eig %s'
                % (k, l, L['n_modes'], L['lowest'], L['n_negative'], L['complex'], L['zero_multiplicity'],
                   L['squarefree'], [round(float(sp.re(sp.sympify(e.split(' ')[0]))), 8) if 'numpy' not in e else e
                                     for e in L['eigenvalues']]))
    REC['scored'] = {'%d,%d' % kl: v for kl, v in table.items()}
    save()
    om = other_min(RHO_STAR)
    ok_others = all(v >= TOL_OTHER for v in om.values())
    REC['other_sectors_min'] = {'rho*': om}
    say('\nother sectors, minimum m2 up to level %d at rho*: %s -> %s'
        % (TAIL, {k: round(v, 6) for k, v in om.items()}, 'all >= 0' if ok_others else 'NEGATIVE'))
    labels = {sp_: label_space(table, sp_) for sp_ in ('S5xS3', 'N', 'N3')}
    for sp_, v in labels.items():
        say('%-6s %s  %d admissible levels; unstable %s; marginal %s'
            % (sp_, v['label'], v['n_admissible'], [(u['kl'], u['tag'], [round(x, 6) for x in u['negative']])
                                                     for u in v['unstable']], v['marginal']))
    REC['labels'] = labels
    save()
    # recorded: tail (exact), every level with max(k, l) >= 7 up to 20; lowest eigenvalue kept per level
    say('\n================ recorded: tail max(k, l) >= 7, k, l <= %d at rho* (exact) ================' % TAIL)
    tail = {}
    for k in range(TAIL + 1):
        for l in range(TAIL + 1):
            if k <= KMAX and l <= LMAX:
                continue
            L = level(k, l, RHO_STAR, digits=20)
            tail['%d,%d' % (k, l)] = dict(lowest=L['lowest'], n_negative=L['n_negative'], complex=L['complex'],
                                           zero_multiplicity=L['zero_multiplicity'])
    tneg = sorted([kl for kl, v in tail.items() if v['n_negative'] > 0 or v['complex']],
                  key=lambda s_: tuple(int(x) for x in s_.split(',')))
    REC['recorded']['tail'] = tail
    REC['recorded']['tail_unstable'] = tneg
    say('tail levels with a negative or complex root: %s' % tneg)
    save()
    # recorded: robustness set (exact) and the other sectors there
    say('\n================ recorded: robustness set (exact), 0 <= k, l <= %d ================' % KMAX)
    rob = {}
    ok_rob_others = True
    for rr in ROBUST:
        tab = {(k, l): level(k, l, rr, digits=20) for k in range(KMAX + 1) for l in range(LMAX + 1)}
        labs = {sp_: label_space(tab, sp_) for sp_ in ('S5xS3', 'N', 'N3')}
        omr = other_min(rr)
        ok_rob_others = ok_rob_others and all(v >= TOL_OTHER for v in omr.values())
        rob[str(float(rr))] = dict(lowest={'%d,%d' % kl: v['lowest'] for kl, v in tab.items()},
                                   labels={k_: dict(label=v['label'], unstable=[u['kl'] for u in v['unstable']])
                                           for k_, v in labs.items()}, other_min=omr)
        say('rho = %.6f: S5xS3 %s %s | N %s | N3 %s' % (float(rr), labs['S5xS3']['label'],
                                                        [u['kl'] for u in labs['S5xS3']['unstable']],
                                                        [u['kl'] for u in labs['N']['unstable']],
                                                        [u['kl'] for u in labs['N3']['unstable']]))
    REC['recorded']['robustness'] = rob
    save()
    # recorded: band (float) and the other sectors there
    say('\n================ recorded: band rho in [0.50, 2.64], float ================')
    band, ok_band_others = {}, True
    for i in range(0, 215):
        r = 0.50 + 0.01 * i
        neg = []
        for k in range(KMAX + 1):
            for l in range(LMAX + 1):
                lo, cx = float_lowest(k, l, r)
                if lo < -1e-10 or cx:
                    neg.append([k, l])
        band['%.2f' % r] = neg
        ok_band_others = ok_band_others and all(v >= TOL_OTHER for v in other_min(r).values())
    REC['recorded']['band_unstable_levels'] = band
    always = set(tuple(x) for x in band['0.50'])
    for v in band.values():
        always &= set(tuple(x) for x in v)
    REC['recorded']['unstable_at_every_band_rho'] = sorted(list(always))
    say('levels unstable at every band ratio: %s' % sorted(always))
    ok_all_others = ok_others and ok_rob_others and ok_band_others
    REC['other_sectors_nonnegative'] = dict(rho_star=ok_others, robustness=ok_rob_others, band=ok_band_others)
    ctrl_ok = all(v['ok'] for v in REC['controls'].values()) and ok_all_others
    verdict = ('INVALID' if not ctrl_ok else
               '(%s, %s, %s)' % (labels['S5xS3']['label'], labels['N']['label'], labels['N3']['label']))
    REC['verdict'] = verdict
    no_stable = ctrl_ok and labels['N']['label'] == 'UNSTABLE' and labels['N3']['label'] == 'UNSTABLE'
    REC['kk_line_has_no_stable_flux_vacuum'] = bool(no_stable)
    say('\nSUMMARY FVS: controls all pass = %s; other sectors non-negative (rho*, robustness, band) = %s; verdict %s; '
        'N3 at 1.24 / 1.28: %s / %s; KK line has no stable flux vacuum: %s; time %.0f s'
        % (all(v['ok'] for v in REC['controls'].values()), ok_all_others, verdict,
           rob[str(1.24)]['labels']['N3']['unstable'], rob[str(1.28)]['labels']['N3']['unstable'], no_stable,
           time.time() - T0))
    say('source_sha256 fvs_run.py (end) =', sha_file(__file__))
    save()


if __name__ == '__main__':
    main()
