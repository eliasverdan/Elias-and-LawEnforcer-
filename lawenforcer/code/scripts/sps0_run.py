"""sps0_run.py -- controls K1-K6 and parts A-C of the frozen protocol RESULTS_2026-10-26_test_sps0.md (Test SPS-0):
a Litim-Sannino-type UV fixed point for SU(4) with N vector-like (4 + 4bar) Weyl pairs and one complex 10."""
import sys, pathlib, traceback, json
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sps0_common as pc
import numpy as np
import sympy as sp
from sps0_toys import sm_toy, su4_toy

pc.startup(__file__)
say = pc.say
REC = {'controls': {}, 'parts': {}, 'deviations': []}
STATUS = {}
K = 16 * np.pi ** 2


def check(tag, cond, detail=''):
    say(('  [PASS] ' if cond else '  [FAIL] ') + tag + (('   ' + detail) if detail else ''))
    return bool(cond)


def guarded(name):
    def deco(fn):
        def run():
            say('\n' + '=' * 100)
            say(name)
            say('=' * 100)
            try:
                ok = fn()
                STATUS[name] = 'PASS' if ok else 'FAIL'
            except Exception:
                traceback.print_exc(file=sys.stdout)
                STATUS[name] = 'INCONCLUSIVE'
            say('-> %s: %s' % (name, STATUS[name]))
        return run
    return deco


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def gauge_yuk_coeff(th, ycoefs):
    g = 0.3
    Y = th.Y(ycoefs)
    bg = th.beta_g(g, Y)
    yuk = bg - (-g ** 3 / K * th.b0() - g ** 5 / K ** 2 * th.b1())
    return -yuk * K ** 2 / g ** 3


# =====================================================================================================================
# CONTROLS
# =====================================================================================================================
@guarded('K1 SU(2) top-Yukawa toy')
def K1():
    th = sm_toy('SU2')
    g, yt, lm = 0.7, 0.9, 0.13
    Y = th.Y([yt]); L = th.L([lm])
    cY, rY = th.project_Y(th.beta_Y(g, Y)); cL, rL = th.project_L(th.beta_L(g, Y, L))
    ok = check('beta_yt', rel(cY[0].real, yt * (4.5 * yt ** 2 - 2.25 * g ** 2)) < 1e-10, '%.12g' % cY[0].real)
    ok &= check('beta_lam', rel(cL[0], 24 * lm ** 2 + 12 * lm * yt ** 2 - 6 * yt ** 4 - 9 * lm * g ** 2 + 9 / 8 * g ** 4) < 1e-10, '%.12g' % cL[0])
    ok &= check('b0 = 37/6, b1 = 371/12', rel(th.b0(), 37 / 6) < 1e-10 and rel(th.b1(), 371 / 12) < 1e-10, '%.10g %.10g' % (th.b0(), th.b1()))
    c = gauge_yuk_coeff(th, [1.0])
    ok &= check('gauge two-loop Yukawa coefficient 3/2', rel(c, 1.5) < 1e-10, '%.12g' % c)
    ok &= check('closure residuals', max(rY, rL) < 1e-12, '%.1e %.1e' % (rY, rL))
    return ok


@guarded('K2 SU(3) top-Yukawa toy')
def K2():
    th = sm_toy('SU3')
    g, yt, lm = 0.7, 0.9, 0.13
    Y = th.Y([yt]); L = th.L([lm])
    cY, rY = th.project_Y(th.beta_Y(g, Y)); cL, rL = th.project_L(th.beta_L(g, Y, L))
    ok = check('beta_yt', rel(cY[0].real, yt * (4.5 * yt ** 2 - 8 * g ** 2)) < 1e-10, '%.12g' % cY[0].real)
    ok &= check('beta_lam', rel(cL[0], 24 * lm ** 2 + 12 * lm * yt ** 2 - 6 * yt ** 4) < 1e-10, '%.12g' % cL[0])
    ok &= check('b0 = 10, b1 = 83', rel(th.b0(), 10) < 1e-10 and rel(th.b1(), 83) < 1e-10, '%.10g %.10g' % (th.b0(), th.b1()))
    c = gauge_yuk_coeff(th, [1.0])
    ok &= check('gauge two-loop Yukawa coefficient 2', rel(c, 2.0) < 1e-10, '%.12g' % c)
    return ok


@guarded('K3 flavour multiplier: one colour copy x fm = 3 equals three copies')
def K3():
    a, b = sm_toy('SU2', ncol=3, fm=1), sm_toy('SU2', ncol=1, fm=3)
    g, yt, lm = 0.6, 0.8, 0.2
    ca, _ = a.project_Y(a.beta_Y(g, a.Y([yt]))); cb, _ = b.project_Y(b.beta_Y(g, b.Y([yt])))
    la, _ = a.project_L(a.beta_L(g, a.Y([yt]), a.L([lm]))); lb, _ = b.project_L(b.beta_L(g, b.Y([yt]), b.L([lm])))
    ok = check('beta_yt equal', rel(cb[0].real, ca[0].real) < 1e-12)
    ok &= check('beta_lam equal', rel(lb[0], la[0]) < 1e-12)
    ok &= check('b0, b1 equal', rel(b.b0(), a.b0()) < 1e-12 and rel(b.b1(), a.b1()) < 1e-12)
    ok &= check('gauge Yukawa equal', rel(gauge_yuk_coeff(b, [1.0]), gauge_yuk_coeff(a, [1.0])) < 1e-12)
    return ok


SU4 = {}


@guarded('K4 SU(4) toy: closure, b0, b1(22) = -256.5, gauge-scalar coefficient -54')
def K4():
    th = su4_toy(22)
    SU4['th'] = th
    g, y, yt, u, v = 0.5, 0.3, 0.2, 0.1, -0.05
    Y = th.Y([y, yt]); L = th.L([u, v])
    _, rY = th.project_Y(th.beta_Y(g, Y)); _, rL = th.project_L(th.beta_L(g, Y, L))
    ok = check('closure', max(rY, rL) < 1e-12, '%.1e %.1e' % (rY, rL))
    okb = True
    for NF in (21, 22, 30):
        th.fm = NF
        okb &= rel(th.b0(), (41 - 2 * NF) / 3) < 1e-10
    ok &= check('b0 = (41 - 2 N_F)/3 at 21, 22, 30', okb)
    th.fm = 22
    ok &= check('b1(22) = -256.5', rel(th.b1(), -256.5) < 1e-10, '%.10g' % th.b1())
    # run 2 (deviation D1): run 1 subtracted only the g^4 term, leaving the u^2 term (+56) in; subtract it too
    a, _ = th.project_L(th.beta_L(1.0, th.Y([0, 0]), th.L([1.0, 0])))
    b, _ = th.project_L(th.beta_L(1.0, th.Y([0, 0]), th.L([0, 0])))
    c, _ = th.project_L(th.beta_L(0.0, th.Y([0, 0]), th.L([1.0, 0])))
    ok &= check('d beta_u / d u at g = 1 (gauge part) = -54', rel((a - b - c)[0], -54) < 1e-10, '%.10g' % (a - b - c)[0])
    return ok


def extract(th, fm):
    th.fm = fm

    def bL(g, y, yt, u, v):
        return th.project_L(th.beta_L(g, th.Y([y, yt]), th.L([u, v])))[0]
    C = {}
    C['A'] = bL(1.0, 0, 0, 0, 0)
    C['y4'] = bL(0, 1.0, 0, 0, 0)
    C['yt4'] = bL(0, 0, 1.0, 0, 0)
    C['y2yt2'] = bL(0, 1.0, 1.0, 0, 0) - C['y4'] - C['yt4']
    C['uu'] = bL(0, 0, 0, 1.0, 0)
    C['vv'] = bL(0, 0, 0, 0, 1.0)
    C['uv'] = bL(0, 0, 0, 1.0, 1.0) - C['uu'] - C['vv']
    lin = {}
    for name, args in (('g2', (1.0, 0, 0)), ('y2', (0, 1.0, 0)), ('yt2', (0, 0, 1.0))):
        base = bL(*args, 0, 0)
        for lname, lv in (('u', (1.0, 0)), ('v', (0, 1.0))):
            lin[(name, lname)] = bL(*args, *lv) - base - bL(0, 0, 0, *lv)
    C['lin'] = lin
    # Yukawa: K dy/dt = y (p1 y^2 + p2 yt^2 + p3 g^2); symmetric for yt
    rows, r1, r2 = [], [], []
    for (g, y, yt) in ((0.3, 0.4, 0.5), (0.5, 0.2, 0.7), (0.7, 0.6, 0.3), (0.2, 0.9, 0.4)):
        cY, _ = th.project_Y(th.beta_Y(g, th.Y([y, yt])))
        rows.append([y * y, yt * yt, g * g]); r1.append(cY[0].real / y); r2.append(cY[1].real / yt)
    C['p'] = np.linalg.lstsq(np.array(rows), np.array(r1), rcond=None)[0]
    C['q'] = np.linalg.lstsq(np.array(rows), np.array(r2), rcond=None)[0]
    return C


def beta_quartic(C, g2, y2, yt2, u, v):
    out = (C['A'] * g2 ** 2 + C['y4'] * y2 ** 2 + C['yt4'] * yt2 ** 2 + C['y2yt2'] * y2 * yt2
           + C['uu'] * u * u + C['vv'] * v * v + C['uv'] * u * v)
    for (name, lname), vec in C['lin'].items():
        x = {'g2': g2, 'y2': y2, 'yt2': yt2}[name]
        lam = {'u': u, 'v': v}[lname]
        out = out + vec * x * lam
    return out


@guarded('K5 extracted quartic coefficients reproduce a direct evaluation')
def K5():
    th = SU4['th']
    ok = True
    for fm in (1, 22):
        C = extract(th, fm)
        g, y, yt, u, v = 0.6, 0.5, 0.3, 0.2, -0.1
        d, _ = th.project_L(th.beta_L(g, th.Y([y, yt]), th.L([u, v])))
        e = beta_quartic(C, g * g, y * y, yt * yt, u, v)
        ok &= check('fm = %d' % fm, np.max(np.abs(d - e)) < 1e-10 * max(1, np.max(np.abs(d))), 'direct %s fit %s' % (d, e))
    return ok


@guarded('K6 SU(2) doublet with gauge only: no real fixed point of lambda/g^2')
def K6():
    th = sm_toy('SU2')
    # beta_lam = a lam^2 + b lam g^2 + c g^4 ; fit at g = 1
    vals = []
    for lm in (0.0, 1.0, -1.0):
        c, _ = th.project_L(th.beta_L(1.0, th.Y([0.0]), th.L([lm])))
        vals.append(c[0])
    c0 = vals[0]; a = (vals[1] + vals[2]) / 2 - c0; b = (vals[1] - vals[2]) / 2
    disc = b * b - 4 * a * c0
    return check('discriminant < 0 (a %.4g, b %.4g, c %.4g)' % (a, b, c0), disc < 0, 'disc %.6g (expected 81 - 108 = -27)' % disc)


# =====================================================================================================================
# PARTS
# =====================================================================================================================
def yukawa_branches(p, q):
    br = {'none': (0.0, 0.0), 'y only': (-p[2] / p[0], 0.0), 'yt only': (0.0, -q[2] / q[1])}
    M = np.array([[p[0], p[1]], [q[0], q[1]]])
    s = np.linalg.solve(M, -np.array([p[2], q[2]]))
    br['both'] = (s[0], s[1])
    return br


@guarded('Part A: gauge-Yukawa fixed point with one 10, N_S = N_F = 21..40')
def PA():
    th = SU4['th']
    rows = []
    exists = False
    for NF in range(21, 41):
        th.fm = NF
        rowsY, r1, r2 = [], [], []
        for (g, y, yt) in ((0.3, 0.4, 0.5), (0.5, 0.2, 0.7), (0.7, 0.6, 0.3), (0.2, 0.9, 0.4)):
            cY, _ = th.project_Y(th.beta_Y(g, th.Y([y, yt])))
            rowsY.append([y * y, yt * yt, g * g]); r1.append(cY[0].real / y); r2.append(cY[1].real / yt)
        p = np.linalg.lstsq(np.array(rowsY), np.array(r1), rcond=None)[0]
        q = np.linalg.lstsq(np.array(rowsY), np.array(r2), rcond=None)[0]
        cy, cyt = gauge_yuk_coeff(th, [1.0, 0.0]), gauge_yuk_coeff(th, [0.0, 1.0])
        b0, b1 = th.b0(), th.b1()
        for name, (ry, ryt) in yukawa_branches(p, q).items():
            if ry < -1e-12 or ryt < -1e-12:
                continue
            denom = b1 + cy * ry + cyt * ryt
            ag = -b0 / denom
            exists |= ag > 0
            rows.append({'NF': NF, 'branch': name, 'b0': b0, 'b1': b1, 'ry': ry, 'ryt': ryt, 'denom': denom, 'ag': ag})
        say('  NF %d b0 %.4f b1 %.3f | denominators: %s' % (NF, b0, b1, ', '.join('%s %.2f' % (r['branch'], r['denom']) for r in rows if r['NF'] == NF)))
    REC['parts']['A'] = {'rows': rows, 'verdict': 'GAUGE FP EXISTS' if exists else 'NO GAUGE FP'}
    say('  verdict: %s' % REC['parts']['A']['verdict'])
    return True


@guarded('Part B: flavour-symmetric matrix of 10s, b0 and the Litim-Sannino epsilon')
def PB():
    rows = []
    for NF in range(1, 13):
        b0 = 44 / 3 - 2 * NF / 3 - NF * (NF + 1) / 2
        eps = -5.5 * b0 / (44 / 3)
        rows.append({'NF': NF, 'b0': b0, 'eps': eps})
        say('  NF %2d  b0 %8.3f  eps %7.3f%s' % (NF, b0, eps, '  (AF)' if b0 > 0 else ''))
    nonaf = [r for r in rows if r['b0'] < 0]
    outside = all(r['eps'] > 0.117 for r in nonaf)
    REC['parts']['B'] = {'rows': rows, 'first_nonAF': nonaf[0] if nonaf else None,
                         'verdict': 'OUTSIDE CONTROL' if outside else 'INSIDE CONTROL for some N_F'}
    say('  verdict: %s (first non-AF: %s)' % (REC['parts']['B']['verdict'], nonaf[0] if nonaf else None))
    return True


@guarded('Part C: quartic fixed points of the 10 at an external gauge fixed point, N_S scan')
def PC():
    th = SU4['th']
    U, V, a, b = sp.symbols('U V a b')
    allfp = []
    for NS in list(range(1, 11)) + [15, 21, 30, 60]:
        C = extract(th, NS)
        p, q = C['p'], C['q']
        # symbolic betas in units of alpha_g = 1 (g2 -> 1, y2 -> a, yt2 -> b, u -> U, v -> V), all times K / alpha_g^2
        def Bq(i):
            e = (C['A'][i] + C['y4'][i] * a ** 2 + C['yt4'][i] * b ** 2 + C['y2yt2'][i] * a * b
                 + C['uu'][i] * U ** 2 + C['vv'][i] * V ** 2 + C['uv'][i] * U * V)
            for (name, lname), vec in C['lin'].items():
                x = {'g2': 1, 'y2': a, 'yt2': b}[name]
                lam = {'u': U, 'v': V}[lname]
                e += vec[i] * x * lam
            return sp.nsimplify(sp.expand(e), rational=True, tolerance=1e-9)
        bu, bv = Bq(0), Bq(1)
        p_ = [sp.nsimplify(x, rational=True, tolerance=1e-9) for x in p]
        q_ = [sp.nsimplify(x, rational=True, tolerance=1e-9) for x in q]
        by = 2 * a * (p_[0] * a + p_[1] * b + p_[2])
        byt = 2 * b * (q_[0] * a + q_[1] * b + q_[2])
        both = sp.solve([p_[0] * a + p_[1] * b + p_[2], q_[0] * a + q_[1] * b + q_[2]], [a, b], dict=True)[0]
        branches = {'y only': (-p_[2] / p_[0], 0), 'both': (both[a], both[b])}
        for name, (A0, B0) in branches.items():
            sols = sp.solve([bu.subs({a: A0, b: B0}), bv.subs({a: A0, b: B0})], [U, V], dict=True)
            found = []
            for s in sols:
                u_, v_ = complex(sp.N(s[U], 30)), complex(sp.N(s[V], 30))
                if abs(u_.imag) > 1e-12 or abs(v_.imag) > 1e-12:
                    continue
                u_, v_ = u_.real, v_.real
                J = sp.Matrix([by, byt, bu, bv]).jacobian([a, b, U, V]).subs({a: A0, b: B0, U: u_, V: v_})
                Jn = np.array(J.evalf(), dtype=float)
                w, vecs = np.linalg.eig(Jn)
                yk = sorted(np.linalg.eigvals(Jn[:2, :2]).real.tolist())
                qk_w, qk_v = np.linalg.eig(Jn[2:, 2:])
                rel_dirs = [(float(qk_w[k].real), [float(x) for x in qk_v[:, k].real]) for k in range(2) if qk_w[k].real < 0]
                bnd = (u_ + v_ > 0) and (u_ + v_ / 4 > 0)
                fp = {'NS': NS, 'branch': name, 'ry': float(A0), 'ryt': float(B0), 'U': u_, 'V': v_, 'bounded': bnd,
                      'side': 'rank-one' if v_ < 0 else 'spread', 'yukawa_exps': yk,
                      'quartic_exps': sorted(qk_w.real.tolist()), 'relevant_quartic_dirs': rel_dirs}
                found.append(fp); allfp.append(fp)
            say('  NS %2d %-6s r=(%.4f, %.4f): %s' % (NS, name, float(A0), float(B0),
                ' | '.join('U %.4f V %.4f %s %s yuk %s quart %s rel-dirs(U,V) %s' % (
                    f['U'], f['V'], 'bounded' if f['bounded'] else 'UNBOUNDED', f['side'],
                    [round(x, 3) for x in f['yukawa_exps']], [round(x, 3) for x in f['quartic_exps']],
                    [[round(x, 3) for x in d[1]] for d in f['relevant_quartic_dirs']]) for f in found) if found else 'no real quartic FP'))
    bfp = [f for f in allfp if f['bounded']]
    if not bfp:
        verdict = 'C-NONE'
    else:
        sides = {f['side'] for f in bfp}
        verdict = 'C-D5' if sides == {'rank-one'} else ('C-ANTI' if sides == {'spread'} else 'C-MIXED')
        pred = any(len(f['relevant_quartic_dirs']) == 0 for f in bfp)
        verdict += ', PREDICTED' if pred else ', NOT PREDICTED'
    REC['parts']['C'] = {'fixed_points': allfp, 'verdict': verdict,
                         'NS_with_bounded_fp': sorted({f['NS'] for f in bfp})}
    say('  verdict: %s; N_S with a real bounded FP: %s' % (verdict, REC['parts']['C']['NS_with_bounded_fp']))
    return True


for fn in (K1, K2, K3, K4, K5, K6, PA, PB, PC):
    fn()

say('\n' + '=' * 100)
say('SUMMARY')
say('=' * 100)
for k, v in STATUS.items():
    say('  %-90s %s' % (k[:90], v))
ctrl = all(v == 'PASS' for k, v in STATUS.items() if k.startswith('K'))
REC['verdict'] = {'controls': 'PASS' if ctrl else 'FAIL',
                  'A': REC['parts'].get('A', {}).get('verdict', 'INCONCLUSIVE') if ctrl else 'VOID',
                  'B': REC['parts'].get('B', {}).get('verdict', 'INCONCLUSIVE') if ctrl else 'VOID',
                  'C': REC['parts'].get('C', {}).get('verdict', 'INCONCLUSIVE') if ctrl else 'VOID',
                  'status': dict(STATUS)}
say('VERDICT', REC['verdict'])
pc.save_json('sps0_run.json', REC)
