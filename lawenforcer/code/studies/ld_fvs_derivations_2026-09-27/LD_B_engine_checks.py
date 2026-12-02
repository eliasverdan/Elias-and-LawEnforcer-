"""LD_B_engine_checks.py -- Method B, engine-side items (6) and (7) for Test LD, plus controls.

No fit, no M_t, no Q solve: only coefficient-level checks.
  (6) E.ps_gauge_coeffs(E.FERMIONS_PS, scalars) for LD, LD0 (and the control LRT -> (-10,-2,-2)).
  (7) What jl_common.swap_content leaves untouched; where cW / content name enter the code path.
  Control: my own box machinery (LD_B_tensors) applied to the composite (4,1,2) carrier must give the engine's
           composite numbers c4s = 15/8, cRs = 3/4, a44 = 99/32, a4R = 9/8, aRR = 9/8, hRR = 9/8, cW = 1/2.
  Prototype of the rebinding: ps_rhs_LD(t, y, P) = E.ps_rhs + the derived covariant terms; with legs 'off' it must
           equal E.ps_rhs to rounding at random points; with 'R'/'P' the differences must equal the derived terms.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, math, pathlib, hashlib, inspect
SCRIPTS = pathlib.Path(str(_REPO / "code/scripts"))
sys.path.insert(0, str(SCRIPTS))
import numpy as np
import pt_engine as E                      # startup() NOT called
import jl_common as J                      # imports pl_common (its upper_start rebinding); startup() NOT called

rng = np.random.default_rng(927)
R2 = math.sqrt(2.0)
print('pt_engine sha256 =', hashlib.sha256((SCRIPTS / 'pt_engine.py').read_bytes()).hexdigest())
print('jl_common sha256 =', hashlib.sha256((SCRIPTS / 'jl_common.py').read_bytes()).hexdigest())
print('pl_common sha256 =', hashlib.sha256((SCRIPTS / 'pl_common.py').read_bytes()).hexdigest())
print('mp_common sha256 =', hashlib.sha256((SCRIPTS / 'mp_common.py').read_bytes()).hexdigest())

print('\n=== (6) one- and two-loop gauge coefficients from E.ps_gauge_coeffs ===')
LD = [('1', '2', '2', 1), ('10', '1', '3', 1), ('10', '3', '1', 1), ('1', '1', '3', 0.5), ('1', '3', '1', 0.5)]
LD0 = [('1', '2', '2', 1), ('10', '1', '3', 1), ('10', '3', '1', 1)]
LRT = [('1', '2', '2', 1), ('4', '1', '2', 1), ('4', '2', '1', 1), ('1', '1', '3', 0.5), ('1', '3', '1', 0.5)]
for lab, sc in (('LRT (Test M control)', LRT), ('LD', LD), ('LD0', LD0)):
    b, bab = E.ps_gauge_coeffs(E.FERMIONS_PS, sc)
    print('%-22s b = (%.10f, %.10f, %.10f)' % (lab, *b))
    print('%-22s b_ab =\n%s' % ('', np.array2string(bab, precision=6, suppress_small=True)))
print('by hand: LD  b = (-44/3 + 4 + 18/3, -22/3 + 4 + 22/3, same) = (-14/3, 4, 4) = (%.10f, 4, 4)' % (-14 / 3))
print('         LD0 b = (-14/3, -22/3 + 4 + 21/3, same) = (-14/3, 11/3, 11/3) = (%.10f, %.10f, %.10f)'
      % (-14 / 3, 11 / 3, 11 / 3))

print('\n=== (7) what swap_content changes ===')
with J.swap_content(LD) as new:
    keys = ['s_rep', 'cW', 'c4s', 'cRs', 'a44', 'a4R', 'aRR', 'hRR']
    print('inside J.swap_content(LD): scalars =', new['scalars'])
    print('   carried over UNCHANGED from the (4,1,2) composite entry:', {k: new[k] for k in keys})
    print('   b recomputed =', new['b'])
print('E.CONTENTS["general"] (the (10,1,3) values):', {k: E.CONTENTS['general'][k] for k in keys},
      ' scalars', E.CONTENTS['general']['scalars'])
src = inspect.getsource(E)
for pat in ("CONTENTS[cfg['content']]['cW']", "CONTENTS[content_name]['cW']", "content_name == 'composite'",
            "content_name != 'composite'", "C['c4s']", "C['hRR']", "C['a44']"):
    lines = [i + 1 for i, l in enumerate(src.splitlines()) if pat in l]
    print('   pt_engine lines containing %-40s %s' % (repr(pat), lines))
print('   default_cfg content =', E.default_cfg()['content'], '; mp_common/pl_common never set cfg["content"]')

print('\n=== control: own box machinery on the composite (4,1,2) carrier ===')
# (4,1,2): X^{al i}, complex 8; nu_R-line component al = 3, i with T3R = +1/2 or -1/2 (both give the same boxes)
T4, T2 = [], []
def gm(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; out.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; out.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        m[np.arange(k), np.arange(k)] = 1.0; m[k, k] = -k; m /= math.sqrt(2 * k * (k + 1)); out.append(m)
    return out
T4, T2 = gm(4), gm(2)
def rf(t): return np.block([[-t.imag, -t.real], [t.real, -t.imag]])
tX4 = [np.kron(t, np.eye(2)) for t in T4]; tXR = [np.kron(np.eye(4), t) for t in T2]
tPL = [np.kron(t, np.eye(2)) for t in T2]; tPR = [np.kron(np.eye(2), t) for t in T2]
n = 16 + 8
def asm(tx, tp):
    R = np.zeros((n, n))
    if tx is not None: R[:16, :16] = rf(tx)
    if tp is not None: R[16:, 16:] = rf(tp)
    return R
S4 = [asm(t, None) for t in tX4]; SL = [asm(None, t) for t in tPL]; SR = [asm(tXR[a], tPR[a]) for a in range(3)]
for iX in (6, 7):
    es = np.zeros(n); es[iX] = 1.0; eh = np.zeros(n); eh[16 + 1] = 1.0
    def comp(g4, gL, gR):
        th = [g4 * R for R in S4] + [gL * R for R in SL] + [gR * R for R in SR]
        vs = [R @ es for R in th]; vh = [R @ eh for R in th]
        Ns = np.array([[-2 * a @ b for b in vs] for a in vs]); Nh = np.array([[-2 * a @ b for b in vh] for a in vh])
        return dict(ls=3 * 3 * np.sum(Ns * Ns) / 6, lhs=3 * np.sum(Nh * Ns) / 2,
                    C2s=-sum((R @ R @ es) @ es for R in th),
                    MWR2=None)
    c44, cRR, c4R = comp(1, 0, 0), comp(0, 0, 1), comp(1, 0, 1)
    # W_R mass at <s> = w = 1: charged SU(2)_R eigenvalues
    phi = es.copy()
    th = [R @ phi for R in SR]
    M2 = np.array([[a @ b for b in th] for a in th])
    ev = np.sort(np.linalg.eigvalsh(M2))
    print('X component %d: c4s = %.10f cRs = %.10f a44 = %.10f a4R = %.10f aRR = %.10f hRR = %.10f  M_WR^2 (gR=1) = %s'
          ' -> cW = %.10f' % (iX, c44['C2s'], cRR['C2s'], c44['ls'], c4R['ls'] - c44['ls'] - cRR['ls'], cRR['ls'],
                              cRR['lhs'], np.round(ev, 10), math.sqrt(ev[1])))
print('engine composite:', {k: E.CONTENTS['composite'][k] for k in ('cW', 'c4s', 'cRs', 'a44', 'a4R', 'aRR', 'hRR')},
      ' (99/32 = %.10f, 9/8 = %.10f)' % (99 / 32, 9 / 8))

print('\n=== prototype rebinding ps_rhs_LD and its controls (no running) ===')
LEG = 15.0 / 4.0          # (1/2) Y2 with Y2 = (30/8) f_D^2 = (15/2) f^2 in engine units
def ps_rhs_LD(t, y, P):
    """E.ps_rhs plus the covariant (10,1,3) terms, engine units (f = f_D/sqrt2, M_N = f w).
    P['legs'] in {'off','R','P'}; in 'P' the Delta_L coupling is taken f_L = f (declared approximation, see report).
      16pi^2 d yt  += yt  * LEG * (f^2 [+ f_L^2])
      16pi^2 d ynu += ynu * (LEG - 1/2) f^2 [+ ynu * LEG f_L^2]
      16pi^2 d f   += f * (8.5 - 4) f^2
      two loop (optional P['yuk2_cov']): gauge Yukawa trace (15/2, 0, 15) f^2 [R], (15, 15, 15) f^2 [P]"""
    out = list(E.ps_rhs(t, y, P))
    legs = P.get('legs', 'off')
    if legs == 'off':
        return out
    has_s, has_N = P['has_s'], P['has_N']
    g4, gL, gR, yt, yn, f = y[0], y[1], y[2], y[3], y[4], y[5]
    if not (has_s and has_N):
        return out                    # f is switched off with s or N (as in E.ps_rhs)
    if not has_N:
        yn = 0.0
    F = f * f
    FL = F if legs == 'P' else 0.0
    K1 = E.K1
    out[3] += K1 * yt * LEG * (F + FL)
    if has_N:
        out[4] += K1 * yn * ((LEG - 0.5) * F + LEG * FL)
    out[5] += K1 * f * (8.5 - 4.0) * F
    if P.get('yuk2_cov', False) and P['gl'] >= 2:
        Yf = (7.5 * F, 0.0, 15.0 * F) if legs == 'R' else (15.0 * F, 15.0 * F, 15.0 * F)
        Yf_eng = (F / 8.0, 0.0, F / 4.0) if P.get('yuk2_f', False) else (0.0, 0.0, 0.0)
        for a, gg in enumerate((g4, gL, gR)):
            out[a] += -gg ** 3 * K1 * K1 * (Yf[a] - Yf_eng[a])
    return out

cfg = E.default_cfg()
P0 = E.ps_params(cfg, True, True)
mx = 0.0
for k in range(200):
    y = list(rng.uniform(0.2, 1.3, 6)) + list(rng.uniform(-0.3, 0.3, 3))
    P = dict(P0); P['legs'] = 'off'
    mx = max(mx, max(abs(a - b) for a, b in zip(ps_rhs_LD(0.0, y, P), E.ps_rhs(0.0, y, P0))))
print('legs off vs E.ps_rhs: max |diff| over 200 random states = %.1e' % mx)
for legs in ('R', 'P'):
    y = [0.55, 0.52, 0.52, 0.48, 0.61, 1.1, 0.01, 0.02, 0.03]
    P = dict(P0); P['legs'] = legs
    d = np.array(ps_rhs_LD(0.0, y, P)) - np.array(E.ps_rhs(0.0, y, P0))
    g4, gL, gR, yt, yn, f = y[:6]
    print('legs %s: 16pi^2 x (d yt, d ynu, d f) diffs / (yt f^2, ynu f^2, f^3) = (%.10f, %.10f, %.10f); quartic diffs %s'
          % (legs, d[3] / E.K1 / (yt * f * f), d[4] / E.K1 / (yn * f * f), d[5] / E.K1 / f ** 3,
             np.abs(d[6:]).max()))
print('expected: R (3.75, 3.25, 4.5) ; P (7.5, 7.0, 4.5)')
print('\ndone.')
