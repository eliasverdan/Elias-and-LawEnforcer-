"""Test WR machinery (rules and labels: ../PROTOCOL_WR.txt). The adopted benchmark H_b (Test BS stage 2: content BS1
with the colour sextet, Lambda_b = 1.3750292912761855e15 GeV, K1's Majorana couplings) re-solved at other boundary
weights (pF, pS) with the mixing E_ud(m_R) held at H_b's value (Rule S, Audit AA-R s.2; Check ST-E's res4/solve4/
cont_solve), then GL-JN4's record (Test BS's record3 on the extended engine), margin3 (V0-V7 and the scale row, as
aar_run.py), and ORDER (GL-JN4's order_starts + Test BS's 24 sextet starts; bs_order.py's minimiser and D5 test).

Read-only imports: Test BS's bs_eng (and through it GL-JN4, GL-JN2, GL-JN, GL-HE). Two short functions of Test BS's
bs_s2h.py (record3_bs, sextet_starts) are COPIED here verbatim, because bs_s2h.py runs a driver at import time
(it reads sys.argv and opens a log in its own folder). Nothing outside this folder is written."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
import sys, math, json, time, pathlib, hashlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
BSW = NOTES / 'benchmark_sextet_bs_2026-11-25' / 'working'
sys.path.insert(0, str(BSW))
import numpy as np                                  # noqa: E402
from scipy.optimize import root                     # noqa: E402
import bs_eng as BE                                 # noqa: E402 (read-only)
HE = BE.HE; E4 = BE.E4; C4 = BE.C4; gr = BE.gr; EN = BE.EN; E2 = BE.E2; NN = HE.NN
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
MARK = b'----- marker: everything above this line is frozen -----'

BSOUT = BSW / 'out'
S2H = json.loads((BSOUT / 'S2H_H_b.json').read_text(encoding='utf-8'))
M2H = json.loads((BSOUT / 'M2H_H_b.json').read_text(encoding='utf-8'))
LB_B = float(S2H['Lb'])                             # 1.3750292912761855e15
F_IN = [float(x) for x in S2H['f_in']]              # K1's Majorana couplings (H_b is joint with them)
FIN = E4._base_of(S2H['s2']['final_boundary'])      # H_b's final boundary (rule direction, t84 1, a re-tuned)
HB_FINAL = S2H['s2']['final']
E_TGT = float(HB_FINAL['lowE']['E'][0][1])          # H_b's mixing entry E_ud(m_R) (row u = Phi, column d = Sigma)
MH_HB = float(HB_FINAL['Mh_dK1'])
BASE = (1.0, 0.3, 0.9)                              # (lambda_N, pF, pS) at H_b
X_HB = (FIN['a'], FIN['y'], FIN['s'], 1.0)
R = None; SIG = None


def log(*a):
    print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True)


def setting():
    EN.restore_setting(); EN.set_majorana(F_IN); HE.LB = LB_B; HE.LN = 1.0


def load_engine():
    global R, SIG
    if R is None:
        R = BE.make_R('bsx')
        E4.record3 = record3_bs                     # (this process only; core3 is not called here)
        setting()
        SIG = EN.point_A(R)['sig']
        setting()
    return R


def prefix():
    w = HERE.parent / 'FREEZE_WR.txt'; pr = HERE.parent / 'PROTOCOL_WR.txt'
    if not (w.exists() and pr.exists()):
        return None
    b = pr.read_bytes(); h = hashlib.sha256(b[:b.index(MARK)]).hexdigest()
    assert h in w.read_text(encoding='utf-8'), 'PROTOCOL_WR changed after the freeze'
    return h


def provenance():
    out = {}
    for m in list(sys.modules.values()):
        f = getattr(m, '__file__', None)
        if f and str(NOTES.parent) in str(pathlib.Path(f).resolve()):
            q = pathlib.Path(f).resolve()
            out[str(q.relative_to(NOTES.parent)).replace('\\', '/')] = hashlib.sha256(q.read_bytes()).hexdigest()
    return out


# ----------------------------------------------------------------------------- copied from bs_s2h.py (verbatim)
def record3_bs(R, CTX, fb, sig, log=None):
    c0 = E4.c0_of(R, fb)
    rec = E2.record2(R, c0, sig, fb['y'], fb['s'], log=log)
    rec['boundary'] = dict(p=dict(fb['p']), a=fb['a'], completed=bool(fb.get('completed', True)),
                           sign=float(fb.get('sign', 1.0)), t84=float(fb.get('t84', 1.0)),
                           b_nonzero=E4.nonzero(fb['a'] * E4.bvec(fb)))
    if not rec.get('adm'):
        rec['parity_ok'] = False
        return rec
    r = HE.evaluate(R, c0, fb['y'], fb['s'], want_gw=True)
    pl = BE.parity_check(R, c0); pm = BE.parity_check(R, r['c_m'])
    rec['parity'] = dict(at_Lb=pl, at_mR=pm, map='extended content own parity (X -> X)')
    rec['parity_ok'] = bool(pl['dV'] <= C4.PAR_TOL)
    rec['lowE'] = E4.low_energy(r, sig)
    m4 = rec['base'].get('M4_eig')
    if m4:
        gap = float(m4[1] - m4[0])
        rec['second_doublet'] = dict(M4_eig=[float(x) for x in m4], gap=gap,
                                     M_over_mR=(math.sqrt(gap) * r['gw']['v'] / BE.MR if gap > 0 and r['gw']['v'] else None))
    if rec.get('gw_ok'):
        ce = r['gw']['c_e']
        rec['hess_mirror'] = E4.hess_at(R, ce, R.S.sp['D5_L'])
        rec['spectrum_mu_e'] = BE.spectrum(R, r['gw'])
        if log:
            hm = rec['hess_mirror']
            log(f"   parity (own map) at Lambda_b {pl['dV']:.2e}, at m_R {pm['dV']:.2e}; mirror: negative {hm['n_neg']}, "
                f"lowest {hm['lowest_nonzero']:+.7f}; sextet M/M_WR "
                f"{[q['M_over_MWR'] for q in rec['spectrum_mu_e'].get('X', [])]}")
    return rec


def sextet_starts(R):
    C = R.C; S = R.S; n = S.nD5; nL = S.sp['D5_L']; sp = S.sp; sg = gr.sigma_starts(S)
    u = lambda x: x / np.linalg.norm(x)

    def Xpair(i, j):
        T = np.zeros((4, 4), complex); T[i, j] = 1.0; T[j, i] = -1.0
        return u(C.assemble({'X': T}))
    rng = np.random.default_rng(25112625)
    X = {'X01': Xpair(0, 1), 'X03': Xpair(0, 3), 'X23': Xpair(2, 3)}
    for j in range(3):
        A = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); X[f'Xrand{j}'] = u(C.assemble({'X': A - A.T}))
    st = [(k, 'sextet', v, 1e-14) for k, v in X.items()]
    for k, v in X.items():
        st.append((f'D5_R+0.3 {k}', 'sextet', n + 0.3 * v, 1e-14))
    st.append(('D5_R+D5_L+0.3 X01', 'sextet', (n + nL) / math.sqrt(2) + 0.3 * X['X01'], 1e-14))
    st.append(('D5_R+D5_L+0.3 X03', 'sextet', (n + nL) / math.sqrt(2) + 0.3 * X['X03'], 1e-14))
    st.append(('Phi_up+X01', 'sextet', u(sp['Phi_up']) + X['X01'], 1e-14))
    st.append(('Sig15_up+X03', 'sextet', u(sg['Sig15_up']) + X['X03'], 1e-14))
    st.append(('rank2colour_R+0.3 X01', 'sextet', u(sp['rank2colour_R']) + 0.3 * X['X01'], 1e-14))
    st.append(('D5_L+0.3 X03', 'sextet', nL + 0.3 * X['X03'], 1e-14))
    mX = C.mask('X')
    for j in range(2):
        k = np.zeros(C.n); k[mX] = rng.normal(size=mX.sum()); k -= (k @ n) * n
        st.append((f'kickD5_X{j}', 'sextet', n + 1e-2 * k / np.linalg.norm(k), 1e-15))
    for j in range(4):
        x = rng.normal(size=C.n); rest = np.linalg.norm(x[~mX]); x[mX] *= 0.5 * rest / np.linalg.norm(x[mX])
        st.append((f'random all + X {j}', 'sextet', x, 1e-14))
    return [(nm, g, v / np.linalg.norm(v), ft) for nm, g, v, ft in st]


# ----------------------------------------------------------------------------- the re-solve (Check ST-E's, at H_b)
def pdict(spec):
    lA, pF, pS = spec
    return dict(pF=float(pF), q=float(pS) / float(pF), sAF=1.0, sAS=1.0, sFS=1.0)


def boundary(spec, x):
    fb = dict(FIN); fb['p'] = pdict(spec); fb['retuned'] = []
    fb.update(t84=float(x[3]), sign=1.0, completed=True, a=float(x[0]), y=float(x[1]), s=float(x[2]))
    return fb


def res4(spec, x):
    HE.LN = float(spec[0]); HE.LB = LB_B
    fb = boundary(spec, x)
    r = HE.evaluate(R, E4.c0_of(R, fb), fb['y'], fb['s'], want_gw=False)
    if not r['adm']:
        return None
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], SIG)
    return np.array([lf['y'] - fb['y'], lf['s'] - fb['s'], lf['RG'], float(np.real(np.asarray(r['E']))[0, 1]) - E_TGT])


SCALE = np.array([1.0, 100.0, 1.0, 10.0])


def solve4_at(spec, x0):
    def f(x):
        r = res4(spec, x)
        return np.array([1e3] * 4) if r is None else r * SCALE
    sol = root(f, np.array(x0, float), method='hybr', options=dict(xtol=1e-13, factor=0.1))
    r = res4(spec, sol.x)
    ok = bool(r is not None and np.abs(r).max() <= 1e-10)
    return dict(a=float(sol.x[0]), y=float(sol.x[1]), s=float(sol.x[2]), t84=float(sol.x[3]),
                resid=(None if r is None else [float(q) for q in r]), nfev=int(sol.nfev), ok=ok)


def cont_solve(spec1, spec0=BASE, x0=X_HB, step0=0.25, max_fail=8):
    """(a, y, s, t84) at spec1 by continuation from (spec0, x0) along the straight line in the logs of
    (lambda_N, pF, pS); first step step0, the step halved at a failed solve and doubled (up to step0) after two
    successes in a row; at most max_fail failed solves."""
    l0 = np.log(np.array(spec0, float)); l1 = np.log(np.array(spec1, float))
    x = tuple(float(q) for q in x0); t = 0.0; step = step0; nfail = 0; nok = 0; path = []; sol = None
    if np.allclose(l0, l1):
        s_ = solve4_at(tuple(spec1), x)
        path.append(dict(t=1.0, spec=list(spec1), ok=s_['ok'], resid=s_['resid']))
        return (s_ if s_['ok'] else None), path
    while t < 1.0 - 1e-12:
        tn = min(1.0, t + step)
        sp = tuple(float(q) for q in np.exp(l0 + tn * (l1 - l0))) if tn < 1.0 else tuple(float(q) for q in spec1)
        s_ = solve4_at(sp, x)
        if not s_['ok']:
            path.append(dict(t=tn, spec=sp, fail=True, resid=s_['resid']))
            log(f'   continuation: t {tn:.4f} FAILED (resid {s_["resid"]}); step halved')
            step *= 0.5; nfail += 1; nok = 0
            if nfail > max_fail:
                return None, path
            continue
        sol = s_; x = (sol['a'], sol['y'], sol['s'], sol['t84']); t = tn; nok += 1
        if nok >= 2:
            step = min(step0, 2 * step)
        path.append(dict(t=tn, spec=sp, a=x[0], y=x[1], s=x[2], t84=x[3], nfev=sol['nfev']))
        log(f'   continuation: t {tn:.4f} lA {sp[0]:.4g} pF {sp[1]:.4g} pS {sp[2]:.4g} -> a {x[0]:.8f} y {x[1]:.8f} '
            f's {x[2]:.8f} t84 {x[3]:.8f} [nfev {sol["nfev"]}]')
    return sol, path


# ----------------------------------------------------------------------------- record, margin, ORDER
def record_flags(spec, fb):
    setting(); HE.LN = float(spec[0])
    rec = record3_bs(R, {}, fb, SIG, log=log)
    flags = dict(F=bool(rec.get('N3_selfcons')), N1=bool(rec.get('N1')), N2_hess=bool(rec.get('N2_hess')),
                 N3=bool(rec.get('N3')), N4=bool(rec.get('N4')), parity_ok=bool(rec.get('parity_ok')))
    return rec, flags


def margin(fb):
    setting()
    return json.loads(json.dumps(E4.margin3(R, fb, SIG, log, v47=('V4', 'V5', 'V6', 'V7'), do_scale=True),
                                 default=float))


def all_starts(fb):
    setting()
    r = HE.evaluate(R, E4.c0_of(R, fb), fb['y'], fb['s'], want_gw=True)
    starts, dbl, nL2 = E4.order_starts(R, r, SIG)
    starts = starts + sextet_starts(R)
    return r, starts


def rset(n):
    """the ORDER depth used at every grid point (protocol s.5): starts 0-19 (every special orbit of GL-S's list:
    D5, its mirror, Phi, Sigma, the charge-breaking and colour-breaking specials) and every fourth start."""
    return [i for i in range(n) if i < 20 or i % 4 == 0]


def order(fb, which='R', only=None, log_rows=True):
    S = R.S; C = S.C
    r, starts = all_starts(fb)
    ce = np.asarray(r['gw']['c_e'])
    fv = gr.FastVS(S, ce)
    n = S.nD5; nL = S.sp['D5_L']
    vD5 = float(fv.val_grad(n[None, :])[0][0]); vD5L = float(fv.val_grad(nL[None, :])[0][0])
    idx = (only if only is not None else (rset(len(starts)) if which == 'R' else list(range(len(starts)))))
    rows = []
    for i in idx:
        nm, grp, x0, ft = starts[i]
        t1 = time.time()
        v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=float(ft))[0]
        info = gr.orbit_info_S(S, x)

        def isd5(info, x):
            nX = float(np.sqrt(sum(np.linalg.norm(C.tensor(x, f)) ** 2 for f in ('X', 'Y', 'Z') if f in C.nc)))
            big = max(info['normR'], info['normL'])
            return bool(gr.is_D5_S(info) and nX < 1e-5 * big), nX
        d5, nX = isd5(info, x)
        row = dict(i=i, name=nm, group=grp)
        if not d5 and abs(float(v) - vD5) < 1e-9:
            # an end within 1e-9 of V(D5) that misses the D5 test is continued with tighter tolerances (Check ST's D1)
            v2, x2 = gr.sphere_min_lbfgs(fv, np.array([x]), gtol=1e-14, ftol=1e-22)[0]
            row['first_stop'] = dict(value=float(v), isD5=False)
            v, x = v2, x2; info = gr.orbit_info_S(S, x); d5, nX = isd5(info, x)
        row.update(value=float(v), isD5=d5, side=('R' if info['normR'] >= info['normL'] else 'L'),
                   normR=info['normR'], normL=info['normL'], normP=info['normP'], normS=info['normS'], normX=nX,
                   stab=info['stab'], sec=round(time.time() - t1, 1))
        rows.append(row)
        if log_rows:
            log(f"  [{i:3d}] {grp:8s} {nm}: V {row['value']:+.4e} D5 {row['isD5']} ({row['side']}) |P| {info['normP']:.3f} "
                f"|S| {info['normS']:.3f} |X| {nX:.3f} [{row['sec']:.0f} s]")
    low = min(rows, key=lambda z: z['value'])
    nd = [z for z in rows if not z['isD5']]
    lnd = min(nd, key=lambda z: z['value']) if nd else None
    return dict(depth=which, n_starts=len(starts), n_run=len(rows), rows=rows, lowest=low,
                OR=bool(low['isD5'] and all(z['value'] >= vD5 - 1e-9 for z in nd)),
                lowest_nonD5=(None if lnd is None else dict(value=lnd['value'], name=lnd['name'], i=lnd['i'],
                                                             gap=lnd['value'] - vD5, normP=lnd['normP'],
                                                             normS=lnd['normS'], normX=lnd['normX'])),
                V_D5=vD5, V_D5L=vD5L, mu_e=float(r['gw']['mu_e']))


# ----------------------------------------------------------------------------- standing (aar_run.py's rows)
def standing(m):
    """N3R (margin3's), the scale row with B recomputed inside 122.2-128.2, and the signed margin (GeV) by which the
    standing holds (> 0) or is lost (< 0): V0-V3 against 123.2-127.2, V4-V7 and the row against 122.2-128.2."""
    V = m['V']; row = [q['Mh_B_mu'] for q in m['scale']]
    lo, hi = C4.MH_WINDOW; rlo, rhi = C4.MH_ROOM
    marg = []
    for nm in ('V0', 'V1', 'V2', 'V3'):
        x = V.get(nm, {}).get('Mh')
        if x is not None:
            marg.append((min(x - rlo, rhi - x), nm))
    for nm in ('V4', 'V5', 'V6', 'V7'):
        x = V.get(nm, {}).get('Mh')
        if x is not None:
            marg.append((min(x - lo, hi - x), nm))
    for q in m['scale']:
        marg.append((min(q['Mh_B_mu'] - lo, hi - q['Mh_B_mu']), 'row x %.2f' % q['x']))
    worst = min(marg)
    row_in = bool(all(C4.in_window(x, C4.MH_WINDOW) for x in row))
    return dict(N3R=bool(m.get('N3R')), N3R_defined=bool(m.get('N3R_defined')), ROW_IN=row_in,
                STANDING=bool(m.get('N3R') and row_in), margin=float(worst[0]), margin_at=worst[1],
                row=[float(x) for x in row], V={k: (V[k].get('Mh') if isinstance(V[k], dict) else None) for k in V},
                usable={k: V[k].get('usable') for k in V if isinstance(V[k], dict)})
