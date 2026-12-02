"""Test GL-JN4: the rule for the direction (protocol s.3.3). GL-HE's stage 'A' (N/gl_mechanisms_2026-11-06/glhe/
glhe_run.py, sha256 3700a825...9d21: its functions vecE, response, r6_target and the least-squares step, COPIED here
because glhe_run.py runs a stage on import and asserts GL-HE's own freeze), with one change: the columns of the
response are general 108-vectors, so that each of the four entries 84, 85, 86, 93 can be moved together with its
parity partner (the tied vectors u_j of gljn4_eng.u_vec). With unit vectors e_j as columns it is GL-HE's own
response (control C3).

GL-HE's setting, unchanged: p = P134 (point A's five L1 numbers), (y, s) and sig of R6, zero charged couplings at
the base point, finite-difference step EPSJ = 1e-3, Majorana setting 0.4 x (1, 1, 1) (glhe_lib.ST as imported),
Lambda_b = 1.5e15 GeV, target E_R6 = r6_target(p)."""
import sys, math, time
sys.dont_write_bytecode = True
import numpy as np
import gljn4_common as C4
import gljn4_eng as E4

HE = E4.HE; EN = E4.EN
RL = HE.RL; G = HE.G
NN = HE.NN
JSET = [84, 85, 86, 90, 93, 94, 96]        # GL-HE's E-feeding set (glhe_run.py asserts it); used in control C3
SUB = [84, 85, 86, 93]                     # one invariant per E entry (GL-HE protocol s.3.2)
PINS = E4.PINS
OUT = C4.OUT


def vecE(Em):
    return np.real(np.asarray(Em)).reshape(-1)


def ghe_setting():
    """GL-HE's own setting, asserted (the worker may have run a job with other Majorana couplings before)."""
    EN.restore_setting()
    st = HE.ST
    assert abs(st.fm - 0.4) < 1e-15 and st.pat == 'D' and HE.LB == 1.5e15, (st.fm, st.pat, HE.LB)
    assert HE.P134 == dict(pF=0.3, q=3.0, sAF=1.0, sAS=1.0, sFS=1.0)
    return dict(p=dict(HE.P134), y=float(HE.R6['y']), s=float(HE.R6['s']), sig=int(HE.R6['sig']), fm=float(st.fm),
                pat=st.pat, Lb=float(HE.LB), eps=C4.EPSJ)


def response(R, p, y, s, cols, eps=None):
    """J[:, i] = d vec E(m_R) / d (coefficient of cols[i]) (finite difference, step eps, at fixed (y, s), from zero
    charged couplings); also d c_m / d (coefficient) (191 x m), and a linearity check at 2 eps for the largest
    column. glhe_run.response with general columns."""
    eps = C4.EPSJ if eps is None else eps
    r0 = HE.evaluate(R, HE.c0_L1(R, p), y, s, want_gw=False)
    m = len(cols)
    J = np.zeros((4, m)); D = np.zeros((HE.KTOT, m)); imag = 0.0
    for i, u in enumerate(cols):
        r1 = HE.evaluate(R, HE.c0_L1(R, p, eps * np.asarray(u, float)), y, s, want_gw=False)
        J[:, i] = (vecE(r1['E']) - vecE(r0['E'])) / eps
        D[:, i] = (np.asarray(r1['c_m']) - np.asarray(r0['c_m'])) / eps
        imag = max(imag, float(np.abs(np.imag(r1['E'])).max()))
    i = int(np.argmax(np.linalg.norm(J, axis=0)))
    r2 = HE.evaluate(R, HE.c0_L1(R, p, 2 * eps * np.asarray(cols[i], float)), y, s, want_gw=False)
    lin = float(np.abs((vecE(r2['E']) - vecE(r0['E'])) / (2 * eps) - J[:, i]).max() / np.abs(J[:, i]).max())
    return dict(J=J, D=D, c_m0=np.asarray(r0['c_m']), E0=vecE(r0['E']), imag=imag, lin=lin, lin_col=i)


def r6_target(R, p):
    """GL-HR's declared E at R6 (rank one, model G), on this model with zero charged couplings (glhe_run.r6_target)."""
    r = HE.evaluate(R, HE.c0_L1(R, p), HE.R6['y'], HE.R6['s'], want_gw=False)
    le = RL.light_eval(np.real(r['Mu']), np.real(r['Md']), HE.R6['y'], HE.R6['s'], HE.R6['sig'])
    LS, u0 = G.light_from(R.hs, r['bl'], le['d'], math.atan(le['tb']), HE.R6['y'], HE.R6['s'])
    return np.real(LS['M4'][:2, 2:])


def solve_direction(J, ER6):
    """the least-squares solution of J b = vec E_R6, with the singular values, the rank (GL-HE's threshold) and the
    relative residual."""
    t = np.asarray(ER6, float).reshape(-1)
    sv = np.linalg.svd(J, compute_uv=False)
    rank = int((sv > C4.RULE_RANK_TOL * sv[0]).sum())
    b, *_ = np.linalg.lstsq(J, t, rcond=None)
    res = float(np.linalg.norm(J @ b - t) / np.linalg.norm(t))
    return b, sv, rank, res


def rule(R, sign=1.0, tied=True, log=None):
    """The rule: the response of E(m_R) to the four (tied) vectors in GL-HE's setting, and the least-squares
    direction. Returns a dict; ok = rank 4 and residual <= C4.RULE_RES_TOL."""
    t0 = time.time()
    setg = ghe_setting()
    p = setg['p']
    cols = [E4.u_vec(j, sign, tied) for j in SUB]
    rsp = response(R, p, setg['y'], setg['s'], cols)
    ER6 = r6_target(R, p)
    b, sv, rank, res = solve_direction(rsp['J'], ER6)
    bsrc = np.zeros(HE.KTOT - NN)
    for i, j in enumerate(SUB):
        bsrc[j - NN] = b[i]
    bfull = sum(b[i] * cols[i] for i in range(4))
    assert np.abs(bfull - (E4.complete(bsrc, sign) if tied else bsrc)).max() < 1e-15
    A = C4.load(C4.GLMF / 'glhe' / 'out' / 'A.json')
    bA = np.array(A['b_R6'], float)
    b_A = np.array([bA[j - NN] for j in SUB])
    cosang = float(b @ b_A / (np.linalg.norm(b) * np.linalg.norm(b_A)))
    out = dict(sign=float(sign), tied=bool(tied), setting=setg, SUB=SUB, J=rsp['J'].tolist(), J_sv=sv.tolist(),
               J_rank=rank, J_cond=float(sv[0] / sv[-1]), residual=res, lin=rsp['lin'], lin_col=SUB[rsp['lin_col']],
               imag=rsp['imag'], E_R6=np.asarray(ER6).tolist(), E0_max=float(np.abs(rsp['E0']).max()),
               b=b.tolist(), b_src=bsrc.tolist(), b_full=bfull.tolist(), b_full_nonzero=E4.nonzero(bfull),
               b_A=b_A.tolist(), ratio_to_A=(b / b_A).tolist(), cos_angle_to_A=cosang,
               norm_ratio_to_A=float(np.linalg.norm(b) / np.linalg.norm(b_A)),
               dc_m_charged={str(j): {str(k): float(rsp['D'][k, i]) for k in C4.SRC + C4.PART}
                             for i, j in enumerate(SUB)},
               ok=bool(rank == 4 and res <= C4.RULE_RES_TOL), sec=round(time.time() - t0, 1))
    if log:
        log(f"rule (sign {sign:+.0f}, tied {tied}): J' singular values {sv.tolist()} rank {rank} cond "
            f"{out['J_cond']:.4f}; residual {res:.3e}; linearity (2 eps, column {out['lin_col']}) {rsp['lin']:.3e}; "
            f"imag {rsp['imag']:.1e}")
        log(f"   E_R6 {np.asarray(ER6).reshape(-1).tolist()}")
        log(f"   b' (84, 85, 86, 93) {b.tolist()}")
        log(f"   A's  (84, 85, 86, 93) {b_A.tolist()}")
        log(f"   ratio b'/b_A {(b / b_A).tolist()}; |b'|/|b_A| {out['norm_ratio_to_A']:.6f}; cos of the angle "
            f"{cosang:.8f} -> rule {'ok' if out['ok'] else 'FAILED'} [{out['sec']} s]")
    return out


def rule_job(R, CTX, log, run, sign):
    """decisive (sign +1; out/RULE_tied.json) or reported (sign -1; out/RULE_opp.json): the rule on the tied vectors.
    Never overwritten; if the output exists nothing is done."""
    h = C4.assert_frozen(PINS, C4.ENGINE_SOURCES)
    name = 'RULE_tied' if sign > 0 else 'RULE_opp'
    if (OUT / f'{name}.json').exists():
        log(f'{name}.json exists: nothing to do'); return None
    try:
        out = rule(R, sign=sign, tied=True, log=log)
    finally:
        EN.restore_setting()
    out.update(utc=C4.utc(), frozen_prefix_sha256=h, code=C4.code_hashes(), run=run)
    C4.dump(OUT / f'{name}.json', out)
    return out
