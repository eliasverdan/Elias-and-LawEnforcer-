"""Test BS stage 2 driver (PROTOCOL_BS2.txt): GL-JN4's chain (rule -> core3 S2a/S2c -> record3 -> margin3) on one
engine and Lambda_b, then the ORDER input. Usage: py -3.11 -B bs_s2h.py TAG [nomargin]
TAG: CTRL (record engine, 1.5e15), H_a (bsx, 1.5e15), H_b (bsx, 1.3750e15).
Outputs: out/S2H_TAG.json, out/M2H_TAG.json, out/S2H_TAG_order_in.npz, out/S2H_TAG_log.txt."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bs_eng as BE
HE = BE.HE; E4 = BE.E4; C4 = BE.C4; gr = BE.gr; EN = BE.EN; E2 = BE.E2
OUT = HERE / 'out'
TAG = sys.argv[1]
DO_MARGIN = not (len(sys.argv) > 2 and sys.argv[2] == 'nomargin')
MODE, LB = {'CTRL': ('record', 1.5e15), 'H_a': ('bsx', 1.5e15), 'H_b': ('bsx', 1.3750292912761855e15),
            'H_a2': ('bsx', 1.5e15)}[TAG]
LOGF = open(OUT / f'S2H_{TAG}_log.txt', 'a', encoding='utf-8', newline='\n')


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True); LOGF.write(s + '\n'); LOGF.flush()


# ------------------------------------------------------------------------- the rule (gljn4_rule.rule, K-sized D)
def my_rule(R, sign=1.0):
    t0 = time.time()
    import gljn4_rule as RU
    setg = RU.ghe_setting(); p = setg['p']
    cols = [E4.u_vec(j, sign, True) for j in RU.SUB]
    eps = C4.EPSJ; y, s = setg['y'], setg['s']
    r0 = HE.evaluate(R, HE.c0_L1(R, p), y, s, want_gw=False)
    J = np.zeros((4, 4)); D = np.zeros((R.S.K, 4))
    for i, u in enumerate(cols):
        r1 = HE.evaluate(R, HE.c0_L1(R, p, eps * np.asarray(u, float)), y, s, want_gw=False)
        J[:, i] = (RU.vecE(r1['E']) - RU.vecE(r0['E'])) / eps
        D[:, i] = (np.asarray(r1['c_m']) - np.asarray(r0['c_m'])) / eps
    i = int(np.argmax(np.linalg.norm(J, axis=0)))
    r2 = HE.evaluate(R, HE.c0_L1(R, p, 2 * eps * np.asarray(cols[i], float)), y, s, want_gw=False)
    lin = float(np.abs((RU.vecE(r2['E']) - RU.vecE(r0['E'])) / (2 * eps) - J[:, i]).max() / np.abs(J[:, i]).max())
    ER6 = RU.r6_target(R, p)
    b, sv, rank, res = RU.solve_direction(J, ER6)
    bsrc = np.zeros(HE.KTOT - HE.NN)
    for k, j in enumerate(RU.SUB):
        bsrc[j - HE.NN] = b[k]
    rec = C4.load(C4.OUT / 'RULE_tied.json')
    b_rec = np.array(rec['b'], float)
    out = dict(J=J.tolist(), sv=sv.tolist(), rank=rank, residual=res, lin=lin, E_R6=np.asarray(ER6).tolist(),
               b=b.tolist(), b_src=bsrc.tolist(), b_record=b_rec.tolist(), rel_to_record=((b - b_rec) / b_rec).tolist(),
               cos_to_record=float(b @ b_rec / np.linalg.norm(b) / np.linalg.norm(b_rec)),
               ok=bool(rank == 4 and res <= C4.RULE_RES_TOL), sec=round(time.time() - t0, 1),
               dc_m_sextet={str(k): D[k].tolist() for k in BE.IXX})
    log(f"rule: sv {sv.tolist()} rank {rank} residual {res:.2e} lin {lin:.2e}; E_R6 {np.asarray(ER6).reshape(-1).tolist()}")
    log(f"   b' {b.tolist()}\n   record {b_rec.tolist()}\n   relative {out['rel_to_record']}; ok {out['ok']}")
    EN.restore_setting()
    return out


# ------------------------------------------------------------------------- record3 on the extended engine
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


def main():
    t0 = time.time()
    log(f'=== S2H {TAG} ({MODE}, Lambda_b {LB:.10e}) start {C4.utc()}')
    R = BE.make_R(MODE)
    if MODE != 'record':
        E4.record3 = record3_bs                 # core3 calls the module-level record3 (this process only)
    log(f'engine {MODE}: K {R.S.K}, n {R.C.n}, load {R.load_sec:.0f} s')
    fb_k1, f_in, _ = BE.k1_boundary()
    out = dict(tag=TAG, mode=MODE, Lb=LB, utc=C4.utc(), code=BE.code_hashes(), f_in=f_in,
               protocol_freeze=(HERE / 'FREEZE_BS2.txt').read_text(encoding='utf-8'))
    A = EN.point_A(R); sig = A['sig']
    if TAG.endswith('2'):                       # stage 3 iteration: previous final boundary, the S3 couplings f_need
        prev = TAG[:-1]
        base = E4._base_of(json.loads((OUT / f'S2H_{prev}.json').read_text(encoding='utf-8'))['s2']['final_boundary'])
        f_in = [float(x) for x in json.loads((OUT / f'S3H_{prev}.json').read_text(encoding='utf-8'))['f_need']]
        out['f_in'] = f_in; out['iteration_of'] = prev
    else:
        out['rule'] = rule = my_rule(R)
        bsrc = rule['b_src'] if rule['ok'] else C4.load(C4.GLMF / 'glhe' / 'out' / 'A.json')['b_R6']
        base = dict(p=dict(A['p']), bhat_src=[float(x) for x in bsrc], t84=1.0, sign=1.0, a=float(A['a']),
                    y=float(A['y']), s=float(A['s']), retuned=[], completed=True,
                    direction='rule' if rule['ok'] else 'A (rule failed)')
    EN.restore_setting(); EN.set_majorana(f_in); HE.LB = LB
    log(f'S2: Majorana {f_in}; Lambda_b {HE.LB:.6e}; start a {base["a"]} y {base["y"]} s {base["s"]}')
    s2 = {}
    E4.core3(R, {}, base, sig, log, s2)
    out['s2'] = s2
    fbf = s2['final_boundary']
    log(f"S2 FINAL (re-tuned {s2['retuned']}): " + E4.brief(s2['final'], fbf))
    (OUT / f'S2H_{TAG}.json').write_text(json.dumps(C4.clean(out), indent=1), encoding='utf-8', newline='\n')
    fb = E4._base_of(fbf)
    fin = s2['final']
    if fin.get('adm') and fin.get('gw_ok'):
        c0 = E4.c0_of(R, fb)
        r = HE.evaluate(R, c0, fb['y'], fb['s'], want_gw=True)
        starts, dbl, nL2 = E4.order_starts(R, r, sig)
        if 'X' in R.C.nc:
            starts = starts + sextet_starts(R)
        np.savez(OUT / f'S2H_{TAG}_order_in.npz', ce=np.asarray(r['gw']['c_e']), starts=np.array([q[2] for q in starts]),
                 names=np.array([q[0] for q in starts]), groups=np.array([q[1] for q in starts]),
                 ftol=np.array([q[3] for q in starts]), Lb=LB, mode=MODE)
        log(f'ORDER input saved ({len(starts)} starts) [{time.time() - t0:.0f} s]')
    if DO_MARGIN and fin.get('adm') and fin.get('gw_ok') and fin.get('N3_selfcons'):
        EN.restore_setting(); EN.set_majorana(f_in); HE.LB = LB
        m = E4.margin3(R, fb, sig, log)
        m['tag'] = TAG
        (OUT / f'M2H_{TAG}.json').write_text(json.dumps(C4.clean(m), indent=1), encoding='utf-8', newline='\n')
        log(f"margin: N3R {m['N3R']} (inner {m['N3R_inner']}, outer {m['N3R_outer']}); "
            + ' '.join(f"{k} {v.get('Mh')}" for k, v in m['V'].items()))
    log(f'=== S2H {TAG} done {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
