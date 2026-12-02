"""Test BS driver: one record per call. Usage: py -3.11 -B bs_run.py TAG
TAG: C0 (record engine at K1), C0p (patched path, 191, no X), BS1a (bsx, Lambda_b 1.5e15), BS1b (bsx, Lambda_b re-set
so that M_WR/m_R = K1's), NOA_a (bsx_noA at 1.5e15; information only).
Writes out/TAG.json and out/TAG_order_in.npz (GW coefficients and the ORDER starts)."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bs_eng as BE
HE = BE.HE; E4 = BE.E4; C4 = BE.C4; gr = BE.gr
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
TAG = sys.argv[1]
MODE = {'C0': 'record', 'C0p': 'patched191', 'BS1a': 'bsx', 'BS1b': 'bsx', 'NOA_a': 'bsx_noA', 'NOA_b': 'bsx_noA', 'BS2a': 'bs2', 'BS2b': 'bs2'}[TAG]
LOG = open(OUT / f'{TAG}_log.txt', 'a', encoding='utf-8', newline='\n')


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True); LOG.write(s + '\n'); LOG.flush()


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
    st = []
    for k, v in X.items():
        st.append((k, 'sextet', v, 1e-14))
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


def sextet_starts2(R):
    """BS2: starts in Y (= X_R), Z (= X_L), D5 + sextet, rank-one full-block (entangled colour-weak) starts, kicks."""
    C = R.C; S = R.S; n = S.nD5; nL = S.sp['D5_L']
    u = lambda x: x / np.linalg.norm(x)
    rng = np.random.default_rng(26112602)

    def pair(nm, i, j):
        T = np.zeros((4, 4), complex); T[i, j] = 1.0; T[j, i] = -1.0
        return u(C.assemble({nm: T}))

    def rnd(nm):
        A = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); return u(C.assemble({nm: A - A.T}))
    Y = {'Y01': pair('Y', 0, 1), 'Y03': pair('Y', 0, 3), 'Y23': pair('Y', 2, 3), 'Yrand0': rnd('Y'), 'Yrand1': rnd('Y'),
         'Z01': pair('Z', 0, 1), 'Zrand0': rnd('Z')}
    st = [(k, 'sextet', v, 1e-14) for k, v in Y.items()]
    for k in ('Y01', 'Y03', 'Yrand0', 'Z01'):
        st.append((f'D5_R+0.3 {k}', 'sextet', n + 0.3 * Y[k], 1e-14))
    st.append(('D5_L+0.3 Z01', 'sextet', nL + 0.3 * Y['Z01'], 1e-14))
    st.append(('D5_R+D5_L+0.3 Y03+0.3 Z01', 'sextet', (n + nL) / math.sqrt(2) + 0.3 * Y['Y03'] + 0.3 * Y['Z01'], 1e-14))
    e = lambda i, a: np.eye(8)[2 * i + a].astype(complex)
    for nm, v in (('(e30+e21)', e(3, 0) + e(2, 1)), ('(e30+0.5 e21)', e(3, 0) + 0.5 * e(2, 1)),
                  ('(e30+e01)', e(3, 0) + e(0, 1))):
        st.append((f'full-block rank one {nm}', 'sextet', C.assemble_full('R', np.outer(v, v)), 1e-14))
    for j in range(3):
        v = rng.normal(size=8) + 1j * rng.normal(size=8)
        st.append((f'full-block rank one random {j}', 'sextet', C.assemble_full('R', np.outer(v, v)), 1e-14))
    for blk, reps in (('Y', 2), ('Z', 1)):
        m = C.mask(blk)
        for j in range(reps):
            k = np.zeros(C.n); k[m] = rng.normal(size=m.sum()); k -= (k @ n) * n
            st.append((f'kickD5_{blk}{j}', 'sextet', n + 1e-2 * k / np.linalg.norm(k), 1e-15))
    mX = C.mask('Y') | C.mask('Z')
    for j in range(4):
        x = rng.normal(size=C.n); rest = np.linalg.norm(x[~mX]); x[mX] *= 0.5 * rest / np.linalg.norm(x[mX])
        st.append((f'random all + Y,Z {j}', 'sextet', x, 1e-14))
    return [(nm, g, v / np.linalg.norm(v), ft) for nm, g, v, ft in st]


def main():
    t0 = time.time()
    log(f'=== {TAG} ({MODE}) start {C4.utc()}')
    R = BE.make_R(MODE)
    log(f'engine {MODE}: K {R.S.K}, n {R.C.n}, sextet terms {len(BE.IXX)} (PQ-charged {len(BE.IXQ)}), gauge b '
        f'{ {k: round(v, 6) for k, v in R.S.b.items()} }, A-expansion residual {R.Aexp_res}; load {R.load_sec:.0f} s')
    fb, f_in, d = BE.k1_boundary()
    sig = BE.setting(R, f_in, C4.LB_A)
    out = dict(tag=TAG, mode=MODE, utc=C4.utc(), code=BE.code_hashes(), K=R.S.K, n=R.C.n, b=R.S.b,
               nX=len(BE.IXX), nXq=len(BE.IXQ), Aexp_res=R.Aexp_res, f_in=f_in, boundary=fb)
    Lb = C4.LB_A
    if TAG in ('BS1b', 'NOA_b', 'BS2b'):
        k0, _ = BE.mwr_at(R, fb, sig, Lb)
        log(f'at Lambda_b {Lb:.4e}: M_WR/m_R {k0}')
        f = lambda x: (BE.mwr_at(R, fb, sig, math.exp(x))[0] or float('nan')) - BE.K1_MWR
        lo = math.log(Lb); flo = k0 - BE.K1_MWR; step = -0.15 if flo > 0 else 0.15
        hi = lo; fhi = flo; tries = []
        for it in range(40):
            hi = hi + step; fhi = f(hi); tries.append((math.exp(hi), fhi))
            log(f'   bracket: Lambda_b {math.exp(hi):.5e} -> M_WR/m_R - K1 {fhi:+.6e}')
            if np.isfinite(fhi) and fhi * flo < 0:
                break
            if np.isfinite(fhi):
                lo, flo = hi, fhi
        a_, b_ = sorted((lo, hi))
        x = brentq(f, a_, b_, xtol=1e-10, rtol=1e-12)
        Lb = math.exp(x)
        out['Lb_search'] = dict(tries=tries, Lb=Lb, ratio_to_K1=Lb / C4.LB_A)
        log(f'Lambda_b re-set: {Lb:.8e} GeV (x{Lb / C4.LB_A:.6f} of 1.5e15)')
    rec, r = BE.record_bs(R, fb, sig, f_in, Lb, log=log)
    out['record'] = rec
    log(BE.brief(rec))
    if rec.get('adm') and rec.get('gw_ok'):
        sp = rec['spectrum_mu_e']
        for nm in [x for x, _ in R.C.fields]:
            log(f'   spectrum at mu_e, block {nm}: ' + ', '.join(f"{q['M_over_MWR']:.4f}x{q['mult']}" for q in sp[nm][:8]))
        log(f"   negative eigenvalues {sp['n_neg']} (min {sp['min']:.3e}); scalon M/M_WR {sp['scalon_M_over_MWR']}")
        log(f"   mirror: {rec['hess_mirror']['n_neg']} negative, lowest {rec['hess_mirror']['lowest_nonzero']}; parity "
            f"at Lambda_b {rec['parity_Lb']}, at m_R {rec['parity_mR']}")
        starts, dbl, nL2 = E4.order_starts(R, r, sig)
        names = [s[0] for s in starts]; groups = [s[1] for s in starts]; V0 = [s[2] for s in starts]
        ft = [s[3] for s in starts]
        extra = sextet_starts(R) if 'X' in R.C.nc else (sextet_starts2(R) if 'Y' in R.C.nc else [])
        if extra:
            for nm, g, v, f_ in extra:
                names.append(nm); groups.append(g); V0.append(v); ft.append(f_)
        np.savez(OUT / f'{TAG}_order_in.npz', ce=np.asarray(r['gw']['c_e']), starts=np.array(V0), names=np.array(names),
                 groups=np.array(groups), ftol=np.array(ft), Lb=Lb, mode=MODE)
        out['n_order_starts'] = len(names)
        log(f'ORDER input saved: {len(names)} starts')
    out['sec'] = round(time.time() - t0, 1)
    fn = OUT / f'{TAG}.json'
    if fn.exists():
        fn = OUT / f'{TAG}_{int(time.time())}.json'
    fn.write_text(json.dumps(C4.clean(out), indent=1), encoding='utf-8', newline='\n')
    log(f'=== {TAG} done {out["sec"]} s -> {fn.name}')


if __name__ == '__main__':
    main()
