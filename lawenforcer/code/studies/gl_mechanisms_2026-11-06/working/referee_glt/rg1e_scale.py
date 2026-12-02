"""Referee check 2 (GL-T): the matching-scale variation of the P1 matching, mu_m = m_R/2, m_R, 2 m_R.
The couplings are run in the full theory (GL-HS's one-loop up-run and FastBeta down-run; for m_R/2 both are continued
below m_R), the declared E is held fixed, the light state is the lowest eigenvector of M4(mu), v is kept (physical),
and every log is taken at mu. The matching is the referee's (rg_lib): the GL-T physics (GL-T-style ray, projected heavy
potential) and the consistent one loop (V4), each by the frozen formula and by the strict one-loop truncation, with
dK1 from small steps (the true derivative). M_h from GL-H's SM side matched at mu (glhs_lib.Mh_of_at).
Usage: python rg1e_scale.py <tag>  (ex | t4)"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import rg_lib as R

TAG = sys.argv[1] if len(sys.argv) > 1 else 'ex'
PTS = {'ex': ('0.4D_mR', 322528425916166.1, 1, 0.5125940081257933, 0.00668022688554732),
       't4': ('1e-05H_mR', 316980611120535.06, -1, 0.5125962, 0.0311457)}
key, Lb, sig, y, s = PTS[TAG]
recs = []
for f in ('SCAN_w0.jsonl', 'SCAN_w1.jsonl'):
    recs += [json.loads(l) for l in open(R.GLMF / 'glt' / 'out' / f, encoding='utf-8') if l.strip()]
rec = [r for r in recs if r.get('kind') == 'solution' and r['key'] == key and r['sig'] == sig and abs(r['Lb'] / Lb - 1) < 1e-6
       and abs(r['y'] - y) < 1e-5 and abs(r['s'] - s) < 1e-5 and r.get('self_consistent')][0]
y, s, Lb = rec['y'], rec['s'], rec['Lb']
Mo = R.Model(); hs = Mo.hs
P0 = R.P1Point(Mo, key, Lb, y, s, sig)
su, sd = P0.run['su'], P0.run['sd']
st = P0.st
BS = np.linspace(0.002, 0.016, 8)


def pieces(P, HS_, m, mode):
    def w2_at(a):
        co, _ = R.polyfit_even(lambda b: R.W_heavy(P, HS_, a, b, m, mode=mode), BS, deg=(2, 4, 6, 8))
        return co
    c1 = w2_at(1.0)
    D = {}
    for d in (0.0005, 0.001):
        D[d] = (w2_at(1 + d)[2] - w2_at(1 - d)[2]) / (2 * d) / 2
    dK1 = (4 * D[0.0005] - D[0.001]) / 3
    return c1[2], c1[4], dK1


def assemble(P, B, dK1, w4):
    K, Lh, lD = P.K, P.Lh, P.lD
    fz = 4 * (Lh + w4 - (K + dK1) ** 2 / (4 * B))
    stc = 4 * Lh - K * K / lD + K * K * (B - lD) / lD ** 2 - 2 * K * dK1 / lD + 4 * w4
    return fz, stc


out = {}
for lab, mu in (('m_R/2', R.MR / 2), ('m_R', R.MR), ('2 m_R', 2 * R.MR)):
    t0 = time.time()
    if mu > R.MR * 1.0001:
        c = sd.sol(math.log(mu)); g, fam = hs.unpack(su.sol(math.log(mu)))
    elif mu < R.MR * 0.9999:
        su_dn = hs.run_up(st.fm, st.pat, y, s, mu, g0=st.g0, mR=st.mend)        # continued below m_R
        sd_dn = hs.run_down(su_dn, sd.sol(math.log(R.MR)), R.MR, mu)
        c = sd_dn.sol(math.log(mu)); g, fam = hs.unpack(su_dn.sol(math.log(mu)))
    else:
        c = P0.c; g = P0.g; fam = P0.fam
    P = R.P1Point.at_scale(P0, c, g, fam, mu)
    HS_ = R.HeavySplit(P)
    row = dict(mu=mu, lam_h=P.lam_h, K=P.K, Lh=P.Lh, lD=P.lD, overlap=P.L['overlap'], g=dict(P.g), nlight=HS_.nlight)
    for nm, mode, ray_kw in (('GL-T physics', 'proj', dict(ray_style='glt')), ('V4 consistent', 'full', dict(mode='full'))):
        ray = R.solve_mu2(P, HS_, selfcons=True, **ray_kw)
        w2, w4, dK1 = pieces(P, HS_, ray['m'], mode)
        fz, stc = assemble(P, ray['B_rad'], dK1, w4)
        Mf = R.G.Mh_of_at(fz, mu)[0]; Ms = R.G.Mh_of_at(stc, mu)[0]
        row[nm] = dict(m=ray['m'], B_rad=ray['B_rad'], w2=w2, w4=w4, dK1=dK1, lam_frozen=fz, lam_strict=stc, Mh_frozen=Mf, Mh_strict=Ms)
        print(f'{TAG} mu = {lab}: {nm}: lD {P.lD:.6f} K {P.K:.6f} Lh {P.Lh:.6f} B_rad {ray["B_rad"]:.6f} dK1 {dK1:+.6f} w4 {w4:+.6f} | '
              f'frozen lam {fz:+.6f} Mh {Mf:.3f} | strict lam {stc:+.6f} Mh {Ms:.3f}', flush=True)
    print(f'   (overlap of h(mu) with h(m_R) {P.L["overlap"]:.6f}; g4 {g["4"]:.5f} gR {g["R"]:.5f}; {time.time() - t0:.0f} s)', flush=True)
    out[lab] = row
json.dump(R.G.clean(out), open(HERE / f'rg1e_scale_{TAG}.json', 'w'), indent=1)
print('done', flush=True)
