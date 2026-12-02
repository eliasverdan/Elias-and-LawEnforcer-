"""GL-S diagnostic (post-freeze, reported only; not a decision input): which one-loop parts of the running set the
signs of Delta_ii and Delta_iv at the E1 points.
Along the solved trajectory c(t) (Lambda_b -> mu*), the beta function is split into its parts
  scalar loop 1/2 Gm(c,c) | gauge box 3/2 g^4 T | fermion box -y^4 F | anomalous dimensions (deg.gamma) c,
each part is integrated separately (int_{t_b}^{t*} beta_part dt), and its first-order effect on a sector minimum is
u^dag M_part u with u the lowest eigenvector of that sector at mu* (exact for the sum, by linearity of the integral;
first-order in the eigenvector). The boundary term lambda_N N is common to every Phi/Sigma direction.
Usage: python gls_attrib.py -> gls_attrib.jsonl (+ printed table)"""
import sys, json, math, hashlib, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.integrate import solve_ivp
HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'working' / 'GLS_PROTOCOL.txt'
FROZEN = '0ae8e0c8f0176f2e9e22ad7e67ade6c6d54ea494deb883e41def9aa843d82684'
_b = PROTO.read_bytes(); _mk = b'----- marker: everything above this line is frozen -----'
assert hashlib.sha256(_b[:_b.index(_mk) + len(_mk)]).hexdigest() == FROZEN, 'protocol prefix changed'
sys.path.insert(0, str(HERE))
import gls_rg as gr

S = gr.GLS('sigma')
LB = 1.0e16
E1_PATS = [(0.4, 'D', 0.9761), (0.5, 'D', 0.7762), (0.5681, 'S', 0.9211110535), (0.5681, 'H', 0.9210431502),
           (0.5681, 'D', 0.6219327719)]

def parts(c, g, fam):
    K16 = gr.K16
    sc = 0.5 * np.einsum('mkl,k,l->m', S.Gm, c, c, optimize=True) / K16
    ga = np.zeros(S.K)
    for (f1, f2), T in S.Tm.items():
        ga += 1.5 * g[f1]**2 * g[f2]**2 * T
    fe = np.zeros(S.K)
    for key, F in S.Fm.items():
        fe -= sum(np.prod([cp[s] for s in key]) for cp in fam) * F
    gam = np.zeros(len(S.groups))
    for i, gname in enumerate(S.groups):
        y2 = sum(S.Y2[(gname, s)] * sum(cp[s]**2 for cp in fam) for s in S.names)
        c2 = sum(S.C2[(gname, f)] * g[f]**2 for f in ('4', 'L', 'R'))
        gam[i] = y2 - 3.0 * c2
    an = (S.deg @ gam) * c
    return np.array([sc, ga / K16, fe / K16, an / K16])

def sector_mats(c):
    """the Hermitian Phi+Sigma block per sector for coefficient vector c."""
    Vpp = np.tensordot(c, S.H_D5, axes=1)
    xi, yi = S.xi, S.yi
    Mh = 0.5 * (Vpp[np.ix_(xi, xi)] + Vpp[np.ix_(yi, yi)] + 1j * (Vpp[np.ix_(yi, xi)] - Vpp[np.ix_(xi, yi)]))
    return {nm: Q.conj().T @ Mh @ Q for nm, Q in S.sec.items()}

out = open(HERE / 'gls_attrib.jsonl', 'w', encoding='utf-8')
NAMES = ['boundary', 'scalar', 'gauge', 'fermion', 'gamma']
for fm, pat, lent in E1_PATS:
    for lN in (lent, 1.0):
        for F in (gr.fit_F(0.5), gr.fit_F(0.7), gr.fit_Fp(0.5)):
            fam0 = [{'f': fm * gr.PATS[pat][i], 'y': (F['y'] if i == 2 else 0.0), 's': (F['s'] if i == 2 else 0.0)} for i in range(3)]
            su = S.run_up(gr.G0, fam0, LB)
            c0 = lN * S.cN
            sd = S.run_down(su, c0, LB)
            G = S.gw(sd, su)
            if G is None:
                continue
            tb, ts = math.log(LB), G['tstar']
            # integrate the parts along the solved trajectory
            def rhs(t, z):
                c = sd.sol(t); g, fam = S.unpack(su.sol(t))
                return parts(c, g, fam).reshape(-1)
            sol = solve_ivp(rhs, (tb, ts), np.zeros(4 * S.K), method='RK45', rtol=1e-8, atol=1e-12)
            P = sol.y[:, -1].reshape(4, S.K)
            cs = G['cs']
            recon = c0 + P.sum(0)
            err = float(np.abs(recon - cs).max() / np.abs(cs).max())
            Mtot = sector_mats(cs)
            comp = {'boundary': sector_mats(c0)}
            for k, nm in enumerate(NAMES[1:]):
                comp[nm] = sector_mats(P[k])
            # lowest eigenvectors at mu*
            low = {}
            for nm, M in Mtot.items():
                w, U = np.linalg.eigh(M); low[nm] = (w[0], U[:, 0])
            col = min(('LQ1_a0', 'LQ1_a1', 'LQ2_a0', 'LQ2_a1', 'oct_a0', 'oct_a1'), key=lambda n: low[n][0])
            light = 'sing_up' if low['sing_up'][0] < low['sing_dn'][0] else 'sing_dn'
            def contrib(sec):
                u = low[sec][1]
                return {nm: float(np.real(u.conj() @ comp[nm][sec] @ u)) for nm in NAMES}
            # reduced (phi, sigma) 2x2 doublet blocks (SU(2)_L component al = 0) at mu* and at m_R
            def red(c):
                M = sector_mats(c)
                return {nm: [[float(np.real(M[nm][i, j])) for j in (0, 1)] for i in (0, 1)] for nm in ('sing_up', 'sing_dn')}
            blocks = dict(mustar=red(cs), mR=red(sd.y[:, -1]))
            rec = dict(fmax=fm, pattern=pat, lambdaN=lN, fit=F, mustar=G['mustar'], recon_err=err, col_sector=col,
                       light_sector=light, lam={nm: float(low[nm][0]) for nm in low},
                       contrib={sec: contrib(sec) for sec in ('sing_up', 'sing_dn', col)}, doublet_blocks=blocks)
            out.write(json.dumps(rec, default=float) + '\n'); out.flush()
            cu, cd, cc = rec['contrib']['sing_up'], rec['contrib']['sing_dn'], rec['contrib'][col]
            print(f"f {fm} {pat} lN {lN:.4f} {F['family']}({F['sin2']}): mu* {G['mustar']:.3e}; recon {err:.1e}; light {light} "
                  f"col {col}; contributions to the sector minima at mu* (per unit v^2):")
            for nm in NAMES:
                print(f"   {nm:9s} up {cu[nm]:+.5f} dn {cd[nm]:+.5f} col {cc[nm]:+.5f} | col - light "
                      f"{cc[nm] - (cu[nm] if light == 'sing_up' else cd[nm]):+.5f} | up - dn {cu[nm] - cd[nm]:+.2e}")
            for sc, bl in blocks.items():
                print(f"   blocks at {sc:6s}: up [[{bl['sing_up'][0][0]:.6f}, {bl['sing_up'][0][1]:+.2e}], [., {bl['sing_up'][1][1]:.6f}]]  "
                      f"dn [[{bl['sing_dn'][0][0]:.6f}, {bl['sing_dn'][0][1]:+.2e}], [., {bl['sing_dn'][1][1]:.6f}]]  (phi, sigma)")
print('attrib done')
