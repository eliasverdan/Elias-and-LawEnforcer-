"""psg1_quadratic.py -- Test PSG part PSG-1: quadratic order (31 Oct 2026).

Claim (theorem): at phi = 0 every PS-invariant real functional of (D(H), T_a, J, gamma_F, chi_+-) that is quadratic in H
equals c10 ||P10 H||^2 + c6 ||P6 H||^2.
Proof structure checked here:
 (T1) D(H) = Mc + Mc^dag with Mc^2 = 0 (Mc the antiparticle->particle block), so every word in D has degree (p, q) in
      (H, Hbar) with p = q for a nonzero trace (sector bookkeeping); a quadratic term is of degree (1,1).
 (T2) The phase unitary U_a = exp(i a/2) on R, exp(-i a/2) on Rb, 1 on L, Lb commutes with every T_a, J, gamma_F,
      chi_+-, and U_a D(H) U_a^dag = D(e^{i a} H): any functional built from these objects by products, traces and J
      conjugation is phase invariant, so degree (2,0) terms are excluded.
 (T3) Schur: Sym^2(C^8) = (10,1,3) + (6,1,1), inequivalent, multiplicity one.  Numerically: the real symmetric forms on
      the 72 real coordinates commuting with the 18 PS generators form a 4-dim space (the extra two are Re/Im of the
      sextet's complex bilinear invariant); adding the phase generator leaves 2: ||P10 H||^2 and ||P6 H||^2.
Consequence: D5 and S8 (both pure (10,1,3)) are equal at fixed norm under every such functional -> no Li sign at
quadratic order; eta = V(E) - V(D5) = (c6 - c10)/4 at unit norm (E has sextet fraction 1/4).
Computed: Q1 = sum_a Tr(T_a D T_a D) (21 PS generators), Q2 = tr M_V^2 (canonical) and sum_a ||[T_a, D]||^2,
Q3 = sum_{a,b} ||[[D, pi(a)], J pi(b) J^-1]||^2, Q4 = sum_a ||[D, pi(a)]||^2 over an HS-orthonormal real basis of
pi(A_PS) (40 elements; representation RS l.1146).
Run:  python psg1_quadratic.py  (writes psg1_output.txt, psg1_output.json)
"""
import numpy as np, io, os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import psg_common as pc
from scipy.linalg import expm

buf = io.StringIO()
def say(s=''):
    print(s); buf.write(s + '\n')
rng = np.random.default_rng(31201)
refs = pc.ref_points()

# ---------------- (T1) nilpotent block
Hr = pc.rand_H(rng)
D = pc.D_of(Hr)
Mc = np.zeros_like(D); Mc[:16, 16:] = D[:16, 16:]
t1 = pc.mx(Mc @ Mc) < 1e-14 and pc.mx(D - Mc - pc.dag(Mc)) < 1e-14
say(f'(T1) D = Mc + Mc^dag, Mc^2 = 0: {t1}; D^2 = Mc Mc^dag + Mc^dag Mc (block diagonal): '
    f'{pc.mx(D @ D - Mc @ pc.dag(Mc) - pc.dag(Mc) @ Mc):.1e}')

# ---------------- (T2) phase unitary
al = 0.731
Ua = (np.exp(0.5j * al) * pc.P_R + np.exp(-0.5j * al) * pc.P_Rb + pc.P_L + pc.P_Lb)
com = max(pc.mx(Ua @ r - r @ Ua) for r in pc.RHO_PS)
t2 = (com < 1e-14 and pc.mx(pc.Jconj(Ua) - Ua) < 1e-14 and pc.mx(Ua @ pc.GAMMA_F - pc.GAMMA_F @ Ua) < 1e-14
      and pc.mx(Ua @ pc.CHI_P - pc.CHI_P @ Ua) < 1e-14 and pc.mx(Ua @ pc.CHI_M - pc.CHI_M @ Ua) < 1e-14
      and pc.mx(Ua @ pc.D_of(Hr) @ pc.dag(Ua) - pc.D_of(np.exp(1j * al) * Hr)) < 1e-14)
alg = pc.alg_onb()
com_alg = max(pc.mx(Ua @ X - X @ Ua) for X in alg)
say(f'(T2) U_a commutes with the 21 T_a ({com:.1e}), J, gamma_F, chi_+-, and with pi(A_PS) ({com_alg:.1e}); '
    f'U_a D(H) U_a^dag = D(e^(ia) H): {t2}')

# ---------------- (T3) invariant real quadratic forms on Sym^2(C^8)
# Real quadratic forms on V = Sym^2(C^8) (complex dim 36) = Hermitian forms H^dag Q H  +  Re(h^T B h), B symmetric.
# PS-invariant Hermitian forms <-> the commutant of rho(A) (closed under dagger); invariant bilinear forms <->
# B with rho^T B + B rho = 0.  Each complex B gives two real forms (Re B, Re iB); the phase U(1) multiplies B by e^{2ia}.
CB = []
for i in range(8):
    for j in range(i, 8):
        M = np.zeros((8, 8), complex)
        if i == j: M[i, i] = 1
        else: M[i, j] = M[j, i] = 1 / np.sqrt(2)
        CB.append(M)
CB = np.array(CB)
rhoV = [np.array([[np.sum(CB[k].conj() * pc.act(A, CB[l])) for l in range(36)] for k in range(36)]) for A in pc.A_ACT]
I36 = np.eye(36)
def null_dim(Mats):
    A = np.vstack(Mats); s = np.linalg.svd(A, compute_uv=False)
    return int(np.sum(s < 1e-9 * s[0])), A
nc, _ = null_dim([np.kron(I36, r) - np.kron(r.T, I36) for r in rhoV])
Abil = np.vstack([np.kron(I36, r.T) + np.kron(r.T, I36) for r in rhoV])
u, s, vh = np.linalg.svd(Abil, full_matrices=False)
nullB = vh[s.size - int(np.sum(s < 1e-9 * s[0])):].conj() if np.sum(s < 1e-9 * s[0]) else np.zeros((0, 1296))
# keep the symmetric part of the bilinear null space
symB = [0.5 * (b.reshape(36, 36, order='F') + b.reshape(36, 36, order='F').T) for b in nullB]
nb = 0
if symB:
    sv = np.linalg.svd(np.array([x.ravel() for x in symB]), compute_uv=False); nb = int(np.sum(sv > 1e-8 * sv[0]))
dim_sym, dim_sym_ph = nc + 2 * nb, nc
say(f'(T3) PS-invariant real quadratic forms on Sym^2(C^8): Hermitian (commutant) {nc}, complex symmetric bilinear '
    f'invariants {nb} (the sextet Pfaffian-type form) -> real dim {dim_sym}; with the phase U(1): {dim_sym_ph} '
    f'(||P10 H||^2, ||P6 H||^2)')

# ---------------- the functionals
def Q1(H):     # sum over the 21 PS generators (standard normalisation)
    Dm = pc.D_of(H)
    return float(np.real(sum(np.trace(t @ Dm @ t @ Dm) for t in pc.RHO_PS)))

def Q2(H):     # tr M_V^2, canonical
    return float(np.trace(pc.MV2(H)))

def Q2hs(H):   # sum_a ||[T_a, D]||^2_HS
    Dm = pc.D_of(H)
    return float(sum(np.linalg.norm(t @ Dm - Dm @ t) ** 2 for t in pc.RHO_PS))

JAJ = [pc.Jconj(X) for X in alg]
def Q3(H):
    Dm = pc.D_of(H); tot = 0.0
    for X in alg:
        C1 = Dm @ X - X @ Dm
        for Y in JAJ:
            tot += np.linalg.norm(C1 @ Y - Y @ C1) ** 2
    return float(tot)

def Q4(H):
    Dm = pc.D_of(H)
    return float(sum(np.linalg.norm(Dm @ X - X @ Dm) ** 2 for X in alg))

# order-zero and HS-orthonormality checks of the algebra basis
gram = np.array([[np.real(np.trace(pc.dag(X) @ Y)) for Y in alg] for X in alg])
ord0 = max(pc.mx(X @ Y - Y @ X) for X in alg[::3] for Y in JAJ[::3])
say(f'     pi(A_PS): {len(alg)} HS-orthonormal real elements (Gram dev {pc.mx(gram - np.eye(len(alg))):.1e}); '
    f'order-zero [pi(a), J pi(b) J^-1] = 0: {ord0:.1e}')

# PS invariance: random group element g = exp(sum theta T) on H_F and W on H
def rand_group():
    th = rng.normal(size=len(pc.A_ACT)) * 0.7
    A = sum(t * a for t, a in zip(th, pc.A_ACT))
    return expm(A)

funs = {'Q1 sum_a Tr(T_a D T_a D)': Q1, 'Q2 tr M_V^2 (canonical)': Q2, 'Q2hs sum_a ||[T_a,D]||^2': Q2hs,
        'Q3 first-order violation': Q3, 'Q4 sum_a ||[D,pi(a)]||^2': Q4}
inv_dev = {}
for nm, fn in funs.items():
    devs = []
    for _ in range(3):
        H = pc.rand_H(rng); W = rand_group()
        devs.append(abs(fn(W @ H @ W.T) - fn(H)) / abs(fn(H)))
    inv_dev[nm] = max(devs)

# fit c10, c6 on random points; residual tests the theorem on each instance
res = {}
pts = [pc.rand_H(rng) * rng.uniform(0.5, 1.5) for _ in range(12)]
for nm, fn in funs.items():
    rows = np.array([[np.linalg.norm(pc.P10(H)) ** 2, np.linalg.norm(pc.P6(H)) ** 2] for H in pts])
    vals = np.array([fn(H) for H in pts])
    sol, *_ = np.linalg.lstsq(rows, vals, rcond=None)
    resid = np.max(np.abs(rows @ sol - vals)) / np.max(np.abs(vals))
    c10, c6 = sol
    vD5, vS8, vE, vX = (fn(refs[k]) for k in ('D5', 'S8', 'E', 'sextet Pf!=0'))
    res[nm] = dict(c10=float(c10), c6=float(c6), resid=float(resid), D5=vD5, S8=vS8, E=vE, sextet=vX,
                   eta=float(vE - vD5), ps_inv_dev=float(inv_dev[nm]))
say('Coefficients (unit norm; standard generator normalisation) and the D5/E/S8/sextet values:')
say(f'  {"functional":30s} {"c10":>10s} {"c6":>10s} {"resid":>8s} {"PSinv":>8s} {"D5":>9s} {"S8":>9s} {"E":>9s} '
    f'{"sextet":>9s} {"eta=E-D5":>9s}')
for nm, r in res.items():
    say(f'  {nm:30s} {r["c10"]:10.5f} {r["c6"]:10.5f} {r["resid"]:8.1e} {r["ps_inv_dev"]:8.1e} {r["D5"]:9.5f} '
        f'{r["S8"]:9.5f} {r["E"]:9.5f} {r["sextet"]:9.5f} {r["eta"]:+9.5f}')
say('Natural sign (penalties Q2-Q4 are >= 0; minimising the penalty):')
for nm in ('Q2 tr M_V^2 (canonical)', 'Q2hs sum_a ||[T_a,D]||^2', 'Q3 first-order violation', 'Q4 sum_a ||[D,pi(a)]||^2'):
    r = res[nm]
    lab = lambda d, a, b: (f'ties (c10 = c6: U(8)-blind at this order)' if abs(d) < 1e-9 else (a if d > 0 else b))
    say(f'  {nm:30s}: penalty(E) - penalty(D5) = {r["eta"]:+.5f} -> {lab(r["eta"], "favours D5 over E", "favours E over D5")};'
        f' sextet - D5 = {r["sextet"] - r["D5"]:+.5f} -> {lab(r["sextet"] - r["D5"], "favours D5", "favours the sextet")};'
        f' D5 = S8: {abs(r["D5"] - r["S8"]) < 1e-9}')
say('Q1 has no natural sign; with +Q1 minimised, eta = c6 - c10 over 4: ' + f'{res["Q1 sum_a Tr(T_a D T_a D)"]["eta"]:+.5f}')
# rc1 normalisation of Q1 (su(4) generators doubled): c10, c6 -> (2, -4)
def Q1_rc1(H):
    Dm = pc.D_of(H)
    return float(np.real(2 * sum(np.trace(t @ Dm @ t @ Dm) for t in pc.RHO4) + sum(np.trace(t @ Dm @ t @ Dm) for t in pc.RHOR + pc.RHOL)))
rows = np.array([[np.linalg.norm(pc.P10(H)) ** 2, np.linalg.norm(pc.P6(H)) ** 2] for H in pts])
sol_rc1, *_ = np.linalg.lstsq(rows, np.array([Q1_rc1(H) for H in pts]), rcond=None)
say(f'Q1 in rc1 normalisation: c10 = {sol_rc1[0]:.5f}, c6 = {sol_rc1[1]:.5f}  (C1 closed form (2 - 6 s)||H||^2)')
# closed forms: Q1 = (1/2) sum ||[T,D]||^2 - 2 C2(R) ||H||^2,  C2(R) = 15/8 + 3/4
say(f'Closed forms: sum_a ||[T_a,D]||^2 = 2(6.5 ||P10||^2 + 2.5 ||P6||^2); Q1 = (1/2) that - 2 C2(R)||H||^2 with '
    f'C2(R) = 21/8 -> (c10, c6) = (1.25, -2.75); tr M_V^2 = (3/4)(6.5, 2.5) = (4.875, 1.875).')
ok = (t1 and t2 and dim_sym == 4 and dim_sym_ph == 2 and all(r['resid'] < 1e-10 for r in res.values())
      and all(r['ps_inv_dev'] < 1e-10 for r in res.values()) and all(abs(r['D5'] - r['S8']) < 1e-9 for r in res.values()))
say(f'PSG-1 checks: {"PASS" if ok else "FAIL"}')
base = os.path.dirname(os.path.abspath(__file__))
open(os.path.join(base, 'psg1_output.txt'), 'w').write(buf.getvalue())
json.dump(dict(res=res, dims=dict(hermitian=nc, bilinear=nb, ps=dim_sym, ps_phase=dim_sym_ph), Q1_rc1=sol_rc1.tolist()),
          open(os.path.join(base, 'psg1_output.json'), 'w'), indent=1)
