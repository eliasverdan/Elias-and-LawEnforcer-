# T4(b): perturb the norm-only boundary condition: V4(Lambda_b) = lamN*N^2 + eps*P_j ; smallest |eps| that changes the selection.
import numpy as np, sys, pickle
import model as m, rge
from rge import pattern, find_mustar, ivals, MR

xs = rge.ED['xs']; Imat = rge.ED['Imat']
def proj(fn):
    vals = np.array([fn(x) for x in xs])
    co, *_ = np.linalg.lstsq(Imat, vals, rcond=None)
    assert np.max(np.abs(Imat @ co-vals)) < 1e-9*np.max(np.abs(vals)), "not in span"
    co[np.abs(co) < 1e-12] = 0
    return co
def parts(x):
    HR, HL, Ph = m.fields(x)
    return HR, HL, Ph, np.sum(np.abs(HR)**2), np.sum(np.abs(HL)**2), np.sum(np.abs(Ph)**2)
def trG2(H):
    M = H.reshape(8, 8); G = M.conj().T @ M; return np.real(np.trace(G @ G))
def rho2(H):   # SU(2) partial trace kept (2x2)
    r = np.einsum('aibj,aibk->jk', H.conj(), H); return np.real(np.trace(r @ r))
def sig2(H):   # colour partial trace kept (4x4)
    s = np.einsum('aibj,aicj->bc', H.conj(), H); return np.real(np.trace(s @ s))
def P1(x): HR, HL, Ph, nR, nL, nP = parts(x); return trG2(HR)+trG2(HL)
def P2(x): HR, HL, Ph, nR, nL, nP = parts(x); return nP**2
def P3(x): HR, HL, Ph, nR, nL, nP = parts(x); return nP*(nR+nL)
def P4(x): HR, HL, Ph, nR, nL, nP = parts(x); return nR*nL
def P5(x): HR, HL, Ph, nR, nL, nP = parts(x); return nR**2+nL**2
def P6(x): HR, HL, Ph, nR, nL, nP = parts(x); return rho2(HR)+rho2(HL)
def P7(x): HR, HL, Ph, nR, nL, nP = parts(x); return sig2(HR)+sig2(HL)
def P8(x): HR, HL, Ph, nR, nL, nP = parts(x); G = Ph.conj().T @ Ph; return np.real(np.trace(G @ G))
PERT = {'P1 Tr(HR+HR HR+HR)+(L)': proj(P1), 'P2 (Tr Phi+Phi)^2': proj(P2), 'P3 TrPhi+Phi*(N_R+N_L)': proj(P3), 'P4 N_R*N_L': proj(P4),
        'P5 N_R^2+N_L^2': proj(P5), 'P6 su2-partial-trace^2 (R+L)': proj(P6), 'P7 colour-partial-trace^2 (R+L)': proj(P7), 'P8 Tr(Phi+Phi Phi+Phi)': proj(P8)}
# further P-even basis combinations not covered above
def e(k):
    v = np.zeros(rge.NB); v[k] = 1; return v
PERT['P9 basis2+7 (R R*)(R R*) full-su2 contraction'] = e(2)+e(7)
PERT['P10 basis13 R-L colour-exchange'] = e(13)
PERT['P11 basis14 R-L colour-cycle'] = e(14)
PERT['P12 basis16+18 Delta-Phi triplet'] = e(16)+e(18)
PERT['P13 basis19 Re(R L* Phi Phi)'] = e(19)
S = np.load('sym_actions.npz'); AP = S['AP']
for k, v in PERT.items():
    if np.linalg.norm(v @ AP-v) > 1e-8: print("WARNING: %s not P-even (asym %.2e) -> symmetrising" % (k, np.linalg.norm(v @ AP-v))); PERT[k] = 0.5*(v+v @ AP)
# value range of each perturbation on the unit-N sphere (N=1/2|x|^2=1): sampled over library + random
import scanlib
DIRS = scanlib.DIRS

def probe(Lb, lam, f0, cP, eps):
    run = rge.Run(Lb, lam, f0, extra=eps*cP, tmin=-14.0)
    if not run.ok: return dict(status='runfail')
    names = list(DIRS); IV = ivals(np.array([DIRS[k] for k in names]))
    v0 = IV @ run.c0
    if np.min(v0) <= 0: return dict(status='start-not-positive', dirn=names[int(np.argmin(v0))], run=run)
    ts, name = find_mustar(run, DIRS)
    if ts is None: return dict(status='no-crossing', run=run)
    d5 = rge.is_D5(DIRS[name])
    r = dict(status='ok', t=ts, mu=MR*np.exp(ts), first=name, d5=d5, run=run)
    if d5:
        u = run.u(ts); gw = rge.GW(run.c(ts), DIRS[name], u[0], u[1], u[2:5], u[5])
        r['hmin'] = gw['hess_tangent'][0]; r['B'] = gw['B']
        scale = np.max(np.abs(gw['hess_tangent']))
        if r['hmin'] < -1e-7*scale: r['d5'] = False; r['first'] = name+' [Hessian negative: saddle]'
    return r
def good(r): return r['status'] == 'ok' and r['d5']
def verify(r, seed=0):
    """global search at mu*: returns None if nothing lower, else adds the direction."""
    run = r['run']; cs = run.c(r['t'])
    res = rge.global_search(cs, n_random=10, n_each=1, seed=seed, polish=1)
    vmin, nm, x = res[0]
    if vmin < -1e-7*np.max(np.abs(cs)):
        key = 'found:%d:%s' % (len(DIRS), nm); DIRS[key] = x; return key
    return None

def crit(Lb, lam, f0, cP, sign, do_verify):
    ratios = [0.01, 0.03, 0.1, 0.2, 0.35, 0.5, 0.7, 1.0, 1.5, 2.5, 5.0, 10.0]
    for attempt in range(4):
        lo = 0.0; hi = None; rbad = None; rlo = None
        for rr in ratios:
            r = probe(Lb, lam, f0, cP, sign*rr*lam)
            if good(r): lo = rr; rlo = r
            else: hi = rr; rbad = r; break
        if hi is None: return dict(lo=lo, hi=None, note='no change up to |eps|=%g lamN' % ratios[-1])
        for it in range(5):
            mid = np.sqrt(lo*hi) if lo > 0 else hi/3
            r = probe(Lb, lam, f0, cP, sign*mid*lam)
            if good(r): lo = mid; rlo = r
            else: hi = mid; rbad = r
            if lo == 0 and it >= 2: break
        if do_verify and rlo is not None:
            k = verify(rlo, seed=attempt)
            if k is not None: continue    # library enlarged, redo
        break
    out = dict(lo=lo, hi=hi, why=rbad['status'], who=rbad.get('first', rbad.get('dirn', '')))
    if rbad['status'] == 'ok':
        nm = rbad['first'].replace(' [Hessian negative: saddle]', '')
        out['desc'] = rge.fmt_desc(DIRS[nm]); out['mu'] = rbad['mu']
        if do_verify and 'saddle' in rbad['first']:
            res = rge.global_search(rbad['run'].c(rbad['t']-0.02), n_random=14, n_each=1, seed=5, polish=2)
            out['desc'] = 'below saddle crossing, lowest: '+rge.fmt_desc(res[0][2])
    return out

VER = [('P1', +1), ('P2', -1), ('P3', -1), ('P4', -1)]
ALL = [('P1', +1), ('P6', +1), ('P7', +1), ('P9', +1), ('P9', -1), ('P2', -1), ('P8', -1), ('P3', +1), ('P3', -1), ('P4', -1), ('P4', +1), ('P13', +1), ('P13', -1), ('P12', +1), ('P12', -1), ('P5', +1), ('P5', -1)]
plan = [(1e16, 0.1, True, VER), (1e16, 1.0, True, VER), (1e16, 0.1, False, ALL), (1e16, 1.0, False, ALL), (2.435e18, 0.1, False, ALL), (1e16, 0.01, False, ALL)]
f0 = pattern('D', 0.3)
results = {}
for Lb, lam, ver, cases in plan:
    print("=== Lambda_b=%.3e lamN=%g (pattern D f=0.3) %s" % (Lb, lam, 'with global-search verification' if ver else 'library-based (upper bound on |eps_crit|; library has %d directions)' % len(DIRS)), flush=True)
    for tag, sign in cases:
        k = [kk for kk in PERT if kk.split()[0] == tag][0]; cP = PERT[k]
        o = crit(Lb, lam, f0, cP, sign, ver)
        results[(Lb, lam, k, sign, ver)] = o
        if o['hi'] is None: print("  %-45s sign %+d: %s" % (k, sign, o['note']), flush=True)
        else: print("  %-45s sign %+d: |eps_crit|/lamN in [%.4f, %.4f]  cause: %s / %s  %s" % (k, sign, o['lo'], o['hi'], o['why'], o['who'], o.get('desc', '')), flush=True)
print("DONE")
