"""bnl_tests.py -- self-tests of bnl_lib against dense H_F computations and finite differences.
T1 block formula for Tr D^4; T2 tree Hessian; T3 third derivatives; T4 lam_contract (4th derivatives);
T5 gauge invariance of V_tree and closure of the field space; T6-T8 DK Hessians (scalar, vector, fermion) against
finite differences of the full one-loop functions; T9 the ln mu^2 coefficient of each DK Hessian against beta_LL.
Runs at nf = 1 (P2-like content + random Dirac directions) and nf = 3 (a slice of the F arena)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import bnl_lib as L

AUD = pathlib.Path(str(_REPO / "code/studies/requirements_audit_2026-11-13/working/REF_A"))
sys.path.insert(0, str(AUD))
import r_data as Dt

t0 = time.time()
OUT = {}
rng = np.random.default_rng(20261114)


def rel(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(np.max(np.abs(a - b)) / max(1e-300, np.max(np.abs(b))))


def dense_D(mod, phiD, phiM):
    K = np.tensordot(phiD, mod.k, axes=1)
    M = mod.M0 + np.tensordot(phiM, mod.m, axes=1)
    return L.operator(mod.nf, K=K, M=M), K, M


def Vtree(mod, phiD, phiM):
    D, _, _ = dense_D(mod, phiD, phiM)
    D2 = D @ D
    return float(np.real(np.trace(D2 @ D2))) / (16 * mod.g ** 2)


def dense_ops(mod):
    Dd = L.operator(mod.nf, K=mod.k)
    Dm = L.operator(mod.nf, M=mod.m)
    return np.concatenate([Dd, Dm], axis=0)


def dense_hess(mod, phiD, phiM, ops):
    """M_S^2 = Hessian of V_tree at (phiD, phiM): (1/4g^2)[2 Re Tr(Di Dj D^2) + Tr(Di D Dj D)]."""
    D, _, _ = dense_D(mod, phiD, phiM)
    D2 = D @ D
    A = np.einsum('ijk,kl->ijl', ops, D2)                 # Di D^2
    t1 = np.real(np.einsum('ijk,lkj->il', ops, A))         # Tr(Di Dl D^2)
    DD = np.einsum('ijk,kl->ijl', ops, D)                  # Di D
    t2 = np.real(np.einsum('ijk,lkj->il', DD, DD))         # Tr(Di D Dl D)
    H = (2 * t1 + t2) / (4 * mod.g ** 2)
    return 0.5 * (H + H.T)


def vector_mass(mod, phiD, phiM):
    K = np.tensordot(phiD, mod.KU, axes=1)
    H = mod.phi_w * mod.HU[L.IW] + np.tensordot(phiM, mod.HU, axes=1)
    dk = np.array([L.dK(gen, K) for gen in mod.gens])
    dh = np.array([L.dM(gen, H) for gen in mod.gens])
    return mod.g ** 2 * (L.gram(dk) + 2 * L.gram(dh))


def V1_parts(mod, phiD, phiM, sch, ops):
    D, _, _ = dense_D(mod, phiD, phiM)
    MS = dense_hess(mod, phiD, phiM, ops)
    evS = np.linalg.eigvalsh(MS)
    MV = vector_mass(mod, phiD, phiM)
    evV = np.linalg.eigvalsh(MV)
    lam = np.linalg.eigvalsh(D)

    def f(X, c=None):
        X = np.maximum(X, 0.0)
        if sch.kind != 'ms':
            raise ValueError
        cc = sch.c if c is None else c
        o = np.zeros_like(X); nz = X > 1e-300
        o[nz] = X[nz] ** 2 * (np.log(X[nz] / sch.mu2) - cc) / (64 * math.pi ** 2)
        return o
    return dict(S=float(np.sum(f(evS))), V=3 * float(np.sum(f(evV))), F=-float(np.sum(f(lam ** 2))))


def make_model(nf, Kunit, F, cD_fac, phi_w=1.0, g=0.53):
    return L.Model(Kunit, F, nf, g, cD_fac * g, math.sqrt(8) * g, phi_w=phi_w)


def run_suite(tag, mod, nsel, hFD=1e-3):
    res = {}
    nD, nM = mod.nD, mod.nM
    ops = dense_ops(mod)
    z = np.zeros(nD), np.zeros(nM)
    # T1
    K = np.tensordot(rng.standard_normal(nD), mod.k, axes=1)
    M = mod.M0 + np.tensordot(rng.standard_normal(nM), mod.m, axes=1)
    D = L.operator(mod.nf, K=K, M=M)
    lhs = np.real(np.trace(np.linalg.matrix_power(D, 4)))
    Kh, Mh = K.conj().T, M.conj().T
    rhs = np.real(4 * np.trace((Kh @ K) @ (Kh @ K)) + 8 * np.trace(Kh @ Mh @ M @ K) + 2 * np.trace((Mh @ M) @ (Mh @ M)))
    res['T1 TrD4 block formula rel err'] = abs(lhs - rhs) / abs(lhs)
    # T2 Hessian at D0
    Hd = dense_hess(mod, *z, ops)
    res['T2 Dirac block B vs dense Hessian'] = rel(mod.B, Hd[:nD, :nD])
    res['T2 Majorana block MH vs dense Hessian'] = rel(mod.MH, Hd[nD:, nD:])
    res['T2 Dirac-Majorana cross block max'] = float(np.max(np.abs(Hd[:nD, nD:])))
    # dense Hessian itself vs finite differences of V at a random point
    pD, pM = 0.3 * rng.standard_normal(nD), 0.3 * rng.standard_normal(nM)
    Hr = dense_hess(mod, pD, pM, ops)
    errs = []
    for _ in range(4):
        i, j = rng.integers(0, nD + nM, 2)
        h = 1e-3
        def Vp(si, sj):
            dD, dMm = pD.copy(), pM.copy()
            for idx, s in ((i, si), (j, sj)):
                if idx < nD: dD[idx] += s * h
                else: dMm[idx - nD] += s * h
            return Vtree(mod, dD, dMm)
        fd = (Vp(1, 1) - Vp(1, -1) - Vp(-1, 1) + Vp(-1, -1)) / (4 * h * h)
        errs.append(abs(fd - Hr[i, j]) / max(1e-12, np.max(np.abs(Hr))))
    res['T2 dense Hessian formula vs finite differences (max err / max|H|)'] = max(errs)
    # T3 third derivatives T[a, p, A] = d/d phi_A of the Dirac block of M_S^2
    h = 1e-3
    errs = []
    for A in rng.choice(nM, 3, replace=False):
        e = np.zeros(nM); e[A] = h
        dH = (dense_hess(mod, z[0], e, ops) - dense_hess(mod, z[0], -e, ops)) / (2 * h)
        errs.append(rel(mod.T[:, :, A], dH[:nD, :nD]) if np.max(np.abs(dH[:nD, :nD])) > 1e-12 else float(np.max(np.abs(mod.T[:, :, A]))))
    res['T3 third derivative T[a,p,A] vs FD of the dense Hessian (max rel)'] = max(errs)
    a = rng.integers(0, nD)
    e = np.zeros(nD); e[a] = h
    dH = (dense_hess(mod, e, z[1], ops) - dense_hess(mod, -e, z[1], ops)) / (2 * h)
    res['T3 Dirac-Dirac and Majorana-Majorana blocks of d_a M_S^2 (max abs, should be 0)'] = float(max(np.max(np.abs(dH[:nD, :nD])), np.max(np.abs(dH[nD:, nD:]))))
    res['T3 Dirac-Majorana block of d_a M_S^2 vs T[a] (rel)'] = rel(dH[:nD, nD:], mod.T[a])
    # T4 lam_contract against finite differences of the dense Hessian in (a, b)
    FD = rng.standard_normal((nD, nD)); FD = FD + FD.T
    FM = rng.standard_normal((nM, nM)); FM = FM + FM.T
    lc = mod.lam_contract(FD, FM)
    errs = []
    for _ in range(3):
        a, b = rng.integers(0, nD, 2)
        ea, eb = np.zeros(nD), np.zeros(nD); ea[a] = h; eb[b] = h
        d2 = (dense_hess(mod, ea + eb, z[1], ops) - dense_hess(mod, ea - eb, z[1], ops)
              - dense_hess(mod, -ea + eb, z[1], ops) + dense_hess(mod, -ea - eb, z[1], ops)) / (4 * h * h)
        val = np.sum(FD * d2[:nD, :nD]) + np.sum(FM * d2[nD:, nD:])
        errs.append(abs(val - lc[a, b]) / max(1e-12, np.max(np.abs(lc))))
    res['T4 lam_contract vs FD of dense Hessian (max err / max)'] = max(errs)
    # T5 gauge invariance: d/dtheta V(phi + theta delta_X phi) = 0; closure of the Dirac span
    clos = 0.0
    for gen in mod.gens:
        dk = L.dK(gen, mod.KU)
        proj = np.tensordot(L.gram(mod.KU, dk).T, mod.KU, axes=1)
        clos = max(clos, float(np.max(np.abs(dk - proj))))
    res['T5 closure of the Dirac span under PS (max residual)'] = clos
    inv = 0.0
    for gen in mod.gens[::4]:
        Kd = np.tensordot(pD, mod.KU, axes=1); Hm = mod.phi_w * mod.HU[L.IW] + np.tensordot(pM, mod.HU, axes=1)
        dk = L.dK(gen, Kd); dh = L.dM(gen, Hm)
        cD = np.real(np.einsum('aij,ij->a', np.conj(mod.KU), dk))
        cM = 2 * np.real(np.einsum('aij,ij->a', np.conj(mod.HU), dh))
        hh = 1e-4
        vp = Vtree(mod, pD + hh * cD, pM + hh * cM - 0 * pM); vm = Vtree(mod, pD - hh * cD, pM - hh * cM)
        inv = max(inv, abs(vp - vm) / (2 * hh) / max(1e-12, abs(Vtree(mod, pD, pM))))
    res['T5 gauge invariance of V_tree (directional derivative / V)'] = inv
    # T6-T8: DK Hessians vs finite differences of the full one-loop potential (MS-bar)
    mv = np.linalg.eigvalsh(mod.MV0)
    m2 = float(np.max(mv))
    sch = L.Scheme('ms', mu2=m2, c=1.5)
    schV = L.Scheme('ms', mu2=m2, c=5.0 / 6)
    floor = 1e-30
    HS, info = mod.hess_scalar(sch, floor)
    HV = mod.hess_vector(schV, floor)
    HF = mod.hess_fermion(sch, floor)
    res['T6 IR: max coupling between light Dirac and light Majorana states'] = info['ir_coupling_max']
    res['T6 n light scalars (Dirac, Majorana)'] = [info['n_light_D'], info['n_light_M']]
    sel = rng.choice(nD, nsel, replace=False)
    hh = 2e-3
    errs = {'S': [], 'V': [], 'F': []}
    for a in sel[:3]:
        for b in sel[:3]:
            if b < a:
                continue
            ea, eb = np.zeros(nD), np.zeros(nD); ea[a] = hh; eb[b] = hh
            vals = {}
            for sa, sb in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                p = V1_parts(mod, sa * ea + sb * eb, z[1], sch, ops)
                pv = V1_parts(mod, sa * ea + sb * eb, z[1], schV, ops)
                vals[(sa, sb)] = (p['S'], pv['V'], p['F'])
            for k_, idx, Hm_ in (('S', 0, HS), ('V', 1, HV), ('F', 2, HF)):
                fd = (vals[(1, 1)][idx] - vals[(1, -1)][idx] - vals[(-1, 1)][idx] + vals[(-1, -1)][idx]) / (4 * hh * hh)
                scale = max(1e-14, np.max(np.abs(Hm_)))
                errs[k_].append(abs(fd - Hm_[a, b]) / scale)
    res['T6 scalar DK Hessian vs FD (max err / max|H|)'] = max(errs['S'])
    res['T7 vector DK Hessian vs FD'] = max(errs['V'])
    res['T8 fermion DK Hessian vs FD'] = max(errs['F'])
    # T9 ln mu^2 coefficients vs beta_LL
    beta = mod.beta_LL()
    e1 = math.e
    s2 = L.Scheme('ms', mu2=m2 * e1, c=1.5); s2V = L.Scheme('ms', mu2=m2 * e1, c=5.0 / 6)
    dS = mod.hess_scalar(s2, floor)[0] - HS
    dV = mod.hess_vector(s2V, floor) - HV
    dF = mod.hess_fermion(s2, floor) - HF
    res['T9 scalar: -32pi^2 dH/dln mu^2 vs beta scal'] = rel(-32 * math.pi ** 2 * dS, beta['scal'])
    res['T9 vector: vs beta vec'] = rel(-32 * math.pi ** 2 * dV, beta['vec'])
    res['T9 fermion: vs beta ferm (= -8 g^2 B)'] = rel(-32 * math.pi ** 2 * dF, beta['ferm'])
    return res


# ---------------- nf = 1: P2's complex bidoublet + random Dirac directions ----------------
nf = 1
bid = []
for a in range(2):
    for al in range(2):
        for ph in (1, 1j):
            C = np.zeros((2, 2), complex); C[a, al] = ph
            bid.append(np.kron(L.I4, C))
extra = [rng.standard_normal((8, 8)) + 1j * rng.standard_normal((8, 8)) for _ in range(6)]
KU1 = L.orthoK(np.array(bid + extra))
mod1 = make_model(1, KU1, np.eye(1), math.sqrt(2), phi_w=1.3)
OUT['nf=1 random'] = run_suite('nf1', mod1, nsel=4)
print('nf=1', json.dumps(OUT['nf=1 random'], indent=1, default=float), '%.0f s' % (time.time() - t0), flush=True)
# P2's exact content (8 bidoublet directions only): gauge closure must hold
modP = make_model(1, L.orthoK(np.array(bid)), np.eye(1), 1.0, phi_w=math.sqrt(2), g=math.sqrt(0.28))
OUT['nf=1 P2 content'] = run_suite('P2', modP, nsel=4)
print('P2 content', json.dumps(OUT['nf=1 P2 content'], indent=1, default=float), '%.0f s' % (time.time() - t0), flush=True)

# ---------------- nf = 3: a slice of the F arena (texture r=0.3, F = REF_A random) ----------------
Yu, Yd, Ye = Dt.base_yukawas()
tex = dict(Dt.textures())
FB = L.orthoK(L.arena_F_mats(Yu, Yd, tex['r=0.3'], Ye))
OUT['nf=3 F arena dim'] = len(FB)
rngF = np.random.default_rng(777)
Zr = rngF.standard_normal((3, 3)) + 1j * rngF.standard_normal((3, 3))
Qh, Rh = np.linalg.qr(Zr)
Wh = Qh * (np.diag(Rh) / np.abs(np.diag(Rh)))
F_rand = Wh @ np.diag([0.03, 0.2, 0.9]) @ Wh.T
sub = FB[rng.choice(len(FB), 10, replace=False)]
mod3 = make_model(3, L.orthoK(sub), F_rand, math.sqrt(2), phi_w=0.9)
r3 = run_suite('nf3', mod3, nsel=3)
r3.pop('T5 closure of the Dirac span under PS (max residual)')      # a random slice is not PS-closed
OUT['nf=3 F slice'] = r3
modF = make_model(3, FB, F_rand, math.sqrt(2), phi_w=0.9)
clos = 0.0
for gen in modF.gens:
    dk = L.dK(gen, modF.KU)
    proj = np.tensordot(L.gram(modF.KU, dk).T, modF.KU, axes=1)
    clos = max(clos, float(np.max(np.abs(dk - proj))))
OUT['nf=3 F arena closure under PS (max residual)'] = clos
print('nf=3', json.dumps(OUT['nf=3 F slice'], indent=1, default=float), 'closure', clos, '%.0f s' % (time.time() - t0), flush=True)
(HERE / 'bnl_tests.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
print('DONE %.0f s' % (time.time() - t0))
