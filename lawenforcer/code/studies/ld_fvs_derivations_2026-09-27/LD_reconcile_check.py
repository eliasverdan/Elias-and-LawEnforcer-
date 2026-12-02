"""LD_reconcile_check.py -- the reconciler's independent check for Test LD (derivation stage; no fit, no Q solve,
no M_t).  Built from scratch (does not import LD_A_* or LD_B_*); imports pt_engine / jl_common only for
ps_gauge_coeffs, CONTENTS, ps_rhs, heavy_spectrum, swap_content (no startup()).

Conventions
- 16 left-handed Weyl fermions of one family.  F = (4,2,1): index 2*al + a (a = 0 up: u_L, nu_L; a = 1 down).
  F^c = (4bar,1,2): index 8 + 2*al + i (i = 0: u^c, nu^c; i = 1: d^c, e^c).  al = 3 is the lepton.
- Holomorphic couplings of complex scalars z: L = -(1/2) M^z_ij psi_i psi_j z + h.c.; real fields z = (x + i y)/sqrt2,
  so Y^x = M/sqrt2, Y^y = i M/sqrt2.  Real scalars (the engine's s): L = -(1/2) Y^s psi psi s.
- LWX (hep-ph/0211440), kappa = 1/2, non-gauge part:
    16pi^2 beta_Y^a = 1/2[Y2^T Y^a + Y^a Y2] + 2 Y^b Y^a+ Y^b + Y^b Re Tr(Y^b+ Y^a),  Y2 = sum_b Y^b+ Y^b.
- Dirac (engine's reduced h_u sector): complex doublet H_b, M^{H_b}_{(al a),(al 0)^c} = y_al eps_{ab},
  y_al = y_t (al < 3), y_nu (al = 3).  H_1 is the neutral component (u_L u^c, nu_L nu^c).
- Delta_R: 30 complex fields, C_B = S4_{al be} (x) S2_{ij} on F^c (S_kk = E_kk, S_kl = (E_kl+E_lk)/sqrt2), coupling
  M^B = f_D C_B = sqrt2 f C_B in ENGINE units (f = f_D/sqrt2, M_N = f w).  Class-resolved couplings: each ENTRY of M^B
  carries the coupling of its fermion-type pair (uu, ud, dd, un, ue, dn, de, nn, ne, ee).
- Delta_L: the same on F, classes qq, ql, ll.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, math, itertools
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np

rng = np.random.default_rng(20260927)
NF = 16
S2 = math.sqrt(2.0)
checks = []


def check(name, ok, detail=''):
    checks.append((name, bool(ok)))
    print('%-6s %-70s %s' % ('PASS' if ok else 'FAIL', name, detail), flush=True)


def iF(al, a):
    return 2 * al + a


def iFc(al, i):
    return 8 + 2 * al + i


def ftype_c(al, i):
    return ('u' if i == 0 else 'd') if al < 3 else ('n' if i == 0 else 'e')


def ftype_L(al, a):
    return 'q' if al < 3 else 'l'


def Smat(k, l, n):
    S = np.zeros((n, n))
    if k == l:
        S[k, k] = 1.0
    else:
        S[k, l] = S[l, k] = 1.0 / S2
    return S


def delta_fields(side):
    """List of (entries) for the 30 fields: each field = list of (i, j, value) with i <= j over the 16-dim space
    (both (i,j) and (j,i) filled when building M), value = unit-coupling Clebsch entry."""
    fields = []
    for al, be in itertools.combinations_with_replacement(range(4), 2):
        for i, j in itertools.combinations_with_replacement(range(2), 2):
            C = np.zeros((NF, NF))
            S4, S2m = Smat(al, be, 4), Smat(i, j, 2)
            for a1 in range(4):
                for b1 in range(4):
                    for k1 in range(2):
                        for l1 in range(2):
                            v = S4[a1, b1] * S2m[k1, l1]
                            if v != 0.0:
                                if side == 'R':
                                    C[iFc(a1, k1), iFc(b1, l1)] = v
                                else:
                                    C[iF(a1, k1), iF(b1, l1)] = v
            fields.append(C)
    return fields


FR = delta_fields('R')
FL = delta_fields('L')
typ = {}
for al in range(4):
    for i in range(2):
        typ[iFc(al, i)] = ftype_c(al, i)
        typ[iF(al, i)] = ftype_L(al, i)


def cls(i, j):
    return ''.join(sorted(typ[i] + typ[j], key=lambda c: 'udneql'.index(c)))


# orthonormality
G = np.array([[np.sum(A * B) for B in FR] for A in FR])
check('Delta_R Clebsches orthonormal (30)', np.max(np.abs(G - np.eye(30))) < 1e-14, '%.1e' % np.max(np.abs(G - np.eye(30))))


def build(yt, yn, fR, fL, singlet=None, real_s_only=False):
    """Real-field Yukawa list.  fR, fL: dict class -> engine-unit coupling (or None).  singlet: engine f for the
    real s alone (the engine's reduced model)."""
    Ys, labels = [], []
    # Dirac: complex doublet H_b
    for b in range(2):
        M = np.zeros((NF, NF), complex)
        for al in range(4):
            y = yt if al < 3 else yn
            for a in range(2):
                eps = [[0, 1], [-1, 0]][a][b]
                if eps:
                    M[iF(al, a), iFc(al, 0)] = M[iFc(al, 0), iF(al, a)] = y * eps
        Ys += [M / S2, 1j * M / S2]
        labels += [('H', b, 'x'), ('H', b, 'y')]
    if singlet is not None:
        M = np.zeros((NF, NF), complex)
        M[iFc(3, 0), iFc(3, 0)] = singlet
        Ys.append(M)
        labels.append(('s',))
    for side, fields, fc in (('R', FR, fR), ('L', FL, fL)):
        if fc is None:
            continue
        for k, C in enumerate(fields):
            M = np.zeros((NF, NF), complex)
            for i, j in zip(*np.nonzero(C)):
                M[i, j] = S2 * fc[cls(i, j)] * C[i, j]
            Ys += [M / S2, 1j * M / S2]
            labels += [(side, k, 'x'), (side, k, 'y')]
    return Ys, labels


def beta_all(Ys, parts=False):
    Y2 = sum(Y.conj().T @ Y for Y in Ys)
    out = []
    for Ya in Ys:
        legs = 0.5 * (Y2.T @ Ya + Ya @ Y2)
        vert = 2 * sum(Yb @ Ya.conj().T @ Yb for Yb in Ys)
        wf = sum(Yb * np.real(np.trace(Yb.conj().T @ Ya)) for Yb in Ys)
        out.append((legs, vert, wf) if parts else legs + vert + wf)
    return out, Y2


CR = ['uu', 'ud', 'dd', 'un', 'ue', 'dn', 'de', 'nn', 'ne', 'ee']
CLc = ['qq', 'ql', 'll']

# --------------------------------------------------------------------------------------------------------------
print('\n(1) Schur Y2, f map, singlet control, covariant R and P decomposition (engine units)')
f = 0.87
fR = {c: f for c in CR}
Ys, lab = build(0.0, 0.0, fR, None)
Y2 = sum(Y.conj().T @ Y for Y in Ys)
d = np.real(np.diag(Y2))
check('Y2(F^c) = 15/2 F on all 8 F^c components (Delta_R only)', np.max(np.abs(d[8:] - 7.5 * f * f)) < 1e-12,
      'max dev %.1e; Y2(u^c)-Y2(nu^c) = %.1e' % (np.max(np.abs(d[8:] - 7.5 * f * f)), d[iFc(0, 0)] - d[iFc(3, 0)]))
check('Y2(F) = 0 with Delta_R only; Y2 diagonal', np.max(np.abs(d[:8])) < 1e-14 and
      np.max(np.abs(Y2 - np.diag(np.diag(Y2)))) < 1e-14)
# f map: vev <delta0> = w/sqrt2 -> fermion mass matrix M = sum_B M^B <z_B>
k0 = [k for k, C in enumerate(FR) if C[iFc(3, 0), iFc(3, 0)] == 1.0][0]
w = 1.0
Mass = np.zeros((NF, NF), complex)
Cc = FR[k0]
Mass = S2 * f * Cc * (w / S2)
check('M_N = f w (engine f = f_D/sqrt2) from <delta0> = w/sqrt2', abs(Mass[iFc(3, 0), iFc(3, 0)] - f * w) < 1e-15,
      'M_N/w = %.12f, f = %.12f' % (Mass[iFc(3, 0), iFc(3, 0)].real, f))


def proj(beta, Y, i, j):
    return (beta[i, j] / Y[i, j]).real


# singlet control: Dirac + real s
yt, yn = 0.53, 0.71
Ys, lab = build(yt, yn, None, None, singlet=f)
bet, _ = beta_all(Ys, parts=True)
ks = lab.index(('s',))
legs, vert, wf = bet[ks]
n = iFc(3, 0)
lg, vt, wv = proj(legs, Ys[ks], n, n), proj(vert, Ys[ks], n, n), proj(wf, Ys[ks], n, n)
F = f * f
check('singlet: beta_f/f = (F + 2yn^2) + 2F + F = 4F + 2yn^2 (engine)',
      abs(lg - (F + 2 * yn * yn)) < 1e-12 and abs(vt - 2 * F) < 1e-12 and abs(wv - F) < 1e-12,
      'legs %.6f vertex %.6f wf %.6f' % (lg, vt, wv))
kh = lab.index(('H', 1, 'x'))
btot = [a + b + c for (a, b, c) in bet]
byt = proj(btot[kh], Ys[kh], iF(0, 0), iFc(0, 0))
byn = proj(btot[kh], Ys[kh], iF(3, 0), iFc(3, 0))
check('singlet: beta_yt = 9/2 yt^2 + yn^2; beta_ynu = 3yt^2 + 5/2 yn^2 + 1/2 F (engine)',
      abs(byt - (4.5 * yt * yt + yn * yn)) < 1e-12 and abs(byn - (3 * yt * yt + 2.5 * yn * yn + 0.5 * F)) < 1e-12,
      '%.10f %.10f' % (byt, byn))

for var in ('R', 'P'):
    fLd = {c: f for c in CLc} if var == 'P' else None
    Ys, lab = build(yt, yn, fR, fLd)
    bet, _ = beta_all(Ys, parts=True)
    btot = [a + b + c for (a, b, c) in bet]
    kd = lab.index(('R', k0, 'x'))
    legs, vert, wf = bet[kd]
    lg, vt, wv = proj(legs, Ys[kd], n, n), proj(vert, Ys[kd], n, n), proj(wf, Ys[kd], n, n)
    kh = lab.index(('H', 1, 'x'))
    byt = proj(btot[kh], Ys[kh], iF(0, 0), iFc(0, 0))
    byn = proj(btot[kh], Ys[kh], iF(3, 0), iFc(3, 0))
    extra = (3.75 * F if var == 'P' else 0.0)
    check('%s: beta_f/f = legs 15/2F+2yn^2 | vertex 0 | wf F  (17/2 F; c_Y = 4.25 in f_D units)' % var,
          abs(lg - (7.5 * F + 2 * yn * yn)) < 1e-12 and abs(vt) < 1e-12 and abs(wv - F) < 1e-12,
          'legs %.6f vertex %.1e wf %.6f' % (lg, vt, wv))
    check('%s: beta_yt - engine = 15/4 F %s' % (var, '+ 15/4 FL' if var == 'P' else ''),
          abs(byt - (4.5 * yt * yt + yn * yn) - 3.75 * F - extra) < 1e-12,
          'diff/F = %.10f' % ((byt - 4.5 * yt * yt - yn * yn) / F))
    check('%s: beta_ynu - engine = 15/4 F - 1/2 F %s' % (var, '+ 15/4 FL' if var == 'P' else ''),
          abs(byn - (3 * yt * yt + 2.5 * yn * yn + 0.5 * F) - 3.25 * F - extra) < 1e-12,
          'diff/F = %.10f' % ((byn - 3 * yt * yt - 2.5 * yn * yn - 0.5 * F) / F))
    if var == 'P':
        kl = [k for k, C in enumerate(FL) if C[iF(3, 0), iF(3, 0)] == 1.0][0]
        kL = lab.index(('L', kl, 'x'))
        bl = proj(btot[kL], Ys[kL], iF(3, 0), iF(3, 0))
        check('P: beta_fL/fL = 17/2 fL^2 + 1 yn^2 (vs 2 yn^2 for f_R)', abs(bl - (8.5 * F + yn * yn)) < 1e-12,
              '%.10f' % bl)

# --------------------------------------------------------------------------------------------------------------
print('\n(2) class-resolved Delta Yukawas: explicit LWX beta vs the closed formula, at random NON-covariant classes')
W_R = {'n': dict(nn=1.0, ne=0.5, un=1.5, dn=0.75), 'e': dict(ee=1.0, ne=0.5, de=1.5, ue=0.75),
       'u': dict(uu=2.0, ud=1.0, un=0.5, ue=0.25), 'd': dict(dd=2.0, ud=1.0, de=0.5, dn=0.25)}
W_L = {'q': dict(qq=3.0, ql=0.75), 'l': dict(ll=1.5, ql=2.25)}


def formula(yt, yn, fR, fL):
    """Closed formulas (engine units).  Returns dict class -> 16pi^2 dln f_c/dt (non-gauge), and (dyt, dyn) legs."""
    DR = dict(u=2 * yt * yt, d=0.0, n=2 * yn * yn, e=0.0)
    DL = dict(q=yt * yt, l=yn * yn)
    Y2R = {t: 2 * sum(wt * fR[c] ** 2 for c, wt in W_R[t].items()) for t in W_R}
    Y2L = {t: (2 * sum(wt * fL[c] ** 2 for c, wt in W_L[t].items()) if fL else 0.0) for t in W_L}
    out = {}
    for c in CR:
        a, b = c[0], c[1]
        wfv = 0.5 * (fR['ue'] ** 2 + fR['dn'] ** 2) if c in ('ue', 'dn') else fR[c] ** 2
        out[c] = 0.5 * (Y2R[a] + Y2R[b]) + wfv + 0.5 * (DR[a] + DR[b])
    if fL:
        for c in CLc:
            a, b = c[0], c[1]
            out[c] = 0.5 * (Y2L[a] + Y2L[b]) + fL[c] ** 2 + 0.5 * (DL[a] + DL[b])
    legs_yt = 0.5 * (Y2R['u'] + Y2L['q'])
    legs_yn = 0.5 * (Y2R['n'] + Y2L['l'])
    return out, legs_yt, legs_yn, Y2R, Y2L


maxdev = 0.0
for trial in range(4):
    yt, yn = rng.uniform(0.3, 0.9, 2)
    fR = {c: rng.uniform(0.4, 1.2) for c in CR}
    fL = {c: rng.uniform(0.4, 1.2) for c in CLc}
    Ys, lab = build(yt, yn, fR, fL)
    btot, Y2 = beta_all(Ys)
    form, lyt, lyn, Y2R, Y2L = formula(yt, yn, fR, fL)
    # every nonzero entry of every Delta field: beta_ij / Y_ij equals the formula of its class, and no new entries
    for side, fields in (('R', FR), ('L', FL)):
        for k, C in enumerate(fields):
            kx = lab.index((side, k, 'x'))
            B, Y = btot[kx], Ys[kx]
            mask = np.abs(Y) > 0
            maxdev = max(maxdev, np.max(np.abs(B[~mask])))            # nothing generated off the ansatz
            for i, j in zip(*np.nonzero(mask)):
                maxdev = max(maxdev, abs(proj(B, Y, i, j) - form[cls(i, j)]))
    # Dirac legs
    kh = lab.index(('H', 1, 'x'))
    byt = proj(btot[kh], Ys[kh], iF(0, 0), iFc(0, 0))
    byn = proj(btot[kh], Ys[kh], iF(3, 0), iFc(3, 0))
    maxdev = max(maxdev, abs(byt - (4.5 * yt * yt + yn * yn + lyt)), abs(byn - (3 * yt * yt + 2.5 * yn * yn + lyn)))
    # Y2 of each fermion from the formula
    d = np.real(np.diag(Y2))
    for al in range(4):
        for i in range(2):
            t = ftype_c(al, i)
            DR = dict(u=2 * yt * yt, d=0.0, n=2 * yn * yn, e=0.0)[t]
            maxdev = max(maxdev, abs(d[iFc(al, i)] - Y2R[t] - DR))
check('class-resolved formula = explicit LWX (entries, legs, Y2) at 4 random non-covariant points',
      maxdev < 1e-12, 'max dev %.1e' % maxdev)
# note: the H vertex/wf pieces are exact -- the Dirac betas are unchanged apart from the legs (checked above).

# drift rates at the covariant point (derivative of Y2 ratios from the class formula)
yt, yn, f = 0.6, 0.4, 1.0
fR = {c: f for c in CR}
fL = {c: f for c in CLc}
form, lyt, lyn, Y2R, Y2L = formula(yt, yn, fR, fL)
G = {c: form[c] for c in CR}


def dlnY2(t, W, G):
    tot = sum(W[t].values())
    return sum(wt * 2 * G[c] for c, wt in W[t].items()) / tot


r_un = dlnY2('u', W_R, G) - dlnY2('n', W_R, G)
check('covariant point: 16pi^2 dln[Y2(u^c)/Y2(nu^c)]/dt = (34/15)(yt^2 - yn^2)',
      abs(r_un - 34.0 / 15.0 * (yt * yt - yn * yn)) < 1e-12, '%.12f vs %.12f' % (r_un, 34 / 15 * (yt * yt - yn * yn)))
r_uF = dlnY2('u', W_R, G) - 2 * G['nn']
r_nF = dlnY2('n', W_R, G) - 2 * G['nn']
check('relative to the engine F = f_nn^2: dln[Y2(u^c)/(15/2 F)] = (46 yt^2 - 56 yn^2)/15',
      abs(r_uF - (46 * yt * yt - 56 * yn * yn) / 15) < 1e-12, '%.12f' % r_uF)
check('relative to the engine F: dln[Y2(nu^c)/(15/2 F)] = (12 yt^2 - 22 yn^2)/15',
      abs(r_nF - (12 * yt * yt - 22 * yn * yn) / 15) < 1e-12, '%.12f' % r_nF)
GL_ = {c: form[c] for c in CLc}
r_ql = dlnY2('q', W_L, GL_) - dlnY2('l', W_L, GL_)
check('Delta_L: dln[Y2(Q)/Y2(L)] = (6/5)(yt^2 - yn^2)', abs(r_ql - 1.2 * (yt * yt - yn * yn)) < 1e-12, '%.12f' % r_ql)

# --------------------------------------------------------------------------------------------------------------
print('\n(3) two-loop gauge Yukawa trace (1/d(G)) Tr[C2(F) sum Y Y+], engine units, (SU4, SU2L, SU2R)')
C2F = np.zeros((3, NF))
for al in range(4):
    for i in range(2):
        C2F[:, iF(al, i)] = (15 / 8, 0.75, 0.0)
        C2F[:, iFc(al, i)] = (15 / 8, 0.0, 0.75)
dG = np.array([15.0, 3.0, 3.0])
f = 1.0


def trace(Ys):
    YY = sum(Y @ Y.conj().T for Y in Ys)
    return np.array([np.real(np.sum(C2F[a] * np.diag(YY))) / dG[a] for a in range(3)])


tS = trace(build(0, 0, None, None, singlet=f)[0])
tR = trace(build(0, 0, {c: f for c in CR}, None)[0])
tP = trace(build(0, 0, {c: f for c in CR}, {c: f for c in CLc})[0])
tD = trace(build(1.0, 0.0, None, None)[0]), trace(build(0.0, 1.0, None, None)[0])
check('singlet trace = (1/8, 0, 1/4) F (= yuk2_f)', np.max(np.abs(tS - [1 / 8, 0, 1 / 4])) < 1e-13, str(tS))
check('R trace = (15/2, 0, 15) F', np.max(np.abs(tR - [7.5, 0, 15])) < 1e-12, str(tR))
check('P trace (fL = f) = (15, 15, 15) F', np.max(np.abs(tP - [15, 15, 15])) < 1e-12, str(tP))
check('Dirac traces = (3/2, 3/2, 3/2) yt^2, (1/2, 1/2, 1/2) yn^2 (= PS_YUK2)',
      np.max(np.abs(tD[0] - 1.5)) < 1e-12 and np.max(np.abs(tD[1] - 0.5)) < 1e-12, '%s %s' % tD)

# --------------------------------------------------------------------------------------------------------------
print('\n(4) vector masses at <delta0> = w/sqrt2: cW and the heavy spectrum (own generators)')


def su_n_gens(N):
    gens = []
    for a in range(N):
        for b in range(a + 1, N):
            M = np.zeros((N, N), complex); M[a, b] = M[b, a] = 0.5; gens.append(M)
            M = np.zeros((N, N), complex); M[a, b] = -0.5j; M[b, a] = 0.5j; gens.append(M)
    for k in range(1, N):
        M = np.zeros((N, N), complex)
        for a in range(k):
            M[a, a] = 1.0
        M[k, k] = -k
        gens.append(M / math.sqrt(2 * k * (k + 1)))
    return gens


T4, T2 = su_n_gens(4), su_n_gens(2)
I4, I2 = np.eye(4), np.eye(2)
# generators on the 8-dim F^c space (4bar x 2): -T* on each factor (conjugate reps)
g4v, gLv, gRv = 0.63, 0.51, 0.47
gens = [(-np.kron(T.conj(), I2), g4v) for T in T4] + [(np.zeros((8, 8)), gLv) for T in T2] + \
       [(-np.kron(I4, T.conj()), gRv) for T in T2]
V = np.zeros((8, 8), complex)
V[2 * 3 + 0, 2 * 3 + 0] = w / S2                       # nu^c nu^c entry
dV = [g * (t.T @ V + V @ t) for (t, g) in gens]        # variation of the symmetric tensor
M2 = np.array([[2 * np.real(np.sum(a.conj() * b)) for b in dV] for a in dV])
ev = np.sort(np.linalg.eigvalsh(M2))
exp = np.sort([0.0] * 12 + [gRv ** 2 * w * w / 2] * 2 + [g4v ** 2 * w * w / 2] * 6 + [w * w * (gRv ** 2 + 1.5 * g4v ** 2)])
check('M_V^2 spectrum = {0 x12, gR^2 w^2/2 x2, g4^2 w^2/2 x6, w^2(gR^2+3/2 g4^2)}: cW = 1/sqrt2',
      np.max(np.abs(ev - exp)) < 1e-13, 'max dev %.1e' % np.max(np.abs(ev - exp)))

# --------------------------------------------------------------------------------------------------------------
print('\n(5) engine: b coefficients, content data, swap defect, heavy_spectrum, prototype rhs wrapper')
import pt_engine as E
import jl_common as J
LD = [('1', '2', '2', 1), ('10', '1', '3', 1), ('10', '3', '1', 1), ('1', '1', '3', 0.5), ('1', '3', '1', 0.5)]
LD0 = LD[:3]
bLD, babLD = E.ps_gauge_coeffs(E.FERMIONS_PS, LD)
bLD0, babLD0 = E.ps_gauge_coeffs(E.FERMIONS_PS, LD0)
print('  b(LD) =', bLD, '\n  bab(LD) =', babLD.tolist(), '\n  b(LD0) =', bLD0, '\n  bab(LD0) =', babLD0.tolist())
check('b(LD) = (-14/3, 4, 4)', np.max(np.abs(bLD - [-14 / 3, 4, 4])) < 1e-12)
check('b(LD0) = (-14/3, 11/3, 11/3)', np.max(np.abs(bLD0 - [-14 / 3, 11 / 3, 11 / 3])) < 1e-12)
check('bab(LD) L-R symmetric', abs(babLD[1, 1] - babLD[2, 2]) < 1e-12 and abs(babLD[1, 0] - babLD[2, 0]) < 1e-12
      and abs(babLD[0, 1] - babLD[0, 2]) < 1e-12)
with J.swap_content(LD) as Cnew:
    kept = {k: Cnew[k] for k in ('s_rep', 'cW', 'c4s', 'cRs', 'a44', 'a4R', 'aRR', 'hRR')}
check('swap_content(LD) keeps the (4,1,2) carrier data (the defect to repair)', kept['cW'] == 0.5 and
      kept['s_rep'] == ('4', '1', '2'), str(kept))
g = E.CONTENTS['general']
check("CONTENTS['general'] carrier data = (10,1,3), 1/sqrt2, 9/2, 2, 45/2, 18, 9, 3",
      g['s_rep'] == ('10', '1', '3') and abs(g['cW'] - 1 / S2) < 1e-15 and
      (g['c4s'], g['cRs'], g['a44'], g['a4R'], g['aRR'], g['hRR']) == (4.5, 2.0, 22.5, 18.0, 9.0, 3.0))
# heavy_spectrum: rebinding to the 'general' branch gives M_WR = m_R
mR, g4R, gRR, ls, fv = 4.0e13, 0.57, 0.54, 0.15, 0.9
spc = E.heavy_spectrum(g4R, gRR, ls, fv, mR, 'general')
with J.swap_content(LD) as Cnew:
    Cnew['cW'] = 1 / S2
    spb = E.heavy_spectrum(g4R, gRR, ls, fv, mR, 'composite')
check("heavy_spectrum('general'): M_WR = m_R, w = sqrt2 m_R/gR, M_N = f w",
      abs(spc['M_WR'] / mR - 1) < 1e-14 and abs(spc['w'] - S2 * mR / gRR) < 1e-3 and abs(spc['M_N'] - fv * spc['w']) < 1e-3,
      'M_WR/m_R = %.15f' % (spc['M_WR'] / mR))
check("heavy_spectrum('composite') with cW swapped gives the wrong M_WR = sqrt2 m_R (must be rebound)",
      abs(spb['M_WR'] / mR - S2) < 1e-12, 'M_WR/m_R = %.12f' % (spb['M_WR'] / mR))

K1 = E.K1


def rhs_LD(t, y, P):
    """Reconciler's prototype of the rebound ps_rhs (primary Schur truncation).  P['ld'] in {'off','R','P'};
    P['ld_eps'] homotopy factor (1 = the model); P['ld_yuk2'] covariant two-loop f trace on/off."""
    out = list(E.ps_rhs(t, y, P))
    mode = P.get('ld', 'off')
    if mode == 'off' or not (P['has_s'] and P['has_N']):
        return out
    eps = P.get('ld_eps', 1.0)
    g4, gL, gR, yt, yn, f = y[:6]
    F = f * f
    FL = F if mode == 'P' else 0.0
    out[3] += eps * K1 * yt * (3.75 * F + 3.75 * FL)
    out[4] += eps * K1 * yn * (3.25 * F + 3.75 * FL)
    out[5] += eps * K1 * f * (4.5 * F)
    if P.get('ld_yuk2', False) and P['gl'] >= 2:
        Yc = (7.5 * F, 0.0, 15.0 * F) if mode == 'R' else (15.0 * F, 15.0 * F, 15.0 * F)
        Ye = (F / 8.0, 0.0, F / 4.0) if P.get('yuk2_f', False) else (0.0, 0.0, 0.0)
        for a, gg in enumerate((g4, gL, gR)):
            out[a] -= eps * gg ** 3 * K1 * K1 * (Yc[a] - Ye[a])
    return out


cfg = E.default_cfg()
P0 = E.ps_params(cfg, True, True)
mx = 0.0
for k in range(200):
    y = list(rng.uniform(0.2, 1.3, 6)) + list(rng.uniform(-0.3, 0.3, 3))
    for hs, hn in ((True, True), (True, False), (False, True), (False, False)):
        P = E.ps_params(cfg, hs, hn)
        for mode in ('off', 'R', 'P'):
            P['ld'] = mode; P['ld_eps'] = 0.0 if mode != 'off' else 1.0
            mx = max(mx, np.max(np.abs(np.array(rhs_LD(0.0, y, P)) - np.array(E.ps_rhs(0.0, y, P)))))
check('rebound rhs with legs off (or eps = 0) == E.ps_rhs exactly (200 states x 4 gatings)', mx == 0.0, '%.1e' % mx)
y = [0.55, 0.52, 0.52, 0.48, 0.61, 1.1, 0.01, 0.02, 0.03]
for mode, expd in (('R', (3.75, 3.25, 4.5)), ('P', (7.5, 7.0, 4.5))):
    P = dict(P0); P['ld'] = mode
    dd = np.array(rhs_LD(0.0, y, P)) - np.array(E.ps_rhs(0.0, y, P0))
    got = (dd[3] / K1 / (y[3] * y[5] ** 2), dd[4] / K1 / (y[4] * y[5] ** 2), dd[5] / K1 / y[5] ** 3)
    check('rhs %s: 16pi^2 (dyt, dyn, df) increments / (yt F, yn F, f F) = %s; quartic and gauge rows unchanged'
          % (mode, expd), np.max(np.abs(np.array(got) - expd)) < 1e-10 and np.max(np.abs(dd[[0, 1, 2, 6, 7, 8]])) == 0.0,
          '(%.10f, %.10f, %.10f)' % got)

print('\nSUMMARY: %d/%d checks PASS' % (sum(ok for _, ok in checks), len(checks)))
