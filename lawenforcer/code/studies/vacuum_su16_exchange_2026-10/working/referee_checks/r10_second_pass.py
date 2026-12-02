"""Referee r10 (second pass): the rewrite's protocol, and one open point in my own r8 log.

A. The frozen prefix and N1 unchanged; N2's hygiene; su16_check.py unchanged; the table printer's m3 fix is the only
   change against its dev/ copy, and its output changes only in FACT 1.
B. NOTE.md: the numbers it quotes from the referee's checks, as strings, against the logs.
C. r8's multi-start minimisers at c = 0.10 and 0.15 (kappa = 1.03, eps = -1e-3 k_u rho*^2) were classified with unbroken
   dimension 4, while the constructed point D5 + vev (r8b) has dimension 9 at the same value. Re-run r8's c = 0.10 case
   deterministically, polish its best point with Newton steps on my exact Hessian, and compare: the value, the gauge
   invariants against the constructed point, and the unbroken algebra's singular values.
Usage: python r10_second_pass.py > r10_second_pass_run<k>_output.txt
"""
import sys
import json
import hashlib
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rcommon as R  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
W = HERE.parent
F = W.parent
MARKER = b'\n=== END OF FROZEN PREFIX ===\n'
ok_all = True


def check(name, cond, detail=''):
    global ok_all
    ok_all &= bool(cond)
    print(f"{'PASS' if cond else 'FAIL'}  {name}{(': ' + detail) if detail else ''}", flush=True)


# ---------------------------------------------------------------- A. protocol after the rewrite
fz = (W/'SU16_FROZEN.txt').read_bytes()
j = fz.index(MARKER) + len(MARKER)
pre, post = fz[:j], fz[j:]
check('prefix sha256 unchanged (5d2854b6...59bc)',
      hashlib.sha256(pre).hexdigest() == '5d2854b620d519b58a5dff4d6c3010228af0d9602483c682dfd9edc63be559bc')
# at my first pass the whole file (prefix + N1, 2650 post-prefix bytes) hashed to 1470298b...
check('N1 unchanged (prefix + first 2650 post-prefix bytes = the first pass whole-file hash 1470298b...)',
      hashlib.sha256(pre + post[:2650]).hexdigest()
      == '1470298bc01c2d4985c0eb2f73fa4a6e82b9515cb27f19c437ed2a16b4eb10b0')
n2 = post[2650:].decode('utf-8')
long_ = [ln for ln in n2.split('\n') if len(ln) > 120]
check('N2: ASCII only, LF only, no line over 120, dated header',
      all(ord(ch) < 128 for ch in n2) and '\r' not in n2 and not long_ and n2.lstrip('\n').startswith('--- 21 Oct 2026'),
      f'{len(n2)} bytes, long lines {len(long_)}')
check('su16_check.py unchanged (27b6b707...)', hashlib.sha256((W/'su16_check.py').read_bytes()).hexdigest()
      == '27b6b707e9ec1148f57a509fef26445318969cfb962304baad35c80951251fe4')
a = (W/'dev'/'su16_note_tables_before_referee_m3.py').read_text(encoding='utf-8').split('\n')
b = (W/'su16_note_tables.py').read_text(encoding='utf-8').split('\n')
dl = [(i + 1, x, y) for i, (x, y) in enumerate(zip(a, b)) if x != y]
check('printer: one changed line, the FACT 1 constant', len(a) == len(b) and len(dl) == 1 and '4 g^2' in dl[0][2],
      f'{dl}')
oa = (W/'dev'/'su16_note_tables_output_before_referee_m3.txt').read_text(encoding='utf-8').split('\n')
ob = (W/'su16_note_tables_output.txt').read_text(encoding='utf-8').split('\n')
dlo = [(i + 1, y) for i, (x, y) in enumerate(zip(oa, ob)) if x != y]
check('printer output: only FACT 1 changes, and it reads 4 g^2 = mean diagonal',
      len(oa) == len(ob) and len(dlo) == 1 and 'c against 4 g^2 = 1.145456467600' in dlo[0][1]
      and 'mean diagonal 1.145456467600' in dlo[0][1], f'{dlo}')

# ---------------------------------------------------------------- B. numbers quoted in the NOTE
note = (F/'NOTE.md').read_text(encoding='utf-8')
for s in ('(0.0898, 0.8202)', '9–80%', '9–17%', '400 000 samples', '10 993', '539', '1.000000000', '5/6',
          '22/23 = 5.5/5.75', '11/12 = 22/24', '46/47 = 23.0/23.5', '19 zero modes', '12 Goldstones',
          '0.16, 0.064 and 0.028', '103, 105 and 100', '2.8 × 10⁻⁸', '2.8 × 10⁻⁴', '1.551892', '1.5213',
          '30 to 270', '6.5 × 10⁻¹⁶', '6.1 × 10⁻¹⁶', 'κ < 32/31', '8 × 10⁻¹⁴', '2.3 × 10⁻¹⁵'):
    print(f'   NOTE contains {ascii(s)}: {s in note}', flush=True)

# ---------------------------------------------------------------- C. r8's c = 0.10 tachyonic minimiser
RHO, B = R.RHO, R.B
cc = 0.10
c = dict(R.su16_coeffs(1.03), aO=-cc*B)
Q = R.V4f(R.XD5, c)
ku = R.portal_summary(R.portal_matrix(lambda z: R.V4f(z, c), R.XD5))['k_u']
d1 = R.V4f(R.E_U, c)
d_eff = d1 - ku*ku/(16*Q)
eps = -1e-3*ku*RHO**2
mH2, mphi2 = -2*Q*RHO**2, -ku*RHO**2 + eps
VD5 = -Q*RHO**4
P = -eps/(4*d_eff)
x_sm = np.sqrt(RHO**2 - ku*P/(4*Q))*R.XD5 + np.sqrt(P)*R.E_U
V_sm, _ = R.tree_point(x_sm, c, mH2, mphi2)


def starts(seed):                                   # r8's starts, verbatim order and seed
    rs = np.random.default_rng(seed)
    s0 = np.sqrt(2)*RHO
    st = []
    for i in range(40):
        z = rs.normal(size=80)
        st.append(np.exp(rs.uniform(np.log(0.2), np.log(5)))*s0*z/np.linalg.norm(z))
    for i in range(30):
        h = rs.normal(size=8) + 1j*rs.normal(size=8)
        x = R.x_of(H=R.unitT(np.outer(h, h)))
        w = rs.normal(size=8)
        sh = rs.uniform(0, 0.9)
        st.append(rs.uniform(0.5, 2)*s0*np.concatenate([np.sqrt(1 - sh)*x[:72]/np.linalg.norm(x[:72]),
                                                         np.sqrt(sh)*w/np.linalg.norm(w)]))
    for i in range(10):
        w = np.zeros(80)
        w[72:] = rs.normal(size=8)
        st.append(rs.uniform(0.3, 3)*s0*w/np.linalg.norm(w))
    for base in (R.XD5, R.XD5R, R.XE, R.XC4, R.XSP):
        for f in (0.7, 1.0, 1.4):
            st.append(f*RHO*base)
        st.append(RHO*base + 0.5*RHO*R.E_U)
    for r in (10, 30, 80):
        for i in range(3):
            z = rs.normal(size=80)
            st.append(r*RHO*z/np.linalg.norm(z))
        z = 0.7*R.XD5/np.sqrt(2)
        z[R.PHI_U[0]] = 0.7
        st.append(r*RHO*z/np.linalg.norm(z))
    return st


scale = abs(VD5)


def f(x):
    V, G = R.tree_point(x, c, mH2, mphi2)
    return V/scale, G/scale


res = []
for x0 in starts(13) + [x_sm]:
    r = minimize(f, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=6000, ftol=1e-16, gtol=1e-13, maxls=60))
    res.append((float(r.fun*scale), r.x))
res.sort(key=lambda t: t[0])
Vb, xb = res[0]


def invariants(x):
    """Gauge invariants: H's singular values, the R and colour marginals' spectra, Phi's singular values, the
    alignment Tr(R-marginal(HH^dag) Phi^dag Phi), |x|."""
    Hm = R.H_of(x[:72])
    Gm = Hm @ Hm.conj().T
    GR = sum(Gm[2*k_:2*k_+2, 2*k_:2*k_+2] for k_ in range(4))
    GC = np.array([[np.trace(Gm[2*a_:2*a_+2, 2*b_:2*b_+2]) for b_ in range(4)] for a_ in range(4)])
    Phi = R.Phi_of(x[72:])
    return dict(H_sv=np.linalg.svd(Hm, compute_uv=False)[:3], R_marg=np.linalg.eigvalsh(GR),
                C_marg=np.sort(np.real(np.linalg.eigvalsh(GC)))[::-1], Phi_sv=np.linalg.svd(Phi, compute_uv=False),
                align=float(np.real(np.trace(GR @ (Phi.conj().T @ Phi)))), norm=float(np.linalg.norm(x)))


def newton(x, steps=8):
    for _ in range(steps):
        V, G = R.tree_point(x, c, mH2, mphi2)
        Hs = R.hessian(x, c, mH2, mphi2)
        e, U = np.linalg.eigh(Hs)
        keep = np.abs(e) > 1e-9*np.max(np.abs(e))
        dx = -U[:, keep] @ ((U[:, keep].T @ G)/e[keep])
        x = x + dx
    return x


for lab, x in (('r8 best (L-BFGS-B)', xb), ('r8 best after Newton polish', newton(xb.copy())),
               ('constructed D5 + vev', x_sm)):
    V, G = R.tree_point(x, c, mH2, mphi2)
    A = np.array([R.THETA[X] @ x for X in range(21)]).T
    s = np.linalg.svd(A, compute_uv=False)
    iv = invariants(x)
    ub9 = int(21 - np.sum(s > 1e-6*s[0]))
    ub = R.unbroken(x)
    print(f'C. {lab}: V {V:.12e} (V_sm {V_sm:.12e}, diff {V - V_sm:+.1e}); |grad| {np.max(np.abs(G)):.1e}; '
          f'unbroken dim at tol 1e-9: {ub["dim"]}, at tol 1e-6: {ub9}; the 12 smallest singular values / largest: '
          f'{np.round(np.sort(s)[:12]/s[0], 10).tolist()}', flush=True)
    print(f'   invariants: H sv {np.round(iv["H_sv"], 9).tolist()}, R marginal {np.round(iv["R_marg"], 9).tolist()}, '
          f'colour marginal {np.round(iv["C_marg"], 9).tolist()}, Phi sv {np.round(iv["Phi_sv"], 9).tolist()}, '
          f'alignment {iv["align"]:.9e}, |x| {iv["norm"]:.9f}', flush=True)
nreach = sum(1 for t in res if abs(t[0] - Vb) <= 1e-9*scale)
print(f'C. {len(res)} starts (r8 set + the constructed point), {nreach} within 1e-9 of the best', flush=True)
print(f"ALL A-CHECKS {'PASS' if ok_all else 'NOT ALL PASS'}")
