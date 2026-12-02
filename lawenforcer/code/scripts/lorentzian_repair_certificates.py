"""lorentzian_repair_certificates.py -- exact identities cited by the 26 September 2026 revision of Reading A
(the Lorentzian repair) that are not already printed by the frozen protocols lsa_job1_mass_shell.py (Job 1) and
rar_repair.py (the repair).  Not a protocol: every item is an algebraic identity with a stated tolerance.

C1  The join trace (prop:signs (ii)): Re Tr(eta A^dag eta B) on the ten fibre vectors Gamma_a and the ten twisted vectors
    i Gamma_a gamma_F, for eta = chi_- (+32 G), chi_+ (-32 G) and eta = 1, the fibre factor of the repaired
    composition (+32 Q_E, with Q_E = G(R_n ., .) and R_n read off from chi_- Gamma_a chi_- = +-Gamma_a).
C2  Reading A's menu: its Hermitian part equals its colour-odd (chi_+-anticommuting) part as subspaces (rank of the
    union), dimension 144; its anti-Hermitian part equals its colour-even part, dimension 128.
C3  The repaired menu: chi_+ W66, i W_E and Menu(J_-, gamma_F) span one 272-dimensional space (ranks of unions).
C4  The Weyl-space identity: (chi_M (x) X) P+ = -(1 (x) gamma_F X) P+ for odd X; hence on H+ the repaired product
    D(p) = pslash (x) 1 + chi_M (x) chi_+ D_L equals pslash (x) 1 - s (1 (x) D_E), and the literal one equals
    pslash (x) 1 - s (1 (x) chi_+ D_E), at random momenta.
C5  The neutrino shells in closed form: the literal composition's nu-sector E^2 = -((M +- sqrt(M^2 - 4 m_D^2))/2)^2
    (Job 1) and the repaired E^2 = ((sqrt(M^2 + 4 m_D^2) +- M)/2)^2 (repair Q2), with M = f and m_D read off from
    D_L, against the values recorded in results/lsa_job1.json and results/rar_repair.json.

Usage (Codex 3.12 runtime, PYTHONIOENCODING=utf-8):
    python lorentzian_repair_certificates.py > ../results/lorentzian_repair_certificates_run1_output.txt
"""
import sys, pathlib, ast, json, time, hashlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / '_deps'))
sys.path.insert(0, str(HERE))
import numpy as np

T0 = time.time()
say = lambda *a: print(*a, flush=True)
for f in ('jl_common.py', 'dt_fin.py', 'fst_check.py', 'fst_check2.py', 'fst_check3.py', pathlib.Path(__file__).name):
    say('sha256 %s = %s' % (f, hashlib.sha256((HERE / f).read_bytes()).hexdigest()))
say('python', sys.version.split()[0], 'numpy', np.__version__)
ok_all = True


def verdict(name, ok, detail):
    global ok_all
    ok_all &= bool(ok)
    say('%s %s: %s' % ('PASS' if ok else 'FAIL', name, detail))


def mx(A):
    return float(np.max(np.abs(A)))


import dt_fin as FN
N = FN.N
I32 = np.eye(N)
Cp, gF, chim, chip = FN.Cm, FN.chi, FN.beta, FN.F['F2'].chi_p
Gam = FN.F['Gam']
CL = FN.F['CL']
Cm_ = gF @ Cp
say('finite objects loaded, %.0f s' % (time.time() - T0))
s = int(round(float(np.real(np.trace(gF @ chip @ chim))) / N))

# ---------------------------------------------------------------- C1
G = np.array([[np.real(np.trace(Gam[a] @ Gam[b])) / N for b in range(10)] for a in range(10)])
sgn = np.array([1.0 if np.allclose(chim @ Gam[a] @ chim, Gam[a]) else -1.0 for a in range(10)])
assert all(np.allclose(chim @ Gam[a] @ chim, sgn[a] * Gam[a]) for a in range(10))
QE = np.diag(sgn) @ G                                   # Q_E(a, b) = G(R_n a, b)


def krein(A, B, eta):
    return float(np.real(np.trace(eta @ A.conj().T @ eta @ B)))


Tw = [1j * Gam[a] @ gF for a in range(10)]
res = {}
for lab, eta, target in (('chi_-', chim, 32 * G), ('chi_+', chip, -32 * G), ('1 (repaired)', I32, 32 * QE)):
    Kv = np.array([[krein(Gam[a], Gam[b], eta) for b in range(10)] for a in range(10)])
    Kt = np.array([[krein(Tw[a], Tw[b], eta) for b in range(10)] for a in range(10)])
    res[lab] = (mx(Kv - target), mx(Kt - target))
QE_pd = bool(np.all(np.linalg.eigvalsh(QE) > 0))
G_inertia = (int(np.sum(np.linalg.eigvalsh(G) > 0)), int(np.sum(np.linalg.eigvalsh(G) < 0)))
verdict('C1 join traces', all(max(v) < 1e-10 for v in res.values()) and QE_pd,
        'G inertia %s, Q_E positive definite %s; residuals (vectors, twisted): chi_- vs +32G %s, chi_+ vs -32G %s, '
        '1 vs +32Q_E %s' % (G_inertia, QE_pd, res['chi_-'], res['chi_+'], res['1 (repaired)']))

# ---------------------------------------------------------------- C2
W66 = FN.F['W66']
WE = FN.F['WE']


def rrank(mats, tol=1e-8):
    A = np.array([CL.vec(m) for m in mats])
    sv = np.linalg.svd(A, compute_uv=False)
    return int(np.sum(sv > tol * max(1.0, sv[0])))


herm = [(w + w.conj().T) / 2 for w in W66]
anti = [(w - w.conj().T) / 2 for w in W66]
codd = [(w - chip @ w @ chip) / 2 for w in W66]
ceven = [(w + chip @ w @ chip) / 2 for w in W66]
rh, rco, ru1 = rrank(herm), rrank(codd), rrank(herm + codd)
ra, rce, ru2 = rrank(anti), rrank(ceven), rrank(anti + ceven)
verdict('C2 reading A: Hermitian part = colour-odd part, anti-Hermitian part = colour-even part',
        (rh, rco, ru1, ra, rce, ru2) == (144, 144, 144, 128, 128, 128),
        'ranks Hermitian %d, colour-odd %d, union %d ; anti-Hermitian %d, colour-even %d, union %d' % (rh, rco, ru1, ra, rce, ru2))

# ---------------------------------------------------------------- C3
Wr = CL.menu_general(Cm_, gF)
r_menu, r_chip, r_iWE = rrank(Wr), rrank([chip @ w for w in W66]), rrank([1j * w for w in WE])
r_u = rrank(Wr + [chip @ w for w in W66] + [1j * w for w in WE])
verdict('C3 Menu(J-, gamma_F) = chi_+ W66 = i W_E', (r_menu, r_chip, r_iWE, r_u) == (272, 272, 272, 272),
        'ranks %d, %d, %d ; union %d' % (r_menu, r_chip, r_iWE, r_u))

# ---------------------------------------------------------------- C4
ctx = dict(np=np)
src = (HERE / 'fst_check.py').read_text(encoding='utf-8-sig')
node = next(n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == 'hermitian_gammas')


def kr(*xs):
    out = np.array([[1]], complex)
    for x in xs:
        out = np.kron(out, x)
    return out


ctx.update(kr=kr, s1=np.array([[0, 1], [1, 0]], complex), s2=np.array([[0, -1j], [1j, 0]]),
           s3=np.diag([1, -1]).astype(complex), I2=np.eye(2, dtype=complex))
exec(compile(ast.Module(body=[node], type_ignores=[]), 'legacy_hermitian_gammas', 'exec'), ctx)
hg = [np.asarray(h, complex) for h in ctx['hermitian_gammas'](4)]
g = [hg[0]] + [1j * h for h in hg[1:]]
chM = -1j * g[0] @ g[1] @ g[2] @ g[3]
ct = np.kron(chM, gF)
Pp = (np.eye(4 * N) + ct) / 2
rng = np.random.default_rng(20260926)
X = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
X = (X - gF @ X @ gF) / 2                                # odd part
id_res = mx(np.kron(chM, X) @ Pp + np.kron(np.eye(4), gF @ X) @ Pp)
col = np.diag([1.0, 1.0, 1.0, 1.0])
DL = 1.0 * FN.dirac(col, 0, 0) + 0.37 * FN.dirac(col, 1, 1) + 0.7 * FN.D_MAJ
DE = chim @ DL
wr = 0.0
wl = 0.0
for _ in range(5):
    p = rng.normal(size=4)
    ps = g[0] * p[0] - g[1] * p[1] - g[2] * p[2] - g[3] * p[3]
    wr = max(wr, mx((np.kron(ps, I32) + np.kron(chM, chip @ DL)) @ Pp - (np.kron(ps, I32) - s * np.kron(np.eye(4), DE)) @ Pp))
    wl = max(wl, mx((np.kron(ps, I32) + np.kron(chM, DL)) @ Pp - (np.kron(ps, I32) - s * np.kron(np.eye(4), chip @ DE)) @ Pp))
herm_DE = mx(DE - DE.conj().T)
cDE = chip @ DE
maj_part = (cDE - chip @ cDE @ chip) / 2
dir_part = (cDE + chip @ cDE @ chip) / 2
verdict('C4 Weyl-space form of the two products', max(id_res, wr, wl) < 1e-12,
        's = %+d ; identity %.1e ; repaired = pslash - s D_E on H+ %.1e ; literal = pslash - s chi_+ D_E on H+ %.1e ; '
        'D_E Hermitian %.1e ; in chi_+ D_E the colour-even (Dirac) part is Hermitian (%.1e) and the colour-odd (Majorana) '
        'part anti-Hermitian (%.1e)' % (s, id_res, wr, wl, herm_DE, mx(dir_part - dir_part.conj().T),
                                         mx(maj_part + maj_part.conj().T)))

# ---------------------------------------------------------------- C5
mD = abs(complex(np.vdot(FN.psiL(3, 0), DL @ FN.psiR(3, 0))))
say('neutrino Dirac entry m_D = |<nu_L|D_L|nu_R>| = %.6f (y_u = 1)' % mD)
R = HERE.parent / 'results'
j1 = json.load(open(R / 'lsa_job1.json', encoding='utf-8'))
jr = json.load(open(R / 'rar_repair.json', encoding='utf-8'))
pts = [('central f=0.7', 0.7), ('f=0.05', 0.05), ('f=0.5', 0.5), ('f=2', 2.0), ('f=20', 20.0)]
worst_l, worst_r = 0.0, 0.0
for lab, M in pts:
    root = np.sqrt(complex(M * M - 4 * mD * mD))
    lit = sorted([-((M + root) / 2) ** 2, -((M - root) / 2) ** 2], key=lambda z: (round(z.real, 9), round(z.imag, 9)))
    rep = sorted([((np.sqrt(M * M + 4 * mD * mD) + M) / 2) ** 2, ((np.sqrt(M * M + 4 * mD * mD) - M) / 2) ** 2])
    rec_l = [complex(z[0], z[1]) for z in j1['points'][lab]['nu_E2']]
    rec_r = [complex(z[0], z[1]) for z in jr['Q2']['C']['rows'][lab]['nu_E2']]
    dl = max(min(abs(x - y) for y in rec_l) for x in lit)
    dr = max(min(abs(x - y) for y in rec_r) for x in rep)
    worst_l, worst_r = max(worst_l, dl / max(1.0, abs(lit[0]))), max(worst_r, dr / max(1.0, rep[-1]))
    say('   %-14s literal %s vs recorded %s ; repaired %s vs recorded %s'
        % (lab, [complex(round(z.real, 6), round(z.imag, 6)) for z in lit], rec_l, [round(float(z), 6) for z in rep], rec_r))
verdict('C5 closed-form neutrino shells', worst_l < 1e-5 and worst_r < 1e-5,
        'm_D = %.6f ; worst relative deviation literal %.1e, repaired %.1e (records rounded to 1e-6)' % (mD, worst_l, worst_r))

say('\nALL %s ; %.0f s' % ('PASS' if ok_all else 'FAIL', time.time() - T0))
