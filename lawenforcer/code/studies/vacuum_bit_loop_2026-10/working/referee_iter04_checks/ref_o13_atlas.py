"""Referee (iteration 4), O13: independent recomputation of the exchange-sign atlas and its magnitude.

Run: python ref_o13_atlas.py > ref_o13_atlas_output.txt
Uses ref_o13_common.py (own construction; see its docstring). Prints PASS/FAIL lines for the structural checks and
tables for the signs and magnitudes. Everything is at D5 = e_nu e_nu^T (|H| = 1).
"""
import math
import time
import numpy as np
import ref_o13_common as C

T0 = time.time()
rng = np.random.default_rng(171017)
checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


# ------------------------------------------------------------------ 0. basics
G = np.einsum('jab,kab->jk', C.BAS.conj(), C.BAS)
check("B0 the rotated arena basis is orthonormal and symmetric", np.allclose(G, np.eye(36)) and
      all(np.allclose(B, B.T) for B in C.BAS))
check("B1 P6 is a projector of rank 6 (the (6,1,1)), P10 of rank 30", np.allclose(C.P6 @ C.P6, C.P6) and
      C.Q6.shape[1] == 6 and C.Q10.shape[1] == 30)
check("B2 D5 has no sextet part", np.linalg.norm(C.P6 @ C.H0) < 1e-12)

# ------------------------------------------------------------------ 1. pp channels (Schur-Weyl)
t1 = time.time()
PP = C.pp_projectors()
swap = np.zeros((1296, 1296))
for j in range(36):
    for k in range(36):
        swap[j * 36 + k, k * 36 + j] = 1
Psym = (np.eye(1296) + swap) / 2
print(f"\npp channels by Schur-Weyl projectors ({time.time() - t1:.0f} s): (SU(4) irrep, SU(2)_R dim): dim in Sym^2(arena), "
      "multiplicity")
tot = 0
pp_list = []
for (lam, mu), Pi in PP.items():
    d = int(round(np.real(np.trace(Pi @ Psym))))
    if d == 0:
        continue
    nm4, n2 = C.SU4_OF[lam], C.SU2_OF[mu]
    mult = d // (C.DIM4[nm4] * n2)
    tot += d
    pp_list.append((nm4, n2, mult))
    print(f"   ({nm4},1,{n2}): dim {d}, multiplicity {mult}")
check("P1 the pp decomposition is (1,1,1) + (15,1,3) + (20',1,1)x2 + (20',1,5) + (45,1,3)x2 + (35,1,1) + (35,1,5) "
      "(total 666)", tot == 666 and sorted(pp_list) == sorted([('1', 1, 1), ('15', 3, 1), ("20'", 1, 2), ("20'", 5, 1),
                                                                    ('45', 3, 2), ('35', 1, 1), ('35', 5, 1)]),
      str(sorted(pp_list)))
V = C.random_ps(rng)
Rg = np.array([C.to_vec(C.act(V, C.BAS[k])) for k in range(36)]).T      # rho(g) on the arena
Rpp = np.kron(Rg, Rg)
check("P2 every pp projector commutes with the finite PS action rho(g) (x) rho(g)",
      max(np.linalg.norm(Pi @ Rpp - Rpp @ Pi) for Pi in PP.values()) < 1e-9)
Pi35 = PP[((4,), (4,))]
# F35 = |H|^4 exactly on pure points and < 1 elsewhere
pure_ok, mixed_max = True, 0.0
for _ in range(20):
    c = rng.normal(size=4) + 1j * rng.normal(size=4)
    r = rng.normal(size=2) + 1j * rng.normal(size=2)
    v = np.kron(c, r)
    h = C.to_vec(np.outer(v, v))
    h /= np.linalg.norm(h)
    pure_ok &= abs(C.F_pp(Pi35, h) - 1) < 1e-10
    x = rng.normal(size=36) + 1j * rng.normal(size=36)
    x /= np.linalg.norm(x)
    mixed_max = max(mixed_max, C.F_pp(Pi35, x))
# entangled rank-one points (x x^T with x not a product) and the composite cone away from delta = 0
ent = []
for _ in range(20):
    x = rng.normal(size=8) + 1j * rng.normal(size=8)
    h = C.to_vec(np.outer(x, x))
    ent.append(C.F_pp(Pi35, h / np.linalg.norm(h)))
check("P3 F_(35,5) = |H|^4 at 20 random pure points (c (x) r)(c (x) r)^T; < |H|^4 at random and entangled rank-one points",
      pure_ok and mixed_max < 1 and max(ent) < 1 - 1e-6, f"random max {mixed_max:.3f}, entangled max {max(ent):.3f}")

# ------------------------------------------------------------------ 2. ph channels (blocks of End(arena))
t1 = time.time()
C4ph, C2ph = C.casimir_ph()
PH = C.ph_blocks(C4ph, C2ph)
print(f"\nph irreducibles by block ({time.time() - t1:.0f} s): block (10->10, 10<-6, 6<-10, 6->6), (SU(4), SU(2)_R dim), dim")
tot = 0
names = {}
for (blk, nm, n2), sub in sorted(PH.items()):
    tot += sub.shape[1]
    names.setdefault((nm, n2), []).append(blk)
    print(f"   block {blk:5s} ({nm},1,{n2}) dim {sub.shape[1]}")
print("   by channel:", {f"({k[0]},1,{k[1]})": len(v) for k, v in sorted(names.items())})
expect = {('1', 1): 2, ('1', 3): 1, ('1', 5): 1, ('15', 1): 2, ('15', 3): 3, ('15', 5): 1, ("20'", 1): 1, ('45', 3): 2,
          ('84', 1): 1, ('84', 3): 1, ('84', 5): 1}
check("H1 the ph decomposition: (1,1,1)x2, (1,1,3), (1,1,5), (15,1,1)x2, (15,1,3)x3, (15,1,5), (20',1,1), (45,1,3) + "
      "(45bar,1,3), (84,1,1), (84,1,3), (84,1,5) (total 1296)",
      tot == 1296 and {k: len(v) for k, v in names.items()} == expect)
Rph = np.kron(Rg, Rg.conj())
maxc = 0
for sub in PH.values():
    Pi = sub @ sub.conj().T
    maxc = max(maxc, np.linalg.norm(Pi @ Rph - Rph @ Pi))
check("H2 every ph block projector commutes with the finite action rho(g) (x) conj(rho(g)) (the conjugate rep)", maxc < 1e-9,
      f"{maxc:.1e}")
# the dual action used by the draft: -rho(Z)^T for complex Z: check on a raising operator that it is the derivative of
# the conjugate action, i.e. that the draft's lifted() matches d/ds [rho(g_s) (x) conj(rho(g_s))] for g_s = exp(s X)
Zr = np.zeros((4, 4), complex)
Zr[0, 1] = 1
Zh = Zr + Zr.conj().T                    # Hermitian X = E01 + E10
Xg = np.kron(Zh, np.eye(2))
s = 1e-6
Vs = np.kron(np.eye(4), np.eye(2)) + 1j * s * Xg
Rs = np.array([C.to_vec(Vs @ C.BAS[k] @ Vs.T) for k in range(36)]).T
num = (np.kron(Rs, Rs.conj()) - np.eye(1296)) / (1j * s)
R = C.rho8(Xg)
lift_draft = np.kron(R, np.eye(36)) - np.kron(np.eye(36), R.T)
check("H3 the draft's dual action -rho(Z)^T is the generator of the conjugate action (checked on a Hermitian X)",
      np.linalg.norm(num - lift_draft) < 1e-4, f"{np.linalg.norm(num - lift_draft):.1e}")

# ------------------------------------------------------------------ 3. the normal space at D5 and the draft's directions
Nb, rank = C.normal_space()
check("N1 the PS orbit through D5 has dimension 9; the normal space (transverse, at fixed norm) has dimension 62",
      rank == 10 and Nb.shape[1] == 62, f"tangent+radial rank {rank}")
TB = C.tangent_radial_basis()          # (run 1 used a QR of the raw generator images, whose leading columns are zero for
                                       # generators fixing D5: a referee-script bug, corrected in run 2)


def dirs_draft():
    out = {'cone colour': [], 'lin kappa': [], 'lin eta': [], 'charge': []}
    X0 = np.zeros((4, 2), complex)
    X0[C.LEP, C.UP] = 1
    for c in range(3):
        for ph in (1.0, 1j):
            Y = np.zeros((4, 2), complex)
            Y[c, C.DN] = ph
            eps = 1e-6
            z = (C.composite(X0 + eps * Y) - C.composite(X0 - eps * Y)) / (2 * eps)
            out['cone colour'].append(C.to_vec(z))
    T5, S5 = np.outer(C.e4(C.LEP), C.e4(C.LEP)), np.outer(C.e2(C.UP), C.e2(C.UP))
    for c in range(3):
        for ph in (1.0, 1j):
            out['lin kappa'].append(C.to_vec(ph * np.kron(np.outer(C.e4(c), C.e4(c)), S5)))
    for c in range(3):
        for d in range(c + 1, 3):
            for ph in (1.0, 1j):
                out['lin kappa'].append(C.to_vec(ph * np.kron(np.outer(C.e4(c), C.e4(d)) + np.outer(C.e4(d), C.e4(c)), S5)))
    EPS2 = np.array([[0, 1], [-1, 0]], complex)
    for (c, d) in [(C.LEP, 0), (C.LEP, 1), (C.LEP, 2), (0, 1), (0, 2), (1, 2)]:
        for ph in (1.0, 1j):
            A = np.outer(C.e4(c), C.e4(d)) - np.outer(C.e4(d), C.e4(c))
            out['lin eta'].append(C.to_vec(ph * np.kron(A, EPS2)))
    for ph in (1.0, 1j):
        out['charge'].append(C.to_vec(ph * np.kron(T5, np.outer(C.e2(C.DN), C.e2(C.DN)))))
    return out


DIRS = dirs_draft()
worst = 0
for nm, zs in DIRS.items():
    for z in zs:
        x = C.real(z)
        worst = max(worst, np.linalg.norm(TB.T @ x) / np.linalg.norm(x))
check("N2 every direction the draft uses is transverse to the PS orbit and to the radial direction (draft check A6 is "
      "asserted, not computed)", worst < 1e-9, f"largest tangent+radial component {worst:.1e}")
COORD = {nm: np.array([Nb.T @ C.real(z) for z in zs]).T for nm, zs in DIRS.items()}     # 62 x ndir
SPAN = {}
for nm, M in COORD.items():
    u, s, _ = np.linalg.svd(M, full_matrices=False)
    SPAN[nm] = u[:, s > 1e-9]
print("   real dimensions of the test spans:", {k: v.shape[1] for k, v in SPAN.items()})
# the sextet pure-S directions inside 'lin eta' with no e_nu leg (quark-quark) vs lepton-quark
QQ = [i for i in range(12) if i >= 6]


# ------------------------------------------------------------------ 4. channel Hessians at D5
def classify_vals(vals, scale):
    tol = 1e-7 * max(1.0, scale)
    if max(vals) < -tol:
        return 'aligns'
    if max(abs(v) for v in vals) <= tol:
        return 'blind'
    if min(vals) > tol:
        return 'anti'
    return 'mixed'


def analyse(name, Hn, F0, verbose=True):
    """Hn: Hessian of F/|H|^4 at D5 on the 62-dim normal space."""
    res = {}
    ev_all = np.linalg.eigvalsh(Hn)
    scale = max(1.0, np.max(np.abs(Hn)))
    for nm in DIRS:
        dvals = [COORD[nm][:, i] @ Hn @ COORD[nm][:, i] for i in range(COORD[nm].shape[1])]
        sv = np.linalg.eigvalsh(SPAN[nm].T @ Hn @ SPAN[nm])
        res[nm] = (classify_vals(dvals, scale), max(dvals), classify_vals(list(sv), scale), max(sv))
    nneg = int(np.sum(ev_all < -1e-9 * scale))
    nzero = int(np.sum(np.abs(ev_all) <= 1e-9 * scale))
    if verbose:
        print(f"   {name:28s} F0 {F0:6.4f} | full normal space (neg/zero/pos) {nneg}/{nzero}/{62 - nneg - nzero} | " +
              " | ".join(f"{nm}: {res[nm][0]} (span {res[nm][2]})" for nm in DIRS), flush=True)
    return res, ev_all


print("\nsign table at D5 (per-direction as the draft; 'span' = negative definite on the real span of the draft's "
      "directions; full normal space = all 62 transverse directions)")
RES = {}
HESS = {}
for (lam, mu), Pi in PP.items():
    d = int(round(np.real(np.trace(Pi @ Psym))))
    if d == 0:
        continue
    nm = f"pp ({C.SU4_OF[lam]},1,{C.SU2_OF[mu]})" + (" [isotypic]" if d // (C.DIM4[C.SU4_OF[lam]] * C.SU2_OF[mu]) > 1 else "")
    F2 = C.quad_form_pp(Pi, Nb)
    F0 = C.F_pp(Pi, C.H0)
    Hn = C.hess_normalised(F2, F0)
    HESS[nm] = (Hn, F0)
    RES[nm] = analyse(nm, Hn, F0)
# criticality (first-order term) for the (35,5)
v0 = np.kron(C.H0, C.H0)
g1 = max(abs(2 * np.real(np.vdot(v0, Pi35 @ (np.kron(C.H0, C.cplx(Nb[:, i])) + np.kron(C.cplx(Nb[:, i]), C.H0)))))
         for i in range(62))
check("N3 D5 is a critical point of F_(35,5) on the normal space (first-order terms vanish)", g1 < 1e-10, f"{g1:.1e}")

for (blk, nm4, n2), sub in sorted(PH.items()):
    key = (nm4, n2)
    if len(names[key]) > 1 and nm4 != '45':          # the two 45-type blocks are 45 and 45bar, not copies
        continue
    Pi = sub @ sub.conj().T
    nm = f"ph ({nm4},1,{n2})" + (" [45 or 45bar]" if nm4 == '45' else "")
    if nm4 == '45':
        nm += f" {blk}"
    F2 = C.quad_form_ph(Pi, Nb)
    F0 = C.F_ph(Pi, C.H0)
    Hn = C.hess_normalised(F2, F0)
    HESS[nm] = (Hn, F0)
    RES[nm] = analyse(nm, Hn, F0)

# ------------------------------------------------------------------ 5. repeated ph channels: natural contractions
print("\nrepeated ph channels, parametrised by kappa(M) = sum M_jk B_j B_k^dagger into End(C^8):")
FAM = {}
for key, blks in sorted(names.items()):
    if len(blks) < 2 or key[0] == '45':
        continue
    nm4, n2 = key
    Pend = C.end8_projector(nm4, n2)
    Phis = []
    for blk in blks:
        X, Y = ('10', '10') if blk == '1010' else ('10', '6') if blk == '106' else ('6', '10') if blk == '610' else ('6', '6')
        Phi = Pend @ C.kappa_matrix(X, Y)
        # consistency with the Casimir block projector
        PiC = PH[(blk, nm4, n2)] @ PH[(blk, nm4, n2)].conj().T
        cc = np.real(np.trace(Phi @ Phi.conj().T)) / np.real(np.trace(Pend))
        Pk = Phi.conj().T @ Phi / cc
        check(f"K1 ({nm4},1,{n2}) block {blk}: kappa gives a non-zero intertwiner whose normalised square is the Casimir "
              "block projector", cc > 1e-9 and np.linalg.norm(Pk - PiC) < 1e-8, f"c = {cc:.4f}")
        Phis.append(Phi)
    FAM[key] = (Phis, Pend, blks)


def fam_hess(key, mu):
    Phis, Pend, _ = FAM[key]
    Phi = sum(m * P for m, P in zip(mu, Phis))
    cc = np.real(np.trace(Phi @ Phi.conj().T)) / np.real(np.trace(Pend))
    Pi = Phi.conj().T @ Phi / cc
    F2 = C.quad_form_ph(Pi, Nb)
    F0 = C.F_ph(Pi, C.H0)
    return C.hess_normalised(F2, F0), F0, Pi


# currents: the (15,1,1) and (1,1,3) parts of H H^dagger itself (mu = (1, 1) and (1))
cur15 = fam_hess(('15', 1), [1.0, 1.0])
HESS['ph (15,1,1) current K_c (TJ/MM)'] = cur15[:2]
RES['ph (15,1,1) current K_c (TJ/MM)'] = analyse('ph (15,1,1) current K_c', cur15[0], cur15[1])
for blk, mu in (('1010 only', [1.0, 0.0]), ('66 only', [0.0, 1.0]), ('1010 - 66', [1.0, -1.0])):
    hh = fam_hess(('15', 1), mu)
    RES[f'ph (15,1,1) {blk}'] = analyse(f'ph (15,1,1) {blk}', hh[0], hh[1])
for blk, mu in (('1010 only', [1.0, 0.0]), ('66 only', [0.0, 1.0]), ('1010 - 66', [1.0, -1.0]), ('|H|^2 itself', [1.0, 1.0])):
    hh = fam_hess(('1', 1), mu)
    RES[f'ph (1,1,1) {blk}'] = analyse(f'ph (1,1,1) {blk}', hh[0], hh[1])


# scan the (15,1,1) and (15,1,3) families: best "all tests" alignment, per direction (the draft's criterion) and on spans
def score(Hn, mode):
    vals = []
    for nm in DIRS:
        if mode == 'dir':
            vals.append(-max(COORD[nm][:, i] @ Hn @ COORD[nm][:, i] for i in range(COORD[nm].shape[1])))
        else:
            vals.append(-np.max(np.linalg.eigvalsh(SPAN[nm].T @ Hn @ SPAN[nm])))
    return vals


def scan_family(key, n, which):
    best = {'dir': (-np.inf, None, None), 'span': (-np.inf, None, None), 'colour3': (-np.inf, None, None),
            'full': (-np.inf, None, None)}
    for it in range(n):
        m = len(FAM[key][0])
        mu = rng.normal(size=m) + 1j * rng.normal(size=m)
        mu /= np.linalg.norm(mu)
        Hn, F0, _ = fam_hess(key, mu)
        sd = score(Hn, 'dir')
        ss = score(Hn, 'span')
        for md, val in (('dir', min(sd)), ('span', min(ss)), ('colour3', min(sd[:3])),
                        ('full', -np.max(np.linalg.eigvalsh(Hn)))):
            if val > best[md][0]:
                best[md] = (val, mu, sd if md != 'span' else ss)
    print(f"   {which}: {n} random couplings; best min over the four tests, per direction {best['dir'][0]:+.3f} "
          f"(per-test {np.round(best['dir'][2], 3)}); on spans {best['span'][0]:+.3f}; colour tests only (cone, kappa, "
          f"eta; per direction) {best['colour3'][0]:+.3f} (per-test {np.round(best['colour3'][2], 3)}); "
          f"all 62 directions {best['full'][0]:+.3f}", flush=True)
    return best


print("\nfamily scans (positive = aligns; the draft's normalisation of the channel norm):")
best15_1 = scan_family(('15', 1), 400, 'ph (15,1,1) x2')
best15_3 = scan_family(('15', 3), 400, 'ph (15,1,3) x3')
best1_1 = scan_family(('1', 1), 200, 'ph (1,1,1) x2')

# ------------------------------------------------------------------ 6. magnitude: the spectral single trace against each channel
print("\nmagnitude at D5 against the spectral single trace 2 c4 q (EFT, tree level):")
Aq = -2.0 * (C.quad_form_q(Nb) - 2.0 * 1.0 * np.eye(62))          # -Hess(q/|H|^4); q(D5) = 1
evq = np.linalg.eigvalsh(Aq)
print(f"   -Hess(q/|H|^4) on the normal space: eigenvalues {sorted(set(np.round(evq, 6)))} "
      f"(zero: {int(np.sum(np.abs(evq) < 1e-9))} = the accidental flat directions, RA prop:spectral-saddle)")
check("Q1 the spectral single trace at D5: 56 directions with q decreasing (a = 4 per unit) and 6 flat (rank-one "
      "entangled), as RA prop:spectral-saddle (1, 15, 56)", int(np.sum(np.abs(evq) < 1e-9)) == 6 and
      np.allclose(sorted(evq)[6:], 4.0))


def rho_eff(Hn, F0, sub=None):
    """F0 * max a/b over a subspace: the EFT window at gamma = 0 needs rho_eff < 1 (and kappa F0 < 2 c4 + gamma)."""
    B = -Hn
    A = Aq
    if sub is not None:
        B = sub.T @ B @ sub
        A = sub.T @ A @ sub
    wb, Ub = np.linalg.eigh(B)
    tol = 1e-10 * max(1, abs(wb).max())
    if wb.min() < -tol:
        return math.inf                      # the channel itself raises F somewhere: -kappa F is tachyonic there
    if wb.min() <= tol:
        # directions where F is flat at second order: rho infinite if q decreases there
        nb = Ub[:, wb <= tol]
        if np.max(np.abs(nb.T @ A @ nb)) > 1e-9:
            return math.inf
        keep = Ub[:, wb > tol]
        B = keep.T @ B @ keep
        A = keep.T @ A @ keep
        wb, Ub = np.linalg.eigh(B)
    Bm = Ub @ np.diag(wb ** -0.5) @ Ub.T
    lam = np.linalg.eigvalsh(Bm @ A @ Bm)
    return F0 * lam.max()


rows = []
for nm, (Hn, F0) in HESS.items():
    vals = [rho_eff(Hn, F0, SPAN[t]) for t in DIRS] + [rho_eff(Hn, F0)]
    rows.append((nm, F0, vals))
print("   channel                          F0     rho_eff on: cone colour  lin kappa  lin eta  charge  | all 62")
for nm, F0, vals in rows:
    print(f"   {nm:32s} {F0:6.4f}  " + "  ".join(f"{v:9.4f}" if v < 1e6 else "      inf" for v in vals))
r35 = [r for r in rows if r[0].startswith('pp (35,1,5)')][0]
check("Q2 pp (35,1,5): rho = 1.5 on the full normal space (generalised eigenvalue), 4/3 on the cone colour span, 1.5 on "
      "kappa and charge, exactly 1 on the sextet span: EFT window needs gamma > c4 (draft's run reproduced)",
      abs(r35[2][4] - 1.5) < 1e-8 and abs(r35[2][0] - 4 / 3) < 1e-8 and abs(r35[2][1] - 1.5) < 1e-8 and
      abs(r35[2][2] - 1.0) < 1e-8 and abs(r35[2][3] - 1.5) < 1e-8, str(np.round(r35[2], 6)))
r113 = [r for r in rows if r[0].startswith('ph (1,1,3)')][0]
rcur = [r for r in rows if r[0].startswith('ph (15,1,1) current')][0]
check("Q3 the record's cone (TJ D2) reproduced on the cone colour span: (1,1,3) rho_eff = 1 exactly (TJ: c_T >= 2b and "
      "c_T < 2(b + gamma), marginal at gamma = 0); (15,1,1) current rho_eff = 3/2 (TJ: c_A >= 2b, c_A < (4/3)(b + gamma))",
      abs(r113[2][0] - 1.0) < 1e-8 and abs(rcur[2][0] - 1.5) < 1e-8, f"{r113[2][0]:.6f}, {rcur[2][0]:.6f}")

# best (15,1,3) coupling: its magnitude
Hb, F0b, _ = fam_hess(('15', 3), best15_3['dir'][1])
print(f"   ph (15,1,3), the best per-direction coupling found: F0 {F0b:.4f}; rho_eff on spans " +
      ", ".join(f"{t} {rho_eff(Hb, F0b, SPAN[t]):.3f}" for t in DIRS) + f"; all 62: {rho_eff(Hb, F0b):.3f}")
mn = math.inf
for it in range(300):
    mu = rng.normal(size=3) + 1j * rng.normal(size=3)
    Hn, F0, _ = fam_hess(('15', 3), mu)
    if np.max(np.linalg.eigvalsh(Hn)) < 0:
        mn = min(mn, rho_eff(Hn, F0))
print(f"   ph (15,1,3) family, 300 random couplings: smallest rho_eff over couplings negative definite on all 62 directions "
      f"= {mn:.3f}")

# ------------------------------------------------------------------ 7. exact statement for the quark-sextet directions
print("\nthe pure sextet directions: P_(35,5)((D5 + t z) (x) (D5 + t z)) = D5 (x) D5 for every t, so any function of the "
      "(35,5) channel sees them only as a rescaling of the D5 ray")
dev = 0
for z in DIRS['lin eta']:
    for t in (0.3, 1.0, 2.5):
        h = C.H0 + t * z
        v = np.kron(h, h)
        dev = max(dev, np.linalg.norm(Pi35 @ v - np.kron(C.H0, C.H0)))
check("E1 P_(35,5)((D5 + t z)(x)(D5 + t z)) = D5 (x) D5 exactly for all 12 sextet directions z and t = 0.3, 1, 2.5",
      dev < 1e-10, f"{dev:.1e}")


# the full tree-level theory: a heavy Phi in (35,1,5) integrated out exactly, W(H) = g(F), g(F) = min_phi
# [M^2 phi^2 + lam phi^4 - 2 mu phi sqrt(F)]; V = -2 c2 t + 2 c4 q + gamma t^2 + g(F). Along the quark-sextet path at
# fixed |H|^2 = s the curvature is 4 (gamma s - c2) per unit of the normalised path, whatever mu, M, lam.
def g_of(F, mu, M2, lam):
    f = math.sqrt(max(F, 0.0))
    # stationary phi: 2 M2 phi + 4 lam phi^3 = 2 mu f
    r = np.roots([4 * lam, 0, 2 * M2, -2 * mu * f])
    phi = max(x.real for x in r if abs(x.imag) < 1e-9 and x.real >= 0) if f > 0 else 0.0
    return M2 * phi ** 2 + lam * phi ** 4 - 2 * mu * phi * f


def Vfull(h, c2, c4, gam, mu, M2, lam):
    H = C.to_mat(h)
    t = float(np.real(np.vdot(h, h)))
    return -2 * c2 * t + 2 * c4 * C.q_of(H) + gam * t ** 2 + g_of(C.F_pp(Pi35, h), mu, M2, lam)


def ray_min(c2, c4, gam, mu, M2, lam):
    from scipy.optimize import minimize_scalar
    f = lambda s: Vfull(math.sqrt(s) * C.H0, c2, c4, gam, mu, M2, lam)
    best = None
    for lo, hi in ((1e-4, 1), (1, 10), (10, 100), (100, 1e4)):
        r = minimize_scalar(f, bounds=(lo, hi), method='bounded', options={'xatol': 1e-12})
        if best is None or r.fun < best.fun:
            best = r
    return best.x


zq = DIRS['lin eta'][6] / np.linalg.norm(DIRS['lin eta'][6])      # (e0 ^ e1) (x) eps, unit
print("   c2  c4  gamma   mu    M^2   lam   | s*      curvature along the quark sextet (normalised path)   4(gamma s* - c2)")
ok = True
for (c2, c4, gam, mu, M2, lam) in [(1, 1, 0, 2.0, 1.0, 0.1), (1, 1, 0, 5.0, 4.0, 0.5), (1, 0.5, 0, 3.0, 2.0, 1.0),
                                   (1, 1, 0.5, 2.0, 1.0, 0.1), (1, 1, 2.0, 3.0, 1.0, 0.2)]:
    s = ray_min(c2, c4, gam, mu, M2, lam)
    path = lambda tt: math.sqrt(s) * (C.H0 + tt * zq) / math.sqrt(1 + tt * tt)
    dt = 1e-3
    curv = (Vfull(path(dt), c2, c4, gam, mu, M2, lam) - 2 * Vfull(path(0), c2, c4, gam, mu, M2, lam) +
            Vfull(path(-dt), c2, c4, gam, mu, M2, lam)) / dt ** 2
    pred = 4 * (gam * s - c2) * s
    ok &= abs(curv - pred) < 1e-3 * max(1, abs(pred))
    print(f"   {c2:3g} {c4:3g} {gam:5g} {mu:5g} {M2:5g} {lam:5g} | {s:7.4f}   {curv:+.5f}   {pred:+.5f}")
check("E2 full tree-level (35,1,5) theory: the quark-sextet curvature at D5 is 4 s*(gamma s* - c2), independent of the "
      "heavy field's coupling, mass and quartic; negative at gamma = 0 for every choice", ok)

# ------------------------------------------------------------------ 8. global sup of (1 - q)/(1 - F) for the (35,5)
from scipy.optimize import minimize


def ratio_and_grad(x):
    h = C.cplx(x)
    n2 = float(np.real(np.vdot(h, h)))
    H = C.to_mat(h)
    Gm = H @ H.conj().T
    q = float(np.real(np.trace(Gm @ Gm)))
    v = np.kron(h, h)
    w = (Pi35 @ v)
    F = float(np.real(np.vdot(v, w)))
    W = w.reshape(36, 36)
    gF = W.conj() @ h + W.conj().T @ h                    # dF = 2 Re(g^T dh)
    gradF = np.concatenate([2 * gF.real, -2 * gF.imag])
    cq = np.einsum('jab,ab->j', C.BAS.conj(), Gm @ H)     # dq = 4 Re(conj(dh) . c)
    gradq = np.concatenate([4 * cq.real, 4 * cq.imag])
    gradn = 2 * x
    qh, Fh = q / n2 ** 2, F / n2 ** 2
    gqh = gradq / n2 ** 2 - 2 * q / n2 ** 3 * gradn
    gFh = gradF / n2 ** 2 - 2 * F / n2 ** 3 * gradn
    num, den = 1 - qh, 1 - Fh
    if den < 1e-12:
        return 0.0, np.zeros_like(x)
    r = num / den
    gr = (-gqh * den + num * gFh) / den ** 2
    return -r, -gr


best = 0
bx = None
for k in range(150):
    if k < 100:
        x0 = rng.normal(size=72)
    else:
        x0 = C.real(C.H0) + 0.3 * rng.normal(size=72)
    r = minimize(ratio_and_grad, x0, jac=True, method='L-BFGS-B', options={'maxiter': 2000})
    if -r.fun > best:
        best, bx = -r.fun, r.x
print(f"\nglobal search, sup (1 - q)/(1 - F_(35,5)) on the unit sphere (150 starts, analytic gradients): {best:.6f}")
check("Q4 the global sup is 3/2 (the local value; also attained at the S-invertible decuplet and rank-two colour points)",
      abs(best - 1.5) < 1e-4)

print(f"\n{sum(checks)}/{len(checks)} checks passed  ({time.time() - T0:.0f} s)")
