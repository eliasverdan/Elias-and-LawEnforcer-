"""dip_structure.py -- Test DIP: the structural checks S1-S10 of sec. 3.1 of the frozen protocol
SR/RESULTS_2026-09-28_declared_input_predictions.md (frozen prefix sha256 2ac9f5c7...0690).

Written 28 Sep 2026 after the freeze and before any official run.  Usage (Codex 3.12 runtime, PYTHONIOENCODING=utf-8):

    python dip_structure.py --run N

Writes (rule 2) SR/results/dip_structure_runN_output.txt (the log), SR/results/dip_structure.json and the per-run
copy dip_structure_runN.json.  dip_common.startup() recomputes the frozen prefix hash (rule 1), runs K0 and aborts if
results/dip_controls.json of the same run series (the same --run N) records a failed or missing control (rule-12
order).  fst_check2 is imported with the working directory switched to SR/results/dip_scratch/ (rule 3).  Nothing is
read from earlier DIP runs.  The module has no side effects at import (main() runs only as a script), so its
functions can be imported by unit tests and by dip_controls.py (for example K13(b): s2_f_charge / the field model).

Implementation map (protocol item -> function)
  S1(a) commutation with J_+, J_-, gamma_F, chi_+-, pi(A_F)     s1_geometry()   [both bases, N_f = 1, 2, 3]
  S1(b) U_F(b) = Ad(u)                                           s1_geometry()
  S1(c) U D U^dag in the menu (20 elements, component check),    s1_geometry()   (+ FiniteGeometry.lorentzian_*)
        Lorentzian menu gamma_F x menu (N_f = 1)
  S1(d) block phases (D1)                                        s1_geometry()
  S1(e) spectral invariants, inner-fluctuation covariance        s1_geometry()
  S1(f) fermionic bilinear <J xi, D xi>                          s1_geometry()
  S1(g) D5 block charges, F + (B-L) = 4B                         s1_geometry()
  S1(h) charge tables (menu irreps; operators)                   s1h_irrep_table(), s1h_field_charges(), s1h_operator_table()
  S1(i) configuration-space covariance, PQ record, controls,     s1_i(), s1i_controls(), ps_decomposition()
        PS decomposition of V1, V2
  S1 label (U_F only)                                            s1_label()
  S2    F-violating invariants, P-symmetrised forms, labels      run_s2() with the LR field model fm_*()
  S3(a) parity checks (fst basis, N_f = 3; abstract recorded)    s3a()
  S3(b) P-invariant D_F <=> Hermitian Dirac, M_L = M_R            s3b()
  S3(c) operators O_0..O_3: certification, doublet bilinears     s3c()
  S3(d) tree-level theta-bar (C0 iff S1(i) (P) PQ-CLOSED; V-PQ)   s3d()  (dip_common.s3d_run)
  S4    heavy vectors on the M2 and M3 carriers                  run_s4()
  S5    heavy scalars (i) theory_scalars re-implementation,      run_s5() (S5Layout, exact_hessians, ts_*())
        (ii) S_L + F-neutral terms, (iii) R-PS F-violating terms, (iv) support / sum rule / I_MM / V-M1 checks
  S6    family menu                                              run_s6()
  S7    no heavy-Majorana relation (commutant_dim)               run_s7()
  S8    Z2 matter parity                                         run_s8()
  S9    first-order fluctuations of a colour-dependent D_F       run_s9()
  S10   sympy check of the OUTSIDE-BRIEF spectral relation       run_s10()

Re-implemented code (rule 3, sources hash-checked by K0): theory_scalars.py (quartic_patterns, eval_pattern,
independent_invariants, labels_for, NAMES / name, hessian_quartic, make_V, spectrum_by_block, report_linear, the
section (D) cone count), theory_symmetry.py (section (4): z and the G_SM mismatch search), inv_family_menu_check.py
(K3, K4), restatement_checks3.py (commutant_dim via dip_common).  Every place where the protocol is silent is marked
"IMPLEMENTATION CHOICE" in a comment; the list IMPLEMENTATION_CHOICES below is printed at the start of the log.
"""
import os
import sys
import pathlib

# IMPLEMENTATION CHOICE (runtime only): the BLAS thread count is pinned before numpy is loaded.  With the default
# (one thread per logical CPU) the many small batched products of the menu machinery were 10-20 x slower on the shared
# run machine (N_f = 2 menu build 31-52 s instead of 2.6-2.8 s, dev_tests/test_struct_s3_output.txt).  setdefault keeps
# a value set by the caller.  No tolerance, seed or label depends on it (BLAS summation order only).
os.environ.setdefault('OPENBLAS_NUM_THREADS', '4')
os.environ.setdefault('OMP_NUM_THREADS', '4')
_SCRIPTS = pathlib.Path(__file__).resolve().parent
if str(_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS))
import pt_engine  # noqa: F401,E402  -- rule 3: pt_engine is the first import (puts SR/scripts/_deps on sys.path)
import dip_common as C  # noqa: E402

import math  # noqa: E402
import time  # noqa: E402
import itertools  # noqa: E402
import collections  # noqa: E402
from fractions import Fraction  # noqa: E402
import numpy as np  # noqa: E402
import scipy.linalg  # noqa: E402
import sympy  # noqa: E402

say, hdr = C.say, C.hdr
PI, SQ2 = math.pi, math.sqrt(2.0)

IMPLEMENTATION_CHOICES = [
    'Runtime: OPENBLAS_NUM_THREADS and OMP_NUM_THREADS default to 4 (set before numpy loads, a caller value is kept); '
    'this changes run time only.',
    'S1 phases: b and g are three draws each, uniform in [0, 2 pi), from the S1 stream default_rng(20260928 + 14); '
    'they serve (a)-(f) and (i).  The S1(i) PQ record is PQ-CLOSED iff the residual is <= 1e-9 for all three g, '
    'PQ-OPEN iff it is > 1e-3 for all three g, UNDECIDED otherwise; the U_F residual of (i) is the largest over the '
    'three b.',
    'S1 relative residuals: [U, X] / ||X|| for linear X (U unitary); ||U C - C conj(U)|| / ||C|| for the antilinear '
    'J_+ (matrix C) and J_- (matrix gamma_F C); pi(A_F): largest over the 40 basis elements.',
    'S1(c): 20 random menu elements with N(0,1) coordinates in the orthonormal menu basis; "including nonzero ... '
    'components" is verified (each required isotypic component, both (6,1,1) copies = the Majorana-R and Majorana-L '
    'blocks of the (6,1,1) component, and for N_f >= 2 the Dirac block of the family-antisymmetric part, each above '
    '1e-6 of ||D||); a non-generic draw would make S1 UNDECIDED.  The Lorentzian structural residuals (odd, '
    'J_- -real, Krein-self-adjoint) use the (c) tolerance and a real dimension other than 272 counts as FAILS.',
    'S1(d): block phases for every one of the 20 elements, U_F(b) (aL = aR = b), U_PQ(g) (aL = g, aR = -g); one '
    'generic U(aL, aR) is recorded.',
    'S1(e): D rescaled to rms eigenvalue 1 before Tr D^2k and Tr exp(-D^2); inner fluctuation with 5 random pairs '
    '(a_i, b_i) in pi(A_F); covariance tested as U A U^dag = sum a_i [U D U^dag, b_i] and for S(A).',
    'S1(f): one random complex xi (N(0,1) entries) per menu element.',
    'S1(g): family matrix F = 1 for N_f = 1 and a random complex symmetric matrix for N_f >= 2; charges of the '
    'non-Hermitian D5 block (aR <- pR) by commutator; B-L = the diagonal B-L operator, verified to lie in the span of '
    'the su(4) generators; 4B assigned from the B-L value of each state (quark 4/3, lepton 0 on particles).',
    'S1(h): menu-irrep charges are the weights (q_target - q_source) of the nonzero entries of the canonical block '
    '(Dirac pR<-pL, Majorana-R aR<-pR, Majorana-L aL<-pL) of each isotypic component (N_f = 2 menus, both bases); '
    'F and PQ must be single-valued and fix the U(1)_F, U(1)_PQ charges of the LR field model used in S1(h), S2 and '
    'S3(c).  Operators: charges measured by the phase of the operator under each U(1) (angle 0.1).',
    'LR field model (S1(h), S2, S3(c)): Phi -> U_L Phi U_R^dag; Sigma = sum_a T^a Sigma^a with the colour index in '
    'the adjoint of U4 and Sigma^a -> U_L Sigma^a U_R^dag; Delta_R (Delta_L) = 8 x 8 symmetric (10,3) matrices on '
    'C^4 (x) C^2_R (C^2_L), Delta -> (U4 (x) U) Delta (U4 (x) U)^T, equivalently three complex symmetric 4 x 4 '
    'matrices Delta^k with Cartesian triplet index (Delta = sum_k Delta^k (x) tau^k eps); S_L, S_R complex '
    'antisymmetric 4 x 4, S -> U4 S U4^T; fermion spurions (particles) psi -> conj(U4) psi U^T; the fermion bilinear '
    '(4,2,1)(4,2,1) is represented by two independent commuting spinors, B^ij = psi^ia eps_ab chi^jb - (i <-> j).  '
    'P: Phi -> Phi^dag, Sigma -> Sigma^dag, Delta_R <-> Delta_L, S_R <-> S_L, psi_L <-> psi_R.  B-L acts as '
    'U4 = exp(i a diag(-1/3,-1/3,-1/3,1)) (so the D5 component has B-L +2, particles +1/3 / -1) and T3R as '
    'U_R = exp(i a diag(1/2,-1/2)); the D5 vev is Delta_R = (w/sqrt2) e_3 e_3^T (x) e_down e_down^T (T3R -1, B-L +2, '
    'Y = 0).  These are field redefinitions of the block coordinates (weak index conjugated by eps) and leave every '
    'F, PQ charge and every invariant unchanged.',
    'S2: "nonzero B-violating component" = |coefficient| > 1e-6 (unit-normalised components; <= 1e-12 is zero, in '
    'between counts as an UNDECIDED residual).  Components: I_SS, I_RR, I_LL the (S^01, S^23) diquark-leptoquark '
    'Hessian entry; Yukawa route the product of the S_R^03 coupling to the leptoquark bilinear (4,1,2)^0 (4,1,2)^3 '
    '(F-invariant Yukawa) and of conj(S_R^03) to the diquark bilinear (4,2,1)^1 (4,2,1)^2 (F-violating Yukawa); I_MM '
    'the theory_scalars (E) vertex coefficient.  Variant labels: V-noP (I_RR, Yukawa route, I_MM; no P-symmetrised '
    'form), V-M3 (A4p as C0; A4n NO-CONTRAST, no Delta), V-M1 (A4p as C0; A4n from I_MM restricted to the Segre cone, '
    'where it vanishes identically -- a reading of "for A4 in every case", flagged for the orchestrator; the linear-'
    'Delta value is printed beside it); V-K, V-MIN, V-mu, V-GF, V-FL have the C0 field content and parity and get the '
    'C0 labels.',
    'S3(a): tolerance 1e-12 on every residual; P maps the N_f = 3 menu into itself (largest out-of-menu residual over '
    'the 2352 basis elements) and onto it (smallest singular value of the image basis); the abstract basis is '
    'recorded beside the frozen fst_check2 basis.  S3(b): abstract CC basis, N_f = 3, tolerance 1e-12, with negative '
    'controls (non-Hermitian Dirac matrices; M_L != M_R) that must give a residual > 1e-3.',
    'S3(c): doublet bilinear matrix B of each operator at the D5 vev from polarisation (O = sum_ab B_ab H_a^dag H_b, '
    'H_1 = i sigma_2 phi_1^*, H_2 = phi_2, H_3 = i sigma_2 sigma_1^*, H_4 = sigma_2 with (sigma_1, sigma_2) the '
    'columns of Sigma^15, the T15 = diag(1,1,1,-3)/(2 sqrt6) component); "contains Delta_L and not Delta_R": the '
    'P-image changes by <= 1e-12 when Delta_R is redrawn and by > 1e-6 when Delta_L is redrawn.  Only the PQ-neutral '
    'O_1, O_2 and the soft O_0 enter the PQ-CLOSED / V-PQ parametrisation of S3(d) (O_3 is PQ-charged).',
    'S3(d): if S1(i) (P) is PQ-CLOSED the C0 run and the V-PQ run are the same computation (same parametrisation, same '
    'seed 20260928 + 3) and are run once; the recorded variants (real by hand, Sigma decoupled) each use a fresh '
    'default_rng(20260928 + 3).',
    'S4: couplings at the primary SM two-loop parity root (dip_common.parity_root), the jl_fits LR|central couplings '
    'recorded beside them; tolerance 1e-9 on ratios and on the engine comparison.',
    'S5: all Hessians are exact (5-point stencil with unit step, exact for polynomials of degree <= 5); the verbatim '
    'theory_scalars finite-difference Hessian is run once as a cross-check.  The invariant search is the verbatim '
    'theory_scalars algorithm with the 40 sample evaluations batched.  Distinct eigenvalues per block are clustered '
    'with tolerance 1e-7 instead of rounding to 8 digits.  Seeds: default_rng(20260928 + 18) for the invariant '
    'samples, the quartic couplings (N(0,1), as theory_scalars), the (iii) coefficients and the gauge checks; '
    'default_rng(20260928 + 5) (named in S5(ii)) for the (ii) coefficients and the S_R, S_L mass terms.  S_L enters '
    'as a second (6,1) field; (ii) also gives S_R and S_L independent mass terms m^2 Tr(S^dag S) (uniform [0.2, 1.2]) '
    'so that the S_L sector has a spectrum; I_MM acts on the (10,1,3) part only.  The sum rule is tested on the four '
    'unmixed multiplets (delta^--, T_-4/3, S_4/3, S_1/3) read from their coordinate blocks (checked isotropic and '
    'decoupled), directly at every point and by an exact-rational linear fit (Fraction.limit_denominator(10^6)).',
    'S5 triplet block (iv): the Delta_R (col1, Y = -1/3) coordinates and all S_R, S_L coordinates (their Y = -1/3 '
    'triplets and Y = +1/3 antitriplets are the charge -+1/3 colour triplets).',
    'S1(i), S9 PS decomposition: V2 is checked to be G_PS-invariant (the residual of i[G, V2] outside V2 is printed); '
    'its isotypic components are the joint eigenspaces of the three Casimir super-operators on V2; V1 (not '
    'invariant) is reported by its projection and intersection dimensions on each component and by the G_PS-module '
    'it generates inside V2.  Multiplicities are in complex-multiplet units, real dimension / (2 x complex '
    'dimension of the irrep); (10,1,3) stands for 10 and 10bar alike (same Casimirs).',
    'S6: no label is frozen; the record is RECORDED iff every dimension, span and residual (tolerance 1e-10) is as '
    'stated.  S7: random complex symmetric rank-r F = A A^T (A complex 3 x r) on a random product line c (x) r; '
    'triples realised as F = U diag(s) U^T (Haar U), relative error <= 1e-12.',
    'S2 C0: a Delta B = 1 route passes only if both its plain form and its P-symmetrised form pass; the S1(h) '
    'operator table checks G_PS invariance on 5 random elements (print only; S2 and S3(c) use 20).  A10 FORCED in C0 '
    'is derived per OD5 (PQ-OPEN -> no; PQ-CLOSED -> the S3(d) label; UNDECIDED PQ record -> UNDECIDED) and recorded '
    'for dip_run.  The sha256 of dip_structure.py recorded by K13(b) in dip_controls.json is compared with this file '
    '(printed and recorded, never an abort).',
    'S8: M2 fixed and M3 multiplied by -1 to 1e-12; z^2 in G_SM iff the mismatch search returns <= 1e-9.  S9: one '
    'family, K = diag(1,1,1,3) (x) diag(y_u, y_d) with y_u, y_d, f uniform in [0.2, 1.2] from default_rng(20260928 + '
    '22), Majorana block f e_nu e_nu^T; NATIVE iff V1 has a nonzero projection on the (15,2,2) isotypic component; the '
    'colour-universal seed (k = 1) is run as a control.',
]

# ==================================================================================================================
# 0. constants and small helpers
# ==================================================================================================================
S1_TOL = dict(a=1e-11, b=1e-11, c=1e-10, d=1e-11, e=1e-11, f=1e-11, g=1e-11, i=1e-9)
S1_FAIL = 1e-4
S2_TOL, S2_ZONE = 1e-12, 1e-6
S3_TOL = 1e-12
ALPHA = 0.1                     # test angle of the U(1) charge measurements
N_GAUGE = 20                    # random group elements (S2, S3(c), S5(iii))
BASES = ('fst', 'abstract')
NFS = (1, 2, 3)

I2C, I4C = np.eye(2, dtype=complex), np.eye(4, dtype=complex)
EPS2 = np.array([[0, 1], [-1, 0]], complex)            # = i sigma_2
EPS2_INV = np.linalg.inv(EPS2)
TAU = [2.0 * t for t in C.T2]                           # Pauli matrices
S_TRIP = [t @ EPS2 for t in TAU]                        # symmetric 2x2 triplet basis: U s_k U^T = sum_l R_lk s_l
T4 = C.T4                                               # su(4), Tr T^a T^b = delta/2; T4[14] = T15
KT4 = [np.kron(t, I2C) for t in T4]
E33 = np.zeros((4, 4), complex)
E33[3, 3] = 1.0
E_DN = np.diag([0.0, 1.0]).astype(complex)
EPS3 = np.zeros((3, 3, 3))
for _p in itertools.permutations(range(3)):
    EPS3[_p] = np.linalg.det(np.eye(3)[list(_p)])
EPS4 = np.zeros((4, 4, 4, 4))
for _p in itertools.permutations(range(4)):
    EPS4[_p] = np.linalg.det(np.eye(4)[list(_p)])
_PERM4 = list(itertools.permutations(range(4)))
_SGN4 = [float(np.linalg.det(np.eye(4)[list(p)])) for p in _PERM4]
B103, _ = C.sym_basis_103()
B61, _ = C.sym_basis_61()
B103A, B61A = np.array(B103), np.array(B61)
B103F, B61F = B103A.reshape(30, 64), B61A.reshape(6, 64)
BLOCK_TYPES = (('Dirac', 'pR', 'pL'), ('Majorana-R', 'aR', 'pR'), ('Majorana-L', 'aL', 'pL'))

_IRREPS = (((0.0, 0.75, 0.75), '(1,2,2)', 4), ((4.0, 0.75, 0.75), '(15,2,2)', 60), ((2.5, 0.0, 0.0), '(6,1,1)', 6),
           ((4.5, 0.0, 2.0), '(10,1,3)', 30), ((4.5, 2.0, 0.0), '(10,3,1)', 30), ((4.5, 0.0, 0.0), '(10,1,1)', 10),
           ((2.5, 2.0, 0.0), '(6,3,1)', 18), ((2.5, 0.0, 2.0), '(6,1,3)', 18), ((0.0, 0.0, 0.0), '(1,1,1)', 1),
           ((4.0, 0.0, 0.0), '(15,1,1)', 15), ((0.0, 2.0, 0.0), '(1,3,1)', 3), ((0.0, 0.0, 2.0), '(1,1,3)', 3),
           ((0.0, 2.0, 2.0), '(1,3,3)', 9), ((4.0, 2.0, 0.0), '(15,3,1)', 45), ((4.0, 0.0, 2.0), '(15,1,3)', 45),
           ((0.0, 0.75, 0.0), '(1,2,1)', 2), ((0.0, 0.0, 0.75), '(1,1,2)', 2))


def irrep_info(key):
    """Name and complex dimension of the PS irrep with Casimirs (C2_su4, C2_L, C2_R) (normalisation C2(4) = 15/8)."""
    for k, nm, d in _IRREPS:
        if max(abs(a - b) for a, b in zip(k, key)) < 1e-5:
            return nm, d
    return 'C2=(%.4f,%.4f,%.4f)' % tuple(key), None


def nrm(X):
    return float(np.linalg.norm(X))


def cn(rng, shape):
    return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)


def herm_of(A):
    return 0.5 * (A + A.conj().T)


def csym_of(A):
    return 0.5 * (A + A.T)


def status_of(r, tol, fail=S1_FAIL):
    return 'ok' if r <= tol else ('undecided' if r <= fail else 'fail')


def orth_cols(M, rel=1e-10):
    """Orthonormal basis of the column span of M (rank by singular values above rel x the largest)."""
    if M.size == 0:
        return np.zeros((M.shape[0], 0))
    U, s, _ = np.linalg.svd(M, full_matrices=False)
    if len(s) == 0 or s[0] == 0:
        return np.zeros((M.shape[0], 0))
    return U[:, s > rel * s[0]]


def vec_c(M):
    return np.concatenate([np.real(M).ravel(), np.imag(M).ravel()])


class _Ctx:
    """Stand-in for dip_common.RunContext in unit tests (only .rng is used by the run_* functions)."""
    def rng(self, label=None, seed=None):
        return C.make_rng(label, seed, say)


# ==================================================================================================================
# 1. PS decomposition of a span (S1(i), S9)
# ==================================================================================================================
def ps_decomposition(g, QW, QA=None, tag='', batch=64, log=say):
    """PS decomposition of the span W (orthonormal menu coordinates QW, dim x r) inside an ambient G_PS-invariant span
    A (QA; default the whole menu).  The Lie-algebra action i[G, .] of the 21 generators is represented on A; the
    isotypic components of A are the joint eigenspaces of the three Casimir super-operators sum_a [G_a, [G_a, .]]
    (su4, su2_L, su2_R) on A.  For every component: its dimension in A, the dimension of the projection of W, of
    W intersect the component, and of the G_PS-module generated by W (closure under the generators).
    IMPLEMENTATION CHOICE (protocol ambiguity: V1 is not G_PS-invariant): multiplicities in complex-multiplet units."""
    t0 = time.time()
    if QA is None:
        QA = np.eye(g.dim)
    rA = QA.shape[1]
    gens = [(grp, G) for grp in ('su4', 'suL', 'suR') for G in g.gens[grp]]
    cols = [[] for _ in gens]
    inv_res = 0.0
    for k0 in range(0, rA, batch):
        X = g.from_coords(QA[:, k0:k0 + batch].T)
        if X.ndim == 2:
            X = X[None]
        for ia, (grp, G) in enumerate(gens):
            Y = 1j * (G @ X - X @ G)
            z = g.coords(Y).T
            ins = QA.T @ z
            out = z - QA @ ins
            inv_res = max(inv_res, float(np.linalg.norm(out) / max(np.linalg.norm(z), 1e-300)))
            cols[ia].append(ins)
    Am = [np.hstack(c) for c in cols]
    Cas = {}
    for grp in ('su4', 'suL', 'suR'):
        M = sum(A.T @ A for (gg, _), A in zip(gens, Am) if gg == grp)
        Cas[grp] = 0.5 * (M + M.T)
    Mc = Cas['su4'] + SQ2 * Cas['suL'] + math.sqrt(3.0) * Cas['suR']
    lam, V = np.linalg.eigh(0.5 * (Mc + Mc.T))
    groups = collections.OrderedDict()
    start, spread_max = 0, 0.0
    for i in range(1, len(lam) + 1):
        if i == len(lam) or lam[i] - lam[i - 1] > 1e-6:
            Vg = V[:, start:i]
            means = [float(np.mean(np.diag(Vg.T @ Cas[k] @ Vg))) for k in ('su4', 'suL', 'suR')]
            spread = max(float(np.max(np.abs(Vg.T @ Cas[k] @ Vg - m * np.eye(i - start))))
                         for k, m in zip(('su4', 'suL', 'suR'), means))
            spread_max = max(spread_max, spread)
            key = tuple(float(np.round(m, 6)) for m in means)
            groups[key] = np.hstack([groups[key], Vg]) if key in groups else Vg
            start = i
    w = QA.T @ QW
    w_out = nrm(QA @ w - QW) / max(nrm(QW), 1e-300)
    w = orth_cols(w)
    inv_W = 0.0
    for A in Am:
        Aw = A @ w
        if nrm(Aw) > 0:
            inv_W = max(inv_W, nrm(Aw - w @ (w.T @ Aw)) / nrm(Aw))
    Wc = w
    for _ in range(80):
        S = np.hstack([Wc] + [A @ Wc for A in Am])
        Wn = orth_cols(S)
        if Wn.shape[1] == Wc.shape[1]:
            break
        Wc = Wn
    comps = []
    for key, Vk in groups.items():
        nm, dC = irrep_info(key)
        sp = np.linalg.svd(Vk.T @ w, compute_uv=False) if w.shape[1] else np.zeros(0)
        sc = np.linalg.svd(Vk.T @ Wc, compute_uv=False) if Wc.shape[1] else np.zeros(0)
        proj, inter, clos = int(np.sum(sp > 1e-8)), int(np.sum(sp > 1 - 1e-8)), int(np.sum(sc > 1e-8))
        comps.append(dict(irrep=nm, casimirs=key, dim_C=dC, ambient_dim=int(Vk.shape[1]),
                          ambient_mult=(Vk.shape[1] / (2.0 * dC) if dC else None), proj_dim=proj, intersect_dim=inter,
                          closure_dim=clos, closure_mult=(clos / (2.0 * dC) if dC else None)))
    rec = dict(tag=tag, W_dim=int(QW.shape[1]), ambient_dim=int(rA), ambient_invariance_residual=inv_res,
               casimir_spread=spread_max, W_outside_ambient=w_out, W_invariance_residual=inv_W,
               closure_dim=int(Wc.shape[1]), components=comps, seconds=time.time() - t0)
    if log:
        log('  PS decomposition %s: dim W = %d inside an ambient span of dim %d (ambient invariance residual %.1e, '
            'Casimir spread %.1e, W outside ambient %.1e); W invariance residual %.2e; G_PS-module generated by W: dim %d'
            ' [%.1f s]' % (tag, rec['W_dim'], rA, inv_res, spread_max, w_out, inv_W, rec['closure_dim'], rec['seconds']))
        for c in comps:
            log('     %-9s C2 = %-22s ambient dim %4d (mult %s) | proj(W) %4d | W cap %4d | module(W) %4d (mult %s)'
                % (c['irrep'], c['casimirs'], c['ambient_dim'],
                   ('%.2f' % c['ambient_mult']) if c['ambient_mult'] is not None else '-', c['proj_dim'],
                   c['intersect_dim'], c['closure_dim'],
                   ('%.2f' % c['closure_mult']) if c['closure_mult'] is not None else '-'))
    return rec


# ==================================================================================================================
# 2. S1 (a)-(g) per finite geometry
# ==================================================================================================================
def _key_of(iso, name):
    for k in iso:
        if irrep_info(k)[0] == name:
            return k
    return None


def s1_geometry(g, rng, bs, gs, nD=20):
    """S1(a)-(g) for one finite geometry (basis, N_f); returns the residuals for U_F (label) and U_PQ (record)."""
    t0 = time.time()
    name, nf = g.name, g.nf
    say('\n--- S1(a)-(g): basis %s, N_f = %d (H_F = C^%d, menu dim %d) ---' % (name, nf, g.n, g.dim))
    UF = [g.U_F(b) for b in bs]
    UP = [g.U_PQ(x) for x in gs]
    rec = dict(basis=name, nf=nf, n=g.n, menu_dim=g.dim)
    UFr, UPr, gres = collections.OrderedDict(), collections.OrderedDict(), collections.OrderedDict()

    # (a) commutation with J_+, J_-, gamma_F, chi_+, chi_-, pi(A_F)
    def comm_all(U):
        d = collections.OrderedDict()
        d['J_+'] = nrm(U @ g.C - g.C @ np.conj(U)) / nrm(g.C)
        d['J_-'] = nrm(U @ g.CJm - g.CJm @ np.conj(U)) / nrm(g.CJm)
        for nm, A in (('gamma_F', g.gamma), ('chi_+', g.chi_p), ('chi_-', g.chi_m)):
            d[nm] = nrm(U @ A - A @ U) / nrm(A)
        B = g.basis_AF
        cm = np.matmul(U[None], B) - np.matmul(B, U[None])
        d['pi(A_F)'] = float(np.max(np.linalg.norm(cm, axis=(1, 2)) / np.linalg.norm(B, axis=(1, 2))))
        return d
    aF = [comm_all(U) for U in UF]
    aP = [comm_all(U) for U in UP]
    UFr['a'] = max(max(d.values()) for d in aF)
    UPr['a'] = max(max(d.values()) for d in aP)
    say('  S1(a) U_F(b): largest residual %.2e (tol %.0e); per item (max over b): %s'
        % (UFr['a'], S1_TOL['a'], {k: '%.1e' % max(d[k] for d in aF) for k in aF[0]}))
    say('        U_PQ(g): largest residual %.2e; per item (max over g): %s'
        % (UPr['a'], {k: '%.1e' % max(d[k] for d in aP) for k in aP[0]}))

    # (b) U_F(b) = Ad(u), u = (e^{-ib} 1_4, 1, 1)
    rb = [nrm(g.Ad(g.u_F_alg(b)) - g.U_F(b)) / nrm(g.U_F(b)) for b in bs]
    UFr['b'] = max(rb)
    say('  S1(b) ||Ad(u_F(b)) - U_F(b)|| / ||U_F(b)|| = %s (tol %.0e)' % (['%.1e' % x for x in rb], S1_TOL['b']))

    # (c) U D U^dag in the menu for 20 random menu elements; component check; Lorentzian menu (N_f = 1)
    try:
        iso = g.menu_isotypic(log=say)
    except RuntimeError as exc:           # the Casimir-spread guard of dip_common; S1 is then UNDECIDED (flag)
        say('  WARNING: menu_isotypic failed (%s): the component check of S1(c) cannot be made' % exc)
        iso = None
    key6 = _key_of(iso, '(6,1,1)') if iso else None
    Ds = [g.random_menu_element(rng) for _ in range(nD)]
    gen_min = collections.defaultdict(lambda: float('inf'))
    for D in Ds:
        if iso is None:
            gen_min['component check not made'] = 0.0
            continue
        z = g.coords(D)
        nz = np.linalg.norm(z)
        comps = {irrep_info(k)[0]: float(np.linalg.norm(V.T @ z) / nz) for k, V in iso.items()}
        for k, v in comps.items():
            gen_min[k] = min(gen_min[k], v)
        P6 = g.from_coords(iso[key6] @ (iso[key6].T @ z))
        gen_min['(6,1,1) Majorana-R copy'] = min(gen_min['(6,1,1) Majorana-R copy'], nrm(g.block(P6, 'aR', 'pR')) / nrm(D))
        gen_min['(6,1,1) Majorana-L copy'] = min(gen_min['(6,1,1) Majorana-L copy'], nrm(g.block(P6, 'aL', 'pL')) / nrm(D))
        if nf > 1:
            gen_min['family-antisymmetric Dirac part'] = min(gen_min['family-antisymmetric Dirac part'],
                                                            nrm(g.block(g.family_parts(D)[1], 'pR', 'pL')) / nrm(D))
    need = ['(1,2,2)', '(15,2,2)', '(10,1,3)', '(10,3,1)', '(6,1,1) Majorana-R copy', '(6,1,1) Majorana-L copy'] + \
        (['family-antisymmetric Dirac part'] if nf > 1 else [])
    generic = (iso is not None) and all(gen_min.get(k, 0.0) > 1e-6 for k in need)
    say('  S1(c) %d random menu elements; smallest relative component over the sample: %s -> generic: %s'
        % (nD, {k: '%.3f' % v for k, v in gen_min.items()}, generic))
    rcF = max(g.menu_residual(U @ D @ U.conj().T) for D in Ds for U in UF)
    rcP = max(g.menu_residual(U @ D @ U.conj().T) for D in Ds for U in UP)
    UFr['c'] = rcF
    UPr['c'] = rcP
    say('        largest projection residual of U D U^dag: U_F %.2e (tol %.0e), U_PQ %.2e' % (rcF, S1_TOL['c'], rcP))
    rec['generic'] = generic
    rec['component_min'] = dict(gen_min)
    if nf == 1:
        lc = g.lorentzian_checks()
        struct = max(lc['odd'], lc['J_minus_real'], lc['krein_self_adjoint'])
        rlF = max(g.lorentzian_residual(U @ (g.gamma @ D) @ U.conj().T) for D in Ds for U in UF)
        rlP = max(g.lorentzian_residual(U @ (g.gamma @ D) @ U.conj().T) for D in Ds for U in UP)
        UFr['c_lorentzian_structure'] = struct
        UFr['c_lorentzian'] = rlF
        UPr['c_lorentzian'] = rlP
        rec['lorentzian'] = dict(checks=lc, dim_ok=(lc['real_dim'] == 272))
        say('        Lorentzian menu gamma_F x menu: odd %.1e, J_- -real %.1e, Krein-self-adjoint %.1e, real dim %d '
            '(expect 272); U (gamma_F D) U^dag outside it: U_F %.2e, U_PQ %.2e (Euclidean: U_F %.2e, U_PQ %.2e)'
            % (lc['odd'], lc['J_minus_real'], lc['krein_self_adjoint'], lc['real_dim'], rlF, rlP, rcF, rcP))

    # (d) block phases as in D1
    def blk_res(D, U, aL, aR):
        D2 = U @ D @ U.conj().T
        out = {}
        for nm, t, s, ph in (('Dirac pR<-pL', 'pR', 'pL', aR - aL), ('Majorana-R aR<-pR', 'aR', 'pR', -2 * aR),
                             ('Majorana-L aL<-pL', 'aL', 'pL', -2 * aL)):
            B0, B1 = g.block(D, t, s), g.block(D2, t, s)
            out[nm] = nrm(B1 - np.exp(1j * ph) * B0) / nrm(B0)
        return out
    dF = [blk_res(D, g.U_F(b), b, b) for D in Ds for b in bs]
    dP = [blk_res(D, g.U_PQ(x), x, -x) for D in Ds for x in gs]
    aL, aR = rng.uniform(0, 2 * PI, 2)
    dG = [blk_res(D, g.U_LR(aL, aR), aL, aR) for D in Ds]
    UFr['d'] = max(max(d.values()) for d in dF)
    UPr['d'] = max(max(d.values()) for d in dP)
    rec['d_generic_UaLaR'] = dict(aL=float(aL), aR=float(aR), residual=max(max(d.values()) for d in dG))
    D0, U0 = Ds[0], g.U_LR(aL, aR)
    D02 = U0 @ D0 @ U0.conj().T
    ph_txt = []
    for nm, t, s, ph in (('Dirac', 'pR', 'pL', aR - aL), ('Majorana-R', 'aR', 'pR', -2 * aR),
                         ('Majorana-L', 'aL', 'pL', -2 * aL)):
        B0, B1 = g.block(D0, t, s), g.block(D02, t, s)
        r = np.vdot(B0, B1) / np.vdot(B0, B0)
        ph_txt.append('%s %+.4f (expected %+.4f, |r| %.6f)' % (nm, np.angle(r), (ph + PI) % (2 * PI) - PI, abs(r)))
    say('  S1(d) block phases: U_F largest residual %.2e (tol %.0e), U_PQ %.2e; generic U(aL=%.3f, aR=%.3f) %.2e; '
        'first element: %s' % (UFr['d'], S1_TOL['d'], UPr['d'], aL, aR, rec['d_generic_UaLaR']['residual'],
                               '; '.join(ph_txt)))

    # (e) spectral invariants and covariance of the inner fluctuation
    aa = [g.rand_alg(rng) for _ in range(5)]
    bb = [g.rand_alg(rng) for _ in range(5)]
    eF, eP = [0.0, 0.0], [0.0, 0.0]
    for D in Ds:
        Dn = D * (math.sqrt(g.n) / nrm(D))
        s0 = C.spectral_invariants(Dn)
        A = sum(a @ (Dn @ b - b @ Dn) for a, b in zip(aa, bb))
        SA = g.S_map(A)
        for lst, acc in ((UF, eF), (UP, eP)):
            for U in lst:
                Ud = U.conj().T
                Dp = U @ Dn @ Ud
                s1_ = C.spectral_invariants(Dp)
                acc[0] = max(acc[0], max(abs(s1_[k] - s0[k]) / abs(s0[k]) for k in s0))
                Ap = sum(a @ (Dp @ b - b @ Dp) for a, b in zip(aa, bb))
                acc[1] = max(acc[1], nrm(U @ A @ Ud - Ap) / nrm(A), nrm(U @ SA @ Ud - g.S_map(Ap)) / nrm(SA))
    UFr['e'] = max(eF)
    UPr['e'] = max(eP)
    say('  S1(e) Tr D^2k (k=1..4), Tr exp(-D^2) invariance: U_F %.2e, U_PQ %.2e; inner-fluctuation covariance U A U^dag '
        '= sum a[U D U^dag, b] (and for S(A)): U_F %.2e, U_PQ %.2e (tol %.0e)' % (eF[0], eP[0], eF[1], eP[1], S1_TOL['e']))

    # (f) fermionic bilinear <J xi, D xi>
    fF, fP = 0.0, 0.0
    for D in Ds:
        xi = cn(rng, g.n)
        A0 = np.vdot(g.Jvec(xi), D @ xi)
        for U in UF:
            xu = U @ xi
            fF = max(fF, abs(np.vdot(g.Jvec(xu), (U @ D @ U.conj().T) @ xu) - A0) / abs(A0))
        for U in UP:
            xu = U @ xi
            fP = max(fP, abs(np.vdot(g.Jvec(xu), (U @ D @ U.conj().T) @ xu) - A0) / abs(A0))
    UFr['f'] = fF
    UPr['f'] = fP
    say('  S1(f) <J xi, D xi> invariance: U_F %.2e (tol %.0e), U_PQ %.2e' % (fF, S1_TOL['f'], fP))

    # (g) D5 block charges; F + (B-L) = 4B
    Fm = np.eye(1) if nf == 1 else csym_of(cn(rng, (nf, nf)))
    A = g.d5_block(Fm, hermitian=False)
    qF, rF = C.operator_charge(g.charges['F'], A)
    qBL, rBL = C.operator_charge(g.charges['BL'], A)
    qPQ, rPQ = C.operator_charge(g.charges['PQ'], A)
    qT, rT = C.operator_charge(g.charges['T3R'], A)
    FB = g.charges['F'] + g.charges['BL']
    r_ann = nrm(FB @ A - A @ FB) / nrm(A)
    bl = np.real(np.diag(g.charges['BL']))
    dFB = np.real(np.diag(FB))
    cp = g.cpd
    quark = np.where(cp > 0, np.abs(bl - 1 / 3) < 1e-9, np.abs(bl + 1 / 3) < 1e-9)
    lepton = np.where(cp > 0, np.abs(bl + 1) < 1e-9, np.abs(bl - 1) < 1e-9)
    counts_ok = bool(np.all(quark | lepton) and int(quark.sum()) == 24 * nf and int(lepton.sum()) == 8 * nf
                     and int((quark & (cp > 0)).sum()) == 12 * nf)
    fourB = np.where(quark, cp * 4.0 / 3.0, 0.0)
    r4B = float(np.max(np.abs(dFB - fourB)))
    r_span = g.span_residual(g.charges['BL'], g.gens['su4'])
    D5h = g.d5_block(Fm, hermitian=True)
    d5_menu = g.menu_residual(D5h)
    d5_comp = ({irrep_info(k)[0]: v for k, v in g.irrep_components(D5h).items() if v > 1e-12} if iso is not None
               else {})
    gres['|q_F + 2|'] = abs(qF + 2)
    gres['F charge residual'] = rF
    gres['|q_BL - 2|'] = abs(qBL - 2)
    gres['B-L charge residual'] = rBL
    gres['[F + (B-L), D5] / |D5|'] = r_ann
    gres['max |F + (B-L) - 4B|'] = r4B
    gres['B-L outside span(su4)'] = r_span
    rec['g'] = dict(qF=qF, qBL=qBL, qPQ=qPQ, qT3R=qT, rPQ=rPQ, rT3R=rT, counts_ok=counts_ok, d5_menu_residual=d5_menu,
                    d5_components=d5_comp, residuals=dict(gres))
    say('  S1(g) D5 block (aR <- pR, family matrix %s): F %+.12f (res %.1e), B-L %+.12f (res %.1e) [PQ %+.6f, T3R %+.6f]; '
        '[F+(B-L), D5] %.1e; max|F+(B-L) - 4B| %.1e (quarks 4/3, leptons 0; state classes ok: %s); B-L outside '
        'span(su4) %.1e; Hermitian D5 in the menu %.1e, components %s'
        % ('1' if nf == 1 else 'random symmetric', qF, rF, qBL, rBL, qPQ, qT, r_ann, r4B, counts_ok, r_span, d5_menu,
           {k: '%.3f' % v for k, v in d5_comp.items()}))
    rec['UF'] = dict(UFr)
    rec['UPQ'] = dict(UPr)
    rec['seconds'] = time.time() - t0
    return rec


# ==================================================================================================================
# 3. S1(h): charge tables
# ==================================================================================================================
def s1h_irrep_table(g):
    """(F, PQ, B-L, T3R, T3L) weights of the canonical block of every menu isotypic component of geometry g."""
    iso = g.menu_isotypic(log=say)
    qd = {k: np.real(np.diag(g.charges[k])) for k in ('F', 'PQ', 'BL', 'T3R', 'T3L')}
    rows = []
    for key, V in iso.items():
        X = g.from_coords(V.T)
        if X.ndim == 2:
            X = X[None]
        tot = float(np.sum(np.abs(X) ** 2))
        for bname, t, s in BLOCK_TYPES:
            rt = np.where(g.sector_mask(t))[0]
            cs = np.where(g.sector_mask(s))[0]
            Xb = X[:, rt[:, None], cs[None, :]]
            wgt = float(np.sum(np.abs(Xb) ** 2)) / tot
            if wgt < 1e-12:
                continue
            mx = float(np.max(np.abs(Xb)))
            nzm = np.any(np.abs(Xb) > 1e-10 * mx, axis=0)
            ri, ci = np.nonzero(nzm)
            vals = {q: sorted(set(float(v) for v in np.round(qd[q][rt[ri]] - qd[q][cs[ci]], 6))) for q in qd}
            rows.append(dict(irrep=irrep_info(key)[0], casimirs=key, dim=int(V.shape[1]), block=bname, weight=wgt,
                             **vals))
    return rows


def s1h_print_irrep_table(rows, name, nf):
    say('  S1(h) menu irreps, basis %s, N_f = %d (canonical block; weights of the nonzero entries):' % (name, nf))
    for r in rows:
        say('     %-9s dim %4d  %-11s weight %.3f  F %-8s PQ %-8s B-L %-38s T3R %-18s T3L %s'
            % (r['irrep'], r['dim'], r['block'], r['weight'], r['F'], r['PQ'], r['BL'], r['T3R'], r['T3L']))


D1_FIELD_CHARGES = {'F': dict(Phi=0, Sig=0, DR=-2, DL=-2, SR=-2, SL=-2, FL=1, FR=1),
                    'PQ': dict(Phi=-2, Sig=-2, DR=2, DL=-2, SR=2, SL=-2, FL=1, FR=-1)}
FIELD_SPEC = {'Phi': ('(1,2,2)', 'Dirac'), 'Sig': ('(15,2,2)', 'Dirac'), 'DR': ('(10,1,3)', 'Majorana-R'),
              'DL': ('(10,3,1)', 'Majorana-L'), 'SR': ('(6,1,1)', 'Majorana-R'), 'SL': ('(6,1,1)', 'Majorana-L')}


def s1h_field_charges(rows, g1):
    """U(1)_F and U(1)_PQ charges of the LR field model read off the menu table (block coordinates, D1); fermion
    spurions from the charges of the particle states pL, pR."""
    ch = {'F': {}, 'PQ': {}}
    notes = []
    look = {(r['irrep'], r['block']): r for r in rows}
    for f, (irr, blk) in FIELD_SPEC.items():
        r = look.get((irr, blk))
        for q in ('F', 'PQ'):
            if r is not None and len(r[q]) == 1:
                ch[q][f] = r[q][0]
            else:
                ch[q][f] = D1_FIELD_CHARGES[q][f]
                notes.append('%s %s charge not single-valued in the menu table: D1 value used' % (f, q))
    for f, sec in (('FL', 'pL'), ('FR', 'pR')):
        m = g1.sector_mask(sec)
        for q in ('F', 'PQ'):
            v = sorted(set(np.round(np.real(np.diag(g1.charges[q]))[m], 9)))
            ch[q][f] = float(v[0]) if len(v) == 1 else D1_FIELD_CHARGES[q][f]
    agree = all(abs(ch[q][f] - D1_FIELD_CHARGES[q][f]) < 1e-9 for q in ch for f in ch[q])
    say('  S1(h) field charges from the menu table (U(1)_F, U(1)_PQ): %s ; equal to the D1 block charges: %s %s'
        % ({f: (ch['F'][f], ch['PQ'][f]) for f in ch['F']}, agree, notes if notes else ''))
    return ch, agree, notes


# ---- the LR field model (S1(h), S2, S3(c)) ------------------------------------------------------------------------
FIELD_OF = dict(Phi='Phi', Sig='Sig', DR='DR', DL='DL', SR='SR', SL='SL', FL='FL', FL2='FL', FR='FR', FR2='FR')


def fm_zero():
    return dict(Phi=np.zeros((2, 2), complex), Sig=np.zeros((15, 2, 2), complex), DR=np.zeros((8, 8), complex),
                DL=np.zeros((8, 8), complex), SR=np.zeros((4, 4), complex), SL=np.zeros((4, 4), complex),
                FL=np.zeros((4, 2), complex), FL2=np.zeros((4, 2), complex), FR=np.zeros((4, 2), complex),
                FR2=np.zeros((4, 2), complex))


def rand_103(rng):
    return np.tensordot(cn(rng, 30), B103A, axes=1)


def rand_asym4(rng):
    A = cn(rng, (4, 4))
    return A - A.T


def fm_random(rng):
    c = fm_zero()
    c['Phi'] = cn(rng, (2, 2))
    c['Sig'] = cn(rng, (15, 2, 2))
    c['DR'] = rand_103(rng)
    c['DL'] = rand_103(rng)
    c['SR'] = rand_asym4(rng)
    c['SL'] = rand_asym4(rng)
    for k in ('FL', 'FL2', 'FR', 'FR2'):
        c[k] = cn(rng, (4, 2))
    return c


def fm_rand_gauge(rng):
    U4 = scipy.linalg.expm(1j * sum(rng.normal() * t for t in T4))
    UL = scipy.linalg.expm(1j * sum(rng.normal() * t for t in C.T2))
    UR = scipy.linalg.expm(1j * sum(rng.normal() * t for t in C.T2))
    return U4, UL, UR


def fm_gauge(c, U4, UL, UR):
    R4 = np.array([[2.0 * np.real(np.trace(T4[a] @ U4 @ T4[b] @ U4.conj().T)) for b in range(15)] for a in range(15)])
    d = {}
    d['Phi'] = UL @ c['Phi'] @ UR.conj().T
    d['Sig'] = np.einsum('ab,bij->aij', R4, np.matmul(np.matmul(UL[None], c['Sig']), UR.conj().T[None]))
    WR, WL = np.kron(U4, UR), np.kron(U4, UL)
    d['DR'] = WR @ c['DR'] @ WR.T
    d['DL'] = WL @ c['DL'] @ WL.T
    d['SR'] = U4 @ c['SR'] @ U4.T
    d['SL'] = U4 @ c['SL'] @ U4.T
    for k in ('FL', 'FL2'):
        d[k] = np.conj(U4) @ c[k] @ UL.T
    for k in ('FR', 'FR2'):
        d[k] = np.conj(U4) @ c[k] @ UR.T
    return d


BL_ANTI = np.array([-1 / 3, -1 / 3, -1 / 3, 1.0])


def fm_u1(c, kind, alpha, charges):
    """U(1) actions: 'F', 'PQ' rephase the fields by their charges; 'BL', 'T3R', 'T3L' are elements of G_PS."""
    if kind in ('F', 'PQ'):
        return {k: np.exp(1j * charges[kind][FIELD_OF[k]] * alpha) * v for k, v in c.items()}
    if kind == 'BL':
        return fm_gauge(c, np.diag(np.exp(1j * alpha * BL_ANTI)), I2C, I2C)
    t3 = np.diag(np.exp(1j * alpha * np.array([0.5, -0.5])))
    if kind == 'T3R':
        return fm_gauge(c, I4C, I2C, t3)
    if kind == 'T3L':
        return fm_gauge(c, I4C, t3, I2C)
    raise ValueError(kind)


def fm_parity(c):
    d = dict(c)
    d['Phi'] = c['Phi'].conj().T
    d['Sig'] = np.conj(np.swapaxes(c['Sig'], 1, 2))
    d['DR'], d['DL'] = c['DL'], c['DR']
    d['SR'], d['SL'] = c['SL'], c['SR']
    d['FL'], d['FR'] = c['FR'], c['FL']
    d['FL2'], d['FR2'] = c['FR2'], c['FL2']
    return d


def tilde2(P):
    """Phi~ = tau_2 Phi^* tau_2."""
    return TAU[1] @ np.conj(P) @ TAU[1]


def X_a(H):
    return np.array([np.trace(H.conj().T @ K @ H) for K in KT4])


def X_ak(H):
    return np.array([[np.trace(H.conj().T @ np.kron(t, tk) @ H) for tk in TAU] for t in T4])


def D_adj(H):
    """LR adjoint form sum_k Delta^k (x) tau^k = H (1 (x) eps^-1)."""
    return H @ np.kron(I4C, EPS2_INV)


def D_cart(H):
    """Cartesian components Delta^k (complex symmetric 4 x 4) of H = sum_k Delta^k (x) tau^k eps."""
    h = H.reshape(4, 2, 4, 2)
    return np.array([0.5 * np.einsum('ipjq,pq->ij', h, np.conj(sk)) for sk in S_TRIP])


def ferm_bil(psi, chi):
    B = np.einsum('ia,ab,jb->ij', psi, EPS2, chi)
    return B - B.T


def op_O0(c):
    return np.trace(tilde2(c['Phi']).conj().T @ c['Phi'])


def op_O1(c):
    Xa = X_a(c['DR'])
    return sum(np.trace(c['Phi'].conj().T @ c['Sig'][a]) * Xa[a] for a in range(15))


def op_O2(c):
    Xk = X_ak(c['DR'])
    return sum(np.trace(c['Phi'].conj().T @ c['Sig'][a] @ TAU[k]) * Xk[a, k] for a in range(15) for k in range(3))


def op_O3(c):
    return op_O0(c) * np.trace(c['DR'].conj().T @ c['DR'])


def _op_beta(which):
    def op(c):
        P = c['Phi']
        Pt = tilde2(P)
        A, B = {1: (P, P), 2: (Pt, P), 3: (P, Pt)}[which]
        return np.trace(np.kron(I4C, A) @ D_adj(c['DR']) @ np.kron(I4C, B.conj().T) @ D_adj(c['DL']).conj().T)
    return op


def op_ISS(c):
    return np.einsum('ijkl,ij,kl->', EPS4, c['SL'], c['SR'])


def op_IRR(c):
    return np.einsum('ijkl,ij,kl->', EPS4, c['SR'], c['SR'])


def op_ILL(c):
    return np.einsum('ijkl,ij,kl->', EPS4, c['SL'], c['SL'])


def op_YFV_R(c):
    """F-violating Yukawa S_R^dag (4,2,1)(4,2,1) = eps_ijkl conj(S_R)^ij B_L^kl (6 ~ 6bar)."""
    return np.einsum('ijkl,ij,kl->', EPS4, np.conj(c['SR']), ferm_bil(c['FL'], c['FL2']))


def op_YFV_L(c):
    return np.einsum('ijkl,ij,kl->', EPS4, np.conj(c['SL']), ferm_bil(c['FR'], c['FR2']))


def op_YFI_R(c):
    """F-invariant Yukawa S_R (4,1,2)(4,1,2)."""
    return np.sum(c['SR'] * ferm_bil(c['FR'], c['FR2']))


def op_YFI_L(c):
    return np.sum(c['SL'] * ferm_bil(c['FL'], c['FL2']))


def op_IMM(c):
    return C.imm(c['DR'])


def op_SLSR(c):
    return np.trace(c['SL'] @ c['SR'].conj().T)


def psym(op):
    """P-symmetrised form: the operator plus its P image."""
    return lambda c: op(c) + op(fm_parity(c))


FM_OPERATORS = (('I_SS = eps S_L S_R', op_ISS), ('I_RR = eps S_R S_R', op_IRR), ('I_LL = eps S_L S_L', op_ILL),
                ('S_R^dag (4,2,1)(4,2,1) [F-violating Yukawa]', op_YFV_R),
                ('S_L^dag (4,1,2)(4,1,2) [its P-image]', op_YFV_L),
                ('S_R (4,1,2)(4,1,2) [F-invariant Yukawa]', op_YFI_R),
                ('S_L (4,2,1)(4,2,1) [F-invariant Yukawa]', op_YFI_L), ('I_MM', op_IMM), ('S_L S_R^dag', op_SLSR),
                ('beta_1 Tr(Phi D_R Phi^dag D_L^dag)', _op_beta(1)), ('beta_2 Tr(Phi~ D_R Phi^dag D_L^dag)', _op_beta(2)),
                ('beta_3 Tr(Phi D_R Phi~^dag D_L^dag)', _op_beta(3)), ('O_0 = Tr(Phi~^dag Phi)', op_O0),
                ('O_1 = Tr2(Phi^dag Sigma^a) X^a_R', op_O1), ('O_2 = Tr2(Phi^dag Sigma^a tau^k) X^{a,k}_R', op_O2),
                ('O_3 = Tr(Phi~^dag Phi) Tr(D_R^dag D_R)', op_O3))


def fm_charge(op, c, kind, charges, alpha=ALPHA):
    v0 = op(c)
    v1 = op(fm_u1(c, kind, alpha, charges))
    return float(np.angle(v1 / v0) / alpha), v0, v1


def fm_gauge_residual(op, c, rng, n=N_GAUGE):
    v0 = op(c)
    return max(abs(op(fm_gauge(c, *fm_rand_gauge(rng))) - v0) for _ in range(n)) / abs(v0)


def dl_dr_components(c):
    """Delta_L^dag Delta_R components B[m, n] = Tr(Delta_L^(m) dag Delta_R^(n)) in spherical triplet bases."""
    def sph(Dk):
        return [(Dk[0] - 1j * Dk[1]) / SQ2, Dk[2], (Dk[0] + 1j * Dk[1]) / SQ2]
    L, R = sph(D_cart(c['DL'])), sph(D_cart(c['DR']))
    return np.array([[np.trace(L[m].conj().T @ R[n]) for n in range(3)] for m in range(3)])


def s1h_operator_table(charges, rng):
    c = fm_random(rng)
    rows = []
    say('  S1(h) operator charges (U(1)_F, U(1)_PQ from the field charges above; B-L, T3R as elements of G_PS):')
    for nm, op in FM_OPERATORS:
        q = {k: fm_charge(op, c, k, charges)[0] for k in ('F', 'PQ', 'BL', 'T3R')}
        gr = fm_gauge_residual(op, c, rng, 5)
        rows.append(dict(operator=nm, gauge_residual_5=gr, **q))
        say('     %-46s F %+8.4f  PQ %+8.4f  B-L %+8.4f  T3R %+8.4f   (G_PS invariance, 5 elements: %.1e)'
            % (nm, q['F'], q['PQ'], q['BL'], q['T3R'], gr))
    B0 = dl_dr_components(c)
    comp = {}
    for kind in ('F', 'PQ', 'BL', 'T3R', 'T3L'):
        B1 = dl_dr_components(fm_u1(c, kind, ALPHA, charges))
        comp[kind] = sorted(set(float(v) for v in np.round(np.angle(B1 / B0) / ALPHA, 6).ravel()))
    rows.append(dict(operator='Delta_L^dag Delta_R (a (1,3,3) tensor)', component_charges=comp))
    say('     %-46s component charges: F %s, PQ %s, B-L %s, T3R %s, T3L %s (an SU(2)_L x SU(2)_R (3,3) tensor: '
        'invariant only inside the beta-type quartics)' % ('Delta_L^dag Delta_R', comp['F'], comp['PQ'], comp['BL'],
                                                           comp['T3R'], comp['T3L']))
    return rows


# ==================================================================================================================
# 4. S1(i)
# ==================================================================================================================
def s1_i(bs, gs):
    hdr('S1(i) configuration-space covariance, N_f = 3, abstract CC basis (seed 20260928)')
    t0 = time.time()
    g3 = C.make_geometry('abstract', 3, log=say)
    main = C.s1i_main(g3, seed=C.SEED_S1I, kinds=('P', 'noP'), log=say)
    out = {}
    for kind in ('P', 'noP'):
        m = main[kind]
        d = m['datum']
        D, Q1, Q2 = d['D'], m['V1']['Q'], m['V2']['Q']
        crF = [C.covariance_residual(g3, D, Q2, g3.U_F(b)) for b in bs]
        crP = [C.covariance_residual(g3, D, Q2, g3.U_PQ(x)) for x in gs]
        # audit defect 1 (pre-run fix): the out-of-menu residuals count in the U_F residual, and the sec. 12 check that
        # V1, V2 lie in the menu (projection residual <= 1e-10) is enforced through the rank-rule 'decided' path.
        rF = max(max(c['residual'], c['dD_out_of_menu'], c['basis_out_of_menu']) for c in crF)
        rPmax, rPmin = max(c['residual'] for c in crP), min(c['residual'] for c in crP)
        decided = bool(m['decided'])
        if m['gen_residual'] > 1e-10:
            decided = False
            m['undecided_reasons'].append('generator projection residual %.1e > 1e-10 (sec. 12)' % m['gen_residual'])
        if not decided:
            pq = 'UNDECIDED'
        elif rPmax <= 1e-9:
            pq = 'PQ-CLOSED'
        elif rPmin > 1e-3:
            pq = 'PQ-OPEN'
        else:
            pq = 'UNDECIDED'
        sv1, sv2 = m['V1']['sv'], m['V2']['sv']
        r1, r2 = m['V1']['rank'], m['V2']['rank']
        say('  (%s) datum: rank(Y_u, Y_d) = %d, rank F = %d, singular values of F %s' %
            (kind, d['rank_YuYd'], d['rank_F'], np.round(d['sv_F'], 6)))
        say('  (%s) rank V1 = %d (gap %.3g; s around the cut %s), rank V2 = %d (gap %.3g; s %s), rank V2 + 500 = %d '
            '(gap %.3g); generator projection residual %.1e; rank rule %s %s'
            % (kind, r1, m['V1']['gap'], sv1[max(0, r1 - 2):r1 + 2], r2, m['V2']['gap'], sv2[max(0, r2 - 2):r2 + 2],
               m['V2ext']['rank'], m['V2ext']['gap'], m['gen_residual'], 'DECIDED' if decided else 'UNDECIDED',
               m['undecided_reasons']))
        for b, c in zip(bs, crF):
            say('  (%s) U_F(%.4f): residual %.3e (vector %.2e, principal angle %.2e; dD out of menu %.1e, basis out of '
                'menu %.1e) (tol 1e-9)' % (kind, b, c['residual'], c['vector'], c['subspace'], c['dD_out_of_menu'],
                                           c['basis_out_of_menu']))
        for x, c in zip(gs, crP):
            say('  (%s) U_PQ(%.4f): residual %.3e (vector %.2e, principal angle %.2e)' %
                (kind, x, c['residual'], c['vector'], c['subspace']))
        say('  (%s) PQ record: %s (largest PQ residual %.3e, smallest %.3e; CLOSED iff all <= 1e-9, OPEN iff all > 1e-3)'
            % (kind, pq, rPmax, rPmin))
        ps2 = ps_decomposition(g3, Q2, Q2, tag='V2 (%s)' % kind)
        ps1 = ps_decomposition(g3, Q1, Q2, tag='V1 (%s) inside V2' % kind)
        out[kind] = dict(rank_YuYd=d['rank_YuYd'], rank_F=d['rank_F'], sv_F=d['sv_F'], rank_V1=r1, rank_V2=r2,
                         rank_V2ext=m['V2ext']['rank'], gap_V1=m['V1']['gap'], gap_V2=m['V2']['gap'],
                         gap_V2ext=m['V2ext']['gap'], gen_residual=m['gen_residual'], decided=decided,
                         undecided_reasons=m['undecided_reasons'], UF_residual=rF,
                         UF_detail=[dict(b=float(b), **{k: v for k, v in c.items()}) for b, c in zip(bs, crF)],
                         PQ_residual_max=rPmax, PQ_residual_min=rPmin,
                         PQ_detail=[dict(g=float(x), **{k: v for k, v in c.items()}) for x, c in zip(gs, crP)],
                         PQ_record=pq, PS_V2=ps2, PS_V1=ps1, seconds=m['seconds'])
    out['seconds'] = time.time() - t0
    return out, g3


def s1i_controls(rng, gs, g3):
    """The controls inside S1(i): N_f = 1 colour-universal D_F with y_u != +-y_d (PQ-CLOSED), with y_u = y_d
    (PQ-OPEN); three families with Y_u = Y_d: V1 Dirac part = Y (x) H."""
    say('\n  S1(i) internal controls (colour-universal D_F, no (15,2,2) parts, nu_R Majorana line):')
    g1 = C.make_geometry('abstract', 1, log=say)
    while True:
        yu, yd = rng.uniform(0.2, 1.2, 2)
        if abs(yu - yd) > 0.05:
            break
    yeq, fM = rng.uniform(0.2, 1.2, 2)
    res = {}
    for tag, (a, b), expect in (('N_f = 1, y_u != +-y_d', (yu, yd), 'PQ-CLOSED'),
                                ('N_f = 1, y_u = y_d', (yeq, yeq), 'PQ-OPEN')):
        K = C.cc_dirac_block(np.array([[a]]), np.array([[b]]))
        D = C.cc_dirac_operator(g1, K=K, MR=fM * C.cc_majorana_block(np.eye(1)))
        sp = C.s1i_spaces(g1, D, rng, log=say, tag=tag)
        crs = [C.covariance_residual(g1, D, sp['V2']['Q'], g1.U_PQ(x)) for x in gs]
        rmax, rmin = max(c['residual'] for c in crs), min(c['residual'] for c in crs)
        lab = ('PQ-CLOSED' if rmax <= 1e-9 else ('PQ-OPEN' if rmin > 1e-3 else 'UNDECIDED')) \
            if (sp['decided'] and sp['gen_residual'] <= 1e-10) else 'UNDECIDED'   # audit defect 1
        ok = (lab == expect)
        res[tag] = dict(y_u=float(a), y_d=float(b), f=float(fM), rank_V1=sp['V1']['rank'], rank_V2=sp['V2']['rank'],
                        decided=sp['decided'], PQ_residual_max=rmax, PQ_residual_min=rmin, label=lab, expected=expect,
                        passed=ok)
        say('    %-24s y_u = %.4f, y_d = %.4f: U_PQ residual %.3e (max) / %.3e (min) -> %s (must be %s): %s'
            % (tag, a, b, rmax, rmin, lab, expect, 'PASS' if ok else 'FAIL'))
    Y = herm_of(cn(rng, (3, 3)))
    F = csym_of(cn(rng, (3, 3)))
    D = C.cc_dirac_operator(g3, K=C.cc_dirac_block(Y, Y), MR=C.cc_majorana_block(F))
    v1, r1 = g3.v1_coords(D)
    i1 = C.span_info(v1)
    X = g3.from_coords(i1['Q'].T)
    Bv = np.array([vec_c(g3.block(x, 'pR', 'pL')) for x in X]).T
    Qb = orth_cols(Bv)
    Qr = orth_cols(np.array([vec_c(np.kron(np.kron(np.eye(4), q), Y)) for q in C.QUAT_BASIS]).T)
    resid = max(C.principal_angle_residual(Qb, Qr), C.principal_angle_residual(Qr, Qb))
    ok3 = (Qb.shape[1] == Qr.shape[1] == 4) and resid <= S1_TOL['i']
    res['N_f = 3, Y_u = Y_d'] = dict(rank_V1=i1['rank'], gap_V1=i1['gap'], dim_dirac_part=int(Qb.shape[1]),
                                     dim_Y_x_H=int(Qr.shape[1]), principal_angle_residual=resid, passed=ok3)
    say('    N_f = 3, Y_u = Y_d = Y: rank V1 = %d (gap %.3g); V1 Dirac part dim %d, Y (x) H dim %d, principal-angle '
        'residual %.2e (tol 1e-9): %s' % (i1['rank'], i1['gap'], Qb.shape[1], Qr.shape[1], resid,
                                          'PASS' if ok3 else 'FAIL'))
    allok = all(v['passed'] for v in res.values())
    if not allok:
        say('    WARNING: an S1(i) internal control failed: rule-10 bug check required before the PQ record is used')
    res['all_passed'] = allok
    return res


def s1_label(per, s1i):
    """Sec. 3.1 S1 label (U_F only): HOLDS / UNDECIDED / FAILS."""
    items = []
    for (name, nf), r in per.items():
        for item, val in r['UF'].items():
            items.append(('%s N_f=%d (%s) U_F' % (name, nf, item), float(val), S1_TOL[item[0]]))
        for item, val in r['g']['residuals'].items():
            items.append(('%s N_f=%d (g) %s' % (name, nf, item), float(val), S1_TOL['g']))
    for kind in ('P', 'noP'):
        items.append(('(i) %s U_F' % kind, float(s1i[kind]['UF_residual']), S1_TOL['i']))
    st = [(nm, v, t, status_of(v, t)) for nm, v, t in items]
    flags = []
    for (name, nf), r in per.items():
        if not r['g']['counts_ok']:
            flags.append(('%s N_f=%d (g) state classes' % (name, nf), 'fail'))
        if 'lorentzian' in r and not r['lorentzian']['dim_ok']:
            flags.append(('%s N_f=%d (c) Lorentzian real dimension %d' % (name, nf,
                                                                          r['lorentzian']['checks']['real_dim']), 'fail'))
        if not r['generic']:
            flags.append(('%s N_f=%d (c) non-generic menu sample' % (name, nf), 'undecided'))
    for kind in ('P', 'noP'):
        if not s1i[kind]['decided']:
            flags.append(('(i) %s rank rule' % kind, 'undecided'))
    allst = [s for *_, s in st] + [s for _, s in flags]
    label = 'FAILS' if 'fail' in allst else ('UNDECIDED' if 'undecided' in allst else 'HOLDS')
    worst = max(st, key=lambda x: x[1] / x[2])
    return label, dict(n_items=len(items), worst_item=worst[0], worst_residual=worst[1], worst_tol=worst[2],
                       not_ok=[dict(item=nm, residual=v, tol=t, status=s) for nm, v, t, s in st if s != 'ok'],
                       flags=[dict(item=a, status=b) for a, b in flags])


def run_s1(ctx):
    hdr('S1 global symmetries (decides FORCED for A4): U_F and U_PQ in both bases, N_f = 1, 2, 3')
    t0 = time.time()
    rng = ctx.rng('S1')
    bs = rng.uniform(0, 2 * PI, 3)
    gs = rng.uniform(0, 2 * PI, 3)
    say('S1 phases: b = %s ; g = %s' % (np.round(bs, 6), np.round(gs, 6)))
    per = collections.OrderedDict()
    for name in BASES:
        for nf in NFS:
            g = C.make_geometry(name, nf, log=say)
            per[(name, nf)] = s1_geometry(g, rng, bs, gs)
    hdr('S1(h) charge tables')
    tables = {}
    for name in BASES:
        g2 = C.make_geometry(name, 2, log=say)
        tables[name] = s1h_irrep_table(g2)
        s1h_print_irrep_table(tables[name], name, 2)
    g1 = C.make_geometry('abstract', 1, log=say)
    charges, agree, notes = s1h_field_charges(tables['abstract'], g1)
    ch_fst, agree_fst, _ = s1h_field_charges(tables['fst'], C.make_geometry('fst', 1, log=say))
    op_rows = s1h_operator_table(charges, rng)
    s1i, g3 = s1_i(bs, gs)
    ctrl = s1i_controls(rng, gs, g3)
    if not ctrl['all_passed']:
        # audit defect 2 (pre-run fix): a failed internal control of S1(i) invalidates the PQ record
        for kind in ('P', 'noP'):
            s1i[kind]['PQ_record'] = 'UNDECIDED'
        say('  S1(i) internal control failed: both PQ records set to UNDECIDED (rule-10 bug check required)')
    if notes:
        # audit defect 7 (pre-run fix): no silent substitution of D1 charges
        say('  S1(h) charge table not single-valued (rule-10 bug check): S2 labels UNDECIDED, S3(c) NOT-CERTIFIED')
    label, why = s1_label(per, s1i)
    hdr('S1 label')
    for kind in ('P', 'noP'):
        say('  S1(i) (%s): U_F residual %.3e (tol 1e-9), rank rule %s; PQ record %s (max %.3e, min %.3e)'
            % (kind, s1i[kind]['UF_residual'], 'DECIDED' if s1i[kind]['decided'] else 'UNDECIDED',
               s1i[kind]['PQ_record'], s1i[kind]['PQ_residual_max'], s1i[kind]['PQ_residual_min']))
    say('  S1 = %s  [%d U_F / (g) residuals checked; worst relative to its tolerance: %s = %.2e (tol %.0e); not ok: %s; '
        'flags: %s]' % (label, why['n_items'], why['worst_item'], why['worst_residual'], why['worst_tol'],
                        why['not_ok'] if why['not_ok'] else 'none', why['flags'] if why['flags'] else 'none'))
    say('  PQ records (reported separately; they fix reading N\'s potential and A10, not A4): (P) %s [C0], (noP) %s '
        '[V-noP]' % (s1i['P']['PQ_record'], s1i['noP']['PQ_record']))
    say('  U_PQ residuals of (a)-(f), largest over bases and N_f: %s' %
        {it: '%.1e' % max(r['UPQ'].get(it, 0.0) for r in per.values()) for it in ('a', 'c', 'd', 'e', 'f')})
    rec = dict(phases=dict(b=bs, g=gs), per_geometry={'%s|%d' % k: v for k, v in per.items()},
               irrep_tables=tables, field_charges=charges, field_charges_agree_D1=agree,
               field_charges_fst=ch_fst, field_charges_fst_agree_D1=agree_fst, field_charge_notes=notes,
               operator_table=op_rows, S1i=s1i, S1i_controls=ctrl, label=label, label_basis=why,
               seconds=time.time() - t0)
    return dict(record=rec, label=label, charges=charges, pq_P=s1i['P']['PQ_record'], pq_noP=s1i['noP']['PQ_record'],
                gs=gs, bs=bs, charges_ok=not notes)


# ==================================================================================================================
# 5. S2: specificity of A4
# ==================================================================================================================
def asym_unit(i, j):
    A = np.zeros((4, 4), complex)
    A[i, j], A[j, i] = 1.0, -1.0
    return A / SQ2


def spinor(col, a):
    v = np.zeros((4, 2), complex)
    v[col, a] = 1.0
    return v


def comp_mix(fieldA, fieldB):
    """Diquark-leptoquark mixing entry: coefficient of s_A^{01} s_B^{23} (A, B in {SL, SR})."""
    def comp(fn):
        if fieldA != fieldB:
            c = fm_zero()
            c[fieldA] = asym_unit(0, 1)
            c[fieldB] = asym_unit(2, 3)
            return fn(c)
        cp, cm = fm_zero(), fm_zero()
        cp[fieldA] = asym_unit(0, 1) + asym_unit(2, 3)
        cm[fieldA] = asym_unit(0, 1) - asym_unit(2, 3)
        return (fn(cp) - fn(cm)) / 2.0
    return comp


def comp_yfi(fn):
    """S_R^{03} coupling to the leptoquark bilinear (4,1,2)^{quark 0} (4,1,2)^{lepton 3} (F-invariant Yukawa)."""
    c = fm_zero()
    c['SR'] = asym_unit(0, 3)
    c['FR'], c['FR2'] = spinor(0, 0), spinor(3, 1)
    return fn(c)


def comp_yfv(fn):
    """conj(S_R^{03}) coupling to the diquark bilinear (4,2,1)^{quark 1} (4,2,1)^{quark 2} (F-violating Yukawa)."""
    c = fm_zero()
    c['SR'] = asym_unit(0, 3)
    c['FL'], c['FL2'] = spinor(1, 0), spinor(2, 1)
    return fn(c)


def s2_eval(fn, q_exp, c, rng, charges, comp=None, check_P=False):
    v0 = fn(c)
    gres = max(abs(fn(fm_gauge(c, *fm_rand_gauge(rng))) - v0) for _ in range(N_GAUGE)) / abs(v0)
    v1 = fn(fm_u1(c, 'F', ALPHA, charges))
    q = float(np.angle(v1 / v0) / ALPHA)
    qres = max(abs(q - q_exp), float(abs(v1 - np.exp(1j * q_exp * ALPHA) * v0) / abs(v0)))
    out = dict(gauge_residual=float(gres), F_charge=q, F_expected=q_exp, F_residual=qres)
    if check_P:
        out['P_residual'] = float(abs(fn(fm_parity(c)) - v0) / abs(v0))
    if comp is not None:
        out['component'] = float(abs(comp(fn)))
    return out


def s2_status(res):
    """pass / zone (some residual or component in (1e-12, 1e-6]) / fail."""
    rs = [v for k, v in res.items() if k.endswith('residual')]
    cs = [v for k, v in res.items() if k.startswith('component')]
    if all(r <= S2_TOL for r in rs) and all(cv > S2_ZONE for cv in cs):
        return 'pass'
    if any(S2_TOL < r <= S2_ZONE for r in rs) or any(S2_TOL < cv <= S2_ZONE for cv in cs):
        return 'zone'
    return 'fail'


def s2_part_label(statuses):
    if 'pass' in statuses:
        return 'CONTRAST'
    if 'zone' in statuses:
        return 'UNDECIDED'
    return 'NO-CONTRAST'


def s2_f_charge(op, charges, rng=None, alpha=ALPHA):
    """The F-charge routine of S2 (usable by K13(b)): U(1)_F charge of op on a random field configuration."""
    rng = np.random.default_rng(20260928 + 15) if rng is None else rng
    c = fm_random(rng)
    return fm_charge(op, c, 'F', charges, alpha)[0]


def run_s2(ctx, charges, charges_ok=True):
    hdr('S2 specificity of A4: F-violating gauge invariants on the MENU-LR fields')
    t0 = time.time()
    rng = ctx.rng('S2')
    c = fm_random(rng)
    R = collections.OrderedDict()
    for nm, op, q, comp in (('I_SS', op_ISS, -4, comp_mix('SL', 'SR')), ('I_RR', op_IRR, -4, comp_mix('SR', 'SR')),
                            ('I_LL', op_ILL, -4, comp_mix('SL', 'SL'))):
        plain = s2_eval(op, q, c, rng, charges, comp)
        sym = s2_eval(psym(op), q, c, rng, charges, comp, check_P=True)
        R[nm] = dict(plain=plain, psym=sym, status_plain=s2_status(plain), status_psym=s2_status(sym))
    yv = s2_eval(op_YFV_R, 4, c, rng, charges, comp_yfv)
    yi = s2_eval(op_YFI_R, 0, c, rng, charges, comp_yfi)
    yvs = s2_eval(psym(op_YFV_R), 4, c, rng, charges, comp_yfv, check_P=True)
    yis = s2_eval(psym(op_YFI_R), 0, c, rng, charges, comp_yfi, check_P=True)
    yvl = s2_eval(op_YFV_L, 4, c, rng, charges)
    plain = dict(gauge_residual=max(yv['gauge_residual'], yi['gauge_residual']),
                 F_residual=max(yv['F_residual'], yi['F_residual']),
                 component=abs(yv['component'] * yi['component']))
    sym = dict(gauge_residual=max(yvs['gauge_residual'], yis['gauge_residual']),
               F_residual=max(yvs['F_residual'], yis['F_residual']),
               P_residual=max(yvs['P_residual'], yis['P_residual']),
               component=abs(yvs['component'] * yis['component']))
    R['Yukawa route'] = dict(F_violating=yv, F_invariant=yi, F_violating_psym=yvs, F_invariant_psym=yis,
                             P_image_S_L=yvl, plain=plain, psym=sym, status_plain=s2_status(plain),
                             status_psym=s2_status(sym))
    imm_coef = C.imm_vertex_coefficient()
    im = s2_eval(op_IMM, -8, c, rng, charges)
    im['component'] = float(imm_coef)
    R['I_MM'] = dict(plain=im, status_plain=s2_status(im))
    ctrl = s2_eval(op_SLSR, 0, c, rng, charges)
    ctrl_ok = ctrl['F_residual'] <= S2_TOL and ctrl['gauge_residual'] <= S2_TOL
    for nm, r in R.items():
        p = r['plain']
        if nm == 'Yukawa route':
            say('  %-12s plain: G_PS invariance %.1e (both Yukawas), F residual %.1e (charges +4 and 0), B-violating '
                'component (product of the two couplings) %.6f -> %s' % (nm, p['gauge_residual'], p['F_residual'],
                                                                         p['component'], r['status_plain']))
        else:
            say('  %-12s plain: G_PS invariance %.1e, F charge %+.12f (expected %+d; residual %.1e), B-violating '
                'component %.6f -> %s' % (nm, p['gauge_residual'], p['F_charge'], p['F_expected'], p['F_residual'],
                                          p['component'], r['status_plain']))
        if 'psym' in r:
            s = r['psym']
            say('  %-12s P-symmetrised (O + P(O)): G_PS %.1e, F residual %.1e, P-invariance %.1e, component %.6f -> %s'
                % ('', s['gauge_residual'], s['F_residual'], s['P_residual'], s['component'], r['status_psym']))
    yr = R['Yukawa route']
    say('  Yukawa route detail: F-violating S_R^dag(4,2,1)(4,2,1) F %+.6f, coupling of conj(S_R^03) to (4,2,1)^1(4,2,1)^2 '
        '%.6f; F-invariant S_R(4,1,2)(4,1,2) F %+.6f, coupling of S_R^03 to (4,1,2)^0(4,1,2)^3 %.6f; P-image '
        'S_L^dag(4,1,2)(4,1,2) F %+.6f (G_PS %.1e)' % (yr['F_violating']['F_charge'], yr['F_violating']['component'],
                                                      yr['F_invariant']['F_charge'], yr['F_invariant']['component'],
                                                      yr['P_image_S_L']['F_charge'], yr['P_image_S_L']['gauge_residual']))
    say('  control S_L S_R^dag: F charge %+.2e (residual %.1e, G_PS %.1e) -> %s' %
        (ctrl['F_charge'], ctrl['F_residual'], ctrl['gauge_residual'], 'PASS' if ctrl_ok else 'FAIL'))
    # I_MM on the Segre cone (V-M1 reading)
    vals_cone, vals_gen = [], []
    for _ in range(20):
        z = np.kron(cn(rng, 4), cn(rng, 2))
        Hc = np.outer(z, z)
        vals_cone.append(abs(C.imm(Hc)) / nrm(Hc) ** 4)
        Hg = rand_103(rng)
        vals_gen.append(abs(C.imm(Hg)) / nrm(Hg) ** 4)
    cone_rel = max(vals_cone) / float(np.median(vals_gen))
    say('  I_MM on the D5-hard field space (Segre cone H = z z^T, z = c (x) r; 20 points): max |I_MM|/|H|^4 over median '
        '|I_MM|/|H|^4 on generic (10,3) elements = %.1e' % cone_rel)

    def C0_ok(r):
        return 'pass' if (r['status_plain'] == 'pass' and r['status_psym'] == 'pass') else \
            ('zone' if 'zone' in (r['status_plain'], r['status_psym']) else 'fail')
    A4p_C0 = s2_part_label([C0_ok(R[k]) for k in ('I_SS', 'I_RR', 'I_LL', 'Yukawa route')])
    A4n_C0 = s2_part_label([R['I_MM']['status_plain']])
    A4p_noP = s2_part_label([R[k]['status_plain'] for k in ('I_RR', 'Yukawa route')])
    A4n_M1 = 'NO-CONTRAST' if cone_rel <= S2_TOL else A4n_C0
    labels = collections.OrderedDict()
    labels['C0'] = dict(A4p=A4p_C0, A4n=A4n_C0, routes_A4p=['I_SS', 'I_RR', 'I_LL', 'Yukawa route'],
                        note='P adopted: each Delta B = 1 route must pass in P-symmetrised form')
    labels['V-noP'] = dict(A4p=A4p_noP, A4n=A4n_C0, routes_A4p=['I_RR', 'Yukawa route'], note='no S_L, no P')
    labels['V-M3'] = dict(A4p=A4p_C0, A4n='NO-CONTRAST', note='no Delta: A4n has no renormalisable mediator')
    labels['V-M1'] = dict(A4p=A4p_C0, A4n=A4n_M1, A4n_linear_Delta=A4n_C0,
                          note='IMPLEMENTATION CHOICE: I_MM restricted to the D5-hard field space (max rel %.1e)'
                          % cone_rel)
    for v in ('V-K', 'V-MIN', 'V-mu', 'V-GF', 'V-FL'):
        labels[v] = dict(A4p=A4p_C0, A4n=A4n_C0, note='C0 field content and parity')
    if not (ctrl_ok and charges_ok):
        # audit defects 2 and 7 (pre-run fix): a failed S2 control, or charges not read from the U(1)_F action,
        # make every S2 label UNDECIDED
        for l in labels.values():
            l['A4p'] = l['A4n'] = 'UNDECIDED'
        say('  S2 control failed or S1(h) charges not single-valued: every S2 label set to UNDECIDED (rule-10 bug '
            'check required)')
    for v, l in labels.items():
        say('  S2 %-6s A4p %-12s A4n %-12s (%s)' % (v, l['A4p'], l['A4n'], l['note']))
    rec = dict(routes=R, control_SLSR=dict(ctrl, passed=ctrl_ok), imm_cone_relative=cone_rel, labels=labels,
               seconds=time.time() - t0)
    return rec


# ==================================================================================================================
# 6. S3
# ==================================================================================================================
def s3a(gs):
    hdr('S3(a) parity P = Gamma6 Gamma7 Gamma8 (fst_check2 basis, N_f = 3; abstract basis recorded)')
    out = {}
    for name in ('fst', 'abstract'):
        t0 = time.time()
        g = C.make_geometry(name, 3, log=say)
        P = g.P
        Pinv = np.linalg.inv(P)
        r = collections.OrderedDict()
        r['[P, J]'] = nrm(P @ g.C - g.C @ np.conj(P)) / nrm(P @ g.C)
        r['P gamma_F P^-1 + gamma_F'] = nrm(P @ g.gamma @ Pinv + g.gamma) / nrm(g.gamma)
        r['[P, chi_+]'] = nrm(P @ g.chi_p - g.chi_p @ P) / nrm(g.chi_p)
        r['P U_PQ(g) P^-1 - U_PQ(-g)'] = max(nrm(P @ g.U_PQ(x) @ Pinv - g.U_PQ(-x)) / math.sqrt(g.n) for x in gs)
        dim = g.dim
        res, rows = 0.0, []
        for k0 in range(0, dim, 96):
            m = min(96, dim - k0)
            Z = np.zeros((m, dim))
            Z[np.arange(m), np.arange(k0, k0 + m)] = 1.0
            Y = P @ g.from_coords(Z) @ Pinv
            res = max(res, float(np.max(g.menu_residual(Y))))
            rows.append(g.coords(Y))
        smin = float(np.linalg.svd(np.vstack(rows), compute_uv=False).min())
        r['P maps the menu into itself (largest out-of-menu residual)'] = res
        unit = nrm(P @ P.conj().T - np.eye(g.n)) / math.sqrt(g.n)
        ok = all(v <= S3_TOL for v in r.values()) and abs(smin - 1.0) <= 1e-9
        out[name] = dict(residuals=dict(r), onto_smallest_singular_value=smin, P_unitarity=unit, label=(
            'HOLDS' if ok else 'FAILS'), seconds=time.time() - t0)
        say('  %-8s %s; onto: smallest singular value of the image basis %.12f; ||P P^dag - 1|| %.1e -> %s'
            % (name, {k: '%.1e' % v for k, v in r.items()}, smin, unit, out[name]['label']))
    return dict(bases=out, label=out['fst']['label'])


def s3b(rng):
    hdr('S3(b) P-invariant D_F <=> Hermitian Dirac family matrices and equal L/R Majorana matrices (abstract, N_f = 3)')
    g = C.make_geometry('abstract', 3, log=say)
    P = g.P
    Pinv = np.linalg.inv(P)
    Ys = [herm_of(cn(rng, (3, 3))) for _ in range(4)]
    F = csym_of(cn(rng, (3, 3)))
    Dh = C.cc_dirac_operator(g, K=C.cc_dirac_block(*Ys), MR=C.cc_majorana_block(F), ML=C.cc_majorana_block(F))
    r_inv = nrm(P @ Dh @ Pinv - Dh) / nrm(Dh)
    Yg = [cn(rng, (3, 3)) for _ in range(4)]
    F1, F2 = csym_of(cn(rng, (3, 3))), csym_of(cn(rng, (3, 3)))
    Dg = C.cc_dirac_operator(g, K=C.cc_dirac_block(*Yg), MR=C.cc_majorana_block(F1), ML=C.cc_majorana_block(F2))
    DP = P @ Dg @ Pinv
    r_K = nrm(g.block(DP, 'pR', 'pL') - g.block(Dg, 'pL', 'pR')) / nrm(g.block(Dg, 'pL', 'pR'))
    r_ML = nrm(g.block(DP, 'aL', 'pL') - g.block(Dg, 'aR', 'pR')) / nrm(g.block(Dg, 'aR', 'pR'))
    r_MR = nrm(g.block(DP, 'aR', 'pR') - g.block(Dg, 'aL', 'pL')) / nrm(g.block(Dg, 'aL', 'pL'))
    Dn1 = C.cc_dirac_operator(g, K=C.cc_dirac_block(*Yg), MR=C.cc_majorana_block(F), ML=C.cc_majorana_block(F))
    Dn2 = C.cc_dirac_operator(g, K=C.cc_dirac_block(*Ys), MR=C.cc_majorana_block(F1), ML=C.cc_majorana_block(F2))
    n1 = nrm(P @ Dn1 @ Pinv - Dn1) / nrm(Dn1)
    n2 = nrm(P @ Dn2 @ Pinv - Dn2) / nrm(Dn2)
    ok = max(r_inv, r_K, r_ML, r_MR) <= S3_TOL and min(n1, n2) > 1e-3
    say('  Hermitian Y (Y_u, Y_d, Y15u, Y15d) and M_L = M_R: ||P D P^-1 - D|| / ||D|| = %.1e' % r_inv)
    say('  general D: Dirac block of P D P^-1 = K^dag (%.1e), Majorana-L of P D P^-1 = M_R (%.1e), Majorana-R = M_L '
        '(%.1e)' % (r_K, r_ML, r_MR))
    say('  negative controls: non-Hermitian Y with M_L = M_R %.3f ; Hermitian Y with M_L != M_R %.3f (must be > 1e-3)'
        % (n1, n2))
    lab = 'HOLDS' if ok else 'FAILS'
    say('  S3(b) = %s' % lab)
    return dict(r_invariant=r_inv, r_K_dag=r_K, r_ML=r_ML, r_MR=r_MR, neg_nonhermitian=n1, neg_ML_ne_MR=n2, label=lab)


def doublet_config(Hd, w=1.0):
    """LR field configuration with the four colour-singlet doublets Hd (4 x 2) and the D5 vev of Delta_R."""
    c = fm_zero()
    inv = np.linalg.inv(EPS2)                    # i sigma_2 = EPS2
    c['Phi'] = np.column_stack([np.conj(inv @ Hd[0]), Hd[1]])
    c['Sig'][14] = np.column_stack([np.conj(inv @ Hd[2]), Hd[3]])
    c['DR'] = (w / SQ2) * np.kron(E33, E_DN)
    return c


def bilinear_matrix(op, rng):
    """O = sum_ab B_ab H_a^dag H_b at the D5 vev (polarisation with H_a = x_a u), checked on a random doublet set."""
    u = cn(rng, 2)
    u /= np.linalg.norm(u)
    E = np.eye(4)
    f = lambda x: op(doublet_config(np.outer(x, u)))   # noqa: E731
    B = np.zeros((4, 4), complex)
    for a in range(4):
        B[a, a] = f(E[a])
    for a in range(4):
        for b in range(a + 1, 4):
            s = f(E[a] + E[b]) - B[a, a] - B[b, b]
            t = f(E[a] + 1j * E[b]) - B[a, a] - B[b, b]
            B[a, b], B[b, a] = (s - 1j * t) / 2, (s + 1j * t) / 2
    Hd = cn(rng, (4, 2))
    v = op(doublet_config(Hd))
    pred = sum(B[a, b] * np.vdot(Hd[a], Hd[b]) for a in range(4) for b in range(4))
    return B, float(abs(v - pred) / max(abs(v), 1e-300))


def s3c(rng, charges, charges_ok=True):
    hdr('S3(c) operator certification: O_0 = Tr(Phi~^dag Phi), O_1, O_2 (Phi-Sigma with X_R), O_3')
    ops = collections.OrderedDict((('O_0', op_O0), ('O_1', op_O1), ('O_2', op_O2), ('O_3', op_O3)))
    pq_abs = dict(O_0=4, O_1=0, O_2=0, O_3=4)
    c = fm_random(rng)
    rec = collections.OrderedDict()
    for nm, op in ops.items():
        v0 = op(c)
        gres = fm_gauge_residual(op, c, rng)
        qF, _, vF = fm_charge(op, c, 'F', charges)
        rF = max(abs(qF), float(abs(vF - v0) / abs(v0)))
        qP, _, vP = fm_charge(op, c, 'PQ', charges)
        qexp = math.copysign(pq_abs[nm], qP) if pq_abs[nm] else 0.0
        rP = max(abs(abs(qP) - pq_abs[nm]), float(abs(vP - np.exp(1j * qexp * ALPHA) * v0) / abs(v0)))
        hermitian = float(abs(v0 - np.conj(v0)) / abs(v0))
        vPar = op(fm_parity(c))
        selfconj = float(abs(vPar - np.conj(v0)) / abs(v0))
        c2 = dict(c)
        c2['DR'] = rand_103(rng)
        c3 = dict(c)
        c3['DL'] = rand_103(rng)
        dR = float(abs(op(fm_parity(c2)) - vPar) / abs(vPar))
        dL = float(abs(op(fm_parity(c3)) - vPar) / abs(vPar))
        B, bres = bilinear_matrix(op, rng)
        Bm = np.abs(B) + np.abs(B.T)
        scale = float(np.max(Bm))
        fills = sorted({(min(a, b) + 1, max(a, b) + 1) for a in range(4) for b in range(4)
                        if Bm[a, b] > 1e-12 * max(scale, 1e-300)})
        rec[nm] = dict(value=v0, G_PS_residual=gres, F_charge=qF, F_residual=rF, PQ_charge=qP, PQ_residual=rP,
                       real_valued_residual=hermitian, P_self_conjugate_residual=selfconj,
                       P_image_dependence_on_DR=dR, P_image_dependence_on_DL=dL, B=B, B_check_residual=bres,
                       B_scale=scale, fills=fills)
        say('  %s: G_PS %.1e; F %+.2e (res %.1e); PQ %+.6f (|q| must be %d; res %.1e); P-image = own conjugate: %.1e; '
            'P-image depends on Delta_R %.1e, on Delta_L %.3f; real-valued residual %.3f'
            % (nm, gres, qF, rF, qP, pq_abs[nm], rP, selfconj, dR, dL, hermitian))
        say('       at the D5 vev: O = sum B_ab H_a^dag H_b (check %.1e), filled entries %s, B =\n%s'
            % (bres, fills, np.array2string(np.round(B, 6), prefix='         ')))
    chk = collections.OrderedDict()
    for nm in ops:
        r = rec[nm]
        chk['%s G_PS' % nm] = r['G_PS_residual'] <= S3_TOL
        chk['%s U(1)_F neutral' % nm] = r['F_residual'] <= S3_TOL
        chk['%s |PQ| = %d' % (nm, pq_abs[nm])] = r['PQ_residual'] <= S3_TOL
    chk['P maps O_0 to its own conjugate'] = rec['O_0']['P_self_conjugate_residual'] <= S3_TOL
    for nm in ('O_1', 'O_2', 'O_3'):
        chk['P maps %s to an operator with Delta_L, not Delta_R' % nm] = \
            rec[nm]['P_image_dependence_on_DR'] <= S3_TOL and rec[nm]['P_image_dependence_on_DL'] > 1e-6
    B1, B2 = rec['O_1']['B'], rec['O_2']['B']
    sv = np.linalg.svd(np.array([vec_c(B1), vec_c(B2)]), compute_uv=False)
    indep = float(sv[-1] / sv[0]) if sv[0] > 0 else 0.0
    for nm in ('O_1', 'O_2'):
        chk['%s nonzero at the vev' % nm] = rec[nm]['B_scale'] > 1e-6
        chk['%s support on (1,3) and (2,4)' % nm] = rec[nm]['fills'] == [(1, 3), (2, 4)]
        chk['%s bilinear form check' % nm] = rec[nm]['B_check_residual'] <= S3_TOL
    chk['O_1, O_2 linearly independent'] = indep > 1e-6
    certified = all(chk.values())
    label = 'STRUCTURE-CERTIFIED' if (certified and charges_ok) else 'NOT-CERTIFIED'   # audit defect 7
    say('  checks: %s' % {k: v for k, v in chk.items()})
    say('  O_1, O_2 independence: smallest/largest singular value of (vec B_1, vec B_2) = %.3f' % indep)
    # parametrisation of S3(d) (PQ-CLOSED and V-PQ): (1,2) from the soft O_0, (1,3), (2,4) from O_1, O_2
    cert_op = {nm: (rec[nm]['G_PS_residual'] <= S3_TOL and rec[nm]['F_residual'] <= S3_TOL) for nm in ops}
    real_op = {nm: (rec[nm]['P_self_conjugate_residual'] <= S3_TOL or rec[nm]['real_valued_residual'] <= S3_TOL)
               for nm in ops}
    fillers = {e: [nm for nm in ('O_0', 'O_1', 'O_2') if cert_op[nm] and e in rec[nm]['fills']]
               for e in ((1, 2), (1, 3), (2, 4))}
    real12 = all(real_op[nm] for nm in fillers[(1, 2)]) if fillers[(1, 2)] else True
    struct = C.s3d_struct_from_s3c(real12=real12, fill13=bool(fillers[(1, 3)]), fill24=bool(fillers[(2, 4)]),
                                   real13=all(real_op[nm] for nm in fillers[(1, 3)]),
                                   real24=all(real_op[nm] for nm in fillers[(2, 4)]),
                                   label='PQ-CLOSED / V-PQ parametrisation from S3(c)')
    if not fillers[(1, 2)]:
        struct['e12'] = 'zero'
    say('  S3(c) = %s ; S3(d) parametrisation: (1,2) %s [fillers %s], (1,3) %s [%s], (2,4) %s [%s]'
        % (label, struct['e12'], fillers[(1, 2)], struct['e13'], fillers[(1, 3)], struct['e24'], fillers[(2, 4)]))
    return dict(operators=rec, checks=chk, independence=indep, label=label, struct=struct,
                fillers={'%d%d' % e: v for e, v in fillers.items()})


def s3d(struct, pq_P):
    hdr('S3(d) tree-level theta-bar in the light-doublet reduction (2000 samples, seed 20260928 + 3)')
    runs = collections.OrderedDict()
    main = C.s3d_run(struct, C.make_rng(seed=C.SEED_S3D, log=say), 2000, log=say)
    runs['V-PQ'] = main
    if pq_P == 'PQ-CLOSED':
        runs['C0'] = main
        say('  S1(i) (P) is PQ-CLOSED: S3(d) runs in C0 (the same computation as under V-PQ)')
    else:
        say('  S1(i) (P) is %s: S3(d) does not run in C0 (OD5); A10 is NOT FORCED by the D3 argument with S1(i) as its '
            'check' % pq_P)
    rec = collections.OrderedDict()
    # audit defect 12 (pre-run fix): the two recorded variants are derived from the S3(c) structure
    rh = dict(struct, e13=('real' if struct['e13'] != 'zero' else 'zero'),
              e24=('real' if struct['e24'] != 'zero' else 'zero'), label='real by hand')
    sd = dict(struct, e13='zero', e24='zero', label='Sigma decoupled')
    for nm, st in (('real by hand', rh), ('Sigma decoupled', sd)):
        rec[nm] = C.s3d_run(st, C.make_rng(seed=C.SEED_S3D, log=say), 2000, log=say)

    def summ(r):
        return {k: r[k] for k in ('label', 'n', 'd_max', 'd_median', 'd_quantiles', 'frac_gt_1e6', 'frac_gt_1e3',
                                  'frac_gt_1e10', 'frac_at_pi', 'max_null_residual', 'redraws', 'redraw_total',
                                  'struct', 'seconds')}
    lab_VPQ = main['label']
    lab_C0 = main['label'] if pq_P == 'PQ-CLOSED' else 'NOT RUN'
    if pq_P == 'PQ-OPEN':
        a10 = 'no (PQ-OPEN: NOT FORCED by the D3 argument, S1(i) its check)'
    elif pq_P == 'PQ-CLOSED':
        a10 = {'HOLDS': 'yes', 'FAILS': 'no', 'UNDECIDED': 'UNDECIDED'}[lab_C0]
    else:
        a10 = 'UNDECIDED (S1(i) PQ record UNDECIDED; S3(d) not run in C0)'
    say('  S3(d): C0 %s ; V-PQ %s (median d %.3e, fraction d > 1e-6 %.4f, at pi %.3f) ; recorded: real by hand %s '
        '(max d %.1e), Sigma decoupled %s (max d %.1e) ; A10 FORCED in C0: %s'
        % (lab_C0, lab_VPQ, main['d_median'], main['frac_gt_1e6'], main['frac_at_pi'], rec['real by hand']['label'],
           rec['real by hand']['d_max'], rec['Sigma decoupled']['label'], rec['Sigma decoupled']['d_max'], a10))
    return dict(label_C0=lab_C0, label_VPQ=lab_VPQ, A10_forced_C0=a10, VPQ=summ(main),
                d_distribution_VPQ=main['d'], recorded={k: summ(v) for k, v in rec.items()})


# ==================================================================================================================
# 7. S4 heavy vectors
# ==================================================================================================================
def run_s4(ctx):
    hdr('S4 heavy vectors: explicit 21 generators on the M2 ((10,3) of Sym^2 C^8) and M3 (C^4 (x) C^2) carriers')
    traj = C.SMTraj(loops=2)
    pr = C.parity_root(traj)
    lr = C.read_lr_record()
    out = collections.OrderedDict()
    ok = True
    for tag, (g4, gL, gR, mR) in (('primary parity root', (pr['g4'], pr['gL'], pr['gR'], pr['mR'])),
                                  ('jl_fits LR|central (recorded)', (lr['g4'], lr['gL'], lr['gR'], lr['mR']))):
        r = g4 / gR
        for carrier, zexp, cW in (('M2', math.sqrt(2 + 3 * r * r), 1 / SQ2), ('M3', math.sqrt(1 + 1.5 * r * r), 0.5)):
            w = C.carrier_w(mR, gR, carrier)
            hv = C.heavy_vectors(carrier, g4, gL, gR, w)
            ve = C.heavy_vectors_vs_engine(carrier, g4, gL, gR, mR)
            chk = dict(counts=(hv['n_massless'] == 12 and hv['n_massive'] == 9
                               and hv['counts'] == {'W_R': 2, 'X': 6, 'Zp': 1}),
                       M_WR=abs(hv['M_WR'] / (gR * w * cW) - 1.0), ratio_X=abs(hv['ratio_X_WR'] / r - 1.0),
                       ratio_Zp=abs(hv['ratio_Zp_WR'] / zexp - 1.0), engine=ve['max_rel'],
                       spreads=max(hv['spread_W_R'], hv['spread_X'], hv['spread_Zp']) / hv['M_Zp'])
            good = chk['counts'] and max(chk['M_WR'], chk['ratio_X'], chk['ratio_Zp'], chk['engine'],
                                         chk['spreads']) <= 1e-9
            if tag.startswith('primary'):
                ok &= good
            out['%s|%s' % (tag, carrier)] = dict(g4=g4, gL=gL, gR=gR, mR=mR, w=w, M_WR=hv['M_WR'], M_X=hv['M_X'],
                                                  M_Zp=hv['M_Zp'], ratio_X_WR=hv['ratio_X_WR'],
                                                  ratio_Zp_WR=hv['ratio_Zp_WR'], expected_Zp_WR=zexp,
                                                  n_massless=hv['n_massless'], n_massive=hv['n_massive'],
                                                  counts=hv['counts'], checks=chk, ok=good)
            say('  %-30s %s: m_R %.5e, w %.5e GeV; %d massless, %d massive %s; M_WR %.5e, M_X %.5e, M_Z\' %.5e GeV; '
                'M_X/M_WR %.5f (g4/gR %.5f), M_Z\'/M_WR %.5f (expected %.5f); engine rel %.1e -> %s'
                % (tag, carrier, mR, w, hv['n_massless'], hv['n_massive'], hv['counts'], hv['M_WR'], hv['M_X'],
                   hv['M_Zp'], hv['ratio_X_WR'], r, hv['ratio_Zp_WR'], zexp, ve['max_rel'], 'ok' if good else 'CHECK'))
        s2w = C.sin2w_mR(g4, gL, gR)
        out['%s|sin2w' % tag] = s2w
        say('  %-30s sin^2 theta_W(m_R) = %.5f (massless U(1)_Y: 1/gY^2 = 1/gR^2 + (2/3)/g4^2)' % (tag, s2w))
    lab = 'RECORDED' if ok else 'CHECK-FAILED'
    say('  S4 = %s (A5: PS-GENERIC)' % lab)
    return dict(results=out, parity_root=C.point_summary({k: v for k, v in pr.items()}), label=lab)


# ==================================================================================================================
# 8. S5 heavy scalars (theory_scalars conventions: C^8 = C^4 (x) C^2_R, index 2 i + a, H -> U H U^T)
# ==================================================================================================================
def ts_quartic_patterns():
    """theory_scalars.quartic_patterns (verbatim)."""
    pats = []
    for p4 in itertools.permutations('ABCD'):
        for p2 in itertools.permutations('pqrs'):
            s = 'ApBq,CrDs,%s%s%s%s,%s%s%s%s->' % (p4[0], p2[0], p4[1], p2[1], p4[2], p2[2], p4[3], p2[3])
            pats.append(s)
    return pats


def ts_eval_pattern(s, h):
    """theory_scalars.eval_pattern (verbatim)."""
    return np.einsum(s, h, h, h.conj(), h.conj(), optimize=True)


def _batch_pattern(s):
    lhs = s.split('->')[0].split(',')
    return ','.join('z' + o for o in lhs) + '->z'


_PATHS = {}


def _eval_pattern_batch(s, h):
    bs = _batch_pattern(s)
    hc = np.conj(h)
    key = (bs, h.shape[0])
    if key not in _PATHS:
        _PATHS[key] = np.einsum_path(bs, h, h, hc, hc, optimize='optimal')[0]
    return np.einsum(bs, h, h, hc, hc, optimize=_PATHS[key])


def ts_independent_invariants(basis, rng, nsamp=40):
    """theory_scalars.independent_invariants (verbatim algorithm; the 40 sample values of each pattern are computed
    in one batched einsum; the samples are drawn in the verbatim order)."""
    pats = ts_quartic_patterns()
    samples = []
    for _ in range(nsamp):
        c = rng.normal(size=len(basis)) + 1j * rng.normal(size=len(basis))
        H = sum(ck * Bk for ck, Bk in zip(c, basis))
        samples.append(H.reshape(4, 2, 4, 2))
    hs = np.array(samples)
    rows, keep = [], []
    for s in pats:
        vals = _eval_pattern_batch(s, hs)
        for part, v in (('re', vals.real), ('im', vals.imag)):
            if np.linalg.norm(v) < 1e-9:
                continue
            cand = rows + [v]
            if np.linalg.matrix_rank(np.array(cand), tol=1e-8 * max(1, np.abs(np.array(cand)).max())) > len(rows):
                rows.append(v)
                keep.append((s, part))
    return keep


def ts_labels_for(basis, which):
    """theory_scalars.labels_for (verbatim)."""
    labs = []
    for B in basis:
        idx = np.argwhere(np.abs(B) > 1e-12)
        (r, c) = idx[0]
        i, a, j, b = r // 2, r % 2, c // 2, c % 2
        t3 = (0.5 if a == 0 else -0.5) + (0.5 if b == 0 else -0.5)
        bl = (1 / 3 if i < 3 else -1.0) + (1 / 3 if j < 3 else -1.0)
        Y = t3 + bl / 2
        nq = int(i < 3) + int(j < 3)
        cls = {2: 'col2', 1: 'col1', 0: 'col0'}[nq]
        labs.append((which, cls, round(Y * 3) / 3))
    return labs


TS_NAMES = {('col2', 4 / 3): 'sextet Y=4/3', ('col2', 1 / 3): 'sextet/antitriplet Y=1/3', ('col2', -2 / 3): 'sextet Y=-2/3',
            ('col1', 2 / 3): 'triplet Y=2/3', ('col1', -1 / 3): 'triplet Y=-1/3', ('col1', -4 / 3): 'triplet Y=-4/3',
            ('col0', 0.0): 'singlet Y=0', ('col0', -1.0): 'singlet Y=-1', ('col0', -2.0): 'singlet Y=-2'}


def ts_name(key):
    """theory_scalars.name (verbatim)."""
    k = (key[0], round(key[1] * 3) / 3)
    for kk, v in TS_NAMES.items():
        if kk[0] == k[0] and abs(kk[1] - k[1]) < 1e-6:
            return v
    return str(key)


def ts_hessian_quartic(f, x0, h=1e-2):
    """theory_scalars.hessian_quartic (verbatim; used here only as a cross-check of the exact Hessians)."""
    n = len(x0)

    def H_at(step):
        Hm = np.zeros((n, n))
        f0 = f(x0)
        fp = np.zeros(n)
        fm = np.zeros(n)
        E = np.eye(n) * step
        for i in range(n):
            fp[i] = f(x0 + E[i])
            fm[i] = f(x0 - E[i])
            Hm[i, i] = (fp[i] - 2 * f0 + fm[i]) / step ** 2
        for i in range(n):
            for j in range(i + 1, n):
                v = (f(x0 + E[i] + E[j]) - f(x0 + E[i] - E[j]) - f(x0 - E[i] + E[j]) + f(x0 - E[i] - E[j])) / (4 * step ** 2)
                Hm[i, j] = Hm[j, i] = v
        return Hm
    H1 = H_at(h)
    H2 = H_at(h / 2)
    return (4 * H2 - H1) / 3


def ts_make_V(basis, invs, lam, mu2):
    """theory_scalars.make_V (verbatim)."""
    def V(x):
        z = (x[0::2] + 1j * x[1::2]) / math.sqrt(2)
        H = sum(zk * Bk for zk, Bk in zip(z, basis))
        h = H.reshape(4, 2, 4, 2)
        v = -mu2 * np.real(np.vdot(H, H))
        for (s, part), l in zip(invs, lam):
            val = ts_eval_pattern(s, h)
            v += l * (val.real if part == 're' else val.imag)
        return v
    return V


def ts_spectrum_by_block(M2, labs, tol=1e-7):
    """theory_scalars.spectrum_by_block (verbatim)."""
    ev, U = np.linalg.eigh(M2)
    out = {}
    for k in range(len(ev)):
        w = U[:, k] ** 2
        wz = w[0::2] + w[1::2]
        blocks = {}
        for lab, ww in zip(labs, wz):
            key = (lab[1], lab[2])
            blocks[key] = blocks.get(key, 0) + ww
        key = max(blocks, key=blocks.get)
        comp = {lab[0] for lab, ww in zip(labs, wz) if ww > 1e-3}
        out.setdefault((key, tuple(sorted(comp))), []).append(ev[k])
    return out


def distinct_values(evs, tol=1e-7):
    """Distinct eigenvalues by clustering (IMPLEMENTATION CHOICE replacing np.unique(np.round(evs, 8)))."""
    ev = np.sort(np.asarray(evs, float))
    out = []
    for v in ev:
        if out and abs(v - out[-1][-1]) <= tol * max(1.0, abs(v)):
            out[-1].append(v)
        else:
            out.append([v])
    return np.array([np.mean(c) for c in out])


def ts_report_linear(results, lam_sets, title):
    """theory_scalars.report_linear (verbatim logic, returns the data): per-block mass functions (sum of the distinct
    nonzero eigenvalues), linear fits in the quartics, the left null space = quartic-independent sum rules, printed
    as exact rationals."""
    keys = sorted(results[0].keys(), key=lambda k: (k[0][0], -k[0][1]))
    say('    %s blocks at the first random point, mass^2 (units w^2):' % title)
    for key in keys:
        evs = np.array(results[0][key])
        say('     %-26s %-12s dim %2d  distinct m^2: %s' % (ts_name(key[0]), key[1], len(evs),
                                                            np.round(distinct_values(evs), 7)))
    Lm = np.array(lam_sets)
    funcs, fits = [], []
    for key in keys:
        ys, nvals = [], []
        for res in results:
            evs = np.array(res.get(key, []))
            u = distinct_values(evs) if len(evs) else np.zeros(0)
            nz = u[np.abs(u) > 1e-7]
            ys.append(np.sum(nz))
            nvals.append(len(nz))
        ys = np.array(ys)
        coef = np.linalg.lstsq(Lm, ys, rcond=None)[0]
        err = float(np.max(np.abs(Lm @ coef - ys)))
        tag = 'GOLDSTONE' if max(nvals) == 0 else ('trace of %d mixed values' % max(nvals) if max(nvals) > 1 else '')
        say('     linear fit %-26s %-12s c = %s  resid %.1e %s' % (ts_name(key[0]), key[1], np.round(coef, 5), err, tag))
        fits.append(dict(block=ts_name(key[0]), fields=key[1], coef=coef, residual=err, tag=tag))
        if max(nvals) > 0:
            funcs.append((key, coef, max(nvals)))
    A = np.array([cf for _, cf, _ in funcs])
    rk = int(np.linalg.matrix_rank(A, tol=1e-7))
    say('    %s: %d physical mass functions, rank %d -> %d quartic-independent linear relation(s)'
        % (title, len(funcs), rk, len(funcs) - rk))
    Msym = sympy.Matrix([[sympy.nsimplify(round(float(x), 6), rational=True) for x in row] for row in A.T.tolist()])
    rules = []
    for v in Msym.nullspace():
        v = v / max(abs(x) for x in v)
        terms = ['%s*m2[%s %s]' % (sympy.nsimplify(cf), ts_name(k[0]), '+'.join(k[1]))
                 for (k, _, _), cf in zip(funcs, v) if cf != 0]
        say('    SUM RULE: 0 = ' + ' + '.join(terms))
        rules.append({(ts_name(k[0]), k[1]): sympy.Rational(cf) for (k, _, _), cf in zip(funcs, v) if cf != 0})
    ng = sum(int(np.sum(np.abs(np.array(results[0][k])) < 1e-7)) for k in keys)
    say('    massless real directions at a generic point: %d (expect 9 = 6 X + 2 W_R + 1 Zp)' % ng)
    return dict(funcs=[(ts_name(k[0]), k[1], cf, nv) for k, cf, nv in funcs], rank=rk, n_relations=len(funcs) - rk,
                rules=rules, fits=fits, n_goldstone=ng)


def _rules_span_equal(found, expected):
    """True iff the rational spans of the found and expected sum rules coincide (sympy ranks)."""
    keys = sorted({k for r in found + expected for k in r}, key=str)
    Mf = sympy.Matrix([[r.get(k, 0) for k in keys] for r in found]) if found else sympy.zeros(0, len(keys))
    Me = sympy.Matrix([[sympy.Rational(r.get(k, 0)) for k in keys] for r in expected])
    rf, re_ = Mf.rank(), Me.rank()
    ru = sympy.Matrix.vstack(Mf, Me).rank() if found else re_
    return rf == re_ == ru, dict(rank_found=rf, rank_expected=re_, rank_union=ru)


N_DD, N_T13, N_T43, N_S43, N_S13 = (('singlet Y=-2', ('103',)), ('triplet Y=-1/3', ('103',)),
                                    ('triplet Y=-4/3', ('103',)), ('sextet Y=4/3', ('103',)),
                                    ('sextet/antitriplet Y=1/3', ('103',)))
SR1 = {N_DD: sympy.Rational(-1, 2), N_T13: -1, N_T43: 1}
SR2 = {N_T13: -1, N_S43: sympy.Rational(-1, 2), N_S13: 1}
SR21 = {N_DD: sympy.Rational(1, 2), N_T43: -1, N_S43: sympy.Rational(-1, 2), N_S13: 1}
S5_MULT = collections.OrderedDict((('delta--', ('103', 'col0', -2.0)), ('T-1/3', ('103', 'col1', -1 / 3)),
                                   ('T-4/3', ('103', 'col1', -4 / 3)), ('S4/3', ('103', 'col2', 4 / 3)),
                                   ('S1/3', ('103', 'col2', 1 / 3))))


class S5Layout:
    """Real coordinates x of (Delta_R [30 complex, sym_basis_103], S_R [6, sym_basis_61], S_L [6, sym_basis_61]),
    z = (x_{2k} + i x_{2k+1})/sqrt2 (theory_scalars convention); H = Delta_R + S_R is theory_scalars' field of (B)."""
    def __init__(self, with_SR=True, with_SL=True):
        self.nSR, self.nSL = (6 if with_SR else 0), (6 if with_SL else 0)
        self.nc = 30 + self.nSR + self.nSL
        self.n = 2 * self.nc
        self.labels = ts_labels_for(B103, '103') + (ts_labels_for(B61, '61') if with_SR else []) + \
            (ts_labels_for(B61, '61L') if with_SL else [])
        Enu = np.zeros((8, 8), complex)
        Enu[6, 6] = 1.0
        self.kv = int(np.argmax(np.abs([np.trace(B.conj().T @ Enu) for B in B103])))

    def x0(self, w=1.0):
        x = np.zeros(self.n)
        x[2 * self.kv] = w
        return x

    def mats(self, X):
        X = np.atleast_2d(X)
        m = len(X)
        Z = (X[:, 0::2] + 1j * X[:, 1::2]) / SQ2
        D8 = (Z[:, :30] @ B103F).reshape(m, 8, 8)
        SR8 = (Z[:, 30:36] @ B61F).reshape(m, 8, 8) if self.nSR else np.zeros((m, 8, 8), complex)
        o = 30 + self.nSR
        SL8 = (Z[:, o:o + 6] @ B61F).reshape(m, 8, 8) if self.nSL else np.zeros((m, 8, 8), complex)
        return D8, SR8, SL8

    def fields(self, X):
        return s5_fields(*self.mats(X))

    def idx(self, pred):
        ks = [k for k, lab in enumerate(self.labels) if pred(lab)]
        return np.array(sorted([2 * k for k in ks] + [2 * k + 1 for k in ks]), int)


def s5_fields(D8, SR8, SL8):
    m = len(D8)
    f = dict(D8=D8, SR8=SR8, SL8=SL8, H=D8 + SR8)
    f['h'] = f['H'].reshape(m, 4, 2, 4, 2)
    f['S4R'] = 0.5 * np.einsum('zipjq,pq->zij', SR8.reshape(m, 4, 2, 4, 2), EPS2)
    f['S4L'] = 0.5 * np.einsum('zipjq,pq->zij', SL8.reshape(m, 4, 2, 4, 2), EPS2)
    f['Dk'] = 0.5 * np.einsum('zipjq,kpq->zkij', D8.reshape(m, 4, 2, 4, 2), np.conj(np.array(S_TRIP)))
    return f


def imm_batch(D8):
    """I_MM of theory_scalars (E) (= dip_common.imm) for a batch, as the explicit sum over the 24 x 24 permutations."""
    m = len(D8)
    Dm = np.einsum('ziamb,bc->zimac', D8.reshape(m, 4, 2, 4, 2), EPS2)
    tot = np.zeros(m, complex)
    for s1, p in zip(_SGN4, _PERM4):
        for s2, q in zip(_SGN4, _PERM4):
            M = Dm[:, p[0], q[0]] @ Dm[:, p[1], q[1]] @ Dm[:, p[2], q[2]] @ Dm[:, p[3], q[3]]
            tot += (s1 * s2) * (M[:, 0, 0] + M[:, 1, 1])
    return tot


def _tr_dag(A, B):
    return np.einsum('zij,zij->z', np.conj(A), B)


def _tr_dag_K(A, K, B):
    return np.einsum('zji,jk,zki->z', np.conj(A), K, B)


def t_q2(f):
    tot = 0.0
    for K in KT4:
        tot = tot + _tr_dag_K(f['D8'], K, f['D8']) * _tr_dag_K(f['SL8'], K, f['SR8'])
    return tot


def t_Q4(key):
    def fn(f):
        Dk = f['Dk']
        X = np.einsum('ijk,ziae,zkef,zjfb->zab', EPS3, Dk, np.conj(Dk), Dk, optimize=True)
        return np.einsum('abcd,zab,zcd->z', EPS4, X, f[key])
    return fn


S5_TERMS_II = collections.OrderedDict((
    ('mass S_R', lambda f: _tr_dag(f['SR8'], f['SR8'])),
    ('mass S_L', lambda f: _tr_dag(f['SL8'], f['SL8'])),
    ('S_L^dag S_R', lambda f: _tr_dag(f['SL8'], f['SR8'])),
    ('Tr(D^dag D) S_L^dag S_R', lambda f: _tr_dag(f['D8'], f['D8']) * _tr_dag(f['SL8'], f['SR8'])),
    ('(D^dag T^a D)(S_L^dag T^a S_R)', t_q2)))
S5_TERMS_III = collections.OrderedDict((
    ('I_MM', lambda f: imm_batch(f['D8'])),
    ('I_RR', lambda f: np.einsum('ijkl,zij,zkl->z', EPS4, f['S4R'], f['S4R'])),
    ('I_SS', lambda f: np.einsum('ijkl,zij,zkl->z', EPS4, f['S4L'], f['S4R'])),
    ('I_LL', lambda f: np.einsum('ijkl,zij,zkl->z', EPS4, f['S4L'], f['S4L'])),
    ('Q_4(S_R)', t_Q4('S4R')), ('Q_4(S_L)', t_Q4('S4L'))))
S5_REAL_II = ('mass S_R', 'mass S_L')          # real-coefficient terms; the others get c O + conj(c O)


def stencil_dirs(n):
    iu, ju = np.triu_indices(n, 1)
    U = np.zeros((n + 2 * len(iu), n))
    U[np.arange(n), np.arange(n)] = 1.0
    k = n + 2 * np.arange(len(iu))
    U[k, iu] = 1.0
    U[k, ju] = 1.0
    U[k + 1, iu] = 1.0
    U[k + 1, ju] = -1.0
    return U, iu, ju


def exact_hessians(lay, terms, x0, chunk=2048):
    """Exact Hessians and gradients at x0 of polynomial terms of degree <= 4 in the real coordinates: the 5-point
    stencil with unit step along e_i and e_i +- e_j (exact for degree <= 5).  Complex-valued terms give complex
    matrices (real part = Hessian of Re, imaginary part = Hessian of Im)."""
    n = lay.n
    U, iu, ju = stencil_dirs(n)
    nd = len(U)
    P = np.concatenate([x0[None, :] + t * U for t in (-2.0, -1.0, 1.0, 2.0)] + [x0[None, :]], axis=0)
    vals = {nm: np.empty(len(P), complex) for nm in terms}
    for k0 in range(0, len(P), chunk):
        f = lay.fields(P[k0:k0 + chunk])
        for nm, fn in terms.items():
            vals[nm][k0:k0 + chunk] = fn(f)
    out = {}
    for nm, v in vals.items():
        vm2, vm1, vp1, vp2, v0 = v[:nd], v[nd:2 * nd], v[2 * nd:3 * nd], v[3 * nd:4 * nd], v[-1]
        q = (-vp2 + 16 * vp1 - 30 * v0 + 16 * vm1 - vm2) / 12.0
        g1 = (8 * (vp1 - vm1) - (vp2 - vm2)) / 12.0
        Hm = np.zeros((n, n), complex)
        Hm[np.arange(n), np.arange(n)] = q[:n]
        off = (q[n::2] - q[n + 1::2]) / 4.0
        Hm[iu, ju] = off
        Hm[ju, iu] = off
        out[nm] = dict(H=Hm, grad=g1[:n], v0=complex(v0))
    return out


def s5_part(T, s, part):
    Hc = T['pat:' + s]['H']
    return Hc.real if part == 're' else Hc.imag


def s5_mult_mass(M2, idx, scale):
    n = M2.shape[0]
    Mb = M2[np.ix_(idx, idx)]
    d = len(idx)
    m2 = float(np.trace(Mb) / d)
    iso = nrm(Mb - m2 * np.eye(d)) / scale
    mask = np.ones(n, bool)
    mask[idx] = False
    leak = nrm(M2[np.ix_(idx, np.where(mask)[0])]) / scale
    return m2, iso, leak


def s5_sr_values(m):
    return dict(SR1=m['T-4/3'] - m['T-1/3'] - 0.5 * m['delta--'], SR2=m['S1/3'] - m['T-1/3'] - 0.5 * m['S4/3'],
                SR21=m['S1/3'] - 0.5 * m['S4/3'] - m['T-4/3'] + 0.5 * m['delta--'])


def s5_rational_fit(Pm, Ys, names, scale):
    """Exact-rational linear fit of the multiplet masses in the parameters; SR2 - SR1 as a rational identity."""
    coefs, rat, worst_rat, fit_res = {}, {}, 0.0, 0.0
    for j, nm in enumerate(names):
        cf = np.linalg.lstsq(Pm, Ys[:, j], rcond=None)[0]
        fr = [Fraction(float(x)).limit_denominator(10 ** 6) for x in cf]
        worst_rat = max(worst_rat, max(abs(float(a) - x) for a, x in zip(fr, cf)))
        cr = np.array([float(a) for a in fr])
        fit_res = max(fit_res, float(np.max(np.abs(Pm @ cr - Ys[:, j]))) / scale)
        coefs[nm], rat[nm] = cf, fr
    comb = [rat['S1/3'][k] - Fraction(1, 2) * rat['S4/3'][k] - rat['T-4/3'][k] + Fraction(1, 2) * rat['delta--'][k]
            for k in range(Pm.shape[1])]
    identity = all(x == 0 for x in comb)
    return dict(coef={k: v for k, v in coefs.items()}, rational={k: [str(x) for x in v] for k, v in rat.items()},
                rationalisation_error=worst_rat, rational_fit_residual=fit_res, identity_exact=identity,
                combination=[str(x) for x in comb])


def run_s5(ctx):
    hdr('S5 heavy scalars of the M2 carrier (decides CLASS for A6)')
    t00 = time.time()
    rng = ctx.rng('S5')
    say('S5(ii) coefficients:')
    rng_ii = C.make_rng(seed=C.SEED_S5, log=say)
    Enu4 = np.zeros((8, 8), complex)
    Enu4[6, 6] = 1.0
    Enu4 = Enu4.reshape(4, 2, 4, 2)
    # ---- (i) invariant search (theory_scalars (A), (B)) ----
    t0 = time.time()
    invA = ts_independent_invariants(B103, rng)
    invB = ts_independent_invariants(B103 + B61, rng)
    say('  (i) independent real U(1)_F-invariant quartics: Delta_R alone %d (expect 5); H = Delta_R + S_R %d (expect 13) '
        '[%.1f s]' % (len(invA), len(invB), time.time() - t0))
    for s in invA:
        say('      (A) %s' % (s,))
    lay = S5Layout(True, True)
    x0 = lay.x0()
    terms = collections.OrderedDict()
    for s, _ in invA + invB:
        if 'pat:' + s not in terms:
            terms['pat:' + s] = (lambda ss: (lambda f: _eval_pattern_batch(ss, f['h'])))(s)
    terms['mass H'] = lambda f: _tr_dag(f['H'], f['H'])
    terms.update(S5_TERMS_II)
    terms.update(S5_TERMS_III)
    t0 = time.time()
    T = exact_hessians(lay, terms, x0)
    say('  exact Hessians of %d terms at the D5 point (n = %d real coordinates, %d stencil points) [%.1f s]'
        % (len(terms), lay.n, 4 * lay.n * lay.n + 1, time.time() - t0))
    # cross-check with the verbatim finite-difference Hessian of theory_scalars for the first (A) invariant
    t0 = time.time()
    Vfd = ts_make_V(B103, [invA[0]], [1.0], 0.0)
    Hfd = ts_hessian_quartic(Vfd, x0[:60])
    Hex = s5_part(T, invA[0][0], invA[0][1])[:60, :60]
    fd_diff = float(np.max(np.abs(Hfd - Hex)))
    say('  cross-check: verbatim theory_scalars finite-difference Hessian of %s vs exact: max |diff| %.1e [%.1f s]'
        % (invA[0], fd_diff, time.time() - t0))
    IvA = [(lambda v: v.real if p == 're' else v.imag)(ts_eval_pattern(s, Enu4)) for s, p in invA]
    IvB = [(lambda v: v.real if p == 're' else v.imag)(ts_eval_pattern(s, Enu4)) for s, p in invB]
    HsA = [s5_part(T, s, p)[:60, :60] for s, p in invA]
    HsB72 = [s5_part(T, s, p)[:72, :72] for s, p in invB]
    HsB84 = [s5_part(T, s, p) for s, p in invB]
    labs = lay.labels
    idx_m = {k: lay.idx(lambda lab, v=v: lab[0] == v[0] and lab[1] == v[1] and abs(lab[2] - v[2]) < 1e-6)
             for k, v in S5_MULT.items()}

    def M2_AB(lam, Hs, Iv, n):
        L4 = sum(l * I for l, I in zip(lam, Iv))
        return -L4 * np.eye(n) + sum(l * H for l, H in zip(lam, Hs))
    say('\n  (A) Delta_R in (10,1,3) alone:')
    lamA = [rng.normal(size=len(invA)) for _ in range(len(invA) + 4)]
    resA = [ts_spectrum_by_block(M2_AB(l, HsA, IvA, 60), labs[:30]) for l in lamA]
    repA = ts_report_linear(resA, lamA, '(A)')
    okA, rkA = _rules_span_equal(repA['rules'], [SR1, SR2])
    srA, isoA = [], 0.0
    for l in lamA:
        M = M2_AB(l, HsA, IvA, 60)
        sc = max(1.0, float(np.max(np.abs(np.linalg.eigvalsh(M)))))
        mm = {}
        for k in S5_MULT:
            m2, iso, leak = s5_mult_mass(M, idx_m[k], sc)
            mm[k] = m2
            isoA = max(isoA, iso, leak)
        v = s5_sr_values(mm)
        srA.append(max(abs(v['SR1']), abs(v['SR2'])) / sc)
    say('  (A) sum rules found = span{SR1, SR2}: %s %s; direct check at %d points: max |SR1|, |SR2| %.1e (multiplet '
        'blocks isotropic and decoupled to %.1e)' % (okA, rkA, len(lamA), max(srA), isoA))
    say('\n  (B) H = Delta_R + S_R (theory_scalars (B)):')
    lamB = [rng.normal(size=len(invB)) for _ in range(len(invB) + 4)]
    resB = [ts_spectrum_by_block(M2_AB(l, HsB72, IvB, 72), labs[:36]) for l in lamB]
    repB = ts_report_linear(resB, lamB, '(B)')
    okB, rkB = _rules_span_equal(repB['rules'], [SR21])
    srB, isoB = [], 0.0
    for l in lamB:
        M = M2_AB(l, HsB72, IvB, 72)
        sc = max(1.0, float(np.max(np.abs(np.linalg.eigvalsh(M)))))
        mm = {}
        for k in ('delta--', 'T-4/3', 'S4/3', 'S1/3'):
            m2, iso, leak = s5_mult_mass(M, idx_m[k], sc)
            mm[k] = m2
            isoB = max(isoB, iso, leak)
        mm['T-1/3'] = 0.0
        srB.append(abs(s5_sr_values(mm)['SR21']) / sc)
    say('  (B) sum rules found = span{SR2 - SR1}: %s %s; direct check: max |SR2 - SR1| %.1e (blocks %.1e)'
        % (okB, rkB, max(srB), isoB))
    # ---- vacuum condition ----
    grad_terms = {nm: float(np.max(np.abs(T[nm]['grad']))) for nm in list(S5_TERMS_II) + list(S5_TERMS_III)}
    # ---- (iv) support of every quadratic term added in (ii)-(iii) ----
    tb = lay.idx(lambda lab: (lab[0] == '103' and lab[1] == 'col1' and abs(lab[2] + 1 / 3) < 1e-6)
                 or lab[0] in ('61', '61L'))
    support = collections.OrderedDict()
    for nm in list(S5_TERMS_II) + list(S5_TERMS_III):
        for part, Hp in (('Re', T[nm]['H'].real), ('Im', T[nm]['H'].imag)):
            tot = nrm(Hp)
            inside = nrm(Hp[np.ix_(tb, tb)])
            wout = math.sqrt(max(tot ** 2 - inside ** 2, 0.0)) / tot if tot > 1e-13 else 0.0
            support['%s %s' % (nm, part)] = dict(norm=tot, weight_outside=wout, gradient=grad_terms[nm])
    sup_ok = all(v['weight_outside'] <= 1e-10 for v in support.values())
    grad_ok = all(v <= 1e-9 for v in grad_terms.values())
    say('\n  (iv) support of the quadratic terms added in (ii)-(iii) at the D5 point (triplet block: %d real coordinates):'
        % len(tb))
    for k, v in support.items():
        say('     %-36s |Hessian| %.3e, relative weight outside the -+1/3 colour-triplet block %.1e, |gradient| %.1e'
            % (k, v['norm'], v['weight_outside'], v['gradient']))
    # ---- gauge invariance and F charges of the added operators ----
    say('\n  (ii)/(iii) operators: G_PS invariance (20 random elements) and F charge (fields F = -2):')
    D8r, SR8r, SL8r = lay.mats(rng.standard_normal(lay.n))
    ops_chk = collections.OrderedDict()
    for nm, fn in list(S5_TERMS_II.items())[2:] + list(S5_TERMS_III.items()):
        v0 = fn(s5_fields(D8r, SR8r, SL8r))[0]
        gres = 0.0
        for _ in range(N_GAUGE):
            U = C.random_group_element_C8(rng)
            v = fn(s5_fields(U @ D8r @ U.T, U @ SR8r @ U.T, U @ SL8r @ U.T))[0]
            gres = max(gres, abs(v - v0) / abs(v0))
        ph = np.exp(1j * ALPHA)
        v1 = fn(s5_fields(ph * D8r, ph * SR8r, ph * SL8r))[0]
        wind = float(np.angle(v1 / v0) / ALPHA)
        ops_chk[nm] = dict(G_PS_residual=float(gres), F_charge=-2.0 * wind)
        say('     %-32s G_PS %.1e ; F charge %+.6f' % (nm, gres, -2.0 * wind))
    opsiii_ok = all(ops_chk[nm]['G_PS_residual'] <= S2_TOL and abs(ops_chk[nm]['F_charge']) > 0.5
                    for nm in S5_TERMS_III)
    opsii_ok = all(ops_chk[nm]['G_PS_residual'] <= S2_TOL and abs(ops_chk[nm]['F_charge']) < 1e-9
                   for nm in list(S5_TERMS_II)[2:])
    # ---- (ii) and (ii) + (iii): SR2 - SR1 ----
    nB = len(invB)
    Iv = np.array(IvB)
    Hmass = T['mass H']['H'].real
    names4 = ('delta--', 'T-4/3', 'S4/3', 'S1/3')
    cplx_ii = [k for k in S5_TERMS_II if k not in S5_REAL_II]

    def M2_full(lam, mR2, mL2, cii, ciii):
        M = -float(lam @ Iv) * Hmass + sum(l * H for l, H in zip(lam, HsB84))
        M = M + mR2 * T['mass S_R']['H'].real + mL2 * T['mass S_L']['H'].real
        for cc, nm in zip(cii, cplx_ii):
            M = M + 2 * (cc.real * T[nm]['H'].real - cc.imag * T[nm]['H'].imag)
        if ciii is not None:
            for cc, nm in zip(ciii, S5_TERMS_III):
                M = M + 2 * (cc.real * T[nm]['H'].real - cc.imag * T[nm]['H'].imag)
        return 0.5 * (M + M.T)

    def sr_case(with_iii, tag):
        npar = nB + 2 + 2 * len(cplx_ii) + (2 * len(S5_TERMS_III) if with_iii else 0)
        npts = npar + 4
        Pm, Ys, direct, blk, scs = [], [], [], 0.0, []
        for _ in range(npts):
            lam = rng.normal(size=nB)
            mR2, mL2 = rng_ii.uniform(0.2, 1.2, 2)
            cii = rng_ii.standard_normal(len(cplx_ii)) + 1j * rng_ii.standard_normal(len(cplx_ii))
            ciii = (rng.standard_normal(len(S5_TERMS_III)) + 1j * rng.standard_normal(len(S5_TERMS_III))) \
                if with_iii else None
            M = M2_full(lam, mR2, mL2, cii, ciii)
            sc = max(1.0, float(np.max(np.abs(np.linalg.eigvalsh(M)))))
            scs.append(sc)
            mm = {}
            for k in names4:
                m2, iso, leak = s5_mult_mass(M, idx_m[k], sc)
                mm[k] = m2
                blk = max(blk, iso, leak)
            mm['T-1/3'] = 0.0
            direct.append(abs(s5_sr_values(mm)['SR21']) / sc)
            p = list(lam) + [mR2, mL2] + [x for cc in cii for x in (cc.real, cc.imag)]
            if with_iii:
                p += [x for cc in ciii for x in (cc.real, cc.imag)]
            Pm.append(p)
            Ys.append([mm[k] for k in names4])
        Pm, Ys = np.array(Pm), np.array(Ys)
        fit = s5_rational_fit(Pm, Ys, names4, max(scs))
        extra = Pm.shape[1] - nB
        zero_extra = max(float(np.max(np.abs(fit['coef'][k][nB:]))) for k in names4) if extra else 0.0
        holds = (max(direct) <= 1e-9 and blk <= 1e-9 and fit['rational_fit_residual'] <= 1e-9
                 and fit['rationalisation_error'] <= 1e-9 and fit['identity_exact'])
        say('  %s: %d points, %d parameters: max |SR2 - SR1| / scale %.1e ; multiplet blocks isotropic/decoupled to '
            '%.1e ; exact-rational fit residual %.1e (rationalisation error %.1e) ; rational identity exact: %s ; '
            'largest coefficient of the non-(B) parameters %.1e -> SR2 - SR1 %s'
            % (tag, npts, Pm.shape[1], max(direct), blk, fit['rational_fit_residual'], fit['rationalisation_error'],
               fit['identity_exact'], zero_extra, 'HOLDS' if holds else 'FAILS'))
        for k in names4:
            say('       m^2(%-7s) = %s . (lambda_1..%d, m_SR^2, m_SL^2, Re/Im c...)' % (k, fit['rational'][k], nB))
        return dict(n_points=npts, n_params=int(Pm.shape[1]), direct_max=max(direct), block_residual=blk,
                    fit=fit, extra_coefficient_max=zero_extra, holds=holds)
    say('\n  (ii) C0 content: + S_L with S_L^dag S_R, Tr(D^dag D) S_L^dag S_R, (D^dag T^a D)(S_L^dag T^a S_R) '
        '(random complex coefficients) and S_R, S_L mass terms:')
    ii = sr_case(False, '(ii)')
    say('  (ii) + (iii) R-PS: + I_MM, I_RR, I_SS, I_LL, Q_4(S_R), Q_4(S_L) with random complex coefficients:')
    iii = sr_case(True, '(ii)+(iii)')
    # ---- I_MM leaves every mass^2 unchanged ----
    lam = rng.normal(size=nB)
    mR2, mL2 = rng_ii.uniform(0.2, 1.2, 2)
    cii = rng_ii.standard_normal(len(cplx_ii)) + 1j * rng_ii.standard_normal(len(cplx_ii))
    ciii = rng.standard_normal(len(S5_TERMS_III)) + 1j * rng.standard_normal(len(S5_TERMS_III))
    ciii0 = ciii.copy()
    ciii0[list(S5_TERMS_III).index('I_MM')] = 0.0
    ev1 = np.linalg.eigvalsh(M2_full(lam, mR2, mL2, cii, ciii))
    ev0 = np.linalg.eigvalsh(M2_full(lam, mR2, mL2, cii, ciii0))
    imm_rel = float(np.max(np.abs(ev1 - ev0)) / max(1.0, np.max(np.abs(ev0))))
    imm_hess = nrm(T['I_MM']['H']) / max(1.0, nrm(M2_full(lam, mR2, mL2, cii, ciii)))
    imm_ok = imm_rel <= 1e-9 and imm_hess <= 1e-9
    say('\n  (iv) I_MM: largest relative change of the mass^2 spectrum %.1e ; |Hessian(I_MM)| / |M^2| %.1e -> %s'
        % (imm_rel, imm_hess, 'unchanged' if imm_ok else 'CHANGED'))
    # ---- V-M1: D5 as a hard constraint (theory_scalars (D), verbatim) ----
    c0 = np.zeros(4, complex)
    c0[3] = 1.0
    r0 = np.zeros(2, complex)
    r0[0] = 1.0

    def Hof(p):
        c = c0 + p[0:4] + 1j * p[4:8]
        r = r0 + p[8:10] + 1j * p[10:12]
        z = np.kron(c, r)
        return np.outer(z, z)
    Jt = []
    h = 1e-6
    for k in range(12):
        e = np.zeros(12)
        e[k] = h
        d = (Hof(e) - Hof(-e)) / (2 * h)
        Jt.append(np.concatenate([d.real.ravel(), d.imag.ravel()]))
    tan_dim = int(np.linalg.matrix_rank(np.array(Jt), tol=1e-6))
    Hv = np.outer(np.kron(c0, r0), np.kron(c0, r0))
    orb = [np.concatenate([(Tg @ Hv + Hv @ Tg.T).real.ravel(), (Tg @ Hv + Hv @ Tg.T).imag.ravel()]) for Tg in C.GENS_C8_R]
    orb_dim = int(np.linalg.matrix_rank(np.array(orb), tol=1e-8))
    both = int(np.linalg.matrix_rank(np.array(Jt + orb), tol=1e-6))
    m1_ok = (tan_dim, orb_dim) == (10, 9) and both == tan_dim
    say('  (iv) V-M1: real tangent dimension of the Segre cone at the vacuum %d, gauge orbit %d, orbit inside tangent %s '
        '-> physical Majorana-sector scalars %d (expect (10, 9), only s): %s'
        % (tan_dim, orb_dim, both == tan_dim, tan_dim - orb_dim, m1_ok))
    if ii['holds'] and iii['holds']:
        label = 'SR-PS-GENERIC'
    elif ii['holds']:
        label = 'SR-NCG'
    else:
        label = 'SR-BROKEN'
    say('\n  S5 = %s [SR2 - SR1 in (ii): %s ; in (ii)+(iii): %s] ; recorded: counts %d/%d, (A) sum rules = SR1, SR2: %s, '
        '(B) = SR2 - SR1: %s, support <= 1e-10: %s, gradients zero: %s, (ii) operators F-neutral and invariant: %s, '
        '(iii) operators F-charged and invariant: %s, I_MM leaves the spectrum unchanged: %s, V-M1 (10, 9): %s'
        % (label, ii['holds'], iii['holds'], len(invA), len(invB), okA, okB, sup_ok, grad_ok, opsii_ok, opsiii_ok,
           imm_ok, m1_ok))
    return dict(label=label, n_invariants_A=len(invA), n_invariants_B=len(invB), invariants_A=invA, invariants_B=invB,
                fd_crosscheck=fd_diff, A=dict(report=repA, rules_equal_SR1_SR2=okA, ranks=rkA, direct_max=max(srA),
                                              blocks=isoA),
                B=dict(report=repB, rules_equal_SR2mSR1=okB, ranks=rkB, direct_max=max(srB), blocks=isoB),
                support=support, support_ok=sup_ok, gradients=grad_terms, gradients_ok=grad_ok,
                operators=ops_chk, ops_ii_ok=opsii_ok, ops_iii_ok=opsiii_ok, case_ii=ii, case_ii_iii=iii,
                imm_spectrum_change=imm_rel, imm_hessian_rel=imm_hess, imm_ok=imm_ok,
                V_M1=dict(tangent=tan_dim, orbit=orb_dim, orbit_inside=(both == tan_dim), ok=m1_ok),
                seconds=time.time() - t00)


# ==================================================================================================================
# 9. S6 family menu
# ==================================================================================================================
def s6_family(g, batch=128):
    nf, n, dim = g.nf, g.n, g.dim
    one = g.one
    C1, C1i, gam1 = one['C'], np.linalg.inv(one['C']), one['gamma']
    Zs, Za = np.zeros((dim, dim)), np.zeros((dim, dim))
    blocks, res_menu = [], 0.0
    for k0 in range(0, dim, batch):
        m = min(batch, dim - k0)
        Z = np.zeros((m, dim))
        Z[np.arange(m), np.arange(k0, k0 + m)] = 1.0
        X = g.from_coords(Z).reshape(m, 32, nf, 32, nf)
        XT = np.swapaxes(X, 2, 4)
        S = ((X + XT) / 2).reshape(m, n, n)
        A = ((X - XT) / 2).reshape(m, n, n)
        Zs[k0:k0 + m] = g.coords(S)
        Za[k0:k0 + m] = g.coords(A)
        res_menu = max(res_menu, float(np.max(g.menu_residual(S))), float(np.max(g.menu_residual(A))))
        blocks.append((X[:, :, 0, :, 1] - X[:, :, 1, :, 0]) / 2)
    rs = int(np.linalg.matrix_rank(Zs, tol=1e-8))
    ra = int(np.linalg.matrix_rank(Za, tol=1e-8))
    A01 = np.concatenate(blocks)
    nz = np.linalg.norm(A01, axis=(1, 2)) > 1e-8
    A01 = A01[nz]
    nA = np.linalg.norm(A01, axis=(1, 2))
    odd = float(np.max(np.linalg.norm(gam1 @ A01 + A01 @ gam1, axis=(1, 2)) / nA))
    ah = float(np.max(np.linalg.norm(A01 + np.conj(np.swapaxes(A01, 1, 2)), axis=(1, 2)) / nA))
    jr = float(np.max(np.linalg.norm(C1 @ np.conj(A01) @ C1i - A01, axis=(1, 2)) / nA))
    iA = 1j * A01
    herm_iA = float(np.max(np.linalg.norm(iA - np.conj(np.swapaxes(iA, 1, 2)), axis=(1, 2)) / nA))
    antiJ = float(np.max(np.linalg.norm(C1 @ np.conj(iA) @ C1i + iA, axis=(1, 2)) / nA))
    span = int(np.linalg.matrix_rank(np.array([vec_c(x) for x in iA]), tol=1e-8 * max(1.0, float(np.max(nA)))))
    return dict(rank_sym=rs, rank_antisym=ra, expect_sym=272 * nf * (nf + 1) // 2, expect_antisym=240 * nf * (nf - 1) // 2,
                parts_menu_residual=res_menu, block01_odd=odd, block01_antihermitian=ah, block01_Jreal=jr,
                iblock_hermitian=herm_iA, iblock_antiJreal=antiJ, iblock_span=span)


def lambda2_dim_one_family(g1):
    """Real dimension of the odd, Hermitian, anti-J_+-real operators on S (Lambda^2(16), expect 240)."""
    C1, C1i = g1.C, g1.Cinv
    gam = g1.gdiag
    mats = []
    for r in range(32):
        for c in range(32):
            if gam[r] * gam[c] < 0 and r < c:
                for z in (1.0, 1j):
                    X = np.zeros((32, 32), complex)
                    X[r, c] = z
                    X[c, r] = np.conj(z)
                    Y = 0.5 * (X - C1 @ np.conj(X) @ C1i)
                    mats.append(vec_c(Y))
    return int(np.linalg.matrix_rank(np.array(mats), tol=1e-8))


def run_s6(ctx):
    hdr('S6 family menu: dimensions 272, 1056, 2352; antisymmetric blocks i x Lambda^2(16); repo K4')
    t0 = time.time()
    rng = ctx.rng('S6')
    ok = True
    dims = collections.OrderedDict()
    fam = collections.OrderedDict()
    for name in BASES:
        for nf in NFS:
            g = C.make_geometry(name, nf, log=say)
            m = g.build_menu()
            formula = 272 * nf * (nf + 1) // 2 + 240 * nf * (nf - 1) // 2
            dok = (m['dim'] == formula) and abs(m['trace_Pi_odd'] - formula) < 1e-8
            ok &= dok
            dims['%s|%d' % (name, nf)] = dict(dim=m['dim'], trace_Pi_odd=m['trace_Pi_odd'], formula=formula, ok=dok)
            say('  %-8s N_f = %d: menu dim %d, trace of Pi over the odd elementary basis %.10f, formula 272 n(n+1)/2 + '
                '240 n(n-1)/2 = %d -> %s' % (name, nf, m['dim'], m['trace_Pi_odd'], formula, dok))
            if nf >= 2:
                fr = s6_family(g)
                fok = (fr['rank_sym'] == fr['expect_sym'] and fr['rank_antisym'] == fr['expect_antisym']
                       and fr['iblock_span'] == 240 and max(fr['parts_menu_residual'], fr['block01_odd'],
                                                            fr['block01_antihermitian'], fr['block01_Jreal'],
                                                            fr['iblock_hermitian'], fr['iblock_antiJreal']) <= 1e-10)
                ok &= fok
                fr['ok'] = fok
                fam['%s|%d' % (name, nf)] = fr
                say('           family-symmetric span %d (expect %d), family-antisymmetric span %d (expect %d); parts in '
                    'the menu %.1e; antisymmetric blocks A_01: odd %.1e, anti-Hermitian %.1e, J_+-real %.1e; i A_01 '
                    'Hermitian %.1e, anti-J_+-real %.1e, span %d (Lambda^2(16): 240) -> %s'
                    % (fr['rank_sym'], fr['expect_sym'], fr['rank_antisym'], fr['expect_antisym'],
                       fr['parts_menu_residual'], fr['block01_odd'], fr['block01_antihermitian'], fr['block01_Jreal'],
                       fr['iblock_hermitian'], fr['iblock_antiJreal'], fr['iblock_span'], fok))
    l2 = lambda2_dim_one_family(C.make_geometry('fst', 1, log=say))
    ok &= (l2 == 240)
    say('  real dimension of the odd Hermitian anti-J_+-real operators on S (Lambda^2(16)): %d (expect 240)' % l2)
    F2 = C._F2
    Xd = 1j * np.kron(F2.I8, F2.g4[3])
    P4 = (np.eye(32) + F2.chi_p) / 2
    X_LR = F2.PL @ P4 @ Xd @ P4 @ F2.PR
    X_RL = X_LR.conj().T
    k4 = collections.OrderedDict()
    for nf in (2, 3):
        g = C.make_geometry('fst', nf, log=say)
        A = cn(rng, (nf, nf))
        for tag, Y in (('antisymmetric', A - A.T), ('symmetric control', A + A.T)):
            Dp = np.kron(X_LR, Y) + np.kron(X_RL, Y.conj().T)
            D = Dp + g.J(Dp)
            r = dict(odd=nrm(g.gamma @ D + D @ g.gamma) / nrm(D), hermitian=nrm(D - D.conj().T) / nrm(D),
                     J_real=nrm(g.J(D) - D) / nrm(D), menu_residual=g.menu_residual(D),
                     antisym_fraction=nrm(g.family_parts(D)[1]) / nrm(D))
            good = max(r['odd'], r['hermitian'], r['J_real'], r['menu_residual']) <= 1e-10 and \
                abs(r['antisym_fraction'] - (1.0 if tag == 'antisymmetric' else 0.0)) <= 1e-10
            ok &= good
            r['ok'] = good
            k4['fst|%d|%s' % (nf, tag)] = r
            say('  K4 fst N_f = %d, %s complex family matrix: odd %.1e, Hermitian %.1e, J-real %.1e, menu residual %.1e,'
                ' |family-antisymmetric part|/|D| %.12f -> %s' % (nf, tag, r['odd'], r['hermitian'], r['J_real'],
                                                                   r['menu_residual'], r['antisym_fraction'], good))
        ga = C.make_geometry('abstract', nf, log=say)
        B1, B2 = cn(rng, (nf, nf)), cn(rng, (nf, nf))
        D = C.cc_dirac_operator(ga, K=C.cc_dirac_block(B1 - B1.T, B2 - B2.T))
        r = dict(menu_residual=ga.menu_residual(D), antisym_fraction=nrm(ga.family_parts(D)[1]) / nrm(D))
        good = r['menu_residual'] <= 1e-10 and abs(r['antisym_fraction'] - 1.0) <= 1e-10
        ok &= good
        r['ok'] = good
        k4['abstract|%d|antisymmetric CC ansatz' % nf] = r
        say('  abstract N_f = %d, CC-ansatz (1,2,2) Dirac block with antisymmetric Y_u, Y_d: menu residual %.1e, '
            '|family-antisymmetric part|/|D| %.12f -> %s' % (nf, r['menu_residual'], r['antisym_fraction'], good))
    lab = 'RECORDED' if ok else 'CHECK-FAILED'
    say('  S6 = %s (A11)' % lab)
    return dict(dims=dims, family=fam, lambda2_dim=l2, K4=k4, label=lab, seconds=time.time() - t0)


# ==================================================================================================================
# 10. S7, S8, S9, S10
# ==================================================================================================================
def run_s7(ctx):
    hdr('S7 no heavy-Majorana relation: commutant_dim of (c x r)(c x r)^T (x) F, N_f = 3')
    t0 = time.time()
    rng = ctx.rng('S7')
    ranks = collections.OrderedDict()
    allok = True
    for rank in (1, 2, 3):
        dims, rks = [], []
        for _ in range(50):
            A = cn(rng, (3, rank))
            F = A @ A.T
            sv = np.linalg.svd(F, compute_uv=False)
            rks.append(int(np.sum(sv > 1e-10 * sv[0])))
            z = np.kron(cn(rng, 4), cn(rng, 2))
            dims.append(C.commutant_dim(np.kron(np.outer(z, z), F), 3))
        ranks[rank] = dict(dims=collections.Counter(dims), ranks=collections.Counter(rks))
        allok &= all(d == 24 for d in dims) and all(r == rank for r in rks)
        say('  rank %d: 50 random complex symmetric F: commutant dimensions %s ; ranks %s' %
            (rank, dict(ranks[rank]['dims']), dict(ranks[rank]['ranks'])))
    trip_err, trip_dims = 0.0, []
    for _ in range(50):
        s = np.sort(rng.uniform(0.05, 3.0, 3))[::-1]
        U = C.haar_unitary(rng)
        F = U @ np.diag(s) @ U.T
        sv = np.linalg.svd(F, compute_uv=False)
        trip_err = max(trip_err, float(np.max(np.abs(sv - s)) / s[0]))
        z = np.kron(cn(rng, 4), cn(rng, 2))
        trip_dims.append(C.commutant_dim(np.kron(np.outer(z, z), F), 3))
    trip_ok = trip_err <= 1e-12 and all(d == 24 for d in trip_dims)
    say('  50 random positive triples realised as F = U diag(s) U^T: largest relative singular-value error %.1e ; '
        'commutant dimensions %s -> %s' % (trip_err, dict(collections.Counter(trip_dims)), trip_ok))
    cv = lambda k: cn(rng, k)    # noqa: E731
    e = np.eye(2)
    c, r = cv(4), cv(2)
    z = np.kron(c, r)
    c2, r2 = cv(4), cv(2)
    z2, zsc = np.kron(c2, r2), np.kron(c, r2)
    Ai = cv(4).reshape(2, 2)
    ctl = dict(common_line=C.commutant_dim(np.kron(np.outer(z, z), Ai + Ai.T), 2),
               different_lines=C.commutant_dim(np.kron(np.outer(z, z), np.outer(e[0], e[0])) +
                                               np.kron(np.outer(z2, z2), np.outer(e[1], e[1])), 2),
               one_colour_line=C.commutant_dim(np.kron(np.outer(z, z), np.outer(e[0], e[0])) +
                                               np.kron(np.outer(zsc, zsc), np.outer(e[1], e[1])), 2))
    ctl_ok = (ctl['common_line'], ctl['different_lines'], ctl['one_colour_line']) == (24, 13, 23)
    say('  two-family controls: common line %d (expect 24), different lines %d (13), one colour line / different weak '
        'lines %d (23) -> %s' % (ctl['common_line'], ctl['different_lines'], ctl['one_colour_line'],
                                 'PASS' if ctl_ok else 'FAIL'))
    # audit defect 8 (pre-run fix): the label uses the triple check and the negative controls
    lab = 'NO-RELATION' if (allok and trip_ok and ctl_ok) else \
        ('CHECK-FAILED' if not (trip_ok and ctl_ok) else 'RELATION-FOUND')
    if not (trip_ok and ctl_ok):
        say('  an S7 triple check or negative control failed: S7 = CHECK-FAILED (rule-10 bug check required)')
    say('  S7 = %s (all 150 commutants 24: %s)' % (lab, allok))
    return dict(label=lab, ranks={str(k): dict(dims=dict(v['dims']), ranks=dict(v['ranks'])) for k, v in ranks.items()},
                triples=dict(max_rel_error=trip_err, dims=dict(collections.Counter(trip_dims)), ok=trip_ok),
                controls=ctl, controls_ok=ctl_ok, seconds=time.time() - t0)


def _ts_y16(kind, c, al):
    """theory_symmetry (4) Ysm (verbatim)."""
    if kind == 'F':
        return (1 / 6 if c < 3 else -1 / 2)
    t3 = 0.5 if al == 0 else -0.5
    bl = 1 / 3 if c < 3 else -1.0
    return -(t3 + bl / 2)


def _mismatch16(phases16, ths):
    """theory_symmetry (4) search (verbatim, vectorised over theta): min over the Z_3 centre, the SU(2)_L centre and
    e^{i theta Y} of the largest phase mismatch on the 16."""
    omega = np.exp(2j * PI / 3)
    best = 1e9
    for cc in (1, omega, omega ** 2):
        for sL in (1, -1):
            err = np.zeros_like(ths)
            for (kind, c, al), ph0 in phases16.items():
                col = (cc if c < 3 else 1) if kind == 'F' else (np.conj(cc) if c < 3 else 1)
                sl = sL if kind == 'F' else 1
                err = np.maximum(err, np.abs(col * sl * np.exp(1j * ths * _ts_y16(kind, c, al)) - ph0))
            best = min(best, float(err.min()))
    return best


def _phases16(z4, zL, zR):
    """Action of (z4 1_4, zL 1_2, zR) on the 16: (4,2,1) z4 zL; (4bar,1,2) conj(z4) conj(zR[al])."""
    out = {}
    for c in range(4):
        for al in range(2):
            out[('F', c, al)] = z4 * zL
            out[('Fc', c, al)] = np.conj(z4) * np.conj(zR[al])
    return out


def run_s8(ctx):
    hdr('S8 Z2 matter parity: z = (i 1_4, 1, diag(i, -i))')
    z4, zR = 1j, np.array([1j, -1j])
    g8 = np.kron(z4 * np.eye(4), np.diag(zR))
    enu = np.zeros(8, complex)
    enu[6] = 1.0
    fM3 = complex((g8 @ enu)[6])
    fM2 = complex((g8 @ np.outer(enu, enu) @ g8.T)[6, 6])
    ths = np.linspace(0, 12 * PI, 240001)
    mz = _mismatch16(_phases16(z4, 1.0, zR), ths)
    mz2 = _mismatch16(_phases16(z4 ** 2, 1.0, zR ** 2), ths)
    omega = np.exp(2j * PI / 3)
    ctrl = {}
    for (kind, c, al) in _phases16(1, 1, np.ones(2)):
        col = (omega if c < 3 else 1) if kind == 'F' else (np.conj(omega) if c < 3 else 1)
        ctrl[(kind, c, al)] = col * np.exp(1j * 2 * PI * _ts_y16(kind, c, al))
    mctrl = _mismatch16(ctrl, ths)
    triv = max(abs(v - 1) for v in _phases16(-1.0, -1.0, -np.ones(2)).values())
    ok = abs(fM2 - 1) <= 1e-12 and abs(fM3 + 1) <= 1e-12 and mz >= 1.0 and mz2 <= 1e-9 and mctrl <= 1e-9
    lab = 'Z2-STRINGS(M2) / NONE(M3)' if ok else 'CHECK-FAILED'
    say('  z on the M3 (4,1,2) vev: factor %s ; on the M2 (10,1,3) vev: factor %s' % (np.round(fM3, 12), np.round(fM2, 12)))
    say('  (-1,-1,-1) acts trivially on the 16 (largest |phase - 1| = %.1e), so G_SM x <(-1,-1,-1)> acts on the 16 as G_SM'
        % triv)
    say('  min over (Z_3 centre, SU(2)_L centre, e^{i theta Y}) of the largest phase mismatch on the 16: z %.3f (must be '
        '>= 1: not in G_SM) ; z^2 %.1e (in G_SM) ; control SM element %.1e' % (mz, mz2, mctrl))
    say('  S8 = %s' % lab)
    return dict(factor_M3=fM3, factor_M2=fM2, mismatch_z=mz, mismatch_z2=mz2, control=mctrl, minus1_trivial=triv,
                label=lab)


def run_s9(ctx):
    hdr('S9 first-order fluctuations of a colour-dependent D_F: K = diag(1,1,1,3) (x) diag(y_u, y_d) + nu_R line')
    t0 = time.time()
    rng = ctx.rng('S9')
    g1 = C.make_geometry('abstract', 1, log=say)
    yu, yd, f = rng.uniform(0.2, 1.2, 3)
    say('  y_u = %.6f, y_d = %.6f, Majorana f = %.6f (one family, abstract CC basis)' % (yu, yd, f))
    out = collections.OrderedDict()
    for k in (3.0, 1.0):
        K = np.kron(np.kron(np.diag([1.0, 1.0, 1.0, k]), np.diag([yu, yd])), np.eye(1))
        D = C.cc_dirac_operator(g1, K=K, MR=f * C.cc_majorana_block(np.eye(1)))
        sp = C.s1i_spaces(g1, D, rng, log=say, tag='k = %g' % k)
        ps1 = ps_decomposition(g1, sp['V1']['Q'], None, tag='V1 (first order), k = %g' % k)
        ps2 = ps_decomposition(g1, sp['V2']['Q'], None, tag='V2 (recorded), k = %g' % k)
        p15 = [c for c in ps1['components'] if c['irrep'] == '(15,2,2)']
        has15 = bool(p15 and p15[0]['proj_dim'] > 0)
        out['k=%g' % k] = dict(k=k, rank_V1=sp['V1']['rank'], rank_V2=sp['V2']['rank'], decided=sp['decided'],
                               PS_V1=ps1, PS_V2=ps2, has_15_2_2=has15)
    lab = 'NATIVE' if out['k=3']['has_15_2_2'] else 'NOT-NATIVE'
    say('  S9 = %s ((15,2,2) in the first-order span of the colour-dependent D_F: %s; colour-universal control k = 1: %s)'
        % (lab, out['k=3']['has_15_2_2'], out['k=1']['has_15_2_2']))
    return dict(label=lab, y_u=yu, y_d=yd, f=f, cases=out, seconds=time.time() - t0)


def run_s10(ctx):
    hdr('S10 sympy: the OUTSIDE-BRIEF spectral relation of D6 from the audit formulas')
    rng = ctx.rng('S10')
    f0, w = sympy.symbols('f_0 w', positive=True)
    ar = sympy.symbols('a0:9', real=True)
    ai = sympy.symbols('b0:9', real=True)
    R = sympy.Matrix(3, 3, [ar[k] + sympy.I * ai[k] for k in range(9)])
    RR = R.H * R
    a = sympy.expand(RR.trace())
    g2 = sympy.pi ** 2 / (2 * f0)
    kc2 = 4 * sympy.pi ** 2 / (f0 * a)
    trYY = sympy.simplify(kc2 * a)                        # Tr Y_M^dag Y_M = kappa_c^2 tr R^dag R
    c1 = sympy.simplify(trYY - 8 * g2)
    # sum_i (M_Ni/M_WR)^2, M_Ni = (y_Mi/sqrt2) w, M_WR = g_R w/2 with g_R = g at Lambda; sum_i y_Mi^2 = Tr Y^dag Y
    ratio = sympy.simplify((trYY * w ** 2 / 2) / (g2 * w ** 2 / 4))
    c2 = sympy.simplify(ratio - 16)
    ratio_M2 = sympy.simplify((trYY * w ** 2 / 2) / (g2 * w ** 2 / 2))
    Rn = cn(rng, (3, 3))
    kc = math.sqrt(4 * PI ** 2 / (1.0 * float(np.sum(np.abs(Rn) ** 2))))
    sv = np.linalg.svd(kc * Rn, compute_uv=False)
    num = abs(float(np.sum(sv ** 2)) - 8 * PI ** 2 / 2.0)
    ok = (c1 == 0) and (c2 == 0) and num <= 1e-10
    say('  Tr Y_M^dag Y_M - 8 g^2 = %s ; sum_i (M_Ni/M_WR)^2 = %s (composite M_WR = g_R w/2) ; with the M2 conversion '
        'M_WR = g_R w/sqrt2 it would be %s (recorded) ; numeric check (f0 = 1, random R): |sum y_i^2 - 8 g^2| = %.1e'
        % (c1, ratio, ratio_M2, num))
    lab = 'VERIFIED' if ok else 'FAILED'
    say('  S10 = %s (OUTSIDE-BRIEF, not scored)' % lab)
    return dict(label=lab, trYY_minus_8g2=str(c1), sum_ratio=str(ratio), sum_ratio_M2=str(ratio_M2), numeric=num)


# ==================================================================================================================
# 11. main
# ==================================================================================================================
def _find_key(obj, key):
    """All values stored under `key` anywhere in a nested JSON object."""
    out = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k == key:
                out.append(v)
            out += _find_key(v, key)
    elif isinstance(obj, list):
        for v in obj:
            out += _find_key(v, key)
    return out


def controls_sha_crosscheck():
    """Record-only: K13(b) of dip_controls records the sha256 of the dip_structure.py whose S2 routine it controlled;
    it must be this file (IMPLEMENTATION CHOICE: printed and recorded, never an abort)."""
    import json
    own = C.sha256_file(pathlib.Path(__file__).resolve())
    try:
        rec = json.loads((C.RESULTS / 'dip_controls.json').read_text(encoding='utf-8'))
        seen = sorted(set(str(v) for v in _find_key(rec, 'dip_structure_sha256')))
    except Exception as exc:      # the gate has already validated the file; this is only a record
        seen = ['unreadable: %s' % exc]
    match = bool(seen) and all(s == own for s in seen)
    verdict = 'MATCH' if match else ('NOT RECORDED by dip_controls' if not seen else
                                     'MISMATCH (rule-10 note: K13(b) controlled another version of the S2 routine)')
    say('K13(b) cross-check: dip_structure.py sha256 %s ; recorded by dip_controls: %s -> %s'
        % (own, seen if seen else 'none', verdict))
    return dict(own=own, recorded_by_controls=seen, match=match, verdict=verdict)


def main():
    ctx = C.startup('structure', __file__)
    say('BLAS threads: OPENBLAS_NUM_THREADS = %s, OMP_NUM_THREADS = %s (runtime only)'
        % (os.environ.get('OPENBLAS_NUM_THREADS'), os.environ.get('OMP_NUM_THREADS')))
    ctx.record['controls_sha_crosscheck'] = controls_sha_crosscheck()
    say('\nIMPLEMENTATION CHOICES of dip_structure.py (the protocol is silent; see also dip_common.py):')
    for k, s in enumerate(IMPLEMENTATION_CHOICES, 1):
        say('  IC%d. %s' % (k, s))
    C.import_fst_check2(log=say)
    rec = ctx.record
    s1 = run_s1(ctx)
    rec['S1'] = s1['record']
    rec['S2'] = run_s2(ctx, s1['charges'], s1['charges_ok'])
    rng3 = ctx.rng('S3')
    rec['S3'] = dict(a=s3a(s1['gs']), b=s3b(rng3))
    s3c_rec = s3c(rng3, s1['charges'], s1['charges_ok'])
    rec['S3']['c'] = s3c_rec
    rec['S3']['d'] = s3d(s3c_rec['struct'], s1['pq_P'])
    rec['S4'] = run_s4(ctx)
    rec['S5'] = run_s5(ctx)
    rec['S6'] = run_s6(ctx)
    rec['S7'] = run_s7(ctx)
    rec['S8'] = run_s8(ctx)
    rec['S9'] = run_s9(ctx)
    rec['S10'] = run_s10(ctx)
    labels = collections.OrderedDict()
    labels['S1'] = s1['label']
    labels['S1(i) PQ record (P) [C0]'] = s1['pq_P']
    labels['S1(i) PQ record (noP) [V-noP]'] = s1['pq_noP']
    labels['S1(i) internal controls passed'] = rec['S1']['S1i_controls']['all_passed']
    labels['S2'] = {v: (l['A4p'], l['A4n']) for v, l in rec['S2']['labels'].items()}
    labels['S2 control S_L S_R^dag'] = rec['S2']['control_SLSR']['passed']
    labels['S3(a)'] = rec['S3']['a']['label']
    labels['S3(b)'] = rec['S3']['b']['label']
    labels['S3(c)'] = rec['S3']['c']['label']
    labels['S3(d) C0'] = rec['S3']['d']['label_C0']
    labels['S3(d) V-PQ'] = rec['S3']['d']['label_VPQ']
    labels['A10 FORCED in C0 (OD5)'] = rec['S3']['d']['A10_forced_C0']
    labels['S4'] = rec['S4']['label']
    labels['S5'] = rec['S5']['label']
    labels['S6'] = rec['S6']['label']
    labels['S7'] = rec['S7']['label']
    labels['S8'] = rec['S8']['label']
    labels['S9'] = rec['S9']['label']
    labels['S10'] = rec['S10']['label']
    labels['K13(b) dip_structure sha256'] = rec['controls_sha_crosscheck']['verdict']
    rec['labels'] = labels
    rec['implementation_choices'] = IMPLEMENTATION_CHOICES
    hdr('dip_structure summary (run %d)' % ctx.run)
    for k, v in labels.items():
        say('  %-38s %s' % (k, v))
    say('  elapsed %.0f s' % ctx.elapsed())
    ctx.save()


if __name__ == '__main__':
    main()
