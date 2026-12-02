#!/usr/bin/env python3
"""Script 542 -- the cap-normalization charge-resolution gate.

Executes CAP_NORMALIZATION_GATE_v94.md (registration frozen before
evaluation; pre-run amendment SS5 documents the F1/F2 functional family
and the two-witness sum-arithmetic adjudication).

Content: charge-resolves the 448/451 arm Grams on the cached
Gamma-equivariant stable point via deck-twisted functionals; the unit
P = BC^(0); predicted physical entries = ratios of charge-resolved
flux-weighted channel aggregates; targets = the gate-470 data-implied
entry vector (frozen).

Venue: _448_stable_point.npz + _451_shells.npz.  numpy only.
Check idiom: computed checks tally as [PASS]/[FAIL]; registration
imports printed as [info]; g.522 idiom -- no literal-True checks.
"""
import os
import time
from math import pi

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
T0 = time.time()
checks = []


def check(name, cond):
    checks.append((name, bool(cond)))
    print(("PASS" if cond else "FAIL"), name, "[t=%.0fs]" % (time.time() - T0))


def dagger(M):
    return M.conj().T


# ===================================================================== 1
# Group data -- verbatim from script 448 (T* = binary tetrahedral, |G|=24)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
E2 = np.eye(2, dtype=complex)
qi, qj, qk = 1j * s1, 1j * s2, 1j * s3

Q8 = [E2, -E2, qi, -qi, qj, -qj, qk, -qk]
elems = list(Q8)
for a in (1, -1):
    for b in (1, -1):
        for c in (1, -1):
            for d in (1, -1):
                elems.append(0.5 * (a * E2 + b * qi + c * qj + d * qk))
GN = len(elems)
g3 = 0.5 * (E2 + qi + qj + qk)
om = np.exp(2j * pi / 3)


def coset_class(g):
    for h in Q8:
        if np.allclose(g, h, atol=1e-10):
            return 0
    for h in Q8:
        if np.allclose(g, g3 @ h, atol=1e-10) or np.allclose(g, h @ g3, atol=1e-10):
            return 1
    return 2


cls = np.array([coset_class(g) for g in elems])
chi1 = np.array([om ** c for c in cls])

IRR = {
    "t": [np.array([[1.0 + 0j]]) for g in elems],
    "c1": [np.array([[chi1[k]]]) for k in range(GN)],
    "c2": [np.array([[chi1[k] ** 2]]) for k in range(GN)],
    "Q": [elems[k] for k in range(GN)],
    "Qc1": [chi1[k] * elems[k] for k in range(GN)],
    "Qc2": [(chi1[k] ** 2) * elems[k] for k in range(GN)],
}
dims = {"t": 1, "c1": 1, "c2": 1, "Q": 2, "Qc1": 2, "Qc2": 2, "T3": 3}
# T3 built as in 448 (needed for node 0)


def rep3(g):
    R = np.zeros((3, 3))
    sig = [s1, s2, s3]
    for a in range(3):
        for b in range(3):
            R[a, b] = 0.5 * np.trace(sig[a] @ g @ sig[b] @ dagger(g)).real
    return R


IRR["T3"] = [rep3(elems[k]).astype(complex) for k in range(GN)]
order = ["T3", "Q", "t", "Qc1", "c1", "Qc2", "c2"]

v = np.array([6, 3, 0, 5, 4, 4, 2])
delta = np.array([3, 2, 1, 2, 1, 2, 1])
node_irr = order
Voff = {}
off = 0
for n in range(7):
    Voff[n] = off
    off += v[n] * delta[n]
assert off == 48


def rhoV(k):
    R = np.zeros((48, 48), dtype=complex)
    for n in range(7):
        if v[n]:
            blk = np.kron(np.eye(v[n]), IRR[node_irr[n]][k])
            d = v[n] * delta[n]
            R[Voff[n]:Voff[n] + d, Voff[n]:Voff[n] + d] = blk
    return R


def rhoW(k):
    return np.diag([1.0 + 0j] + [chi1[k]] * 3)


RV = [rhoV(k) for k in range(GN)]
RW = [rhoW(k) for k in range(GN)]

# committed dictionary check: arm A = nodes (1,2) untwisted (Q, t);
# arm B = nodes (3,4) chi1-twisted (Qc1, c1); arm C = nodes (5,6)
# chi1^2-twisted (Qc2, c2)  ->  A<->q0, B<->q1, C<->q2 forced.
check("D1 committed rep dictionary: arms (A,B,C) carry (untwisted, chi1, "
      "chi1^2) irreps -- A<->q0, B<->q1, C<->q2 forced",
      (node_irr[1], node_irr[2]) == ("Q", "t")
      and (node_irr[3], node_irr[4]) == ("Qc1", "c1")
      and (node_irr[5], node_irr[6]) == ("Qc2", "c2"))

# ===================================================================== 2
# Cached stable point + regressions (CTRL-A)
dat = np.load(os.path.join(HERE, "_448_stable_point.npz"))
B1, B2, ii, jj = dat["B1"], dat["B2"], dat["ii"], dat["jj"]
check("A1 cached stable point residual < 1e-8 (%.3e)" % float(dat["fres"]),
      float(dat["fres"]) < 1e-8)

# per-element equivariance of the data (the gamma_project fixed-point
# property, element by element)
eq_def = 0.0
for k in range(GN):
    U, Wm, g = RV[k], RW[k], elems[k]
    Bp0, Bp1 = U @ B1 @ dagger(U), U @ B2 @ dagger(U)
    M1 = g[0, 0] * Bp0 + g[0, 1] * Bp1
    M2 = g[1, 0] * Bp0 + g[1, 1] * Bp1
    eq_def = max(eq_def,
                 np.abs(M1 - B1).max(), np.abs(M2 - B2).max(),
                 np.abs(U @ ii @ dagger(Wm) - ii).max(),
                 np.abs(Wm @ jj @ dagger(U) - jj).max())
check("A2 per-element Gamma-equivariance of (B1,B2,ii,jj) < 1e-6 (%.1e)"
      % eq_def, eq_def < 1e-6)


def P_full(z1, z2):
    A = np.zeros((96, 100), dtype=complex)
    A[:48, :48] = -(B2 - z2 * np.eye(48))
    A[:48, 48:96] = B1 - z1 * np.eye(48)
    A[:48, 96:] = ii
    A[48:, :48] = dagger(B1 - z1 * np.eye(48))
    A[48:, 48:96] = dagger(B2 - z2 * np.eye(48))
    A[48:, 96:] = dagger(jj)
    H = dagger(A) @ A
    ww, VV = np.linalg.eigh(H)
    Ek = VV[:, :4]
    return Ek @ dagger(Ek), ww[3], ww[4]


Ptest, w3, w4 = P_full(0.7 + 0.2j, -0.4 + 0.9j)
check("A3 fiber kernel rank 4 (w3 %.1e << w4 %.2f)" % (w3, w4),
      w3 < 1e-8 * max(1.0, w4))
e_lep = np.zeros(100, dtype=complex)
e_lep[96] = 1.0
lep_val = float(np.real(np.vdot(e_lep, Ptest @ e_lep)))
check("A4 lepton flatness K[lep,lep] = 1 (%.10f)" % lep_val,
      abs(lep_val - 1.0) < 1e-9)

# ===================================================================== 3
# The rep on C^100 and the fiber action: candidates enumerated; the
# equivariance identity U P(z) U^dag = P(g z) selects exactly one.
def Ufull(k, mode):
    g = elems[k]
    if mode == "g":
        D = g
    elif mode == "gT":
        D = g.T
    elif mode == "gc":
        D = g.conj()
    elif mode == "gd":
        D = dagger(g)
    blk = np.kron(D, RV[k])
    U = np.zeros((100, 100), dtype=complex)
    U[:96, :96] = blk
    U[96:, 96:] = RW[k]
    return U


def zact(k, z1, z2, mode):
    g = elems[k]
    if mode == "g":
        M = g
    elif mode == "gT":
        M = g.T
    elif mode == "gc":
        M = g.conj()
    elif mode == "gd":
        M = dagger(g)
    return M[0, 0] * z1 + M[0, 1] * z2, M[1, 0] * z1 + M[1, 1] * z2


rng_t = np.random.default_rng(54200)
test_z = [(rng_t.normal() + 1j * rng_t.normal(),
           rng_t.normal() + 1j * rng_t.normal()) for _ in range(5)]
# representative elements: one from each coset + one extra Q8 element
KTEST = [int(np.argmax(cls == 0)), 2,
         int(np.argmax(cls == 1)), int(np.argmax(cls == 2))]

pin = []
for um in ("g", "gT", "gc", "gd"):
    for zm in ("g", "gT", "gc", "gd"):
        worst = 0.0
        okflag = True
        for k in KTEST:
            U = Ufull(k, um)
            for (z1, z2) in test_z:
                P, *_ = P_full(z1, z2)
                zz1, zz2 = zact(k, z1, z2, zm)
                Pg, *_ = P_full(zz1, zz2)
                r = np.abs(U @ P @ dagger(U) - Pg).max()
                worst = max(worst, r)
                if r > 1e-6:
                    okflag = False
                    break
            if not okflag:
                break
        if okflag:
            pin.append((um, zm, worst))
print("    [info] equivariance-passing (U, z-action) candidates:", pin)
check("B1 equivariance identity selects EXACTLY ONE (U, z-action) pair",
      len(pin) == 1)
if len(pin) != 1:
    print("MACHINERY EXIT 4: no unique equivariant convention.")
    npass = sum(1 for _, c in checks if c)
    print("Script 542: %d/%d checks passed." % (npass, len(checks)))
    raise SystemExit(1)
UMODE, ZMODE, worst_r = pin[0]
check("B2 selected convention residual < 1e-6 (%.1e)" % worst_r,
      worst_r < 1e-6)
UF = [Ufull(k, UMODE) for k in range(GN)]

# ===================================================================== 4
# Witness adjudication (SS5 amendment): which functional realizes SUM
# (Majorana) charge arithmetic.
# e_B in node 4 (c1, charge 1), e_B' second vector same node;
# e_C in node 6 (c2, charge 2).  All in V copy 1 (cols 0:48).
d4, d6 = v[4] * delta[4], v[6] * delta[6]
eB = np.zeros(100, dtype=complex)
eB[Voff[4]] = 1.0
eBp = np.zeros(100, dtype=complex)
eBp[Voff[4] + 1] = 1.0
eC = np.zeros(100, dtype=complex)
eC[Voff[6]] = 1.0

ARMS = {"A": (1, 2), "B": (3, 4), "C": (5, 6)}
arm_names = list(ARMS)
arm_idx = {}
for aname, nodes in ARMS.items():
    idx = []
    for n in nodes:
        d = v[n] * delta[n]
        if d:
            idx += list(range(Voff[n], Voff[n] + d))
            idx += list(range(48 + Voff[n], 48 + Voff[n] + d))
    arm_idx[aname] = np.array(idx, dtype=int)


def twisted_channel(X, a, b, func):
    """Coset-averaged twisted grams T_j (j = 0,1,2) of a fixed matrix X
    for the (a, b) arm channel under functional F1 (plain) or F2
    (second factor conjugated)."""
    ia, ib = arm_idx[a], arm_idx[b]
    Tj = np.zeros(3, dtype=complex)
    cnt = np.zeros(3)
    for k in range(GN):
        Y = UF[k] @ X @ dagger(UF[k])
        if func == "F2":
            Y = Y.conj()
        val = np.sum(X[np.ix_(ia, ib)] * Y[np.ix_(ib, ia)].T)
        Tj[cls[k]] += val
        cnt[cls[k]] += 1
    return Tj / cnt


def charges_of(Tj):
    return np.array([np.mean([Tj[j] * om ** (-cc * j) for j in range(3)])
                     for cc in range(3)])


def dom_charge(Tj):
    q = np.abs(charges_of(Tj))
    return int(np.argmax(q)), q


# SS5-v2: z-independent cross witnesses have winding gamma = 0, so they
# MEASURE the kinematic offsets kappa_ab; required kappa = +1 on each
# cyclic cross channel under F1, and label 0 on a same-arm witness.
# RUN-1 INSTRUMENT REPAIR (criterion unchanged, sweep never ran): a single
# basis vector in a 2-dim quaternionic irrep Q8-averages to ZERO (odd
# moments of Q matrix elements vanish), so rank-one uu+ witnesses through
# the A-arm are blind.  Corrected instrument: HERMITIAN doublet-index-
# CONTRACTED witnesses (Schur-surviving): X = sum_m e^(n,m) (e^(n',m))+
# + h.c. between 2-dim-irrep nodes.
def node_vec(n, copy, m):
    e = np.zeros(100, dtype=complex)
    e[Voff[n] + copy * delta[n] + m] = 1.0
    return e


def contracted_witness(nA, nB):
    X = np.zeros((100, 100), dtype=complex)
    for m in range(2):
        ea, eb = node_vec(nA, 0, m), node_vec(nB, 0, m)
        X += np.outer(ea, eb.conj())
    return X + dagger(X)


def dom_charge_guard(Tj):
    q = np.abs(charges_of(Tj))
    if q.max() < 1e-12:
        return None, q
    return int(np.argmax(q)), q


# node 1 = Q (arm A), node 3 = Qc1 (arm B), node 5 = Qc2 (arm C) -- all
# 2-dim irreps, doublet indices contracted.
WIT = {("A", "B"): (1, 3), ("B", "C"): (3, 5), ("C", "A"): (5, 1)}
kappas = {}
for ch, (na, nb) in WIT.items():
    X = contracted_witness(na, nb)
    cF1, qF1 = dom_charge_guard(twisted_channel(X, ch[0], ch[1], "F1"))
    cF2, _ = dom_charge_guard(twisted_channel(X, ch[0], ch[1], "F2"))
    kappas[ch] = (cF1, cF2)
    print("    [info] cross witness %s%s (nodes %d-%d): kappa(F1) = %s %s; "
          "F2 label = %s (expect -F1 mod 3)"
          % (ch[0], ch[1], na, nb, cF1, np.round(qF1, 4), cF2))
# same-arm: node 3, copy 0 vs copy 1, contracted
XBB = np.zeros((100, 100), dtype=complex)
for m in range(2):
    XBB += np.outer(node_vec(3, 0, m), node_vec(3, 1, m).conj())
XBB = XBB + dagger(XBB)
cBB, qBB = dom_charge_guard(twisted_channel(XBB, "B", "B", "F1"))
print("    [info] same-arm witness BB (node 3, two copies): label = %s %s "
      "(expect 0)" % (cBB, np.round(qBB, 4)))

kap_ok = all(kappas[ch][0] == 1 for ch in WIT) and cBB == 0
check("B3 kinematic offsets kappa_AB = kappa_BC = kappa_CA = +1 (F1) and "
      "same-arm offset 0", kap_ok)
conj_ok = all(kappas[ch][1] is not None
              and kappas[ch][1] == (-kappas[ch][0]) % 3 for ch in WIT)
check("B4 conjugation consistency: F2 witness labels = -F1 mod 3", conj_ok)
if not (kap_ok and conj_ok):
    print("MACHINERY EXIT 4: witness adjudication failed.")
    npass = sum(1 for _, c in checks if c)
    print("Script 542: %d/%d checks passed." % (npass, len(checks)))
    raise SystemExit(1)
FMAJ = "F1"
print("    [info] functional = F1; slot labels = kappa + gamma (SS5-v2)")

# ===================================================================== 5
# The sweep: 451 grid verbatim; accumulate per-shell coset-averaged
# twisted grams for all six unordered arm channels, BOTH functionals,
# plus the identity term of F1 (regression against cached Qsh).
cache451 = np.load(os.path.join(HERE, "_451_shells.npz"))
rs_c, Qsh_c, rhoF = cache451["rs"], cache451["Qsh"], cache451["rhoF"]

ANG_FIXED = np.random.default_rng(41800).normal(size=(40, 48, 4))
ANG_FIXED /= np.linalg.norm(ANG_FIXED, axis=2, keepdims=True)
NRAD, NANG, RMAX = 26, 40, 14.0
rs = np.geomspace(0.08, RMAX, NRAD)
check("C0 grid regression: shell radii match _451_shells.npz",
      np.abs(rs - rs_c).max() < 1e-12)

CHANNELS = [("A", "A"), ("B", "B"), ("C", "C"),
            ("A", "B"), ("B", "C"), ("C", "A")]
Tacc = {(f, ch): np.zeros((NRAD, 3), dtype=complex)
        for f in ("F1", "F2") for ch in CHANNELS}
# split-half angular diagnostic (even/odd angle indices) -- reported only
Thalf = {(h, ch): np.zeros((NRAD, 3), dtype=complex)
         for h in (0, 1) for ch in CHANNELS}
Qid = np.zeros((NRAD, 3, 3))          # identity-term regression
t_sw = time.time()
ID_K = int(np.argmax([np.allclose(elems[k], E2) for k in range(GN)]))
for ir, r in enumerate(rs):
    for ia in range(NANG):
        u4 = ANG_FIXED[ir % 40, ia]
        z1 = r * (u4[0] + 1j * u4[1])
        z2 = r * (u4[2] + 1j * u4[3])
        P, *_ = P_full(z1, z2)
        # identity-term regression accumulator (matches 451's Qsh)
        for a_i, a in enumerate(arm_names):
            for b_i, b in enumerate(arm_names):
                iia, iib = arm_idx[a], arm_idx[b]
                Qid[ir, a_i, b_i] += float(np.real(
                    np.sum(P[np.ix_(iia, iib)] * P[np.ix_(iib, iia)].T))) / NANG
        for k in range(GN):
            Y = UF[k] @ P @ dagger(UF[k])
            Yc = Y.conj()
            j = cls[k]
            for ch in CHANNELS:
                iia, iib = arm_idx[ch[0]], arm_idx[ch[1]]
                Xab = P[np.ix_(iia, iib)]
                v1 = np.sum(Xab * Y[np.ix_(iib, iia)].T)
                Tacc[("F1", ch)][ir, j] += v1
                Tacc[("F2", ch)][ir, j] += np.sum(Xab * Yc[np.ix_(iib, iia)].T)
                Thalf[(ia % 2, ch)][ir, j] += v1
print("    [info] sweep %.0fs" % (time.time() - t_sw))
# normalize coset sums (8 elements per coset, NANG angles)
for key in Tacc:
    Tacc[key] /= (8.0 * NANG)
for key in Thalf:
    Thalf[key] /= (8.0 * NANG / 2.0)

check("C1 identity-term shell grams reproduce cached Qsh (max dev %.1e)"
      % np.abs(Qid - Qsh_c).max(), np.abs(Qid - Qsh_c).max() < 1e-8)

# angular adequacy: coset-0 average vs identity term on the slot
# off-diagonal channels (they agree exactly at infinite angular sampling)
ang_devs = []
for ch, (a_i, b_i) in zip([("A", "B"), ("B", "C"), ("C", "A")],
                          [(0, 1), (1, 2), (2, 0)]):
    c0 = np.real(Tacc[("F1", ch)][:, 0])
    idt = Qsh_c[:, a_i, b_i]
    num = float(np.sum(np.abs(c0 - idt) * rhoF))
    den = float(np.sum(np.abs(idt) * rhoF))
    ang_devs.append(num / max(den, 1e-30))
check("C2 angular adequacy: flux-weighted coset-0 vs identity dev < 20%% "
      "(%s)" % np.round(ang_devs, 3), max(ang_devs) < 0.20)

# charge components per shell (complex), from the Majorana functional
Qc = {}
for f in ("F1", "F2"):
    for ch in CHANNELS:
        for cc in range(3):
            Qc[(f, ch, cc)] = np.array(
                [np.mean([Tacc[(f, ch)][ir, j] * om ** (-cc * j)
                          for j in range(3)]) for ir in range(NRAD)])

# conjugation control: F1 charge c of (a,b) vs charge (-c) of (b,a):
# T_ba[k] = conj(T_ab[k^-1]) implies Q_ba^(c) = conj(Q_ab^(c)) after
# coset averaging (inversion preserves cosets: cls(g^-1) = -cls(g) mod 3
# ... computed, not assumed):
inv_ok = True
for k in range(GN):
    ginv = dagger(elems[k])
    kinv = next(kk for kk in range(GN)
                if np.allclose(elems[kk], ginv, atol=1e-10))
    if cls[kinv] != (-cls[k]) % 3:
        inv_ok = False
check("C3 coset inversion structure cls(g^-1) = -cls(g) mod 3", inv_ok)

# sum rule: charge components add back to the coset average identity
sr_dev = 0.0
for ch in CHANNELS:
    tot = sum(Qc[(FMAJ, ch, cc)] for cc in range(3))
    sr_dev = max(sr_dev, float(np.abs(tot - Tacc[(FMAJ, ch)][:, 0]).max()))
check("C4 charge components sum to the coset-0 average (dev %.1e)" % sr_dev,
      sr_dev < 1e-10)

# ===================================================================== 6
# Aggregations.  PRIMARY: flux-weighted channel aggregates (rhoF frozen).
def agg(vals, w):
    return complex(np.sum(vals * w) / np.sum(w))


w_flux = rhoF.copy()
core = rs <= 2.0
dr = np.gradient(rs)
w_flat = 2 * pi * pi * rs ** 3 * dr
w_core = w_flat * core

AGGS = {"flux": w_flux, "core": w_core, "flat": w_flat}
table = {}
for name, w in AGGS.items():
    for f in ("F1", "F2"):
        for ch in CHANNELS:
            for cc in range(3):
                table[(name, f, ch, cc)] = agg(Qc[(f, ch, cc)], w)

UNIT = table[("flux", FMAJ, ("B", "C"), 1)]
print("\n    [info] ---- charge-resolved channel table (%s, flux weight; "
      "magnitudes normalized by |unit| = |BC^(1)| = %.4e) ----"
      % (FMAJ, abs(UNIT)))
for ch in CHANNELS:
    row = []
    for cc in range(3):
        val = table[("flux", FMAJ, ch, cc)]
        row.append("c%d: %.4f" % (cc, abs(val) / abs(UNIT)))
    print("      %s%s  %s" % (ch[0], ch[1], "   ".join(row)))
print("    [info] ---- same table, F1 (difference functional, reported) ----")
for ch in CHANNELS:
    row = []
    u1 = abs(table[("flux", "F1", ("B", "C"), 0)])
    for cc in range(3):
        row.append("c%d: %.4f"
                   % (cc, abs(table[("flux", "F1", ch, cc)]) / max(u1, 1e-30)))
    print("      %s%s  %s" % (ch[0], ch[1], "   ".join(row)))

# localization control on the five slot channels (flux-weighted profiles)
# SS5-v2 winding dictionary: label = kappa + gamma
SLOTS = {"P_unit": (("B", "C"), 1), "d1": (("B", "B"), 2),
         "d2": (("C", "C"), 1), "b1": (("A", "B"), 2), "b2": (("C", "A"), 0)}
loc_ok = True
loc_report = {}
for sname, (ch, cc) in SLOTS.items():
    prof = np.abs(Qc[(FMAJ, ch, cc)]) * w_flux
    tot = float(np.sum(prof))
    cf = float(np.sum(prof[core]) / max(tot, 1e-30))
    lf = float(np.sum(prof[-3:]) / max(tot, 1e-30))
    loc_report[sname] = (cf, lf)
    if cf < 0.70 or lf > 0.05:
        loc_ok = False
print("    [info] slot localization (core frac, last-3 frac):",
      {k: (round(a, 3), round(b, 4)) for k, (a, b) in loc_report.items()})
check("C5 localization: every slot channel core >= 0.70, tail < 5%%", loc_ok)

# unit-channel formulation envelope (CTRL-G)
u_vals = [abs(table[(name, FMAJ, ("B", "C"), 1)]) for name in AGGS]
env = (max(u_vals) - min(u_vals)) / np.mean(u_vals)
check("C6 unit-channel envelope (flux/core/flat) span < 30%% (%.3f)" % env,
      env < 0.30)

# ===================================================================== 7
# S1 selection rules: slot channel >= 1.5x every slotless channel in the
# same block.  SS5-v2 corrected spectator sets: AA^(1,2); BB^(1); CC^(2);
# AB^(0) [winding 2] + AB^(1) [deck-allowed bridge = texture zero];
# BC^(0,2) [windings 2,1]; CA^(2) [winding 1] + CA^(1) [texture zero].
SLOTLESS = {("A", "A"): [1, 2], ("B", "B"): [1], ("C", "C"): [2],
            ("A", "B"): [0, 1], ("B", "C"): [0, 2], ("C", "A"): [1, 2]}
BLOCK_SLOT = {("B", "C"): 1, ("B", "B"): 2, ("C", "C"): 1,
              ("A", "B"): 2, ("C", "A"): 0, ("A", "A"): 0}
s1_ok = True
s1_report = []
for ch, slot_c in BLOCK_SLOT.items():
    sv = abs(table[("flux", FMAJ, ch, slot_c)])
    for cc in SLOTLESS.get(ch, []):
        ratio = sv / max(abs(table[("flux", FMAJ, ch, cc)]), 1e-30)
        s1_report.append("%s%s: c%d/c%d = %.2f"
                         % (ch[0], ch[1], slot_c, cc, ratio))
        if ratio < 1.5:
            s1_ok = False
print("    [info] S1 selection ratios:", "; ".join(s1_report))
check("S1 selection rules: slot channel >= 1.5x slotless (same block)",
      s1_ok)

# ===================================================================== 8
# The predicted physical entries (SS1.4) and the frozen targets (SS3).
d1c = table[("flux", FMAJ, ("B", "B"), 2)] / UNIT
d2c = table[("flux", FMAJ, ("C", "C"), 1)] / UNIT
b1c = table[("flux", FMAJ, ("A", "B"), 2)] / UNIT
b2c = table[("flux", FMAJ, ("C", "A"), 0)] / UNIT
iso_rep = abs(table[("flux", FMAJ, ("A", "A"), 0)] / UNIT)
entries = {"d1": abs(d1c), "d2": abs(d2c), "b1": abs(b1c), "b2": abs(b2c)}
aggm = float(np.mean(list(entries.values())))
print("\n    [info] DERIVED ENTRIES (units of P):",
      {k: round(vv, 4) for k, vv in entries.items()})
print("    [info] derived aggregate mean = %.4f" % aggm)
print("    [info] iso channel AA^(0)/unit = %.4f "
      "(reported only; bulk-committed 1/67 = 0.0149)" % iso_rep)

TGT = {"d1": 0.7752, "d2": 0.7752, "b1": 0.3257, "b2": 0.5262}
TGT_AGG = 0.6006
BLIND = 0.513

tn1 = (0.5285 <= aggm <= 0.6727) and (abs(aggm - TGT_AGG) < abs(BLIND - TGT_AGG))
check("T-N1 aggregate in [0.5285, 0.6727] AND closer to 0.6006 than the "
      "charge-blind 0.513 (derived %.4f)" % aggm, tn1)
per_dev = {k: abs(entries[k] - TGT[k]) / TGT[k] for k in TGT}
tn2 = all(dv <= 0.25 for dv in per_dev.values())
check("T-N2 per-entry within 25%% of data-implied (devs %s)"
      % {k: round(dv, 3) for k, dv in per_dev.items()}, tn2)
dsplit = abs(entries["d1"] - entries["d2"]) / max(
    0.5 * (entries["d1"] + entries["d2"]), 1e-30)
check("T-N3 conjugation 2+1: | |d1|-|d2| |/mean <= 0.10 (%.4f)" % dsplit,
      dsplit <= 0.10)
dbar = 0.5 * (entries["d1"] + entries["d2"])
arm3 = [entries["b1"], dbar, entries["b2"]]
spread = max(arm3) / max(min(arm3), 1e-30)
tn4 = (dbar > entries["b1"]) and (dbar > entries["b2"]) and spread <= 3.0
check("T-N4 pattern imports: d-dominance and spread <= 3 (spread %.2f)"
      % spread, tn4)

# split-half angular convergence diagnostic on the five slot channels
# (the question the mis-specified C2 was meant to answer; reported only)
print("    [info] ---- split-half angular diagnostic (slot channels, "
      "flux-weighted |aggregate| per half; rel. diff) ----")
for sname, (ch, cc) in SLOTS.items():
    hv = []
    for h in (0, 1):
        qc_h = np.array([np.mean([Thalf[(h, ch)][ir, j] * om ** (-cc * j)
                                  for j in range(3)]) for ir in range(NRAD)])
        hv.append(abs(agg(qc_h, w_flux)))
    rd = abs(hv[0] - hv[1]) / max(0.5 * (hv[0] + hv[1]), 1e-30)
    print("      %-6s half0 %.4e  half1 %.4e  rel.diff %.3f"
          % (sname, hv[0], hv[1], rd))
print("    [info] channel phases (flux agg): d1 %.4f  d2 %.4f  b1 %.4f  "
      "b2 %.4f rad" % (np.angle(d1c), np.angle(d2c),
                       np.angle(b1c), np.angle(b2c)))

phi_inv = float(np.angle(d2c * b1c ** 2 / (d1c * b2c ** 2)))
near0 = abs(phi_inv) <= 0.3 or abs(abs(phi_inv) - 2 * pi) <= 0.3
near11 = abs(abs(phi_inv) - 1.1) <= 0.3
tp = near0 != near11  # exactly one
print("    [info] Phi_inv = %.4f rad (462 candidates {0, 1.1}); "
      "selects: %s" % (phi_inv,
                       "0 (445 sign class)" if near0 and not near11 else
                       ("1.1" if near11 and not near0 else "NEITHER/BOTH")))
check("T-P phase adjudication: Phi_inv within 0.3 rad of exactly one of "
      "{0, 1.1} (secondary)", tp)

# ===================================================================== 9
npass = sum(1 for _, c in checks if c)
byname = dict(checks)
hard_machinery = all(byname[n] for n in byname
                     if n[:2] in ("D1", "A1", "A2", "A3", "A4", "B1", "B2",
                                  "B3", "B4", "C0", "C1", "C3", "C4"))
c2_ok = byname.get([n for n in byname if n.startswith("C2")][0], False)
s1_pass = byname[[n for n in byname if n.startswith("S1")][0]]
tn_all = tn1 and tn2 and (dsplit <= 0.10) and tn4
envelope_bar = env >= 0.30

print("\n" + "=" * 72)
if not hard_machinery:
    exit_name = "EXIT 4 -- MACHINERY (hard control failed)"
elif not c2_ok:
    exit_name = ("EXIT 4 BY THE LETTER (C2 control failed; physics table "
                 "PROVISIONAL -- see gate doc SS6)")
elif s1_pass and tn_all and not envelope_bar:
    exit_name = "EXIT 1 -- NORMALIZATION DERIVED"
elif tn1:
    exit_name = "EXIT 2 -- PARTIAL (aggregate lands; see failed lines)"
else:
    exit_name = "EXIT 3 -- QUANTITATIVE CONFRONTATION NEGATIVE"
print("VERDICT: %s" % exit_name)
print("derived entries (units of P): d1=%.4f d2=%.4f b1=%.4f b2=%.4f; "
      "aggregate %.4f (data-implied 0.6006; charge-blind 0.513)"
      % (entries["d1"], entries["d2"], entries["b1"], entries["b2"], aggm))
print("Phi_inv = %.4f rad; unit envelope %.3f; Majorana functional %s"
      % (phi_inv, env, FMAJ))
print("Script 542: %d/%d checks passed." % (npass, len(checks)))
print("=" * 72)
raise SystemExit(0 if npass == len(checks) else 1)
